"""Native complete-state DWBA for statistical terrace ensembles.

Lengths are Angstrom, angles radians, hkl reference-cell r.l.u. All mixing
uses dimensionless reflection amplitudes in one ambient phase gauge. Terrace
crystals last only for one explicit batch or standalone request. A fitting
scope can retain immutable material arrays across batches.
"""

import copy
from collections import OrderedDict
from contextlib import ExitStack, contextmanager
from dataclasses import dataclass, replace
from types import MethodType

import numpy as np

from .CTRdistributions import PoissonProfile
from ._CTRdomains import DomainEvent
from ._CTRfit_cache import _dwba_work
from .CTRdwba import (
    _amplitude_prefactor, _flux_factor, DWBAState, _PreparedGeometry, _hash_arrays,
    _readonly_result,
)
from .CTRoptics import StratifiedProfile
from .CTRuc import WaterModel


def _flat_profile(surface):
    return PoissonProfile(0, offset=surface._dwba_height + 1)


def _flat_crystal(model, height):
    """Freeze common components at their mean positions and replace the target.

    The existing surface assembler builds deterministic signed Film removal
    and termination records, including local-depth crystallinity. Copying
    avoids temporary mutations of source cells or of their cached wavefields.
    """
    original = model.coherent_model
    crystal = copy.deepcopy(original, {id(original.dwba): None})
    crystal.enable_uc_stacking = False
    crystal._stack_policy = None
    target = next(c for c in crystal.uc_surface_list if c.name == model.surface)
    target._dwba_height = int(height)
    target._make_profile = MethodType(_flat_profile, target)
    target.createLayers()
    crystal.dwba.set_orientation(original.dwba.orientation)
    crystal.dwba.set_field_cache_capacity(original.dwba._field_cache_capacity)
    return crystal


def _geometry(prepared):
    return _PreparedGeometry(
        prepared.shape, prepared.scalar, prepared.hkl.reshape(3, -1),
        prepared.alpha_i, prepared.alpha_f, prepared.vlieg_angles,
    )


def _phase_to(prepared, common):
    """Translate both ambient wave origins before coherently adding states."""
    def _origin(field):
        return np.asarray(field.z_reference).reshape(-1)[0]

    dz_i = _origin(prepared.field_i) - _origin(common.field_i)
    dz_f = _origin(prepared.field_f) - _origin(common.field_f)
    phase = np.exp(1j * common.k0 * common.reference.n[0] * (
        np.sin(common.alpha_i) * dz_i + np.sin(common.alpha_f) * dz_f))
    return phase.reshape(common.shape)


def _shared_grid(shared, state_boundaries):
    """Split shared optics at representable state interfaces (Angstrom).

    Keep every shared optical boundary at its original position. A state-only
    split is numerically coincident when no float lies strictly between it
    and a neighboring boundary. Prefer the shared boundary in that case;
    never merge optical media using a distance or optical-contrast tolerance.
    Resolvable state splits retain the piecewise-constant reference shares.
    """
    if shared.periodic_layers:
        # A state boundary one float away from a bulk interface has no
        # distinct slab center. Drop it before deciding to add a bulk repeat.
        cell = shared.boundaries[:shared.periodic_layers + 1]
        adjacent = np.r_[np.nextafter(cell, -np.inf), np.nextafter(cell, np.inf)]
        state_boundaries = np.setdiff1d(state_boundaries, adjacent)
    boundaries = np.union1d(shared.boundaries, state_boundaries)
    boundaries, layers = shared._extend_bulk_grid(boundaries)
    optical = np.isin(boundaries, shared.boundaries)
    kept = []
    for index, boundary in enumerate(boundaries):
        if kept and np.nextafter(boundaries[kept[-1]], np.inf) >= boundary:
            if not optical[index]:
                continue
            if not optical[kept[-1]]:
                kept[-1] = index
                continue
            # Two invalid optical interfaces must still reach strict validation.
        kept.append(index)
    boundaries = boundaries[kept]
    centers = np.r_[boundaries[0] - 1,
                    boundaries[:-1] + np.diff(boundaries) / 2,
                    boundaries[-1] + 1]
    values = np.column_stack((centers, shared.values[
        shared._rows_at(centers), 1:]))
    return StratifiedProfile(values, boundaries, periodic_layers=layers)


def _shared_preparation(state, common, atomic_model, profile):
    """Integrate a state's density on fields of the averaged optical medium.

    Split the averaged slabs at representable state boundaries, preserving n(z).
    Rebin state reference shares by exact piecewise-constant lookup, not
    interpolation. This lets the existing native crystallinity machinery
    evaluate c*A_state + (1-c)*R_state on the shared fields, including layer
    overrides, while the common reference is subtracted exactly once later.
    """
    shared = common.reference.profile
    if common.reference.continuous is not None or profile.continuous is not None:
        raise NotImplementedError(
            "Shared terrace fields require a layered optical reference; "
            "use state_specific for continuous water references."
        )
    grid = _shared_grid(shared, profile.boundaries)
    centers = grid.values[:, 0]
    state_indices = profile._rows_at(centers)
    reference = state._reference(grid)
    # Stored shares run from ambient to substrate, opposite to profile z.
    indices = (len(profile.values) - 1 - state_indices)[::-1]
    shares = atomic_model.reference_shares[:, indices, :]
    layer_shares = atomic_model.layer_reference_shares[:, indices, :]
    model = replace(
        atomic_model, reference_shares=shares,
        layer_reference_shares=layer_shares,
        decomposition_fingerprint=_hash_arrays(shares, layer_shares),
    )
    return state._prepare_explicit(
        _geometry(common), reference, model,
        common.polarization_i, common.polarization_f, 1e-7, 1e-8,
    )


def _regrid_model(model, profile, centers):
    """Rebin planar density shares exactly, with ambient-first array ordering."""
    indices = (len(profile.values) - 1
               - profile._rows_at(centers))[::-1]
    shares = np.ascontiguousarray(model.reference_shares[:, indices, :])
    layers = np.ascontiguousarray(model.layer_reference_shares[:, indices, :])
    return replace(model, reference_shares=shares, layer_reference_shares=layers,
                   decomposition_fingerprint=_hash_arrays(shares, layers))


class _SharedTerraceBasis:
    """Linear flat-height corrections on one shared field, without state copies.

    For fully ordered dry records, or off specular with fixed layer order,
    the planar state density never enters F_atomic. Evaluate each Film layer
    and termination once, then form complete states with prefix sums. Common
    substrate/Film interference remains in the native amplitude.
    """

    def __init__(self, model, prepared, heights, records):
        target = model.target_surface()
        template = next(r for r in records if r.component_index >= 0
                        and r.component_name == model.surface)
        self.component_index = template.component_index
        self.state = DWBAState(model.coherent_model)
        basis_records = [records[0]]
        self.film_rows = {}
        self.termination_rows = {}
        occupancy = target.underlying_film.unitcell.coherentDomainOccupancy[0]

        def _append(cell, matrix, weight):
            cell = copy.copy(cell)
            # Only scattering occupancy is weighted. Optical fields remain
            # those of the unmodified physical density. Off specular the
            # planar (1-c)*R term vanishes exactly.
            cell.basis = cell.basis.copy()
            cell.basis[:, 6] *= [cell.getLayerCrystallinity(layer)
                                 for layer in cell._crystallinity_labels()]
            cell.coherentDomainMatrix = [target._with_below_translation(matrix, cell)]
            cell.coherentDomainOccupancy = [weight]
            index = len(basis_records)
            basis_records.append(replace(template, cell=cell, record_index=index))
            return index

        for height in range(min(0, int(heights[0]) + 1),
                            max(-1, int(heights[-1])) + 1):
            geometry = target._layer_domain_geometry(height)
            self.film_rows[height] = _append(
                geometry.film_uc, geometry.film_matrix, occupancy)
        for height in heights:
            geometry = target._layer_domain_geometry(int(height))
            surface = _append(geometry.surface_uc, geometry.surface_matrix,
                              target._termination_domain_occupancy[geometry.layer_id])
            reference = _append(geometry.reference_uc, geometry.reference_matrix,
                                -occupancy)
            self.termination_rows[int(height)] = surface, reference
        self.records = tuple(basis_records)
        self.packed = self.state._pack_atomic_records(prepared, self.records)
        # The coherent result already contains the complete substrate. The
        # native finite-record kernel accepts an empty bulk atom list.
        for name in ("bulk_positions", "bulk_atom_index", "bulk_weight",
                     "bulk_repeat_coordinate"):
            self.packed[name] = self.packed[name][:0]

    def _intensity(self, coherent, heights, probabilities, attenuation):
        prepared = coherent.prepared
        shares = np.zeros((len(self.records), len(prepared.reference.n), 2))
        atomic_model = replace(prepared._atomic_model, reference_shares=shares)
        raw_prepared = replace(prepared, _atomic_model=atomic_model)
        atomic, _ = self.state._evaluate_raw(
            raw_prepared, self.records, self.packed, "semi_infinite", attenuation)
        old_surface = sum(part.F_atomic for part in coherent.contributions
                          if part.component_index == self.component_index)
        common = coherent.total_amplitude - coherent.amplitude_prefactor * old_surface
        # Prefixes are anchored at height -1 (the sharp Film boundary).
        prefixes = {-1: np.zeros(prepared.alpha_i.size, dtype=complex)}
        running = prefixes[-1]
        for height in range(0, max(-1, int(heights[-1])) + 1):
            running = running + atomic[self.film_rows[height]]
            prefixes[height] = running
        running = prefixes[-1]
        for height in range(-2, min(-1, int(heights[0])) - 1, -1):
            running = running - atomic[self.film_rows[height + 1]]
            prefixes[height] = running
        intensity = np.zeros(prepared.shape)
        for height, probability in zip(heights, probabilities):
            surface, reference = self.termination_rows[int(height)]
            correction = prefixes[int(height)] + atomic[surface] + atomic[reference]
            amplitude = common + coherent.amplitude_prefactor * correction.reshape(
                prepared.shape)
            intensity += probability * np.abs(amplitude)**2
        return intensity


@dataclass(frozen=True)
class DWBAEnsembleResult:
    """One polarization channel's mixed field intensity, without an amplitude.

    ``field_intensity`` is dimensionless ``|r|^2`` (no normal-flux factor), as
    in DWBAResult. ``amplitude_prefactor`` converts field intensity to an
    effective squared structure factor by dividing by its squared modulus.
    Convolve ``field_intensity`` before that conversion or taking a square
    root. ``reflectivity`` is the flux reflectivity, ``field_intensity``
    times ``flux_factor``, as in DWBAResult. ``coherent_intensity`` and
    ``incoherent_intensity`` are the field-intensity endpoints; the latter is
    None when the shared coherent fast path skips the states. ``prepared``
    describes the common geometry and the first conditional averaged optical reference;
    state-specific optical fields are evaluation-local.
    """

    prepared: object
    field_intensity: object
    amplitude_prefactor: object
    coherent_intensity: object
    incoherent_intensity: object
    optical_reference: str

    @property
    def flux_factor(self):
        """Return ``Re(kappa_f) / Re(kappa_i)``, exactly one on specular points."""
        return _flux_factor(self.prepared)

    @property
    def reflectivity(self):
        """Return the flux reflectivity, ``field_intensity * flux_factor``."""
        return _readonly_result(
            np.asarray(self.field_intensity) * self.flux_factor,
            self.prepared.shape, self.prepared.scalar)


def _check_domain_geometry(first, other):
    """Require the same laboratory beams, incident medium and amplitude units."""
    for a, b in (
        (first.prepared.hkl, other.prepared.hkl),
        (first.prepared.alpha_i, other.prepared.alpha_i),
        (first.prepared.alpha_f, other.prepared.alpha_f),
        (first.prepared.reference.n[0], other.prepared.reference.n[0]),
        (first.amplitude_prefactor, other.amplitude_prefactor),
        (first.flux_factor, other.flux_factor),
    ):
        if np.shape(a) != np.shape(b) or not np.allclose(a, b, rtol=1e-11, atol=1e-14):
            raise ValueError(
                "DWBA domains require common beam geometry and incident medium")


class SurfaceHeightDWBA:
    """DWBA evaluation facade returned by SurfaceHeightDomains.dwba.

    Geometry, orientation, and field-cache controls belong to the wrapped
    crystal's ``dwba`` state. Live terrace records belong to one ``batch``.
    Individual evaluations automatically open and close their own batch.
    A ``ctr_fitting`` scope may retain matching immutable material arrays.
    Each evaluation accepts ``domain_id`` to condition the crystal mixture and
    ``cache_domains=False`` to evaluate fully rebuilt orientation/height stacks.
    """

    _complete = False
    _fresh_parent = None
    _domain_optics = None
    _pose_material = None
    _normal_shift = None

    def __init__(self, model):
        self._model = model
        self._scope = None

    def __getstate__(self):
        # Optimizers deepcopy fitted models. Never copy a live ExitStack or
        # carry its frozen terrace states into a new owner.
        return {"_model": self._model, "_scope": None}

    @property
    def profile(self):
        """Return the crystal-owned edits viewed with this ensemble's optical policy."""
        from .CTRopticalfit import CrystalOpticalProfile

        crystal = self._model.coherent_model
        view = getattr(self, "_profile_view", None)
        if view is None or view._crystal is not crystal:
            self._profile_view = CrystalOpticalProfile(crystal, source=self._model)
        return self._profile_view

    def _pin_material(self, native):
        """Bind cached optical arrays to private, batch-local atomic records."""
        if not self._complete and _dwba_work.get() is not None:
            from ._CTRoptical_snapshot import _fit_atomic_snapshot

            _fit_atomic_snapshot(native._crystal)

    @contextmanager
    def batch(self):
        """Reuse terraces, packing and fields across channels and rods.

        The model must not be mutated inside this scope. Nested scopes share
        the outer snapshot. Private crystals are released at exit, including
        after exceptions; the next batch reads current fitted parameters.
        """
        if self._scope is not None:
            yield self
            return
        crystal = self._model.coherent_model
        if crystal._has_inc_domains():
            with ExitStack() as stack:
                plan = crystal._domain_plan()
                finite_poses = (
                    not self._complete
                    and self._model.target_surface()._has_finite_boundary()
                    and crystal._can_reuse_placement_geometry(
                        plan, self._model._conditional_F2)
                )
                self._scope = {
                    "domain_plan": plan,
                    "children": {},
                    "stack": stack,
                    "pose_material": {} if finite_poses else None,
                    "optics": None
                    if self._complete
                    else {
                        "profiles": {},
                        "fields": OrderedDict(),
                        "blocks": OrderedDict(),
                        "water": OrderedDict(),
                    },
                }
                try:
                    yield self
                finally:
                    self._scope = None
            return
        if crystal._uses_optical_profile():
            from ._CTRoptical_snapshot import _source_groups

            (source,) = _source_groups(self._model)
            average = source.common_crystal.dwba
            try:
                with ExitStack() as stack:
                    # Keep the native snapshots built by the optical inventory
                    # alive for scattering. Both paths use the same detached
                    # material, including the parent of attached water.
                    stack.enter_context(average.batch())
                    self._attach_optics(average)
                    for original in source.states:
                        child = original.crystal.dwba
                        stack.enter_context(child.batch())
                    # Preserve independent inventory and scattering builds for
                    # the explicit cache_domains=False reference calculation.
                    optical = self.profile._freeze(
                        self._model, None, None,
                        dwba_source=None if self._complete else source,
                    )
                    ((group, common, rendered),) = optical._rendered_groups()
                    if group.optical_reference == "shared":
                        common = _shared_grid(common, np.concatenate(
                            [s.propagation.boundaries for s in rendered]))
                    average._profile_selection = optical, group, common, ()
                    self._scope = {
                        "optical": (optical, group, common, rendered, source)
                    }
                    for original, state, edited in zip(
                        source.states, group.states, rendered, strict=True
                    ):
                        child = original.crystal.dwba
                        local = replace(
                            group, optical_reference="single", states=(state,)
                        )
                        grid = (
                            common
                            if group.optical_reference == "shared"
                            else edited.propagation
                        )
                        child._profile_selection = optical, local, grid, (edited,)
                        child._reference_cache = average._reference_cache
                        child._field_cache = average._field_cache
                        child._batch_field_blocks = average._batch_field_blocks
                    yield self
            finally:
                self._scope = None
            return
        if self._model.target_surface()._has_finite_boundary():
            with self._finite_batch():
                yield self
            return
        self._model.validate(forward_model="dwba")
        with ExitStack() as stack:
            native = self._model.coherent_model.dwba
            stack.enter_context(native.batch())
            self._attach_optics(native)
            profiles, reuse = native._batch_profiles, native._batch_reuse
            if self._model.optical_reference == "shared":
                # The shared correction basis already reuses whole amplitudes.
                # Avoid extra keys and scratch for its alternating mean/basis calls.
                native._batch_profiles = None
                native._batch_reuse = False
            self._scope = {"stack": stack}
            try:
                yield self
            finally:
                self._scope = None
                native._batch_profiles, native._batch_reuse = profiles, reuse

    def _selection(self):
        if "selection" not in self._scope:
            model = self._model
            target = model.target_surface()
            candidates = target._profile_candidates()
            low, high, probabilities, *_ = target._height_state_selection(
                candidates, model.exact_layer_count)
            if abs(float(np.sum(probabilities)) - 1) > model.probability_tolerance:
                raise ValueError("Terrace probabilities must sum to one")
            heights = candidates.layer_numbers[low:high + 1]
            active = probabilities > 0
            self._scope["selection"] = heights[active], probabilities[active]
        return self._scope["selection"]

    def _shared_basis(self, prepared, heights):
        # Legacy shared prefix records assume the original material placement.
        # Use fully placed flat records when the parent selected a domain.
        if self._complete or self._model.coherent_model._inc_selection:
            return None
        if "basis_eligibility" not in self._scope:
            native = self._model.coherent_model.dwba
            records, _, _ = native._atomic_model_snapshot()
            target = self._model.target_surface()
            dry = (target.crystallinity_profile is None and all(
                not isinstance(record.cell, WaterModel) for record in records))
            ordered = dry and all(
                all(record.cell.getLayerCrystallinity(layer) == 1
                    for layer in record.cell.crystallinity_layers)
                for record in records)
            self._scope["basis_eligibility"] = dry, ordered, records
        dry, ordered, records = self._scope["basis_eligibility"]
        if not dry or (np.any(prepared.is_specular) and not ordered):
            return None
        if "basis" not in self._scope:
            self._scope["basis"] = _SharedTerraceBasis(
                self._model, prepared, heights, records)
        return self._scope["basis"]

    def _states(self, heights):
        if "states" not in self._scope:
            native = self._model.coherent_model.dwba
            if native._batch_profiles is None:
                native._batch_profiles = {}
            states = []
            for height in heights:
                model = self._model
                if self._complete:
                    model = copy.copy(model)
                    model._coherent_model = self._fresh_height_parent()
                    if model.coherent_model.enable_uc_stacking:
                        model.coherent_model.apply_stacking()
                state = _flat_crystal(model, height).dwba
                self._scope["stack"].enter_context(state.batch())
                if not self._complete:
                    state._batch_profiles = (
                        self._model.coherent_model.dwba._batch_profiles)
                state._batch_reuse = (
                    not self._complete and self._model.coherent_model.dwba._batch_reuse)
                # These private crystals form reference cycles with their
                # DWBAState. Release large field tables at scope exit rather
                # than waiting for cyclic GC during later fit proposals.
                self._scope["stack"].callback(state.clear_cache)
                self._pin_material(state)
                _, atomic, profile = state._atomic_model_snapshot()
                states.append((state, atomic, profile))
            self._scope["states"] = states
        return self._scope["states"]

    def _shared_states(self, common, states):
        native = self._model.coherent_model.dwba
        key = ("shared", common.reference.slab_skip_rtol)
        if key not in self._scope:
            profile = common.reference.profile
            if common.reference.continuous is not None or any(
                p.continuous is not None for _, _, p in states
            ):
                raise NotImplementedError(
                    "Shared terrace fields require a layered optical reference; "
                    "use state_specific for continuous water references.")
            grid = _shared_grid(profile, np.concatenate(
                [p.boundaries for _, _, p in states]))
            centers = grid.values[:, 0]
            reference = native._reference(grid)
            atomic = _regrid_model(common._atomic_model, profile, centers)
            models = [_regrid_model(m, p, centers) for _, m, p in states]
            self._scope[key] = reference, atomic, models
        reference, atomic, models = self._scope[key]
        shared = native._prepare_explicit(
            _geometry(common), reference, atomic,
            common.polarization_i, common.polarization_f, 1e-7, 1e-8)
        for (state, _, _), atomic in zip(states, models):
            yield state, replace(
                shared, crystal_identity=id(state._crystal),
                bulk_identity=id(state._crystal.uc_bulk), _atomic_model=atomic)

    def _trace_height(self, trace, height, action, reason):
        if trace is not None:
            trace(DomainEvent(self._model.coherent_model._inc_selection,
                              self._model.surface, action, reason, height=int(height)))

    def _state_intensities(self, coherent, attenuation, trace=None):
        model = self._model
        prepared = coherent.prepared
        heights, probabilities = self._selection()
        if model.optical_reference == "shared":
            basis = self._shared_basis(prepared, heights)
            if basis is not None:
                if trace is not None:
                    for height in heights:
                        self._trace_height(
                            trace, height, "compute", "shared terrace basis")
                return coherent.field_intensity, basis._intensity(
                    coherent, heights, probabilities, attenuation)
        states = self._states(heights)
        if model.optical_reference == "shared":
            preparations = self._shared_states(prepared, states)
        else:
            preparations = ((state, state._prepare_geometry(
                _geometry(prepared), polarization_i=prepared.polarization_i,
                polarization_f=prepared.polarization_f, geometry_rtol=1e-7,
                geometry_atol=1e-8, cache=False)) for state, _, _ in states)
        amplitude_sum = np.zeros(prepared.shape, dtype=complex)
        incoherent = np.zeros(prepared.shape, dtype=float)
        prefactor = coherent.amplitude_prefactor
        reference_amplitude = coherent.F_reference
        for height, probability, (state, state_prepared) in zip(
            heights, probabilities, preparations
        ):
            self._trace_height(
                trace, height, "complete" if self._complete else "compute",
                "flat terrace on its optical reference")
            result = state.evaluate_prepared(
                state_prepared, bulk_attenuation=attenuation)
            phase = _phase_to(state_prepared, prepared)
            if model.optical_reference == "shared":
                amplitude = coherent.unperturbed_amplitude + prefactor * (
                    result.F_atomic * phase - reference_amplitude)
            else:
                amplitude = result.total_amplitude * phase
            amplitude_sum += probability * amplitude
            incoherent += probability * np.abs(amplitude)**2
        coherent_intensity = (coherent.field_intensity
                              if model.optical_reference == "shared"
                              else np.abs(amplitude_sum)**2)
        return coherent_intensity, incoherent

    def _fresh_height_parent(self):
        if self._fresh_parent is not None:
            return self._fresh_parent()
        return copy.deepcopy(self._model.coherent_model)

    def _evaluate(self, method, args, kwargs):
        kwargs = dict(kwargs)
        if not kwargs.pop("cache_domains", True):
            # Start outside any retained batch. Build each signed height afresh,
            # including its selected material, optics and native wave fields.
            model = self._model
            source = model.coherent_model
            if not source._has_inc_domains():
                from ._CTRsurface_states import _copy_geometry
                model = copy.copy(model)
                model._coherent_model = copy.deepcopy(source, {id(source.dwba): None})
                _copy_geometry(source, model.coherent_model)
            fresh = SurfaceHeightDWBA(model)
            fresh._complete = True
            kwargs["cache"] = False
            token = _dwba_work.set(None)
            try:
                return fresh._evaluate(method, args, kwargs)
            finally:
                _dwba_work.reset(token)
        single = self._scope is None
        with self.batch():
            selection = kwargs.pop("domain_id", None)
            if "domain_plan" in self._scope:
                return self._evaluate_domains(method, args, kwargs, selection)
            if selection is not None:
                self._model.coherent_model._domain_plan().select(selection)
            native = self._model.coherent_model.dwba
            previous = native._batch_reuse
            if single:
                # A standalone channel has no later request to reuse finite
                # sums or assembled fields; still share profiles across heights.
                native._batch_reuse = False
            try:
                return self._evaluate_in_batch(method, args, kwargs)
            finally:
                native._batch_reuse = previous

    def _attach_optics(self, native):
        """Share fingerprint-keyed optical work inside one immutable domain batch."""
        if self._domain_optics is not None:
            native._batch_profiles = self._domain_optics["profiles"]
            native._batch_field_blocks = self._domain_optics["blocks"]
            native._field_cache = self._domain_optics["fields"]
            native._domain_water_cache = self._domain_optics["water"]

    def _conditional_crystal(self, ids):
        source = self._model.coherent_model
        material = self._scope["pose_material"]
        if material is None:
            return source._materialize_inc(ids)
        if "crystal" not in material:
            material["crystal"] = source._materialize_inc(ids)
            return material["crystal"]
        # A finite planner detaches its material before stacking. These crystal
        # views only select a new external placement and keep their own DWBAState.
        from ._CTRsurface_states import _copy_geometry
        crystal = copy.copy(material["crystal"])
        crystal._dwba_state = None
        crystal._inc_selection = ids
        crystal._selected_placements = source._selection_placements(set(ids))
        _copy_geometry(source, crystal)
        return crystal

    def _evaluate_domains(self, method, args, kwargs, selection):
        """Reduce the conditional terrace endpoints over crystal orientations."""
        scope = self._scope
        fit_endpoints = kwargs.pop("_fit_endpoints", None)
        first = None
        totals = {}
        # Only the current ray block and polarization may consume these values.
        common = {}
        for ids, probability in scope["domain_plan"].select(selection):
            if ids not in scope["children"]:
                # The parent plan has already selected a complete joint ID.
                # Avoid enumerating it a second time when pinning material.
                crystal = self._conditional_crystal(ids)
                wrapper = copy.copy(self._model)
                wrapper._coherent_model = crystal
                child = SurfaceHeightDWBA(wrapper)
                child._pose_material = scope["pose_material"]
                child._domain_optics = scope["optics"]
                if self._complete:
                    crystal.dwba.clear_cache()
                    child._complete = True
                    source = self._model.coherent_model
                    child._fresh_parent = lambda ids=ids: source._materialize_inc(ids)
                scope["stack"].enter_context(child.batch())
                scope["children"][ids] = child
            child = scope["children"][ids]
            if child._normal_shift is None:
                result = child._evaluate_in_batch(method, args, kwargs)
            else:
                result = child._evaluate_finite_in_batch(
                    method, args, kwargs,
                    common=common.setdefault(child._normal_shift, {}))
            if first is None:
                first = result
            else:
                _check_domain_geometry(first, result)
            # The selected orientation already combined heights on its own
            # common phase plane. Populations now weight conditional intensities.
            if fit_endpoints is not None:
                # Preserve this summation order when remixing a fitted fraction.
                fit_endpoints.append((probability, result.coherent_intensity,
                                      result.incoherent_intensity))
            endpoints = (
                "field_intensity", "coherent_intensity", "incoherent_intensity")
            for name in endpoints:
                value = getattr(result, name)
                if value is not None:
                    totals[name] = (totals.get(name, 0.)
                                    + probability * np.asarray(value))
        prepared = first.prepared
        frozen = {name: _readonly_result(value, prepared.shape, prepared.scalar)
                  for name, value in totals.items()}
        return replace(first, **frozen)

    def _evaluate_in_batch(self, method, args, kwargs):
        if "optical" in self._scope:
            return self._evaluate_profile(method, args, kwargs)
        if self._model.target_surface()._has_finite_boundary():
            return self._evaluate_finite_in_batch(method, args, kwargs)
        return self._evaluate_terraces_in_batch(method, args, kwargs)

    def _evaluate_profile(self, method, args, kwargs):
        """Mix the conditional amplitudes on a common phase plane."""
        from ._CTRoptical_dwba import _planar_contrast

        _, group, common_grid, rendered, source = self._scope["optical"]
        kwargs = dict(kwargs)
        attenuation = kwargs.pop("bulk_attenuation", 0.0)
        if kwargs.pop("bulk_mode", "semi_infinite") != "semi_infinite":
            raise ValueError("Terrace intensities require semi_infinite bulk mode")
        trace = kwargs.pop("trace", None)
        average = source.common_crystal.dwba
        common = getattr(average, method)(*args, **kwargs)
        shared = group.optical_reference == "shared"
        mean = (
            average.evaluate_prepared(common, bulk_attenuation=attenuation)
            if shared
            else None
        )
        if shared:
            # Only the local deviation from the mean optical edit scatters.
            # The difference between the parent's atomic slab boundaries
            # and the terrace average is not an edit, even at zero strength.
            z = common_grid.z
            mass = sum(s.probability for s in group.states)
            mean_edit = sum(
                (s.probability / mass) * r.extra_optics[r.total._rows_at(z)]
                for s, r in zip(group.states, rendered, strict=True)
            )
        amplitudes = np.zeros(common.shape, dtype=complex)
        intensities = np.zeros(common.shape)
        for original, state, edited in zip(
            source.states, group.states, rendered, strict=True
        ):
            native = original.crystal.dwba
            prep = native._prepare_geometry(
                _geometry(common),
                polarization_i=common.polarization_i,
                polarization_f=common.polarization_f,
                geometry_rtol=1e-7,
                geometry_atol=1e-8,
                cache=kwargs.get("cache", True),
            )
            self._trace_height(
                trace, state.state_id, "compute", "crystal-owned profile"
            )
            result = native.evaluate_prepared(prep, bulk_attenuation=attenuation)
            phase = _phase_to(prep, common)
            if shared:
                extra = edited.extra_optics[edited.total._rows_at(z)] - mean_edit
                smooth = _planar_contrast(native, prep, extra)
                field = mean.unperturbed_amplitude + mean.amplitude_prefactor * (
                    (result.F_atomic + smooth) * phase - mean.F_reference
                )
            else:
                field = result.total_amplitude * phase
            amplitudes += state.probability * field
            intensities += state.probability * abs(field) ** 2
        coherent = mean.field_intensity if shared else abs(amplitudes) ** 2
        fraction = group.incoherent_fraction

        def freeze(value):
            return _readonly_result(value, common.shape, common.scalar)

        return DWBAEnsembleResult(
            common,
            freeze((1 - fraction) * coherent + fraction * intensities),
            _amplitude_prefactor(common),
            freeze(coherent),
            freeze(intensities),
            group.optical_reference,
        )

    def _evaluate_terraces_in_batch(self, method, args, kwargs):
        model = self._model
        fraction = model._validated_fraction()
        kwargs = dict(kwargs)
        bulk_mode = kwargs.pop("bulk_mode", "semi_infinite")
        if bulk_mode != "semi_infinite":
            raise ValueError("Terrace intensities require semi_infinite bulk mode")
        attenuation = kwargs.pop("bulk_attenuation", 0.0)
        trace = kwargs.pop("trace", None)
        native = model.coherent_model.dwba
        prepared = getattr(native, method)(*args, **kwargs)
        coherent = native.evaluate_prepared(prepared, bulk_attenuation=attenuation)
        coherent_intensity = coherent.field_intensity
        incoherent = None
        if (fraction != 0 or self._complete
                or model.optical_reference == "state_specific"):
            coherent_intensity, incoherent = self._state_intensities(
                coherent, attenuation, trace)
        intensity = (coherent_intensity if incoherent is None else
                     (1 - fraction) * coherent_intensity + fraction * incoherent)
        if not np.all(np.isfinite(intensity)) or np.any(intensity < 0):
            raise ValueError("Terrace DWBA intensity must be finite and nonnegative")

        def _freeze(value):
            return (None if value is None else _readonly_result(
                value, prepared.shape, prepared.scalar))

        return DWBAEnsembleResult(
            prepared, _freeze(intensity), coherent.amplitude_prefactor,
            _freeze(coherent_intensity), _freeze(incoherent),
            model.optical_reference)

    def evaluate(self, h, k, l, *, domain_id=None, cache_domains=True,  # noqa: E741
                 **kwargs):
        """Evaluate configured hkl (r.l.u.) and optionally condition on domain IDs."""
        return self._evaluate("prepare", (h, k, l), dict(
            kwargs, domain_id=domain_id, cache_domains=cache_domains))

    def evaluate_from_glancing(self, h, k, alpha_i, alpha_f, *, domain_id=None,
                               cache_domains=True, **kwargs):
        """Evaluate h, k in r.l.u. and glancing angles in radians."""
        return self._evaluate(
            "prepare_from_glancing", (h, k, alpha_i, alpha_f),
            dict(kwargs, domain_id=domain_id, cache_domains=cache_domains))

    def evaluate_from_vlieg(self, alpha, delta, gamma, omega, chi, phi, *,
                            domain_id=None, cache_domains=True, **kwargs):
        """Evaluate six measured Vlieg angles in radians."""
        return self._evaluate(
            "prepare_from_vlieg", (alpha, delta, gamma, omega, chi, phi),
            dict(kwargs, domain_id=domain_id, cache_domains=cache_domains))

    def _polarized(self, evaluator, args, s_fraction, outgoing, kwargs):
        native = self._model.coherent_model.dwba
        with self.batch():
            return native._polarization_reflectivity(
                evaluator, args, s_fraction=s_fraction, outgoing=outgoing,
                kwargs=kwargs)

    def polarization_reflectivity(
        self, h, k, l, *, s_fraction=1.0, outgoing="unanalysed", **kwargs  # noqa: E741
    ):
        """Sum incident/exit channel intensities at hkl in r.l.u."""
        return self._polarized(
            self.evaluate, (h, k, l), s_fraction, outgoing, kwargs)

    def polarization_reflectivity_from_glancing(
        self, h, k, alpha_i, alpha_f, *, s_fraction=1.0,
        outgoing="unanalysed", **kwargs
    ):
        """Sum channels using glancing angles in radians and h, k in r.l.u."""
        return self._polarized(self.evaluate_from_glancing,
                               (h, k, alpha_i, alpha_f),
                               s_fraction, outgoing, kwargs)

    def polarization_reflectivity_from_vlieg(
        self, alpha, delta, gamma, omega, chi, phi, *, s_fraction=1.0,
        outgoing="unanalysed", **kwargs
    ):
        """Sum channels using six Vlieg angles in radians."""
        return self._polarized(self.evaluate_from_vlieg,
                               (alpha, delta, gamma, omega, chi, phi),
                               s_fraction, outgoing, kwargs)

    @contextmanager
    def _finite_batch(self):
        """Hold one immutable material snapshot across channels and rods."""
        if self._scope is not None:
            yield self
            return
        crystal = self._model.coherent_model
        material = self._pose_material
        if (material is not None and "snapshot" in material
                and material["snapshot"][0]._accepts_placement(crystal)):
            template, indices, probabilities, certificate = material["snapshot"]
            path = template._with_placement(crystal)
        else:
            path, indices, probabilities, certificate = self._model._snapshot()
            if material is not None and path._accepts_placement(crystal):
                material["snapshot"] = path, indices, probabilities, certificate
        if material is not None and path._accepts_placement(crystal):
            # For a common rigid planar pose, the height distribution and all
            # one-dimensional optical profiles depend only on its normal shift.
            rotation, shift = crystal._selected_placements.get(
                self._model.surface, (np.eye(3), np.zeros(3)))
            bulk = crystal.uc_bulk
            basis = crystal.dwba.orientation @ bulk.B_mat @ bulk.refHKLTransform
            operation = (basis @ rotation @ np.linalg.inv(basis)).T
            if np.allclose(operation[2], [0., 0., 1.], rtol=0., atol=1e-12):
                self._normal_shift = float(crystal.dwba._lab_shift(shift)[2])
        self._scope = dict(path=path, indices=indices, probabilities=probabilities,
                           certificate=certificate, states={})
        try:
            self._scope["average"] = path.averaged_crystal(indices, probabilities)
            with ExitStack() as stack:
                average = self._scope["average"].dwba
                stack.callback(average.clear_cache)
                stack.enter_context(average.batch())
                self._attach_optics(average)
                self._pin_material(average)
                for index, probability in zip(indices, probabilities):
                    if not probability:
                        continue
                    selected_path = path
                    if self._complete:
                        selected_path = self._fresh_height_parent()._surface_state_plan(
                            self._model.surface)
                    state = selected_path.state(int(index)).crystal.dwba
                    self._scope["states"][int(index)] = state
                    stack.callback(state.clear_cache)
                    stack.enter_context(state.batch())
                    # The native cache keys contain the complete cell optics.
                    # Ownership lasts only for this immutable ensemble batch.
                    if self._complete:
                        state._batch_reuse = False
                    else:
                        state._batch_profiles = average._batch_profiles
                        self._attach_optics(state)
                        self._pin_material(state)
                yield self
        finally:
            self._scope = None

    def _finite_shared_prepared(self, prepared):
        """Rebin all atomic models once and share the union-grid wavefields."""
        average = self._scope["average"].dwba
        union = self._scope.get("union")
        fingerprint = prepared.reference.fingerprint
        if union is None or union[0] != fingerprint:
            models = {index: state._atomic_model_snapshot()[1:]
                      for index, state in self._scope["states"].items()}
            _, atomic, profile = average._atomic_model_snapshot()
            if (prepared.reference.continuous is not None
                    or any(p.continuous is not None for _, p in models.values())):
                raise NotImplementedError(
                    "Shared dissolution fields require a layered optical reference")
            from .CTRopticalfit import _average_terraces

            grid = _average_terraces(prepared.reference.profile, [
                (probability, models[int(index)][1])
                for index, probability in zip(
                    self._scope["indices"], self._scope["probabilities"]
                ) if probability
            ])
            atomic = _regrid_model(atomic, profile, grid.values[:, 0])
            rebinned = {index: _regrid_model(model, p, grid.values[:, 0])
                        for index, (model, p) in models.items()}
            union = fingerprint, average._reference(grid), atomic, rebinned
            self._scope["union"] = union
            self._scope.pop("shared_prepared", None)
        cached = self._scope.get("shared_prepared")
        if cached is None or cached[0] is not prepared:
            common = average._prepare_explicit(
                _geometry(prepared), union[1], union[2],
                prepared.polarization_i, prepared.polarization_f, 1e-7, 1e-8)
            # Keep one ray block, not an unbounded cache of full preparations.
            self._scope["shared_prepared"] = prepared, common
        return self._scope["shared_prepared"][1], union[3]

    def _evaluate_finite_in_batch(self, method, args, kwargs, *, common=None):
        kwargs = dict(kwargs)
        if kwargs.pop("bulk_mode", "semi_infinite") != "semi_infinite":
            raise ValueError("Dissolution protects a semi-infinite bulk")
        attenuation = kwargs.pop("bulk_attenuation", 0.)
        trace = kwargs.pop("trace", None)
        cache_prepared = bool(kwargs.get("cache", True))
        average = self._scope["average"].dwba
        shared = self._model.optical_reference == "shared"
        # The state-specific path needs the average only for the common rays,
        # prefactor and phase plane. Its atomic amplitude is never evaluated.
        reusable = common is not None and not shared
        if reusable and "prepared" in common:
            prepared = common["prepared"]
        else:
            prepared = getattr(average, method)(*args, **kwargs)
            if reusable:
                common["prepared"] = prepared
        if shared:
            prepared, models = self._finite_shared_prepared(prepared)
            coherent = average.evaluate_prepared(prepared,
                                                 bulk_attenuation=attenuation)
        prefactor = _amplitude_prefactor(prepared)
        amplitude_sum = np.zeros(prepared.shape, dtype=complex)
        incoherent = np.zeros(prepared.shape, dtype=float)
        for index, probability in zip(self._scope["indices"],
                                      self._scope["probabilities"]):
            if not probability:
                continue
            state = self._scope["states"][int(index)]
            # No finite solid survives at this front. A passive substrate and
            # laterally uniform water with the same z placement have exactly
            # the same field for every certified planar orientation.
            exhausted = (reusable and all(type(c) is WaterModel
                                          for c in state._crystal.uc_surface_list))
            if exhausted and int(index) in common:
                self._trace_height(trace, index, "reuse", "unchanged exposed substrate")
                field = common[int(index)]
                amplitude_sum += probability * field
                incoherent += probability * np.abs(field)**2
                continue
            if shared:
                # Every state has the same bulk frame and all-state union grid.
                # Only its native record decomposition and owner tokens differ.
                state_prepared = replace(
                    prepared, crystal_identity=id(state._crystal),
                    bulk_identity=id(state._crystal.uc_bulk),
                    _atomic_model=models[int(index)])
            else:
                state_prepared = state._prepare_geometry(
                    _geometry(prepared), polarization_i=prepared.polarization_i,
                    polarization_f=prepared.polarization_f, geometry_rtol=1e-7,
                    geometry_atol=1e-8, cache=cache_prepared)
            self._trace_height(
                trace, index, "complete" if self._complete else "compute",
                "materialized finite terrace")
            result = state.evaluate_prepared(state_prepared,
                                             bulk_attenuation=attenuation)
            phase = _phase_to(state_prepared, prepared)
            field = (coherent.unperturbed_amplitude + prefactor
                     * (result.F_atomic*phase - coherent.F_reference)
                     if shared else result.total_amplitude*phase)
            if exhausted:
                common[int(index)] = field
            amplitude_sum += probability*field
            incoherent += probability*np.abs(field)**2
        coherent_intensity = (coherent.field_intensity if shared
                              else np.abs(amplitude_sum)**2)
        fraction = self._model._validated_fraction()
        intensity = (1-fraction)*coherent_intensity + fraction*incoherent
        if not np.all(np.isfinite(intensity)) or np.any(intensity < 0):
            raise ValueError(
                "Dissolution DWBA intensity must be finite and nonnegative")

        def freeze(value):
            return _readonly_result(value, prepared.shape, prepared.scalar)

        return DWBAEnsembleResult(
            prepared, freeze(intensity), prefactor,
            freeze(coherent_intensity), freeze(incoherent),
            self._model.optical_reference)
