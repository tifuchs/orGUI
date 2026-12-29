"""Fit additive, laterally averaged material on a frozen CTR optical model."""

from __future__ import annotations

import copy
import hashlib
import pickle
from dataclasses import dataclass, replace
from functools import partial

import numpy as np

from . import CTRoptics
from ._CTRfit_cache import _dwba_crystal_key, _dwba_work
from ._CTRoptical_contacts import _analytical_profile, _contacts
from ._CTRoptical_liquid import LiquidDisplacement, attached_water_growth
from ._CTRoptical_modifiers import FilmGain, Layer, OpticalModifierParameters
from ._CTRoptical_snapshot import (
    _TerraceCache, _film_material, _material_sources, _terrace_token, freeze_model,
)
from ._CTRoptical_stack import _stack_groups
from ._CTRslabs import _slab_rtol, _width, get_default_slab_size, slab_skipping


@dataclass(frozen=True)
class LayerTerrace:
    """Local layer before multiplication by the joint area weight.

    Positions are in Å relative to the anchor, except for the absolute
    ``anchor_height``. Densities integrated over depth are in e/Å².
    ``outer_parameter`` is the Maxwell parameter L or the erf midpoint.
    Undefined quantities, e.g. an absent edge, are ``None``.
    """

    domain_id: tuple
    state_id: object
    anchor_height: float
    weight: float
    outer_position: float | None
    outer_parameter: float | None
    areal_density: float
    equivalent_thickness: float | None
    below_areal_density: float
    minimum_areal_density: float
    minimum_outer_position: float | None


@dataclass(frozen=True)
class LayerSummary:
    """Resolved size and area-weighted inventory for one optical layer."""

    size_parameter: str
    terraces: tuple[LayerTerrace, ...]

    @property
    def areal_density(self) -> float:
        """Return the added electron count in e/Å² of the whole specimen."""
        return sum((t.weight * t.areal_density for t in self.terraces), 0.0)

    @property
    def feasibility_margin(self) -> float | None:
        """Return the smallest local excess above the lower size limit.

        For either geometry input this is the outer height margin in Å.
        For either amount input it is the inventory margin in e/Å².
        Return None if no terrace has a corresponding limit.
        """
        if self.size_parameter in ("thickness", "outer_position"):
            margins = (
                t.outer_position - t.minimum_outer_position for t in self.terraces
                if t.minimum_outer_position is not None and t.outer_position is not None
            )
        else:
            margins = (t.areal_density - t.minimum_areal_density for t in self.terraces)
        return min(margins, default=None)


@dataclass(frozen=True)
class RenderedState:
    """Optics of one physical state, with its joint footprint probability."""

    domain_id: tuple
    state_id: object
    probability: float
    baseline: CTRoptics.StratifiedProfile
    total: CTRoptics.StratifiedProfile
    extra_rho: np.ndarray
    extra_optics: np.ndarray
    phase_origin: float
    water_delta_rho: np.ndarray
    propagation: CTRoptics.StratifiedProfile


def _grid(edges, original=()):
    """Keep the frozen interfaces when two edges have no useful intervening slab."""
    base = np.asarray(original, dtype=float)
    all_edges = np.unique(np.concatenate([base, *edges]))
    # Independent state assembly can put nominally coincident interfaces one
    # ulp apart. A native slab needs a representable center strictly inside.
    if len(all_edges) > 1:
        close = np.diff(all_edges) <= 8 * np.spacing(
            np.maximum(1.0, np.maximum(np.abs(all_edges[:-1]), np.abs(all_edges[1:])))
        )
        if np.any(close):
            starts = np.r_[0, np.flatnonzero(~close) + 1]
            # Keep all original edges in a cluster, or its first edge if
            # none were original. Most clusters contain only one edge.
            keep = np.isin(all_edges, base)
            keep[starts] |= ~np.logical_or.reduceat(keep, starts)
            all_edges = all_edges[keep]
    z = np.r_[
        all_edges[0] - max(1.0, abs(all_edges[0]) * 1e-12),
        all_edges[:-1] + 0.5 * np.diff(all_edges),
        all_edges[-1] + max(1.0, abs(all_edges[-1]) * 1e-12),
    ]
    return all_edges, z


def _readonly(array):
    array.setflags(write=False)
    return array


def _profile(z, optics, edges, periodic_layers=0):
    return CTRoptics.StratifiedProfile(
        _readonly(np.column_stack([z, optics])),
        _readonly(edges),
        periodic_layers=periodic_layers,
    )


def _propagation_profile(total, baseline):
    """Avoid creating an absorbing incident flight path from ambient padding.

    Preserve the original reference plane. The inventory grid can extend far
    into the liquid for a broad, very dilute distribution of growth heights.
    Its unresolved outer cells have the same optical index as the ambient.
    """
    top = baseline.boundaries[-1]
    if total.beta[-1] == 0.0 or total.boundaries[-1] <= top:
        return total
    n = (1.0 - total.delta) - 1j * total.beta
    padding = np.abs(n - n[-1]) <= np.spacing(abs(n[-1]))
    last_contrast = np.flatnonzero(~padding[:-1])
    keep = np.searchsorted(total.boundaries, top, side="right")
    if last_contrast.size:
        keep = max(keep, int(last_contrast[-1]) + 1)
    if keep == len(total.boundaries):
        return total
    edges = total.boundaries[:keep]
    z = np.r_[total.z[:keep], edges[-1] + max(1.0, abs(edges[-1]) * 1e-12)]
    return _profile(
        z,
        np.vstack([total.values[:keep, 1:], total.values[-1:, 1:]]),
        edges,
        total.periodic_layers,
    )


def _identity(profile):
    # Solver and phase depend on the true boundaries and optical constants.
    continuous = profile.continuous
    return (
        profile.periodic_layers,
        profile.boundaries.tobytes(),
        profile.values[:, 1:].tobytes(),
        continuous.fingerprint if continuous is not None else None,
        profile.analytic_s.continuous.fingerprint if profile.analytic_s else None,
    )


def _angle_key(angles):
    """Key float64 angles in radians, reusing a complete immutable buffer."""
    data = angles.base
    # A read-only view alone is insufficient: its owner may still be writable.
    # Slices and reversed grids must also keep their own order and extent.
    if type(data) is bytes and angles.flags.c_contiguous and len(data) == angles.nbytes:
        return angles.shape, data
    return angles.shape, angles.tobytes()


def _state_key(state):
    films = tuple(
        (
            name,
            film.rho.tobytes(),
            film.delta_beta.tobytes(),
            tuple(film.material_optics),
            film.material_density,
            film.top,
            film.bottom,
            tuple(film.growth_heights),
            tuple(film.growth_weights),
            film.terrace_indices,
        )
        for name, film in sorted(state.films.items())
    )
    water = state.water
    if water is not None:
        water = (
            water.attached_film,
            water.delta_beta.tobytes(),
            water.rho.tobytes(),
            water.placement_heights.tobytes(),
            water.probabilities.tobytes(),
            water.local_edges.tobytes(),
            water.local_values.tobytes(),
        )
    return _identity(state.profile), state.surface_z, films, water


def _render_state(state, modifiers, step, stacks, attachment, contacts):
    baseline = state.profile
    pieces = [
        piece for mod in modifiers if isinstance(mod, FilmGain)
        for piece in mod.additions(state)
    ]
    for stack in stacks:
        for placed in stack:
            pieces.extend(placed.additions())
    gains = [
        (state.films[m.name], m.basis[0])
        for m in modifiers
        if isinstance(m, FilmGain) and m.basis[0] and np.any(state.films[m.name].rho)
    ]
    liquid = (
        LiquidDisplacement(state, modifiers, attachment=attachment, stacks=stacks)
        if state.water is not None else None
    )
    wet_edges = list(liquid.edges(step)) if liquid is not None else []
    if not pieces and not gains and not wet_edges:
        return (
            baseline,
            _readonly(np.zeros(len(baseline.z))),
            _readonly(np.zeros_like(baseline.values[:, 1:])),
            _readonly(np.zeros(len(baseline.z))),
        )
    grids = [*(shape.edges(step) for shape, _, _ in pieces), *wet_edges]
    if contacts:
        grids.append([contact[0] for contact in contacts])
    edges, z = _grid(grids, baseline.boundaries)
    if baseline.periodic_layers:
        edges, _ = baseline._extend_bulk_grid(edges)
        edges, z = _grid([], edges)
    row = baseline._rows_at(z)
    rho = np.zeros(len(z))
    optical = np.zeros((len(z), 2))
    for film, gain in gains:
        rho += gain * film.rho[row]
        optical += gain * film.delta_beta[row]
    for shape, density, optics in pieces:
        added = density * shape.averages(edges)
        rho[1:-1] += added
        optical[1:-1] += added[:, None] * optics
    liquid_rho = np.zeros(len(z))
    if liquid is not None and (wet_edges or liquid.contact is not None):
        change = liquid.difference(edges, z, row)
        optical += change[:, :2]
        liquid_rho = change[:, 2]
    return (
        _profile(
            z, baseline.values[row, 1:] + optical, edges, baseline.periodic_layers
        ),
        _readonly(rho),
        _readonly(optical),
        _readonly(liquid_rho),
    )


def _native_with_edits(native, baseline, total, *, shared_states=()):
    """Propagate the original water reference plus the signed slab-profile edit."""
    spec = native.continuous
    if total is baseline:
        return native
    if spec is None:
        return total
    if shared_states:
        # Native water already averages the physical placements. Remove
        # precisely the frozen water in the terrace totals before restoring
        # that continuous reference. Keep the parent solid subtraction so
        # the signed edit also corrects any displaced termination planes.
        solid = np.delete(spec.shares, spec.water_index, axis=0).sum(axis=0)
        reference = solid[native._rows_at(total.z)]
        mass = sum(s.probability for s in shared_states)
        for state in shared_states:
            rows = state.profile._rows_at(total.z)
            reference += (state.probability / mass) * state.water.delta_beta[rows]
    else:
        reference = baseline.values[baseline._rows_at(total.z), 1:]
    delta = total.values[:, 1:] - reference
    jumps = np.any(np.diff(delta, axis=0) != 0, axis=1)
    if not np.any(jumps):
        return native
    edges, z = _grid([total.boundaries[jumps]], native.boundaries)
    edges, layers = native._extend_bulk_grid(edges)
    edges, z = _grid([], edges)
    rows = native._rows_at(z)
    extra = delta[total._rows_at(z)]
    optical = native.values[rows, 1:] + extra
    changes = dict(
        boundaries=edges,
        shares=spec.shares[:, rows],
        periodic_layers=layers,
        fingerprint=spec.fingerprint
        + hashlib.blake2b(edges.tobytes() + extra.tobytes(), digest_size=20).digest(),
    )
    if hasattr(spec, "widths"):
        widths = np.zeros_like(edges)
        widths[np.searchsorted(edges, native.boundaries)] = spec.widths
        changes["widths"] = widths
    else:
        # The continuous solver evaluates the original physical water at z;
        # solid additions and displaced water are cell-averaged changes.
        changes["optical_overlay"] = extra[:, 0] + 1j * extra[:, 1]
        index = np.sqrt(spec.epsilon(z))
        optical[1:-1] = (
            np.column_stack([1 - index.real, -index.imag])[1:-1] + extra[1:-1]
        )
    grid = _profile(z, optical, edges, layers)
    return replace(grid, continuous=replace(spec, values=grid.values, **changes))


def _average_terraces(parent, profiles):
    """Average (weight, profile) pairs at common physical heights in Å."""
    # The parent can place a termination at a different height from its
    # terraces. Retain its interfaces for DWBA's atomic reference shares,
    # but merge roundoff duplicates outside the repeating bulk cell.
    layers = parent.periodic_layers
    cell = parent.boundaries[:layers + 1] if layers else ()
    edges, z = _grid([parent.boundaries, *(p.boundaries for _, p in profiles)], cell)
    if layers:
        edges, layers = parent._extend_bulk_grid(edges)
        edges, z = _grid([edges], edges[:layers + 1])

    # Include terraces without a local edit. The outer domain probability
    # is applied separately to intensities.
    optical = np.zeros((len(z), 2))
    mass = sum(weight for weight, _ in profiles)
    for weight, total in profiles:
        optical += (weight / mass) * total.values[total._rows_at(z), 1:]
    return _propagation_profile(_profile(z, optical, edges, layers), parent)


def _shared_profile(group, states):
    """Use the same conditional average at zero and nonzero edit strength."""
    return _average_terraces(group.common, [
        (physical.probability, state.total)
        for physical, state in zip(group.states, states, strict=True)
    ])


def _common_profile(group, states):
    if group.optical_reference == "single":
        return states[0].propagation
    if group.optical_reference == "shared":
        return _shared_profile(group, states)
    edited = [
        (s, st.probability)
        for s, st in zip(states, group.states)
        if s.total is not s.baseline and np.any(s.extra_optics)
    ]
    if not edited:
        return group.common

    edges, z = _grid([s.total.boundaries for s, _ in edited], group.common.boundaries)
    if group.common.periodic_layers:
        edges, _ = group.common._extend_bulk_grid(edges)
        edges, z = _grid([], edges)
    optical = group.common.values[group.common._rows_at(z), 1:].copy()
    for state, weight in edited:
        optical += (
            weight * state.extra_optics[np.searchsorted(state.total.boundaries, z)]
        )
    return _propagation_profile(
        _profile(z, optical, edges, group.common.periodic_layers), group.common
    )


class OpticalProfileModel(OpticalModifierParameters):
    """Frozen crystal optics plus directly fitted excess electron density.

    Use :meth:`from_model` to preserve the fitted crystal's domain and height
    populations. Lengths in the modifier API are Angstrom, density is e/Å³.
    """

    has_coherent_amplitude = False

    def __init__(self, snapshot, *, slice_width=None, slab_skip_rtol=None):
        self._slab_skip_rtol = (
            None if slab_skip_rtol is None else _slab_rtol(slab_skip_rtol)
        )
        self.snapshot = snapshot
        self._use_native_baseline = False
        self.domain_id = None
        self.slice_width = (
            get_default_slab_size() if slice_width is None else slice_width
        )
        self.modifiers = {}
        self._water_attachment = None
        self._water_source = None
        self._render_key = None
        self._groups = ()
        self._amplitudes = {}
        self._stack_keys = {}
        self._state_ids = self._state_indices(snapshot)
        self._baseline_averages = {}

    @staticmethod
    def _state_indices(snapshot):
        # Numeric fingerprints are computed once. Keep only compact IDs when
        # distinct domain labels share the same profile and material state.
        keys = {}
        averages = {}
        state_ids = []
        for group in snapshot.groups:
            ids = []
            for state in group.states:
                ids.append(keys.setdefault(_state_key(state), len(keys)))
            # Only conditional populations enter a shared average. The frozen
            # group grid and populations stay fixed through optical proposals.
            signature = None
            if group.optical_reference == "shared":
                key = (
                    tuple(ids), tuple(s.probability for s in group.states),
                    group.common.periodic_layers, group.common.boundaries.tobytes(),
                )
                signature = averages.setdefault(key, len(averages))
            state_ids.append((ids, signature))
        return state_ids

    @classmethod
    def from_model(
        cls,
        model,
        *,
        domain_id=None,
        slab_size=None,
        slice_width=None,
        water_slice_width=None,
        slab_skip_rtol=None,
    ):
        """Snapshot the fitted ensemble, with solid and water slice widths in Å.

        A positive slab_skip_rtol permits approximate slab merging in XRR.
        Tanh water smooths the liquid profile and preserves a sharp crystal
        interface. At a coincident solid/liquid onset the native analytic
        DWBA interface can instead smooth their combined jump.
        """
        from .CTRcalc import SXRDCrystal

        owner = getattr(model, "coherent_model", model)
        if not isinstance(owner, SXRDCrystal):
            raise TypeError(f"Optical fitting does not support {type(model).__name__}")
        if slab_size is not None:
            width = _width(slab_size)
            slice_width = width if slice_width is None else slice_width
            water_slice_width = (
                width if water_slice_width is None else water_slice_width
            )
        if slice_width is None:
            slice_width = owner.dwba.profile.slice_width
        if water_slice_width is None:
            water_slice_width = owner.dwba.profile.water_slice_width
        optical = cls(
            freeze_model(
                model, domain_id=domain_id, water_slice_width=water_slice_width
            ),
            slice_width=slice_width, slab_skip_rtol=slab_skip_rtol,
        )
        optical._use_native_baseline = owner.dwba.profile.water_solver == "native"
        optical.domain_id = copy.deepcopy(domain_id)
        optical.modifiers = copy.deepcopy(getattr(owner, "_optical_modifiers", {}))
        optical._bind_attachment(model)
        return optical

    def _attachment_key(self):
        return tuple(
            (m.name, m.anchor, m.interface, m.size_parameter, m.share_interface,
             tuple(m.basis)) for m in self.modifiers.values() if isinstance(m, Layer)
        )

    def _bind_attachment(self, source):
        """Retain frozen structural inputs for re-positioning a bound liquid."""
        owner = getattr(source, "coherent_model", source)
        attachment = getattr(owner, "_optical_water_attachment", None)
        if attachment:
            self._water_attachment = attachment.copy()
            self._water_key = self._attachment_key()
            self._water_source = copy.deepcopy(source)

    def _refresh_attachment(self):
        if self._water_source is None:
            return
        key = self._attachment_key()
        if key == self._water_key:
            return
        source = self._water_source
        owner = getattr(source, "coherent_model", source)
        owner._optical_modifiers = self.modifiers
        snapshot = freeze_model(
            source, domain_id=self.domain_id, water_slice_width=self.water_slice_width
        )
        self.snapshot = snapshot
        self._state_ids = self._state_indices(snapshot)
        self._baseline_averages = {}
        self._water_key = key
        self._render_key = None

    @property
    def water_slice_width(self):
        """Return the construction-time liquid discretization in Å."""
        return self.snapshot.water_slice_width

    @classmethod
    def from_crystal(cls, crystal, **options):
        """Snapshot a bare coherent crystal using its declared domain populations."""
        return cls.from_model(crystal, **options)

    def __deepcopy__(self, memo):
        other = copy.copy(self)
        memo[id(self)] = other
        other.modifiers = copy.deepcopy(self.modifiers, memo)
        other._water_source = copy.deepcopy(self._water_source, memo)
        other._groups, other._render_key = (), None
        other._amplitudes, other._stack_keys = {}, {}
        other._baseline_averages = {}
        return other

    @property
    def slice_width(self):
        """Return the target smooth-slab thickness in Å of fully occupied material."""
        return self._slice_width

    @slice_width.setter
    def slice_width(self, value):
        width = float(value)
        if not np.isfinite(width) or width <= 0.0:
            raise ValueError("slice_width must be positive and finite (Å)")
        self._slice_width = width

    @property
    def energy_eV(self):
        """Return frozen X-ray photon energy in eV."""
        return self.snapshot.energy_eV

    @property
    def reference_001(self):
        """Return the reference (001) wavevector in the laboratory, in Å⁻¹."""
        return self.snapshot.reference_001

    @property
    def has_water(self):
        """Return whether the frozen CTR model includes water."""
        return self.snapshot.has_water

    @property
    def ambient_wave_number(self):
        """Return the ambient real wave number in Å⁻¹ for the fit geometry."""
        k0 = 2 * np.pi * self.energy_eV / (1000.0 * CTRoptics.HC_KEV_ANGSTROM)
        return k0 * (1.0 - self.snapshot.groups[0].common.delta[-1])

    def _register(self, modifier):
        if not isinstance(modifier.name, str) or not modifier.name.strip():
            raise ValueError("Optical modifiers need a nonempty name")
        if modifier.name in self.modifiers:
            raise ValueError(f"Duplicate optical modifier {modifier.name!r}")
        self.modifiers[modifier.name] = modifier
        self._render_key = None
        return modifier

    def _check_film(self, name):
        if any(name not in s.films for g in self.snapshot.groups for s in g.states):
            raise ValueError(f"No unique frozen film source named {name!r}")

    def augment_film(
        self, name, *, density_gain=0.0, extension=0.0, extension_roughness=0.0
    ):
        """Increase film density by a fraction and add outward growth in Å.

        Extension and its roughness are the mean and standard deviation of
        local added thickness over surviving film. Zero mean disables growth.
        """
        self._check_film(name)
        return self._register(
            FilmGain(name, density_gain, extension, extension_roughness)
        )

    def add_layer(
        self,
        name,
        *,
        anchor,
        thickness=None,
        electron_density,
        material,
        offset=0.0,
        roughness=0.0,
        volume_fraction=None,
        interface=None,
        interface_width=None,
        equivalent_thickness=None,
        areal_density=None,
        outer_position=None,
        share_interface=None,
    ):
        """Add an optical layer with lengths in Å and density in e/Å³.

        Specify exactly one size. ``thickness`` sets the outer edge at
        ``offset + thickness`` above the anchor. ``outer_position`` sets
        that half-height directly. ``areal_density`` fixes local added
        electrons per Å². ``equivalent_thickness`` sets the same amount
        divided by the nominal density. For either amount the edge is solved.

        The default ``interface="erf"`` with no ``interface_width`` uses
        the original Gaussian box with shared roughness. An explicit width
        gives independent erf edges. ``interface="maxwell"`` uses a one-sided
        transition from the frozen material density at a named film top.
        Its inner standard deviation defaults to ``roughness``. An explicit
        zero gives a sharp inner edge for either model.

        Use ``(film_name, 'top'|'bottom')`` for a film-linked cap or
        ``'surface'`` for a blanket cap at each state's exposed solid surface.
        Material is a frozen film name or a pair of optical factors
        (delta,beta) per e/Å³ for the snapshot energy.

        For an existing optical layer, use (layer_name, 'top'). Its outer
        edge and roughness define a shared tanh contact by default. Choose
        interface="erf" for a shared Gaussian transition. Set
        share_interface=False for an independent rise with its own offset
        and interface_width relative to the resolved parent edge.

        In liquid, ``volume_fraction`` is the fraction of the local layer
        volume excluding water. A named film defaults to the supplied layer
        electron density divided by its fully occupied density. Raw optical
        factors require an explicit fraction. Use zero for excess density
        added at fixed liquid occupation. Overlapping cap masks exclude a
        fraction of the liquid still present in their common footprint.
        """
        attached = False
        if anchor == "surface":
            if any(s.surface_z is None for g in self.snapshot.groups for s in g.states):
                raise ValueError(
                    "Blanket cap requires a defined physical surface in every state"
                )
        else:
            if (
                not isinstance(anchor, tuple)
                or len(anchor) != 2
                or anchor[1] not in ("top", "bottom")
            ):
                raise ValueError(
                    "anchor must be 'surface' or a (film, 'top'/'bottom') pair"
                )
            attached = isinstance(self.modifiers.get(anchor[0]), Layer)
            if attached:
                if any(
                    anchor[0] in s.films for g in self.snapshot.groups for s in g.states
                ):
                    raise ValueError(f"Ambiguous film and layer anchor {anchor[0]!r}")
            else:
                self._check_film(anchor[0])
        if attached:
            if share_interface is None:
                share_interface = True
        elif share_interface is not None:
            raise ValueError("share_interface requires an optical parent layer")
        if interface is None:
            interface = "tanh" if attached else "erf"
        if isinstance(material, str):
            self._check_film(material)
        else:
            material = np.array(material, dtype=float)
            if (
                material.shape != (2,)
                or not np.all(np.isfinite(material))
                or material[1] < 0.0
            ):
                raise ValueError(
                    "material must specify finite (delta,beta) per e/Å³ and beta >= 0"
                )
        layer = Layer(
            name,
            anchor,
            material,
            offset,
            thickness,
            electron_density,
            roughness,
            volume_fraction,
            interface=interface,
            interface_width=interface_width,
            equivalent_thickness=equivalent_thickness,
            areal_density=areal_density,
            outer_position=outer_position,
            share_interface=share_interface,
        )
        if name in self.modifiers:
            raise ValueError(f"Duplicate optical modifier {name!r}")
        self._validate_layers({**self.modifiers, name: layer})
        return self._register(layer)

    def _validate_layers(self, modifiers, proposed=None):
        """Check joint layer feasibility before registering or mutating a fit."""
        if self._water_attachment and self._water_attachment["share_interface"]:
            from ._CTRoptical_attachment import _validate_water_width

            source = self._water_source
            owner = getattr(source, "coherent_model", source)
            _validate_water_width(owner, self._water_attachment, modifiers, proposed)
        for group in self.snapshot.groups:
            for state in group.states:
                for stack in _stack_groups(
                    state, modifiers.values(), self._water_attachment, proposed
                ):
                    if (
                        self._water_attachment
                        and self._water_attachment["share_interface"]
                        and stack[-1].layer.name == self._water_attachment["layer"]
                    ):
                        continue
                    if state.water is not None:
                        for item in stack:
                            item.fraction()

    def layer_summary(self, name) -> LayerSummary:
        """Return local edges (Å) and weighted inventory (e/Å²) of one layer."""
        layer = self.modifiers[name]
        if not isinstance(layer, Layer):
            raise ValueError(f"{name!r} is not an optical layer")
        layer._validate(layer.basis)
        rows = []
        for group in self.snapshot.groups:
            for state in group.states:
                placed = next(
                    p for stack in _stack_groups(
                        state, self.modifiers.values(), self._water_attachment
                    ) for p in stack if p.layer is layer
                )
                result = placed.result
                for anchor, area, _ in placed.anchors():
                    weight = group.probability * state.probability * area
                    if not weight:
                        continue
                    rows.append(LayerTerrace(
                        domain_id=group.domain_id,
                        state_id=state.state_id,
                        anchor_height=anchor,
                        weight=weight,
                        outer_position=result.outer_position,
                        outer_parameter=result.outer_parameter,
                        areal_density=result.areal_density,
                        equivalent_thickness=result.equivalent_thickness,
                        below_areal_density=result.below_areal_density,
                        minimum_areal_density=result.minimum_areal_density,
                        minimum_outer_position=result.minimum_outer_position,
                    ))
        return LayerSummary(layer.size_parameter, tuple(rows))

    def _rendered_groups(self):
        self._refresh_attachment()
        key = (
            self.slice_width,
            # Keep each modifier itself in the key. A removed layer and a new
            # one with different anchors or material can reuse a Python id.
            tuple((m, m.name, tuple(m.basis)) for m in self.modifiers.values()),
        )
        if key == self._render_key:
            return self._groups
        for modifier in self.modifiers.values():
            modifier._validate(modifier.basis)
        rendered = {}
        averages = {}
        groups = []
        shared_water = (
            self._water_attachment and self._water_attachment["share_interface"]
        )
        for group, (ids, signature) in zip(self.snapshot.groups, self._state_ids):
            states = []
            for state, idx in zip(group.states, ids):
                if idx not in rendered:
                    stacks = tuple(_stack_groups(
                        state, self.modifiers.values(), self._water_attachment
                    ))
                    contacts = list(_contacts(stacks, self._water_attachment))
                    values = _render_state(
                        state, self.modifiers.values(), self.slice_width, stacks,
                        self._water_attachment, contacts,
                    )
                    propagation = _propagation_profile(values[0], state.profile)
                    if not self._use_native_baseline or not state.water or shared_water:
                        propagation = _analytical_profile(
                            propagation, contacts, state, self.energy_eV
                        )
                    rendered[idx] = (*values, propagation)
                total, rho, optics, liquid_rho, propagation = rendered[idx]
                if self._use_native_baseline and not shared_water:
                    propagation = _native_with_edits(
                        state.native_profile, state.profile, propagation
                    )
                states.append(
                    RenderedState(
                        group.domain_id,
                        state.state_id,
                        state.probability * group.probability,
                        state.profile,
                        total,
                        rho,
                        optics,
                        propagation.boundaries[-1],
                        liquid_rho,
                        propagation,
                    )
                )
            states = tuple(states)
            if signature is not None:
                if signature not in averages:
                    # A zero-strength proposal often revisits the frozen
                    # grid. A wet contact can still change it at zero density.
                    bare = all(s.total is s.baseline for s in states)
                    common = self._baseline_averages.get(signature) if bare else None
                    if common is None:
                        common = _shared_profile(group, states)
                        if bare:
                            self._baseline_averages[signature] = common
                    averages[signature] = common
                common = averages[signature]
            else:
                common = _common_profile(group, states)
            if (self._use_native_baseline and not shared_water
                    and group.optical_reference != "single"):
                shared = group.optical_reference == "shared"
                common = _native_with_edits(
                    group.native_profile, group.common, common,
                    shared_states=group.states if shared else (),
                )
            groups.append((group, common, states))
        self._groups = tuple(groups)
        self._amplitudes = {}
        self._stack_keys = {}
        if len(groups) == 1 and groups[0][0].optical_reference != "state_specific":
            # There is only one possible solver stack until the next render
            # clears the amplitudes. No cross-stack content comparison is needed.
            self._stack_keys[id(groups[0][1])] = 0
        self._render_key = key
        return self._groups

    def _attached_water_growth(self, state, bins=64):
        return attached_water_growth(state, self.modifiers.values(), bins=bins)

    def state_profiles(self):
        """Return physical states with frozen/edited slabs and joint area weights."""
        return tuple(s for _, _, states in self._rendered_groups() for s in states)

    def stratified_optical_profile(self):
        """Return the sole edited solver stack; use state_profiles for ensembles."""
        groups = self._rendered_groups()
        if len(groups) != 1 or (
            groups[0][0].optical_reference == "state_specific" and len(groups[0][2]) > 1
        ):
            raise ValueError("Multiple optical stacks; inspect state_profiles()")
        group, common, states = groups[0]
        return (
            states[0].propagation
            if group.optical_reference == "state_specific"
            else common
        )

    def added_electron_density(self, z=None):
        """Return z (Å) and physical area-weighted excess density (e/Å³)."""
        states = self.state_profiles()
        if z is None:
            _, z = _grid([s.total.boundaries for s in states])
        z = np.asarray(z, dtype=float)
        rho = sum(
            s.probability
            * s.extra_rho[np.searchsorted(s.total.boundaries, z, side="right")]
            for s in states
        )
        return z, rho

    def added_areal_density(self):
        """Return the physical area-weighted excess inventory in electrons/Å²."""
        return float(
            sum(
                s.probability * (np.diff(s.total.boundaries) @ s.extra_rho[1:-1])
                for s in self.state_profiles()
            )
        )

    def _amplitude(self, profile, angles, angle_key, pol):
        ident = id(profile)
        if ident not in self._stack_keys:
            self._stack_keys[ident] = _identity(profile)
        rtol = _slab_rtol(self._slab_skip_rtol)
        key = self._stack_keys[ident], angle_key, pol, rtol
        if key not in self._amplitudes:
            # Bound memory for ad-hoc scans over arbitrarily many angle grids.
            if len(self._amplitudes) >= max(64, 8 * len(self._stack_keys)):
                self._amplitudes.clear()
            self._amplitudes[key] = profile.reflection_amplitude(
                self.energy_eV, angles, pol, slab_skip_rtol=rtol)
        return self._amplitudes[key]

    def reflectivity(self, alpha, polarization="s"):
        """Return specular R at glancing angles in radians, s, p or unpolarized."""
        if polarization == "unpolarized":
            return 0.5 * (self.reflectivity(alpha, "s") + self.reflectivity(alpha, "p"))
        if polarization not in ("s", "p"):
            raise ValueError("polarization must be s, p or unpolarized")
        angles = np.asarray(alpha, dtype=float)
        angle_key = _angle_key(angles)
        intensity = np.zeros_like(angles)
        for group, common, states in self._rendered_groups():
            if group.optical_reference != "state_specific":
                value = (
                    abs(self._amplitude(common, angles, angle_key, polarization)) ** 2
                )
            else:
                mean, square = 0j, 0.0
                n = 1.0 - common.delta[-1] - 1j * common.beta[-1]
                k0 = 2.0 * np.pi * self.energy_eV / (1000.0 * CTRoptics.HC_KEV_ANGSTROM)
                phase_factor = 2j * k0 * n * np.sin(angles)
                for state, physical in zip(states, group.states):
                    r = self._amplitude(
                        state.propagation, angles, angle_key, polarization
                    )
                    dz = state.phase_origin - common.boundaries[-1]
                    aligned = r * np.exp(phase_factor * dz)
                    mean += physical.probability * aligned
                    square += physical.probability * abs(aligned) ** 2
                kappa = group.incoherent_fraction
                value = (1.0 - kappa) * abs(mean) ** 2 + kappa * square
            intensity += group.probability * value
        return float(intensity) if angles.ndim == 0 else intensity

    def validate_dwba(self, source, *args, **kwargs):
        """Compare the edited reference against full DWBA.

        Pass ``scale_policy={"R": "scaled"}`` for relative reflectivity.
        """
        from ._CTRoptical_validation import validate_dwba

        with slab_skipping(_slab_rtol(self._slab_skip_rtol)):
            return validate_dwba(self, source, *args, **kwargs)


class CrystalOpticalProfile(OpticalModifierParameters):
    """The crystal-owned optical additions, anchored to its current structure.

    Depths and roughness are in Å, electron densities in e/Å³ and angles in
    radians. Each calculation uses the crystal's energy and domain populations.
    """

    def __init__(self, crystal, source=None):
        self._crystal = crystal
        self._source = crystal if source is None else source
        self._cached = None
        self._source_key = None
        self._terraces = _TerraceCache()
        self._native = None
        self._native_key = None
        if not hasattr(crystal, "_optical_modifiers"):
            crystal._optical_modifiers = {}

    @property
    def slab_size(self):
        """Shared target width in Å for smooth liquid and solid profiles."""
        return getattr(self._crystal, "_optical_slab_size", get_default_slab_size())

    @slab_size.setter
    def slab_size(self, size):
        if size is None:
            vars(self._crystal).pop("_optical_slab_size", None)
        else:
            self._crystal._optical_slab_size = _width(size)
        # A single choice also replaces legacy material-specific overrides.
        for key in ("_optical_slice_width", "_optical_water_slice_width"):
            vars(self._crystal).pop(key, None)

    @property
    def water_solver(self):
        """Water propagation convention: slab, or the water model's native solver."""
        return getattr(self._crystal, "_optical_water_solver", "slab")

    @water_solver.setter
    def water_solver(self, solver):
        if solver not in ("slab", "native"):
            raise ValueError("water_solver must be 'slab' or 'native'")
        self._crystal._optical_water_solver = solver

    @property
    def modifiers(self):
        """Return the crystal's named profile modifiers in fit order."""
        return self._crystal._optical_modifiers

    @property
    def slice_width(self):
        """Maximum target slab width in Å for smooth added material."""
        return getattr(self._crystal, "_optical_slice_width", self.slab_size)

    @slice_width.setter
    def slice_width(self, value):
        value = float(value)
        if not np.isfinite(value) or value <= 0:
            raise ValueError("slice_width must be positive and finite (Å)")
        self._crystal._optical_slice_width = value
        self._crystal._optical_profile_enabled = True

    @property
    def water_slice_width(self):
        """Maximum target width in Å for the frozen liquid reference."""
        return getattr(self._crystal, "_optical_water_slice_width", self.slab_size)

    @water_slice_width.setter
    def water_slice_width(self, value):
        value = float(value)
        if not np.isfinite(value) or value <= 0:
            raise ValueError("water_slice_width must be positive and finite (Å)")
        self._crystal._optical_water_slice_width = value
        self._crystal._optical_profile_enabled = True

    def freeze(self, source=None, *, domain_id=None, slab_skip_rtol=None):
        """Freeze the crystalline and liquid reference at the current energy.

        The evaluator reads the owning crystal's optical modifiers. Re-freeze
        after changing structural inputs. A height ensemble can be supplied
        as the source to retain its optical field and intensity mixing policy.

        :param slab_skip_rtol: Relative tolerance on both delta and beta for
            slab reflection. Zero merges identical neighbors only. For example,
            1e-3 allows a 0.1% change from the retained slab in each component.
        """
        source = self._source if source is None else source
        return self._freeze(source, domain_id, slab_skip_rtol)

    def _freeze(self, source, domain_id, slab_skip_rtol, terraces=None,
                *, dwba_source=None):
        if getattr(source, "coherent_model", source) is not self._crystal:
            raise ValueError("The optical profile belongs to a different crystal")
        evaluator = OpticalProfileModel(
            freeze_model(source, domain_id=domain_id,
                         water_slice_width=self.water_slice_width, terraces=terraces,
                         dwba_source=dwba_source),
            slice_width=self.slice_width, slab_skip_rtol=slab_skip_rtol,
        )
        evaluator.modifiers = self.modifiers
        evaluator._crystal_profile = True
        evaluator._use_native_baseline = self.water_solver == "native" or (
            not evaluator.has_water and not self._crystal._uses_optical_profile()
        )
        evaluator.domain_id = copy.deepcopy(domain_id)
        evaluator._bind_attachment(source)
        return evaluator

    def _clear_terraces(self):
        if self._terraces.averages:
            self._cached = self._source_key = None
            self._terraces = _TerraceCache()

    def _native_dry_stack(self):
        """Check that the stack contains only supported native solid components."""
        from .CTRcalc import SXRDCrystal
        from .CTRfilm import EpitaxyInterface, Film, PoissonSurface, SkellamSurface
        from .CTRuc import UnitCell

        crystal = self._crystal
        return (self._source is crystal and type(crystal) is SXRDCrystal
                and "_surface_state_plan" not in vars(crystal)
                and not self._water_attachment
                and not any(getattr(c, "water", None) is not None
                            for c in crystal.uc_surface_list)
                and crystal._domain_plan().owner_types.issubset({
                    UnitCell, Film, EpitaxyInterface, PoissonSurface, SkellamSurface,
                }))

    def _single_dry_fit(self):
        """Exclude detached domain children, which receive their parent's optics."""
        crystal = self._crystal
        return (_dwba_work.get() is not None and not crystal._inc_selection
                and not crystal._has_inc_domains() and self._native_dry_stack())

    def _dry_domains(self):
        crystal = self._crystal
        return (crystal._has_height_boundary()
                and (crystal._has_inc_domains()
                     or (_dwba_work.get() is not None and not crystal._inc_selection))
                and self._native_dry_stack())

    def _input_key(self):
        # Existing public crystal and component APIs allow in-place edits to
        # arrays and nested user-defined components. A revision counter on
        # the crystal alone cannot see those edits. Only live calls check
        # contents; fit proposals run directly on the prepared evaluator.
        crystal = self._crystal
        structural = {k: v for k, v in vars(crystal).items()
                      if k != "_dwba_state" and not k.startswith("_optical_")}
        if binding := getattr(crystal, "_optical_water_attachment", None):
            structural["water_attachment"] = binding
            structural["water_stack"] = [
                (m.name, m.anchor, m.interface, m.size_parameter, m.share_interface,
                 m.basis) for m in self.modifiers.values() if isinstance(m, Layer)
            ]
        if self._source is not crystal:
            structural["ensemble"] = {
                k: v for k, v in vars(self._source).items()
                if k not in ("_coherent_model", "_dwba_ensemble")
            }
        try:
            if self._dry_domains() or self._single_dry_fit():
                structural.pop("_weights_parvalues", None)
                structural.pop("fit_metadata_cache", None)
                token = _terrace_token(structural)
            else:
                token = hashlib.blake2b(pickle.dumps(structural, protocol=5),
                                        digest_size=20).digest()
            return (token, crystal.dwba.orientation.tobytes(), self.water_slice_width,
                    self.water_solver, crystal._uses_optical_profile())
        except (pickle.PicklingError, AttributeError, TypeError):
            # Third-party crystal components can have process-local callables.
            # They still get a fresh, correct live evaluation.
            return None

    def _native_reference(self, snapshot=None):
        """Reuse the structural propagation stack without computing fit inventories."""
        key = self._input_key()
        if self._native is None or key is None or key != self._native_key:
            native = self._crystal.dwba
            if snapshot is None:
                snapshot = native._atomic_model_snapshot()
            records, atomic, raw = snapshot
            if (
                self._crystal._uses_optical_profile()
                and self.water_solver == "slab"
                and raw.continuous is not None
            ):
                from ._CTRoptical_water import freeze_water

                _, self._native, _ = freeze_water(
                    records, atomic, raw, self.water_slice_width
                )
                self._native = replace(self._native, continuous=None)
            else:
                reference = native._reference(raw)
                self._native = replace(reference.profile, continuous=raw.continuous)
            # Native stacking can update derived arrays on the live crystal.
            self._native_key = self._input_key() if key is not None else None
        return self._native

    def _evaluator(self):
        # A first fit setter can populate water and cap parameter readbacks
        # without changing their physical bases. Avoid re-freezing the stack
        # on the following feasibility check while tracking all contact inputs.
        if (self._source is self._crystal and _dwba_work.get() is not None
                and getattr(self._crystal, "_optical_water_attachment", None)):
            key = _dwba_crystal_key(self._crystal)
        else:
            key = self._input_key()
        # A profile frozen before entering the fit can lack the averaged
        # atomic records required by a single-domain DWBA batch.
        dry = self._dry_domains() and key is not None
        if (self._cached is None or key is None or self._source_key != key
                or (dry and not self._terraces.averages)):
            current = _TerraceCache()
            if dry:
                self._cached = self._freeze(
                    self._source, None, None, (current, self._terraces)
                )
            else:
                self._cached = self.freeze()
            self._terraces = current
            self._source_key = key
        self._cached.slice_width = self.slice_width
        self._cached.modifiers = self.modifiers
        return self._cached

    def augment_film(
        self, name, *, density_gain=0.0, extension=0.0, extension_roughness=0.0
    ):
        """Register a fractional density gain and outward film growth in Å."""
        return self._evaluator().augment_film(
            name, density_gain=density_gain, extension=extension,
            extension_roughness=extension_roughness,
        )

    def add_layer(
        self, name, *, anchor, thickness=None, electron_density, material, offset=0.0,
        roughness=0.0, volume_fraction=None, interface=None, interface_width=None,
        equivalent_thickness=None, areal_density=None, outer_position=None,
        share_interface=None,
    ):
        """Register an optical layer on the crystal or an earlier layer.

        Supply one of ``thickness``, ``outer_position``, ``equivalent_thickness``
        (Å) or ``areal_density`` (e/Å²). Electron density is in e/Å³ and
        lengths are in Å. See :meth:`OpticalProfileModel.add_layer` for the
        interface, offset and width conventions.
        """
        return self._evaluator().add_layer(
            name, anchor=anchor, thickness=thickness, electron_density=electron_density,
            material=material, offset=offset, roughness=roughness,
            volume_fraction=volume_fraction, interface=interface,
            interface_width=interface_width, equivalent_thickness=equivalent_thickness,
            areal_density=areal_density, outer_position=outer_position,
            share_interface=share_interface,
        )

    @property
    def _water_attachment(self):
        return getattr(self._crystal, "_optical_water_attachment", None)

    def attach_water(self, water, *, anchor=None, share_interface=True):
        """Bind water to (layer_name, 'top') or detach with None.

        A shared contact uses the parent's outer position and roughness in Å.
        Set share_interface=False to apply the water model's own fractional
        offset and width relative to the moving parent edge.
        """
        from ._CTRoptical_attachment import attach_water

        return attach_water(self, water, anchor=anchor, share_interface=share_interface)

    def _validate_layers(self, modifiers, proposed=None):
        self._evaluator()._validate_layers(modifiers, proposed)

    def _validate_local_cap(self, modifiers, proposed, *, detached):
        """Check a dry Maxwell proposal using the same local density as rendering."""
        from ._CTRoptical_layer_shapes import _resolve_layer

        layer, = modifiers.values()
        work = _dwba_work.get()
        token = self._input_key()
        key = ("maxwell_density", token, layer.anchor[0])
        density = work.get(key) if token is not None else None
        if density is None:
            # Stacking must not mutate the live model on an invalid proposal.
            parent = self._crystal if detached else copy.deepcopy(self._crystal)
            if parent._has_height_boundary():
                plan = parent._surface_state_plan()
                if plan._overlayers or not plan._accepts_placement(parent):
                    return self._validate_layers(modifiers, proposed)
                # Reject unsupported populations before applying either block.
                plan._snapshot()
            films, _ = _material_sources(parent)
            film, weight = films[layer.anchor[0]]
            _, density, _, _, _ = _film_material(parent, film, weight)
            if token is not None:
                work.put(key, density, 8)
        # A local Maxwell solution is independent of the anchor height. In
        # particular, dose bounds still depend on the proposed cell volume.
        _resolve_layer(film_density=density, **layer._fields(proposed[layer.name]))

    def _validated_crystal_blocks(self, structure, values, *, kinematic=False):
        # A lattice or occupancy trial can change the minimum Maxwell
        # inventory. Test that joint proposal against the proposed film
        # before committing either block to the live crystal.
        local = False
        if kinematic and len(self.modifiers) == 1 and self._single_dry_fit():
            layer, = self.modifiers.values()
            # More complex stacks can have additional material constraints.
            expected = 2 if self._crystal._has_height_boundary() else 1
            local = (type(layer) is Layer and layer.interface == "maxwell"
                     and not layer.attached
                     and len(self._crystal.uc_surface_list) == expected)
        if (len(structure) or local) and self._has_coupled_layers():
            current = self._crystal.getInitialParameters()[:len(structure)]
            changed = not np.array_equal(structure, current)
            if changed:
                trial = copy.deepcopy(self._crystal)
                trial._set_structural_parameters(structure)
                proposed = trial._live_optical_profile()
            else:
                proposed = self
            if local:
                return proposed._validated_parameter_blocks(
                    values, structure_changed=changed,
                    layer_validator=partial(proposed._validate_local_cap,
                                            detached=changed),
                )
            if changed:
                proposed._terraces = self._terraces
                blocks = proposed._validated_parameter_blocks(
                    values, structure_changed=True
                )
                reusable = proposed._terraces.averages or proposed._single_dry_fit()
                if proposed._source_key is not None and reusable:
                    # The next live evaluation checks the actual post-setter
                    # structural contents before accepting this detached trial.
                    self._cached = proposed._cached
                    self._source_key = proposed._source_key
                    self._terraces = proposed._terraces
                return blocks
        return self._validated_parameter_blocks(values)

    def layer_summary(self, name) -> LayerSummary:
        """Resolve local edges (Å) and added electrons per Å² of one layer."""
        return self._evaluator().layer_summary(name)

    def stratified_optical_profile(self):
        """Return the current single propagation stack, ordered substrate to ambient."""
        if (
            self._source is self._crystal
            and not self._crystal._uses_fitted_optical_stack()
        ):
            return self._native_reference()
        return self._evaluator().stratified_optical_profile()

    def state_profiles(self):
        """Return the edited optical slabs and weights for each physical state."""
        return self._evaluator().state_profiles()

    def added_electron_density(self, z=None):
        """Return depth in Å and area-weighted added solid density in e/Å³."""
        return self._evaluator().added_electron_density(z)

    def added_areal_density(self):
        """Return the integrated added solid, in electrons per Å²."""
        return self._evaluator().added_areal_density()

    def validate_dwba(self, measurements, **options):
        """Compare XRR and full specular DWBA on the supplied measurement grid.

        Pass ``scale_policy={"R": "scaled"}`` for relative reflectivity.
        """
        from ._CTRoptical_validation import validate_dwba

        return validate_dwba(self._evaluator(), self._source, measurements,
                             _owned=True, **options)
