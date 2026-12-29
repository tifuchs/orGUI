"""Material-resolved finite-film dissolution using native crystal states.

The interface closure is frozen and material selective. A structural front
removes finite-owner populations. The original substrate profile, including
its interface extension and signed reference terms, is fixed in every state.
Amplitudes and optical profiles use native unit-cell and crystal evaluators.
"""

import copy
from dataclasses import dataclass, replace

import numpy as np

from .CTRcalc import (
    DomainEvent, SXRDCrystal, KinematicAmplitudeResult, KinematicComponentAmplitude,
    _broadcast_kinematic_hkl,
)
from .CTRdistributions import (
    DEFAULT_TAIL_PROBABILITY, RecenteredSkellamProfile, bounded_height_states,
    SkellamProfile,
)
from .CTRfilm import (
    EpitaxyInterface, Film, RoughSurface, _FrozenMaterial, _material_states,
    _motif_population,
)
from .CTRuc import UnitCell, WaterModel, _ctr_accel_module
from ._CTRfit_cache import _fit_cache, _rod_preparations


def _numpy_motif_placements(placements):
    """Apply fractional cell translations at local HKL and sum complex amplitudes."""
    total = 0.
    for weight, motif, shift, coordinates in placements:
        amplitude = weight * motif
        if np.any(shift):
            amplitude = amplitude * np.exp(2j * np.pi * (shift @ coordinates))
        total = total + amplitude
    return total


def _sum_motif_placements(placements):
    """Sum weighted translated amplitudes with the configured CTR backend."""
    kernel = getattr(_ctr_accel_module(), "_sum_motif_placements",
                     _numpy_motif_placements)
    return kernel(placements)


class _KinematicMaterial(_FrozenMaterial):
    """Average translated placements after the outer domain has selected HKL."""

    @staticmethod
    def _cell_amplitude(cell, h, k, ell):
        # Compose nested motif selections before separating the Cartesian
        # linear part from its translation in fractional cell coordinates.
        matrices, weights = cell._scattering_domains()
        groups = {}
        for matrix, weight in zip(matrices, weights):
            if weight != 0.:
                linear = tuple(matrix[:, :3].flat)
                groups.setdefault(linear, []).append((matrix, weight))
        if not groups:
            return np.zeros(h.size, dtype=np.complex128)

        single_matrices, single_weights = [], []
        placements = []
        local_hkl = None
        fitting = _fit_cache.get() is not None
        for group in groups.values():
            matrix, weight = group[0]
            # In a fit even a single placement can move or change weight
            # between trials while the atom sum at this strain stays fixed.
            if len(group) == 1 and not fitting:
                single_matrices.append(matrix)
                single_weights.append(weight)
                continue
            if local_hkl is None:
                local_hkl = cell.refHKLTransform @ np.vstack((h, k, ell))
            motif = matrix.copy()
            motif[:, 3] = 0.
            amplitude = cell._F_uc_domains(h, k, ell, [motif], [1.])
            placements.extend((w, amplitude, m[:, 3], local_hkl) for m, w in group)

        # Distinct strain transforms can still share one native kernel call.
        total = 0.
        if single_matrices:
            total = cell._F_uc_domains(h, k, ell, single_matrices, single_weights)
        if placements:
            total = total + _sum_motif_placements(placements)
        return total


@dataclass(frozen=True)
class _MaterialRecord:
    """One native domain with owner and algebraic-reference provenance.

    ``lower_A`` and ``upper_A`` are structural boundaries, not atom extrema.
    Protected reference records may have negative weights; removable records
    are combined with their exact replacements before state selection.
    """

    owner: str | None
    role: str
    cell: object
    matrix: np.ndarray
    weight: float
    lower_A: float
    upper_A: float
    interval: tuple
    optical_bookkeeping: bool = False
    optical_anchor_shift: float = 0.


@dataclass(frozen=True)
class _SurfaceHeightState:
    """Selected material front, optionally bound to a scattering crystal."""

    index: int
    front_height_A: float
    exposed_owners: tuple
    inventory: dict
    crystal: SXRDCrystal | None


def _geometry_key(record):
    cell = record.cell
    return (record.owner, tuple(cell.names), cell.basis.tobytes(),
            cell.a.tobytes(), cell.alpha.tobytes(),
            record.matrix.tobytes(), cell.refHKLTransform.tobytes(),
            repr(getattr(cell, "_optical_plane_geometry", None)),
            tuple(cell.getLayerCrystallinity(x)
                  for x in cell.crystallinity_layers))


def _inventory(records, reference_area):
    result = {}
    for record in records:
        if record.owner is None:
            continue
        owner = result.setdefault(record.owner, {})
        scale = record.weight * reference_area/record.cell.uc_area
        for name, occupancy in zip(record.cell.names, record.cell.basis[:, 6]):
            owner[name] = owner.get(name, 0.) + float(scale*occupancy)
    return result


def _copy_geometry(source, target):
    target.dwba.set_orientation(source.dwba.orientation)
    target.dwba._default_geometry = copy.deepcopy(source.dwba._default_geometry)
    target.dwba._rod_geometry = copy.deepcopy(source.dwba._rod_geometry)
    target.dwba.set_field_cache_capacity(source.dwba._field_cache_capacity)


def _native_linear_cells(cells):
    return all(type(cell) is UnitCell and not cell._special_formfactors_present
               and "F_uc" not in cell.__dict__ and "F_bulk" not in cell.__dict__
               for cell in cells)


def _conditional_height_plan(crystal, surface):
    """Bind a request-local finite inventory to the current placement and trace."""
    cache = crystal._inc_eval_cache
    if (cache is None or not getattr(crystal, "_inc_request_placements_only", False)
            or "_surface_state_plan" in crystal.__dict__):
        return crystal._surface_state_plan(surface)
    key = ("finite_height_material", id(crystal), surface)
    plan = cache.get(key)
    if plan is None:
        plan = crystal._surface_state_plan(surface)
        if type(plan) is _SurfaceStatePlan and plan._accepts_placement(crystal):
            cache[key] = plan
        return plan
    return plan._with_placement(crystal)


def _bounded_kinematic(crystal, h, k, ell):
    """Reuse a native material snapshot for the same domain on subsequent rods."""
    request = crystal._inc_eval_cache
    prepared = (_rod_preparations(crystal) if request is None
                else request.get("finite_rod_preparations"))
    selection = crystal._inc_selection
    if prepared is not None and selection in prepared:
        plan, average = prepared[selection]
        # Bulk and trace bookkeeping belong to this rod's domain reduction.
        average._inc_eval_cache = request
        return plan._source_components(average.evaluate_kinematic(h, k, ell))
    plan = crystal._surface_state_plan()
    if (prepared is None or type(crystal) is not SXRDCrystal
            or (type(plan) is not _SurfaceStatePlan
                and not getattr(plan, '_prepared_material', False))
            or "_surface_state_plan" in crystal.__dict__):
        return plan._evaluate_kinematic(h, k, ell)
    return plan._evaluate_kinematic(h, k, ell, prepared=prepared)


class _SurfaceStatePlan:
    """Snapshot a connected finite-material path above protected bulk.

    :param SXRDCrystal crystal: Native source; never mutated.
    :param str surface: Name of the RoughSurface carrying native motifs.
    :raises ValueError: For ambiguous topology, geometry, or ownership.
    """

    def __init__(self, crystal, *, surface, _source=None, _already_stacked=False):
        memo = {id(crystal.dwba): None}
        cache = getattr(crystal, "_inc_eval_cache", None)
        if cache is not None:
            memo[id(cache)] = cache
        trace = getattr(crystal, "_inc_trace", None)
        if trace is not None:
            memo[id(trace)] = trace
        self.source = copy.deepcopy(crystal, memo) if _source is None else _source
        if _source is None:
            _copy_geometry(crystal, self.source)
        components = self.source.uc_surface_list
        names = [c.name for c in components]
        if len(set(names)) != len(names):
            raise ValueError("Component names must be unique")
        matches = [c for c in components if c.name == surface]
        if len(matches) != 1 or not isinstance(matches[0], RoughSurface):
            raise ValueError("surface must identify one RoughSurface")
        self.surface = matches[0]
        if self.surface.water is not None:
            # Materialized water becomes one independent native occurrence.
            self._water_name = self.surface.water.name
            used = set(names) | {self.source.uc_bulk.name}
            while self._water_name in used:
                self._water_name = f"{self.surface.name}.{self._water_name}"
        if self.surface.crystallinity_profile is not None:
            raise ValueError("Dissolution depth-dependent surface order is not defined")
        if not self.surface._has_finite_boundary():
            raise ValueError("A finite Film boundary is required")
        self.films = self.surface.boundary.films
        self.exposure_policy = self.surface.boundary.exposure_policy
        self.profile = self.surface._make_profile()
        order = np.argsort(self.source.uc_stacking)
        if len(set(self.source.uc_stacking)) != len(components):
            raise ValueError("Dissolution requires an ordered single stack")
        ordered = [components[i] for i in order]
        if sum(isinstance(c, RoughSurface) for c in ordered) != 1:
            raise ValueError("A finite boundary requires exactly one surface")
        surface_slot = ordered.index(self.surface)
        overlayer_indices = order[surface_slot+1:]
        ordered = ordered[:surface_slot+1]
        if any(not isinstance(c, (Film, EpitaxyInterface, RoughSurface))
               for c in ordered):
            raise ValueError("Dissolution requires Film/interface components")
        if any(getattr(c, "crystallinity_profiles", {}) for c in ordered):
            raise ValueError(
                "Dissolution depth-dependent interface order is not defined")
        available = [c.name for c in ordered if isinstance(c, Film)]
        if not available:
            raise ValueError("Dissolution requires at least one finite Film")
        if self.films is None:
            self.films = tuple(available)
        if any(name not in available for name in self.films):
            raise ValueError(
                "Only finite Films below the target surface may dissolve; "
                "bulk is protected")
        selected = [name for name in available if name in self.films]
        if selected != available[-len(selected):]:
            raise ValueError("Removable Films must form a connected upper sequence")
        self.films = tuple(selected)
        if not np.all(self.source.weights[order[:surface_slot+1]] == 1):
            raise ValueError("Dissolution requires unit component weights")
        self.domains = copy.deepcopy(self.source.domains[order[surface_slot]])
        for index in order[:surface_slot+1]:
            domains = self.source.domains[index]
            if (len(domains) != len(self.domains)
                    or any(w != v or not np.array_equal(a, b)
                           for (a, w), (b, v) in zip(domains, self.domains))):
                raise ValueError("Dissolution requires common outer domains")
        # First bind only nominal geometry. The realized mean requires the
        # lower material inventory, so resolve the overlayer anchor afterwards.
        if not _already_stacked:
            self.source.apply_stacking(_surface_heights={})
        self.top_film = self.surface.underlying_film
        if self.top_film is None or self.top_film.name != self.films[-1]:
            raise ValueError("Surface must be bound to the highest removable Film")
        self.interface_owners = {}
        self.interface_support_audit = {}
        last_film = None
        for i, component in enumerate(ordered[:-1]):
            if isinstance(component, Film):
                last_film = component.name
            else:
                if i+1 >= len(ordered) or not isinstance(ordered[i+1], Film):
                    raise ValueError(
                        "Each interface must be followed by its upper Film")
                self.interface_owners[component.name] = [last_film, ordered[i+1].name]
                count = len(component.layer_order)
                interface_profile = SkellamProfile(
                    component.basis[0], component.basis[1],
                    getattr(component.profile, "tail_probability",
                            DEFAULT_TAIL_PROBABILITY))
                up, down = interface_profile.parameters(count)
                parent = RecenteredSkellamProfile(1, up, down, up-down)
                offsets = np.concatenate([
                    cell._crystallinity_domain_offsets
                    for cell in component.top_layers])
                low, high = int(offsets.min()), int(offsets.max())
                probability, moment = parent.omitted_bounds(
                    min(low, 0), max(high, 0))
                # Sum of missing cumulative occupancies is bounded by
                # E[|X|;outside] + max(|edge|)*P(outside).
                self.interface_support_audit[component.name] = dict(
                    offsets=[low, high], omitted_probability_bound=probability,
                    omitted_absolute_first_moment_bound=moment,
                    missing_plane_inventory_bound=(
                        moment + max(abs(low), abs(high)+1)*probability))
        interfaces = [c for c in ordered if isinstance(c, EpitaxyInterface)]
        for lower, upper in zip(interfaces, interfaces[1:]):
            if lower._support_bounds[1] > upper._support_bounds[0] + 1e-9:
                raise ValueError("Overlapping interface support is unsupported")
        records = []
        for component in ordered[:-1]:
            if isinstance(component, Film):
                for cell in component.layer_ucs:
                    records.extend(self._domains(
                        cell, component.unitcell, component.name, "film",
                        component.name))
            else:
                lower_owner, upper_owner = self.interface_owners[component.name]
                component._ensure_optical_bookkeeping()
                for side, cells, parent, owner in (
                    ("top", component.top_layers, component.uc_top, upper_owner),
                    ("bottom", component.bottom_layers, component.uc_bottom,
                     lower_owner),
                ):
                    for cell in cells:
                        records.extend(self._domains(
                            cell, parent, owner, side, component.name,
                            component.layer_order))
                for cell in component._reference_layers:
                    records.extend(self._domains(
                        cell, cell, None, "reference", component.name))
        # Exact native replacement records cancel their original populations.
        # No negative atom population may be removed as if it were material.
        combined = {}
        protected = []
        for record in records:
            if record.owner not in self.films:
                # Keep the complete initial substrate/interface profile at
                # all heights, including positive-z populations and signed
                # reference terms. Its difference from pristine sharp bulk
                # is initial interface structure, not dissolved substrate.
                protected.append(record)
                continue
            key = _geometry_key(record)
            if key in combined:
                old = combined[key]
                combined[key] = _MaterialRecord(
                    old.owner, old.role, old.cell, old.matrix,
                    old.weight+record.weight, old.lower_A, old.upper_A,
                    old.interval, old.optical_bookkeeping, old.optical_anchor_shift)
            else:
                combined[key] = record
        removable = list(combined.values())
        if any(r.weight < -1e-12 for r in removable):
            raise ValueError("Unmatched signed reference in removable inventory")
        removable = [r for r in removable if r.weight > 0]
        if not removable:
            raise ValueError("Selected Films have no represented material")
        # Discrete front states remove material by height, one structural
        # index per step. Each index (both sides of an interface layer share
        # one) has an occupancy-weighted plane height in Angstrom; sorting
        # those gives the ladder of front positions. A record is retained in
        # state ``keep`` when its plane lies below the midpoint between the
        # last retained and the first removed ladder plane. Coincident
        # interface sides give exactly the index order. Weakly strain-coupled,
        # mismatched sides can sit layers apart; ordering them by index would
        # remove material beneath retained layers.
        blocks = {}
        for r in removable:
            blocks.setdefault(r.interval, []).append(r)
        planes = {key: float(np.average([r.lower_A for r in group],
                                        weights=[r.weight for r in group]))
                  for key, group in blocks.items()}
        self._intervals = sorted(blocks, key=lambda key: planes[key])
        ladder = [planes[key] for key in self._intervals]
        cuts = np.array([-np.inf, *(.5*(a+b) for a, b in zip(ladder, ladder[1:])),
                         np.inf])
        block_rank = {key: i for i, key in enumerate(self._intervals)}

        def step(record):
            # A record keeps its own index's step unless its plane lies
            # outside that step's height range. The tolerance keeps distinct
            # indices at one height (merged interface sides) in index order.
            own = block_rank.get(record.interval)
            if (own is not None
                    and cuts[own] - 1e-9 <= record.lower_A < cuts[own+1] + 1e-9):
                return own
            return int(np.searchsorted(cuts[1:-1], record.lower_A, side="right"))

        # Aligned with ``removable``: a record with rank r is retained in every
        # state with keep > r, so retained sets are nested prefixes.
        self._ranks = tuple(step(r) for r in removable)
        self.minimum = -len(self._intervals)
        self.nominal_height_A = float(self.surface.below_H)
        self._slot_records = [
            tuple(r for r, k in zip(removable, self._ranks) if k == slot)
            for slot in range(len(self._intervals))]
        # Front coordinate of state keep: top of the retained material. It is
        # monotone because retained sets are nested.
        self._heights = [min(r.lower_A for r in removable)]
        top = -np.inf
        for slot in self._slot_records:
            top = max([top, *(r.upper_A for r in slot)])
            self._heights.append(max(top, self._heights[0]))
        self._heights[-1] = self.nominal_height_A
        self.protected_owner = (available[-len(self.films)-1]
                                if len(available) > len(self.films) else "__bulk__")
        self.records = tuple(protected + removable)
        self._protected = tuple(protected)
        self._removable = tuple(removable)
        # An interface has signed replacements for material already counted by
        # its neighbouring film. They cancel as matter at the same front, but
        # cancel as amplitudes only if they carry the same scattering transform.
        placements = getattr(self.source, "_selected_placements", {})
        identity = (np.eye(3), np.zeros(3))
        outer = placements.get(self.surface.name, identity)
        self._separate_scattering = any(
            any(not np.array_equal(a, b) for a, b in zip(
                placements.get(component.name, identity), outer))
            for component in ordered
        ) or any(getattr(r.cell, "_inc_inner_domains", None) is not None
                 for r in records)
        self._scattering_records = self._removable
        self._scattering_ranks = self._ranks
        if self._separate_scattering:
            self._scattering_records = tuple(
                r for r in records if r.owner in self.films)
            self._scattering_ranks = tuple(
                step(combined[_geometry_key(r)]) for r in self._scattering_records)
        self.initial_inventory = self._selected_material(0)[3]
        self._overlayers = []
        if len(overlayer_indices):
            _, indices, probabilities, _ = self._snapshot()
            self.overlayer_anchor_A = float(probabilities @ np.array([
                self._front_height(int(index)) for index in indices]))
            self.source.apply_stacking(
                _surface_heights={self.surface.name: self.overlayer_anchor_A})
            self._overlayers = [
                (components[i], self.source.weights[i], self.source.domains[i])
                for i in overlayer_indices]

    def _accepts_placement(self, crystal):
        # Signed replacements commute only when neighbours share a placement.
        identity = (np.eye(3), np.zeros(3))
        placements = crystal._selected_placements
        target = placements.get(self.surface.name, identity)
        if (self._separate_scattering or "_surface_state_plan" in crystal.__dict__
                or any(not np.array_equal(a, b)
                       for cell in crystal.uc_surface_list
                       for a, b in zip(placements.get(cell.name, identity), target))):
            return False
        cells = {id(r.cell): r.cell for r in self.records}
        water = self.surface.water
        return (not any("F_uc" in c.__dict__ for c in crystal.uc_surface_list)
                and (water is None or
                     (type(water) is WaterModel and "F_uc" not in water.__dict__))
                and _native_linear_cells([self.source.uc_bulk, *cells.values()]))

    def _with_placement(self, crystal):
        """Rebind a certified placement-only request on the same immutable material."""
        if not self._accepts_placement(crystal):
            return crystal._surface_state_plan(self.surface.name)
        bound = copy.copy(self)
        bound.source = copy.copy(self.source)
        bound.source._selected_placements = crystal._selected_placements.copy()
        bound.source._inc_selection = crystal._inc_selection
        bound.source._inc_eval_cache = crystal._inc_eval_cache
        bound.source._inc_bulk_key = crystal._inc_bulk_key
        bound.source._inc_trace = crystal._inc_trace
        bound.source._inc_occurrences = getattr(crystal, "_inc_occurrences", None)
        if crystal._inc_trace is not None:
            crystal._inc_trace(DomainEvent(crystal._inc_selection, self.surface.name,
                                           "reuse", "finite material inventory"))
        return bound

    def _domains(self, cell, parent, owner, role, component_name, order=None):
        layer = float(cell.layers[0])
        sequence = list(parent.layer_cycle.layers)
        positions = parent.layerpos
        i = sequence.index(layer)
        spacing = (positions[sequence[(i+1) % len(sequence)]] - positions[layer]) % 1
        if spacing == 0:
            spacing = 1.
        provenance = getattr(cell, "_dissolution_reference_owners", [])
        for j, (matrix, weight) in enumerate(zip(
                cell.coherentDomainMatrix, cell.coherentDomainOccupancy)):
            actual_owner = owner
            reference = provenance[j] if j < len(provenance) else None
            if reference is not None:
                kind, name = reference
                if kind == "film" and name not in {
                        c.name for c in self.source.uc_surface_list
                        if isinstance(c, Film)}:
                    raise ValueError("Nested interface replacement is unsupported")
                actual_owner = name if kind == "film" else None
            low = (matrix[2, 2]*positions[layer]+matrix[2, 3])*cell.a[2]
            high = low + matrix[2, 2]*spacing*cell.a[2]
            if high <= low:
                raise ValueError("Structural intervals must have positive height")
            # The paired interface sides share explicit cycle/index identity,
            # even when their frozen geometries have different displacements.
            interval = ((component_name, j, list(order).index(layer))
                        if order is not None and reference is None else
                        (component_name, float(low)))
            mat = np.array(matrix, copy=True)
            mat.flags.writeable = False
            marked = getattr(cell, "_optical_bookkeeping_domains", ())
            bookkeeping = bool(marked[j]) if j < len(marked) else False
            shifts = getattr(cell, "_optical_anchor_shift", None)
            yield _MaterialRecord(actual_owner, role, cell, mat, float(weight),
                                 float(low), float(high), interval, bookkeeping,
                                 shifts[j] if shifts is not None else 0.)

    def _complete_motif(self, height, depth):
        """Check material, not the arbitrary Film/interface component boundary.

        Only exactly full populations qualify; no occupancy cutoff is used.
        Native stacking roundoff in dimensionless matrices is allowed at 1e-12.
        The actual records and probabilities are never changed by this check.
        """
        for index in range(height-depth, height):
            if index >= 0:
                continue  # Explicit native top-Film growth.
            rank = len(self._intervals) + index
            if rank < 0:
                return False
            records = self._slot_records[rank]
            if len(records) != 1:
                return False
            record = records[0]
            geometry = self.surface._layer_domain_geometry(index)
            expected = geometry.film_uc
            matrix = self.surface._with_below_translation(
                geometry.film_matrix, expected)
            if (record.owner != self.top_film.name
                    or record.weight != _motif_population(self.top_film.unitcell)
                    or not np.array_equal(record.cell.basis, expected.basis)
                    or not np.array_equal(record.cell.names, expected.names)
                    or not np.array_equal(record.cell.a, expected.a)
                    or not np.array_equal(record.cell.alpha, expected.alpha)
                    or not np.allclose(record.matrix, matrix, rtol=0, atol=1e-12)
                    or any(record.cell.getLayerCrystallinity(layer)
                           != expected.getLayerCrystallinity(layer)
                           for layer in expected.crystallinity_layers)):
                return False
        return True

    def _growth_record(self, index):
        surface = self.surface
        geometry = surface._layer_domain_geometry(index)
        matrix = surface._with_below_translation(geometry.film_matrix, geometry.film_uc)
        return _MaterialRecord(self.top_film.name, "growth", geometry.film_uc,
                               matrix, _motif_population(self.top_film.unitcell),
                               0., 0., ("growth", index))

    def _termination_records(self, height):
        if self.exposure_policy != "native_or_unreconstructed":
            return
        surface = self.surface
        film_population = _motif_population(self.top_film.unitcell)
        geometry = surface._layer_domain_geometry(height-1)
        # A termination replaces this entire native reference slab. Its
        # selector/order labels can collapse many physical planes into one,
        # particularly in older reconstructed surface files. Count the slab's
        # c-axis repeats in Angstrom, then convert to parent structural layers;
        # _bind_underlying_component already validates the integer repeat ratio.
        repeats = int(np.rint(geometry.reference_uc.a[2]
                              / self.top_film.unitcell.a[2]))
        depth = repeats * len(self.top_film.layer_cycle.layers)
        if self._complete_motif(height, depth):
            for role, cell, matrix, weight in (
                ("termination", geometry.surface_uc, geometry.surface_matrix,
                 surface._termination_domain_occupancy[geometry.layer_id]),
                ("termination_reference", geometry.reference_uc,
                 geometry.reference_matrix, -film_population),
            ):
                yield _MaterialRecord(
                    self.top_film.name, role, cell,
                    surface._with_below_translation(matrix, cell), weight,
                    0., 0., (role, height))

    def _extra_records(self, height):
        return [*(self._growth_record(i) for i in range(max(0, height))),
                *self._termination_records(height)]

    def _placed_water(self, height, placements=None):
        """Place the continuous ambient at the exposed front in Angstrom."""
        if self.surface.water is None:
            return None
        water = copy.deepcopy(self.surface.water, {id(self.surface): None})
        water.__dict__.pop("_surface_owner", None)
        water._bounded_surface_owner_name = self.surface.name
        water.name = self._water_name
        water.pos_absolute = height
        water._placements = placements
        return water

    def _material_components(self, records, *, combine_placements=False, origins=None):
        """Group selected motif placements without constructing a crystal."""
        components = {}
        # Keep domains grouped to avoid one expensive optical component per
        # atomic plane. The native UnitCell still owns all scattering math.
        groups = {}
        placements = {}
        for record in records:
            # Preserve protected zero-weight domains for their geometry;
            # only explicitly marked subtraction slots are optically inert.
            group = (self.surface.name if record.role in {
                "growth", "termination", "termination_reference"}
                else record.interval[0])
            key = (group, id(record.cell))
            if key not in groups:
                cell = copy.copy(record.cell)
                cell.basis = cell.basis.copy()
                cell.basis_0 = cell.basis_0.copy()
                cell.coherentDomainMatrix = []
                cell.coherentDomainOccupancy = []
                cell._optical_bookkeeping_domains = []
                if getattr(record.cell, "_optical_anchor_shift", None) is not None:
                    cell._optical_anchor_shift = []
                groups[key] = cell
                if origins is not None:
                    origins[id(cell)] = record.cell
                components.setdefault(group, []).append(cell)
            cell = groups[key]
            if combine_placements:
                # The kinematic amplitude is linear in occupancy for a given
                # motif and affine transform. Preserve first-occurrence order.
                placement = (key, record.matrix.tobytes())
                index = placements.get(placement)
                if index is not None:
                    cell.coherentDomainOccupancy[index] += record.weight
                    continue
                placements[placement] = len(cell.coherentDomainMatrix)
            cell.coherentDomainMatrix.append(record.matrix)
            cell.coherentDomainOccupancy.append(record.weight)
            cell._optical_bookkeeping_domains.append(record.optical_bookkeeping)
            if getattr(cell, "_optical_anchor_shift", None) is not None:
                cell._optical_anchor_shift.append(record.optical_anchor_shift)
        source = self.source
        cells = []
        for name, parts in components.items():
            reuse = combine_placements and _native_linear_cells(parts)
            material = _KinematicMaterial if reuse else _FrozenMaterial
            cells.append(material(parts, name, source.reference_area))
        return cells

    def _crystal(self, records, *, water=None, combine_placements=False,
                 state_index=None):
        source = self.source
        cells = self._material_components(
            records, combine_placements=combine_placements
        )
        if water is not None:
            cells.append(water)
        count = len(cells)
        # Overlayers are common native components at the realized mean front,
        # not removable material or height-dependent terrace decorations.
        cells.extend(copy.deepcopy(component) for component, _, _ in self._overlayers)
        crystal = SXRDCrystal(
            copy.deepcopy(source.uc_bulk), *cells,
            reference_uc=source.reference_uc,
            reference_rotation=source.reference_rotation, atten=source.atten)
        crystal.enable_uc_stacking = False
        if getattr(source, "_optical_water_attachment", None):
            # Keep the original Film identities for optical water placement.
            # Materialized states contain only frozen atomic components.
            crystal._optical_water_parent = (source, state_index)
        # Materialized states inherit solver choices; anchored edits are
        # rendered by the parent against the original film identities.
        for option in ("_optical_water_solver", "_optical_slab_size",
                       "_optical_slice_width", "_optical_water_slice_width",
                       "_optical_profile_enabled"):
            if hasattr(source, option):
                setattr(crystal, option, getattr(source, option))
        crystal.weights = np.r_[np.ones(count),
                                [weight for _, weight, _ in self._overlayers]]
        crystal.weights_0 = crystal.weights.copy()
        crystal.domains = ([copy.deepcopy(self.domains) for _ in range(count)]
                           + [copy.deepcopy(domains)
                              for _, _, domains in self._overlayers])
        placements = getattr(source, "_selected_placements", {})
        crystal._selected_placements = {
            cell.name: placements[cell.name] for cell in cells
            if cell.name in placements}
        if water is not None and self.surface.name in placements:
            crystal._selected_placements[water.name] = placements[self.surface.name]
        crystal._inc_eval_cache = getattr(source, "_inc_eval_cache", None)
        crystal._inc_bulk_key = getattr(source, "_inc_bulk_key", None)
        crystal._inc_trace = getattr(source, "_inc_trace", None)
        crystal._inc_selection = getattr(source, "_inc_selection", ())
        _copy_geometry(source, crystal)
        return crystal

    def _selected_material(self, index):
        """Select and validate material without constructing scattering objects."""
        if int(index) != index or index < self.minimum:
            raise ValueError("State index is below exhaustion or is not integer")
        index = int(index)
        keep = len(self._intervals) + min(index, 0)
        retained = [r for r, k in zip(self._removable, self._ranks) if k < keep]
        extra = self._extra_records(index)
        records = [*self._protected, *retained, *extra]
        inventory = _inventory(records, self.source.reference_area)
        for owner in self.films:
            inventory.setdefault(owner, {})
        if any(v < -1e-10 for values in inventory.values() for v in values.values()):
            raise ValueError("Exposed motif creates negative material inventory")
        if self._separate_scattering:
            retained = [r for r, k in zip(self._scattering_records,
                                          self._scattering_ranks)
                        if k < keep]
        return keep, retained, extra, inventory

    def _iter_kinematic_amplitudes(self, indices, h, k, l):  # noqa: E741
        """Stream complete native amplitudes using material prefixes.

        HKL is in the configured reference frame (r.l.u.); amplitudes are in
        electrons per reference lateral cell. Native component-domain scaling
        and FrozenMaterial's cell-area conversion remain the only area factors.
        The plan and all cell copies live only for this request.
        """
        indices = list(indices)
        if any(b <= a for a, b in zip(indices, indices[1:])):
            raise ValueError("Kinematic state indices must be strictly increasing")
        selections = []
        cells = {id(r.cell): r.cell for r in self.records}
        for index in indices:
            keep, _, extra, _ = self._selected_material(index)
            selections.append((int(index), keep, extra))
            cells.update((id(r.cell), r.cell) for r in extra)
        # Preserve custom-cell/callback behavior through the complete-state
        # oracle rather than assuming that an unknown evaluator is additive.
        bulk = self.source.uc_bulk
        native_cells = [bulk, *cells.values()]
        water = self.surface.water
        native_water = (water is None or
                        (type(water) is WaterModel and "F_uc" not in water.__dict__))
        if (self._separate_scattering or not native_water
                or not _native_linear_cells(native_cells)):
            for index in indices:
                yield int(index), self.state(index).crystal.F(h, k, l)
            return
        if not indices:
            return

        coordinates, shape = _broadcast_kinematic_hkl(h, k, l)
        hkl = np.vstack(coordinates)
        reuse_motifs = getattr(self.source, "_inc_eval_cache", None) is not None
        common = self._crystal(() if reuse_motifs else self._protected)
        protected = common.F(*coordinates)
        # Removable components share outer domains. Their native carrier must
        # not borrow the independent domains of a common overlayer.
        carrier = None
        if not reuse_motifs:
            carrier = common if self._protected else self._crystal(self._removable[:1])
        templates = {}
        for key, original in cells.items():
            cell = copy.copy(original)
            cell.basis = cell.basis.copy()
            cell.basis_0 = cell.basis_0.copy()
            cell.setReferenceUnitCell(self.source.reference_uc,
                                      self.source.reference_rotation)
            templates[key] = cell

        def native_amplitude(records):
            grouped = {}
            for record in records:
                key = id(record.cell)
                if key not in grouped:
                    cell = copy.copy(templates[key])
                    cell.coherentDomainMatrix = []
                    cell.coherentDomainOccupancy = []
                    grouped[key] = cell
                grouped[key].coherentDomainMatrix.append(record.matrix)
                grouped[key].coherentDomainOccupancy.append(record.weight)
            if not grouped:
                return 0.
            component = _FrozenMaterial(
                grouped.values(), "kinematic_terms", self.source.reference_area)
            return sum(carrier._iter_scaled_contributions(
                0, hkl, lambda _unused, h, k, ell: component.F_uc(h, k, ell)))

        if reuse_motifs:
            amplitude_for_records = self._translated_motif_evaluator(hkl, templates)
            protected = protected + amplitude_for_records(self._protected)
        else:
            amplitude_for_records = native_amplitude
        water_terms = self._water_amplitudes(hkl) if water is not None else ()
        retained_amplitude = np.zeros_like(protected)
        growth_amplitude = np.zeros_like(protected)
        previous_keep = previous_growth = 0
        for index, keep, extra in selections:
            for rank in range(previous_keep, keep):
                retained_amplitude += amplitude_for_records(self._slot_records[rank])
            growth_amplitude += amplitude_for_records(
                r for r in extra if r.role == "growth"
                and r.interval[1] >= previous_growth)
            termination = amplitude_for_records(r for r in extra if r.role != "growth")
            amplitude = (protected + retained_amplitude
                         + growth_amplitude + termination)
            if water_terms:
                height = self._front_height(index)
                amplitude += sum(base * np.exp(1j*qz*height)
                                 for base, qz in water_terms)
            yield index, amplitude.reshape(shape)
            previous_keep, previous_growth = keep, max(0, index)

    def _water_amplitudes(self, hkl):
        """Return area-scaled intrinsic amplitudes and terrace-normal Q in Å⁻¹."""
        water = self._placed_water(0.)
        normal_q = []
        scale = self.surface.uc_area / water.uc_area

        def intrinsic(_surface, h, k, ell):
            frame = np.vstack((h, k, ell))
            normal_q.append((water.B_mat @ water.refHKLTransform)[2] @ frame)
            return scale * water.F_uc(h, k, ell)

        index = self.source.getUcIndex(self.surface.name)
        amplitudes = list(self.source._iter_scaled_contributions(index, hkl, intrinsic))
        return tuple(zip(amplitudes, normal_q))

    def _translated_motif_evaluator(self, hkl, templates):
        """Reuse each motif at fixed outer HKL and Cartesian linear transform."""
        placement = self.source._selected_placements.get(self.surface.name)
        phase = 1.
        if placement is not None:
            rotation, delta = placement
            if np.any(delta):
                phase = np.exp(2j * np.pi * (delta @ hkl))
            hkl = rotation @ hkl
        frames = [(matrix @ hkl, occupancy * phase)
                  for matrix, occupancy in self.domains]
        coordinates = {}
        motifs = {}
        trace = self.source._inc_trace

        def evaluate(records):
            placements = []
            for record in records:
                if record.weight == 0.:
                    continue
                key = id(record.cell)
                template = templates[key]
                linear = record.matrix[:, :3]
                shift = record.matrix[:, 3]
                for i, (frame, scale) in enumerate(frames):
                    cache_key = key, i, linear.tobytes()
                    if trace is not None:
                        owner = (self.surface.name if record.role in {
                            "growth", "termination", "termination_reference"}
                            else record.interval[0])
                        trace(DomainEvent(self.source._inc_selection, owner,
                                          "reuse" if cache_key in motifs else "compute",
                                          "native motif at fixed transformed HKL"))
                    if cache_key not in motifs:
                        motif = copy.copy(template)
                        motif.coherentDomainMatrix = [
                            np.column_stack((linear, np.zeros(3)))]
                        motif.coherentDomainOccupancy = [1.]
                        area_ratio = self.source.reference_area / motif.uc_area
                        motifs[cache_key] = scale * area_ratio * motif.F_uc(*frame)
                    if (key, i) not in coordinates:
                        coordinates[key, i] = template.refHKLTransform @ frame
                    placements.append((record.weight, motifs[cache_key], shift,
                                       coordinates[key, i]))
            return _sum_motif_placements(placements) if placements else 0.

        return evaluate

    def _front_height(self, index):
        """Return the physical structural-front coordinate in Angstrom."""
        if index <= 0:
            return self._heights[len(self._intervals)+index]
        return (self.surface.below_H
                + (index//len(self.surface.layer_order)
                   + self.surface.layerpos[index % len(self.surface.layer_order)]
                   - self.surface.layerpos[0])*self.top_film.unitcell.a[2])

    def _front(self, index):
        """Select the native records and exposed material at a height in layers."""
        keep, retained, extra, inventory = self._selected_material(index)
        index = int(index)
        records = [*self._protected, *retained, *extra]
        height = self._front_height(index)
        # Owners of the topmost non-empty retained step form the exposed front.
        top = next((slot for slot in reversed(self._slot_records[:keep]) if slot), ())
        exposed = (tuple(sorted({r.owner for r in top}))
                   if keep else (self.protected_owner,))
        if index > 0:
            exposed = (self.top_film.name,)
        elif keep:
            # Use the same topmost retained step as above, not the ladder
            # position: by height they can differ for relaxed interfaces.
            intervals = {r.interval for r in top}
            protected = {r.owner or "__bulk__" for r in self._protected
                         if r.interval in intervals and r.weight > 0}
            exposed = tuple(sorted(set(exposed) | protected))
        front = _SurfaceHeightState(index, float(height), exposed, inventory, None)
        return front, records

    def state(self, index):
        """Build one complete state; index zero is the nominal Film boundary."""
        front, records = self._front(index)
        crystal = self._crystal(
            records, water=self._placed_water(front.front_height_A),
            state_index=front.index,
        )
        return replace(front, crystal=crystal)

    def _weighted_kinematic_records(self, indices, probabilities):
        """Weight each nested layer by the probability that it survives."""
        yield from self._protected
        heights = np.asarray(indices, dtype=int)
        mass = np.asarray(probabilities)
        active = np.flatnonzero(mass)
        active = active[np.argsort(heights[active])]
        heights, mass = heights[active], mass[active]
        if not len(heights):
            return
        # Sum from the high end directly to retain very small positive tails.
        tail = np.r_[np.cumsum(mass[::-1])[::-1], 0.]
        for record, rank in zip(self._scattering_records, self._scattering_ranks):
            # The retained prefix must include zero-based layer rank.
            threshold = rank + 1 - len(self._intervals)
            weight = tail[np.searchsorted(heights, threshold)]
            if weight:
                yield replace(record, weight=record.weight * weight)
        for layer in range(heights[-1]):
            record = self._growth_record(layer)
            weight = tail[np.searchsorted(heights, layer, side="right")]
            yield replace(record, weight=record.weight * weight)
        for height, probability in zip(heights, mass):
            for record in self._termination_records(int(height)):
                yield replace(record, weight=record.weight * probability)

    def averaged_crystal(self, indices, probabilities, *, combine_placements=False):
        """Build the probability-weighted crystal for the selected heights.

        Kinematic callers may combine identical placements and reuse a native
        motif amplitude across translations. Optical callers retain individual
        domains and their bookkeeping metadata.
        """
        # Protected material is independent of the surface distribution. Keep
        # its original coordinates and weights once, including signed interface
        # references; only removable populations carry state probabilities.
        if combine_placements:
            records = self._weighted_kinematic_records(indices, probabilities)
        else:
            records = list(self._protected)
            for index, probability in zip(indices, probabilities):
                if probability == 0:
                    continue
                keep = len(self._intervals) + min(int(index), 0)
                selected = [*(r for r, k in zip(self._scattering_records,
                                                 self._scattering_ranks) if k < keep),
                            *self._extra_records(int(index))]
                records.extend(replace(r, weight=r.weight * probability)
                               for r in selected)
        water = None
        if self.surface.water is not None:
            heights = np.array([self._front_height(int(i)) for i in indices])
            weights = np.array(probabilities, copy=True)
            water = self._placed_water(0., (heights, weights))
        return self._crystal(
            records, water=water, combine_placements=combine_placements)

    def _snapshot(self):
        indices, probabilities, certificate = bounded_height_states(
            self.profile, self.minimum, support=self.surface.height_support)
        return self, indices, probabilities, certificate

    def _average(self):
        _, indices, probabilities, _ = self._snapshot()
        return self.averaged_crystal(indices, probabilities)

    def _evaluate_kinematic(self, h, k, ell, *, prepared=None):
        _, indices, probabilities, _ = self._snapshot()
        average = self.averaged_crystal(indices, probabilities, combine_placements=True)
        # Only averaged material must commute with probability weighting.
        # Native overlayers are common components evaluated without averaging.
        cells = [average.uc_bulk, *(cell for c in average.uc_surface_list
                                   if isinstance(c, _FrozenMaterial)
                                   for cell in c.cells)]
        water = self.surface.water
        if (_native_linear_cells(cells) and (water is None or
                (type(water) is WaterModel and "F_uc" not in water.__dict__))):
            if prepared is not None and self._can_batch_native_material(average):
                # These cells belong exclusively to the detached rod-loop snapshot.
                for component in average.uc_surface_list:
                    if type(component) is _KinematicMaterial:
                        for cell in component.cells:
                            cell._prepared_fit_basis = cell._fit_basis_key(
                                cell._coherent_basis())
                        component._prepared_fit_states = _material_states(
                            component.cells)
                prepared[self.source._inc_selection] = self, average
            return self._source_components(average.evaluate_kinematic(h, k, ell))
        # Unknown evaluators need not commute with probability averaging.
        # Keep their complete-state behavior and component decomposition.
        bulk = total = 0.
        components = {}
        for index, probability in zip(indices, probabilities):
            if not probability:
                continue
            result = self.state(int(index)).crystal.evaluate_kinematic(h, k, ell)
            bulk = bulk + probability * result.bulk
            total = total + probability * result.total
            for component in result.components:
                components[component.name] = (components.get(component.name, 0.)
                                              + probability * component.amplitude)
        result = KinematicAmplitudeResult(bulk, tuple(
            KinematicComponentAmplitude(index, name, value)
            for index, (name, value) in enumerate(components.items())), total)
        return self._source_components(result)

    def _can_batch_native_material(self, average):
        from ._CTRdomains import _walk_sources
        from .CTRfilm import PoissonSurface, SkellamSurface

        for _, owner in _walk_sources(self.source):
            if type(owner) is UnitCell:
                if not owner._fit_cacheable():
                    return False
            elif (type(owner) not in (PoissonSurface, SkellamSurface, Film,
                                      EpitaxyInterface, WaterModel)
                  or "F_uc" in owner.__dict__):
                return False
        # Composite overlayers can carry custom generated layer evaluators.
        return all(type(c) in (_KinematicMaterial, UnitCell, WaterModel)
                   for c in average.uc_surface_list)

    def _source_components(self, result):
        """Attribute the ambient contribution to its owner on the public crystal."""
        if self.surface.water is None:
            return result
        values = {c.name: c.amplitude for c in result.components}
        ambient = values.pop(self._water_name)
        values[self.surface.name] = values.get(self.surface.name, 0.) + ambient
        parts = tuple(KinematicComponentAmplitude(i, c.name,
                      values[c.name] if c.name in values else np.zeros_like(ambient))
                      for i, c in enumerate(self.source.uc_surface_list))
        return KinematicAmplitudeResult(result.bulk, parts, result.total)

    def _optical_snapshot(self, *, direct=False):
        """Retain analytic references; otherwise use the all-state union grid."""
        from ._CTRincoherent_dwba import _regrid_model
        from .CTRopticalfit import _average_terraces
        _, indices, probabilities, _ = self._snapshot()
        average = self.averaged_crystal(indices, probabilities)
        records, model, profile = average.dwba._atomic_model_snapshot()
        if profile.continuous is not None:
            # Native analytic water requires its onset/reference metadata.
            # A sampled union grid cannot replace that physical reference.
            # State-specific ensembles use each native reference separately;
            # shared continuous references retain their explicit rejection.
            return records, model, profile
        # A termination's slab edges can move when atoms are averaged first.
        # Use the same dry propagation medium as the zero-strength fit.
        profiles = []
        if direct and not self._overlayers and self._accepts_placement(self.source):
            # Bare DWBA needs no per-film inventory or Maxwell material density.
            from ._CTRoptical_snapshot import _DryMaterial
            assembly = _DryMaterial(self, average)
            with average.dwba.batch():
                for index, probability in zip(indices, probabilities):
                    if probability:
                        _, selected = self._front(int(index))
                        profiles.append((probability, assembly._snapshot(selected)[2]))
        else:
            for index, probability in zip(indices, probabilities):
                if probability:
                    state = self.state(int(index)).crystal.dwba
                    profiles.append((probability, state._atomic_model_snapshot()[2]))
        grid = _average_terraces(profile, profiles)
        return records, _regrid_model(model, profile, grid.values[:, 0]), grid
    def statistics(self):
        """Return realized front moments and species inventories, with tail audit.

        Heights are Angstrom; atom counts are per reference lateral area.
        A porous interface's front coordinate is not a unique atomic surface.
        """
        from dataclasses import asdict
        path, indices, probabilities, certificate = self._snapshot()
        states = [path.state(int(j)) for j in indices]
        heights = np.array([s.front_height_A for s in states])
        mean_index = float(probabilities @ indices)
        variance_index = float(probabilities @ (indices-mean_index)**2)
        mean = float(probabilities @ heights)
        variance = float(probabilities @ (heights-mean)**2)
        inventory = {}
        exposed = {}
        for state, p in zip(states, probabilities):
            for owner, atoms in state.inventory.items():
                values = inventory.setdefault(owner, {})
                for species, number in atoms.items():
                    values[species] = values.get(species, 0.) + float(p*number)
            for owner in state.exposed_owners:
                exposed[owner] = exposed.get(owner, 0.) + float(p)
        # Report additions/removals state by state: changes of termination
        # chemistry must not be hidden by cancellation in the ensemble mean.
        added, removed = {}, {}
        for state, p in zip(states, probabilities):
            for owner in path.films:
                initial = path.initial_inventory.get(owner, {})
                current = state.inventory.get(owner, {})
                for species in initial.keys() | current.keys():
                    delta = current.get(species, 0.) - initial.get(species, 0.)
                    for target, value in ((added, max(delta, 0.)),
                                          (removed, max(-delta, 0.))):
                        atoms = target.setdefault(owner, {})
                        atoms[species] = atoms.get(species, 0.) + float(p*value)
        # For omitted positive indices, |z| <= |z0| + a_c*(J+1).
        # This conservative bound covers unequal top-cycle spacings. Include
        # the explicitly reported redistribution of upper-tail probability.
        scale = float(path.top_film.unitcell.a[2])
        intercept = abs(path.nominal_height_A) + scale
        first_bound = (intercept*certificate.omitted_probability
                       + scale*certificate.omitted_first_moment)
        second_bound = (intercept**2*certificate.omitted_probability
                        + 2*intercept*scale*certificate.omitted_first_moment
                        + scale**2*certificate.omitted_second_moment)
        first_bound += certificate.omitted_probability*float(np.max(abs(heights)))
        second_bound += certificate.omitted_probability*float(np.max(heights**2))
        return dict(parent_mean_index=self.profile.expected_height_change,
                    parent_variance_index2=self._parent_variance(),
                    realized_mean_index=mean_index,
                    realized_variance_index2=variance_index,
                    mean_front_height_A=mean, variance_front_height_A2=variance,
                    rms_front_height_A=float(np.sqrt(variance)),
                    exhausted_probability=float(probabilities[0]),
                    exhausted_index=path.minimum, exposed_owner_probabilities=exposed,
                    initial_inventory=path.initial_inventory,
                    remaining_inventory=inventory, added_inventory=added,
                    removed_inventory=removed, support=asdict(certificate),
                    height_first_moment_error_bound_A=first_bound,
                    height_second_moment_error_bound_A2=second_bound,
                    interface_support_audit=path.interface_support_audit,
                    interface_owners=path.interface_owners)

    def _parent_variance(self):
        from .CTRdistributions import PoissonProfile
        if isinstance(self.profile, PoissonProfile):
            _, _, fraction = self.profile._step_parameters()
            return self.profile.rate + fraction * (1 - fraction)
        return self.profile.variance
