"""Freeze the physical optical stacks and material inventories of a CTR model."""

import copy
import hashlib
import io
import pickle
import re
from dataclasses import dataclass, replace
from functools import lru_cache

import numpy as np

from .CTRcalc import SXRDCrystal
from .CTRdwba import _hash_record_geometry, _record_descriptor
from .CTRfilm import (
    EpitaxyInterface, Film, PoissonSurface, RoughSurface, SkellamSurface,
    SublatticeFilm, _FrozenMaterial,
)
from .CTRincoherent import SurfaceHeightDomains
from .CTRoptics import HC_KEV_ANGSTROM, StratifiedProfile, _optical_profile
from .CTRuc import UnitCell, WaterModel
from .CTRutil import Parameter, atomic_number, special_numbers
from ._CTRfit_cache import _dwba_crystal_key, _dwba_work, _fingerprint
from ._CTRincoherent_dwba import _flat_crystal
from ._CTRoptical_modifiers import Layer
from ._CTRoptical_water import FrozenWater, freeze_water
from ._CTRwater_analytic import _AnalyticWaterReference


def _array(values):
    result = np.array(values, dtype=float, order="C", copy=True)
    result.setflags(write=False)
    return result


@dataclass(frozen=True)
class FrozenFilm:
    delta_beta: np.ndarray
    rho: np.ndarray
    material_optics: np.ndarray
    material_density: float
    bottom: float
    top: float
    growth_heights: np.ndarray
    growth_weights: np.ndarray
    terrace_indices: tuple = ()


@dataclass(frozen=True)
class OpticalState:
    state_id: object
    probability: float
    profile: StratifiedProfile
    films: dict
    phase_origin: float
    surface_z: float | None = None
    water: FrozenWater | None = None
    native_profile: StratifiedProfile | None = None


@dataclass(frozen=True)
class OpticalGroup:
    domain_id: tuple
    probability: float
    optical_reference: str
    incoherent_fraction: float
    common: StratifiedProfile
    states: tuple
    native_profile: StratifiedProfile | None = None


@dataclass(frozen=True)
class OpticalSnapshot:
    energy_eV: float
    groups: tuple
    reference_001: np.ndarray
    has_water: bool
    source_fingerprint: bytes
    water_slice_width: float = 0.25


@dataclass(frozen=True)
class SourceState:
    state_id: object
    probability: float
    crystal: SXRDCrystal | None
    front: object = None


@dataclass(frozen=True)
class SourceGroup:
    domain_id: tuple
    probability: float
    optical_reference: str
    incoherent_fraction: float
    common_crystal: SXRDCrystal
    states: tuple
    parent: SXRDCrystal
    height_plan: object = None


def _source_groups(model, *, domain_id=None, direct=False):
    """Materialize terrace states conditional on each populated outer domain."""
    if not isinstance(model, (SXRDCrystal, SurfaceHeightDomains)):
        raise TypeError(f"Optical fitting does not support {type(model).__name__}")
    model = copy.deepcopy(model)
    wrapper = isinstance(model, SurfaceHeightDomains)
    source = model.coherent_model if wrapper else model
    shared_plan = None
    for ids, probability in source._domain_plan().select(domain_id):
        parent = source._materialize_inc(ids) if source._has_inc_domains() else source
        if any(isinstance(c, SublatticeFilm) for c in parent.uc_surface_list):
            if wrapper:
                raise ValueError('Parallel sublattices require an explicit joint '
                                 'height model for incoherent optical states')
            yield SourceGroup(ids, probability, 'single', 0., parent,
                              (SourceState(None, 1., parent),), parent)
            continue
        if not wrapper and not parent._has_height_boundary():
            yield SourceGroup(
                ids,
                probability,
                "single",
                0.0,
                parent,
                (SourceState(None, 1.0, parent),),
                parent,
            )
            continue
        plan = None
        if parent._has_height_boundary():
            if shared_plan is None:
                plan = parent._surface_state_plan(model.surface if wrapper else None)
            else:
                plan = shared_plan._with_placement(parent)
            # Only the dry, native placement path has identical material
            # selection across poses. Defer selection until after projection.
            use_records = (direct and not plan._overlayers
                           and plan._accepts_placement(parent))
            if use_records:
                shared_plan = plan
            _, indices, masses, _ = plan._snapshot()
            states = []
            for i, p in zip(indices, masses):
                if p > 0 and use_records:
                    states.append(SourceState(int(i), float(p), None))
                elif p > 0:
                    front = plan.state(int(i))
                    states.append(SourceState(int(i), float(p), front.crystal, front))
            # Keep the tagged atomic reference separate. The renderer already
            # has all terrace profiles and builds their propagation grid once.
            common = plan.averaged_crystal(indices, masses)
        else:
            conditional = copy.copy(model)
            conditional._coherent_model = parent
            heights = conditional._height_population(parent)
            states = [
                SourceState(
                    h.layer_number,
                    h.probability,
                    _flat_crystal(conditional, h.layer_number),
                )
                for h in heights
                if h.probability > 0
            ]
            common = parent
        policy = model.optical_reference if wrapper else "shared"
        fraction = model._validated_fraction() if wrapper else 0.0
        yield SourceGroup(
            ids, probability, policy, fraction, common, tuple(states), parent, plan
        )


@lru_cache(maxsize=256)
def _electrons(name):
    if name in special_numbers:
        raise ValueError(
            f"An electron count is required for special scattering factor {name!r}"
        )
    match = re.fullmatch(r"([A-Z][a-z]?)(?:(\d*)([+-]))?", str(name))
    if match is None:
        raise ValueError(f"Unknown electron composition for scattering factor {name!r}")
    element, amount, sign = match.groups()
    charge = (int(amount or 1) if sign else 0) * (-1 if sign == "-" else 1)
    return atomic_number(element) - charge


def _composition(cell, layer=None):
    mask = slice(None) if layer is None else cell._crystallinity_labels() == layer
    occ = cell.basis[mask, 6]
    factors = cell.f[mask]
    electrons = occ @ np.array([_electrons(n) for n in np.asarray(cell.names)[mask]])
    f0 = factors[:, :5].sum(axis=1) + factors[:, 10] + factors[:, 11]
    forward = np.array([occ @ f0, occ @ factors[:, 12]])
    scale = 2.8179403262e-5 * (HC_KEV_ANGSTROM / (cell._E * 1e-3)) ** 2 / (2 * np.pi)
    return electrons, forward * scale


class _TerraceInputs(pickle.Pickler):
    """Hash native material contents independently of fit setter bookkeeping."""

    def reducer_override(self, obj):
        """Ignore fit readbacks while retaining the actual basis and weights."""
        kind = type(obj)
        if kind is Parameter:
            omit = "value"
        elif kind in (UnitCell, EpitaxyInterface, Film, PoissonSurface, SkellamSurface,
                      WaterModel, Layer):
            omit = "_basis_parvalues"
        else:
            return NotImplemented
        return kind, (), {k: v for k, v in vars(obj).items() if k != omit}


def _terrace_token(structure):
    # prepareFit reads the initial structure without applying a trial. The
    # first setter fills fit readbacks even if the physical inputs match.
    buffer = io.BytesIO()
    _TerraceInputs(buffer, protocol=5).dump(structure)
    return hashlib.blake2b(buffer.getbuffer(), digest_size=20).digest()


class _TerraceCache:
    """One dry structural generation, with bounded flat-state array storage."""

    def __init__(self):
        self.averages = {}
        self.packings = {}
        self.flats = {}
        self.remaining = 32 * 1024**2

    def _flat(self, crystal, previous):
        # A rate change can add heights or change their probabilities without
        # changing the material at a given height. Include the entire detached
        # material, placement and orientation, never just the height index.
        key = _dwba_crystal_key(crystal)
        if key is None:
            return crystal.dwba._atomic_model_snapshot()
        if key in previous.flats:
            model, profile = previous.flats[key]
            records = crystal.dwba._live_records(require_native=False)
        else:
            # Validation can follow an ensemble evaluation in the same fit.
            # Consume its material without duplicating this private flat cache.
            records, model, profile = _fit_atomic_snapshot(
                crystal, publish=False, token=key
            )
        self._retain(key, model, profile)
        return records, model, profile

    def _retain(self, key, model, profile):
        # Only the planar arrays feed the per-film inventory. Reacquire live
        # record ownership on every hit. No detached flat crystals survive.
        size = (model.reference_shares.nbytes + model.layer_reference_shares.nbytes
                + profile.values.nbytes + profile.boundaries.nbytes)
        if size <= self.remaining:
            self.flats[key] = model, profile
            self.remaining -= size


class _DryMaterial:
    """Assemble native dry terraces directly in their average's reference frame."""

    def __init__(self, plan, common):
        self.plan = plan
        self.common = common
        self.templates = {}
        bulk = self.common.uc_bulk
        # The substrate composition enters the whole stack. Only its reciprocal
        # frame enters a finite component's normal transform and shift in Å.
        self.frame = _fingerprint(
            self.common.dwba.orientation, bulk.B_mat, bulk.refHKLTransform
        )
        try:
            self.bulk = _terrace_token(bulk)
        except (pickle.PicklingError, AttributeError, TypeError, RecursionError):
            self.bulk = None

    def _cell_key(self, cell, origin):
        # The same immutable plan motif occurs at many heights. Serialize it
        # once per pose, then include the actual selected translations, signed
        # weights and optical bookkeeping. Never use object IDs across trials.
        if id(origin) not in self.templates:
            self.templates[id(origin)] = origin, _terrace_token(origin)
        return (self.templates[id(origin)][1], _fingerprint(
            cell.coherentDomainMatrix, cell.coherentDomainOccupancy,
            cell._optical_bookkeeping_domains,
            getattr(cell, "_optical_anchor_shift", ()),
        ))

    def _snapshot(self, selected, current=None, previous=None):
        origins = {}
        parts = self.plan._material_components(selected, origins=origins)
        for part in parts:
            part.setReferenceUnitCell(self.common.reference_uc,
                                      self.common.reference_rotation)
        native = self.common.dwba
        records = tuple(native._solid_records(
            parts, [1.] * len(parts), [self.plan.domains] * len(parts)
        ))
        if self.bulk is None:
            return native._assemble_atomic_snapshot(records, parts)
        try:
            keys = tuple(("terrace_planes", _terrace_token((
                self.frame, part.name, self.plan.domains,
                self.common._selected_placements.get(part.name),
                tuple(self._cell_key(cell, origins[id(cell)]) for cell in part.cells),
            ))) for part in parts)
        except (pickle.PicklingError, AttributeError, TypeError, RecursionError):
            return native._assemble_atomic_snapshot(records, parts)
        key = ("dry", self.bulk, self.frame, keys)
        if previous is not None and key in previous.flats:
            model, profile = previous.flats[key]
        else:
            _, model, profile = native._assemble_atomic_snapshot(
                records, parts, component_keys=keys
            )
        if current is not None:
            current._retain(key, model, profile)
        return records, model, profile


def _fit_atomic_snapshot(crystal, *, publish=True, token=None):
    """Reuse detached terrace arrays and rebind records to this trial's cells."""
    native = crystal.dwba
    work = _dwba_work.get()
    if (work is None or native._batch_snapshot is not None
            or crystal._has_height_boundary()):
        return native._atomic_model_snapshot()
    if token is None:
        token = _dwba_crystal_key(crystal)
    if token is None:
        return native._atomic_model_snapshot()
    key = ("terrace_material", token)
    cached = work.get(key)
    if cached is not None:
        model, profile = cached
        records = native._live_records()
        if model.descriptors == tuple(_record_descriptor(r) for r in records):
            geometry = _hash_record_geometry(records)
            model = replace(
                model, geometry_fingerprint=geometry,
                decomposition_fingerprint=model.decomposition_fingerprint + geometry,
            )
            result = records, model, profile
            if native._batch_depth:
                native._batch_snapshot = result
            return result
    records, model, profile = native._atomic_model_snapshot()
    spec = profile.continuous
    # Other continuous solvers hold a live water model and density closures.
    # Never carry those objects or live atomic records between fit proposals.
    if publish and (spec is None or isinstance(spec, _AnalyticWaterReference)):
        size = (model.reference_shares.nbytes + model.layer_reference_shares.nbytes
                + profile.values.nbytes + profile.boundaries.nbytes)
        if spec is not None:
            size += len(spec.fingerprint) + sum(
                a.nbytes for a in vars(spec).values() if isinstance(a, np.ndarray)
            )
        work.put(key, (model, profile), size)
    return records, model, profile


def _capture(crystal, digest, water_slice_width, profiles, terraces=None,
             *, material=None):
    with crystal.dwba.batch():
        crystal.dwba._batch_profiles = profiles
        if material is not None:
            assembly, selected = material
            records, model, profile = assembly._snapshot(selected, *terraces)
        elif terraces is None:
            records, model, profile = _fit_atomic_snapshot(crystal)
        else:
            current, previous = terraces
            records, model, profile = current._flat(crystal, previous)
    analytic = profile.continuous
    digest.update(_hash_record_geometry(records, include_identity=False))
    digest.update(profile.values.tobytes())
    digest.update(profile.boundaries.tobytes())
    for record in records:
        c = record.cell
        digest.update(
            repr(
                (
                    record.component_name,
                    record.role,
                    record.component_weight,
                    tuple(float(w) for _, w in record.outer_domains),
                )
            ).encode()
        )
        digest.update(c.basis.tobytes())
        if isinstance(c, WaterModel):
            digest.update(c.f.tobytes())
            digest.update(repr((c.type, c._settings(), c.pw, c.pos_absolute)).encode())
            if analytic is not None:
                digest.update(analytic.fingerprint)
        else:
            digest.update(c.f.tobytes())
            digest.update(np.asarray(c.coherentDomainOccupancy, dtype=float).tobytes())
            digest.update(
                np.asarray(
                    [c.getLayerCrystallinity(i) for i in c.crystallinity_layers]
                ).tobytes()
            )
    native_profile = profile
    model, profile, frozen_water = freeze_water(
        records, model, profile, water_slice_width
    )
    return (
        records,
        model,
        StratifiedProfile(_array(profile.values), _array(profile.boundaries),
                          periodic_layers=profile.periodic_layers),
        frozen_water,
        native_profile,
    )


def _with_frozen_water(base, edited, atomic):
    """Carry sharp-water contrast metadata onto an edited solid optical grid."""
    reference = base.continuous
    if reference is None:
        return edited
    if not isinstance(reference, _AnalyticWaterReference) or np.any(reference.widths):
        raise NotImplementedError("A stepwise water reference is required.")
    if not np.all(np.isin(reference.centers, edited.boundaries)):
        raise ValueError("The edited grid did not preserve all water onset planes.")
    # The water perturbation uses the original onset planes and density.
    # The distorted fields use the total slab values including added material.
    shares = _array(atomic.reference_shares[:, ::-1])
    digest = hashlib.blake2b(reference.fingerprint, digest_size=32)
    for value in (edited.values, edited.boundaries, shares):
        digest.update(value.tobytes())
    return replace(
        edited,
        continuous=replace(
            reference,
            values=edited.values,
            boundaries=edited.boundaries,
            periodic_layers=edited.periodic_layers,
            widths=_array(np.zeros_like(edited.boundaries)),
            shares=shares,
            fingerprint=digest.digest(),
        ),
    )


def _material_sources(parent):
    if parent.enable_uc_stacking or parent._stack_policy is not None:
        parent.apply_stacking()
    result = {}
    surfaces = {}
    for component, weight in zip(parent.uc_surface_list, parent.weights):
        if isinstance(component, Film):
            if component.name in result:
                raise ValueError(f"Ambiguous film name {component.name!r}")
            result[component.name] = component, float(weight)
        if (
            isinstance(component, RoughSurface)
            and component.underlying_film is not None
        ):
            name = component.underlying_film.name
            if name in surfaces:
                raise ValueError(f"Multiple surface distributions for film {name!r}")
            surfaces[name] = component
    return result, surfaces


def _terrace_optical_tops(surface):
    """Upper edge of each populated termination's outer optical plane, in Å."""
    candidates = surface._profile_candidates()
    layers = candidates.layer_numbers[candidates.exposed_probability > 0]
    tops = []
    for layer in layers:
        geometry = surface._layer_domain_geometry(int(layer))
        cell = copy.copy(geometry.surface_uc)
        cell.coherentDomainMatrix = [
            surface._with_below_translation(geometry.surface_matrix, cell)]
        cell.coherentDomainOccupancy = [1.]
        planes = _optical_profile(cell, thickness=True)
        occupied = planes[np.any(planes[:, 1:3] != 0., axis=1)]
        if len(occupied):
            top = np.max(occupied[:, 0] + occupied[:, 3] / 2)
        else:
            # Empty termination planes expose the material below the cell.
            top = np.min(planes[:, 0] - planes[:, 3] / 2)
        tops.append(top)
    return np.asarray(tops)


def _normal_placement(parent, component, cell):
    shift = parent._selected_placements.get(component.name)
    dz = 0.0 if shift is None else parent.dwba._lab_shift(shift[1])[2]
    rotation = np.eye(3) if shift is None else shift[0]
    domains = parent.domains[parent.getUcIndex(component.name)]
    transforms = [
        parent.dwba._live_position_transform(cell, matrix @ rotation)[2, 2]
        for matrix, occupancy in domains
        if occupancy > 0
    ]
    stretch = transforms[0] if transforms else 1.0
    if not np.allclose(transforms, stretch):
        raise NotImplementedError(
            "An optical film anchor requires a common normal stretch"
        )
    return stretch, dz


def _film_material(parent, film, weight):
    """Resolve local factors, density in e/Å³, normal stretch, shift in Å and weight."""
    cell = film.unitcell
    count, forward = _composition(cell)
    if count <= 0:
        raise ValueError(f"Film {film.name!r} has no defined material composition")
    material_optics = forward / count
    stretch, dz = _normal_placement(parent, film, cell)
    material_density = count / (
        cell.volume * cell.coherentDomainMatrix[0][2, 2] * stretch
    )
    domains = parent.domains[parent.getUcIndex(film.name)]
    weight *= sum(p for _, p in domains) * sum(cell.coherentDomainOccupancy)
    if weight < 0:
        raise ValueError(f"Film {film.name!r} has negative material coverage")
    return material_optics, material_density, stretch, dz, weight


def _film(parent, film, weight, surface, state, captured):
    records, atomic, profile, _, _ = captured
    cell = film.unitcell
    material_optics, material_density, stretch, dz, weight = _film_material(
        parent, film, weight
    )
    bottom = float(film.below_H * stretch + dz)
    top = float(film.height_absolute * stretch + dz)
    # Native surface bookkeeping can also etch the film *below* the selected
    # finite film (an interface or substrate). That signed replacement belongs
    # to its underlying owner, not to the selected film's positive inventory.
    direct = np.zeros((len(profile.z), 3))
    correction = np.zeros_like(direct)
    for slot, (index, layer) in enumerate(atomic.layer_reference_layout):
        r = records[index]
        if isinstance(r.cell, WaterModel):
            continue
        if r.component_name == film.name:
            destination = direct
        elif surface is not None and r.component_name == surface.name:
            destination = correction
        else:
            continue
        shares = atomic.layer_reference_shares[slot, ::-1]
        if not np.any(shares):
            continue
        electrons, coefficient = _composition(r.cell, layer)
        norm = coefficient @ coefficient
        if norm == 0:
            raise ValueError(f"Cannot resolve material density in {film.name!r}")
        destination[:, :2] += shares
        destination[:, 2] += (shares @ coefficient) * (electrons / norm)
    # A merged slab can straddle the physical bottom edge. Its direct film
    # share supplies authoritative support even if the slab center is below it.
    support = (direct[:, 2] > 0) | (profile.z >= bottom)
    if state.front is not None and film.name not in state.front.exposed_owners:
        # Finite erosion can expose an entirely different material.
        support &= direct[:, 2] > 0
    physical = direct + correction * support[:, None]
    tolerance = 1e-11 * max(material_density, 1.0)
    if np.any(physical[:, 2] < -tolerance):
        raise ValueError(
            f"Signed reference shares could not resolve a physical film {film.name!r}"
        )
    physical[abs(physical[:, 2]) < tolerance] = 0.0
    occupied = np.flatnonzero(physical[1:-1, 2] > 0) + 1
    # The cell stacking height can lie half a plane above the frozen film.
    # Isolate the solid's share: wet profiles continue into the ambient liquid.
    optical_top = float(profile.boundaries[occupied[-1]]) if len(occupied) else None
    if state.front is not None and surface is not None:
        exposed = film.name in state.front.exposed_owners
        front = float(state.front.front_height_A * stretch + dz)
        top = optical_top if optical_top is not None else min(front, top)
        heights, weights = [top], [weight if exposed and len(occupied) else 0.0]
    elif surface is not None:
        selected_surface = state.crystal[surface.name]
        heights, probabilities, _ = selected_surface.terrace_distribution()
        surface_stretch, surface_dz = _normal_placement(parent, surface, cell)
        heights = heights * surface_stretch + surface_dz
        # Growth follows the existing selected film. Terraces etched through
        # the film expose the underlying component and have no growth share.
        weights = probabilities * weight * (heights > bottom)
        if len(heights) == 1 and optical_top is not None:
            heights = np.array([optical_top])
        elif len(heights) > 1:
            optical_tops = _terrace_optical_tops(selected_surface)
            heights = optical_tops * surface_stretch + surface_dz
        if optical_top is None:
            weights = np.zeros_like(weights)
        top = float(np.dot(heights, probabilities))
    else:
        top = optical_top if optical_top is not None else top
        heights, weights = [top], [weight if len(occupied) else 0.0]
    weights = np.asarray(weights)
    if np.any(weights < 0):
        raise ValueError(f"Film {film.name!r} has negative material coverage")
    active = weights > 0
    return FrozenFilm(
        _array(physical[:, :2]),
        _array(physical[:, 2]),
        _array(material_optics),
        float(material_density),
        bottom,
        top,
        _array(np.asarray(heights)[active]),
        _array(weights[active]),
        tuple(np.flatnonzero(active)),
    )


def _attached_water(data, surfaces, films):
    """Track which film, if any, owns the liquid placement distribution."""
    water = data[3]
    if water is None:
        return None
    owner = next(
        (name for name, surface in surfaces.items() if surface.water is not None), None
    )
    if owner is None:
        return water
    film = films[owner]
    # Film and liquid may carry independently translated orientation or motif
    # poses. Their terrace indices remain paired even if the z coordinates differ.
    placements = tuple(zip(film.growth_heights, film.terrace_indices, strict=True))
    return replace(water, attached_film=owner, growth_placements=placements)


def _surface_height(group, state, films, surfaces, captured):
    if state.front is not None:
        overlayers = [
            component
            for component, _, _ in group.height_plan._overlayers
            if not isinstance(component, WaterModel)
        ]
        if any(part.name not in films for part in overlayers):
            return None
    elif len(surfaces) == 1:
        return films[next(iter(surfaces))].top
    elif any(not isinstance(c, (Film, WaterModel))
             for c in group.parent.uc_surface_list):
        return None
    # A blanket cap follows the outermost solid, including exposed substrate
    # or an overlayer. Molecular water can extend beyond that boundary.
    _, _, profile, water, _ = captured
    solid = profile.values[:-1, 1:]
    if water is not None:
        solid = solid - water.delta_beta[:-1]
    tolerance = 32 * np.finfo(float).eps * np.max(abs(solid), axis=0)
    occupied = np.flatnonzero(np.any(abs(solid) > tolerance, axis=1))
    return float(profile.boundaries[occupied[-1]]) if len(occupied) else None


def _dry_projection(group, films):
    """Compare only poses of one fixed native dry stack within a single freeze."""
    plan = group.height_plan
    parent = group.parent
    if plan is None or plan._overlayers or not plan._accepts_placement(parent):
        return None
    # Every component has the same external placement. Check the actual
    # Cartesian normal stretch of each distinct motif frame, including rare
    # terminations. A lateral rotation can change scattering while preserving
    # the complete one-dimensional film inventory. Never round a z displacement.
    rotation, delta = parent._selected_placements.get(
        plan.surface.name, (np.eye(3), np.zeros(3))
    )
    frames = {}
    # The uncompressed average contains every populated motif frame,
    # including the signed terminations of low-probability heights.
    for component in group.common_crystal.uc_surface_list:
        if type(component) is not _FrozenMaterial:
            return None
        for cell in component.cells:
            frame = cell.B_mat.tobytes(), cell.refHKLTransform.tobytes()
            if frame not in frames:
                frames[frame] = tuple(
                    parent.dwba._live_position_transform(cell, m @ rotation)[2, 2]
                    for m, _ in plan.domains
                )
    return (
        parent.dwba._lab_shift(delta)[2], tuple(frames.items()),
        tuple(_normal_placement(parent, f, f.unitcell) for f, _ in films.values()),
        tuple((s.state_id, s.probability) for s in group.states),
    )


def freeze_model(model, *, domain_id=None, water_slice_width=None, terraces=None,
                 dwba_source=None):
    """Capture immutable, substrate-to-ambient optical arrays at the source energy."""
    source = model.coherent_model if isinstance(model, SurfaceHeightDomains) else model
    if not isinstance(source, SXRDCrystal):
        raise TypeError(f"Optical fitting does not support {type(model).__name__}")
    if water_slice_width is None:
        water_slice_width = source.dwba.profile.water_slice_width
    if not np.isfinite(water_slice_width) or water_slice_width <= 0:
        raise ValueError("water_slice_width must be positive and finite (Å)")
    energy = float(source.uc_bulk._E)
    reference_001 = (
        source.dwba.orientation @ source.uc_bulk.B_mat @ source.uc_bulk.refHKLTransform
    )[:, 2]
    digest = hashlib.blake2b(digest_size=32)
    digest.update(np.asarray([energy], dtype=float).tobytes())
    digest.update(np.asarray(reference_001).tobytes())
    digest.update(source.dwba.orientation.tobytes())
    digest.update(source.uc_bulk.refHKLTransform.tobytes())
    groups = []
    profiles = ({} if dwba_source is None else
                dwba_source.common_crystal.dwba._batch_profiles)
    has_water = False
    projections = {}
    share_poses = (
        model is source and source._has_height_boundary()
        and not source._has_terrace_water()
        and source._can_reuse_placement_geometry(
            source._domain_plan(), source._coherent_inc_intensity
        )
    )
    direct = (terraces is not None and _dwba_work.get() is not None
              and (share_poses or not source._has_inc_domains()))
    sources_to_freeze = (_source_groups(model, domain_id=domain_id, direct=direct)
                         if dwba_source is None else (dwba_source,))
    for group in sources_to_freeze:
        digest.update(
            repr(
                (
                    group.domain_id,
                    group.probability,
                    group.optical_reference,
                    group.incoherent_fraction,
                )
            ).encode()
        )
        common = _capture(group.common_crystal, digest, water_slice_width, profiles)
        if (
            group.optical_reference == "shared"
            and isinstance(model, SurfaceHeightDomains)
            and any(isinstance(r.cell, WaterModel) for r in common[0])
        ):
            raise NotImplementedError(
                "Shared terrace fields require a layered optical "
                "reference; use state_specific for water."
            )
        sources, surfaces = _material_sources(group.parent)
        # Capture the average separately for each pose. Its coordinates and
        # phases remain specific to that pose even when the flat optics match.
        projection = _dry_projection(group, sources) if share_poses else None
        states = projections.get(projection)
        pending = group.states if states is None else ()
        if states is None:
            states = []
        assembly = None
        for state in pending:
            if state.crystal is None:
                if assembly is None:
                    assembly = _DryMaterial(group.height_plan, group.common_crystal)
                front, records = group.height_plan._front(state.state_id)
                state = replace(state, front=front)
                data = _capture(group.common_crystal, digest, water_slice_width,
                                profiles, terraces, material=(assembly, records))
            elif state.crystal is group.common_crystal:
                data = common
            else:
                data = _capture(state.crystal, digest, water_slice_width, profiles,
                                terraces)
            profile = data[2]
            has_water |= any(isinstance(r.cell, WaterModel) for r in data[0])
            films = {
                name: _film(group.parent, film, weight, surfaces.get(name), state, data)
                for name, (film, weight) in sources.items()
            }
            digest.update(repr((state.state_id, state.probability)).encode())
            for name, film in films.items():
                digest.update(name.encode())
                for value in (
                    film.material_optics,
                    [film.material_density, film.top, film.bottom],
                    film.growth_heights,
                    film.growth_weights,
                ):
                    digest.update(np.asarray(value).tobytes())
            water = _attached_water(data, surfaces, films)
            if water is not None:
                digest.update(
                    repr((water.attached_film, water.growth_placements)).encode()
                )
            states.append(
                OpticalState(
                    state.state_id,
                    state.probability,
                    profile,
                    films,
                    float(profile.boundaries[-1]),
                    _surface_height(group, state, films, surfaces, data),
                    water,
                    data[4],
                )
            )
        if projection is not None:
            projections[projection] = states
        if terraces is not None and group.height_plan is not None and not has_water:
            # The dry finite-boundary DWBA reference uses the same average
            # and the same individual terraces. Keep only the average records
            # and signed shares, never a crystal per terrace.
            from ._CTRincoherent_dwba import _regrid_model
            from .CTRopticalfit import _average_terraces

            grid = _average_terraces(common[4], [
                (s.probability, s.native_profile) for s in states
            ])
            terraces[0].averages[group.domain_id] = (
                common[0], _regrid_model(common[1], common[4], grid.z), grid
            )
        groups.append(
            OpticalGroup(
                group.domain_id,
                group.probability,
                group.optical_reference,
                group.incoherent_fraction,
                common[2],
                tuple(states),
                common[4],
            )
        )
    return OpticalSnapshot(
        energy,
        tuple(groups),
        _array(reference_001),
        has_water,
        digest.digest(),
        float(water_slice_width),
    )
