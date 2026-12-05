"""Freeze the physical optical stacks and material inventories of a CTR model."""

import copy
import hashlib
import re
from dataclasses import dataclass, replace
from functools import lru_cache

import numpy as np

from .CTRcalc import SXRDCrystal
from .CTRdwba import _hash_record_geometry
from .CTRfilm import Film, RoughSurface
from .CTRincoherent import SurfaceHeightDomains
from .CTRoptics import HC_KEV_ANGSTROM, StratifiedProfile
from .CTRuc import WaterModel
from .CTRutil import atomic_number, special_numbers
from ._CTRincoherent_dwba import _flat_crystal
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


@dataclass(frozen=True)
class OpticalGroup:
    domain_id: tuple
    probability: float
    optical_reference: str
    incoherent_fraction: float
    common: StratifiedProfile
    states: tuple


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
    crystal: SXRDCrystal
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


def _source_groups(model, *, domain_id=None):
    """Materialize terrace states conditional on each populated outer domain."""
    if not isinstance(model, (SXRDCrystal, SurfaceHeightDomains)):
        raise TypeError(f"Optical fitting does not support {type(model).__name__}")
    model = copy.deepcopy(model)
    wrapper = isinstance(model, SurfaceHeightDomains)
    source = model.coherent_model if wrapper else model
    for ids, probability in source._domain_plan().select(domain_id):
        parent = source._materialize_inc(ids) if source._has_inc_domains() else source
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
            plan = parent._surface_state_plan(model.surface if wrapper else None)
            _, indices, masses, _ = plan._snapshot()
            states = []
            for i, p in zip(indices, masses):
                if p > 0:
                    front = plan.state(int(i))
                    states.append(SourceState(int(i), float(p), front.crystal, front))
            common = plan.averaged_crystal(indices, masses) if wrapper else parent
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


def _capture(crystal, digest, water_slice_width):
    with crystal.dwba.batch():
        records, model, profile = crystal.dwba._atomic_model_snapshot()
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
    model, profile, frozen_water = freeze_water(
        records, model, profile, water_slice_width
    )
    return (
        records,
        model,
        StratifiedProfile(_array(profile.values), _array(profile.boundaries)),
        frozen_water,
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


def _film(parent, film, weight, surface, state, captured):
    records, atomic, profile, _ = captured
    cell = film.unitcell
    count, forward = _composition(cell)
    if count <= 0:
        raise ValueError(f"Film {film.name!r} has no defined material composition")
    material_optics = forward / count
    shift = parent._selected_placements.get(film.name)
    dz = 0.0 if shift is None else parent.dwba._lab_shift(shift[1])[2]
    rotation = np.eye(3) if shift is None else shift[0]
    domains = parent.domains[parent.getUcIndex(film.name)]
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
    material_density = count / (
        cell.volume * cell.coherentDomainMatrix[0][2, 2] * stretch
    )
    weight *= sum(p for _, p in domains) * sum(cell.coherentDomainOccupancy)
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
    if state.front is not None and surface is not None:
        exposed = film.name in state.front.exposed_owners
        front = float(state.front.front_height_A * stretch + dz)
        top = front if exposed else min(front, top)
        heights, weights = [top], [weight if exposed else 0.0]
    elif surface is not None:
        selected_surface = state.crystal[surface.name]
        heights, probabilities, _ = selected_surface.terrace_distribution()
        heights = heights * stretch + dz
        # Growth follows the existing selected film. Terraces etched through
        # the film expose the underlying component and have no growth share.
        weights = probabilities * weight * (heights > bottom)
        top = float(np.dot(heights, probabilities))
    else:
        heights, weights = [top], [weight if top > bottom else 0.0]
    weights = np.asarray(weights)
    if weight < 0 or np.any(weights < 0):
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


def _surface_height(group, state, films, surfaces):
    if state.front is not None:
        # An outer cap follows its native mean registration (and its own pose)
        # while the realized finite front can recede underneath it.
        top = float(state.front.front_height_A)
        plan = group.height_plan
        pose = group.parent._selected_placements.get(plan.surface.name)
        if pose is not None:
            top += group.parent.dwba._lab_shift(pose[1])[2]
        overlayers = [
            component
            for component, _, _ in plan._overlayers
            if not isinstance(component, WaterModel)
        ]
        if any(part.name not in films for part in overlayers):
            return None
        return max([top, *(films[part.name].top for part in overlayers)])
    if not group.parent.uc_surface_list:
        return 0.0
    if len(surfaces) == 1:
        return films[next(iter(surfaces))].top
    solids = [c for c in group.parent.uc_surface_list if not isinstance(c, WaterModel)]
    if not solids:
        return 0.0
    if all(isinstance(c, Film) for c in solids):
        return max(film.top for film in films.values())
    return None


def freeze_model(model, *, domain_id=None, water_slice_width=0.25):
    """Capture immutable, substrate-to-ambient optical arrays at the source energy."""
    if not np.isfinite(water_slice_width) or water_slice_width <= 0:
        raise ValueError("water_slice_width must be positive and finite (Å)")
    source = model.coherent_model if isinstance(model, SurfaceHeightDomains) else model
    if not isinstance(source, SXRDCrystal):
        raise TypeError(f"Optical fitting does not support {type(model).__name__}")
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
    has_water = False
    for group in _source_groups(model, domain_id=domain_id):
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
        common = _capture(group.common_crystal, digest, water_slice_width)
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
        states = []
        for state in group.states:
            data = (
                common
                if state.crystal is group.common_crystal
                else _capture(state.crystal, digest, water_slice_width)
            )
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
                    _surface_height(group, state, films, surfaces),
                    water,
                )
            )
        groups.append(
            OpticalGroup(
                group.domain_id,
                group.probability,
                group.optical_reference,
                group.incoherent_fraction,
                common[2],
                tuple(states),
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
