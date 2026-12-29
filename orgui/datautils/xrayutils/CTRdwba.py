"""Distorted-wave Born approximation state and observable amplitudes."""

from collections import OrderedDict
from contextlib import ExitStack, contextmanager
from dataclasses import dataclass, replace
import copy
import hashlib
import pickle

import numpy as np

from ._CTRslabs import _slab_rtol, slab_skipping
from ._CTRnative import HAS_CPP_ACCEL, _CTRcalc_cpp
from ._CTRfit_cache import (
    _array_key, _dwba_crystal_key, _dwba_factors, _dwba_fields, _dwba_work,
    _fingerprint, _validate_field_capacity,
)
from .CTRfilm import (
    EpitaxyInterface, Film, RoughSurface, SublatticeFilm, _FrozenMaterial,
)
from .CTRoptics import (
    HC_KEV_ANGSTROM,
    _effective_indices,
    LayeredElectricField,
    StratifiedProfile,
    _internal_plane_geometry,
    _optical_profile,
    _without_empty_bookkeeping,
    homogeneous_bulk_profile,
    profile_boundaries,
    solve_electric_field,
    top_layer_spacing,
)
from .CTRuc import UnitCell, WaterModel, _coherent_domain_arrays
from .HKLVlieg import UBCalculator, VliegAngles


__all__ = [
    "DWBAContribution",
    "DWBAResult",
    "DWBAState",
    "DomainDWBAResult",
    "PreparedDomainCTR",
    "PreparedCTR",
    "PreparedOpticalReference",
]


_CLASSICAL_ELECTRON_RADIUS_ANGSTROM = 2.8179403262e-5
_PREPARATION_CACHE_SIZE = 32
_FIELD_CACHE_SIZE = 16384
_OPTICAL_DELTA_TOLERANCE = 1e-9
_OPTICAL_BETA_TOLERANCE = 1e-9


def _readonly_array(value, dtype=None):
    array = np.array(value, dtype=dtype, order="C", copy=True)
    array.flags.writeable = False
    return array


def _readonly_result(value, shape, scalar, dtype=None):
    array = np.asarray(value, dtype=dtype).reshape(shape)
    if scalar:
        return array.item()
    return _readonly_array(array)


def _amplitude_prefactor(prepared):
    """Convert electrons per reference cell to dimensionless DWBA amplitude."""
    kappa_f = (prepared.k0 * prepared.reference.n[0]
               * np.sin(prepared.alpha_f))
    value = (2j * np.pi * _CLASSICAL_ELECTRON_RADIUS_ANGSTROM
             / (kappa_f * prepared.reference_area))
    if prepared.scalar:
        return complex(np.asarray(value).reshape(-1)[0])
    return np.asarray(value).reshape(prepared.shape)


def _flux_factor(prepared):
    """Convert field intensity ``|r|**2`` to flux reflectivity (dimensionless).

    The factor is ``Re(kappa_f) / Re(kappa_i)`` with
    ``kappa = k0 * n_ambient * sin(alpha)``: the ratio of the normal energy
    flux of the outgoing and the incident plane wave through the same sample
    area. Specular points are exactly one, so the specular reflectivity is
    unchanged by this conversion.
    """
    n_ambient = prepared.reference.n[0]
    kappa_i = prepared.k0 * n_ambient * np.sin(prepared.alpha_i)
    kappa_f = prepared.k0 * n_ambient * np.sin(prepared.alpha_f)
    value = np.real(kappa_f) / np.real(kappa_i)
    value = np.where(prepared.is_specular, 1.0, value)
    if prepared.scalar:
        return float(np.asarray(value).reshape(-1)[0])
    return np.asarray(value, dtype=np.float64).reshape(prepared.shape)


def _hash_arrays(*values):
    digest = hashlib.blake2b(digest_size=20)
    for value in values:
        array = np.ascontiguousarray(value)
        digest.update(array.dtype.str.encode("ascii"))
        digest.update(np.asarray(array.shape, dtype=np.int64).tobytes())
        digest.update(array.tobytes())
    return digest.digest()


def _format_hkl(hkl, index):
    return "(" + ", ".join(f"{value:g}" for value in hkl[:, index]) + ")"


@dataclass(frozen=True)
class _LiveAtomicRecord:
    component_index: int
    component_name: str
    component_type: str
    record_index: int
    record_name: str
    role: str
    layer: float | None
    cell: UnitCell
    component_weight: float
    outer_domains: tuple
    identity_token: tuple
    shift_A: tuple = (0.0, 0.0, 0.0)


@dataclass(frozen=True)
class _PreparedAtomicModel:
    descriptors: tuple
    reference_shares: np.ndarray
    geometry_fingerprint: bytes
    decomposition_fingerprint: bytes
    layer_reference_shares: np.ndarray
    layer_reference_layout: tuple


@dataclass(frozen=True)
class PreparedDomainCTR:
    """Frozen optical preparations for mutually exclusive physical crystal states."""

    crystal_identity: int
    source_identities: tuple
    selection: object
    states: tuple

    @property
    def hkl(self):
        """Return the common measured reciprocal coordinates."""
        return self.states[0][1].hkl

    @property
    def shape(self):
        """Return the geometry broadcast shape."""
        return self.states[0][1].shape

    @property
    def scalar(self):
        """Whether the input geometry was scalar."""
        return self.states[0][1].scalar

    def __getattr__(self, name):
        states = vars(self).get("states", ())
        if (
            states
            and not name.startswith("_")
            and (
                len(states) == 1
                or name
                in {
                    "alpha_i",
                    "alpha_f",
                    "Q_parallel",
                    "vlieg_angles",
                    "is_specular",
                    "polarization_i",
                    "polarization_f",
                    "orientation",
                    "energy_eV",
                    "k0",
                    "B_mat",
                    "R_mat",
                    "R_mat_inv",
                    "ref_hkl_transform",
                    "reference_area",
                }
            )
        ):
            return getattr(states[0][1], name)
        raise AttributeError(name)


@dataclass(frozen=True)
class DomainDWBAResult:
    """Population-weighted intensity at fixed laboratory beams."""

    prepared: PreparedDomainCTR
    field_intensity: object
    reflectivity: object
    amplitude_prefactor: object

    @property
    def flux_factor(self):
        """Return the common outgoing-to-incoming normal-flux ratio."""
        return _flux_factor(self.prepared.states[0][1])


def _layer_reference_layout(records):
    """Keep each record's first slot at its original index, then append layers.

    Water reference builders use the original record index. Extra solid slots
    carry linear density shares through slab merging without changing n_0.
    """
    layout, extra = [], []
    for index, record in enumerate(records):
        layers = ((None,) if isinstance(record.cell, WaterModel)
                  else record.cell.crystallinity_layers)
        layers = layers or (None,)
        layout.append((index, layers[0]))
        extra.extend((index, layer) for layer in layers[1:])
    return tuple(layout + extra)


def _masked_layer_cell(cell, layer):
    """Keep optical slab geometry while isolating a structural density share."""
    masked = copy.copy(cell)
    masked.basis = cell.basis.copy()
    masked.basis[cell._crystallinity_labels() != layer, 6] = 0.0
    return masked


def _sum_layer_shares(shares, layout, count, weights=None):
    result = np.zeros((count, *shares.shape[1:]), dtype=shares.dtype)
    for slot, (index, _) in enumerate(layout):
        result[index] += shares[slot] * (1.0 if weights is None else weights[slot])
    return result


def _record_layer(cell):
    layers = np.unique(np.asarray(cell.basis[:, 7], dtype=np.float64))
    if layers.size == 1:
        return float(layers[0])
    return None


def _copy_parent_domains(parent, layer):
    layer.coherentDomainMatrix = parent.coherentDomainMatrix
    layer.coherentDomainOccupancy = parent.coherentDomainOccupancy
    return layer


def _component_record_cells(component):
    if isinstance(component, _FrozenMaterial):
        return [("frozen_material", cell) for cell in component.cells]
    if isinstance(component, UnitCell):
        layers = component.split_in_layers(ordered=True)
        if component.layer_behavior == "select":
            selected = component.build_selected_basis()[0]
            selected_layers = set(np.asarray(selected[:, 7], dtype=np.float64))
            layers = OrderedDict(
                (layer_id, layer)
                for layer_id, layer in layers.items()
                if float(layer_id) in selected_layers
            )
        return [
            ("unit_cell_layer", _copy_parent_domains(component, layer))
            for layer in layers.values()
        ]
    if isinstance(component, Film):
        if (np.any(component._basis_created != component.basis)
                or component._repeat_state_changed()):
            component.createLayers()
        return [("film_layer", part) for cell in component.layer_ucs
                for part in component._scattering_cells(cell)]
    if isinstance(component, EpitaxyInterface):
        if (np.any(component._basis_created != component.basis)
                or component._repeat_state_changed()):
            component.createInterfaceCells()
        component._ensure_optical_bookkeeping()
        return [
            *(("interface_top", part) for cell in component.top_layers
              for part in component._scattering_cells(cell, "top")),
            *(("interface_bottom", part) for cell in component.bottom_layers
              for part in component._scattering_cells(cell, "bottom")),
            *(("interface_reference", cell) for cell in component._reference_layers),
        ]
    if isinstance(component, RoughSurface):
        if (np.any(component._basis_created != component.basis)
                or component._repeat_state_changed()):
            component.createLayers()
        records = []
        for surface_cell, film_cell in zip(
            component.layer_ucs, component.film_layer_ucs
        ):
            records.extend(
                ("surface_termination", part)
                for part in component._scattering_cells(surface_cell, "surface"))
            records.extend(("covered_film", part)
                           for part in component._scattering_cells(film_cell, "film"))
        records.extend(
            ("sharp_film_correction", part)
            for cell in component._film_termination_ucs.values()
            for part in component._scattering_cells(cell, "film")
        )
        return records
    if isinstance(component, WaterModel):
        return []
    raise NotImplementedError(
        f"DWBA does not support {type(component).__name__} components."
    )


def _record_descriptor(record):
    return (
        record.component_index,
        record.component_name,
        record.component_type,
        record.record_index,
        record.record_name,
        record.role,
        record.layer,
    )


def _placed_record_cells(component):
    for role, cell in _component_record_cells(component):
        transforms = getattr(cell, "_termination_transforms", None)
        if transforms is None:
            yield role, cell
            continue
        # A cycled termination may have a different stacking offset per atom.
        # L(x-o) + t + o = L(x + L^-1 o - o) + t in material fractions.
        offsets = cell._termination_offsets
        for linear, shift, weight in transforms:
            view = copy.copy(cell)
            view.basis = cell.basis.copy()
            view.basis[:, 1:4] += np.linalg.solve(linear, offsets.T).T - offsets
            material_linear = cell.R_mat @ linear @ cell.R_mat_inv
            view._inc_inner_domains = (
                [np.column_stack((material_linear, shift))],
                [weight],
            )
            yield role, view


def _hash_record_geometry(records, *, include_identity=True):
    digest = hashlib.blake2b(digest_size=20)
    for record in records:
        if include_identity:
            digest.update(repr(record.identity_token).encode("utf-8"))
        digest.update(_hash_arrays(record.shift_A))
        cell = record.cell
        if isinstance(cell, WaterModel):
            digest.update(_hash_arrays(cell.B_mat, cell.refHKLTransform, [cell._E]))
            digest.update(getattr(cell, "_dwba_domain_pose", b""))
            continue
        planes = _internal_plane_geometry(cell) or {}
        digest.update(
            _hash_arrays(
                np.asarray([[key, *value] for key, value in sorted(planes.items())],
                           dtype=np.float64).reshape((-1, 3)),
                np.asarray(cell.basis.shape, dtype=np.int64),
                np.asarray(cell.basis[:, 7], dtype=np.float64),
                cell._crystallinity_labels(),
                cell.B_mat,
                cell.R_mat,
                cell.R_mat_inv,
                cell.refHKLTransform,
                cell.refRealTransform,
                np.asarray(cell.stacking_translation),
                np.asarray([getattr(cell, "_E", np.nan)], dtype=np.float64),
                np.asarray(cell.coherentDomainMatrix, dtype=np.float64).reshape(
                    (-1, 3, 4)
                ),
                np.asarray(
                    [domain[0] for domain in record.outer_domains],
                    dtype=np.float64,
                ).reshape((-1, 3, 3)),
            )
        )
    return digest.digest()


def _project_plane_intervals(boundaries, centers, widths, values):
    """Average the summed finite plane densities on target slabs, all lengths in Å."""
    # Sweep the entry and exit of each source interval. The integral at the
    # target boundaries gives exact overlap, including coincident signed planes.
    edges = np.r_[centers - widths / 2, centers + widths / 2]
    order = np.argsort(edges, kind="stable")
    edges = edges[order]
    levels = np.cumsum(np.concatenate((values, -values))[order], axis=0)
    increments = np.diff(edges)[:, None] * levels[:-1]
    area = np.vstack((np.zeros(2), np.cumsum(increments, axis=0)))
    rows = np.searchsorted(edges, boundaries, side="right") - 1
    rows = np.clip(rows, 0, len(edges) - 1)
    cumulative = area[rows] + levels[rows] * (boundaries - edges[rows])[:, None]
    cumulative[boundaries <= edges[0]] = 0.
    cumulative[boundaries >= edges[-1]] = area[-1]
    return np.diff(cumulative, axis=0) / np.diff(boundaries)[:, None]


def _plane_rows(anchors, profile, widths):
    """Keep structural grouping separate from the optical center, all lengths in Å.

    Append the signed delta integral and its first moment about each anchor.
    The offset form is invariant under translation of a complete bulk period.
    """
    area = profile[:, 1] * widths
    return np.column_stack((anchors, profile[:, 1:3], area,
                            area * (profile[:, 0] - anchors)))


def _combine_tagged(values, shares, z_tolerance=0.6, density_count=None):
    values = np.asarray(values, dtype=np.float64)
    shares = np.asarray(shares, dtype=np.float64)
    if len(values) == 0:
        return values, shares[:, :0]
    order = np.argsort(values[:, 0], kind="stable")
    values = values[order]
    shares = shares[:, order]
    group_starts = [0]
    for index in range(1, len(values)):
        if values[index, 0] - values[group_starts[-1], 0] > z_tolerance:
            group_starts.append(index)
    group_stops = [*group_starts[1:], len(values)]
    # Most planes already have a single contributor. Gather these once
    # and reserve signed moment calculations for overlapping planes.
    combined = values[group_starts]
    combined_shares = shares[:, group_starts]
    if values.shape[1] == 3:
        combined[:, 1:] = combined_shares[:density_count].sum(axis=0)
    for group_index, (start, stop) in enumerate(zip(group_starts, group_stops)):
        if stop == start + 1:
            continue
        combined_shares[:, group_index] = shares[:, start:stop].sum(axis=1)
        # Empty subtraction records must not displace an occupied optical
        # center. Test individual signed shares before cancellation, including
        # areal inventory slots beyond density_count. Keep wholly empty groups.
        active = np.flatnonzero(np.any(shares[:, start:stop] != 0, axis=(0, 2)))
        anchor = start + int(active[0]) if len(active) else start
        combined[group_index, 0] = values[anchor, 0]
        if values.shape[1] == 3:
            combined[group_index, 1:] = combined_shares[
                :density_count, group_index].sum(axis=0)
        else:
            combined[group_index, 1:3] = values[start:stop, 1:3].sum(axis=0)
            # Keep the signed dispersion inventory and first moment until
            # the sharp substrate and its subtraction have met on one grid.
            # Express moments relative to the group origin so coincident
            # planes keep their exact coordinate under repartitioning.
            area, moment = values[start:stop, 3:].T
            offset = values[start:stop, 0] - values[anchor, 0]
            combined[group_index, 3] = area.sum()
            combined[group_index, 4] = (moment + area * offset).sum()
    return np.ascontiguousarray(combined), np.ascontiguousarray(combined_shares)


def _periodic_bulk_rows(values, shares, period, components, intervals):
    """Keep one complete pristine optical period below all finite material (Ã…)."""
    z = values[:, 0]
    top = z.max()
    # Recover one period of the native repeated bulk inventory. Use actual
    # structural planes, including coincident rows and their separate shares.
    take = z > top - period + 1.e-10 * period
    cell, tagged = _combine_tagged(values[take], shares[:, take])
    if len(cell) < 2 or (np.ptp(cell[:, 1]) <= _OPTICAL_DELTA_TOLERANCE
                         and np.ptp(cell[:, 2]) <= _OPTICAL_BETA_TOLERANCE):
        return values, shares, 0.
    lowest = min([cell[0, 0], *(v[:, 0].min() for v in components),
                  *(np.min(z - w / 2) for _, z, w, _ in intervals)])
    cycles = max(2, int(np.ceil((cell[0, 0] - lowest) / period)) + 2)
    ghost = cell[-1:].copy()
    ghost[:, 0] -= (cycles + 1) * period
    rows = np.tile(cell, (cycles + 1, 1))
    rows[:, 0] -= np.repeat(np.arange(cycles, -1, -1), len(cell)) * period
    tags = np.tile(tagged, (1, cycles + 1, 1))
    return (
        np.vstack((ghost, rows)),
        np.concatenate((tagged[:, -1:], tags), axis=1),
        period,
    )


def _stratify_tagged(profile, shares, delta_tolerance, beta_tolerance, period=0.):
    profile = np.asarray(profile, dtype=np.float64)
    shares = np.asarray(shares, dtype=np.float64)
    boundaries = profile_boundaries(profile)
    periodic_layers = 0
    if period:
        periodic_layers = int(np.argmin(abs(boundaries - boundaries[0] - period)))
        if abs(boundaries[periodic_layers] - boundaries[0] - period) > 1.e-9 * period:
            raise ValueError("Periodic substrate has inconsistent slab boundaries")
    if delta_tolerance is None or len(profile) <= 3:
        return (
            StratifiedProfile(
                np.ascontiguousarray(profile.copy()),
                np.ascontiguousarray(boundaries), periodic_layers=periodic_layers,
            ),
            np.ascontiguousarray(shares.copy()),
        )
    if beta_tolerance is None:
        beta_tolerance = delta_tolerance
    if delta_tolerance < 0.0 or beta_tolerance < 0.0:
        raise ValueError("delta and beta tolerances must be non-negative.")

    # If no adjacent finite pair can merge, reproduce the one-slab
    # weighted averages in bulk, including their floating-point rounding.
    changes = np.abs(np.diff(profile[1 + periodic_layers:-1, 1:], axis=0))
    if not np.any((changes[:, 0] <= delta_tolerance)
                  & (changes[:, 1] <= beta_tolerance)):
        widths = np.diff(boundaries)[:, None]
        tagged = shares.copy()
        tagged[:, 1:-1] = shares[:, 1:-1] * widths / widths
        values = profile.copy()
        values[1:-1, 0] = 0.5 * (boundaries[:-1] + boundaries[1:])
        values[1:-1, 1:] = tagged[:, 1:-1].sum(axis=0)
        grid = StratifiedProfile(values, boundaries, periodic_layers=periodic_layers)
        return grid, tagged

    values = [profile[0].copy()]
    tagged = [shares[:, 0].copy()]
    inherited_boundaries = [boundaries[0]]
    start = 1
    last_finite = len(profile) - 2
    while start <= last_finite:
        stop = start
        delta_min = delta_max = profile[start, 1]
        beta_min = beta_max = profile[start, 2]
        while stop < last_finite and start > periodic_layers:
            candidate = stop + 1
            next_delta_min = min(delta_min, profile[candidate, 1])
            next_delta_max = max(delta_max, profile[candidate, 1])
            next_beta_min = min(beta_min, profile[candidate, 2])
            next_beta_max = max(beta_max, profile[candidate, 2])
            if (
                next_delta_max - next_delta_min > delta_tolerance
                or next_beta_max - next_beta_min > beta_tolerance
            ):
                break
            stop = candidate
            delta_min, delta_max = next_delta_min, next_delta_max
            beta_min, beta_max = next_beta_min, next_beta_max
        lower = boundaries[start - 1]
        upper = boundaries[stop]
        thicknesses = np.diff(boundaries[start - 1 : stop + 1])
        merged_shares = np.average(
            shares[:, start : stop + 1], axis=1, weights=thicknesses
        )
        merged = profile[start].copy()
        merged[0] = 0.5 * (lower + upper)
        merged[1:] = merged_shares.sum(axis=0)
        values.append(merged)
        tagged.append(merged_shares)
        inherited_boundaries.append(upper)
        start = stop + 1
    values.append(profile[-1].copy())
    tagged.append(shares[:, -1].copy())
    return (
        StratifiedProfile(
            np.ascontiguousarray(np.asarray(values, dtype=np.float64)),
            np.ascontiguousarray(np.asarray(inherited_boundaries, dtype=np.float64)),
            periodic_layers=periodic_layers,
        ),
        np.ascontiguousarray(np.stack(tagged, axis=1)),
    )


@dataclass(frozen=True)
class PreparedOpticalReference:
    """Immutable optical reference shared by compatible CTR preparations.

    :param StratifiedProfile profile:
        Frozen layer-center optical constants and physical boundaries.
    :param numpy.ndarray n:
        Complex refractive indices ordered from ambient to substrate.
    :param float energy_eV:
        Photon energy in eV.
    :param float k0:
        Vacuum wavevector magnitude in inverse Angstrom.
    :param bytes fingerprint:
        Exact content fingerprint used by the automatic cache.
    """

    profile: StratifiedProfile
    n: np.ndarray
    energy_eV: float
    k0: float
    fingerprint: bytes
    continuous: object = None
    slab_skip_rtol: float = 0.0


@dataclass(frozen=True)
class PreparedCTR:
    """Immutable DWBA geometry and frozen optical reference for one scan."""

    shape: tuple
    scalar: bool
    hkl: np.ndarray
    vlieg_angles: np.ndarray | None
    Q_parallel: np.ndarray
    is_specular: np.ndarray
    alpha_i: np.ndarray
    alpha_f: np.ndarray
    cos_azimuth: np.ndarray
    sin_azimuth: np.ndarray
    polarization_i: str
    polarization_f: str
    reference: PreparedOpticalReference
    field_i: LayeredElectricField
    field_f: LayeredElectricField
    field_i_index: np.ndarray
    field_f_index: np.ndarray
    crystal_identity: int
    bulk_identity: int
    energy_eV: float
    B_mat: np.ndarray
    R_mat: np.ndarray
    R_mat_inv: np.ndarray
    ref_hkl_transform: np.ndarray
    orientation: np.ndarray
    reference_area: float
    _atomic_model: _PreparedAtomicModel
    _domain_preparation: object = None
    _water_edit: object = None
    _profile_water_key: object = None
    _has_profile_edits: bool = False

    @property
    def k0(self):
        """Return the frozen vacuum wavevector in inverse Angstrom."""
        return self.reference.k0


@dataclass(frozen=True)
class DWBAContribution:
    """One generated atomic record's coherent DWBA amplitudes.

    ``component_index`` is ``-1`` for the bulk and otherwise indexes
    ``SXRDCrystal.uc_surface_list``. Amplitudes use electrons per configured
    reference lateral cell and have the same scalar or array shape as the
    parent :class:`DWBAResult`.

    ``F_atomic`` is the effective-density amplitude: the native crystalline
    atomic amplitude A is interpolated with its reference R as R + c*(A-R).
    ``F_reference`` is the unchanged native reference; ``F_h`` is their
    difference and is derived on access. Off specular every ``F_reference``
    is identically zero and all records share one zero array.
    For water, ``F_atomic`` is a finite reference baseline plus the localized
    continuum contrast; it is not a divergent upper-half-space integral.
    """

    component_index: int
    component_name: str
    component_type: str
    record_index: int
    record_name: str
    role: str
    layer: float | None
    F_atomic: complex | np.ndarray
    F_reference: complex | np.ndarray

    @property
    def F_h(self):
        """Return this record's contrast amplitude, ``F_atomic - F_reference``."""
        return self.F_atomic - self.F_reference


@dataclass(frozen=True)
class DWBAResult:
    """DWBA matrix element and precisely normalized derived observables.

    All amplitudes are complex and normalized to **one reference lateral cell**
    of area :math:`A_{\\mathrm{ref}}` (``prepared.reference_area``,
    Angstrom\\ :sup:`2`); matrix elements are in electrons, reflection
    coefficients are dimensionless.

    **What is stored.**  The native kernel computes exactly two arrays per
    generated record, the atomic amplitude and the planar-reference amplitude.
    The atomic amplitude is then mixed with the reference according to the
    source cell's crystallinity and structural-layer overrides, keeping their
    difference equal to the sum of c_j*(A_j-R_j).
    Those effective amplitudes, the summed :attr:`F_h`, and :math:`r_0` from
    the field solver are the only independent quantities; every other member
    below is derived arithmetic and is evaluated on access, which costs
    microseconds and avoids holding redundant arrays during a fit.

    **The prefactor.**  A matrix element is converted into a reflection
    coefficient by

    .. math::

        r_{\\mathbf{h}}
        = \\frac{2\\pi\\mathrm{i}\\,r_e}{A_{\\mathrm{ref}}\\,\\kappa_f}\\,
          F_{\\mathbf{h}},
        \\qquad
        \\kappa_f = k_0 n_{\\mathrm{ambient}}\\sin\\alpha_f ,

    with :math:`r_e` the classical electron radius and :math:`\\kappa_f` the
    **exit** normal wavevector in the incident medium (complex for absorbing
    water; off-specular it differs from the incident one).  The design note
    ``doc/design/DWBA/dwba_bulk_specular_math.tex`` writes the same relation
    as its Eq. (1.33) with a minus sign, because it uses the negative-root
    convention :math:`k_{z,0,f}=-\\kappa_f`.  The two agree.

    The classical electron radius therefore enters **once**, inside this
    prefactor.  The other convention, in which a bare matrix element becomes a
    cross-section kernel through :math:`r_e^2|F_{\\mathbf{h}}|^2`, applies to
    :attr:`F_h` and to no reflection coefficient; the two must never be mixed.

    **How the quantities relate.**

    ===========================  ==============================================
    Member                       Meaning
    ===========================  ==============================================
    ``F_h``                      stored.  :math:`F_{\\mathbf{h}}`, the contrast
                                 matrix element.  On the specular rod it
                                 already contains the constant
                                 :math:`\\delta_m+\\mathrm{i}\\beta_m` slab
                                 terms; on every other rod it cannot.
    ``unperturbed_amplitude``    stored.  :math:`r_0`, the Fresnel amplitude of
                                 the prepared reference.  Zero off specular,
                                 where no unperturbed beam exists in the exit
                                 direction.
    ``contributions``            stored.  Per-record ``F_atomic`` and
                                 ``F_reference``.
    ``F_atomic``                 derived.  The actual-density part of ``F_h``.
    ``F_reference``              derived.  The complex slab amplitude in
                                 ``F_h == F_atomic - F_reference``.  Zero off
                                 specular.
    ``scattered_amplitude``      derived.  :math:`r_{\\mathbf{h}}`.
    ``total_amplitude``          derived.  :math:`r = r_0 + r_{\\mathbf{h}}`.
    ``F_effective``              derived.  ``total_amplitude`` with the
                                 prefactor inverted.
    ``field_intensity``          derived.  :math:`|r|^2`.
    ``flux_factor``              derived.  :math:`\\mathrm{Re}\\,\\kappa_f /
                                 \\mathrm{Re}\\,\\kappa_i`; exactly one on
                                 specular points.
    ``reflectivity``             derived.  The flux reflectivity
                                 :math:`R = |r|^2\\,\\mathrm{Re}\\,\\kappa_f /
                                 \\mathrm{Re}\\,\\kappa_i`.
    ===========================  ==============================================

    So ``F_h`` -> ``scattered_amplitude`` -> ``total_amplitude`` ->
    ``F_effective`` is one chain; the members are not independent.
    """

    prepared: PreparedCTR
    F_h: complex | np.ndarray
    unperturbed_amplitude: complex | np.ndarray
    bulk_mode: str
    contributions: tuple[DWBAContribution, ...]

    @property
    def amplitude_prefactor(self):
        """Return ``2 pi i r_e / (A_ref kappa_f)``, the amplitude conversion."""
        return _amplitude_prefactor(self.prepared)

    @property
    def F_atomic(self):
        """Return the actual-density part of :attr:`F_h`.

        This is the coherent sum of the generated records' atomic four-channel
        amplitudes, Eq. (2.13) of the design note.
        """
        return sum(
            (contribution.F_atomic for contribution in self.contributions),
            start=0j,
        )

    @property
    def F_reference(self):
        """Return the planar-reference part of :attr:`F_h`.

        This is the constant :math:`\\delta_m+\\mathrm{i}\\beta_m` density of
        every prepared optical slab, integrated over the slab and summed over
        channels, Eq. (3.5) of the design note.  The design note writes the
        same physics as a single Fourier coefficient whose contrast
        :math:`\\Delta\\rho_f` already carries :math:`-\\overline\\rho_{f,m}`;
        the split here is that quantity with the sign factored out, not a
        different convention.
        """
        return sum(
            (contribution.F_reference for contribution in self.contributions),
            start=0j,
        )

    @property
    def scattered_amplitude(self):
        """Return the dimensionless scattered amplitude :math:`r_{\\mathbf{h}}`.

        This is the prefactor documented on this class applied to :attr:`F_h`.
        """
        return self.amplitude_prefactor * self.F_h

    @property
    def total_amplitude(self):
        """Return :math:`r = r_0 + r_{\\mathbf{h}}`."""
        return self.unperturbed_amplitude + self.scattered_amplitude

    @property
    def F_effective(self):
        """Return the structure factor a kinematic analysis would infer.

        This inverts the prefactor documented on this class, applying it to the
        *total* amplitude rather than to the perturbation alone:

        .. math::

            F_{\\mathrm{eff}}
            = \\frac{A_{\\mathrm{ref}}\\,\\kappa_f}{2\\pi\\mathrm{i}\\,r_e}\\,
              \\left(r_0 + r_{\\mathbf{h}}\\right).

        Use it to compare a DWBA model against data that were reduced
        kinematically, i.e. against an experimental ``|F|``.  It is a DWBA
        output and is **not** the structure factor of a separate kinematical
        model; that is ``SXRDCrystal.F``.  The two are compared with each
        other, never substituted for one another.

        Three properties must be kept in mind.

        * It is **not linear** in the model electron density, because
          :math:`r_0` is the zeroth-order amplitude and is exact in the
          reference to all orders.  The DWBA structure factor of the sample is
          :attr:`F_h`.
        * It is meaningful only **well above the critical angle**, tending to
          zero as :math:`\\alpha_f\\to0`.
        * Off specular it **degenerates to** :attr:`F_h`.

        ``doc/source/dwba.rst`` gives the large-:math:`Q_z` limit that
        justifies it.
        """
        return self.total_amplitude / self.amplitude_prefactor

    def _require_reflection(self):
        if self.bulk_mode != "semi_infinite":
            raise ValueError("Reflectivity requires a semi-infinite bulk result.")

    @property
    def field_intensity(self):
        """Return one polarization channel's field intensity :math:`|r|^2`.

        This is the squared modulus of the dimensionless amplitude, with no
        incident-to-exit normal-flux factor.  It is the quantity that converts
        to an effective structure factor through ``amplitude_prefactor``;
        off specular it is **not** a reflectivity, see :attr:`reflectivity`.

        Off specular and for cross-polarization channels, the unperturbed
        amplitude is zero and this is ``abs(scattered_amplitude) ** 2``. A
        physical observable requires a semi-infinite bulk result;
        ``bulk_mode="unit_cell"`` remains a matrix-element diagnostic.
        """
        self._require_reflection()
        return np.abs(self.total_amplitude) ** 2

    @property
    def flux_factor(self):
        """Return :math:`\\mathrm{Re}\\,\\kappa_f / \\mathrm{Re}\\,\\kappa_i`.

        Both normal wavevectors are taken in the incident (ambient) medium,
        :math:`\\kappa = k_0 n_{\\mathrm{ambient}} \\sin\\alpha`.  The factor
        is the ratio of the outgoing and incident normal energy flux per unit
        field intensity through the same sample area: the incident footprint
        grows as :math:`1/\\sin\\alpha_i`, the exit beam leaving it has the
        cross-section :math:`\\sin\\alpha_f`.  It is exactly one on specular
        points.  Absorption along the path through the ambient to the
        detector is a separate transmission correction and is not included.
        """
        return _flux_factor(self.prepared)

    @property
    def reflectivity(self):
        """Return one polarization channel's flux reflectivity :math:`R`.

        .. math::

            R = |r|^2\\,\\frac{\\mathrm{Re}\\,\\kappa_f}{\\mathrm{Re}\\,\\kappa_i},

        the fraction of the incident photon flux scattered into this rod,
        i.e. the conventional X-ray reflectivity, also off specular.  For a
        dry sample and :attr:`F_h` alone it reduces to the kinematical
        Vlieg (1997) equation (63),
        :math:`R = r_e^2\\lambda^2|F|^2/(A^2\\sin\\alpha_i\\sin\\alpha_f)`,
        which is symmetric in the two angles; :attr:`field_intensity` is not.

        On the specular rod :attr:`flux_factor` is one and at small angles
        this is *exact* up to the first-order truncation in the contrast: the
        problem is genuinely one-dimensional there and :math:`r_0` carries
        the reference's Fresnel and refraction response to all orders, so the
        only error is second order in the density contrast and shrinks as the
        angle decreases.  Squaring the amplitude rather than expanding it also
        keeps the result non-negative.  ``doc/source/dwba.rst`` gives the
        argument, the measured accuracy, and the strictly linearised variant
        used as a regime diagnostic.
        """
        return self.field_intensity * self.flux_factor

@dataclass(frozen=True)
class _GeometryRule:
    fixed: str
    angle: float
    mirrorx: bool


@dataclass(frozen=True)
class _PreparedGeometry:
    shape: tuple
    scalar: bool
    hkl_reference: np.ndarray
    alpha_i: np.ndarray
    alpha_f: np.ndarray
    vlieg_angles: np.ndarray | None


class DWBAState:
    """Resolve, prepare, cache, and evaluate DWBA scans for one crystal."""

    def __init__(self, crystal):
        self._crystal = crystal
        self._orientation = _readonly_array(np.identity(3), np.float64)
        self._default_geometry = None
        self._rod_geometry = {}
        self._geometry_revision = 0
        self._geometry_cache = OrderedDict()
        self._reference_cache = OrderedDict()
        self._field_cache = OrderedDict()
        self._field_cache_capacity = _FIELD_CACHE_SIZE
        self._prepared_cache = OrderedDict()
        self._sublattice_profiles = {}
        self._continuous_integral_cache = OrderedDict()
        self._water_contrast_cache = OrderedDict()
        self._batch_depth = 0
        self._batch_domains = {}
        self._batch_domain_key = None
        self._batch_optics = None
        self._batch_evaluator = None
        self._batch_stack = None
        self._batch_snapshot = None
        self._batch_packings = {}
        self._batch_profiles = {}
        self._batch_field_blocks = OrderedDict()
        self._batch_native = None
        self._batch_reuse = True
        self._cache_counters = {
            "geometry_hits": 0,
            "geometry_misses": 0,
            "reference_hits": 0,
            "reference_misses": 0,
            "field_hits": 0,
            "field_misses": 0,
            "prepared_hits": 0,
            "prepared_misses": 0,
            "snapshot_builds": 0,
            "packing_builds": 0,
            "profile_builds": 0,
            "profile_hits": 0,
            "field_block_hits": 0,
        }

    @property
    def profile(self):
        """Return the crystal-owned optical profile and its fitted density edits."""
        return self._crystal._live_optical_profile()

    @property
    def orientation(self):
        """Return the configured 3-by-3 orientation matrix."""
        return self._orientation

    def __getstate__(self):
        # Native batch scratch belongs to this owner and is not serializable.
        # Copying a crystal must remain possible while a batch is active.
        state = {**self.__dict__, "_batch_native": None}
        state.pop("_profile_view", None)
        state.pop("_profile_selection", None)
        # A detached domain must start its own batch. In particular, never
        # recursively copy its siblings, their exit callbacks or scan tables.
        state.update(_batch_depth=0, _batch_domains={}, _batch_stack=None,
                     _batch_domain_key=None,
                     _batch_optics=None, _batch_evaluator=None,
                     _batch_snapshot=None, _batch_packings={}, _batch_profiles={},
                     _batch_field_blocks=OrderedDict())
        if self._batch_depth or self._crystal._has_inc_domains():
            state.update(_prepared_cache=OrderedDict(), _field_cache=OrderedDict(),
                         _reference_cache=OrderedDict())
        state["_sublattice_profiles"] = {}
        return state

    def set_orientation(self, U):
        """Set the orientation matrix used by Vlieg angle calculations.

        :param numpy.ndarray U:
            Finite, nonsingular 3-by-3 orientation matrix.
        """
        U = np.asarray(U, dtype=np.float64)
        if U.shape != (3, 3) or not np.all(np.isfinite(U)):
            raise ValueError("U must be a finite 3-by-3 matrix.")
        if abs(np.linalg.det(U)) <= np.finfo(np.float64).eps:
            raise ValueError("U must be nonsingular.")
        self._orientation = _readonly_array(U)
        self._geometry_revision += 1
        self._geometry_cache.clear()
        self._prepared_cache.clear()

    def set_ctr_geometry(
        self,
        *,
        alpha_i=None,
        alpha_f=None,
        equal_angles=False,
        rods=None,
        mirrorx=False,
    ):
        """Set a persistent Vlieg z-mode geometry rule.

        Exactly one of ``alpha_i``, ``alpha_f``, or ``equal_angles=True`` is
        required. Angles are in radians. ``rods=None`` sets the default rule
        for non-specular points; otherwise ``rods`` contains ``(h, k)`` pairs.
        """
        selected = int(alpha_i is not None) + int(alpha_f is not None) + int(
            bool(equal_angles)
        )
        if selected != 1:
            raise ValueError(
                "Set exactly one of alpha_i, alpha_f, or equal_angles=True."
            )
        if equal_angles:
            rule = _GeometryRule("eq", 0.0, bool(mirrorx))
        else:
            angle = float(alpha_i if alpha_i is not None else alpha_f)
            if not np.isfinite(angle) or angle <= 0.0 or angle > 0.5 * np.pi:
                raise ValueError("The fixed glancing angle must be in (0, pi/2].")
            rule = _GeometryRule(
                "in" if alpha_i is not None else "out",
                angle,
                bool(mirrorx),
            )
        if rods is None:
            self._default_geometry = rule
        else:
            normalized = []
            for rod in rods:
                if len(rod) != 2:
                    raise ValueError("Each rod must be an (h, k) pair.")
                key = (float(rod[0]), float(rod[1]))
                if not np.all(np.isfinite(key)):
                    raise ValueError("Rod coordinates must be finite.")
                normalized.append(key)
            if not normalized:
                raise ValueError("rods must not be empty.")
            for key in normalized:
                self._rod_geometry[key] = rule
        self._geometry_revision += 1
        self._geometry_cache.clear()
        self._prepared_cache.clear()

    def set_field_cache_capacity(self, capacity):
        """Set the maximum number of retained electric-field cache entries.

        Entries are populated on demand. A request larger than the capacity
        still evaluates in full; only its least-recent entries are evicted
        from the persistent cache. Existing prepared scans remain usable.

        A temporary ``ctr_fitting(dwba_field_cache_capacity=...)`` override
        takes precedence over this persistent setting until the context exits.

        :param int capacity: Positive entry count. The default is 16384.
        :raises ValueError: If ``capacity`` is not a positive integer.
        """
        self._field_cache_capacity = _validate_field_capacity(capacity)
        self._apply_field_limit()

    def _effective_field_capacity(self):
        scope = _dwba_fields.get()
        if scope is not None and scope.capacity is not None:
            return scope.capacity
        return self._field_cache_capacity

    def _trim_field_cache(self, capacity):
        evictions = max(0, len(self._field_cache) - capacity)
        for _ in range(evictions):
            self._field_cache.popitem(last=False)
        return evictions

    def _apply_field_limit(self):
        scope = _dwba_fields.get()
        evictions = self._trim_field_cache(self._effective_field_capacity())
        if scope is not None:
            scope.states.add(self)
            scope.evictions += evictions

    def _record_field_lookups(self, hits, misses):
        self._cache_counters["field_hits"] += hits
        self._cache_counters["field_misses"] += misses
        scope = _dwba_fields.get()
        if scope is not None:
            scope.hits += hits
            scope.misses += misses

    def clear_cache(self):
        """Clear all automatic DWBA geometry, reference, field, and scan caches."""
        self._geometry_cache.clear()
        self._reference_cache.clear()
        self._field_cache.clear()
        self._prepared_cache.clear()
        self._sublattice_profiles = {}
        self._continuous_integral_cache.clear()
        self._water_contrast_cache.clear()
        if getattr(self, "_profile_view", None) is not None:
            self._profile_view._clear_terraces()
        self._batch_field_blocks.clear()
        self._batch_native = None

    def _energy_changed(self):
        self.clear_cache()

    def cache_info(self):
        """Return DWBA cache sizes and cumulative hit/miss counters."""
        return {
            **self._cache_counters,
            "geometry_size": len(self._geometry_cache),
            "continuous_integral_size": len(self._continuous_integral_cache),
            "water_contrast_size": len(self._water_contrast_cache),
            "reference_size": len(self._reference_cache),
            "field_size": len(self._field_cache),
            "prepared_size": len(self._prepared_cache),
            "prepared_capacity": _PREPARATION_CACHE_SIZE,
            "field_capacity": self._effective_field_capacity(),
        }

    @contextmanager
    def batch(self):
        """Share rod-independent atomic work across a block of evaluations.

        Nested scopes share the outer scope. The outermost scope releases
        assembled field blocks and native scratch even after an exception.
        Within ``ctr_fitting``, a successful batch can return detached domain
        material to the fit cache. Geometry, optical-reference, preparation
        and field caches have separate lifetimes. Fitted dry finite domains
        also retain their latest matching material and packed atoms.

        Use this scope only for direct calls on a fixed crystal. Do not
        change the crystal while the batch is active. The optimizer manages
        a fresh batch for each DWBA evaluation. For a fit, use
        ``ctr_fitting()`` around the minimizer.
        """
        if self._batch_depth == 0:
            self._batch_stack = ExitStack()
            self._batch_snapshot = None
            self._batch_packings = {}
            self._batch_profiles = {}
            self._batch_field_blocks = OrderedDict()
            self._batch_native = None
            self._batch_reuse = True
        self._batch_depth += 1
        retained = ()
        try:
            yield self
            if self._batch_depth == 1 and self._batch_domain_key is not None:
                # Save bound records before closing child scopes, but publish
                # only after the whole batch has completed successfully.
                retained = [(selection, child, child._batch_snapshot)
                            for selection, (child, _, _) in self._batch_domains.items()]
        finally:
            self._batch_depth -= 1
            if self._batch_depth == 0:
                self._batch_domains.clear()
                key, self._batch_domain_key = self._batch_domain_key, None
                self._batch_optics = None
                self._batch_evaluator = None
                stack, self._batch_stack = self._batch_stack, None
                stack.close()
                self._batch_snapshot = None
                self._batch_packings = {}
                self._batch_profiles = {}
                self._batch_field_blocks.clear()
                self._batch_native = None
                self._batch_reuse = True
                for selection, child, snapshot in retained:
                    child._retain_domain(key, selection, snapshot)

    def _domain_optics(self):
        """Resolve the fitted dry terrace stacks once for all selected poses."""
        if self._batch_optics is None:
            crystal = self._crystal
            groups = {}
            if crystal._uses_optical_profile() and self.profile._dry_domains():
                profile = self.profile
                optical = profile._evaluator()
                if profile._terraces.averages:
                    for group, grid, states in optical._rendered_groups():
                        groups[group.domain_id] = (
                            profile._terraces.averages[group.domain_id],
                            (optical, group, grid, states),
                        )
            self._batch_optics = groups
        return self._batch_optics

    def _retain_domain(self, key, selection, snapshot):
        """Return a detached crystal and its bound records without scan caches."""
        work, token = key
        crystal = self._crystal
        if snapshot is None:
            return
        # Detach the runtime owner, including references to the parent's fields.
        # A subsequent batch will install a fresh state with current geometry.
        crystal._dwba_state = None
        size = getattr(self, "_material_charge", None)
        if size is None:
            try:
                size = len(pickle.dumps((crystal, snapshot), protocol=5))
            except (pickle.PicklingError, AttributeError, TypeError, RecursionError):
                return
        bound = hasattr(self, "_profile_selection")
        work.put(("domain", token, selection, bound), (crystal, snapshot, size), size)

    def _batch_domain(self, selection):
        """Pin a detached conditional crystal for this immutable rod loop."""
        if selection not in self._batch_domains:
            optics = (self._batch_optics or {}).get(selection)
            if not self._batch_domains:
                work = _dwba_work.get()
                if work is not None and self._crystal._has_height_boundary():
                    token = _dwba_crystal_key(self._crystal)
                    if token is not None:
                        self._batch_domain_key = work, token
            saved = None
            if self._batch_domain_key is not None:
                work, token = self._batch_domain_key
                key = "domain", token, selection, optics is not None
                saved = work.get(key, take=True)
            if saved is None:
                child = self._crystal._materialize_inc(selection).dwba
                child.clear_cache()
            else:
                from ._CTRsurface_states import _copy_geometry

                crystal, snapshot, size = saved
                _copy_geometry(self._crystal, crystal)
                child = crystal.dwba
                child._material_charge = size
            self._batch_stack.enter_context(child.batch())
            if saved is not None:
                child._batch_snapshot = snapshot
            child._batch_profiles = self._batch_profiles
            child._batch_field_blocks = self._batch_field_blocks
            child._reference_cache = self._reference_cache
            child._field_cache = self._field_cache
            # The fit scope tracks cache owners weakly. Register the parent
            # so temporary capacity overrides are restored after child exit.
            self._apply_field_limit()
            if optics is not None:
                snapshot, child._profile_selection = optics
                child._batch_snapshot = child._bind_surface_snapshot(*snapshot)
                # The profile replaces this mapping on every structural
                # change. Only the optical edits may vary across its lifetime.
                child._batch_packings = self.profile._terraces.packings.setdefault(
                    selection, {}
                )
            records, model, _ = child._atomic_model_snapshot()
            signature = _hash_record_geometry(records, include_identity=False)
            self._batch_domains[selection] = (
                child, signature, model.geometry_fingerprint
            )
        return self._batch_domains[selection]

    def _require_available(self, *, require_native=True):
        if require_native and (
            not HAS_CPP_ACCEL or not hasattr(_CTRcalc_cpp, "unitcell_F_DWBA_records")
        ):
            raise RuntimeError(
                "DWBA requires the native CTR extension with DWBA support."
            )
        if not hasattr(self._crystal.uc_bulk, "_E"):
            raise ValueError("Set the bulk unit-cell energy before using DWBA.")
        self._water_components(place=False)
        for component in self._crystal.uc_surface_list:
            if not isinstance(
                component,
                UnitCell | Film | EpitaxyInterface | RoughSurface | WaterModel
                | _FrozenMaterial | SublatticeFilm,
            ):
                raise NotImplementedError(
                    f"Unsupported DWBA component {type(component).__name__}."
                )

    def _water_components(self, *, place=True):
        if (
            place
            and not self._crystal._has_height_boundary()
            and any(
                isinstance(c, RoughSurface)
                and c.water is not None
                and c.underlying_film is None
                for c in self._crystal.uc_surface_list
            )
        ):
            self._crystal.apply_stacking()
        result = []
        for index, component in enumerate(self._crystal.uc_surface_list):
            if isinstance(component, WaterModel):
                if getattr(component, "_surface_owner", None) is not None:
                    raise ValueError(
                        "Owned water cannot also be a top-level component."
                    )
                result.append((index, component))
            elif isinstance(component, RoughSurface) and component.water is not None:
                result.append((index, component.water))
        if len(result) > 1:
            raise ValueError("Only one water half-space is supported.")
        if place and result:
            index, water = result[0]
            owner = self._crystal.uc_surface_list[index]
            if isinstance(owner, RoughSurface):
                if self._crystal._has_height_boundary():
                    average = self._crystal._surface_state_plan()._average()
                    return [
                        (index, water) for _, water in average.dwba._water_components()
                    ]
                result = [(index, owner._sync_water())]
        physical = []
        for index, water in result:
            transform = self._crystal._selected_placements.get(
                self._crystal.uc_surface_list[index].name
            )
            motif = getattr(water, "_inc_motif", None)
            if transform is not None or motif is not None:
                water = copy.copy(water)
                shift = 0.0
                pose = []
                if transform is not None:
                    self._live_position_transform(water, transform[0])
                    shift += self._lab_shift(transform[1])[2]
                    pose.extend(transform)
                if motif is not None:
                    matrix, scale = motif
                    pose.append(matrix)
                    position = self._live_position_transform(water, np.eye(3))
                    self._validate_planar_transform(position @ matrix[:, :3])
                    shift += (position @ water.R_mat @ matrix[:, 3])[2]
                    if not scale:
                        continue
                    water._dwba_domain_scale = scale
                water.pos_absolute += shift
                water._dwba_domain_pose = _hash_arrays(*pose)
            if place and (
                getattr(self._crystal, "_optical_water_attachment", None)
                or getattr(self._crystal, "_optical_water_parent", None)
            ):
                from ._CTRoptical_attachment import _placed_water

                source, state = getattr(
                    self._crystal, "_optical_water_parent", (self._crystal, None)
                )
                water = _placed_water(source, water, state)
            physical.append((index, water))
        return physical

    def _lab_shift(self, shift):
        bulk = self._crystal.uc_bulk
        reciprocal = self._orientation @ bulk.B_mat @ bulk.refHKLTransform
        return 2.0 * np.pi * np.linalg.solve(reciprocal.T, shift)

    @staticmethod
    def _physical_cell(cell):
        if (
            getattr(cell, "_inc_motif", None) is None
            and getattr(cell, "_inc_inner_domains", None) is None
        ):
            return cell
        matrices, weights = cell._scattering_domains()
        selected = copy.copy(cell)
        shifts = getattr(cell, "_optical_anchor_shift", None)
        if shifts is not None and len(cell.coherentDomainMatrix):
            selected._optical_anchor_shift = np.repeat(
                shifts, len(matrices) // len(cell.coherentDomainMatrix))
        if hasattr(cell, "_optical_bookkeeping_domains") and len(
            cell.coherentDomainMatrix
        ):
            selected._optical_bookkeeping_domains = np.repeat(
                cell._optical_bookkeeping_domains,
                len(matrices) // len(cell.coherentDomainMatrix),
            )
        selected.coherentDomainMatrix = matrices
        selected.coherentDomainOccupancy = weights
        return selected

    def _ambient_index(self):
        from ._CTRwater_dwba import _scale

        waters = self._water_components(place=False)
        if not waters:
            return 1.+0j
        index, water = waters[0]
        return 1 - (
            _scale(water._E)
            * water.bulk_density
            * self._crystal.weights[index]
            * getattr(water, "_dwba_domain_scale", 1.0)
        )

    def _live_records(self, *, already_stacked=False, require_native=True):
        if self._crystal._has_height_boundary():
            plan = self._crystal._surface_state_plan()
            average = (plan._average(optical=True)
                       if getattr(plan, '_parallel_material', False)
                       else plan._average())
            return self._surface_records(average.dwba._live_records())
        self._require_available(require_native=require_native)
        if not already_stacked and (self._crystal.enable_uc_stacking
                or self._crystal._stack_policy is not None):
            self._crystal.apply_stacking()
        records = self._solid_records(
            self._crystal.uc_surface_list, self._crystal.weights, self._crystal.domains
        )
        return self._with_water_records(records)

    def _solid_records(self, components, weights, domains):
        """Bind material records to the current reciprocal frame and shifts in Å."""
        bulk = self._crystal.uc_bulk
        records = [
            _LiveAtomicRecord(
                component_index=-1,
                component_name=bulk.name,
                component_type=type(bulk).__name__,
                record_index=0,
                record_name=bulk.name,
                role="bulk",
                layer=None,
                cell=self._physical_cell(bulk),
                component_weight=1.0,
                outer_domains=((np.identity(3, dtype=np.float64), 1.0),),
                identity_token=("bulk", id(bulk)),
            )
        ]
        for component_index, (component, component_weight, outer_domains) in enumerate(
            zip(components, weights, domains)
        ):
            if not np.isfinite(component_weight):
                raise ValueError("DWBA component weights must be finite.")
            outer_domains = tuple(outer_domains)
            placement = self._crystal._selected_placements.get(component.name)
            shift = (0.0, 0.0, 0.0)
            if placement is not None:
                rotation, delta = placement
                outer_domains = tuple((m @ rotation, w) for m, w in outer_domains)
                shift = tuple(self._lab_shift(delta))
            for record_index, (role, cell) in enumerate(
                _placed_record_cells(component)
            ):
                records.append(
                    _LiveAtomicRecord(
                        component_index=component_index,
                        component_name=component.name,
                        component_type=type(component).__name__,
                        record_index=record_index,
                        record_name=cell.name,
                        role=role,
                        layer=_record_layer(cell),
                        cell=self._physical_cell(cell),
                        shift_A=shift,
                        component_weight=float(component_weight),
                        outer_domains=outer_domains,
                        identity_token=(
                            "surface",
                            component_index,
                            id(component),
                            role,
                            record_index,
                            _record_layer(cell),
                        ),
                    )
                )
        return records

    def _with_water_records(self, records):
        for component_index, water in self._water_components():
            weight = float(self._crystal.weights[component_index]) * getattr(
                water, "_dwba_domain_scale", 1.0
            )
            if not np.isfinite(weight) or weight <= 0:
                raise ValueError("Water component weight must be finite and positive.")
            domains = self._crystal.domains[component_index]
            if (
                len(domains) != 1
                or not np.allclose(domains[0][0], np.eye(3))
                or domains[0][1] != 1
            ):
                raise NotImplementedError(
                    "Water DWBA requires an identity outer domain."
                )
            records.append(
                _LiveAtomicRecord(
                    component_index,
                    self._crystal.uc_surface_list[component_index].name,
                    "WaterModel",
                    0,
                    water.name,
                    "water",
                    None,
                    water,
                    weight,
                    ((np.eye(3), 1.0),),
                    (
                        "water",
                        component_index,
                        id(self._crystal.uc_surface_list[component_index]),
                    ),
                )
            )
        return tuple(records)

    def _cell_profile(self, cell, *, layer=None, kind="finite"):
        """Reuse exact unit-cell optics only within an immutable fit batch.

        Keys include physical planes, coherent domains, density and energy;
        transformed component weights and terrace slab assembly stay separate.
        Unknown subclasses retain their own optical implementation.
        """
        cache = self._batch_profiles if self._batch_depth else None
        key = None
        if (cache is not None and type(cell) is UnitCell
                and hasattr(cell, "f") and hasattr(cell, "_E")
                and not any(name in cell.__dict__ for name in (
                    "optical_profile", "optical_profile_asbulk", "split_in_layers",
                    "_crystallinity_labels"))):
            key = (kind, layer, _fingerprint(
                cell.basis, cell.f, cell.a, cell.alpha, cell.R_mat, cell.R_mat_inv,
                [cell._E, cell.volume, cell.uc_area], cell._crystallinity_labels(),
                cell.coherentDomainMatrix, cell.coherentDomainOccupancy,
            ), repr((cell.layerpos, cell._explicit_layer_cycle,
                     getattr(cell, "_optical_plane_geometry", None),
                     getattr(cell, "_optical_bookkeeping_domains", None),
                     getattr(cell, "_optical_layer_origin", None),
                     getattr(cell, "_optical_layer_thickness_fraction", None))))
            if key in cache:
                self._cache_counters["profile_hits"] += 1
                return cache[key]
        selected = cell if layer is None else _masked_layer_cell(cell, layer)
        if kind == "bulk":
            value = selected.optical_profile_asbulk()
        elif kind == "thickness":
            value = _optical_profile(selected, thickness=True, stacking=True)
        else:
            value = selected.optical_profile()
        if kind != "bulk":
            value = _without_empty_bookkeeping(selected, value)
        self._cache_counters["profile_builds"] += 1
        if key is not None:
            value = _readonly_array(value)
            cache[key] = value
        return value

    def _tagged_component_profile(self, component, records, layout, assembly_count,
                                  plane_intervals):
        values = []
        shares = []
        for global_index, record in records:
            if isinstance(record.cell, WaterModel):
                continue
            shifts = getattr(record.cell, "_optical_anchor_shift", None)
            slots = [(slot, layer) for slot, (owner, layer) in enumerate(layout)
                     if owner == global_index]
            thickness = self._cell_profile(record.cell, kind="thickness")
            if type(record.cell) is UnitCell and (
                    "optical_profile" not in record.cell.__dict__):
                profile = thickness[:, :3]
            else:
                profile = self._cell_profile(record.cell)
            if not len(profile):
                continue
            if shifts is not None:
                shifts = _without_empty_bookkeeping(record.cell, np.asarray(shifts))
                shifts = np.tile(shifts, len(profile) // len(shifts))
            for outer_matrix, outer_occupancy in record.outer_domains:
                if not np.isfinite(outer_occupancy):
                    raise ValueError(
                        "DWBA crystal-domain occupancies must be finite."
                    )
                position_transform = self._live_position_transform(
                    record.cell, outer_matrix
                )
                normal_stretch = float(position_transform[2, 2])
                scale = (
                    record.component_weight
                    * float(outer_occupancy)
                    / normal_stretch
                )
                transformed = np.array(profile, copy=True)
                transformed[:, 0] *= normal_stretch
                transformed[:, 0] += record.shift_A[2]
                transformed[:, 1:] *= scale
                anchor = thickness[:, 4] * normal_stretch + record.shift_A[2]
                if shifts is not None:
                    actual_z = transformed[:, 0].copy()
                    transformed[:, 0] += normal_stretch * shifts
                    anchor += normal_stretch * shifts
                tagged = np.zeros((assembly_count, len(profile), 2), dtype=np.float64)
                widths = thickness[:, 3] * normal_stretch
                for slot, layer in slots:
                    partial = (profile if len(slots) == 1 else
                               self._cell_profile(record.cell, layer=layer))
                    tagged[slot] = partial[:, 1:] * scale
                    if shifts is not None:
                        moved = (shifts != 0) & np.any(tagged[slot] != 0, axis=1)
                        if np.any(moved):
                            # Move only this material from the shared grid
                            # point back to its physical interval. Equal and
                            # opposite boxes preserve its areal inventory.
                            contribution = tagged[slot, moved]
                            plane_intervals.append((
                                slot, np.r_[actual_z[moved], transformed[moved, 0]],
                                np.tile(widths[moved], 2),
                                np.concatenate((contribution, -contribution)),
                            ))
                    tagged[slot] *= widths[:, None]
                values.append(_plane_rows(anchor, transformed, widths))
                shares.append(tagged)
        if not values:
            return (
                np.empty((0, 5), dtype=np.float64),
                np.empty((assembly_count, 0, 2), dtype=np.float64),
            )
        values = np.concatenate(values, axis=0)
        shares = np.concatenate(shares, axis=1)
        if not isinstance(component, UnitCell):
            values, shares = _combine_tagged(values, shares)
        return values, shares

    def _cached_component_profile(self, key, component, selected, layout,
                                  assembly_count, plane_intervals):
        """Reuse one dry component's planes in Å and signed optical shares.

        A terrace can gain or lose neighbouring records. Only cache local
        slots, then map them into this terrace's exact layer ordering.
        """
        work = _dwba_work.get()
        owners = {index for index, _ in selected}
        slots = [i for i, (owner, _) in enumerate(layout) if owner in owners]
        cached = work.get(key)
        if cached is None:
            local = [layout[i] for i in slots]
            intervals = []
            values, shares = self._tagged_component_profile(
                component, selected, local, len(local), intervals
            )
            size = values.nbytes + shares.nbytes + sum(
                z.nbytes + widths.nbytes + weights.nbytes
                for _, z, widths, weights in intervals
            )
            work.put(key, (values, shares, intervals), size)
        else:
            values, shares, intervals = cached
        tagged = np.zeros((assembly_count, len(values), 2), dtype=np.float64)
        tagged[slots] = shares
        plane_intervals.extend(
            (slots[slot], z, widths, weights) for slot, z, widths, weights in intervals
        )
        return values, tagged

    def _surface_records(self, records):
        """Preserve native component provenance and stable preparation identity."""
        crystal = self._crystal
        by_name = {c.name: (i, c) for i, c in enumerate(crystal.uc_surface_list)}
        result = []
        for record in records:
            if record.component_index == -1:
                result.append(replace(
                    record, identity_token=("bulk", id(crystal.uc_bulk))))
                continue
            name = (
                getattr(
                    record.cell, "_bounded_surface_owner_name", record.component_name
                )
                if record.role == "water"
                else record.component_name
            )
            index, component = by_name[name]
            result.append(
                replace(
                    record,
                    component_index=index,
                    component_name=name,
                    component_type=type(component).__name__,
                    identity_token=(
                        "bounded_surface",
                        id(component),
                        record.record_index,
                        record.role,
                        record.layer,
                    ),
                )
            )
        return tuple(result)

    def _bind_surface_snapshot(self, records, model, profile):
        """Rebind detached average records to their finite material owners."""
        records = self._surface_records(records)
        geometry = _hash_record_geometry(records)
        descriptors = tuple(_record_descriptor(r) for r in records)
        model = replace(
            model, descriptors=descriptors, geometry_fingerprint=geometry,
            decomposition_fingerprint=_hash_arrays(
                model.reference_shares, model.layer_reference_shares)
            + geometry + repr(descriptors).encode("utf-8"))
        return records, model, profile

    def _atomic_model_snapshot(self, *, raw_structure=False, already_stacked=False,
                               tolerances=None):
        cacheable = self._batch_depth and tolerances is None and not raw_structure
        if cacheable and self._batch_snapshot is not None:
            if self._crystal._stack_policy is not None:
                # Batches prohibit model mutation, but must not let a cached
                # snapshot conceal invalid strict geometry if a caller does
                # change parameters. Keep valid-batch cache semantics intact.
                try:
                    self._crystal.apply_stacking()
                except ValueError:
                    self._batch_snapshot = None
                    self._batch_packings = {}
                    raise
            return self._batch_snapshot

        self._cache_counters["snapshot_builds"] += 1
        if self._crystal._has_height_boundary():
            direct = cacheable and self.profile._single_dry_fit()
            if direct and self._crystal._uses_fitted_optical_stack():
                # The dry freeze has already formed the probability-weighted
                # union grid. Bind its detached records to this batch's owners.
                self._fit_evaluator()
                average = self.profile._terraces.averages.get(())
                if average is not None:
                    self._batch_snapshot = self._bind_surface_snapshot(*average)
                    return self._batch_snapshot
            plan = self._crystal._surface_state_plan()
            if getattr(plan, '_parallel_material', False):
                records, model, profile = plan._optical_snapshot(
                    getattr(self, '_sublattice_profiles', {}))
            elif direct:
                records, model, profile = plan._optical_snapshot(direct=True)
            else:
                records, model, profile = plan._optical_snapshot()
            if raw_structure:
                return profile.values.copy()
            snapshot = self._bind_surface_snapshot(records, model, profile)
            if cacheable:
                self._batch_snapshot = snapshot
            return snapshot
        # A sampled solid profile can be assembled with Python optics alone.
        records = self._live_records(already_stacked=already_stacked,
                                     require_native=not raw_structure)
        if cacheable and self._batch_evaluator is not None:
            # The live inputs matched the detached trial on entry. Stacking a
            # flat film now populates the same derived layer cells as the trial.
            # Track their contents so the next cap edit can reuse this freeze.
            self.profile._source_key = self.profile._input_key()
        snapshot = self._assemble_atomic_snapshot(
            records, self._crystal.uc_surface_list, raw_structure, tolerances
        )
        if cacheable:
            self._batch_snapshot = snapshot
        return snapshot

    def _assemble_atomic_snapshot(self, records, components, raw_structure=False,
                                  tolerances=None, *, component_keys=None):
        """Assemble the supplied native planes and signed layer inventories."""
        record_count = len(records)
        layout = _layer_reference_layout(records)
        slot_count = len(layout)
        plane_intervals = []
        bulk_slots = [(slot, layer) for slot, (owner, layer) in enumerate(layout)
                      if owner == 0]
        # All finite shares carry areal inventories. Only the substrate
        # half-space also needs its native volume density.
        assembly_count = slot_count + len(bulk_slots)
        period = 0.
        water = next((r.cell for r in records if r.role == "water"), None)
        bare = not components
        uniform_bulk = len(bulk_slots) == 1
        if (bare or water is not None) and not uniform_bulk:
            one = records[0].cell.optical_profile_asbulk(noUC=1)
            uniform_bulk = (np.ptp(one[:, 1]) <= _OPTICAL_DELTA_TOLERANCE
                            and np.ptp(one[:, 2]) <= _OPTICAL_BETA_TOLERANCE)
        bare_water = (len(records) == 2 and water is not None
                      and uniform_bulk)
        if bare and uniform_bulk and not raw_structure:
            profile = homogeneous_bulk_profile(records[0].cell)
            shares = np.zeros((slot_count, 2, 2), dtype=np.float64)
            for slot, layer in bulk_slots:
                partial = (
                    profile
                    if len(bulk_slots) == 1
                    else homogeneous_bulk_profile(
                        _masked_layer_cell(records[0].cell, layer)
                    )
                )
                shares[slot, 0] = partial.values[0, 1:]
            stratified = profile
        else:
            if bare_water:
                bulk_profile = homogeneous_bulk_profile(records[0].cell).values[:1]
                bulk_widths = np.array([records[0].cell.a[2]])
                anchors = bulk_profile[:, 0]
            else:
                bulk_profile = self._cell_profile(records[0].cell, kind="bulk")
                planes = _optical_profile(
                    records[0].cell, include_coherent_domains=False,
                    thickness=True, stacking=True)
                repeats = len(bulk_profile) // len(planes)
                bulk_widths = np.tile(planes[:, 3], repeats)
                anchors = bulk_profile[:, 0] + np.tile(
                    planes[:, 4] - planes[:, 0], repeats)
            bulk_shares = np.zeros(
                (assembly_count, len(bulk_profile), 2), dtype=np.float64
            )
            for extra, (slot, layer) in enumerate(bulk_slots):
                cell = _masked_layer_cell(records[0].cell, layer)
                partial = (
                    homogeneous_bulk_profile(cell).values[:1]
                    if bare_water
                    else self._cell_profile(records[0].cell, layer=layer, kind="bulk")
                )
                bulk_shares[slot] = partial[:, 1:] * bulk_widths[:, None]
                bulk_shares[slot_count + extra] = partial[:, 1:]
            bulk_profile = _plane_rows(anchors, bulk_profile, bulk_widths)
            component_values = [bulk_profile]
            component_shares = [bulk_shares]
            for component_index, component in enumerate(components):
                selected = [
                    (global_index, record)
                    for global_index, record in enumerate(records)
                    if record.component_index == component_index
                ]
                args = component, selected, layout, assembly_count, plane_intervals
                if component_keys is None:
                    values, tagged = self._tagged_component_profile(*args)
                else:
                    values, tagged = self._cached_component_profile(
                        component_keys[component_index], *args
                    )
                if len(values):
                    component_values.append(values)
                    component_shares.append(tagged)
            if not raw_structure and not uniform_bulk:
                repeat = float(records[0].cell.a[2])
                # optical_profile_asbulk emits complete unit cells, starting
                # with the surface cell. Preserve any basis planes outside its
                # first normal period as an explicit termination.
                first_cell = bulk_profile[:len(bulk_slots), 0]
                cap = bulk_profile[:, 0] >= first_cell.min() + repeat - 1.e-10 * repeat
                if np.any(cap):
                    component_values.append(bulk_profile[cap])
                    component_shares.append(bulk_shares[:, cap])
                    bulk_profile, bulk_shares = bulk_profile[~cap], bulk_shares[:, ~cap]
                component_values[0], component_shares[0], period = _periodic_bulk_rows(
                    bulk_profile,
                    bulk_shares,
                    repeat,
                    component_values[1:],
                    plane_intervals,
                )
            structural, shares = _combine_tagged(
                np.concatenate(component_values, axis=0),
                np.concatenate(component_shares, axis=1),
            )
            area, moment = structural[:, 3:].T
            structural = structural[:, :3].copy()
            structural[:, 0] += np.divide(
                moment, area, out=np.zeros_like(area), where=area > 0)
            order = np.argsort(structural[:, 0], kind="stable")
            structural, shares = structural[order], shares[:, order]
            dz = (
                top_layer_spacing(structural)
                if len(structural) > 1
                else self._crystal.uc_bulk.volume / self._crystal.uc_bulk.uc_area
            )
            if plane_intervals:
                # Bound both ends of every translated box, including in
                # truncated surface states. Preserve the substrate half-space.
                low = min(np.min(z - w / 2) for _, z, w, _ in plane_intervals)
                high = max(np.max(z + w / 2) for _, z, w, _ in plane_intervals)
                top = structural[-1, 0] + dz / 2
                if high > top + 1e-12:
                    # A zero-density finite slab preserves the original surface.
                    structural = np.vstack((structural, [top + dz / 2, 0., 0.]))
                    shares = np.pad(shares, ((0, 0), (0, 1), (0, 0)))
                    dz = max(dz, 2 * (high - structural[-1, 0]))
                if len(structural) > 1 and low < np.mean(structural[:2, 0]):
                    substrate = structural[0].copy()
                    substrate[0] = min(2 * low - substrate[0],
                                       2 * substrate[0] - structural[1, 0])
                    structural = np.vstack((substrate, structural))
                    shares = np.concatenate((shares[:, :1], shares), axis=1)
            vacuum = np.array(
                [[structural[-1, 0] + dz, 0.0, 0.0]], dtype=np.float64
            )
            structural = np.concatenate((structural, vacuum), axis=0)
            shares = np.concatenate(
                (shares, np.zeros((assembly_count, 1, 2), dtype=np.float64)),
                axis=1,
            )
            edges = profile_boundaries(structural)
            # Convert both integrated optical channels back to densities only
            # once strain, coalescing and replacement have fixed the widths.
            for extra, (slot, _) in enumerate(bulk_slots):
                shares[slot, 0] = shares[slot_count + extra, 0]
            shares = shares[:slot_count]
            shares[:, 1:-1] /= np.diff(edges)[None, :, None]
            if period:
                # The bottom ghost is the final medium of the period,
                # including its normalization on an unequal midpoint grid.
                shares[:, 0] = shares[:, np.argmin(abs(edges - edges[0] - period))]
            if plane_intervals:
                for slot, centers, widths, values in plane_intervals:
                    shares[slot, 1:-1] += _project_plane_intervals(
                        edges, centers, widths, values)
            structural[:, 1:] = shares.sum(axis=0)
            if raw_structure:
                return structural
            if any(record.role == "water" for record in records):
                from ._CTRwater_dwba import _with_water_reference
                water = next(record.cell for record in records
                             if record.role == "water")
                if period or water.optical_reference != "erf" or water.basis[2] == 0:
                    # Reuse exactly the dry solid reference. Molecular water
                    # must not restore every repeated solid-cell boundary.
                    structural, shares = _stratify_tagged(
                        structural, shares, _OPTICAL_DELTA_TOLERANCE,
                        _OPTICAL_BETA_TOLERANCE, period,
                    )
                stratified, shares = _with_water_reference(structural, shares, records)
                from ._CTRwater_continuous import _make_continuous
                stratified, shares = _make_continuous(stratified, shares, records)
            else:
                delta_tol, beta_tol = tolerances or (
                    _OPTICAL_DELTA_TOLERANCE, _OPTICAL_BETA_TOLERANCE)
                stratified, shares = _stratify_tagged(
                    structural, shares, delta_tol, beta_tol, period,
                )
        if not np.allclose(
            shares.sum(axis=0), stratified.values[:, 1:], rtol=2e-14, atol=1e-18
        ):
            raise RuntimeError(
                "DWBA record reference shares do not reconstruct the optical profile."
            )
        layer_shares = shares
        shares = _sum_layer_shares(layer_shares, layout, record_count)
        if stratified.continuous is not None:
            stratified = replace(stratified, continuous=replace(
                stratified.continuous, shares=_readonly_array(shares, np.float64),
            ))
        geometry_fingerprint = _hash_record_geometry(records)
        digest = hashlib.blake2b(digest_size=20)
        digest.update(geometry_fingerprint)
        digest.update(_hash_arrays(shares))
        digest.update(_hash_arrays(layer_shares))
        for record in records:
            digest.update(repr(_record_descriptor(record)).encode("utf-8"))
        model = _PreparedAtomicModel(
            descriptors=tuple(_record_descriptor(record) for record in records),
            reference_shares=_readonly_array(shares[:, ::-1], np.float64),
            geometry_fingerprint=geometry_fingerprint,
            decomposition_fingerprint=digest.digest(),
            layer_reference_shares=_readonly_array(layer_shares[:, ::-1], np.float64),
            layer_reference_layout=layout,
        )
        return records, model, stratified

    def _vlieg_angles(self):
        energy_eV = float(self._crystal.uc_bulk._E)
        ub = UBCalculator(self._crystal.uc_bulk, energy_eV * 1e-3)
        ub.setLambda(HC_KEV_ANGSTROM / (energy_eV * 1e-3) / self._ambient_index().real)
        ub.setU(self._orientation)
        return VliegAngles(ub)

    def _reference(self, profile):
        values = _readonly_array(profile.values, np.float64)
        boundaries = _readonly_array(profile.boundaries, np.float64)
        energy_eV = float(self._crystal.uc_bulk._E)
        energy_bytes = np.asarray([energy_eV], dtype=np.float64)
        slab_solver = profile.continuous is None or getattr(
            profile.continuous, "uses_slab_solver", False
        )
        rtol = _slab_rtol()
        simplification = np.asarray(
            [_OPTICAL_DELTA_TOLERANCE, _OPTICAL_BETA_TOLERANCE, rtol],
            dtype=np.float64,
        )
        fingerprint = _hash_arrays(values, boundaries, energy_bytes, simplification)
        if profile.periodic_layers:
            fingerprint += np.int64(profile.periodic_layers).tobytes()
        if profile.continuous is not None:
            fingerprint += profile.continuous.fingerprint
        cached = self._reference_cache.get(fingerprint)
        if cached is not None:
            self._cache_counters["reference_hits"] += 1
            self._reference_cache.move_to_end(fingerprint)
            return cached
        self._cache_counters["reference_misses"] += 1
        wavelength = HC_KEV_ANGSTROM / (energy_eV * 1e-3)
        n = np.ascontiguousarray((1.0 - values[:, 1] - 1j * values[:, 2])[::-1])
        if slab_solver:
            n = _effective_indices(n, rtol, getattr(profile.continuous, "widths", None))
        reference = PreparedOpticalReference(
            profile=StratifiedProfile(
                values, boundaries, periodic_layers=profile.periodic_layers
            ),
            n=_readonly_array(n, np.complex128),
            slab_skip_rtol=rtol,
            energy_eV=energy_eV,
            k0=2.0 * np.pi / wavelength,
            fingerprint=fingerprint,
            continuous=profile.continuous,
        )
        self._reference_cache[fingerprint] = reference
        while len(self._reference_cache) > _PREPARATION_CACHE_SIZE:
            self._reference_cache.popitem(last=False)
        return reference

    def _field_cache_key(self, reference, polarization, angle):
        return (
            reference.fingerprint,
            polarization,
            np.asarray(float(angle), dtype=np.float64).tobytes(),
        )

    @staticmethod
    def _slice_field(field, index):
        return LayeredElectricField(
            z_interfaces=field.z_interfaces,
            z_reference=field.z_reference,
            n=field.n,
            kz=_readonly_array(np.asarray(field.kz)[:, index]),
            A_plus=_readonly_array(np.asarray(field.A_plus)[:, index]),
            A_minus=_readonly_array(np.asarray(field.A_minus)[:, index]),
            r_S=complex(np.asarray(field.r_S)[index]),
            t_S=complex(np.asarray(field.t_S)[index]),
            polarization=field.polarization,
            angle_shape=(),
            periodic_layers=field.periodic_layers,
            bloch_multiplier=(
                field.bloch_multiplier[index] if field.periodic_layers else None
            ),
            _A_plus_over_kz=_readonly_array(
                np.asarray(field._A_plus_over_kz)[:, index]
            ),
            _A_minus_over_kz=_readonly_array(
                np.asarray(field._A_minus_over_kz)[:, index]
            ),
        )

    @staticmethod
    def _assemble_fields(fields, shape):
        first = fields[0]
        def stack(name):
            return _readonly_array(
                np.stack([np.asarray(getattr(field, name)) for field in fields], axis=1)
                .reshape((len(first.n),) + shape)
            )

        return LayeredElectricField(
            z_interfaces=first.z_interfaces,
            z_reference=first.z_reference,
            n=first.n,
            kz=stack("kz"),
            A_plus=stack("A_plus"),
            A_minus=stack("A_minus"),
            r_S=_readonly_array(
                np.asarray(
                    [field.r_S for field in fields], dtype=np.complex128
                ).reshape(shape)
            ),
            t_S=_readonly_array(
                np.asarray(
                    [field.t_S for field in fields], dtype=np.complex128
                ).reshape(shape)
            ),
            polarization=first.polarization,
            angle_shape=shape,
            periodic_layers=first.periodic_layers,
            bloch_multiplier=(
                _readonly_array([f.bloch_multiplier for f in fields]).reshape(shape)
                if first.periodic_layers
                else None
            ),
            _A_plus_over_kz=stack("_A_plus_over_kz"),
            _A_minus_over_kz=stack("_A_minus_over_kz"),
        )

    def _fields(self, reference, angles, polarization):
        flat = np.asarray(angles, dtype=np.float64).reshape(-1)
        if self._batch_depth and self._batch_reuse:
            block_key = (reference.fingerprint, polarization, _array_key(flat))
            if block_key in self._batch_field_blocks:
                self._cache_counters["field_block_hits"] += 1
                self._batch_field_blocks.move_to_end(block_key)
                return self._batch_field_blocks[block_key]
        _, first_index, inverse_sorted = np.unique(
            flat.view(np.uint64), return_index=True, return_inverse=True
        )
        order = np.argsort(first_index)
        if reference.continuous is not None:
            unique, inverse = np.unique(np.asarray(angles), return_inverse=True)
            key = (reference.fingerprint, polarization, _array_key(unique))
            if key not in self._field_cache:
                self._record_field_lookups(0, len(unique))
                with slab_skipping(reference.slab_skip_rtol):
                    self._field_cache[key] = reference.continuous.solve(
                        unique, polarization
                    )
                self._apply_field_limit()
            else:
                self._record_field_lookups(len(unique), 0)
                self._field_cache.move_to_end(key)
            return self._field_cache[key], _readonly_array(inverse, np.int64)
        unique_values = flat[first_index[order]]
        sorted_to_order = np.empty(order.size, dtype=np.int64)
        sorted_to_order[order] = np.arange(order.size, dtype=np.int64)
        point_index = sorted_to_order[inverse_sorted]
        missing_values = []
        missing_keys = []
        missing_indices = []
        # Keep request-owned references before LRU eviction. Dense requests
        # may exceed capacity, or their misses may evict earlier cache hits.
        fields = [None] * len(unique_values)
        for field_index, angle in enumerate(unique_values):
            key = self._field_cache_key(reference, polarization, angle)
            if key in self._field_cache:
                self._field_cache.move_to_end(key)
                fields[field_index] = self._field_cache[key]
            else:
                missing_keys.append(key)
                missing_values.append(float(angle))
                missing_indices.append(field_index)
        misses = len(missing_values)
        self._record_field_lookups(len(fields) - misses, misses)
        if missing_values:
            solved = solve_electric_field(
                reference.profile.values,
                reference.energy_eV,
                np.asarray(missing_values),
                polarization,
                boundaries=reference.profile.boundaries,
                slab_skip_rtol=reference.slab_skip_rtol,
                periodic_layers=reference.profile.periodic_layers,
            )
            if not np.array_equal(solved.n, reference.n):
                raise RuntimeError("The solved field does not use its frozen n0.")
            for index, key in enumerate(missing_keys):
                field = self._slice_field(solved, index)
                self._field_cache[key] = field
                fields[missing_indices[index]] = field
            self._apply_field_limit()
        # A cold solve already has every column in first-occurrence order.
        # Keep the independent LRU slices for overlapping angle grids, but
        # avoid stacking them back into a second copy of this dense block.
        block = solved if misses == len(fields) and misses else (
            self._assemble_fields(fields, (len(fields),))
        )
        result = (block, _readonly_array(point_index, np.int64))
        if self._batch_depth and self._batch_reuse:
            self._batch_field_blocks[block_key] = result
            while len(self._batch_field_blocks) > 4:
                self._batch_field_blocks.popitem(last=False)
        return result

    def _geometry_key(self, h, k, l, geometry_rtol, geometry_atol):  # noqa: E741
        return (
            _fingerprint(h, k, l, self._orientation),
            float(self._crystal.uc_bulk._E),
            self._geometry_revision,
            self._ambient_index(),
            float(geometry_rtol),
            float(geometry_atol),
            _fingerprint(
                self._crystal.uc_bulk.B_mat,
                self._crystal.uc_bulk.refHKLTransform,
            ),
        )

    def _rule_for_constant_rod(self, h, k):
        for rod, rule in self._rod_geometry.items():
            if h == rod[0] and k == rod[1]:
                return rule
        return self._default_geometry

    def _geometry_from_hkl(  # noqa: E741
        self, h, k, l, geometry_rtol, geometry_atol  # noqa: E741
    ):
        arrays = np.broadcast_arrays(
            np.asarray(h, dtype=np.float64),
            np.asarray(k, dtype=np.float64),
            np.asarray(l, dtype=np.float64),
        )
        if arrays[0].size == 0 or not all(
            np.all(np.isfinite(array)) for array in arrays
        ):
            raise ValueError("DWBA coordinates must be finite and nonempty.")
        key = self._geometry_key(*arrays, geometry_rtol, geometry_atol)
        cached = self._geometry_cache.get(key)
        if cached is not None:
            self._cache_counters["geometry_hits"] += 1
            self._geometry_cache.move_to_end(key)
            return cached
        self._cache_counters["geometry_misses"] += 1
        shape = arrays[0].shape
        scalar = arrays[0].ndim == 0
        hkl_reference = np.vstack([array.ravel() for array in arrays])
        hkl_bulk = self._crystal.uc_bulk.refHKLTransform @ hkl_reference
        specular = np.logical_and(
            np.isclose(hkl_reference[0], 0.0, rtol=0.0, atol=1e-14),
            np.isclose(hkl_reference[1], 0.0, rtol=0.0, atol=1e-14),
        )
        groups = []
        if np.any(specular):
            groups.append((specular, _GeometryRule("eq", 0.0, False)))
        nonspecular = ~specular
        if np.any(nonspecular):
            unique_rods = np.unique(
                hkl_reference[:2, nonspecular].T, axis=0
            )
            resolved_rules = {
                self._rule_for_constant_rod(float(h_value), float(k_value))
                for h_value, k_value in unique_rods
            }
            if None in resolved_rules:
                raise ValueError(
                    "No CTR geometry is configured for one or more "
                    "non-specular rods."
                )
            if len(resolved_rules) != 1:
                raise ValueError(
                    "Mixed hkl arrays requiring conflicting rod-specific "
                    "geometry rules must be split by rod."
                )
            groups.append((nonspecular, resolved_rules.pop()))
        angles = np.empty((hkl_reference.shape[1], 6), dtype=np.float64)
        calculator = self._vlieg_angles()
        for mask, rule in groups:
            with np.errstate(invalid="ignore"):
                solved = calculator.anglesZmode(
                    hkl_bulk[:, mask],
                    rule.angle,
                    fixed=rule.fixed,
                    chi=0.0,
                    phi=0.0,
                    mirrorx=rule.mirrorx,
                )
            angles[mask] = np.asarray(solved, dtype=np.float64).reshape(-1, 6)
        invalid = ~np.all(np.isfinite(angles), axis=1)
        if np.any(invalid):
            index = int(np.flatnonzero(invalid)[0])
            raise ValueError(
                "The configured CTR geometry has no solution for hkl="
                f"{_format_hkl(hkl_reference, index)}."
            )
        prepared = _PreparedGeometry(
            shape=shape,
            scalar=scalar,
            hkl_reference=_readonly_array(hkl_reference),
            alpha_i=_readonly_array(angles[:, 0]),
            alpha_f=_readonly_array(angles[:, 2]),
            vlieg_angles=_readonly_array(angles.reshape(shape + (6,))),
        )
        self._geometry_cache[key] = prepared
        while len(self._geometry_cache) > _PREPARATION_CACHE_SIZE:
            self._geometry_cache.popitem(last=False)
        return prepared

    def _prepare_explicit(
        self,
        geometry,
        reference,
        atomic_model,
        polarization_i,
        polarization_f,
        geometry_rtol,
        geometry_atol,
    ):
        if polarization_i not in {"s", "p"}:
            raise ValueError("polarization_i must be 's' or 'p'.")
        if polarization_f not in {"s", "p"}:
            raise ValueError("polarization_f must be 's' or 'p'.")
        hkl_reference = geometry.hkl_reference
        alpha_i = np.asarray(geometry.alpha_i).reshape(-1)
        alpha_f = np.asarray(geometry.alpha_f).reshape(-1)
        if np.any(alpha_i <= 0.0) or np.any(alpha_i > 0.5 * np.pi):
            raise ValueError("alpha_i must lie in (0, pi/2] radians.")
        if np.any(alpha_f <= 0.0) or np.any(alpha_f > 0.5 * np.pi):
            raise ValueError("alpha_f must lie in (0, pi/2] radians.")
        hkl_bulk = self._crystal.uc_bulk.refHKLTransform @ hkl_reference
        Q_cartesian = self._orientation @ self._crystal.uc_bulk.B_mat @ hkl_bulk
        Q_parallel = np.ascontiguousarray(Q_cartesian[:2].T)
        k0 = reference.k0 * reference.n[0].real
        expected_Qz = k0 * (np.sin(alpha_i) + np.sin(alpha_f))
        if not np.allclose(
            Q_cartesian[2], expected_Qz, rtol=geometry_rtol, atol=geometry_atol
        ):
            maximum_error = float(np.max(np.abs(Q_cartesian[2] - expected_Qz)))
            raise ValueError(
                "The transformed hkl and glancing angles violate the Ewald "
                f"normal geometry (maximum |delta Qz|={maximum_error:.6g} "
                "Angstrom^-1)."
            )
        incident_parallel = k0 * np.cos(alpha_i)
        exit_parallel = k0 * np.cos(alpha_f)
        Q_parallel_squared = np.sum(Q_parallel**2, axis=1)
        denominator = 2.0 * incident_parallel * exit_parallel
        cos_azimuth = np.ones_like(denominator)
        regular = denominator > np.finfo(np.float64).eps * k0**2
        cos_azimuth[regular] = (
            incident_parallel[regular] ** 2
            + exit_parallel[regular] ** 2
            - Q_parallel_squared[regular]
        ) / denominator[regular]
        geometry_scale = np.maximum(
            np.maximum(incident_parallel, exit_parallel),
            np.sqrt(Q_parallel_squared),
        )
        tolerance = geometry_rtol + np.divide(
            geometry_atol,
            geometry_scale,
            out=np.full_like(geometry_scale, geometry_atol),
            where=geometry_scale > 0.0,
        )
        if np.any(np.abs(cos_azimuth[regular]) > 1.0 + tolerance[regular]):
            raise ValueError(
                "The in-plane scattering vector has no physical azimuth for "
                "the supplied angles."
            )
        singular = ~regular
        singular_error = np.abs(
            Q_parallel_squared - (incident_parallel - exit_parallel) ** 2
        )
        singular_tolerance = (geometry_atol + geometry_rtol * geometry_scale) ** 2
        if np.any(singular & (singular_error > singular_tolerance)):
            raise ValueError("The normal-incidence in-plane geometry is invalid.")
        cos_azimuth = np.clip(cos_azimuth, -1.0, 1.0)
        sin_azimuth = np.sqrt(np.maximum(0.0, 1.0 - cos_azimuth**2))
        if _dwba_fields.get() is not None:
            self._apply_field_limit()
        field_i, field_i_index = self._fields(
            reference, alpha_i, polarization_i
        )
        field_f, field_f_index = self._fields(
            reference, alpha_f, polarization_f
        )
        if isinstance(field_i, LayeredElectricField):
            if field_i.n is not reference.n and not np.array_equal(
                field_i.n, reference.n
            ):
                raise RuntimeError("The incident field does not share the frozen n0.")
            if field_f.n is not reference.n and not np.array_equal(
                field_f.n, reference.n
            ):
                raise RuntimeError("The exit field does not share the frozen n0.")
            if not reference.profile.periodic_layers and (
                np.any(np.asarray(field_i.A_minus)[-1] != 0.0)
                or np.any(np.asarray(field_f.A_minus)[-1] != 0.0)
            ):
                raise RuntimeError(
                    "The terminal substrate must satisfy A_i_minus=A_f_minus=0."
                )
        specular_tolerance = 64.0 * np.finfo(np.float64).eps * max(k0, 1.0)
        is_specular = np.linalg.norm(Q_parallel, axis=1) <= specular_tolerance
        return PreparedCTR(
            shape=geometry.shape,
            scalar=geometry.scalar,
            hkl=_readonly_array(hkl_reference.reshape((3,) + geometry.shape)),
            vlieg_angles=geometry.vlieg_angles,
            Q_parallel=_readonly_array(Q_parallel),
            is_specular=_readonly_array(is_specular, np.int64),
            alpha_i=_readonly_array(alpha_i),
            alpha_f=_readonly_array(alpha_f),
            cos_azimuth=_readonly_array(cos_azimuth),
            sin_azimuth=_readonly_array(sin_azimuth),
            polarization_i=polarization_i,
            polarization_f=polarization_f,
            reference=reference,
            field_i=field_i,
            field_f=field_f,
            field_i_index=field_i_index,
            field_f_index=field_f_index,
            crystal_identity=id(self._crystal),
            bulk_identity=id(self._crystal.uc_bulk),
            energy_eV=reference.energy_eV,
            B_mat=_readonly_array(self._crystal.uc_bulk.B_mat, np.float64),
            R_mat=_readonly_array(self._crystal.uc_bulk.R_mat, np.float64),
            R_mat_inv=_readonly_array(self._crystal.uc_bulk.R_mat_inv, np.float64),
            ref_hkl_transform=_readonly_array(
                self._crystal.uc_bulk.refHKLTransform, np.float64
            ),
            orientation=self._orientation,
            reference_area=float(self._crystal.reference_area),
            _atomic_model=atomic_model,
        )

    def _prepared_key(
        self,
        geometry,
        reference,
        atomic_model,
        polarization_i,
        polarization_f,
        geometry_rtol,
        geometry_atol,
    ):
        return (
            _fingerprint(
                geometry.hkl_reference,
                geometry.alpha_i,
                geometry.alpha_f,
            ),
            _fingerprint(
                self._crystal.uc_bulk.B_mat,
                self._crystal.uc_bulk.R_mat,
                self._crystal.uc_bulk.R_mat_inv,
                self._crystal.uc_bulk.refHKLTransform,
                self._orientation,
                np.asarray([self._crystal.reference_area]),
            ),
            reference.fingerprint,
            atomic_model.decomposition_fingerprint,
            polarization_i,
            polarization_f,
            float(geometry_rtol),
            float(geometry_atol),
            self._geometry_revision,
        )

    def _fit_evaluator(self):
        """Bind validated optics before native stacking updates derived arrays."""
        if self._batch_evaluator is None:
            self._batch_evaluator = self.profile._evaluator()
        return self._batch_evaluator

    def _prepare_geometry(
        self,
        geometry,
        *,
        polarization_i,
        polarization_f,
        geometry_rtol,
        geometry_atol,
        cache,
        domain_id=None,
        cache_domains=True,
        trace=None,
    ):
        if domain_id is not None or self._crystal._has_inc_domains():
            from ._CTRdomains import DomainEvent, _walk_sources

            states = []
            fields, references = OrderedDict(), OrderedDict()
            if self._batch_depth and cache_domains and domain_id is None:
                self._domain_optics()
            for selection, _ in self._crystal._domain_plan().select(domain_id):
                if self._batch_depth and cache_domains:
                    state, signature, _ = self._batch_domain(selection)
                else:
                    state = self._crystal._materialize_inc(selection).dwba
                    state.clear_cache()
                    if cache_domains:
                        state._reference_cache, state._field_cache = references, fields
                misses = state._cache_counters["field_misses"]
                frozen = state._prepare_geometry(
                    geometry,
                    polarization_i=polarization_i,
                    polarization_f=polarization_f,
                    geometry_rtol=geometry_rtol,
                    geometry_atol=geometry_atol,
                    cache=False,
                )
                if not (self._batch_depth and cache_domains):
                    signature = _hash_record_geometry(
                        state._live_records(), include_identity=False
                    )
                states.append((selection, frozen, signature))
                if trace is not None:
                    reused = state._cache_counters["field_misses"] == misses
                    action = (
                        ("reuse" if reused else "compute")
                        if cache_domains
                        else "complete"
                    )
                    trace(
                        DomainEvent(
                            selection,
                            "optical_fields",
                            action,
                            "fixed laboratory beams and optical reference",
                        )
                    )
            return PreparedDomainCTR(
                id(self._crystal),
                tuple((path, id(obj)) for path, obj in _walk_sources(self._crystal)),
                domain_id,
                tuple(states),
            )
        selection = getattr(self, "_profile_selection", None)
        optical = None
        if (selection is None and self._batch_depth
                and self._crystal._uses_fitted_optical_stack()
                and self.profile._single_dry_fit()):
            optical = self._fit_evaluator()
        records, atomic_model, profile = self._atomic_model_snapshot()
        if (selection is not None or self._crystal._uses_optical_profile()
                or self._crystal._has_terrace_water()):
            from ._CTRoptical_dwba import _owned_profile_reference

            if selection is not None:
                optical, group, grid, states = selection
            elif self._crystal._uses_fitted_optical_stack():
                if optical is None:
                    optical = self.profile._evaluator()
                ((group, grid, states),) = optical._rendered_groups()
            else:
                grid = self.profile._native_reference((records, atomic_model, profile))
            if polarization_i == polarization_f == "s":
                grid = grid._for_polarization("s")
            atomic_model, profile = _owned_profile_reference(
                atomic_model, profile, grid
            )
        reference = self._reference(profile)
        if cache:
            key = self._prepared_key(
                geometry,
                reference,
                atomic_model,
                polarization_i,
                polarization_f,
                geometry_rtol,
                geometry_atol,
            )
            if optical is not None:
                # Equal optical densities can hide different molecular masks
                # or retained water onset/roughness data.
                key += (optical.snapshot.source_fingerprint, optical._render_key)
        if cache and key in self._prepared_cache:
            cached = self._prepared_cache[key]
            if (
                cached.crystal_identity == id(self._crystal)
                and cached.bulk_identity == id(self._crystal.uc_bulk)
            ):
                if _dwba_fields.get() is not None:
                    self._apply_field_limit()
                self._cache_counters["prepared_hits"] += 1
                self._prepared_cache.move_to_end(key)
                return cached
            # Deepcopy preserves the integer identity tokens stored in a
            # prepared handle. Discard only that copied owner-bound entry;
            # immutable value caches remain reusable by the copied state.
            del self._prepared_cache[key]
        self._cache_counters["prepared_misses"] += 1
        prepared = self._prepare_explicit(
            geometry,
            reference,
            atomic_model,
            polarization_i,
            polarization_f,
            geometry_rtol,
            geometry_atol,
        )
        if (
            optical is not None or self._crystal._uses_optical_profile()
        ) and getattr(reference.continuous, "water_index", None) is not None:
            from ._CTRoptical_dwba import _frozen_water_edit, _profile_water_key

            if optical is not None and states:
                prepared = _frozen_water_edit(prepared, self, optical, group, states)
            prepared = replace(
                prepared,
                _has_profile_edits=optical is not None and bool(optical.modifiers),
                _profile_water_key=_profile_water_key(
                    records[reference.continuous.water_index]
                ),
            )
        if cache:
            self._prepared_cache[key] = prepared
            while len(self._prepared_cache) > _PREPARATION_CACHE_SIZE:
                self._prepared_cache.popitem(last=False)
        return prepared

    def prepare(
        self,
        h,
        k,
        l,  # noqa: E741
        *,
        polarization_i="s",
        polarization_f="s",
        geometry_rtol=1e-7,
        geometry_atol=1e-8,
        cache=True,
        domain_id=None,
        cache_domains=True,
        trace=None,
    ):
        """Prepare and optionally cache DWBA state resolved from hkl.

        The configured CTR geometry supplies the glancing angles. Inputs
        broadcast, and ``h``, ``k``, and ``l`` are reference-cell r.l.u.

        :param h: Reference in-plane index in r.l.u.
        :param k: Reference in-plane index in r.l.u.
        :param l: Reference out-of-plane index in r.l.u.
        :param str polarization_i: Incident ``"s"`` or ``"p"`` polarization.
        :param str polarization_f: Reciprocal-exit polarization.
        :param bool cache: Reuse and retain the exact preparation when true.
        :returns: Immutable geometry, optical reference, and field snapshot.
        :rtype: PreparedCTR
        """
        self._require_available()
        geometry = self._geometry_from_hkl(
            h, k, l, geometry_rtol, geometry_atol
        )
        return self._prepare_geometry(
            geometry,
            polarization_i=polarization_i,
            polarization_f=polarization_f,
            geometry_rtol=geometry_rtol,
            geometry_atol=geometry_atol,
            cache=bool(cache),
            domain_id=domain_id,
            cache_domains=cache_domains,
            trace=trace,
        )

    def _l_from_glancing(self, h, k, alpha_i, alpha_f):
        arrays = np.broadcast_arrays(
            np.asarray(h, dtype=np.float64),
            np.asarray(k, dtype=np.float64),
            np.asarray(alpha_i, dtype=np.float64),
            np.asarray(alpha_f, dtype=np.float64),
        )
        if arrays[0].size == 0 or not all(
            np.all(np.isfinite(array)) for array in arrays
        ):
            raise ValueError("Coordinates and glancing angles must be finite.")
        transform = (
            self._orientation
            @ self._crystal.uc_bulk.B_mat
            @ self._crystal.uc_bulk.refHKLTransform
        )
        normal = np.asarray(transform[2], dtype=np.float64)
        if abs(normal[2]) <= np.finfo(np.float64).eps * np.linalg.norm(normal):
            raise ValueError(
                "The reference out-of-plane axis has no surface-normal component."
            )
        energy_eV = float(self._crystal.uc_bulk._E)
        k0 = 2.0 * np.pi / (HC_KEV_ANGSTROM / (energy_eV * 1e-3))
        h_array, k_array, ai, af = arrays
        Qz = k0 * self._ambient_index().real * (np.sin(ai) + np.sin(af))
        return (Qz - normal[0] * h_array - normal[1] * k_array) / normal[2]

    def prepare_from_glancing(
        self,
        h,
        k,
        alpha_i,
        alpha_f,
        *,
        polarization_i="s",
        polarization_f="s",
        geometry_rtol=1e-7,
        geometry_atol=1e-8,
        cache=True,
        domain_id=None,
        cache_domains=True,
        trace=None,
    ):
        """Prepare from h, k and measured incident and exit glancing angles.

        The out-of-plane index is derived from the Ewald normal condition.
        All angles are radians; coordinates and angles broadcast together.

        :param h: Reference in-plane index in r.l.u.
        :param k: Reference in-plane index in r.l.u.
        :param alpha_i: Incident glancing angle in radians.
        :param alpha_f: Exit glancing angle in radians.
        :returns: Immutable preparation whose ``hkl[2]`` contains derived l.
        :rtype: PreparedCTR
        """
        l_value = self._l_from_glancing(h, k, alpha_i, alpha_f)
        arrays = np.broadcast_arrays(
            np.asarray(h, dtype=np.float64),
            np.asarray(k, dtype=np.float64),
            np.asarray(l_value, dtype=np.float64),
            np.asarray(alpha_i, dtype=np.float64),
            np.asarray(alpha_f, dtype=np.float64),
        )
        geometry = _PreparedGeometry(
            shape=arrays[0].shape,
            scalar=arrays[0].ndim == 0,
            hkl_reference=_readonly_array(
                np.vstack([array.ravel() for array in arrays[:3]])
            ),
            alpha_i=_readonly_array(arrays[3].ravel()),
            alpha_f=_readonly_array(arrays[4].ravel()),
            vlieg_angles=None,
        )
        return self._prepare_geometry(
            geometry,
            polarization_i=polarization_i,
            polarization_f=polarization_f,
            geometry_rtol=geometry_rtol,
            geometry_atol=geometry_atol,
            cache=bool(cache),
            domain_id=domain_id,
            cache_domains=cache_domains,
            trace=trace,
        )

    def prepare_from_vlieg(
        self,
        alpha,
        delta,
        gamma,
        omega,
        chi,
        phi,
        *,
        polarization_i="s",
        polarization_f="s",
        geometry_rtol=1e-7,
        geometry_atol=1e-8,
        cache=True,
        angles_in_ambient=False,
        domain_id=None,
        cache_domains=True,
        trace=None,
    ):
        """Prepare from measured six-circle Vlieg angles.

        All six angles are radians and broadcast together. The configured
        orientation converts them to reference-cell hkl. Only zero chi and phi
        (within 1e-12 rad of zero) are supported: alpha and gamma are used as
        glancing angles relative to the configured surface normal. Nonzero
        inner sample circles rotate that normal and require a frame conversion
        not implemented by this entry point.

        :param alpha: Vlieg incidence circle in radians.
        :param delta: Vlieg detector delta circle in radians.
        :param gamma: Vlieg exit circle in radians.
        :param omega: Vlieg sample omega circle in radians.
        :param chi: Vlieg sample chi circle in radians.
        :param phi: Vlieg sample phi circle in radians.
        :param bool angles_in_ambient: Explicitly interpret all supplied angles
            in the local incident medium. Required for wet six-circle geometry;
            no external entrance-interface correction is inferred.
        :raises ValueError: If chi or phi is nonzero or angles are invalid.
        :returns: Immutable measured-geometry preparation.
        :rtype: PreparedCTR
        """
        geometry = self._fit_vlieg_geometry(
            alpha, delta, gamma, omega, chi, phi,
            angles_in_ambient=angles_in_ambient, cache=cache and cache_domains,
        )
        return self._prepare_geometry(
            geometry,
            polarization_i=polarization_i,
            polarization_f=polarization_f,
            geometry_rtol=geometry_rtol,
            geometry_atol=geometry_atol,
            cache=bool(cache),
            domain_id=domain_id,
            cache_domains=cache_domains,
            trace=trace,
        )

    def _fit_vlieg_geometry(self, *angles, angles_in_ambient, cache=True):
        """Share immutable conversions between HKL validation and preparation."""
        work = _dwba_work.get()
        key = None
        if (work is not None and cache
                and isinstance(angles_in_ambient, (bool, np.bool_))
                and not self._water_components(place=False)):
            # Vlieg circles are radians. The UB conversion uses the bulk
            # reciprocal lattice, reference transform and ambient wavelength.
            bulk = self._crystal.uc_bulk
            angles = tuple(np.asarray(a, dtype=np.float64) for a in angles)
            key = ("vlieg_geometry", _fingerprint(*angles),
                   _fingerprint(self._orientation, bulk.B_mat, bulk.refHKLTransform),
                   float(bulk._E), self._ambient_index(), angles_in_ambient)
        geometry = work.get(key) if key is not None else None
        if geometry is None:
            geometry = self._geometry_from_vlieg(
                *angles, angles_in_ambient=angles_in_ambient
            )
            if key is not None:
                work.put(key, geometry, sum(
                    a.nbytes for a in (geometry.hkl_reference, geometry.alpha_i,
                                       geometry.alpha_f, geometry.vlieg_angles)
                ))
        return geometry

    def _geometry_from_vlieg(
        self, alpha, delta, gamma, omega, chi, phi, *, angles_in_ambient=False
    ):
        if not isinstance(angles_in_ambient, (bool, np.bool_)):
            raise TypeError("angles_in_ambient must be boolean.")
        if self._water_components(place=False) and not angles_in_ambient:
            raise ValueError(
                "External Vlieg angles require cell refraction geometry; "
                "use prepare_from_glancing with angles in water."
            )
        arrays = np.broadcast_arrays(
            *[
                np.asarray(value, dtype=np.float64)
                for value in (alpha, delta, gamma, omega, chi, phi)
            ]
        )
        if arrays[0].size == 0 or not all(
            np.all(np.isfinite(array)) for array in arrays
        ):
            raise ValueError("Vlieg angles must be finite and nonempty.")
        if any(np.any(np.abs(array) > 1e-12) for array in arrays[4:]):
            raise ValueError(
                "DWBA Vlieg geometry requires chi=phi=0 (within 1e-12 rad); "
                "nonzero inner sample circles rotate the configured surface "
                "normal and are not supported."
            )
        shape = arrays[0].shape
        bulk_hkl = np.vstack(
            self._vlieg_angles().anglesToHkl(
                *[array.ravel() for array in arrays]
            )
        )
        hkl_reference = np.linalg.solve(
            self._crystal.uc_bulk.refHKLTransform, bulk_hkl
        )
        vlieg = np.stack(arrays, axis=-1)
        return _PreparedGeometry(
            shape=shape,
            scalar=arrays[0].ndim == 0,
            hkl_reference=_readonly_array(hkl_reference),
            alpha_i=_readonly_array(arrays[0].ravel()),
            alpha_f=_readonly_array(arrays[2].ravel()),
            vlieg_angles=_readonly_array(vlieg),
        )
    def _position_transform(self, prepared, cell, outer_matrix):
        reference_q = (
            prepared.orientation
            @ prepared.B_mat
            @ prepared.ref_hkl_transform
        )
        return self._position_transform_from_reference(
            reference_q, cell, outer_matrix
        )

    def _live_position_transform(self, cell, outer_matrix):
        bulk = self._crystal.uc_bulk
        reference_q = (
            self._orientation @ bulk.B_mat @ bulk.refHKLTransform
        )
        return self._position_transform_from_reference(
            reference_q, cell, outer_matrix
        )

    def _position_transform_from_reference(
        self, reference_q, cell, outer_matrix
    ):
        outer_matrix = np.asarray(outer_matrix, dtype=np.float64)
        if outer_matrix.shape != (3, 3) or not np.all(np.isfinite(outer_matrix)):
            raise ValueError("Crystal domain matrices must be finite 3-by-3 arrays.")
        q_transform = (
            cell.B_mat
            @ cell.refHKLTransform
            @ outer_matrix
            @ np.linalg.inv(reference_q)
        )
        position_transform = q_transform.T
        if not np.all(np.isfinite(position_transform)):
            raise ValueError("DWBA record coordinate transforms must be finite.")
        self._validate_planar_transform(position_transform)
        return position_transform

    @staticmethod
    def _validate_planar_transform(position_transform):
        """Validate one physical Cartesian transform for layered optics."""
        position_transform = np.asarray(position_transform, dtype=np.float64)
        tolerance = 2e-10 * max(1.0, np.linalg.norm(position_transform))
        if (
            np.any(np.abs(position_transform[2, :2]) > tolerance)
            or position_transform[2, 2] <= tolerance
        ):
            raise NotImplementedError(
                "DWBA crystal domains must preserve the planar surface normal."
            )
        lateral = position_transform[:2, :2]
        projected_jacobian = abs(np.linalg.det(lateral))
        if not np.isclose(projected_jacobian, 1.0, rtol=2e-10, atol=2e-12):
            raise NotImplementedError(
                "DWBA does not yet support transformed lateral-area Jacobians."
            )
        if not np.allclose(
            lateral.T @ lateral,
            np.identity(2),
            rtol=2e-10,
            atol=2e-12,
        ):
            raise NotImplementedError(
                "DWBA does not yet support in-plane strain transforms."
            )

    @staticmethod
    def _packing_key(prepared):
        return _fingerprint(
            prepared.orientation,
            prepared.B_mat,
            prepared.ref_hkl_transform,
            np.asarray([prepared.reference_area], dtype=np.float64),
        )

    def _pack_atomic_records(self, prepared, records):
        key = self._packing_key(prepared) if self._batch_depth else None
        if self._batch_depth and key in self._batch_packings:
            return self._batch_packings[key]

        self._cache_counters["packing_builds"] += 1
        atom_basis = []
        atom_records = []
        atom_layers = []
        form_factors = []
        finite_positions = []
        finite_atom_index = []
        finite_record_index = []
        finite_weight = []
        bulk_positions = []
        bulk_atom_index = []
        bulk_weight = []
        bulk_repeat_coordinate = []
        bulk_repeat = None

        for global_record_index, record in enumerate(records):
            cell = record.cell
            if isinstance(cell, WaterModel):
                continue
            basis, factors, _ = cell.build_selected_basis()
            if cell._special_formfactors_present:
                raise NotImplementedError(
                    "DWBA does not support Python special form-factor callbacks."
                )
            basis = np.asarray(basis, dtype=np.float64)
            factors = np.asarray(factors, dtype=np.float64)
            labels = cell._selected_crystallinity_labels()
            if getattr(cell, '_sublattice_optical_geometry', False):
                keep = basis[:, 6] != 0.
                basis, factors, labels = basis[keep], factors[keep], labels[keep]
            atom_offset = sum(len(value) for value in atom_basis)
            atom_basis.append(basis)
            atom_records.append(
                np.full(len(basis), global_record_index, dtype=np.int64)
            )
            atom_layers.append(labels)
            form_factors.append(factors)
            atom_indices = np.arange(len(basis), dtype=np.int64) + atom_offset
            domain_matrices, domain_occupancies = _coherent_domain_arrays(
                cell.coherentDomainMatrix,
                cell.coherentDomainOccupancy,
            )
            if len(domain_matrices) != len(domain_occupancies):
                raise ValueError(
                    f"UnitCell {cell.name!r} has inconsistent coherent domains."
                )
            if not np.all(np.isfinite(domain_matrices)) or not np.all(
                np.isfinite(domain_occupancies)
            ):
                raise ValueError("DWBA coherent-domain values must be finite.")
            for outer_matrix, outer_occupancy in record.outer_domains:
                if not np.isfinite(outer_occupancy):
                    raise ValueError("DWBA crystal-domain occupancies must be finite.")
                position_transform = self._position_transform(
                    prepared, cell, outer_matrix
                )
                if record.component_index == -1:
                    repeat = position_transform @ cell.repeat_cartesian
                    if bulk_repeat is None:
                        bulk_repeat = repeat
                    elif not np.allclose(bulk_repeat, repeat, rtol=2e-12, atol=2e-13):
                        raise ValueError(
                            "All bulk domains must use one physical repeat vector."
                        )
                # Terrace copies often differ only by a translation. The
                # Cartesian linear map and its planarity are then identical
                # within this cell and outer pose. Keep each fractional shift.
                previous = None
                for matrix, occupancy in zip(domain_matrices, domain_occupancies):
                    linear = matrix[:, :3]
                    key_linear = linear.tobytes()
                    if key_linear != previous:
                        effective = cell.R_mat_inv @ linear @ cell.R_mat
                        self._validate_planar_transform(position_transform @ linear)
                        previous = key_linear
                    fractional = basis[:, 1:4] @ effective.T + matrix[:, 3]
                    cell_cartesian = fractional @ cell.R_mat.T
                    positions = cell_cartesian @ position_transform.T + record.shift_A
                    scale = (
                        prepared.reference_area
                        / cell.uc_area
                        * record.component_weight
                        * float(outer_occupancy)
                        * float(occupancy)
                    )
                    if record.component_index == -1:
                        bulk_positions.append(positions)
                        bulk_atom_index.append(atom_indices)
                        bulk_weight.append(np.full(len(basis), scale))
                        bulk_repeat_coordinate.append(fractional[:, 2])
                    else:
                        finite_positions.append(positions)
                        finite_atom_index.append(atom_indices)
                        finite_record_index.append(
                            np.full(len(basis), global_record_index, dtype=np.int64)
                        )
                        finite_weight.append(np.full(len(basis), scale))

        def concatenate(values, shape, dtype):
            if not values:
                return np.empty(shape, dtype=dtype)
            return np.ascontiguousarray(np.concatenate(values, axis=0), dtype=dtype)

        if bulk_repeat is None:
            raise ValueError("The DWBA bulk must contain at least one domain.")
        packed = {
            "atom_basis": concatenate(atom_basis, (0, 8), np.float64),
            "atom_records": concatenate(atom_records, (0,), np.int64),
            "atom_layers": concatenate(atom_layers, (0,), np.float64),
            "form_factors": concatenate(form_factors, (0, 13), np.float64),
            "finite_positions": concatenate(
                finite_positions, (0, 3), np.float64
            ),
            "finite_atom_index": concatenate(
                finite_atom_index, (0,), np.int64
            ),
            "finite_record_index": concatenate(
                finite_record_index, (0,), np.int64
            ),
            "finite_weight": concatenate(finite_weight, (0,), np.float64),
            "bulk_positions": concatenate(bulk_positions, (0, 3), np.float64),
            "bulk_atom_index": concatenate(bulk_atom_index, (0,), np.int64),
            "bulk_weight": concatenate(bulk_weight, (0,), np.float64),
            "bulk_repeat_coordinate": concatenate(
                bulk_repeat_coordinate, (0,), np.float64
            ),
            "bulk_repeat": np.ascontiguousarray(bulk_repeat, dtype=np.float64),
        }
        if self._batch_depth:
            self._batch_packings[key] = packed
        return packed

    def _validate_prepared(self, prepared):
        if not isinstance(prepared, PreparedCTR):
            raise TypeError("prepared must be a PreparedCTR instance.")
        if prepared.crystal_identity != id(self._crystal):
            raise ValueError("The prepared CTR belongs to another crystal.")
        if prepared.bulk_identity != id(self._crystal.uc_bulk):
            raise ValueError("The prepared CTR belongs to another bulk cell.")
        frozen_values = (
            ("energy", prepared.energy_eV, getattr(self._crystal.uc_bulk, "_E", None)),
            ("B_mat", prepared.B_mat, self._crystal.uc_bulk.B_mat),
            ("R_mat", prepared.R_mat, self._crystal.uc_bulk.R_mat),
            ("R_mat_inv", prepared.R_mat_inv, self._crystal.uc_bulk.R_mat_inv),
            (
                "refHKLTransform",
                prepared.ref_hkl_transform,
                self._crystal.uc_bulk.refHKLTransform,
            ),
            ("orientation", prepared.orientation, self._orientation),
            ("reference_area", prepared.reference_area, self._crystal.reference_area),
        )
        for name, frozen, current in frozen_values:
            if current is None or not np.array_equal(frozen, current):
                raise ValueError(
                    f"The crystal {name} changed; prepare the CTR again."
                )
        if self._batch_depth:
            records, model, _ = self._atomic_model_snapshot()
            frozen = prepared._atomic_model
            if (self._crystal._has_height_boundary()
                    and getattr(self, "_profile_selection", None) is not None
                    and model.descriptors == frozen.descriptors
                    and model.geometry_fingerprint == frozen.geometry_fingerprint):
                return records
        else:
            records = self._live_records()
        if tuple(_record_descriptor(record) for record in records) != (
            prepared._atomic_model.descriptors
        ) or _hash_record_geometry(records) != (
            prepared._atomic_model.geometry_fingerprint
        ):
            raise ValueError(
                "The crystal's generated DWBA record geometry changed; "
                "prepare the CTR again."
            )
        return records

    def _evaluate_raw(self, prepared, records, packed, bulk_mode, bulk_attenuation):
        media = len(prepared.reference.n)

        def field_array(value):
            return np.ascontiguousarray(np.asarray(value).reshape(media, -1))

        if not isinstance(prepared.field_i, LayeredElectricField):
            from ._CTRwater_continuous import _evaluate_continuous
            if bulk_mode != "semi_infinite":
                raise ValueError(
                    "Continuous water references require semi_infinite bulk mode."
                )
            atomic, reference = _evaluate_continuous(
                prepared, records, packed, bulk_attenuation,
                integral_cache=self._continuous_integral_cache,
            )
        else:
            if self._batch_depth and self._batch_reuse and self._batch_native is None:
                self._batch_native = _CTRcalc_cpp._DWBAFiniteCache()
            options = {}
            if prepared.field_i.periodic_layers:
                options.update(
                    periodic_layers=prepared.field_i.periodic_layers,
                    bloch_i=np.ravel(prepared.field_i.bloch_multiplier),
                    bloch_f=np.ravel(prepared.field_f.bloch_multiplier),
                )
            if (factors := _dwba_factors.get()) is not None:
                options["factor_cache"] = factors
            atomic, reference = _CTRcalc_cpp.unitcell_F_DWBA_records(
                prepared.Q_parallel,
                prepared.is_specular,
                prepared.reference.n,
                prepared.field_i_index,
                prepared.field_f_index,
                field_array(prepared.field_i.kz),
                field_array(prepared.field_i.A_plus),
                field_array(prepared.field_i.A_minus),
                field_array(prepared.field_i._A_plus_over_kz),
                field_array(prepared.field_i._A_minus_over_kz),
                field_array(prepared.field_f.kz),
                field_array(prepared.field_f.A_plus),
                field_array(prepared.field_f.A_minus),
                field_array(prepared.field_f._A_plus_over_kz),
                field_array(prepared.field_f._A_minus_over_kz),
                prepared.field_i.z_reference,
                prepared.field_f.z_reference,
                prepared.field_i.z_interfaces,
                prepared.alpha_i,
                prepared.alpha_f,
                prepared.cos_azimuth,
                prepared.sin_azimuth,
                prepared.k0,
                prepared.polarization_i,
                prepared.polarization_f,
                prepared._atomic_model.reference_shares,
                prepared.reference_area,
                bulk_mode == "semi_infinite",
                float(bulk_attenuation),
                packed["atom_basis"],
                packed["form_factors"],
                packed["finite_positions"],
                packed["finite_atom_index"],
                packed["finite_record_index"],
                packed["finite_weight"],
                packed["bulk_positions"],
                packed["bulk_atom_index"],
                packed["bulk_weight"],
                packed["bulk_repeat_coordinate"],
                packed["bulk_repeat"],
                self._batch_native if self._batch_depth and self._batch_reuse else None,
                **options,
            )
        return atomic, reference

    def evaluate_prepared(
        self,
        prepared,
        *,
        bulk_mode="semi_infinite",
        bulk_attenuation=0.0,
        cache_domains=True,
        trace=None,
    ):
        """Evaluate current atomic parameters on a frozen DWBA preparation.

        No wavefield calculation occurs. ``bulk_attenuation`` is an optional
        empirical exponent per bulk repeat and defaults to zero because
        physical absorption is already present in the complex wavevectors.

        :param PreparedCTR prepared: Retained preparation from this crystal.
        :param str bulk_mode: ``"unit_cell"`` or ``"semi_infinite"``.
        :param float bulk_attenuation: Non-negative exponent per bulk repeat.
        :returns: Coherent contrast and normalized observable amplitudes.
        :rtype: DWBAResult
        """
        self._require_available()
        if (
            isinstance(prepared, PreparedCTR)
            and prepared._domain_preparation is not None
        ):
            prepared = prepared._domain_preparation
        if isinstance(prepared, PreparedDomainCTR):
            return self._evaluate_prepared_domains(
                prepared, bulk_mode, bulk_attenuation, cache_domains, trace
            )
        if self._crystal._has_inc_domains():
            raise ValueError(
                "Crystal domain assignments changed; prepare the CTR again."
            )
        if bulk_mode not in {"unit_cell", "semi_infinite"}:
            raise ValueError("bulk_mode must be 'unit_cell' or 'semi_infinite'.")
        if not np.isfinite(bulk_attenuation) or bulk_attenuation < 0.0:
            raise ValueError("bulk_attenuation must be finite and non-negative.")
        records = self._validate_prepared(prepared)
        packed = self._pack_atomic_records(prepared, records)
        atomic, reference = self._evaluate_raw(
            prepared, records, packed, bulk_mode, bulk_attenuation,
        )
        layout = prepared._atomic_model.layer_reference_layout
        layer_weights = np.array([
            1.0 if layer is None else records[index].cell.getLayerCrystallinity(layer)
            for index, layer in layout
        ])
        nonuniform = any(weight != layer_weights[index]
                         for (index, _), weight in zip(layout, layer_weights))
        if nonuniform:
            # Apply order to temporary scattering occupancies only. Physical
            # basis arrays, n_0(z), and both distorted fields remain untouched.
            weighted_packed = dict(packed)
            weighted_basis = packed["atom_basis"].copy()
            order_values = {
                (index, layer): weight
                for (index, layer), weight in zip(layout, layer_weights)
            }
            weighted_basis[:, 6] *= [
                order_values[index, layer]
                for index, layer in zip(packed["atom_records"], packed["atom_layers"])
            ]
            weighted_packed["atom_basis"] = weighted_basis
            weighted_shares = _sum_layer_shares(
                prepared._atomic_model.layer_reference_shares, layout,
                len(records), layer_weights,
            )
            model = replace(
                prepared._atomic_model, reference_shares=weighted_shares,
                decomposition_fingerprint=_hash_arrays(weighted_shares),
            )
            reference_state = prepared.reference
            if reference_state.continuous is not None:
                # This copy supplies only the weighted subtraction integrals;
                # retain the already solved fields of the physical reference.
                reference_state = replace(reference_state, continuous=replace(
                    reference_state.continuous, shares=weighted_shares[:, ::-1],
                ))
            weighted_prepared = replace(
                prepared, _atomic_model=model, reference=reference_state,
            )
            weighted_atomic, weighted_reference = self._evaluate_raw(
                weighted_prepared, records, weighted_packed,
                bulk_mode, bulk_attenuation,
            )
            atomic = weighted_atomic + reference - weighted_reference
        atomic = np.asarray(atomic, dtype=np.complex128)
        reference = np.asarray(reference, dtype=np.complex128)
        # Crystallinity changes only the contrast, never the optical reference
        # or the native packing. Read live source values even in a fit batch.
        # Retain exact legacy arithmetic for c=1 and exact cancellation at c=0.
        for index, record in enumerate(records):
            if isinstance(record.cell, WaterModel):
                if not isinstance(prepared.field_i, LayeredElectricField):
                    continue
                from ._CTRwater_analytic import _water_contrast
                if bulk_mode != "semi_infinite":
                    raise ValueError("Water DWBA requires semi_infinite bulk mode.")
                from ._CTRwater_continuous import _WaterReference
                changed = False
                if prepared._profile_water_key is not None:
                    from ._CTRoptical_dwba import _profile_water_key
                    changed = prepared._profile_water_key != _profile_water_key(record)
                    if changed and prepared._has_profile_edits:
                        raise ValueError(
                            "The fitted profile's water changed; prepare the CTR again."
                        )
                if isinstance(prepared.reference.continuous, _WaterReference):
                    # Unchanged erf water is included in full in the reference.
                    contrast = 0.0
                    if changed:
                        from ._CTRwater_dwba import _water_contrast as integrate_water
                        contrast = integrate_water(
                            prepared,
                            record,
                            index,
                            frozen_water=prepared.reference.continuous,
                        )
                else:
                    contrast = _water_contrast(
                        prepared, record, index,
                        cache=getattr(self, "_domain_water_cache", None),
                    )
                if prepared._water_edit is not None:
                    contrast = contrast + prepared._water_edit
                atomic[index] = reference[index] + contrast
                continue
            if nonuniform:
                continue
            layers = record.cell.crystallinity_layers
            crystallinity = (record.cell.getLayerCrystallinity(layers[0])
                             if layers else record.cell.crystallinity)
            if crystallinity == 0.0:
                atomic[index] = reference[index]
            elif crystallinity != 1.0:
                atomic[index] = (
                    crystallinity * atomic[index]
                    + (1.0 - crystallinity) * reference[index]
                )
        # The planar reference is laterally uniform, so it has no Fourier
        # component off specular and every record's row is then identically
        # zero.  Share one read-only zero array instead of storing a separate
        # all-zero row per generated record.
        shared_zero = None
        if not reference.any():
            shared_zero = _readonly_result(
                np.zeros(reference.shape[1], dtype=np.complex128),
                prepared.shape,
                prepared.scalar,
                np.complex128,
            )
        contributions = []
        for descriptor, atomic_row, reference_row in zip(
            prepared._atomic_model.descriptors, atomic, reference
        ):
            contributions.append(
                DWBAContribution(
                    component_index=descriptor[0],
                    component_name=descriptor[1],
                    component_type=descriptor[2],
                    record_index=descriptor[3],
                    record_name=descriptor[4],
                    role=descriptor[5],
                    layer=descriptor[6],
                    F_atomic=_readonly_result(
                        atomic_row, prepared.shape, prepared.scalar, np.complex128
                    ),
                    F_reference=(
                        shared_zero
                        if shared_zero is not None
                        else _readonly_result(
                            reference_row,
                            prepared.shape,
                            prepared.scalar,
                            np.complex128,
                        )
                    ),
                )
            )
        F_h = _readonly_result(
            atomic.sum(axis=0) - reference.sum(axis=0),
            prepared.shape,
            prepared.scalar,
            np.complex128,
        )
        reflection = np.asarray(
            prepared.field_i.r_S, dtype=np.complex128
        ).reshape(-1)[prepared.field_i_index]
        points = prepared.alpha_i.size
        unperturbed_flat = np.zeros(points, dtype=np.complex128)
        if (
            bulk_mode == "semi_infinite"
            and prepared.polarization_i == prepared.polarization_f
        ):
            mask = prepared.is_specular.astype(bool)
            unperturbed_flat[mask] = reflection[mask]
        return DWBAResult(
            prepared=prepared,
            F_h=F_h,
            unperturbed_amplitude=_readonly_result(
                unperturbed_flat, prepared.shape, prepared.scalar
            ),
            bulk_mode=bulk_mode,
            contributions=tuple(contributions),
        )

    def _evaluate_prepared_domains(
        self, prepared, mode, attenuation, cache_domains, trace
    ):
        from ._CTRdomains import DomainEvent, _walk_sources

        crystal = self._crystal
        if prepared.crystal_identity != id(
            crystal
        ) or prepared.source_identities != tuple(
            (path, id(obj)) for path, obj in _walk_sources(crystal)
        ):
            raise ValueError(
                "The prepared domain CTR belongs to a different crystal or material."
            )
        probabilities = dict(crystal._domain_plan().select(prepared.selection))
        if probabilities.keys() - {s for s, _, _ in prepared.states}:
            raise ValueError(
                "A newly populated domain needs optical fields; prepare the CTR again."
            )
        field = reflection = 0.0
        prefactor = None
        water_cache = getattr(self, "_domain_water_cache", None)
        if cache_domains and water_cache is None:
            water_cache = OrderedDict()
        for selection, frozen, signature in prepared.states:
            if selection not in probabilities:
                continue
            if self._batch_depth and cache_domains:
                child, current_signature, geometry = self._batch_domain(selection)
                current = child._crystal
            else:
                current = crystal._materialize_inc(selection)
                if not cache_domains:
                    current.dwba.clear_cache()
                records = current.dwba._live_records()
                current_signature = _hash_record_geometry(
                    records, include_identity=False
                )
                geometry = _hash_record_geometry(records)
            current.dwba._domain_water_cache = water_cache if cache_domains else None
            if signature != current_signature:
                raise ValueError(
                    "Selected DWBA record geometry changed; prepare the CTR again."
                )
            model = replace(
                frozen._atomic_model,
                geometry_fingerprint=geometry,
            )
            bound = replace(
                frozen,
                crystal_identity=id(current),
                bulk_identity=id(current.uc_bulk),
                _atomic_model=model,
            )
            result = current.dwba.evaluate_prepared(
                bound, bulk_mode=mode, bulk_attenuation=attenuation
            )
            if trace is not None:
                trace(
                    DomainEvent(
                        selection,
                        "crystal",
                        "compute" if cache_domains else "complete",
                        "physical DWBA atomic positions at fixed laboratory beams",
                    )
                )
            if len(prepared.states) == 1 and prepared.selection is not None:
                return replace(
                    result, prepared=replace(bound, _domain_preparation=prepared)
                )
            if prefactor is None:
                prefactor = result.amplitude_prefactor
            elif not np.allclose(
                prefactor, result.amplitude_prefactor, rtol=1e-13, atol=0
            ):
                raise ValueError(
                    "DWBA domains at fixed beams must share an incident medium."
                )
            field += probabilities[selection] * result.field_intensity
            reflection += probabilities[selection] * result.reflectivity
        return DomainDWBAResult(
            prepared,
            _readonly_result(field, prepared.shape, prepared.scalar),
            _readonly_result(reflection, prepared.shape, prepared.scalar),
            prefactor,
        )

    def evaluate(self, h, k, l, **kwargs):  # noqa: E741
        """Prepare configured hkl if needed and return a DWBA result.

        Coordinates are reference-cell r.l.u. and broadcast as in
        :meth:`prepare`.

        :returns: Current atomic evaluation on the cached preparation.
        :rtype: DWBAResult
        """
        evaluation_keys = {"bulk_mode", "bulk_attenuation"}
        evaluation = {
            key: kwargs.pop(key) for key in tuple(kwargs) if key in evaluation_keys
        }
        prepared = self.prepare(h, k, l, **kwargs)
        evaluation.update(
            {k: kwargs[k] for k in ("cache_domains", "trace") if k in kwargs}
        )
        return self.evaluate_prepared(prepared, **evaluation)

    def evaluate_from_glancing(self, h, k, alpha_i, alpha_f, **kwargs):
        """Prepare measured glancing geometry and return a DWBA result.

        Incident and exit glancing angles are radians.

        :rtype: DWBAResult
        """
        evaluation_keys = {"bulk_mode", "bulk_attenuation"}
        evaluation = {
            key: kwargs.pop(key) for key in tuple(kwargs) if key in evaluation_keys
        }
        prepared = self.prepare_from_glancing(
            h, k, alpha_i, alpha_f, **kwargs
        )
        evaluation.update(
            {k: kwargs[k] for k in ("cache_domains", "trace") if k in kwargs}
        )
        return self.evaluate_prepared(prepared, **evaluation)

    def _domain_scan_key(self, angles, options):
        """Key the optimizer's complete dry domain scan, including cap edits."""
        allowed = {"polarization_i", "polarization_f", "angles_in_ambient"}
        ambient = options.get("angles_in_ambient", False)
        if (not self._batch_depth or not self._crystal._has_inc_domains()
                or options.keys() - allowed or not isinstance(ambient, (bool, np.bool_))
                or not self._domain_optics() or self.profile._source_key is None):
            return None
        from ._CTRdomains import _walk_sources

        # A geometry hash alone cannot see a changed cap, occupancy or
        # terrace probability. Use the same structural and render inputs as
        # the live evaluator. Retain the six actual angles, including shape.
        generation = (
            id(self._crystal),
            tuple((path, id(obj)) for path, obj in _walk_sources(self._crystal)),
            self.profile._source_key, self.profile._cached._render_key,
            self._geometry_revision, _slab_rtol(),
        )
        # A dense cap can cost hundreds of MiB per grid. Keep the latest
        # fitted generation only, even when the per-angle limit is very high.
        obsolete = set()
        for key, scan in list(self._prepared_cache.items()):
            if isinstance(scan, PreparedDomainCTR) and key[1] != generation:
                del self._prepared_cache[key]
                obsolete.update(p.reference.fingerprint for _, p, _ in scan.states)
        if obsolete:
            for _, (_, _, grid, _) in self._batch_optics.values():
                obsolete.discard(self._reference(grid).fingerprint)
                if grid.analytic_s is not None:
                    obsolete.discard(self._reference(grid.analytic_s).fingerprint)
            if obsolete:
                for key in list(self._field_cache):
                    if key[0] in obsolete:
                        del self._field_cache[key]
        return (
            "domain_vlieg", generation, _fingerprint(*angles), ambient,
            options.get("polarization_i", "s"), options.get("polarization_f", "s"),
        )

    def evaluate_from_vlieg(
        self, alpha, delta, gamma, omega, chi, phi, **kwargs
    ):
        """Prepare measured Vlieg geometry and return a DWBA result.

        All six Vlieg angles are radians.

        :rtype: DWBAResult
        """
        evaluation_keys = {"bulk_mode", "bulk_attenuation"}
        evaluation = {
            key: kwargs.pop(key) for key in tuple(kwargs) if key in evaluation_keys
        }
        angles = alpha, delta, gamma, omega, chi, phi
        key = self._domain_scan_key(angles, kwargs)
        if key is not None and key in self._prepared_cache:
            prepared = self._prepared_cache[key]
            self._prepared_cache.move_to_end(key)
            self._cache_counters["prepared_hits"] += 1
        else:
            prepared = self.prepare_from_vlieg(*angles, **kwargs)
            if key is not None:
                self._cache_counters["prepared_misses"] += 1
                self._prepared_cache[key] = prepared
                while len(self._prepared_cache) > _PREPARATION_CACHE_SIZE:
                    self._prepared_cache.popitem(last=False)
        evaluation.update(
            {k: kwargs[k] for k in ("cache_domains", "trace") if k in kwargs}
        )
        return self.evaluate_prepared(prepared, **evaluation)

    def reflectivity(
        self,
        h,
        k,
        l,  # noqa: E741
        *,
        polarization="s",
        **kwargs,
    ):
        """Return a same-polarization channel's flux reflectivity.

        See :attr:`DWBAResult.reflectivity`; off specular this includes the
        normal-flux factor :attr:`DWBAResult.flux_factor`.
        hkl coordinates are reference-cell r.l.u. ``"unpolarized"`` averages
        independently evaluated ``s->s`` and ``p->p`` intensities
        incoherently. It does not include cross-polarization exit channels;
        use :meth:`polarization_reflectivity` for measured mixtures and
        unanalysed detection.

        :param str polarization: ``"s"``, ``"p"``, or ``"unpolarized"``.
        :returns: Scalar or broadcast reflectivity.
        """
        if polarization not in {"s", "p", "unpolarized"}:
            raise ValueError("polarization must be 's', 'p', or 'unpolarized'.")

        def one(pol):
            result = self.evaluate(
                h,
                k,
                l,
                polarization_i=pol,
                polarization_f=pol,
                **kwargs,
            )
            return result.reflectivity

        if polarization == "unpolarized":
            with self.batch():
                value = 0.5 * (one("s") + one("p"))
        else:
            value = one(polarization)
        if np.ndim(value) == 0:
            return float(value)
        return _readonly_array(value, np.float64)

    @staticmethod
    def _polarization_pairs(s_fraction, outgoing):
        if isinstance(s_fraction, bool | np.bool_):
            raise ValueError("s_fraction must be a finite scalar in [0, 1].")
        fraction = np.asarray(s_fraction)
        if fraction.ndim != 0:
            raise ValueError("s_fraction must be a finite scalar in [0, 1].")
        fraction = float(fraction)
        if not np.isfinite(fraction) or not 0.0 <= fraction <= 1.0:
            raise ValueError("s_fraction must be a finite scalar in [0, 1].")
        if outgoing not in {"s", "p", "unanalysed"}:
            raise ValueError('outgoing must be "s", "p", or "unanalysed".')

        incident = []
        if fraction > 0.0:
            incident.append(("s", fraction))
        if fraction < 1.0:
            incident.append(("p", 1.0 - fraction))
        analysed = ("s", "p") if outgoing == "unanalysed" else (outgoing,)
        return tuple(
            (polarization_i, polarization_f, weight)
            for polarization_i, weight in incident
            for polarization_f in analysed
        )

    def _polarization_reflectivity(
        self,
        evaluator,
        args,
        *,
        s_fraction,
        outgoing,
        kwargs,
    ):
        if "polarization_i" in kwargs or "polarization_f" in kwargs:
            raise TypeError(
                "Polarization channels are selected by s_fraction and outgoing."
            )
        pairs = self._polarization_pairs(s_fraction, outgoing)
        value = None
        with self.batch():
            for polarization_i, polarization_f, weight in pairs:
                channel = evaluator(
                    *args,
                    polarization_i=polarization_i,
                    polarization_f=polarization_f,
                    **kwargs,
                ).reflectivity
                contribution = weight * channel
                value = contribution if value is None else value + contribution
        if np.ndim(value) == 0:
            return float(value)
        return _readonly_array(value, np.float64)

    def polarization_reflectivity(
        self,
        h,
        k,
        l,  # noqa: E741
        *,
        s_fraction,
        outgoing,
        **kwargs,
    ):
        """Return the requested incoherent polarization-channel intensity.

        ``s_fraction`` is the incident s fraction in the local Renaud basis.
        ``outgoing`` is ``"s"``, ``"p"``, or ``"unanalysed"``. Only
        nonzero-weight channel pairs are evaluated. The return value is the
        flux reflectivity (:attr:`DWBAResult.reflectivity`) before any
        conventional polarization factor P is applied; P belongs only to later
        structure-factor reduction.
        """
        return self._polarization_reflectivity(
            self.evaluate,
            (h, k, l),
            s_fraction=s_fraction,
            outgoing=outgoing,
            kwargs=kwargs,
        )

    def polarization_reflectivity_from_glancing(
        self,
        h,
        k,
        alpha_i,
        alpha_f,
        *,
        s_fraction,
        outgoing,
        **kwargs,
    ):
        """Return polarization-reduced intensity for measured glancing angles.

        Incident and exit glancing angles are radians. See
        :meth:`polarization_reflectivity` for the incoherent channel and
        conventional-factor contract.
        """
        return self._polarization_reflectivity(
            self.evaluate_from_glancing,
            (h, k, alpha_i, alpha_f),
            s_fraction=s_fraction,
            outgoing=outgoing,
            kwargs=kwargs,
        )

    def polarization_reflectivity_from_vlieg(
        self,
        alpha,
        delta,
        gamma,
        omega,
        chi,
        phi,
        *,
        s_fraction,
        outgoing,
        **kwargs,
    ):
        """Return polarization-reduced intensity for measured Vlieg angles.

        All six Vlieg angles are radians. See
        :meth:`polarization_reflectivity` for the incoherent channel and
        conventional-factor contract.
        """
        return self._polarization_reflectivity(
            self.evaluate_from_vlieg,
            (alpha, delta, gamma, omega, chi, phi),
            s_fraction=s_fraction,
            outgoing=outgoing,
            kwargs=kwargs,
        )
