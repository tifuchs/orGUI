"""Optical constants derived from CTR structural models."""

from dataclasses import dataclass

import numpy as np

from ._CTRnative import HAS_CPP_ACCEL, _CTRcalc_cpp
from ._CTRslabs import _slab_rtol, slab_skipping
from ._CTRthreads import get_ctr_threads


HC_KEV_ANGSTROM = 12.398419843320026


@dataclass(frozen=True)
class LayeredElectricField:
    """Unperturbed one-dimensional electric field in Renaud notation.

    Slabs are ordered from the incident medium towards the substrate. The
    ``s`` and ``p`` polarization vectors use the right-handed Renaud basis
    ``epsilon_s x epsilon_p = k_hat``. ``A_plus`` and ``A_minus`` are the
    corresponding downward- and upward-propagating electric-field branch
    coefficients referenced to ``z_reference`` for each slab. In particular,
    the tangential component of an upward ``p`` branch has the opposite sign
    from ``A_minus``.

    :param numpy.ndarray z_interfaces:
        Interface positions in Angstrom, ordered from ambient to substrate.
    :param numpy.ndarray z_reference:
        Local amplitude-reference position for each slab in Angstrom.
    :param numpy.ndarray n:
        Complex slab refractive indices, ambient first.
    :param numpy.ndarray kz:
        Renaud normal wavevectors in inverse Angstrom. The layer axis is first.
    :param numpy.ndarray A_plus:
        Downward-propagating slab amplitudes.
    :param numpy.ndarray A_minus:
        Upward-propagating slab amplitudes.
    :param complex or numpy.ndarray r_S:
        Specular reflection amplitude in the analyzed Renaud polarization
        basis. It equals ``A_minus[0]`` for both ``s`` and ``p``.
    :param complex or numpy.ndarray t_S:
        Transmission amplitude at the substrate boundary.
    :param str polarization:
        ``"s"`` or ``"p"``.
    """

    z_interfaces: np.ndarray
    z_reference: np.ndarray
    n: np.ndarray
    kz: np.ndarray
    A_plus: np.ndarray
    A_minus: np.ndarray
    r_S: complex
    t_S: complex
    polarization: str
    angle_shape: tuple
    _A_plus_over_kz: np.ndarray
    _A_minus_over_kz: np.ndarray
    periodic_layers: int = 0
    bloch_multiplier: object = None


@dataclass(frozen=True)
class StratifiedProfile:
    """Optical media centers and their physical interface positions.

    :param numpy.ndarray values:
        ``(N, 3)`` array containing layer-center z, delta, and beta.
    :param numpy.ndarray boundaries:
        ``N - 1`` interfaces in Angstrom, ordered from substrate to ambient.
    """

    values: np.ndarray
    boundaries: np.ndarray
    continuous: object = None
    # Rows 1..periodic_layers span one inward-repeating cell above boundary 0.
    periodic_layers: int = 0
    # Optional constant-media equivalent for isolated s-polarized tanh
    # contacts. Keep the sampled density available for plots and p fields.
    analytic_s: object = None

    def _for_polarization(self, polarization):
        if polarization == "s" and self.analytic_s is not None:
            return self.analytic_s
        return self

    def _rows_at(self, z):
        """Locate points on the explicit grid or in a translated bulk cell."""
        if not self.periodic_layers:
            return np.searchsorted(self.boundaries, z)
        bottom = self.boundaries[0]
        period = self.boundaries[self.periodic_layers] - bottom
        z = np.where(z < bottom, bottom + np.mod(z - bottom, period), z)
        return np.searchsorted(self.boundaries, z, side="right")

    def _extend_bulk_grid(self, edges):
        """Include a pristine reference period below any newly inserted edges."""
        if not self.periodic_layers:
            return edges, 0
        cell = self.boundaries[:self.periodic_layers + 1]
        inserted = np.setdiff1d(edges[edges < cell[-1]], cell)
        if not len(inserted):
            return edges, self.periodic_layers
        period = cell[-1] - cell[0]
        count = max(1, int(np.ceil((cell[0] - inserted.min()) / period)) + 1)
        deeper = cell[:-1] - np.arange(1, count + 1)[:, None] * period
        return np.union1d(edges, deeper), self.periodic_layers

    @property
    def z(self):
        """Return layer-center z coordinates in Angstrom."""
        return self.values[:, 0]

    @property
    def delta(self):
        """Return layer delta values."""
        return self.values[:, 1]

    @property
    def beta(self):
        """Return layer beta values."""
        return self.values[:, 2]

    @classmethod
    def from_function(cls, optical_constants, interfaces, *, substrate, ambient,
                      slab_size=None):
        """Build a Parratt stack from a depth-dependent optical profile.

        ``interfaces`` lists physical depths in Angstrom, including both bounds
        of the finite region and any sharp jumps. ``optical_constants(z)``
        returns one (delta, beta) pair per depth, as an (N, 2) array at the
        solver energy. Substrate and ambient are semi-infinite (delta, beta)
        pairs. Finite slabs use eight-point Gaussian cell averages.
        """
        from ._CTRslabs import (
            _slab_edges,
            _slab_quadrature,
            _width,
            get_default_slab_size,
        )

        size = get_default_slab_size() if slab_size is None else _width(slab_size)
        edges = _slab_edges(interfaces, size)
        samples, weights = _slab_quadrature(edges)
        media = np.empty((len(edges) + 1, 2))
        for row, halfspace in ((0, substrate), (-1, ambient)):
            if np.shape(halfspace) != (2,):
                raise ValueError(
                    "substrate and ambient must each be a (delta, beta) pair"
                )
            media[row] = halfspace
        if samples.size:
            optical = np.asarray(optical_constants(samples.ravel()), dtype=float)
            if optical.shape != (samples.size, 2):
                raise ValueError("optical_constants must return an (N, 2) array")
            if not np.all(np.isfinite(optical)) or np.any(optical[:, 1] < 0):
                raise ValueError(
                    "optical constants must be finite with nonnegative beta"
                )
            media[1:-1] = np.einsum(
                "ijk,j->ik", optical.reshape(*samples.shape, 2), weights
            )
        if not np.all(np.isfinite(media)) or np.any(media[:, 1] < 0):
            raise ValueError("optical constants must be finite with nonnegative beta")
        centers = np.r_[edges[0] - 1., edges[:-1] + np.diff(edges) / 2, edges[-1] + 1.]
        return cls(np.column_stack((centers, media)), edges)

    def reflection_amplitude(
        self, energy_eV, alpha, polarization="s", *, slab_skip_rtol=None
    ):
        """Evaluate the optical reflection amplitude at glancing angles in radians.

        :param slab_skip_rtol: Relative tolerance on both delta and beta when
            merging adjacent finite slabs for reflection. Zero merges identical
            media. Continuous solvers apply it only to homogeneous intervals.
        """
        if self.analytic_s is not None and polarization == "s":
            return self.analytic_s.reflection_amplitude(
                energy_eV, alpha, polarization, slab_skip_rtol=slab_skip_rtol
            )
        if self.continuous is not None:
            angles = np.asarray(alpha, dtype=float)
            with slab_skipping(_slab_rtol(slab_skip_rtol)):
                field = self.continuous.solve(angles.reshape(-1), polarization)
            return np.asarray(field.r_S).reshape(angles.shape)
        return _specular_reflection(
            self.values, energy_eV, alpha, polarization, boundaries=self.boundaries,
            slab_skip_rtol=slab_skip_rtol, periodic_layers=self.periodic_layers)


def optical_profile(unit_cell, include_coherent_domains=True):
    """Return homogeneous optical constants for every layer and domain.

    The returned C-contiguous ``(N, 3)`` float64 array has columns ``z`` in
    Angstrom, ``delta``, and ``beta``.  Each row is a domain-transformed layer
    contribution; coherent-domain occupancy is already applied to ``delta``
    and ``beta`` in the convention ``n = 1-delta-i*beta``. The forward
    scattering amplitude always uses the Waasmaier--Kirfel representation at
    ``Q = 0`` plus the energy-dependent dispersion correction, matching the
    structure-factor kernels exactly. Whole-cell surface terminations retain
    one row per internal physical plane, independently of their stacking
    selector. For atoms strictly inside a stacking interval the optical
    center is their occupancy- and dispersion-weighted mean z. Motifs on
    or spanning the declared origin retain that plane as their center.
    The densities use each source plane's transformed thickness;
    crystal/DWBA assembly conserves its inventory on the final slab grid.

    :param UnitCell unit_cell:
        Unit cell with energy-dependent scattering factors populated by
        :meth:`UnitCell.setEnergy`.
    :param bool include_coherent_domains:
        Apply the unit cell's coherent-domain transforms and occupancies.
    :returns:
        One row for every structural layer and coherent domain.
    :rtype: numpy.ndarray
    :raises ValueError:
        If the unit-cell energy has not populated anomalous scattering factors.
    """
    return _optical_profile(unit_cell, include_coherent_domains)


def _internal_plane_geometry(unit_cell):
    """Read internal planes, recovering legacy collapsed groups from coordinates."""
    geometry = getattr(unit_cell, "_optical_plane_geometry", None)
    labels = unit_cell._crystallinity_labels()
    if geometry is not None or len(np.unique(labels)) <= len(unit_cell.layers):
        return geometry
    groups = sorted(np.unique(labels),
                    key=lambda key: np.mean(unit_cell.basis[labels == key, 3]))
    positions = [float(np.mean(unit_cell.basis[labels == key, 3])) for key in groups]
    geometry = {}
    for index, key in enumerate(groups):
        width = positions[(index + 1) % len(groups)] - positions[index]
        while width <= 0:
            width += 1.0
        geometry[key] = (positions[index], width)
    return geometry


def _plane_centers(origins, widths, atom_groups):
    """Resolve fractional optical centers without changing stacking origins."""
    centers = origins.astype(np.float64, copy=True)
    for i, (basis, factors) in enumerate(atom_groups):
        z = basis[:, 3]
        # A layer label can denote a plane (including a motif straddling
        # that plane), or the start of an interval containing the plane.
        # Only the latter needs a separate center. Do not wrap finite cells.
        if not len(z) or not np.all((origins[i] < z) & (z < origins[i] + widths[i])):
            continue
        forward = factors[:, :5].sum(axis=1) + factors[:, 10] + factors[:, 11]
        weights = basis[:, 6] * forward
        centers[i] = (np.average(z, weights=weights) if weights.sum() > 0
                      else np.mean(z))
    return centers


def _optical_profile(unit_cell, include_coherent_domains=True, *, thickness=False,
                     stacking=False):
    """Optionally append transformed width and stacking origin in Angstrom."""
    if not hasattr(unit_cell, "_E") or not hasattr(unit_cell, "f"):
        raise ValueError(
            "Set the UnitCell energy before calculating optical constants."
        )

    from .CTRuc import UnitCell

    # A native single-layer cell is already the complete atom group.
    # Splitting it again for every terrace only copies the same factors.
    if (type(unit_cell) is UnitCell and "split_in_layers" not in vars(unit_cell)
            and unit_cell._explicit_layer_cycle is None and len(unit_cell.basis)
            and np.all(unit_cell.basis[:, 7] == unit_cell.basis[0, 7])):
        layers = {unit_cell.basis[0, 7]: unit_cell}
    else:
        layers = unit_cell.split_in_layers(ordered=True)
    layer_ids = tuple(layers)
    if not layer_ids:
        return np.empty((0, 3 + int(thickness) + int(stacking)), dtype=np.float64)

    plane_geometry = _internal_plane_geometry(unit_cell)
    labels = unit_cell._crystallinity_labels()
    if plane_geometry is not None:
        if set(plane_geometry) != set(labels):
            raise ValueError("Optical-plane geometry must cover every internal layer.")
        layer_ids = tuple(sorted(plane_geometry,
                                 key=lambda key: plane_geometry[key][0]))
        origins = np.array([plane_geometry[key][0] for key in layer_ids])
        thickness_fraction = np.array([plane_geometry[key][1] for key in layer_ids])
        atom_groups = [(unit_cell.basis[labels == key], unit_cell.f[labels == key])
                       for key in layer_ids]
    elif hasattr(unit_cell, "_optical_layer_origin"):
        if len(layer_ids) != 1:
            raise ValueError("Layer optical metadata requires exactly one layer.")
        origins = np.asarray([unit_cell._optical_layer_origin], dtype=np.float64)
        thickness_fraction = np.asarray(
            [unit_cell._optical_layer_thickness_fraction], dtype=np.float64
        )
    else:
        origins = []
        for layer_id in layer_ids:
            origin = unit_cell.layerpos.get(float(layer_id))
            if origin is None:
                atom_mask = unit_cell.basis[:, 7] == layer_id
                origin = float(np.mean(unit_cell.basis[atom_mask, 3]))
            origins.append(float(origin))
        origins = np.asarray(origins, dtype=np.float64)
        thickness_fraction = np.empty(len(layer_ids), dtype=np.float64)
        for index in range(len(layer_ids)):
            spacing = origins[(index + 1) % len(layer_ids)] - origins[index]
            while spacing <= 0.0:
                spacing += 1.0
            thickness_fraction[index] = spacing

    if plane_geometry is None:
        atom_groups = [(cell.basis, cell.f) for cell in layers.values()]

    anchors = origins
    origins = _plane_centers(anchors, thickness_fraction, atom_groups)
    wavelength = HC_KEV_ANGSTROM / (unit_cell._E * 1e-3)
    scale = 2.8179403262e-5 * wavelength**2 / (2.0 * np.pi)
    if include_coherent_domains:
        domain_matrices = unit_cell.coherentDomainMatrix
        domain_occupancies = unit_cell.coherentDomainOccupancy
    else:
        domain_matrices = [np.hstack((np.identity(3), np.zeros((3, 1))))]
        domain_occupancies = [1.0]
    if HAS_CPP_ACCEL or stacking:
        matrices = np.asarray(domain_matrices, dtype=np.float64).reshape(-1, 3, 4)
        transformed = unit_cell.R_mat_inv @ matrices[:, :, :3] @ unit_cell.R_mat
    if stacking:
        z = anchors[:, None] * transformed[:, 2, 2] + matrices[:, 2, 3]
        stacking_z = z.ravel() * unit_cell.a[2]
    if HAS_CPP_ACCEL:
        profile = _CTRcalc_cpp._structural_optical_profile(
            atom_groups, origins, thickness_fraction, transformed[:, 2, 2],
            matrices[:, 2, 3], domain_occupancies, unit_cell.a[2],
            unit_cell.volume / unit_cell.uc_area, scale / unit_cell.volume, thickness,
        )
        return np.column_stack((profile, stacking_z)) if stacking else profile
    profile = np.empty((len(layer_ids) * len(domain_matrices), 4 if thickness else 3),
                       dtype=np.float64)
    row = 0
    for layer_index, (basis, factors) in enumerate(atom_groups):
        forward_static_factor = (
            np.sum(factors[:, :5], axis=1) + factors[:, 10]
        )
        forward_factor = np.sum(
            basis[:, 6]
            * (
                forward_static_factor
                + factors[:, 11]
                + 1j * factors[:, 12]
            )
        )
        layer_volume = unit_cell.volume * thickness_fraction[layer_index]
        optical_density = scale * forward_factor / layer_volume
        origin_vector = np.array([0.0, 0.0, origins[layer_index]])
        for matrix, occupancy in zip(
            domain_matrices, domain_occupancies
        ):
            domain_matrix = unit_cell.R_mat_inv @ matrix[:, :-1] @ unit_cell.R_mat
            domain_origin = domain_matrix @ origin_vector + matrix[:, -1]
            normal_stretch = abs(float(domain_matrix[2, 2]))
            if not np.isfinite(normal_stretch) or normal_stretch <= 0.0:
                raise ValueError(
                    "Coherent-domain transforms must preserve a finite, "
                    "nonzero surface-normal layer thickness."
                )
            # Domain transforms used by Film and EpitaxyInterface encode their
            # physical out-of-plane strain in the transformed layer spacing.
            # Preserve each layer's areal electron content when converting
            # that spacing to a homogeneous volume density.
            contribution = (
                float(occupancy) * optical_density / normal_stretch
            )
            profile[row, :3] = [
                domain_origin[2] * unit_cell.a[2],
                contribution.real,
                contribution.imag,
            ]
            if thickness:
                profile[row, 3] = (unit_cell.volume / unit_cell.uc_area
                                   * thickness_fraction[layer_index] * normal_stretch)
            row += 1
    return np.column_stack((profile, stacking_z)) if stacking else profile


def optical_profile_asbulk(unit_cell, noUC=30):
    """Return the semi-infinite bulk approximation used by CTR densities.

    This mirrors :meth:`UnitCell.zDensity_G_asbulk`: the native bulk unit
    cell is repeated towards negative z, with ``noUC`` cells explicitly
    represented.  Coherent-domain transforms are intentionally not used for
    this bulk baseline.

    :param UnitCell unit_cell:
        Bulk unit cell with energy-dependent scattering factors populated.
    :param int noUC:
        Number of unit cells to represent below the termination.
    :returns:
        C-contiguous ``(N, 3)`` array with columns ``z`` in Angstrom,
        ``delta``, and ``beta``.
    :rtype: numpy.ndarray
    :raises ValueError:
        If ``noUC`` is not a positive integer.
    """
    if not isinstance(noUC, int | np.integer) or noUC <= 0:
        raise ValueError("noUC must be a positive integer.")

    unit_profile = optical_profile(unit_cell, include_coherent_domains=False)

    profiles = []
    for number in range(noUC):
        profile = unit_profile.copy()
        profile[:, 0] -= number * unit_cell.a[2]
        profiles.append(profile)
    return np.ascontiguousarray(np.concatenate(profiles, axis=0))


def homogeneous_bulk_profile(unit_cell):
    """Return one homogeneous bulk medium below vacuum.

    The optical constants are evaluated natively from the Waasmaier--Kirfel
    unit-cell forward scattering amplitude, dispersion correction, and
    crystallographic volume. The interface is placed at the crystallographic
    phase origin. This preserves the
    existing :meth:`UnitCell.F_uc` phase convention for the first bulk cell;
    deeper cells are translated by negative out-of-plane repeats.

    :param UnitCell unit_cell:
        Bulk unit cell with energy-dependent scattering factors populated.
    :returns:
        Two optical media and their one physical interface.
    :rtype: StratifiedProfile
    """
    period = float(unit_cell.a[2])
    if not np.isfinite(period) or period <= 0.0:
        raise ValueError("The bulk out-of-plane repeat must be positive.")
    _require_native_optics()
    if not hasattr(_CTRcalc_cpp, "homogeneous_bulk_optical_constants"):
        raise RuntimeError(
            "The native CTR extension with bulk optical support is required."
        )
    basis, form_factors, _ = unit_cell.build_selected_basis()
    if len(basis) == 0:
        raise ValueError("The bulk unit cell must contain at least one atom.")
    wavelength = HC_KEV_ANGSTROM / (unit_cell._E * 1e-3)
    scale_over_volume = (
        2.8179403262e-5 * wavelength**2 / (2.0 * np.pi * unit_cell.volume)
    )
    average = _CTRcalc_cpp.homogeneous_bulk_optical_constants(
        np.ascontiguousarray(basis, dtype=np.float64),
        np.ascontiguousarray(form_factors, dtype=np.float64),
        scale_over_volume,
    )
    values = np.array(
        [
            [-0.5 * period, average[0], average[1]],
            [0.5 * period, 0.0, 0.0],
        ],
        dtype=np.float64,
    )
    return StratifiedProfile(values, np.array([0.0], dtype=np.float64))


def water_optical_profile(water_model, noUC=30, z_step=None, z_origin=None):
    """Sample continuous water optical constants towards positive z.

    The sampled density is calculated directly from
    :meth:`WaterModel.zDensity_G` at ``h = k = 0``.  This is the continuous
    analogue of :func:`optical_profile_asbulk`, whose repeated bulk cells
    extend towards negative z.

    :param WaterModel water_model:
        Water model with energy-dependent scattering factors populated.
    :param int noUC:
        Length of the sampled water region in water-model unit cells.
    :param float z_step:
        Uniform z sampling interval in Angstrom. Defaults to the water-model
        lattice height when no atomistic profile supplies a spacing.
    :param float z_origin:
        Optional origin of the atomistic z grid in Angstrom. When supplied,
        the first water sample is aligned below the negative-z transition tail.
        Endpoint rows represent zero water and homogeneous bulk water exactly.
    :returns:
        C-contiguous ``(N, 3)`` array with columns ``z`` in Angstrom,
        ``delta``, and ``beta``.
    :rtype: numpy.ndarray
    :raises ValueError:
        If energy, sample length, or sample spacing is invalid.
    """
    if not hasattr(water_model, "_E") or not hasattr(water_model, "f"):
        raise ValueError(
            "Set the WaterModel energy before calculating optical constants."
        )
    if not isinstance(noUC, int | np.integer) or noUC <= 0:
        raise ValueError("noUC must be a positive integer.")
    if z_step is None:
        z_step = water_model.a[2]
    if not np.isfinite(z_step) or z_step <= 0.0:
        raise ValueError("z_step must be positive.")

    water_onset = water_model.pos_absolute + water_model.basis[0] * water_model.a[2]
    z_start, tail_stop = water_model.transition_extent()
    if z_origin is not None:
        grid_index = np.floor((z_start - z_origin) / z_step)
        z_start = z_origin + grid_index * z_step
    z_stop = max(tail_stop, water_onset + noUC * water_model.a[2])
    z = np.arange(z_start, z_stop + 0.5 * z_step, z_step, dtype=np.float64)
    rho_f = water_model.zDensity_G(z, 0.0, 0.0)
    rho_f[0] = 0.
    rho_f[-1] = water_model.bulk_density
    wavelength = HC_KEV_ANGSTROM / (water_model._E * 1e-3)
    scale = 2.8179403262e-5 * wavelength**2 / (2.0 * np.pi)
    profile = np.empty((z.size, 3), dtype=np.float64)
    profile[:, 0] = z
    profile[:, 1] = scale * rho_f.real
    profile[:, 2] = scale * rho_f.imag
    return np.ascontiguousarray(profile)


def top_layer_spacing(profile):
    """Return the spacing between the two highest optical-layer origins.

    :param numpy.ndarray profile:
        Atomistic optical profile with z in the first column.
    :returns:
        Positive top-layer spacing in Angstrom.
    :rtype: float
    :raises ValueError:
        If fewer than two distinct layer origins are available.
    """
    z = np.unique(np.asarray(profile[:, 0], dtype=np.float64))
    if z.size < 2:
        raise ValueError("At least two atomic layer origins are required for dz.")
    dz = float(z[-1] - z[-2])
    if dz <= 0.0:
        raise ValueError("Atomic layer spacing must be positive.")
    return dz


def add_structural_to_sampled_profile(
    structural_profile, *sampled_profiles, z_tolerance=0.6
):
    """Add discrete structural layers to a continuous sampled profile.

    A continuous profile must retain each of its sampling points.  Therefore
    it cannot use :func:`combine_profiles`, which coalesces nearby origins.
    Instead, each structural contribution within ``z_tolerance`` Angstrom is
    added to the nearest sampled point; structural contributions outside the
    sampled region keep their original position.

    :param numpy.ndarray structural_profile:
        Discrete layer contributions with columns z, delta, and beta.
    :param sampled_profiles:
        Continuous sampled profiles with the same columns.
    :param float z_tolerance:
        Maximum structural-to-sample separation in Angstrom.
    :returns:
        C-contiguous combined profile sorted by z.
    :rtype: numpy.ndarray
    """
    if z_tolerance < 0.0:
        raise ValueError("z_tolerance must be non-negative.")
    samples = [profile for profile in sampled_profiles if profile.size]
    if not samples:
        return np.ascontiguousarray(structural_profile)
    sampled = np.ascontiguousarray(np.concatenate(samples, axis=0), dtype=np.float64)
    sampled = sampled[np.argsort(sampled[:, 0], kind="stable")]
    remainder = []
    for row in structural_profile:
        right = np.searchsorted(sampled[:, 0], row[0])
        candidates = [
            index for index in (right - 1, right) if 0 <= index < len(sampled)
        ]
        nearest = min(candidates, key=lambda index: abs(sampled[index, 0] - row[0]))
        if abs(sampled[nearest, 0] - row[0]) <= z_tolerance:
            sampled[nearest, 1:] += row[1:]
        else:
            remainder.append(row)
    if remainder:
        profile = np.concatenate((np.asarray(remainder), sampled), axis=0)
    else:
        profile = sampled
    return np.ascontiguousarray(profile[np.argsort(profile[:, 0], kind="stable")])


def _without_empty_bookkeeping(cell, profile):
    """Exclude explicitly marked zero-weight domains from optical assembly."""
    marked = getattr(cell, "_optical_bookkeeping_domains", None)
    if marked is None:
        return profile
    occupancy = np.asarray(cell.coherentDomainOccupancy)
    marked = np.asarray(marked, dtype=bool)
    if len(marked) != len(occupancy) or not len(marked):
        return profile
    keep = ~(marked & (occupancy == 0))
    return profile[np.tile(keep, len(profile) // len(keep))]


def combine_profiles(*profiles, z_tolerance=0.6):
    """Combine and coalesce homogeneous optical-profile contributions.

    :param profiles:
        Arrays returned by :func:`optical_profile`, optionally empty.
    :param float z_tolerance:
        Maximum separation in Angstrom between layer origins that represent
        one homogeneous optical layer. Groups are bounded by their lowest
        input origin. Each group's coordinate is its lowest origin with a
        nonzero delta or beta contribution, before signed cancellation. A
        wholly empty group retains its lowest origin, preserving empty media.
    :returns:
        C-contiguous ``(N, 3)`` array sorted by z, with delta and beta summed
        for origins separated by at most ``z_tolerance``.
    :rtype: numpy.ndarray
    """
    if z_tolerance < 0.0:
        raise ValueError("z_tolerance must be non-negative.")
    populated = [profile for profile in profiles if profile.size]
    if not populated:
        return np.empty((0, 3), dtype=np.float64)
    stacked = np.ascontiguousarray(np.concatenate(populated, axis=0), dtype=np.float64)
    order = np.argsort(stacked[:, 0], kind="stable")
    stacked = stacked[order]
    group_starts = [0]
    for index in range(1, len(stacked)):
        group_start = group_starts[-1]
        if stacked[index, 0] - stacked[group_start, 0] > z_tolerance:
            group_starts.append(index)
    group_starts = np.asarray(group_starts, dtype=np.intp)
    group_stops = np.r_[group_starts[1:], len(stacked)]
    combined = np.empty((len(group_starts), 3), dtype=np.float64)
    for index, (start, stop) in enumerate(zip(group_starts, group_stops)):
        group = stacked[start:stop]
        # Exact zero bookkeeping must not move physical optical centers;
        # signed contributions and arbitrarily small nonzero tails still count.
        active = np.flatnonzero(np.any(group[:, 1:] != 0, axis=1))
        anchor = int(active[0]) if len(active) else 0
        combined[index] = [group[anchor, 0], group[:, 1].sum(), group[:, 2].sum()]
    return np.ascontiguousarray(combined)


def profile_boundaries(profile):
    """Return interfaces centered between adjacent optical-profile samples.

    The profile coordinates identify the centers at which ``delta`` and
    ``beta`` apply.  Each interface is therefore the midpoint of two adjacent
    center coordinates.  The first and last media remain semi-infinite.

    :param numpy.ndarray profile:
        ``(N, 3)`` profile with strictly increasing layer-center z positions
        in Angstrom, delta, and beta.
    :returns:
        ``N - 1`` interfaces in Angstrom, ordered from substrate to ambient.
    :rtype: numpy.ndarray
    :raises ValueError:
        If the profile is not a valid ordered ``(N, 3)`` array.
    """
    profile = np.asarray(profile, dtype=np.float64)
    if profile.ndim != 2 or profile.shape[1] != 3 or len(profile) < 2:
        raise ValueError("profile must be an (N, 3) array with at least two rows.")
    if not np.all(np.diff(profile[:, 0]) > 0.0):
        raise ValueError("profile z positions must be strictly increasing.")
    return np.ascontiguousarray(0.5 * (profile[:-1, 0] + profile[1:, 0]))


def stratify_profile(profile, delta_tolerance=None, beta_tolerance=None):
    """Create finite optical layers and their midpoint interfaces.

    When simplification is requested, adjacent finite media are merged without
    moving their outer interfaces.  Their optical constants are weighted by
    the physical widths between those inherited interfaces.  The substrate
    and incident medium are never merged.

    :param numpy.ndarray profile:
        ``(N, 3)`` profile with layer-center z in Angstrom, delta, and beta.
    :param float delta_tolerance:
        Maximum delta range within one merged layer. Pass ``None`` to retain
        every sampled medium.
    :param float beta_tolerance:
        Maximum beta range within one merged layer. Defaults to
        ``delta_tolerance`` when simplification is requested.
    :returns:
        Optical media and their explicit physical boundaries.
    :rtype: StratifiedProfile
    :raises ValueError:
        If the profile or tolerances are invalid.
    """
    profile = np.asarray(profile, dtype=np.float64)
    boundaries = profile_boundaries(profile)
    return _stratify_at_boundaries(
        profile, boundaries, delta_tolerance, beta_tolerance)


def _stratify_at_boundaries(profile, boundaries, delta_tolerance, beta_tolerance,
                            periodic_layers=0):
    """Simplify an already validated layered profile without moving its edges."""
    if delta_tolerance is None:
        return StratifiedProfile(
            np.ascontiguousarray(profile.copy()),
            boundaries,
            periodic_layers=periodic_layers,
        )
    if beta_tolerance is None:
        beta_tolerance = delta_tolerance
    if delta_tolerance < 0.0 or beta_tolerance < 0.0:
        raise ValueError("delta and beta tolerances must be non-negative.")
    if len(profile) <= 3:
        return StratifiedProfile(
            np.ascontiguousarray(profile.copy()),
            boundaries,
            periodic_layers=periodic_layers,
        )

    values = [profile[0].copy()]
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

        lower_boundary = boundaries[start - 1]
        upper_boundary = boundaries[stop]
        layer_boundaries = boundaries[start - 1 : stop + 1]
        thicknesses = np.diff(layer_boundaries)
        merged = profile[start].copy()
        merged[0] = 0.5 * (lower_boundary + upper_boundary)
        merged[1:] = np.average(
            profile[start : stop + 1, 1:], axis=0, weights=thicknesses
        )
        values.append(merged)
        inherited_boundaries.append(upper_boundary)
        start = stop + 1

    values.append(profile[-1].copy())
    return StratifiedProfile(
        np.ascontiguousarray(np.asarray(values, dtype=np.float64)),
        np.ascontiguousarray(np.asarray(inherited_boundaries, dtype=np.float64)),
        periodic_layers=periodic_layers,
    )


def simplify_profile(profile, delta_tolerance=1e-9, beta_tolerance=None):
    """Merge adjacent optically similar finite layers.

    A merged layer receives thickness-weighted delta and beta, preserving the
    integrated optical constants through the combined finite thickness. The
    semi-infinite substrate and incident-medium rows are always retained.
    Grouping is bounded by the full delta/beta range in each group, preventing
    a long sequence of small changes from drifting beyond the tolerances.

    :param numpy.ndarray profile:
        ``(N, 3)`` profile with strictly increasing z, delta, and beta.
    :param float delta_tolerance:
        Maximum delta range within one merged layer.
    :param float beta_tolerance:
        Maximum beta range within one merged layer. Defaults to
        ``delta_tolerance``.
    :returns:
        Simplified C-contiguous optical profile.
    :rtype: numpy.ndarray
    :raises ValueError:
        If the profile or tolerances are invalid.
    """
    return stratify_profile(
        profile, delta_tolerance, beta_tolerance
    ).values


def _require_native_optics():
    if not HAS_CPP_ACCEL or not hasattr(
        _CTRcalc_cpp, "solve_layered_electric_field"
    ):
        raise RuntimeError(
            "The native CTR extension with electric-field support is required."
        )


def _readonly_contiguous(value):
    array = np.ascontiguousarray(value)
    array.flags.writeable = False
    return array


def _validated_boundaries(profile, boundaries):
    if boundaries is None:
        return profile_boundaries(profile)
    boundaries = np.asarray(boundaries, dtype=np.float64)
    if boundaries.ndim != 1 or len(boundaries) != len(profile) - 1:
        raise ValueError("boundaries must be a one-dimensional (N - 1) array.")
    if not np.all(np.isfinite(boundaries)) or not np.all(
        np.diff(boundaries) > 0.0
    ):
        raise ValueError("boundaries must be finite and strictly increasing.")
    if not np.all(profile[:-1, 0] < boundaries) or not np.all(
        boundaries < profile[1:, 0]
    ):
        raise ValueError("each boundary must lie between adjacent layer centers.")
    return np.ascontiguousarray(boundaries)


def _layered_solver_inputs(profile, energy_eV, alpha, polarization, boundaries):
    _require_native_optics()
    profile = np.asarray(profile, dtype=np.float64)
    if profile.ndim != 2 or profile.shape[1] != 3 or len(profile) < 2:
        raise ValueError("profile must be an (N, 3) array with at least two rows.")
    if not np.all(np.isfinite(profile)) or not np.all(np.diff(profile[:, 0]) > 0.0):
        raise ValueError("profile values must be finite with increasing z.")
    boundaries = _validated_boundaries(profile, boundaries)
    if not np.isfinite(energy_eV) or energy_eV <= 0.0:
        raise ValueError("energy_eV must be finite and positive.")
    alpha_array = np.asarray(alpha, dtype=np.float64)
    if alpha_array.size == 0 or not np.all(np.isfinite(alpha_array)):
        raise ValueError("alpha must contain finite angle values.")
    if np.any(alpha_array <= 0.0) or np.any(alpha_array > 0.5 * np.pi):
        raise ValueError("alpha must contain values in (0, pi/2] radians.")
    if polarization not in {"s", "p"}:
        raise ValueError("polarization must be 's' or 'p'.")

    wavelength = HC_KEV_ANGSTROM / (energy_eV * 1e-3)
    k0 = 2.0 * np.pi / wavelength
    angles = np.ascontiguousarray(np.atleast_1d(alpha_array).ravel())
    n = np.ascontiguousarray(
        (1.0 - profile[:, 1] - 1j * profile[:, 2])[::-1]
    )
    z_interfaces = np.ascontiguousarray(boundaries[::-1])
    return n, z_interfaces, k0, angles, alpha_array.shape


def solve_electric_field(
    profile,
    energy_eV,
    alpha,
    polarization="s",
    boundaries=None,
    *,
    slab_skip_rtol=None,
    periodic_layers=0,
):
    """Solve the layered electric field with Renaud signed wavevectors.

    The profile is ordered from substrate to ambient. Returned optical media
    are ordered from ambient to substrate. Angles are glancing angles in
    radians, and ``kz`` is the negative-root Renaud wavevector in
    ``Angstrom^-1``. Field sampling is deliberately separate; use
    :func:`sample_electric_field` when values at particular depths are needed.

    A real local angle in an absorbing incident medium fixes a complex
    tangential wave number. The outgoing wave is continued from real
    tangential momentum at fixed real part. This selects forward propagation
    below the tangential critical momentum and decay into the sample above it.
    Such an inhomogeneous propagating wave can grow along the surface normal
    even though both materials absorb.

    :param int periodic_layers: Number of finite substrate-side slabs per repeat.
    :param numpy.ndarray profile:
        ``(N, 3)`` optical profile with z in Angstrom, delta, and beta.
    :param float energy_eV:
        X-ray photon energy in eV.
    :param float or numpy.ndarray alpha:
        Glancing angle or broadcastable angle array in radians.
    :param str polarization:
        ``"s"`` or ``"p"``.
    :param numpy.ndarray boundaries:
        Optional ``N - 1`` interfaces in Angstrom, ordered substrate to
        ambient.
    :returns:
        Immutable per-medium electric-field amplitudes.
    :rtype: LayeredElectricField
    :param slab_skip_rtol: Override the current relative slab-merging tolerance.
        Fields are returned at every original interface, using the effective index.
    """
    n, z_interfaces, k0, angles, angle_shape = _layered_solver_inputs(
        profile, energy_eV, alpha, polarization, boundaries
    )
    n = _effective_indices(n, _slab_rtol(slab_skip_rtol))
    return _field_from_inputs(n, z_interfaces, k0, angles, angle_shape, polarization,
                              periodic_layers)


def _effective_indices(n, rtol, widths=None):
    """Keep both media of each finite-width analytic interface fixed."""
    if not rtol:
        return n
    if widths is None or not np.any(widths):
        return _CTRcalc_cpp.effective_refractive_indices(n, rtol)
    cuts = np.flatnonzero(widths[::-1]) + 1
    return np.concatenate(
        [
            _CTRcalc_cpp.effective_refractive_indices(part, rtol)
            for part in np.split(n, cuts)
        ]
    )


def _field_from_inputs(n, z_interfaces, k0, angles, angle_shape, polarization,
                       periodic_layers=0):
    result = _CTRcalc_cpp.solve_layered_electric_field(
        n, z_interfaces, k0, angles, polarization, get_ctr_threads(),
        **({"periodic_layers": periodic_layers} if periodic_layers else {}),
    )
    (
        kz,
        A_plus,
        A_minus,
        A_plus_over_kz,
        A_minus_over_kz,
        z_reference,
        r_S,
        t_S,
    ) = result[:8]
    multiplier = None
    if periodic_layers:
        multiplier = _readonly_contiguous(result[8].reshape(angle_shape))
    if not angle_shape:
        kz = kz[:, 0]
        A_plus = A_plus[:, 0]
        A_minus = A_minus[:, 0]
        A_plus_over_kz = A_plus_over_kz[:, 0]
        A_minus_over_kz = A_minus_over_kz[:, 0]
        r_S = complex(r_S[0])
        t_S = complex(t_S[0])
    else:
        field_shape = (len(n),) + angle_shape
        kz = kz.reshape(field_shape)
        A_plus = A_plus.reshape(field_shape)
        A_minus = A_minus.reshape(field_shape)
        A_plus_over_kz = A_plus_over_kz.reshape(field_shape)
        A_minus_over_kz = A_minus_over_kz.reshape(field_shape)
        r_S = _readonly_contiguous(r_S.reshape(angle_shape))
        t_S = _readonly_contiguous(t_S.reshape(angle_shape))
    return LayeredElectricField(
        z_interfaces=_readonly_contiguous(z_interfaces),
        z_reference=_readonly_contiguous(z_reference),
        n=_readonly_contiguous(n),
        kz=_readonly_contiguous(kz),
        A_plus=_readonly_contiguous(A_plus),
        A_minus=_readonly_contiguous(A_minus),
        r_S=r_S,
        t_S=t_S,
        polarization=polarization,
        angle_shape=angle_shape,
        periodic_layers=periodic_layers,
        bloch_multiplier=multiplier,
        _A_plus_over_kz=_readonly_contiguous(A_plus_over_kz),
        _A_minus_over_kz=_readonly_contiguous(A_minus_over_kz),
    )


def sample_electric_field(field, z):
    """Sample a prepared layered tangential electric field at arbitrary depths.

    :param LayeredElectricField field:
        Field returned by :func:`solve_electric_field`.
    :param float or numpy.ndarray z:
        Positions in Angstrom. The returned shape is ``z.shape`` followed by
        the field's incidence-angle shape.
    :returns:
        Complex tangential electric-field amplitude. For ``s`` this is
        ``E_s``. For ``p`` it is the tangential component normalized by the
        incident vacuum factor ``sin(alpha)``; the upward branch sign implied
        by the right-handed Renaud basis is included.
    :rtype: complex or numpy.ndarray
    """
    _require_native_optics()
    if not isinstance(field, LayeredElectricField):
        raise TypeError("field must be a LayeredElectricField.")
    z_array = np.asarray(z, dtype=np.float64)
    if z_array.size == 0 or not np.all(np.isfinite(z_array)):
        raise ValueError("z must contain finite positions.")
    z_shape = z_array.shape
    z_flat = np.ascontiguousarray(np.atleast_1d(z_array).ravel())
    points = int(np.prod(field.angle_shape, dtype=np.intp)) if field.angle_shape else 1
    kz = np.ascontiguousarray(field.kz.reshape(len(field.n), points))
    A_plus = np.ascontiguousarray(field.A_plus.reshape(len(field.n), points))
    A_minus = np.ascontiguousarray(field.A_minus.reshape(len(field.n), points))
    if field.periodic_layers:
        bottom = field.z_interfaces[-1]
        period = field.z_interfaces[-1-field.periodic_layers] - bottom
        repeats = np.maximum(0., np.ceil((bottom - z_flat) / period))
        z_flat = z_flat + repeats * period
    E, _ = _CTRcalc_cpp.sample_layered_electric_field(
        kz,
        A_plus,
        A_minus,
        field.z_reference,
        field.z_interfaces,
        z_flat,
        field.polarization,
    )
    if field.periodic_layers:
        E *= np.asarray(field.bloch_multiplier).reshape(1, -1) ** repeats[:, None]
    result = E.reshape(z_shape + field.angle_shape)
    if result.ndim == 0:
        return complex(result)
    return result


def _specular_reflection(
    profile, energy_eV, alpha, polarization, boundaries=None, *, slab_skip_rtol=None,
    periodic_layers=0,
):
    """Return complex surface reflection at glancing angles in radians."""
    n, z_interfaces, k0, angles, shape = _layered_solver_inputs(
        profile, energy_eV, alpha, polarization, boundaries
    )
    if periodic_layers:
        n = _effective_indices(n, _slab_rtol(slab_skip_rtol))
    reflection = _CTRcalc_cpp.solve_layered_reflection(
        n, z_interfaces, k0, angles, polarization, get_ctr_threads(),
        _slab_rtol(slab_skip_rtol),
        **({"periodic_layers": periodic_layers} if periodic_layers else {}),
    )
    if not shape:
        return complex(reflection[0])
    return _readonly_contiguous(reflection.reshape(shape))
