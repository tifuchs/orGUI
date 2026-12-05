"""Check a slab-only specular fit against atomistic DWBA on the edited optics."""

import copy
import hashlib
from dataclasses import dataclass, replace

import numpy as np

from .CTRdwba import _PreparedGeometry
from .CTRplotutil import CTRCollection
from ._CTRincoherent_dwba import _phase_to, _regrid_model, _shared_grid
from ._CTRoptical_liquid import LiquidDisplacement, _remaining
from ._CTRoptical_snapshot import _with_frozen_water
from ._CTRwater import _excess, _factors, _integration_breaks, _parameters
from ._CTRwater_analytic import (
    _AnalyticWaterReference,
    _local_water_amplitude,
    _water_contrast,
)
from ._CTRwater_continuous import _WaterReference


@dataclass(frozen=True)
class OpticalWindowCheck:
    """One measured rod with absolute predictions and an accepted low-L prefix."""

    ctr: object
    optical: np.ndarray
    dwba: np.ndarray
    difference_sigma: np.ndarray
    accepted: np.ndarray

    @property
    def delta_chi2(self):
        """Return optical minus DWBA chi-square on accepted points."""
        take = self.accepted
        data, err = self.ctr.sfI[take], self.ctr.err[take]
        weight = np.broadcast_to(self.ctr.weight, self.ctr.l.shape)[take]
        return float(
            np.sum(
                weight
                * (
                    ((self.optical[take] - data) / err) ** 2
                    - ((self.dwba[take] - data) / err) ** 2
                )
            )
        )


@dataclass(frozen=True)
class OpticalValidation:
    """Results of comparing two absolute-reflectivity predictions."""

    rods: tuple

    def selected_measurements(self):
        """Copy accepted points and their aligned metadata into a CTRCollection."""
        selected = []
        for check in self.rods:
            if np.any(check.accepted):
                rod = copy.deepcopy(check.ctr)
                rod._select_points(check.accepted)
                selected.append(rod)
        return CTRCollection(selected)


def _at(profile, centers):
    return profile.values[np.searchsorted(profile.boundaries, centers), 1:]


def _edited_water_reference(base, grid, baseline, atomic):
    """Superimpose fitted optical contrast on the original DWBA water reference."""
    reference = base.continuous
    overlay = grid.values[:, 1:] - _at(baseline, grid.z)
    if not np.any(overlay):
        return atomic, base
    atomic = _regrid_model(atomic, base, grid.z)
    if isinstance(reference, _AnalyticWaterReference) and not reference.sigma:
        return atomic, _with_frozen_water(base, grid, atomic)
    # Preserve native smooth fields: only the fitted change is stepwise.
    values = np.column_stack((grid.z, _at(base, grid.z) + overlay))
    grid = replace(grid, values=values)
    key = hashlib.blake2b(reference.fingerprint, digest_size=32)
    key.update(grid.boundaries.tobytes())
    key.update(values.tobytes())
    options = dict(
        values=values,
        boundaries=grid.boundaries,
        shares=atomic.reference_shares[:, ::-1],
        fingerprint=key.digest(),
    )
    if isinstance(reference, _WaterReference):
        options["optical_overlay"] = overlay[:, 0] + 1j * overlay[:, 1]
    elif isinstance(reference, _AnalyticWaterReference):
        widths = np.zeros(len(grid.boundaries))
        indices = np.searchsorted(grid.boundaries, reference.centers)
        if not np.array_equal(grid.boundaries[indices], reference.centers):
            raise ValueError("The edited grid must retain the water onset planes")
        widths[indices] = reference.sigma
        options["widths"] = widths
    else:
        raise TypeError("Unknown continuous optical reference")
    return atomic, replace(grid, continuous=replace(reference, **options))


def _prepare(crystal, grid, alpha, pol, baseline=None):
    native = crystal.dwba
    ell = native._l_from_glancing(0, 0, alpha, alpha)
    zeros = np.zeros(alpha.size)
    geometry = _PreparedGeometry(
        alpha.shape,
        alpha.ndim == 0,
        np.vstack((zeros, zeros, ell.ravel())),
        alpha.ravel(),
        alpha.ravel(),
        None,
    )
    _, atomic, base = native._atomic_model_snapshot()
    if base.continuous is not None and baseline is not None:
        atomic, grid = _edited_water_reference(base, grid, baseline, atomic)
    else:
        atomic = _regrid_model(atomic, base, grid.z)
        grid = _with_frozen_water(base, grid, atomic)
    return native._prepare_explicit(
        geometry, native._reference(grid), atomic, pol, pol, 1e-7, 1e-8
    )


def _planar_contrast(native, prepared, optical_difference):
    """Use the native planar-reference integral on a signed delta/beta profile."""
    if not np.any(optical_difference):
        return 0.0
    atomic = prepared._atomic_model
    shares = np.zeros_like(atomic.reference_shares)
    shares[0] = optical_difference[::-1]
    # Evaluate only the planar term from the paired atomic/reference kernel.
    # Its input shares are absolute optical constants in ambient-first order.
    trial = replace(prepared, _atomic_model=replace(atomic, reference_shares=shares))
    records = native._live_records()
    packed = native._pack_atomic_records(trial, records)
    _, planar = native._evaluate_raw(trial, records, packed, "semi_infinite", 0.0)
    return planar.sum(axis=0).reshape(prepared.shape)


class _MaskedWater:
    """Quadrature of localized water on its own coordinate, including delta sheets."""

    def __init__(self, water, sigma, max_q):
        self.local = copy.copy(water)
        self.local._placements = None
        self.onset = self.local.reference_position
        self.sigma = sigma
        self.bulk = water.bulk_density
        self.low, self.high = self.local.transition_extent()
        self.low = min(self.low, self.onset - 20 * sigma)
        self.high = max(self.high, self.onset + 20 * sigma)
        self.max_panel = 8.0 / max(8.0, max_q)
        z, d, s, b, a = _parameters(water)
        terms = _factors(water)
        if water.type == "layered":
            # Broad later layers may reach below the first molecular center.
            largest_width = np.sqrt(s * s + 2 * max(v for _, v in terms))
            self.low = min(self.low, z - 12 * largest_width - 36 * b * b / d)
        self.breaks = np.r_[
            self.onset, _integration_breaks(self.local, self.low, self.high)
        ]
        self.nodes, self.weights = np.polynomial.legendre.leggauss(12)
        self.sheet = 0j
        self.sheet_z = z
        self.gaussians = []
        if s == 0:
            # Distributions cannot be point sampled. Remove the first/adsorbed
            # layer from the sampled model and restore its form-factor terms.
            if water.type == "layered":
                amount = water.pw * d * a
                self.local.basis = self.local.basis.copy()
                self.local.basis[4] = 0.0
            else:
                amount, _ = _excess(water, s, a)
                self.local.adsorption = False
            for c, v in terms:
                if v == 0:
                    self.sheet += amount * c
                elif amount:
                    self.gaussians.append((amount * c / np.sqrt(4 * np.pi * v), v))

    def quadrature(self, edges, blocked):
        """Return relative positions and complex integrated excluded electrons/Å²."""
        from scipy.special import expit

        # The cap is piecewise occupied on the edited frame. Clip first so a
        # long slab or a distant cap does not generate unneeded integration panels.
        occupied = np.flatnonzero(blocked)
        lo = max(self.low, edges[occupied[0]])
        hi = min(self.high, edges[occupied[-1] + 1])
        cuts = np.r_[self.breaks, edges[1:-1]]
        positions = np.empty(0)
        masses = np.empty(0, complex)
        if hi > lo:
            panels = int(np.ceil((hi - lo) / self.max_panel))
            cuts = np.unique(
                np.r_[np.linspace(lo, hi, panels + 1), cuts[(lo < cuts) & (cuts < hi)]]
            )
            centers = (cuts[:-1] + cuts[1:]) / 2
            coverage = blocked[np.searchsorted(edges, centers) - 1]
            take = coverage > 0
            radii = np.diff(cuts)[take, None] / 2
            zz = centers[take, None] + radii * self.nodes
            residual = self.local.zDensity_G(zz, 0, 0)
            for coef, v in self.gaussians:
                residual += coef * np.exp(-((zz - self.sheet_z) ** 2) / (4 * v))
            fraction = (
                expit(np.pi * (zz - self.onset) / (np.sqrt(3) * self.sigma))
                if self.sigma
                else zz > self.onset
            )
            residual -= self.bulk * fraction
            positions = zz.ravel() - self.onset
            masses = (residual * coverage[take, None] * radii * self.weights).ravel()
        if self.sheet:
            # A sharp boundary through a zero-width sheet takes the symmetric
            # Gaussian limit, with half the sheet in either neighboring slab.
            padded = np.r_[0.0, blocked, 0.0]
            left, right = (
                np.searchsorted(edges, self.sheet_z, side=side)
                for side in ("left", "right")
            )
            positions = np.r_[positions, self.sheet_z - self.onset]
            masses = np.r_[masses, self.sheet * (padded[left] + padded[right]) / 2]
        return positions, masses

    @staticmethod
    def transform(q, quadratures):
        result = np.zeros_like(q)
        for j, (positions, masses) in enumerate(quadratures):
            # Limit temporary Fourier arrays for long high-resolution scans.
            for start in range(0, len(positions), 256):
                section = slice(start, start + 256)
                phase = np.exp(1j * positions[section, None] * q[j])
                result[j] += np.sum(masses[section, None] * phase, axis=0)
        return result


def _molecular_edit(model, state, native, prepared, mask_edges=None):
    """Translate the localized water contrast, then remove its excluded part."""
    spec = prepared.reference.continuous
    if model is None or not isinstance(spec, _AnalyticWaterReference):
        return 0.0
    growth = tuple(model._attached_water_growth(state))
    liquid = LiquidDisplacement(state, model.modifiers.values())
    if (
        not growth
        and not liquid.masks
        and not any(c.masks for c in liquid.columns.values())
    ):
        return 0.0
    record = native._live_records()[spec.water_index]
    if record.component_weight == 0:
        return 0.0
    residual = spec.probabilities.copy()
    moved_heights, moved_weights = [], []
    distributions = {
        top: (shifts, probabilities) for top, _, shifts, probabilities in growth
    }
    # An exactly contrast-matched cap can reuse the original optical fields;
    # its geometric edges still delimit excluded molecular water.
    edges = prepared.reference.profile.boundaries if mask_edges is None else mask_edges
    global_remaining = _remaining(liquid.masks, edges)[1:-1]
    masked = None
    excluded_heights, excluded_weights, quadratures = [], [], []

    def remove_excluded(height, weight, remaining):
        nonlocal masked
        if np.all(remaining == 1) or weight == 0:
            return
        if masked is None:
            max_q = np.max(abs(prepared.field_i.kz)) + np.max(abs(prepared.field_f.kz))
            masked = _MaskedWater(record.cell, spec.sigma, max_q)
        excluded_heights.append(height)
        excluded_weights.append(weight)
        quadratures.append(masked.quadrature(edges - height, 1 - remaining))

    for top, column in liquid.columns.items():
        i = state.water.placement_index(top)
        fraction = column.weight / record.component_weight
        residual[i] -= fraction
        shifts, probabilities = distributions.get(
            top, (np.array([0.0]), np.array([1.0]))
        )
        available = global_remaining * _remaining(column.masks, edges)[1:-1]
        for height, p in zip(spec.heights[i] + shifts, fraction * probabilities):
            moved_heights.append(height)
            moved_weights.append(p)
            remove_excluded(height, p, available)
    if np.any(residual < -1e-10):
        raise ValueError("Growing area exceeds its attached water terrace")
    retained = residual > 0
    heights = np.r_[spec.heights[retained], moved_heights]
    probabilities = np.r_[residual[retained], moved_weights]
    for height, p in zip(spec.heights[retained], residual[retained]):
        remove_excluded(height, p, global_remaining)
    correction = 0.0
    if masked is not None:
        excluded = replace(
            spec,
            centers=masked.onset + np.asarray(excluded_heights),
            probabilities=np.asarray(excluded_weights),
        )
        correction = (
            -prepared.reference_area
            * record.component_weight
            * _local_water_amplitude(
                prepared,
                excluded,
                np.flatnonzero(prepared.is_specular),
                lambda q: masked.transform(q, quadratures),
            )
        )
    if not growth:
        return correction
    water = copy.copy(record.cell)
    water._placements = heights, probabilities
    shifted_reference = replace(
        spec,
        heights=heights,
        centers=water.reference_position + heights,
        probabilities=probabilities,
    )
    shifted = replace(
        prepared, reference=replace(prepared.reference, continuous=shifted_reference)
    )
    return (
        correction
        + _water_contrast(shifted, replace(record, cell=water), spec.water_index)
        - _water_contrast(prepared, record, spec.water_index)
    )


def _full_channel(groups, alpha, pol, model=None):
    alpha = np.asarray(alpha, dtype=float)
    full = np.zeros(alpha.shape)
    for source, (group, edited_common, rendered) in groups:
        shared = source.optical_reference == "shared"
        if shared:
            edges = np.concatenate([s.propagation.boundaries for s in rendered])
            common_grid = _shared_grid(edited_common, edges)
        else:
            common_grid = edited_common
        common = _prepare(source.common_crystal, common_grid, alpha, pol, group.common)
        coherent_mean = (
            source.common_crystal.dwba.evaluate_prepared(common) if shared else None
        )
        if shared and common.reference.continuous is not None:
            # A bare bounded crystal uses its native coherent averaged material.
            # Its conditional molecular edits see these same common fields.
            # The ensemble wrapper rejects shared wet fields at snapshot time.
            field = coherent_mean.total_amplitude.copy()
            if (
                model is not None
                and model.modifiers
                and isinstance(common.reference.continuous, _AnalyticWaterReference)
            ):
                for original, state, edited in zip(
                    source.states, group.states, rendered, strict=True
                ):
                    native = original.crystal.dwba
                    _, local_atomic, local_base = native._atomic_model_snapshot()
                    grid = common.reference.profile
                    local_atomic = _regrid_model(local_atomic, local_base, grid.z)
                    local_water = replace(
                        local_base.continuous,
                        values=grid.values,
                        boundaries=grid.boundaries,
                    )
                    local = replace(
                        common,
                        _atomic_model=local_atomic,
                        reference=replace(common.reference, continuous=local_water),
                    )
                    moved = _molecular_edit(
                        model, state, native, local, edited.total.boundaries
                    )
                    field += (
                        original.probability * coherent_mean.amplitude_prefactor * moved
                    )
            full += source.probability * abs(field) ** 2
            continue
        amp_sum = np.zeros(alpha.shape, dtype=complex)
        intensity = np.zeros(alpha.shape)
        for original, edited, state in zip(
            source.states, rendered, group.states, strict=True
        ):
            native = original.crystal.dwba
            grid = common_grid if shared else edited.propagation
            if original.crystal is source.common_crystal and grid is common_grid:
                prep = common
            else:
                prep = _prepare(original.crystal, grid, alpha, pol, edited.baseline)
            result = native.evaluate_prepared(prep)
            phase = _phase_to(prep, common)
            if shared:
                local_extra = _at(edited.total, grid.z) - _at(edited.baseline, grid.z)
                common_extra = _at(edited_common, grid.z) - _at(group.common, grid.z)
                smooth = _planar_contrast(native, prep, local_extra - common_extra)
                field = (
                    coherent_mean.unperturbed_amplitude
                    + coherent_mean.amplitude_prefactor
                    * ((result.F_atomic + smooth) * phase - coherent_mean.F_reference)
                )
            else:
                moved = _molecular_edit(
                    model, state, native, prep, edited.total.boundaries
                )
                field = (
                    result.total_amplitude + result.amplitude_prefactor * moved
                ) * phase
            amp_sum += original.probability * field
            intensity += original.probability * abs(field) ** 2
        coherent = coherent_mean.field_intensity if shared else abs(amp_sum) ** 2
        fraction = source.incoherent_fraction
        full += source.probability * ((1 - fraction) * coherent + fraction * intensity)
    return full


def validate_dwba(
    model, source, measurements, *, sigma_limit=0.25, resolution=None, calculation=None
):
    """Compare full DWBA and optical R using identical measurement reductions.

    :param source: CTR forward model at the original fitted parameters.
    :param measurements: Specular CTRCollection with absolute R and errorR.
    :param sigma_limit: Maximum absolute difference in units of errorR.
    :param resolution: Optional resolution supported by the optical optimizer.
    :returns: Curves, signed discrepancies and contiguous low-L selections.
    """
    from .CTRopt import CTROptimizer
    from ._CTRoptical_snapshot import _source_groups, freeze_model

    if not np.isfinite(sigma_limit) or sigma_limit < 0:
        raise ValueError("sigma_limit must be finite and nonnegative")
    if (
        freeze_model(
            source, domain_id=model.domain_id, water_slice_width=model.water_slice_width
        ).source_fingerprint
        != model.snapshot.source_fingerprint
    ):
        raise ValueError("DWBA validation requires the original fitted CTR model")
    fit = CTROptimizer(model, measurements)
    if resolution is not None:
        fit.set_resolution(resolution, calculation=calculation)
    fit.prepareFit()
    groups = tuple(
        zip(
            _source_groups(source, domain_id=model.domain_id),
            fit.model._rendered_groups(),
            strict=True,
        )
    )
    optical = fit._optical_predictions()
    full = fit._optical_predictions(
        lambda alpha, polarization: _full_channel(
            groups, alpha, polarization, fit.model
        )
    )
    checks = []
    for ctr, fast, dwba in zip(fit.CTRs, optical, full, strict=True):
        delta = (fast - dwba) / ctr.err
        if not np.all(np.isfinite(delta)):
            raise ValueError("Nonfinite optical/DWBA comparison")
        failed = np.abs(delta) > sigma_limit
        accepted = ctr.l < np.min(ctr.l[failed]) if np.any(failed) else ~failed
        checks.append(OpticalWindowCheck(ctr, fast, dwba, delta, accepted))
    return OpticalValidation(tuple(checks))
