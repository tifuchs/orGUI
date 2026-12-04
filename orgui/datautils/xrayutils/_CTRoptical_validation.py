"""Check a slab-only specular fit against atomistic DWBA on the edited optics."""

import copy
from dataclasses import dataclass, replace

import numpy as np

from .CTRdwba import _PreparedGeometry
from .CTRplotutil import CTRCollection
from ._CTRincoherent_dwba import _phase_to, _regrid_model, _shared_grid
from ._CTRoptical_snapshot import _with_frozen_water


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


def _prepare(crystal, grid, alpha, pol):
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


def _full_channel(groups, alpha, pol):
    alpha = np.asarray(alpha, dtype=float)
    full = np.zeros(alpha.shape)
    for source, (group, edited_common, rendered) in groups:
        shared = source.optical_reference == "shared"
        if shared:
            edges = np.concatenate([s.total.boundaries for s in rendered])
            common_grid = _shared_grid(edited_common, edges)
        else:
            common_grid = edited_common
        common = _prepare(source.common_crystal, common_grid, alpha, pol)
        coherent_mean = (
            source.common_crystal.dwba.evaluate_prepared(common) if shared else None
        )
        amp_sum = np.zeros(alpha.shape, dtype=complex)
        intensity = np.zeros(alpha.shape)
        for original, edited in zip(source.states, rendered, strict=True):
            native = original.crystal.dwba
            grid = common_grid if shared else edited.total
            prep = _prepare(original.crystal, grid, alpha, pol)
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
                field = result.total_amplitude * phase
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
        freeze_model(source, domain_id=model.domain_id).source_fingerprint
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
        lambda alpha, polarization: _full_channel(groups, alpha, polarization)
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
