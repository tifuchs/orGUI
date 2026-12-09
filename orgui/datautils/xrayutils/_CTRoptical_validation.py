"""Compare optical XRR and native specular DWBA on one measurement grid."""

import copy
from dataclasses import dataclass

import numpy as np

from .CTRplotutil import CTRCollection


@dataclass(frozen=True)
class OpticalWindowCheck:
    """One rod with predictions in measurement units and an accepted low-L prefix."""

    ctr: object
    optical: np.ndarray
    dwba: np.ndarray
    difference_sigma: np.ndarray
    accepted: np.ndarray
    scale: float = 1.0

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
    """Results of comparing optical and full DWBA reflectivity."""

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


def _modifier_values(model):
    """Content of optical edits, including placement and molecular exclusion."""
    return [
        (type(edit), edit.name, tuple(edit.basis), getattr(edit, "anchor", None),
         getattr(edit, "material", None), getattr(edit, "volume_fraction", None))
        for edit in model.modifiers.values()
    ]


def validate_dwba(
    model, source, measurements, *, sigma_limit=0.25, resolution=None, calculation=None,
    scale_policy=None, _owned=False,
):
    """Compare full DWBA and optical R using identical measurement reductions.

    :param source: CTR forward model at the original fitted parameters.
    :param measurements: Specular CTRCollection with R and errors in matching units.
    :param sigma_limit: Maximum absolute difference in units of errorR.
    :param resolution: Optional resolution supported by the optical optimizer.
    :param scale_policy: Optimizer scale policy mapping. The default uses
        absolute R. For fitted scales, minimize weighted chi-square against
        full DWBA on all supplied points and apply that scale to both curves.
    :returns: Curves, signed discrepancies and contiguous low-L selections.
    """
    from .CTRopt import CTROptimizer
    from ._CTRoptical_snapshot import freeze_model

    if not np.isfinite(sigma_limit) or sigma_limit < 0:
        raise ValueError("sigma_limit must be finite and nonnegative")
    if not _owned:
        if getattr(model, "_crystal_profile", False):
            owner = getattr(source, "coherent_model", source).dwba.profile
            current = owner.freeze(source, domain_id=model.domain_id)
            if (
                model.slice_width != current.slice_width
                or model.water_slice_width != current.water_slice_width
                or model._use_native_baseline != current._use_native_baseline
                or _modifier_values(current) != _modifier_values(model)
            ):
                raise ValueError(
                    "The frozen optical edits differ from the owning crystal"
                )
            snapshot = current.snapshot
        else:
            snapshot = freeze_model(
                source,
                domain_id=model.domain_id,
                water_slice_width=model.water_slice_width,
            )
        if snapshot.source_fingerprint != model.snapshot.source_fingerprint:
            raise ValueError("DWBA validation requires the original fitted CTR model")
    fit = CTROptimizer(model, measurements)
    if resolution is not None:
        fit.set_resolution(resolution, calculation=calculation)
    fit.prepareFit()
    # prepareFit publishes the reduced optical R with the default unit scale.
    optical = fit.calculated_CTRs
    if scale_policy is not None:
        fit.set_scale_policies(scale_policy)
    if not _owned and not getattr(model, "_crystal_profile", False):
        # The compatibility evaluator can have independent fit parameters.
        # Replay them on a private crystal and call exactly the public DWBA path.
        source = copy.deepcopy(source)
        crystal = getattr(source, "coherent_model", source)
        owner = crystal.dwba.profile
        owner.water_slice_width = model.water_slice_width
        owner.slice_width = model.slice_width
        owner.water_solver = "native" if model._use_native_baseline else "slab"
        owner.modifiers.clear()
        owner.modifiers.update(copy.deepcopy(model.modifiers))

    def channel(alpha, polarization):
        return source.dwba.evaluate_from_glancing(
            0, 0, alpha, alpha, polarization_i=polarization,
            polarization_f=polarization, domain_id=model.domain_id,
        ).reflectivity

    full = fit._scaled_calculations(optical_channel=channel)
    checks = []
    for optical_rod, reference in zip(optical, full, strict=True):
        ctr = reference.values.ctr
        fast = reference.scale * optical_rod.sfI
        dwba = reference.scaled_prediction
        delta = (fast - dwba) / ctr.err
        if not np.all(np.isfinite(delta)):
            raise ValueError("Nonfinite optical/DWBA comparison")
        failed = np.abs(delta) > sigma_limit
        accepted = ctr.l < np.min(ctr.l[failed]) if np.any(failed) else ~failed
        checks.append(
            OpticalWindowCheck(ctr, fast, dwba, delta, accepted, reference.scale)
        )
    return OpticalValidation(tuple(checks))
