"""Layered XRR on a synthetic crystal, with separate scan and trial workloads."""

import numpy as np

from orgui.datautils.xrayutils import CTRoptics, CTRplotutil, ctr_fitting
from orgui.datautils.xrayutils.CTRcalc import SXRDCrystal
from orgui.datautils.xrayutils.CTRfilm import Film
from orgui.datautils.xrayutils.CTRopt import CTROptimizer
from orgui.datautils.xrayutils.CTRuc import UnitCell

from .runner import Case, Group


def _crystal(*, fit=False):
    """Make an idealized film with rough optical growth, lengths in Å."""
    bulk = UnitCell([3.0, 3.0, 4.0], [90.0] * 3)
    bulk.addAtom("C", [0.17, 0.23, 0.31], 0.18, 0.37, 1.0)
    bulk.addAtom("O", [0.61, 0.47, 0.72], 0.12, 0.29, 1.0)
    cell = UnitCell([3.0, 3.0, 4.0], [90.0] * 3)
    cell.addAtom("Ni", [0.0, 0.0, 0.0], 0.1, 0.1, 1.0)
    crystal = SXRDCrystal(bulk, Film(cell, width_layers=16, name="film"))
    crystal.setEnergy(10000.0)  # eV
    profile = crystal.dwba.profile
    profile.slab_size = 0.125
    growth = profile.augment_film("film", extension=12.0, extension_roughness=2.0)
    if fit:
        growth.addFitParameter("extension", limits=(8.0, 16.0))
    return crystal


def _scope(threads=1, skip=0.):
    return ctr_fitting(
        threads, max_cache_bytes=0, dwba_cache_bytes=0, slab_skip_rtol=skip,
    )


def _scan(*, frozen, repeat):
    def _setup(stack):
        stack.enter_context(_scope())
        crystal = _crystal()
        predict = (crystal.dwba.profile.freeze().reflectivity
                   if frozen else crystal.specular_reflectivity)
        alpha = np.linspace(0.001, 0.028, 128)
        if repeat:
            return lambda i: predict(alpha)
        return lambda i: predict(alpha + i * 1e-8)

    return _setup


def _solver(threads, *, fields=False, skip=0.0):
    def _setup(stack):
        stack.enter_context(_scope(threads, skip))
        model = _crystal().dwba.profile.freeze()
        profile = model.stratified_optical_profile()
        alpha = np.linspace(0.001, 0.028, 512)

        def _run(i):
            # Call the solvers directly so each call propagates the same grid.
            if fields:
                amplitude = CTRoptics.solve_electric_field(
                    profile.values, model.energy_eV, alpha,
                    boundaries=profile.boundaries,
                    periodic_layers=profile.periodic_layers,
                ).r_S
            else:
                amplitude = profile.reflection_amplitude(model.energy_eV, alpha)
            return np.abs(amplitude) ** 2

        return _run

    return _setup


def evaluation():
    """Compare live and frozen scans, then isolate the layered propagation."""
    for repeat, label in ((False, "New angle grid"), (True, "Repeated angle grid")):
        yield Group(f"{label}, 128 angles", [
            Case("Live crystal", _scan(frozen=False, repeat=repeat)),
            Case("Frozen profile", _scan(frozen=True, repeat=repeat)),
        ], calls=8, atol=1e-13)
    yield Group("Propagation only, 512 angles", [
        Case("All fields, 1 thread", _solver(1, fields=True)),
        Case("Reflection only, 1 thread", _solver(1)),
        Case("Reflection only, 2 threads", _solver(2)),
        Case("Reflection only, 4 threads", _solver(4)),
        Case("Reflection only, 1 thread, rtol 0.001",
             _solver(1, skip=1e-3), approximate=True),
    ], calls=2, atol=1e-13)


def _measurements(crystal, fractions, points):
    """Simulate equal-angle 00L measurements at the initial extension."""
    model = crystal.dwba.profile.freeze()
    ell = np.linspace(0.015, 0.18, points)
    alpha = np.arcsin(ell * model.reference_001[2] / (2 * model.ambient_wave_number))
    for fraction in fractions:
        values = fraction * model.reflectivity(alpha, "s")
        values += (1.0 - fraction) * model.reflectivity(alpha, "p")
        reduction = CTRplotutil.MeasurementReduction(
            "reflectivity", CTRplotutil.PolarizationReduction(fraction, "unanalysed")
        )
        yield CTRplotutil.CTR(
            (0, 0), ell, values, np.full(points, 0.01), reduction=reduction,
            scan_geometry=CTRplotutil.CTRScanGeometry("eq"),
        )


def _fit(crystal, rods):
    fit = CTROptimizer(crystal, CTRplotutil.CTRCollection(rods), calculation="xrr")
    fit.prepareFit()
    return fit


def _trial(i):
    return [11.0 + 0.25 * (i % 9)]


def _prediction(threads, *, rebuild=False, skip=0.0):
    def _setup(stack):
        crystal = _crystal(fit=True)
        rods = list(_measurements(crystal, [1.0], 256))
        stack.enter_context(_scope(threads, skip))
        fit = _fit(crystal, rods)

        def _run(i):
            if rebuild:
                fit.set_parameters(_trial(i))
                # prepareFit publishes a prediction. Avoid a second evaluation.
                fit.prepareFit()
                return fit.calculated_CTRs[0].sfI
            return fit.flat_prediction(_trial(i))

        return _run

    return _setup


def _residuals(*, joint):
    def _setup(stack):
        stack.enter_context(_scope())
        crystal = _crystal(fit=True)
        rods = list(_measurements(crystal, [1.0, 0.0, 0.5], 128))
        if joint:
            fit = _fit(crystal, rods)
            return lambda i: fit.weighted_residues(_trial(i))
        fits = [_fit(crystal, [rod]) for rod in rods]

        def _run(i):
            trial = _trial(i)
            return np.concatenate([fit.weighted_residues(trial) for fit in fits])

        return _run

    return _setup


def fitting():
    """Measure optical-only proposals and sharing across polarization scans."""
    yield Group("Changing extension, 256 points", [
        Case("Prepare every trial, 1 thread", _prediction(1, rebuild=True)),
        Case("Prepare once, 1 thread", _prediction(1)),
        Case("Prepare once, 4 threads", _prediction(4)),
        Case("Prepare once, 1 thread, rtol 0.001",
             _prediction(1, skip=1e-3), approximate=True),
    ], calls=3, atol=1e-13)
    yield Group("Three polarization scans, 128 points each", [
        Case("Separate optimizers", _residuals(joint=False)),
        Case("Joint optimizer", _residuals(joint=True)),
    ], calls=3, atol=1e-11)
