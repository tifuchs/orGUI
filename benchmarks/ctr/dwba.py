"""Layered DWBA scans, height ensembles and trials with live optics."""

from contextlib import nullcontext

import numpy as np

from orgui.datautils.xrayutils import (
    CTRplotutil, CTRuc, ctr_fitting,
)
from orgui.datautils.xrayutils.CTRcalc import SXRDCrystal
from orgui.datautils.xrayutils.CTRdistributions import PoissonProfile
from orgui.datautils.xrayutils.CTRfilm import Film
from orgui.datautils.xrayutils.CTRincoherent import SurfaceHeightDomains
from orgui.datautils.xrayutils.CTRopt import CTROptimizer
from orgui.datautils.xrayutils.test._poisson_oracle import poisson_crystal

from .runner import Case, Group


_INCIDENCE = np.deg2rad(0.4)
_RODS = ((1, 0), (1, 1))


def _crystal():
    def _cell(metal):
        cell = CTRuc.UnitCell([3.8, 3.8, 5.6], [90., 90., 90.], name=metal)
        cell.addAtom(metal, [0.17, 0.23, 0.31], 0.18, 0.37, 1.0)
        cell.addAtom("O", [0.61, 0.47, 0.72], 0.12, 0.29, 1.0)
        cell.addAtom("O", [0.36, 0.83, 0.72], 0.12, 0.29, 1.0)
        return cell

    film = Film(_cell("Ru"), width_layers=12, name="film")
    crystal = SXRDCrystal(_cell("Ti"), film)
    crystal.setEnergy(10_000.0)  # eV
    crystal.dwba.set_ctr_geometry(alpha_i=_INCIDENCE)
    return crystal


def _scope(threads=1, *, table=False, capacity=None, tolerance=0.):
    """Keep process factors independent of the two DWBA retention limits."""
    return ctr_fitting(
        threads=threads, max_cache_bytes=0, dwba_cache_bytes=None if table else 0,
        dwba_field_cache_capacity=capacity, slab_skip_rtol=tolerance,
    )


def _scan(label, *, cold=False, prepared=False, threads=1, factors=True, table=False,
          capacity=None, cache_scan=True):
    def _setup(stack):
        stack.enter_context(_scope(threads, table=table, capacity=capacity))
        if not factors:
            budget = CTRuc.form_factor_cache_stats()["budget_bytes"]
            stack.callback(CTRuc.set_form_factor_cache_budget, budget)
            CTRuc.set_form_factor_cache_budget(0)
        state = _crystal().dwba
        hkl = (1, 0, np.linspace(0.15, 0.88, 1024))
        if prepared:
            scan = state.prepare(*hkl)
            return lambda i: state.evaluate_prepared(scan).F_h

        def _run(i):
            if cold:
                state.clear_cache()
                CTRuc.clear_form_factor_cache()
            return state.evaluate(*hkl, cache=cache_scan).F_h

        return _run

    return Case(label, _setup)


def _channels(label, *, batch=False, threads=1):
    def _setup(stack):
        stack.enter_context(_scope(threads))
        state = _crystal().dwba
        ell = np.linspace(0.15, 0.88, 96)

        def _run(i):
            with state.batch() if batch else nullcontext():
                return np.stack([
                    state.evaluate(h, k, ell, polarization_f=pol).F_h
                    for h, k in _RODS for pol in ("s", "p")
                ])

        return _run

    return Case(label, _setup)


def _terraces(stack, *, rebuild=False):
    stack.enter_context(_scope())
    crystal, _ = poisson_crystal(PoissonProfile(0.35), w_base=40)
    crystal.setEnergy(10_000.)
    crystal.apply_stacking()
    crystal.dwba.set_ctr_geometry(alpha_i=_INCIDENCE)
    ensemble = SurfaceHeightDomains(
        crystal, surface="surface", incoherent_fraction=0.2, optical_reference="shared",
    )
    ell = np.linspace(0.15, 0.88, 96)
    return lambda i: ensemble.dwba.evaluate(
        1, 0, ell, cache_domains=not rebuild,
    ).reflectivity


def _slabs(stack, *, tolerance=0.):
    from .xrr import _crystal as optical_crystal

    stack.enter_context(_scope(tolerance=tolerance))
    state = optical_crystal().dwba
    alpha = np.linspace(0.001, 0.028, 128)

    def _run(i):
        angles = alpha + i * 1e-8
        return state.evaluate_from_glancing(0, 0, angles, angles).reflectivity

    return _run


def evaluation():
    """Compare scan preparation and batching with all model parameters fixed."""
    yield Group("One 1,024-point rod, s to s", [
        _scan("Clear DWBA and form-factor caches", cold=True),
        _scan("Warm evaluation, form-factor cache disabled", factors=False),
        _scan("Warm evaluation"),
        _scan("Warm evaluation, 4 threads", threads=4),
        _scan("Retained preparation", prepared=True),
        _scan("Retained preparation, 4 threads", prepared=True, threads=4),
        _scan("Retained scan, default fit table", prepared=True, table=True),
    ])
    yield Group("Electric fields on one rod, 1,024 points", [
        _scan("256 entries", capacity=256, cache_scan=False),
        _scan("1,025 entries", capacity=1025, cache_scan=False),
        _scan("Default (16,384)", cache_scan=False),
        _scan("32,768 entries", capacity=32_768, cache_scan=False),
    ])
    yield Group("Two 96-point rods, two exit channels per rod", [
        _channels("Separate evaluations"),
        _channels("One batch", batch=True),
        _channels("One batch, 4 threads", batch=True, threads=4),
    ], calls=2)
    yield Group("Shared terrace fields, 96 points", [
        Case("Rebuild each height", lambda stack: _terraces(stack, rebuild=True)),
        Case("Shared correction basis", _terraces),
    ], atol=2e-15, rtol=3e-10)
    yield Group("Specular DWBA on new angle grids, 128 points", [
        Case("Identical slabs only", _slabs),
        Case("Relative tolerance 0.001", lambda stack: _slabs(stack, tolerance=1e-3),
             approximate=True),
    ], atol=1e-13)


def _optimizer(parameter, points=96):
    crystal = _crystal()
    crystal.uc_bulk.addFitParameter(([0], parameter), limits=(0., 1.))
    reduction = CTRplotutil.MeasurementReduction(
        "structure_factor", CTRplotutil.PolarizationReduction(1., "unanalysed")
    )
    geometry = CTRplotutil.CTRScanGeometry("in", angle=_INCIDENCE)
    ell = np.linspace(0.15, 0.88, points)
    rods = CTRplotutil.CTRCollection([
        CTRplotutil.CTR(
            hk, ell, np.ones_like(ell), np.ones_like(ell),
            reduction=reduction, scan_geometry=geometry,
        )
        for hk in _RODS
    ])
    opt = CTROptimizer(crystal, rods, scale_policy={"F": "fixed"})
    opt.set_dwba()
    opt.prepareFit()
    return opt


def _trial(parameter, label, *, clear_dwba=False, clear_factors=False, threads=1,
           table=False):
    def _setup(stack):
        stack.enter_context(_scope(threads, table=table))
        opt = _optimizer(parameter)
        centre = 0.17 if parameter == "x" else 0.90

        def _run(i):
            if clear_dwba:
                opt.xtal.dwba.clear_cache()
                opt._dwba_angle_cache.clear()
            if clear_factors:
                CTRuc.clear_form_factor_cache()
            return opt.weighted_residues([centre + 0.05 * np.sin(i + 1)])

        return _run

    return Case(label, _setup)


def _revisit(label, capacity=None):
    """Revisit nine optical references, exceeding the 32 prepared scans."""
    def _setup(stack):
        stack.enter_context(_scope(capacity=capacity))
        opt = _optimizer("occ", points=1024)

        def _run(i):
            return opt.weighted_residues([1.0 - 0.02 * (i % 9)])

        # prepareFit evaluated occupancy 1.0. Complete the cycle before warm-up.
        for i in range(1, 9):
            _run(i)
        return _run

    return Case(label, _setup)


def fitting():
    """Compare live residuals when trials preserve or change the optical profile."""
    for parameter, title in (
        ("x", "Vary the substrate Ti fractional x coordinate"),
        ("occ", "Vary the substrate Ti occupancy"),
    ):
        yield Group(title, [
            _trial(parameter, "Clear DWBA and form-factor caches",
                   clear_dwba=True, clear_factors=True),
            _trial(parameter, "Clear only DWBA caches", clear_dwba=True),
            _trial(parameter, "Automatic reuse"),
            _trial(parameter, "Automatic reuse, 4 threads", threads=4),
            _trial(parameter, "Default fit factor table", table=True),
        ])
    yield Group("Electric fields across nine occupancies, two 1,024-point rods", [
        _revisit("Default (16,384)"),
        _revisit("18,441 entries", 18_441),
        _revisit("32,768 entries", 32_768),
    ])


def _terrace_trials(threads):
    """Run separately with python -m benchmarks.ctr.dwba [threads]."""
    from collections import Counter
    from time import perf_counter, process_time
    from unittest.mock import patch

    from orgui.datautils.xrayutils import CTRdwba, ctr_fitting_info
    from orgui.datautils.xrayutils.test._finite_optical_models import _domain_stack

    crystal = _domain_stack(15.)
    masses = crystal._surface_state_plan()._snapshot()[2]
    print(f"{np.count_nonzero(masses)} populated terraces, 2 poses, {threads} threads")
    rods = []
    for hk, count in [((1, 0), 300), ((1, 1), 300), ((0, 0), 200)]:
        ell = np.linspace(.21, 1.87, count)
        geometry = (CTRplotutil.CTRScanGeometry("in", angle=_INCIDENCE)
                    if hk != (0, 0) else CTRplotutil.CTRScanGeometry("eq"))
        reduction = CTRplotutil.MeasurementReduction(
            "structure_factor", CTRplotutil.PolarizationReduction(1., "s")
        )
        rods.append(CTRplotutil.CTR(
            hk, ell, np.ones(count), np.full(count, .01),
            reduction=reduction, scan_geometry=geometry,
        ))
    opt = CTROptimizer(crystal, CTRplotutil.CTRCollection(rods))
    opt.set_dwba()
    counts = Counter()
    state = CTRdwba.DWBAState

    def _count(name, counter):
        original = getattr(state, name)

        def _call(owner, *args, **kwargs):
            before = owner._cache_counters[counter]
            counts[name] += 1
            result = original(owner, *args, **kwargs)
            counts[counter] += owner._cache_counters[counter] - before
            return result

        return patch.object(state, name, _call)

    print("trial       seconds    cores  snapshot calls/builds  packings  "
          "Vlieg calls  field misses")
    with (_scope(threads, table=True, capacity=16384),
          _count("_atomic_model_snapshot", "snapshot_builds"),
          _count("_pack_atomic_records", "packing_builds"),
          _count("prepare_from_vlieg", "prepared_misses")):
        for label, change in [
            ("prepare", None), ("identical", [0., 0., 0., 0.]),
            ("cap", [0., 0., 0., .1]), ("growth", [0., 0., .1, .1]),
            ("film c", [.01, 0., .1, .1]), ("occupancy", [.01, -.05, .1, .1]),
        ]:
            counts.clear()
            misses = ctr_fitting_info()["dwba_fields"]["misses"]
            cpu, wall = process_time(), perf_counter()
            if change is None:
                opt.prepareFit()
                p = opt.get_parameters()
            else:
                output = opt.weighted_residues(p + change)
                assert output.size == 800 and np.isfinite(output).all()
            elapsed = perf_counter() - wall
            cores = (process_time() - cpu) / elapsed
            misses = ctr_fitting_info()["dwba_fields"]["misses"] - misses
            print(f"{label:10} {elapsed:8.3f} {cores:8.2f} "
                  f"{counts['_atomic_model_snapshot']:13}/{counts['snapshot_builds']:<6}"
                  f"{counts['packing_builds']:10} {counts['prepare_from_vlieg']:12}"
                  f"{misses:14}", flush=True)


if __name__ == "__main__":
    import sys

    _terrace_trials(int(sys.argv[1]) if len(sys.argv) > 1 else 12)
