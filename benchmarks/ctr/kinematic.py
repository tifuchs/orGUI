"""Kinematic amplitudes for fixed models and residuals for changing models."""

from pathlib import Path

import numpy as np

from benchmarks.benchmark_ctr_full_fit import _optimizer
from orgui.datautils import util
from orgui.datautils.xrayutils import CTRcalc, CTRuc, ctr_fitting

from .runner import Case, Group


_FIXTURE = Path(__file__).resolve().parents[1] / "fixtures" / "0V12_calculated.xpr"
_BUDGET = 256 * 1024**2


def _configure(stack, backend="cpp", budget=_BUDGET):
    """Isolate process-global settings and discard factors between cases."""
    stack.callback(CTRuc.set_accel_backend, CTRuc.CTR_ACCEL_BACKEND)
    CTRuc.set_accel_backend(backend)
    old_budget = CTRuc.form_factor_cache_stats()["budget_bytes"]
    stack.callback(CTRuc.set_form_factor_cache_budget, old_budget)
    stack.callback(CTRuc.clear_form_factor_cache)
    CTRuc.set_form_factor_cache_budget(budget)


def _pt_case(label, count, *, bulk=False, backend="cpp", threads=1,
             force=False, budget=0, prepared=False):
    def _setup(stack):
        _configure(stack, backend, budget)
        crystal = CTRcalc.SXRDCrystal.fromFile(_FIXTURE)
        reference = CTRuc.UnitCell([3.9242] * 3, [90.] * 3)
        crystal.setGlobalReferenceUnitCell(reference, util.z_rotation(np.deg2rad(45)))
        hkl = np.zeros(count), np.zeros(count), np.linspace(.05, 7., count)
        tables = []
        if prepared:
            cells = (crystal.uc_bulk, *crystal.uc_surface_list)
            tables = [cell.prepare_form_factors(*hkl) for cell in cells]
        stack.enter_context(ctr_fitting(
            threads, force=force, max_cache_bytes=0, dwba_cache_bytes=0,
            form_factors=tables,
        ))
        calculate = crystal.uc_bulk.F_uc if bulk else crystal.F
        return lambda i: calculate(*hkl)

    return Case(label, _setup)


def _stack_case(label, representation, threads=1):
    def _setup(stack):
        _configure(stack)
        stack.enter_context(ctr_fitting(threads, max_cache_bytes=0, dwba_cache_bytes=0))
        cell = CTRuc.UnitCell([3.8, 3.8, 5.6], [90.] * 3)
        motif = np.random.default_rng(20260831).random((12, 3))
        heights = np.arange(32)
        if representation == "expanded":
            motif = np.concatenate([motif + [0., 0., z] for z in heights])
        else:
            if representation == "permuted":
                # Identical sum, but the translations no longer form an
                # arithmetic progression in the order seen by the kernel.
                heights = np.r_[heights[::2], heights[1::2]]
            cell.coherentDomainMatrix = [
                np.column_stack((np.eye(3), [0., 0., z])) for z in heights
            ]
            cell.coherentDomainOccupancy = [1.] * len(heights)
        for position in motif:
            cell.addAtom("Si", position, .15, .22, 1.)
        cell.setEnergy(12000.)
        hkl = np.ones(1025), np.zeros(1025), np.linspace(0., 2., 1025)
        return lambda i: cell.F_uc(*hkl)

    return Case(label, _setup)


def evaluation():
    """Compare complex kinematic amplitudes at identical reference HKL in r.l.u."""
    numba = CTRuc.ctr_numba_accel_available()
    for count, bulk in ((2000, True), (200, False), (4000, False)):
        target = "bulk unit cell" if bulk else "full crystal"
        cases = [_pt_case("NumPy", count, bulk=bulk, backend="numpy")]
        if numba:
            cases.append(_pt_case("Numba", count, bulk=bulk, backend="numba"))
        cases.append(_pt_case("C++ serial", count, bulk=bulk))
        if not bulk:
            cases.extend([
                _pt_case("C++ limit 4", count, threads=4),
                _pt_case("C++ forced 4", count, threads=4, force=True),
            ])
        yield Group(f"Pt {target}, {count:,} points", cases, calls=8)

    yield Group("Pt form factors, 4,000 points", [
        _pt_case("Recompute", 4000),
        _pt_case("Process cache", 4000, budget=_BUDGET),
        _pt_case("Prepared tables", 4000, prepared=True),
    ], calls=8)
    yield Group("Finite stack, 1,025 points", [
        _stack_case("Expanded positions", "expanded"),
        _stack_case("Translated motif", "permuted"),
        _stack_case("Periodic motif", "periodic"),
        _stack_case("Periodic motif, limit 4", "periodic", threads=4),
    ], calls=2)


def _fit_case(label, *, full=False, reuse=False, threads=1, prepared=False,
              cache_entries=None):
    def _setup(stack):
        _configure(stack)
        options = {"source_points": None}
        if cache_entries is not None:
            options = {"source_points": 4097, "cache_entries": cache_entries}
        opt = _optimizer(2, full, 3, surface_time=1., prepare=False, **options)
        tables = []
        if prepared:
            tables = [
                opt.xtal.uc_bulk.prepare_form_factors(rod.harr, rod.karr, rod.l)
                for rod in opt.CTRs
            ]
        stack.enter_context(ctr_fitting(
            threads, max_cache_bytes=_BUDGET if reuse else 0, dwba_cache_bytes=0,
            form_factors=tables,
        ))
        opt.prepareFit()

        # Use the same non-repeating, bounded sequence for every variant.
        start = np.zeros(len(opt.fitparnames))
        step = np.zeros_like(start)
        growth = opt.fitparnames.index("growth")
        start[growth], step[growth] = 1., .2
        if full:
            lattice = opt.fitparnames.index("linked_c")
            start[lattice], step[lattice] = 6., .03
            for j, name in enumerate(("bulk_z", "interface_z", "film_z", "surface_z")):
                step[opt.fitparnames.index(name)] = .001 * (j + 1)

        def _run(i):
            return opt.weighted_residues(start + step * ((i + 1) / (i + 20)))

        return _run

    return Case(label, _setup)


def fitting():
    """Compare weighted residuals at matching parameter trials on three rods."""
    for full, title in ((False, "Surface growth only"), (True, "All components")):
        yield Group(title, [
            _fit_case("Serial", full=full),
            _fit_case("Limit 4", full=full, threads=4),
            _fit_case("Fit cache, serial", full=full, reuse=True),
            _fit_case("Fit cache and tables", full=full, reuse=True, prepared=True),
            _fit_case("Fit cache, limit 4", full=full, reuse=True, threads=4),
        ])
    yield Group("Surface growth with Gaussian resolution", [
        _fit_case("Stream weights", cache_entries=0),
        _fit_case("Cache weights", cache_entries=8_000_000),
        _fit_case("Cache weights and amplitudes", cache_entries=8_000_000, reuse=True),
    ])
