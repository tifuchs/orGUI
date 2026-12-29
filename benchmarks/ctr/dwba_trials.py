"""Profile ten synthetic rods on the LaNiO3 Maxwell-cap XPR from the design note."""

import argparse
import copy
import gc
from collections import Counter, defaultdict
from contextlib import ExitStack
from pathlib import Path
from time import perf_counter, process_time
from unittest.mock import patch

import numpy as np

from orgui.datautils.xrayutils import (
    CTRdwba, CTRopticalfit, CTRplotutil, ctr_fitting, ctr_threads,
)
from orgui.datautils.xrayutils.CTRcalc import SXRDCrystal
from orgui.datautils.xrayutils.CTRfilm import FiniteFilmBoundary
from orgui.datautils.xrayutils.CTRopt import CTROptimizer
from orgui.datautils.xrayutils.CTRresolution import GaussianResolution
from orgui.datautils.xrayutils.CTRuc import UnitCell


def _optimizer(path):
    crystal = SXRDCrystal.fromFile(path)
    crystal.setGlobalReferenceUnitCell(UnitCell([3.905] * 3, [90.] * 3))
    crystal.atten = .005
    surface = crystal["LaNiO3_surface"]
    surface.boundary = FiniteFilmBoundary(films=("LaNiO3",))
    crystal.apply_stacking()
    crystal["LaNiO3"].unitcell.addFitParameter(([0], "occ"), (.1, 1.1), name="occ")
    surface.addFitParameter("k_down", (0., 400.), name="growth")
    crystal.dwba.profile.modifiers["cap"].addFitParameter("thickness", (0., 40.))

    rods = []
    indices = [(1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, 1), (1, -1),
               (-1, -1), (0, 0), (0, 0)]
    for j, hk in enumerate(indices):
        ell = np.linspace(.21, 2.77, 536 if j < 8 else 537 + j - 8)
        geometry = (CTRplotutil.CTRScanGeometry("eq") if j >= 8 else
                    CTRplotutil.CTRScanGeometry(
                        "in", angle=np.deg2rad(.34 + j * .2 / 7), mirrorx=True
                    ))
        reduction = CTRplotutil.MeasurementReduction(
            "reflectivity" if j == 9 else "structure_factor",
            CTRplotutil.PolarizationReduction(1., "s"),
        )
        rods.append(CTRplotutil.CTR(
            hk, ell, np.ones_like(ell), np.full_like(ell, .01),
            reduction=reduction, scan_geometry=geometry,
        ))
    opt = CTROptimizer(crystal, CTRplotutil.CTRCollection(rods),
                       scale_policy={"R": "scaled"})
    opt.set_dwba()
    opt.set_resolution(GaussianResolution(.015, 0, 0), calculation="convolve")
    return opt


def _sweep(calls):
    """Replay the same specular inputs and compare both complex outputs."""
    if len(calls) != 8:
        raise RuntimeError(f"Expected eight specular calls, captured {len(calls)}")
    expected = None
    kernel = CTRdwba._CTRcalc_cpp.unitcell_F_DWBA_records
    for threads in (1, 4, 12, 12, 4, 1):
        with ctr_threads(threads):
            start, cpu = perf_counter(), process_time()
            result = [kernel(*args, **kw) for args, kw in calls]
            wall = perf_counter() - start
            cores = (process_time() - cpu) / wall
            print(f"{threads:2d} threads  {wall:.4f} s  {cores:.2f} cores")
        if expected is None:
            expected = result
        else:
            for a, b in zip(result, expected):
                np.testing.assert_array_equal(a, b)


def _arrays(snapshot):
    for group in snapshot.groups:
        yield group.common.values
        yield group.common.boundaries
        for state in group.states:
            yield state.profile.values
            yield state.profile.boundaries
            for film in state.films.values():
                yield from (film.rho, film.delta_beta, film.growth_heights,
                            film.growth_weights)


def _compare_snapshots(opt, threads):
    """Isolate the setter while keeping both fit caches and inputs equivalent."""
    from orgui.datautils.xrayutils import _CTRoptical_snapshot as snapshots

    original = snapshots._source_groups

    def _materialized(*args, **kwargs):
        kwargs["direct"] = False
        return original(*args, **kwargs)

    p = opt.get_parameters().copy()
    trials = dict(initial=[0, 0, 0], occ=[-.03, 0, 0], rate=[-.03, .05, 0],
                  cap=[-.03, .05, .1])
    times, reference = defaultdict(list), {}
    for direct in (False, True, True, False, False, True):
        crystal = copy.deepcopy(opt.xtal)
        profile = crystal.dwba.profile
        profile._clear_terraces()
        profile._cached = None
        groups = original if direct else _materialized
        with ctr_fitting(threads=threads), patch.object(snapshots, "_source_groups",
                                                       groups):
            for trial, step in trials.items():
                gc.collect()
                start = perf_counter()
                crystal.setParameters(p + step)
                times[direct, trial].append(perf_counter() - start)
                current = profile._cached.snapshot
                expected = reference.setdefault(trial, current)
                assert current.source_fingerprint == expected.source_fingerprint
                for a, b in zip(_arrays(current), _arrays(expected), strict=True):
                    np.testing.assert_array_equal(a, b)
    print("Setter medians in seconds")
    print("trial     crystals     direct")
    for trial in trials:
        print(f"{trial:7} {np.median(times[False, trial]):10.4f}"
              f" {np.median(times[True, trial]):10.4f}")


def _main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("xpr", type=Path)
    parser.add_argument("--threads", type=int, default=12)
    parser.add_argument("--sweep", action="store_true")
    parser.add_argument("--compare-snapshots", action="store_true",
                        help="Also compare direct and materialized optical snapshots")
    parser.add_argument("--save", type=Path, help="Save trial residuals in NPZ format")
    args = parser.parse_args()
    opt = _optimizer(args.xpr)
    if args.compare_snapshots:
        _compare_snapshots(opt, args.threads)
    stats, results, calls = Counter(), {}, []
    timers = {
        "freeze": (CTRopticalfit, "freeze_model"),
        "validate": (CTRopticalfit.OpticalProfileModel, "_validate_layers"),
        "vlieg": (CTRdwba.DWBAState, "_geometry_from_vlieg"),
        "fields": (CTRdwba.DWBAState, "_fields"),
        "kernel": (CTRdwba._CTRcalc_cpp, "unitcell_F_DWBA_records"),
    }

    def _time(label, original):
        def _call(*a, **kw):
            if args.sweep and label == "kernel" and trial == "prepare" and np.all(a[1]):
                calls.append((a, kw))
            start = perf_counter()
            value = original(*a, **kw)
            stats[label] += perf_counter() - start
            return value
        return _call

    with ctr_fitting(threads=args.threads, max_cache_bytes=None,
                     dwba_cache_bytes=4 * 1024**3, dwba_work_bytes=4 * 1024**3,
                     dwba_field_cache_capacity=10_000_000):
        p = opt.get_parameters().copy()
        with ExitStack() as stack:
            for label, (owner, name) in timers.items():
                timed = _time(label, getattr(owner, name))
                stack.enter_context(patch.object(owner, name, timed))
            print("Times in seconds")
            print("trial       total", *(f"{name:>9}" for name in timers))
            for trial, step in [
                ("prepare", None), ("same", [0, 0, 0]), ("occ", [-.03, 0, 0]),
                ("rate", [-.03, .05, 0]), ("cap", [-.03, .05, .1]),
                ("repeat", [-.03, .05, .1]),
            ]:
                stats.clear()
                start = perf_counter()
                if step is None:
                    opt.prepareFit()
                else:
                    results[trial] = opt.weighted_residues(p + step)
                print(f"{trial:7} {perf_counter() - start:9.4f}",
                      *(f"{stats[name]:9.4f}" for name in timers))
        np.testing.assert_array_equal(results["repeat"], results["cap"])
        if args.save:
            np.savez(args.save, **results)
        if args.sweep:
            _sweep(calls)


if __name__ == "__main__":
    _main()
