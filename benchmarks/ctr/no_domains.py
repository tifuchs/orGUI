"""Compare live fits without incoherent domains.

Run python -m benchmarks.ctr.no_domains --save baseline.npz and repeat with
--reference baseline.npz on the other build. Times include call counters.
"""

import argparse
from collections import Counter
from contextlib import ExitStack
from copy import deepcopy
from pathlib import Path
from time import perf_counter
from unittest.mock import patch

import numpy as np

from orgui.datautils.xrayutils import CTRdwba, CTRopticalfit, CTRplotutil, ctr_fitting
from orgui.datautils.xrayutils.CTRcalc import SXRDCrystal
from orgui.datautils.xrayutils.CTRdistributions import (
    PoissonProfile, RecenteredSkellamProfile,
)
from orgui.datautils.xrayutils.CTRfilm import Film, PoissonSurface, SkellamSurface
from orgui.datautils.xrayutils.CTRopt import CTROptimizer
from orgui.datautils.xrayutils._CTRsurface_states import _SurfaceStatePlan
from orgui.datautils.xrayutils.test._poisson_oracle import layered_cell


def _optimizer(kind, path, cap):
    bulk = layered_cell(2, "bulk")
    mat = layered_cell(2, "mat")
    film = Film(mat, width_layers=18, name="film")
    parts = [] if kind == "bulk" else [film]
    if kind == "poisson":
        parts.append(PoissonSurface(
            deepcopy(mat), profile=PoissonProfile(1.), name="surface"
        ))
    elif kind == "skellam":
        parts.append(SkellamSurface(
            deepcopy(mat), profile=RecenteredSkellamProfile(t=1., k_up=.4, k_down=.4),
            name="surface",
        ))
    crystal = SXRDCrystal(bulk, *parts, stacking=np.arange(1, len(parts) + 1))
    crystal.setEnergy(10000.)
    if parts:
        crystal.apply_stacking()
    target = film.unitcell if parts else bulk
    target.addFitParameter(([0], "occ"), (.1, 1.1), name="occ")
    if len(parts) == 2:
        rate = "W" if kind == "poisson" else "k_down"
        parts[-1].addFitParameter(rate, (0., 10.), name="growth")
    crystal.setParameters(crystal.getInitialParameters())
    if cap:
        layer = crystal.dwba.profile.add_layer(
            "cap", anchor=("film", "top"), material="film", interface="maxwell",
            interface_width=1.1, offset=2., roughness=.5, thickness=10.,
            electron_density=.1,
        )
        layer.addFitParameter("thickness", (0., 40.))
    assert not crystal._has_inc_domains()
    xrr = path == "xrr"
    rods = []
    for hk in ([(0, 0)] if xrr else [(1, 0), (1, 1), (0, 0)]):
        ell = np.linspace(.075, .78, 256) if xrr else np.linspace(.21, 1.87, 128)
        geometry = (CTRplotutil.CTRScanGeometry("eq") if hk == (0, 0) else
                    CTRplotutil.CTRScanGeometry("in", angle=np.deg2rad(.4)))
        reduction = CTRplotutil.MeasurementReduction(
            "reflectivity" if xrr else "structure_factor",
            CTRplotutil.PolarizationReduction(1., "s"),
        )
        rods.append(CTRplotutil.CTR(
            hk, ell, np.ones_like(ell), np.full_like(ell, .01),
            reduction=reduction, scan_geometry=geometry,
        ))
    opt = CTROptimizer(
        crystal, CTRplotutil.CTRCollection(rods), calculation="xrr" if xrr else None,
        scale_policy={"F": "fixed", "R": "fixed"},
    )
    if path == "dwba":
        opt.set_dwba()
    return opt


def _measure(stack, stats, owner, name):
    original = getattr(owner, name)

    def _call(*args, **kwargs):
        stats[name] += 1
        start = perf_counter()
        result = original(*args, **kwargs)
        stats[name + "_ms"] += 1000 * (perf_counter() - start)
        return result

    stack.enter_context(patch.object(owner, name, _call))


def _case(kind, path, cap, threads, results):
    case = f"{kind}_{path}" + ("_cap" if cap else "")
    stats = Counter()
    with ctr_fitting(threads=threads), ExitStack() as stack:
        opt = _optimizer(kind, path, cap)
        for owner, name in (
            (CTROptimizer, "set_parameters"), (CTRopticalfit, "freeze_model"),
            (_SurfaceStatePlan, "state"), (_SurfaceStatePlan, "averaged_crystal"),
            (CTRdwba.DWBAState, "_evaluate_raw"),
        ):
            _measure(stack, stats, owner, name)
        p = opt.get_parameters().copy()
        trials = ["prepare", "same", "occupancy"]
        if kind in ("poisson", "skellam"):
            trials.append("rate")
        if cap:
            trials.append("thickness")
        trials.append("repeat")
        for trial in trials:
            if trial == "occupancy":
                p[0] -= .03
            elif trial == "rate":
                p[1] += .15
            elif trial == "thickness":
                p[-1] += .1
            stats.clear()
            start = perf_counter()
            if trial == "prepare":
                opt.prepareFit()
            else:
                value = opt.weighted_residues(p.copy())
            elapsed = 1000 * (perf_counter() - start)
            if trial != "prepare":
                assert np.isfinite(value).all()
                results[case + "_" + trial] = value.copy()
            print(f"{case:21} {trial:10} {elapsed:8.2f}"
                  f" {stats['set_parameters_ms']:8.2f}"
                  f" {stats['freeze_model']:6} {stats['state']:6}"
                  f" {stats['averaged_crystal']:5} {stats['_evaluate_raw']:4}")
        np.testing.assert_array_equal(results[case + "_repeat"],
                                      results[case + "_" + trials[-2]])


def _main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--save", type=Path)
    parser.add_argument("--reference", type=Path)
    args = parser.parse_args()
    results = {}
    print("model                 trial      total_ms   set_ms freeze states   avg  raw")
    for kind in ("bulk", "film", "poisson", "skellam"):
        for path in ("dwba", "xrr", "kinematic"):
            for cap in ([False] if kind == "bulk" else [False, True]):
                _case(kind, path, cap, args.threads, results)
    if args.reference:
        with np.load(args.reference) as ref:
            assert set(ref.files) == set(results)
            for name, result in results.items():
                np.testing.assert_array_equal(result, ref[name], err_msg=name)
            print(f"{len(results)} residual vectors match exactly.")
    if args.save:
        np.savez(args.save, **results)


if __name__ == "__main__":
    _main()
