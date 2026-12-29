"""Compare DWBA height ensembles with and without water or a Maxwell cap.

Run ``python -m benchmarks.ctr.dwba_roughness`` for the matrix or select
one combination with --surface, --reference and --mode. N counts initially
populated heights. After preparation each row times one objective call.
Different optical policies need not predict equal data.
"""

import argparse
from collections import Counter
from contextlib import ExitStack
import gc
from time import perf_counter
from unittest.mock import patch

import numpy as np

from orgui.datautils.xrayutils import (
    CTRdwba, CTRplotutil, ctr_fitting, ctr_fitting_info,
)
from orgui.datautils.xrayutils.CTRcalc import SXRDCrystal
from orgui.datautils.xrayutils.CTRdistributions import (
    PoissonProfile, RecenteredSkellamProfile,
)
from orgui.datautils.xrayutils.CTRfilm import Film, PoissonSurface, SkellamSurface
from orgui.datautils.xrayutils.CTRincoherent import SurfaceHeightDomains
from orgui.datautils.xrayutils.CTRopt import CTROptimizer
from orgui.datautils.xrayutils.test._poisson_oracle import layered_cell
from orgui.datautils.xrayutils.test.test_CTRoptical_attachment import _water


def _model(kind, policy, mode, args):
    film = Film(layered_cell(2, "film"), width_layers=10, name="film")
    if kind == "poisson":
        surface = PoissonSurface(
            film.unitcell, profile=PoissonProfile(.1), name="surface"
        )
    else:
        surface = SkellamSurface(
            film.unitcell, profile=RecenteredSkellamProfile(1., .1, .05, 0.),
            name="surface",
        )
    crystal = SXRDCrystal(
        layered_cell(2, "bulk"), film, surface, stacking=np.array([1, 2])
    )
    if mode == "water":
        surface.attach_water(_water("tanh"))
    crystal.setEnergy(10000.)  # eV
    crystal.apply_stacking()
    if args.poses == 2:
        poses = [np.column_stack((np.eye(3), [x, 0., 0.])) for x in (0., .17)]
        crystal.set_component_inc_domains(
            ["film", "surface"], poses, [.65, .35], names=["a", "b"]
        )
    surface.addFitParameter(
        "W" if kind == "poisson" else "k_up", (0., 50.), name="growth"
    )
    crystal.setParameters(crystal.getInitialParameters())
    heights = np.count_nonzero(crystal._surface_state_plan()._snapshot()[2])
    model = crystal
    if policy != "crystal":
        model = SurfaceHeightDomains(
            crystal, surface="surface", incoherent_fraction=.37,
            optical_reference=policy,
        )
        model.addFitParameter("incoherent_fraction", limits=(0., 1.), name="fraction")
    if mode in ("cap", "attached"):
        profile = model.dwba.profile
        cap = profile.add_layer(
            "cap", anchor=("film", "top"), material="film", interface="maxwell",
            interface_width=1.1, offset=2., roughness=.5, thickness=10.,
            electron_density=.1,
        )
        if mode == "attached":
            profile.attach_water(
                _water("tanh"), anchor=("cap", "top"),
                share_interface=args.shared_contact,
            )
        cap.addFitParameter("thickness", (0., 40.))
    return model, heights


def _rods(args):
    reduction = CTRplotutil.MeasurementReduction(
        "structure_factor", CTRplotutil.PolarizationReduction(1., "s")
    )
    rods = []
    for hk in [(0, 0), (1, 0), (1, 1)][:args.rods]:
        ell = np.linspace(.21, 1.87, args.points)
        geometry = (CTRplotutil.CTRScanGeometry("eq") if hk == (0, 0)
                    else CTRplotutil.CTRScanGeometry("in", angle=np.deg2rad(.4)))
        rods.append(CTRplotutil.CTR(
            hk, ell, np.ones_like(ell), np.full_like(ell, .01),
            reduction=reduction, scan_geometry=geometry,
        ))
    return CTRplotutil.CTRCollection(rods)


def _measure(kind, policy, mode, args):
    model, heights = _model(kind, policy, mode, args)
    opt = CTROptimizer(model, _rods(args))
    opt.set_dwba()
    counts = Counter()

    def _observe(name, counter=None):
        state = CTRdwba.DWBAState
        original = getattr(state, name)

        def _call(owner, *a, **kw):
            before = owner._cache_counters.get(counter, 0)
            t = perf_counter()
            result = original(owner, *a, **kw)
            counts[name] += perf_counter() - t
            if counter:
                counts[counter] += owner._cache_counters[counter] - before
            return result

        return patch.object(state, name, _call)

    with ExitStack() as stack:
        budget = {} if args.work_mib is None else {
            "dwba_work_bytes": args.work_mib * 1024**2
        }
        stack.enter_context(ctr_fitting(
            threads=args.threads, max_cache_bytes=None, dwba_cache_bytes=4 * 1024**3,
            dwba_field_cache_capacity=100_000, **budget,
        ))
        stack.enter_context(_observe("_atomic_model_snapshot", "snapshot_builds"))
        stack.enter_context(_observe("_pack_atomic_records", "packing_builds"))
        stack.enter_context(_observe("_evaluate_raw"))
        trials = ["prepare", "warm", "repeat"]
        if policy != "crystal":
            trials.append("fraction")
        trials.append("growth")
        if mode in ("cap", "attached"):
            trials.append("cap")
        # Each step changes just one parameter relative to the preceding call.
        q = opt.get_parameters().copy()
        for trial in trials:
            if trial == "fraction":
                q[0] += .1
            elif trial == "growth":
                q[opt.fitparnames.index("growth")] += .02
            elif trial == "cap":
                q[-1] += .1
            counts.clear()
            before = ctr_fitting_info()
            start = perf_counter()
            if trial == "prepare":
                opt.prepareFit()
            else:
                output = opt.weighted_residues(q)
            elapsed = perf_counter() - start
            if trial != "prepare":
                assert output.size == args.rods * args.points
                assert np.isfinite(output).all()
                if trial == "warm":
                    warm = output.copy()
                elif trial == "repeat":
                    np.testing.assert_array_equal(output, warm)
            after = ctr_fitting_info()
            misses = after["dwba_fields"]["misses"] - before["dwba_fields"]["misses"]
            work = after["dwba_work"] or {}
            previous = before["dwba_work"] or {}
            hits = work.get("hits", 0) - previous.get("hits", 0)
            evicted = work.get("evictions", 0) - previous.get("evictions", 0)
            mib = work.get("resident_bytes", 0) / 1024**2
            print(f"{kind:8} {policy:14} {mode:9} {heights:3} {trial:9} "
                  f"{elapsed:7.3f} {counts['_evaluate_raw']:7.3f} "
                  f"{counts['snapshot_builds']:6} {counts['packing_builds']:6} "
                  f"{misses:7} {hits:6} {evicted:6} {mib:8.2f}", flush=True)


def _main():
    parser = argparse.ArgumentParser(description=__doc__)
    surfaces = ("poisson", "skellam")
    policies = ("crystal", "shared", "state_specific")
    modes = ("dry", "cap", "water", "attached")
    parser.add_argument("--surface", choices=surfaces)
    parser.add_argument(
        "--reference", choices=policies,
        help="crystal omits the height mixture but retains component poses",
    )
    parser.add_argument(
        "--mode", choices=modes,
        help="water attaches to the rough surface, attached to the Maxwell cap",
    )
    parser.add_argument("--poses", type=int, choices=(1, 2), default=2)
    parser.add_argument("--rods", type=int, choices=(1, 2, 3), default=3)
    parser.add_argument("--points", type=int, default=16)
    parser.add_argument("--threads", type=int, default=12)
    parser.add_argument(
        "--work-mib", type=int,
        help="fit-local DWBA work budget in MiB (0 disables cross-trial work cache)",
    )
    parser.add_argument(
        "--shared-contact", action="store_true",
        help="use the cap interface for water (see Skellam grid issue in the note)",
    )
    args = parser.parse_args()
    if args.points < 1 or args.threads < 1:
        parser.error("--points and --threads must be positive")
    print("surface  reference      mode        N trial      wall_s   raw_s "
          "builds  packs  fldmiss   hits  evict work_MiB")
    for kind in (args.surface,) if args.surface else surfaces:
        for policy in (args.reference,) if args.reference else policies:
            for mode in (args.mode,) if args.mode else modes:
                if policy == "shared" and mode in ("water", "attached"):
                    print(f"{kind} shared {mode} skipped (requires state_specific)")
                    continue
                gc.collect()
                _measure(kind, policy, mode, args)


if __name__ == "__main__":
    _main()
