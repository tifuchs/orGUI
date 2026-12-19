"""End-to-end overhead of terminal sublattice films at fixed atom inventory.

Run from the repository root with ``python -m
benchmarks.ctr_sublattices.model_performance --output tmp/sublattice_timing.json``.
Construction/import time is excluded. Public evaluations include material
assembly; fit scopes reuse native motifs but rebuild preparations every trial.
"""

import argparse
from contextlib import nullcontext
import json
import os
import platform
import sys
from statistics import median
from time import perf_counter

import numpy as np
from numpy.testing import assert_allclose

import orgui.datautils.xrayutils as _ctr_package

# An isolated subprocess can compare the identical objective against tracked
# modules from another revision; native extension and dependencies stay fixed.
if _overlay := os.environ.get("ORGUI_BENCHMARK_MODULE_OVERLAY"):
    _ctr_package.__path__.insert(0, _overlay)

from orgui.datautils.xrayutils import ctr_fitting, ctr_threads
from orgui.datautils.xrayutils.CTRcalc import SXRDCrystal
from orgui.datautils.xrayutils.CTRdistributions import RecenteredSkellamProfile
from orgui.datautils.xrayutils.CTRfilm import (
    EpitaxyInterface, Film, SkellamSurface,
)
from orgui.datautils.xrayutils.CTRuc import CTR_ACCEL_BACKEND, HAS_CPP_ACCEL, UnitCell
from orgui.datautils.xrayutils._CTRfit_cache import _kinematic_rod_batch


def material(name="LaNiO3", c=3.84):
    """Return an illustrative five-site, two-plane pseudocubic cell (Angstrom)."""
    cell = UnitCell([3.84, 3.84, c], [90., 90., 90.], name=name)
    for species, position in [
        ("La", [0., 0., 0.]), ("O", [.5, .5, 0.]),
        ("Ni", [.5, .5, .5]), ("O", [.5, 0., .5]), ("O", [0., .5, .5]),
    ]:
        cell.addAtom(species, position, .1, .1, 1., layer=int(position[2]*2))
    cell.layerpos = {0.: 0., 1.: .5}
    return cell


def model(branches=0, *, distinct=False):
    """Build equal-inventory ordinary or partitioned models at 10 keV."""
    parent = material()
    bulk = material("substrate", c=3.9)

    def surface(cell, index=0):
        return SkellamSurface(
            cell, name="surface", profile=RecenteredSkellamProfile(
                t=1., k_up=.2 + (.1*index if distinct else 0), k_down=.4))

    surfaces = []
    if branches:
        from orgui.datautils.xrayutils.CTRfilm import SublatticeFilm
        partition = ({"LaO": [0, 1], "NiO2": [2, 3, 4]} if branches == 2 else
                     {"La": [0], "Ni": [2], "O": [1, 3, 4]})
        selections = parent.define_sublattices(partition)
        pairs = {}
        for i, (name, selected) in enumerate(selections.items()):
            cap = surface(selected, i)
            surfaces.append(cap)
            pairs[name] = Film(selected, width_layers=40, name=name), cap
        film = SublatticeFilm(pairs, name="film")
        components = [film]
    else:
        cap = surface(parent)
        surfaces.append(cap)
        components = [Film(parent, width_layers=40, name="film"), cap]
    interface = EpitaxyInterface(parent, bulk, name="interface")
    interface.basis[:] = [.15, 0., 1., 0.]
    components.insert(0, interface)
    crystal = SXRDCrystal(bulk, *components,
                          stacking=np.arange(1, len(components)+1))
    crystal.setEnergy(10000.)
    crystal.dwba.set_ctr_geometry(alpha_i=.03)
    return crystal, surfaces


def rods(count):
    """Return specular and two asymmetric reference-HKL rods (r.l.u.)."""
    ell = np.linspace(.12, 1.73, count)
    return [(np.full(count, h), np.full(count, k), ell)
            for h, k in [(0., 0.), (1., 0.), (1., 1.)]]


def objective(crystal, grid, calculation, batched):
    """Evaluate a complete three-rod objective without mutating its model."""
    scope = (crystal.dwba.batch() if calculation == "dwba" else
             _kinematic_rod_batch(crystal)) if batched else nullcontext()
    with scope:
        return [crystal.dwba.evaluate(*hkl).total_amplitude
                if calculation == "dwba" else crystal.F(*hkl) for hkl in grid]


def main():
    """Record raw medians and overhead ratios, with correctness checks first."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--points", type=int, nargs="+", default=[32, 512, 4096])
    parser.add_argument("--rounds", type=int, default=5)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--calculations", nargs="+", choices=["kinematic", "dwba"],
                        default=["kinematic", "dwba"])
    parser.add_argument("--output")
    parser.add_argument("--modes", nargs="+",
                        choices=["public", "warm_fit", "roughness_update"],
                        default=["public", "warm_fit", "roughness_update"])
    parser.add_argument("--ordinary-only", action="store_true")
    args = parser.parse_args()
    variants = {"ordinary": model()}
    if not args.ordinary_only:
        variants.update(two_equal=model(2), three_equal=model(3),
                        two_distinct=model(2, distinct=True),
                        three_distinct=model(3, distinct=True))
    report = {"python": platform.python_version(), "numpy": np.__version__,
              "platform": platform.platform(), "native": HAS_CPP_ACCEL,
              "backend": CTR_ACCEL_BACKEND, "logical_cpus": os.cpu_count(),
              "threads": args.threads, "rods": 3,
              "rounds": args.rounds, "repeats": args.repeats,
              "module_paths": {name: sys.modules[
                  'orgui.datautils.xrayutils.' + name].__file__
                  for name in ['CTRcalc', 'CTRuc', 'CTRfilm']}, "timings": []}
    with ctr_threads(args.threads):
        for count in args.points:
            grid = rods(count)
            for calculation in args.calculations:
                reference = objective(variants["ordinary"][0], grid, calculation, False)
                for name in ["two_equal", "three_equal"]:
                    if name not in variants:
                        continue
                    values = objective(variants[name][0], grid, calculation, False)
                    for actual, expected in zip(values, reference):
                        assert_allclose(actual, expected, rtol=2e-9, atol=2e-10)
                for mode in args.modes:
                    samples = {name: [] for name in variants}
                    counters_before = {name: crystal.dwba.cache_info()
                                       for name, (crystal, _) in variants.items()}
                    for turn in range(args.rounds):
                        names = list(variants)
                        names = names[turn % len(names):] + names[:turn % len(names)]
                        for name in names:
                            crystal, surfaces = variants[name]
                            scope = (ctr_fitting(threads=args.threads)
                                     if mode != "public" else nullcontext())
                            with scope:
                                objective(crystal, grid, calculation, mode != "public")
                                start = perf_counter()
                                for repeat in range(args.repeats):
                                    if mode == "roughness_update":
                                        for i, cap in enumerate(surfaces):
                                            cap.basis[1] = (.2 + .01*((repeat+1) % 2)
                                                            + (.1*i if
                                                               "distinct" in name
                                                               else 0))
                                    objective(crystal, grid, calculation,
                                              mode != "public")
                                samples[name].append(
                                    (perf_counter()-start)/args.repeats)
                            # Restore physical state before another timed variant.
                            for i, cap in enumerate(surfaces):
                                cap.basis[1] = .2 + (.1*i if "distinct" in name else 0)
                    medians = {name: median(values) for name, values in samples.items()}
                    entry = {"points_per_rod": count, "calculation": calculation,
                             "mode": mode, "seconds": medians,
                             "ratio_to_ordinary": {name: value/medians["ordinary"]
                                                   for name, value in medians.items()},
                             "samples_seconds": samples,
                             "dwba_counter_deltas": {
                                 name: {key: value - counters_before[name].get(key, 0)
                                        for key, value in
                                        crystal.dwba.cache_info().items()
                                        if isinstance(value, int) and key.endswith(
                                            ('hits', 'misses', 'builds', 'solves'))}
                                 for name, (crystal, _) in variants.items()}}
                    report["timings"].append(entry)
                    print(json.dumps({k: v for k, v in entry.items()
                                      if k not in ('samples_seconds',
                                                   'dwba_counter_deltas')}), flush=True)
    if args.output:
        from pathlib import Path
        output = Path(args.output)
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(json.dumps(report, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
