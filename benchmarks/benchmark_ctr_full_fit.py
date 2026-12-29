"""Time warm CTR predictions while changing the complete structural model.

Run with python -m benchmarks.benchmark_ctr_full_fit from the checkout.
Use --reference FILE to compare with predictions saved using --save FILE.
"""

import argparse
import copy
from pathlib import Path
from statistics import median
from time import perf_counter

import numpy as np

from orgui.datautils.xrayutils import CTRfilm, CTRuc, ctr_fitting
from orgui.datautils.xrayutils.CTRcalc import SXRDCrystal
from orgui.datautils.xrayutils.CTRopt import CTROptimizer
from orgui.datautils.xrayutils.CTRplotutil import CTR, CTRCollection
from orgui.datautils.xrayutils.CTRresolution import GaussianResolution
from orgui.datautils.xrayutils.test._poisson_oracle import layered_cell


def _optimizer(layers, lattice, rods, *, source_points=50001, surface_time=0.,
               prepare=True, **resolution_options):
    bulk = layered_cell(layers, "substrate")
    cell = layered_cell(layers, "material")
    if layers == 2:
        cell.basis[:, 6] *= .7
        cell.basis_0[:] = cell.basis
    interface = CTRfilm.EpitaxyInterface(
        copy.deepcopy(cell), copy.deepcopy(bulk), name="interface"
    )
    interface.basis[:] = interface.basis_0[:] = [.1, 0., 1., .03]
    film = CTRfilm.Film(cell, width_layers=40, name="film")
    # Keep t=0 for historical --reference files. A rate-only benchmark needs
    # positive elapsed time or changing k_up leaves the entire profile flat.
    surface = CTRfilm.SkellamSurface(
        copy.deepcopy(cell), profile=CTRfilm.RecenteredSkellamProfile(t=surface_time),
        boundary=CTRfilm.LegacySurfaceBoundary(), name="surface"
    )
    crystal = SXRDCrystal(bulk, interface, film, surface, stacking=np.arange(1, 4))
    crystal.setEnergy(10000)
    crystal.apply_stacking()
    surface.addFitParameter("k_up", name="growth", limits=(0., 4.))
    for name, target in (
        ("bulk_z", bulk), ("interface_z", interface.uc_top),
        ("film_z", film.unitcell), ("surface_z", surface.unitcell),
    ):
        target.addFitParameter((0, 3), name=name, limits=(-.1, .1))
    if lattice:
        crystal.addFitParameter({
            "interface": {"cell": "top", "lattice": "c"},
            "film": {"cell": "unitcell", "lattice": "c"},
            "surface": {"cell": "terminations", "lattice": "c"},
        }, (5., 7.), name="linked_c")
    ell = np.linspace(.115, 3.81, 1200)
    measured = [
        CTR((h, 0), ell, np.ones_like(ell), np.ones_like(ell))
        for h in range(1, rods + 1)
    ]
    opt = CTROptimizer(crystal, CTRCollection(measured), scale_policy={"F": "fixed"})
    if source_points is not None:
        grid = {rod.ctr_id: np.linspace(.002, 4.002, source_points) for rod in measured}
        opt.set_resolution(
            GaussianResolution(.018), "convolve", grid=grid, **resolution_options
        )
    if prepare:
        opt.prepareFit()
    return opt


def main():
    """Report median milliseconds over nine changed trials after two warmups."""
    parser = argparse.ArgumentParser(description=__doc__)
    files = parser.add_mutually_exclusive_group()
    files.add_argument("--save", type=Path)
    files.add_argument("--reference", type=Path)
    args = parser.parse_args()
    CTRuc.set_accel_backend("cpp")
    print(CTRuc._CTRcalc_cpp.__file__)
    predictions = {}
    for layers, lattice, rods, threads in (
        (2, False, 1, 1), (4, True, 1, 1), (2, True, 4, 1), (2, True, 4, 4)
    ):
        key = f"layers{layers}_lattice{lattice}_rods{rods}_threads{threads}"
        times = []
        values = []
        with ctr_fitting(threads):
            opt = _optimizer(layers, lattice, rods)
            for i in range(11):
                fixed = {"growth": 1.01 + .001*i, "linked_c": 6.01 + .001*i}
                x = np.array([
                    fixed.get(name, .00011 * (i + 1) * (j + 1))
                    for j, name in enumerate(opt.fitparnames)
                ])
                start = perf_counter()
                result = opt.flat_prediction(x)
                times.append((perf_counter() - start) * 1000)
                values.append(result.copy())
        predictions[key] = np.stack(values)
        print(f"{key}  {median(times[2:]):.2f} ms")
    if args.save:
        with args.save.open("xb") as stream:
            np.savez(stream, **predictions)
    if args.reference:
        with np.load(args.reference) as expected:
            for key, result in predictions.items():
                np.testing.assert_allclose(result, expected[key], rtol=2e-10, atol=1e-9)


if __name__ == "__main__":
    main()
