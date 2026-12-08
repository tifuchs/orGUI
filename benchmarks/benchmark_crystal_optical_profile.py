"""Time crystal-owned optical fits against an installed pre-change checkout.

Run the same file once per checkout with PYTHONPATH pointing at that checkout.
For example, pass path/to/0100.xtal LaNiO3 --cpu 2 --output run.json.
Each case measures warm single-thread wall time on the supplied structural
model. The scan coordinates are synthetic. File I/O and fit setup are excluded.
"""

import argparse
import gc
import json
from pathlib import Path
import statistics
import time

import numpy as np

from orgui.datautils.xrayutils import CTRplotutil, ctr_threads
from orgui.datautils.xrayutils.CTRcalc import SXRDCrystal
from orgui.datautils.xrayutils.CTRdwba import DWBAState
from orgui.datautils.xrayutils.CTRopt import CTROptimizer
from orgui.datautils.xrayutils.CTRopticalfit import OpticalProfileModel


def measure(function, repeats):
    """Return median and individual batch times in milliseconds per call."""
    start = time.perf_counter()
    assert np.isfinite(function()).all()
    duration = time.perf_counter() - start
    count = min(64, max(1, round(0.075 / max(duration, 1e-6))))
    samples = []
    for _ in range(repeats):
        gc.collect()
        start = time.perf_counter()
        for _ in range(count):
            value = function()
        samples.append(1000 * (time.perf_counter() - start) / count)
        assert np.isfinite(value).all()
    return {"median_ms": statistics.median(samples), "samples_ms": samples,
            "batch_size": count}


def measurements(points):
    """An absolute equal-angle specular scan with s polarization."""
    reduction = CTRplotutil.MeasurementReduction(
        "reflectivity", CTRplotutil.PolarizationReduction(1.0, "s", None)
    )
    scan = CTRplotutil.CTR(
        (0, 0), np.linspace(0.035, 0.35, points), np.ones(points),
        np.full(points, 0.01), reduction=reduction,
        scan_geometry=CTRplotutil.CTRScanGeometry("eq"),
    )
    return CTRplotutil.CTRCollection([scan])


def benchmark(path, film, repeats, operations):
    """Benchmark the public paths and their legacy equivalents."""
    crystal = SXRDCrystal.fromFile(path)
    crystal.clearParameters()
    owned = hasattr(DWBAState, "profile")
    result = {}
    ell = np.linspace(0.15, 0.65, 128)
    alpha = np.deg2rad(np.linspace(0.065, 0.55, 128))
    crystal.dwba.set_ctr_geometry(alpha_i=0.004)
    scan_index = 0

    def direct_xrr():
        nonlocal scan_index
        scan_index += 1
        return crystal.specular_reflectivity(alpha + scan_index * 1e-10)

    if "direct" in operations:
        result["direct_xrr_128"] = measure(direct_xrr, repeats)
    if "offspec" in operations:
        result["off_specular_dwba_128"] = measure(
            lambda: crystal.dwba.evaluate(1, 0, ell).total_amplitude, repeats)
    profile = crystal.dwba.profile if owned else OpticalProfileModel.from_model(crystal)
    if "slabs" in operations:
        if owned:
            profile.water_slice_width = 0.25
        frozen = profile.freeze() if owned else profile

        def slab_xrr():
            nonlocal scan_index
            scan_index += 1
            return frozen.reflectivity(alpha + scan_index * 1e-10)

        result["frozen_slab_xrr_128"] = measure(slab_xrr, repeats)
    gain = profile.augment_film(film, density_gain=0.02)
    gain.addFitParameter("density_gain", limits=(0.0, 0.3))
    for points in (64, 512) if "fit" in operations else ():
        rods = measurements(points)
        fit = (CTROptimizer(crystal, rods, calculation="xrr") if owned
               else CTROptimizer(profile, rods))
        fit.prepareFit()
        proposal = 0.02

        def trial():
            nonlocal proposal
            proposal = 0.03 if proposal == 0.02 else 0.02
            return fit.flat_prediction([proposal])

        result[f"xrr_trial_{points}"] = measure(trial, repeats)

    if "edited" not in operations:
        return result
    if owned:
        def full():
            return crystal.dwba.evaluate_from_glancing(0, 0, alpha, alpha).reflectivity
    else:
        from orgui.datautils.xrayutils._CTRoptical_snapshot import _source_groups
        from orgui.datautils.xrayutils._CTRoptical_validation import _full_channel

        # Give the legacy adapter its prepared source groups just once.
        groups = tuple(_source_groups(crystal))

        def full():
            pairs = tuple(zip(groups, profile._rendered_groups(), strict=True))
            return _full_channel(pairs, alpha, "s", profile)

    def edited_dwba():
        gain.basis[0] = 0.03 if gain.basis[0] == 0.02 else 0.02
        return full()

    result["edited_specular_dwba_128"] = measure(edited_dwba, repeats)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("crystal", type=Path)
    parser.add_argument("film")
    parser.add_argument("--cpu", type=int, help="Pin the worker to one logical CPU")
    parser.add_argument("--repeats", type=int, default=7)
    parser.add_argument("--output", type=Path)
    options = ("direct", "offspec", "slabs", "fit", "edited")
    parser.add_argument("--operations", choices=options, nargs="+", default=options)
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("--repeats must be positive")
    if args.cpu is not None:
        import psutil
        psutil.Process().cpu_affinity([args.cpu])
    with ctr_threads(1):
        result = benchmark(args.crystal, args.film, args.repeats, args.operations)
    report = json.dumps(result, indent=2)
    if args.output:
        args.output.write_text(report + "\n", encoding="utf-8")
    print(report)


if __name__ == "__main__":
    main()
