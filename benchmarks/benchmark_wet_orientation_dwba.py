"""Time four orientations and two wet terrace heights against eight flat crystals.

Run from the checkout with python benchmarks/benchmark_wet_orientation_dwba.py.
Use --manual-only for the reference measurement before enabling the new model.
"""

import argparse
from contextlib import ExitStack
import gc
import os
from pathlib import Path
from statistics import median
import sys
from time import perf_counter

for variable in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ[variable] = "1"
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from numpy.testing import assert_allclose  # noqa: E402
from orgui.datautils.xrayutils.test.test_CTRwet_orientation_dwba import (  # noqa: E402
    _manual_mix,
    _manual_results,
    _rays,
    _wet_flat,
    _wet_wrapper,
)


def _measure(calculate):
    start = perf_counter()
    result = calculate()
    return result, perf_counter() - start


def main():
    """Measure a two-channel batch with equivalent native geometry and fields."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manual-only", action="store_true")
    parser.add_argument("--repeats", type=int, default=5)
    options = parser.parse_args()
    if options.repeats < 1:
        parser.error("--repeats must be positive")
    rays = _rays(24)
    kappa = 0.37
    flats = [[_wet_flat(turn, width) for width in (0, 1)] for turn in range(4)]
    wrapper = None if options.manual_only else _wet_wrapper(kappa)

    def manual():
        for pair in flats:
            for state in pair:
                state.dwba.clear_cache()
        with ExitStack() as scope:
            for pair in flats:
                for state in pair:
                    scope.enter_context(state.dwba.batch())
            reference = [
                _manual_results(flats, rays, channel) for channel in ("s", "p")
            ]
            for result in reference:
                _manual_mix(result, kappa, result[0][0].prepared)
        return reference

    def native(cached):
        with wrapper.dwba.batch():
            return [
                wrapper.dwba.evaluate(
                    *rays, polarization_i=ch, polarization_f=ch, cache_domains=cached
                )
                for ch in ("s", "p")
            ]

    methods = [("manual", manual)]
    if wrapper is not None:
        methods.append(("native", lambda: native(True)))
    timings = {name: [] for name, _ in methods}
    outputs = {}
    gc.collect()
    # Alternate the two normal workloads to reduce sensitivity to clock changes.
    for sample in range(options.repeats + 1):
        for name, calculate in methods if sample % 2 == 0 else reversed(methods):
            outputs[name], elapsed = _measure(calculate)
            if sample:
                timings[name].append(elapsed)
    manual_times = timings["manual"]
    print(f"Manual DWBA, 24 rays x 2 channels: {median(manual_times):.4f} s")
    if wrapper is not None:
        # Run the allocation-heavy reconstruction diagnostic last so its
        # cleanup does not fall into the timed manual or cached calculations.
        uncached_times = []
        for sample in range(options.repeats + 1):
            fresh, elapsed = _measure(lambda: native(False))
            if sample:
                uncached_times.append(elapsed)
        for channels in (outputs["native"], fresh):
            for actual, result in zip(channels, outputs["manual"]):
                expected = _manual_mix(result, kappa, actual.prepared)
                assert_allclose(
                    actual.field_intensity, expected, rtol=2e-10, atol=1e-18
                )
                assert_allclose(
                    actual.reflectivity,
                    expected * result[0][0].flux_factor,
                    rtol=2e-10,
                    atol=1e-18,
                )
        native_times = timings["native"]
        speedup = median(m / n for m, n in zip(manual_times, native_times))
        print(
            f"Native ensemble: {median(native_times):.4f} s; "
            f"median paired speedup {speedup:.2f}x; accuracy passed"
        )
        print(f"Full recomputation: {median(uncached_times):.4f} s")
        if all(native > manual for native, manual in zip(native_times, manual_times)):
            raise SystemExit("Cached DWBA was slower than manual on every sample.")


if __name__ == "__main__":
    from orgui.datautils.xrayutils.CTRoptics import optical_solver_workers

    with optical_solver_workers(1):
        main()
