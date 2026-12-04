"""Compare cached, complete and legacy manual domain mixtures on a portable stack."""

import argparse
import copy
import gc
import json
import os
from pathlib import Path
from statistics import median
import time
import tracemalloc
from unittest.mock import patch

for _variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                  "NUMEXPR_NUM_THREADS"):
    os.environ[_variable] = "1"

import numpy as np  # noqa: E402

from orgui.datautils.xrayutils import CTRuc  # noqa: E402
from orgui.datautils.xrayutils.CTRfilm import Film  # noqa: E402
from orgui.datautils.xrayutils.test.test_CTRdomain_integration import (  # noqa: E402
    _NAMES, _QUARTER_TURN, _WEIGHTS, _material, _plain_amplitudes, _stack, _wrapper,
)


def _measure_work(calculate):
    calls = 0
    original = CTRuc.UnitCell.F_bulk

    def bulk(*args, **kwargs):
        nonlocal calls
        calls += 1
        return original(*args, **kwargs)

    with patch.object(CTRuc.UnitCell, "F_bulk", bulk):
        calculate()
    gc.collect()
    tracemalloc.start()
    try:
        calculate()
        _, peak = tracemalloc.get_traced_memory()
    finally:
        tracemalloc.stop()
    return {"bulk_calls": calls, "peak_traced_bytes": peak}


def _check(actual, expected):
    np.testing.assert_allclose(actual, expected, atol=1e-8, rtol=2e-10)
    return float(np.max(np.abs(actual - expected)))


def _workload(mode, coords):
    kappa = .37
    height = mode != "tilt"
    tilted = mode != "height"
    rotations = [np.linalg.matrix_power(_QUARTER_TURN, turn)
                 for turn in range(4 if tilted else 1)]
    weights = _WEIGHTS if tilted else (1.,)
    names = _NAMES if tilted else (None,)
    if height:
        model = _wrapper(kappa)
        crystal = model.coherent_model
    else:
        crystal = _stack([Film(_material(0), width_layers=4, name="film")])
        model = crystal
        matrices = [np.column_stack((rotation, np.zeros(3))) for rotation in rotations]
        crystal.set_component_inc_domains("film", matrices, weights, names=names)
    if not tilted:
        crystal.set_component_inc_domains(["film", "surface"], [], [], names=[])

    manual = copy.deepcopy(model)
    manual_crystal = manual.coherent_model if height else manual
    manual_crystal.set_component_inc_domains(
        [component.name for component in manual_crystal.uc_surface_list],
        [], [], names=[])

    def legacy():
        # Historical loop: one reciprocal query rotation on every film/surface
        # and ordinary semi-infinite substrate at the experimental coordinates.
        total = 0.
        for rotation, weight in zip(rotations, weights):
            manual_crystal.domains = [[(rotation.T, 1.)]
                                      for _ in manual_crystal.uc_surface_list]
            total = total + weight * manual.F2(*coords)
        return total

    expected = 0.
    named_errors = {}
    for turn, (name, weight) in enumerate(zip(names, weights)):
        # Independent atom-coordinate rotation and ordinary coherent films at
        # the two signed heights. No domain handler or finite planner here.
        short, tall = _plain_amplitudes(turn, coords)
        if height:
            mean = .25 * short + .75 * tall
            oracle = (1-kappa) * abs(mean)**2 + kappa * (
                .25 * abs(short)**2 + .75 * abs(tall)**2)
        else:
            oracle = abs(short)**2
        named_errors[str(name)] = {
            str(cache): _check(model.F2(*coords, domain_id=name, cache_domains=cache),
                               oracle) for cache in (True, False)}
        expected = expected + weight * oracle

    functions = {"manual": legacy, "cached": lambda: model.F2(*coords),
                 "complete": lambda: model.F2(*coords, cache_domains=False)}
    result = {"named_max_abs_error": named_errors, "paths": {}}
    # This validation also warms up every path before paired timing.
    for name, calculate in functions.items():
        result["paths"][name] = {"max_abs_error": _check(calculate(), expected)}
    return functions, result


def main():
    """Measure five interleaved repetitions and one separately traced call per path."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    CTRuc.set_accel_backend("cpp")
    ell = np.linspace(.119, 2.779, 512)
    h = np.tile([1., -2., 1., 2.], 128)
    k = np.tile([-1., 1., 0., 1.], 128)
    report = {
        "nodes": len(ell), "backend": CTRuc.CTR_ACCEL_BACKEND, "threads": 1,
        "kappa": .37, "height_indices": [-2, -1], "height_weights": [.25, .75],
        "tilt_degrees": [0, 90, 180, 270], "tilt_weights": _WEIGHTS,
        "timing": {
            "unit": "seconds per F2 prediction", "samples": 5,
            "order": "rotate manual, cached and complete positions each repetition",
            "outside": "fixture construction, manual clone, atom oracle and warm-up",
            "inside": "domain selection, per-call materialization and F2 reduction",
        },
        "memory": "peak tracemalloc bytes per warm call, excluding untracked native",
        "legacy": "same-checkout ordinary height solver and manual coherent rotations",
        "workloads": {},
    }
    for mode in ("height", "tilt", "combined"):
        functions, result = _workload(mode, (h, k, ell))
        names = list(functions)
        samples = {name: [] for name in names}
        for i in range(5):
            order = names[i % len(names):] + names[:i % len(names)]
            for name in order:
                start = time.perf_counter()
                functions[name]()
                samples[name].append(time.perf_counter() - start)
        for name in names:
            result["paths"][name].update(
                samples_s=samples[name], median_s=median(samples[name]),
                **_measure_work(functions[name]))
        report["workloads"][mode] = result
        args.output.write_text(json.dumps(report, indent=2), encoding="utf-8")
        print(mode, {n: (round(median(samples[n]), 4), result["paths"][n]["bulk_calls"])
                     for n in names}, flush=True)


if __name__ == "__main__":
    main()
