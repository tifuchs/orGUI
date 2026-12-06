"""Time one native CTR calculation at a time with fixed BLAS thread counts.

Run using python -m benchmarks.benchmark_ctr_scattering_threads. Pass
--baseline-native to interleave one-thread samples from a saved release binary
and verify identical outputs. Optional --ctr-root enables the archived 0100 fit.
"""

import argparse
from contextlib import ExitStack
from hashlib import sha256
import importlib.util
import json
import os
from pathlib import Path
import platform
from statistics import median
import sys
from time import perf_counter


def archived_prediction(root):
    from benchmarks.benchmark_ctr_domain_seed import FILES, TARGET, _model, _predict
    import numpy as np
    from scipy.sparse import load_npz

    metadata = json.loads((root / FILES["metadata"]).read_text())
    model = _model(root, metadata, native=True)
    with np.load(root / FILES["grid"]) as grid:
        data, hkl = grid["data"], grid["hkl"].T
    kernel = load_npz(root / FILES["kernel"])
    groups = np.unique(data[:, :2], axis=0, return_inverse=True)[1]

    def predict():
        intensity = model.F2(*hkl, cache_domains=True)
        return _predict(intensity, kernel, groups, data[:, 3], data[:, 4])

    np.testing.assert_allclose(predict()[-1], TARGET, rtol=0, atol=1e-8)
    return predict


def workloads(stack):
    import copy
    import numpy as np
    from orgui.datautils.xrayutils.CTRcalc import SXRDCrystal
    from orgui.datautils.xrayutils.CTRfilm import Film
    from orgui.datautils.xrayutils.CTRuc import UnitCell

    rng = np.random.default_rng(20260831)
    cell = UnitCell([3.8, 3.8, 5.6], [90., 90., 90.])
    for position in rng.random((48, 3)):
        cell.addAtom("Si", position, .15, .22, 1.)
    cell.setEnergy(12000.)
    film = Film(copy.deepcopy(cell), name="film")
    film.basis[0] = 8.
    crystal = SXRDCrystal(cell, film, stacking=np.array([1]))
    crystal.dwba.set_ctr_geometry(alpha_i=np.deg2rad(.2))

    for count in (32, 4096):
        kin_hkl = (np.ones(count), np.zeros(count), np.linspace(.1001, 2.998, count))
        yield f"kinematic_film_{count}", lambda hkl=kin_hkl: crystal.F(*hkl)

    def scatter(p):
        result = crystal.dwba.evaluate_prepared(p)
        return result.F_atomic, result.F_reference, result.total_amplitude

    def cold():
        crystal.dwba.clear_cache()
        return scatter(crystal.dwba.prepare(1., 0., np.linspace(.1001, 2.998, 512)))

    yield "dwba_cold_512", cold
    stack.enter_context(crystal.dwba.batch())
    for count in (128, 129, 512):
        rod = np.linspace(.1001, 2.998, count)
        prepared = crystal.dwba.prepare(1., 0., rod)
        yield f"dwba_prepared_{count}", lambda p=prepared: scatter(p)


def load_native(path):
    if path:
        name = "orgui.datautils.xrayutils._CTRcalc_cpp"
        spec = importlib.util.spec_from_file_location(name, path)
        ext = importlib.util.module_from_spec(spec)
        sys.modules[name] = ext
        spec.loader.exec_module(ext)
    from orgui.datautils.xrayutils import CTRuc
    CTRuc.set_accel_backend("cpp")
    return sha256(Path(CTRuc._CTRcalc_cpp.__file__).read_bytes()).hexdigest()


def measure(calculate, n, fixed_thread_cpus):
    import numpy as np
    from orgui.datautils.xrayutils import ctr_threads

    with ExitStack() as stack:
        if n > 0 and fixed_thread_cpus:
            import psutil
            process = psutil.Process()
            stack.callback(process.cpu_affinity, process.cpu_affinity())
            process.cpu_affinity(fixed_thread_cpus[:n])
        stack.enter_context(ctr_threads(n))
        start = perf_counter()
        result = calculate()
        elapsed = (perf_counter() - start) * 1000
    arrays = result if isinstance(result, tuple) else (result,)
    checksum = sha256()
    for array in arrays:
        values = np.ascontiguousarray(array)
        if not np.isfinite(values).all():
            raise ValueError("Nonfinite benchmark output")
        checksum.update(values.tobytes())
    return elapsed, checksum.hexdigest()


def cases(root):
    with ExitStack() as stack:
        yield from workloads(stack)
    if root:
        yield "lanio3_0100_prediction", archived_prediction(root)


def serve_baseline(connection, args):
    """Wait for the parent between serial samples so only one build is active."""
    with connection:
        connection.send(load_native(args.baseline_native))
        workloads_iter = cases(args.ctr_root)
        while connection.recv() == "prepare":
            label, calculate = next(workloads_iter)
            connection.send(label)
            while (command := connection.recv()) == "measure":
                connection.send(measure(calculate, 1, args.fixed_thread_cpus))
            if command != "advance":
                raise ValueError(f"Unexpected benchmark command {command}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native", type=Path, help="Optional candidate extension")
    parser.add_argument("--baseline-native", type=Path,
                        help="Alternate with this saved extension at one thread")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--ctr-root", type=Path, help="LaNiO3/CTR archive directory")
    parser.add_argument("--threads", nargs="+", type=int, default=[1, 2, 4, 0])
    parser.add_argument("--trials", type=int, default=5)
    parser.add_argument("--fixed-thread-cpus", type=int, nargs="+", metavar="CPU",
                        help="Pin a fixed limit N to the first N listed logical CPUs")
    args = parser.parse_args()
    if args.trials < 1 or min(args.threads) < 0:
        parser.error("Provide positive trials and nonnegative thread counts")
    if args.fixed_thread_cpus and (
        len(args.fixed_thread_cpus) != len(set(args.fixed_thread_cpus))
        or len(args.fixed_thread_cpus) < max(args.threads)
    ):
        parser.error("Provide a distinct logical CPU for each fixed thread")
    for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                "NUMEXPR_NUM_THREADS", "NUMBA_NUM_THREADS"):
        os.environ[key] = "1"

    report = dict(native_sha256=load_native(args.native), cpu=platform.processor(),
                  logical_cpus=os.cpu_count(), python=platform.python_version(),
                  trials=args.trials, fixed_thread_cpus=args.fixed_thread_cpus,
                  timings_ms={})
    if args.ctr_root:
        from benchmarks.benchmark_ctr_domain_seed import FILES
        report["archive_inputs_sha256"] = {
            path.as_posix(): sha256((args.ctr_root / path).read_bytes()).hexdigest()
            for path in FILES.values()
        }
    with ExitStack() as stack:
        configurations = list(dict.fromkeys(args.threads))
        if args.baseline_native:
            from multiprocessing import get_context
            context = get_context("spawn")
            pipe, child = context.Pipe()
            process = context.Process(target=serve_baseline, args=(child, args))
            process.start()
            child.close()
            stack.callback(process.join)
            stack.callback(pipe.close)
            report["baseline_sha256"] = pipe.recv()
            configurations.insert(0, "before")
        for label, calculate in cases(args.ctr_root):
            if args.baseline_native:
                pipe.send("prepare")
                if pipe.recv() != label:
                    raise RuntimeError("Benchmark builds selected different workloads")
            expected = None
            times = {key: [] for key in configurations}
            for trial in range(args.trials + 1):
                first = trial % len(configurations)
                order = configurations[first:] + configurations[:first]
                for key in order:
                    if key == "before":
                        pipe.send("measure")
                        elapsed, digest = pipe.recv()
                    else:
                        elapsed, digest = measure(
                            calculate, key, args.fixed_thread_cpus
                        )
                    if expected is None:
                        expected = digest
                    if expected != digest:
                        raise ValueError(f"{label} output changed for setting {key}")
                    if trial:
                        times[key].append(elapsed)
            if args.baseline_native:
                pipe.send("advance")
            medians = {key: median(rows) for key, rows in times.items()}
            report["timings_ms"][label] = dict(median=medians, samples=times,
                                                digest=expected)
            print(label, medians, flush=True)
            args.output.write_text(json.dumps(report, indent=2) + "\n")
        if args.baseline_native:
            pipe.send("finish")


if __name__ == "__main__":
    main()
