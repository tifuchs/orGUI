"""Check the 0100 seed and time its full four-tilt prediction before/after caching.

Run from the checkout with python -m benchmarks.benchmark_ctr_domain_seed --help.
Input files are read-only. Numerical comparisons use float64 tolerances.
"""

import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import time
from unittest.mock import patch

if __name__ == "__main__":
    # A stalled native call cannot be interrupted by the worker's sample scheduler.
    command = "from benchmarks.benchmark_ctr_domain_seed import main; main()"
    try:
        process = subprocess.run(
            [sys.executable, "-c", command, *sys.argv[1:]], timeout=300, check=False
        )
    except subprocess.TimeoutExpired:
        raise SystemExit("Inconclusive: benchmark exceeded the five-minute limit.")
    raise SystemExit(process.returncode)

for _key in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ[_key] = "1"

import numpy as np  # noqa: E402
import scipy  # noqa: E402
from scipy.sparse import load_npz  # noqa: E402

from orgui.datautils.xrayutils import CTRuc  # noqa: E402
from orgui.datautils.xrayutils.CTRcalc import SXRDCrystal  # noqa: E402
from orgui.datautils.xrayutils.CTRincoherent import SurfaceHeightDomains  # noqa: E402


DIAGNOSTICS = Path("legacy/data_out/1V2/0065/diagnostics")
FILES = {
    "model": Path("settings/master/0100.xtal"),
    "metadata": Path("legacy/settings/1V2/0057_broad.json"),
    "grid": DIAGNOSTICS / "resolution_grid.npz",
    "kernel": DIAGNOSTICS / "resolution_kernel.npz",
    "reference": DIAGNOSTICS / "broad_corrected_seed.npz",
}
NAMES = ("tilt_0", "tilt_90", "tilt_180", "tilt_270")
TARGET = 6.344149142075084
RTOL = 2e-10
INTENSITY_ATOL = 1e-8


def _hash(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _model(root, metadata, *, native=False):
    crystal = SXRDCrystal.fromFile(str(root / FILES["model"]))
    reference = CTRuc.UnitCell(
        metadata["reference_a_A"], metadata["reference_angles_deg"]
    )
    crystal.setGlobalReferenceUnitCell(reference)
    crystal.setEnergy(metadata["energy_eV"])
    crystal.atten = metadata["kinematic_attenuation"]
    if native:
        basis = crystal.reference_rotation @ reference.B_mat
        matrices = []
        for rotation in metadata["domain_rotations"]:
            active = (basis @ rotation @ np.linalg.inv(basis)).T
            matrices.append(np.column_stack((active, np.zeros(3))))
        crystal.set_component_inc_domains(
            [cell.name for cell in crystal.uc_surface_list],
            matrices,
            [0.25] * 4,
            names=NAMES,
        )
    return SurfaceHeightDomains(
        crystal,
        surface="LaNiO3_surface",
        incoherent_fraction=metadata["physical"]["incoherent_fraction"],
    )


def _manual(model, rotations, hkl, *, collect=False):
    crystal = model.coherent_model
    mixed = np.zeros(hkl.shape[1])
    states = []
    for rotation in rotations:
        crystal.domains = [[(rotation, 1.0)] for _ in crystal.uc_surface_list]
        intensity = model.F2(*hkl)
        mixed += intensity / len(rotations)
        if collect:
            states.append(intensity)
    return (mixed, np.stack(states)) if collect else mixed


def _checked(actual, expected, *, atol, rtol=RTOL):
    actual, expected = np.asarray(actual), np.asarray(expected)
    if actual.shape != expected.shape or not (
        np.isfinite(actual).all() and np.isfinite(expected).all()
    ):
        raise ValueError("Shape mismatch or nonfinite reference/prediction")
    np.testing.assert_allclose(actual, expected, atol=atol, rtol=rtol)
    return float(np.max(np.abs(actual - expected)))


def _predict(intensity, kernel, groups, observed, error):
    amplitude = np.sqrt(kernel @ intensity)
    scales = np.bincount(groups, amplitude * observed / error**2) / np.bincount(
        groups, (amplitude / error) ** 2
    )
    residual = (scales[groups] * amplitude - observed) / error
    return amplitude, scales, residual, float(np.mean(residual**2))


def main():
    """Capture a frozen manual reference, or compare a candidate with that reference."""
    parser = argparse.ArgumentParser(
        prog="python -m benchmarks.benchmark_ctr_domain_seed", description=__doc__
    )
    parser.add_argument("--ctr-root", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True, help="New JSON report")
    parser.add_argument(
        "--reference",
        type=Path,
        required=True,
        help="Private .npz of named tilt intensities, written before and read after",
    )
    parser.add_argument(
        "--baseline", type=Path, help="Before-stage JSON. Enables native comparison"
    )
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument(
        "--seconds",
        type=int,
        default=280,
        help="Wall-clock budget with scheduling margin",
    )
    args = parser.parse_args()
    if args.baseline and not hasattr(SXRDCrystal, "set_component_inc_domains"):
        parser.error("After-stage check requires the implemented native domain API")
    if args.output.exists() or (not args.baseline and args.reference.exists()):
        parser.error("Choose new output paths; frozen references are never overwritten")
    if args.reference.suffix != ".npz" or args.repeats < 3 or args.seconds <= 0:
        parser.error(
            "Use a .npz reference, at least three samples, and a positive time budget"
        )
    start = time.perf_counter()
    hashes = {str(p.as_posix()): _hash(args.ctr_root / p) for p in FILES.values()}
    baseline = json.loads(args.baseline.read_text()) if args.baseline else None
    if baseline and (
        baseline["input_sha256"] != hashes
        or baseline["reference_sha256"] != _hash(args.reference)
    ):
        raise ValueError("Inputs or frozen manual reference differ from the baseline")
    metadata = json.loads((args.ctr_root / FILES["metadata"]).read_text())
    model = _model(args.ctr_root, metadata)
    rotations = np.asarray(metadata["domain_rotations"])
    with np.load(args.ctr_root / FILES["grid"]) as grid:
        data, hkl = grid["data"], grid["hkl"].T
    kernel = load_npz(args.ctr_root / FILES["kernel"])
    with np.load(args.ctr_root / FILES["reference"]) as reference:
        np.testing.assert_array_equal(reference["data"], data)
        archived = {k: reference[k] for k in ("amplitude", "scales", "residual")}
    if len(data) != 5596 or (data[:, :2] == 0).all(axis=1).any() or len(rotations) != 4:
        raise ValueError("Expected the non-specular four-domain 0100 seed")
    groups = np.unique(data[:, :2], axis=0, return_inverse=True)[1]
    observables = (kernel, groups, data[:, 3], data[:, 4])
    errors = {}

    def check_output(values):
        amp, scales, residual, chi = values
        differences = {
            "amplitude": _checked(amp, archived["amplitude"], atol=1e-9),
            "scale": _checked(scales, archived["scales"], atol=1e-12),
            "residual_sigma": _checked(
                residual, archived["residual"], atol=1e-7, rtol=0
            ),
            "chi2_N": _checked(chi, TARGET, atol=1e-8, rtol=0),
        }
        for key, difference in differences.items():
            errors[key] = max(errors.get(key, 0.0), difference)

    # The untimed numerical warm-up also establishes all four named states.
    warm = time.perf_counter()
    mixed, states = _manual(model, rotations, hkl, collect=True)
    check_output(_predict(mixed, *observables))
    estimated = time.perf_counter() - warm
    methods = {"manual": lambda: _manual(model, rotations, hkl)}
    sample = np.linspace(0, hkl.shape[1] - 1, 12, dtype=int)
    checks = {"manual": lambda: _manual(model, rotations, hkl[:, sample])}
    if baseline:
        with np.load(args.reference) as frozen:
            expected = frozen["intensities"]
        errors["manual_nodes"] = _checked(states, expected, atol=INTENSITY_ATOL)
        native = _model(args.ctr_root, metadata, native=True)
        for name, values in zip(NAMES, expected, strict=True):
            errors[name] = _checked(
                native.F2(*hkl, domain_id=name), values, atol=INTENSITY_ATOL
            )
        methods["cached"] = lambda: native.F2(*hkl, cache_domains=True)
        warm = time.perf_counter()
        errors["cached_mixture"] = _checked(
            methods["cached"](), mixed, atol=INTENSITY_ATOL
        )
        estimated += time.perf_counter() - warm
        checks["cached"] = lambda: native.F2(*hkl[:, sample], cache_domains=True)
        checks["uncached"] = lambda: native.F2(*hkl[:, sample], cache_domains=False)

    counts = {}
    for key, calculate in checks.items():
        with patch.object(
            CTRuc.UnitCell, "F_bulk", autospec=True, side_effect=CTRuc.UnitCell.F_bulk
        ) as calls:
            errors[key + "_probe"] = _checked(
                calculate(), mixed[sample], atol=INTENSITY_ATOL
            )
            counts[key] = calls.call_count

    times = {name: [] for name in methods}
    for i in range(args.repeats):
        if time.perf_counter() - start + estimated * 1.15 > args.seconds:
            break
        cycle = time.perf_counter()
        order = tuple(methods) if i % 2 == 0 else tuple(reversed(methods))
        for name in order:
            tick = time.perf_counter()
            intensity = methods[name]()
            values = _predict(intensity, *observables)
            times[name].append(time.perf_counter() - tick)
            _checked(intensity, mixed, atol=INTENSITY_ATOL)
            check_output(values)
        estimated = time.perf_counter() - cycle
        print(f"Finished timing sample {i + 1}", flush=True)
    if len(times["manual"]) < 3:
        raise SystemExit(
            "Inconclusive: fewer than three full-grid samples fit the time budget."
        )
    if not baseline:
        args.reference.parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(args.reference, intensities=states)
    median = {k: float(np.median(v)) for k, v in times.items()}
    report = dict(
        workload="0100/0065 broad seed, four equal tilts, fixed kernel, fitted scales",
        commit=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
        input_sha256=hashes,
        reference_sha256=_hash(args.reference),
        names=NAMES,
        script_sha256=_hash(Path(__file__)),
        platform=platform.platform(),
        cpu=platform.processor(),
        python=platform.python_version(),
        numpy=np.__version__,
        scipy=scipy.__version__,
        backend=CTRuc.CTR_ACCEL_BACKEND,
        threads=1,
        nodes=hkl.shape[1],
        observations=len(data),
        rods=int(groups.max() + 1),
        chi2_N=values[-1],
        max_abs_errors=errors,
        bulk_calls_12_nodes=counts,
        timing_seconds=times,
        median_seconds=median,
        budget_seconds=args.seconds,
        elapsed_seconds=time.perf_counter() - start,
    )
    if baseline:
        paired = np.asarray(times["cached"]) / times["manual"]
        report["paired_time_reduction_percent"] = float(100 * (1 - np.median(paired)))
        comparable = all(
            report[key] == baseline[key]
            for key in (
                "platform",
                "cpu",
                "backend",
                "python",
                "numpy",
                "scipy",
                "threads",
                "nodes",
                "observations",
            )
        )
        report["frozen_timing_comparable"] = comparable
        if comparable:
            report["vs_frozen_time_reduction_percent"] = 100 * (
                1 - median["cached"] / baseline["median_seconds"]["manual"]
            )
        status = "cached_faster" if np.median(paired) < 1 else "recheck_on_idle_host"
        if np.all(paired > 1):
            status = "profile_paired_regression"
        elif comparable and min(times["cached"]) > max(
            baseline["timing_seconds"]["manual"]
        ):
            status = "investigate_shared_path_or_host_drift"
        report["performance_gate"] = status
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(
        json.dumps(
            {
                "median_seconds": median,
                "chi2_N": values[-1],
                "elapsed_seconds": report["elapsed_seconds"],
            }
        )
    )
    if baseline and report["performance_gate"] != "cached_faster":
        raise SystemExit(f"Performance follow-up: {report['performance_gate']}")
