"""Measure changing optical XRR proposals in alternating fresh worker processes."""

import argparse
import hashlib
import json
import os
import platform
import statistics
import subprocess
import sys
import time
from pathlib import Path


def _fixture(args):
    import numpy as np
    from orgui.datautils.xrayutils import CTRcalc, CTRplotutil

    root = Path(__file__).resolve().parents[1]
    rods = CTRplotutil.CTRCollection.fromCTRFile(
        root / "doc/source/_static/ctr_ruo2_tio2_00l.ctr"
    )
    rod = rods[0]
    rod._select_points(rod.l <= args.max_l)
    if not rod.l.size:
        raise ValueError("The requested upper L limit removes all points")
    rod.scan_geometry = CTRplotutil.CTRScanGeometry("eq")
    if args.states == 1:
        source = CTRcalc.SXRDCrystal.fromFile(
            str(root / "examples/CTR/RuO2_TiO2_finite_film_water.xtal")
        )
        source["RuO2surface"].attach_water(None)
        return source, rods, "RuO2"

    from orgui.datautils.xrayutils.test.test_CTRoptical_fit_performance import (
        _orientation_domains,
    )

    if args.ensemble == "domains":
        return _orientation_domains(args.states), rods, "film"

    from orgui.datautils.xrayutils.test._finite_optical_models import height_model

    source = height_model(policy="state_specific")
    # Keep two distinct physical terrace heights in each in-plane orientation.
    n = args.states // 2
    angles = np.arange(n) * (2 * np.pi / n)
    poses = [
        np.array(
            [
                [np.cos(a), -np.sin(a), 0, 0],
                [np.sin(a), np.cos(a), 0, 0],
                [0, 0, 1, 0],
            ]
        )
        for a in angles
    ]
    source.coherent_model.set_component_inc_domains(
        "film", poses, np.full(n, 1 / n), names=[f"azimuth_{i}" for i in range(n)]
    )
    return source, rods, "film"


def _optical(source, film_name, case, step):
    from orgui.datautils.xrayutils.CTRopticalfit import OpticalProfileModel

    model = OpticalProfileModel.from_model(source, slice_width=step)
    if case in {"film", "combined"}:
        film = model.augment_film(
            film_name, density_gain=0.05, extension=4.0, extension_roughness=1.0
        )
        film.addFitParameter("density_gain", limits=(0.0, 0.3))
    if case in {"cap", "combined"}:
        cap = model.add_layer(
            "cap",
            anchor=(film_name, "top"),
            material=film_name,
            thickness=8.0,
            electron_density=0.25,
            roughness=2.0,
        )
        cap.addFitParameter("thickness", limits=(1.0, 30.0))
    return model


def _build_info(revision_root):
    import numpy as np
    import scipy
    from orgui.datautils.xrayutils import CTRopt, CTRoptics, CTRopticalfit
    from orgui.datautils.xrayutils import _CTRoptical_modifiers, _CTRoptical_snapshot

    # The optional path identifies the source checkout when validating a staged
    # runtime mirror. Digests always refer to files actually imported.
    source_root = revision_root or Path(CTRopt.__file__).resolve().parents[3]
    root = Path(source_root).resolve()
    git = ["git", "-c", f"safe.directory={root.as_posix()}", "-C", str(root)]
    try:
        subprocess.check_output(
            [
                *git,
                "ls-files",
                "--error-unmatch",
                "orgui/datautils/xrayutils/CTRopt.py",
            ],
            stderr=subprocess.DEVNULL,
        )
        revision = subprocess.check_output(
            [*git, "rev-parse", "HEAD"], text=True, stderr=subprocess.DEVNULL
        ).strip()
    except (OSError, subprocess.CalledProcessError):
        revision = None

    def digest(module):
        return hashlib.sha256(Path(module.__file__).read_bytes()).hexdigest()

    return dict(
        git=revision,
        source_root=str(root),
        numpy=np.__version__,
        scipy=scipy.__version__,
        python=sys.version,
        native=str(CTRoptics._CTRcalc_cpp.__file__),
        native_sha256=digest(CTRoptics._CTRcalc_cpp),
        python_sha256={
            m.__name__: digest(m)
            for m in (
                CTRopt,
                CTRoptics,
                CTRopticalfit,
                _CTRoptical_modifiers,
                _CTRoptical_snapshot,
            )
        },
    )


def _accuracy(fit, source, rods, film_name, args, proposals):
    import numpy as np
    from orgui.datautils.xrayutils import CTRopt

    # Use the actual measurement uncertainties, including deep minima.
    # The finer-versus-finest test catches an under-resolved reference itself.
    reference = []
    for divisor in (4, 8):
        fine = _optical(source, film_name, args.case, args.slice_width / divisor)
        fine_fit = CTRopt.CTROptimizer(fine, rods)
        fine_fit.prepareFit()
        reference.append(np.asarray([fine_fit.flat_prediction(x) for x in proposals]))
    coarse = np.asarray([fit.flat_prediction(x) for x in proposals])
    err = np.concatenate([ctr.err for ctr in fit.CTRs])
    return {
        "max_delta_R_over_error": float(np.max(abs(coarse - reference[1]) / err)),
        "fine_vs_finest_over_error": float(
            np.max(abs(reference[0] - reference[1]) / err)
        ),
        "fine_step_A": args.slice_width / 4,
        "finest_step_A": args.slice_width / 8,
    }


def _measure(args):
    import numpy as np
    from scipy.optimize import least_squares
    from orgui.datautils.xrayutils import CTRopt
    from orgui.datautils.xrayutils.CTRopticalfit import OpticalProfileModel

    source, rods, name = _fixture(args)
    if args.states > 1:
        # Use a known positive optical addition for synthetic ensemble data.
        truth = _optical(source, name, args.case, args.slice_width / 8)
        trial = CTRopt.CTROptimizer(truth, rods)
        trial.prepareFit()
        rods[0].sfI = trial.flat_prediction(trial.get_parameters() * 1.15)
        rods[0].err = np.maximum(0.005 * rods[0].sfI, 1.0e-10)

    start = time.perf_counter()
    model = _optical(source, name, args.case, args.slice_width)
    fit = CTRopt.CTROptimizer(model, rods)
    fit.prepareFit()
    setup = time.perf_counter() - start
    initial = fit.get_parameters().copy()
    proposals = [initial * (0.80 + i / 40) for i in range(16)]
    # Exact grid, uncertainties and parameter proposals identify the timed
    # numerical workload. Synthetic observations can change at roundoff level
    # between builds; their prescribed relative-error model is part of the case.
    inputs = hashlib.sha256()
    rod = rods[0]
    arrays = [rod.harr, rod.karr, rod.l, np.asarray(proposals)]
    if args.states == 1:
        arrays.extend([rod.sfI, rod.err])
    for values in arrays:
        inputs.update(np.asarray(values, dtype="<f8").tobytes())
    inputs.update(repr(rod.reduction).encode())

    def objective(trial):
        if args.worker == "rebuild":
            fresh = OpticalProfileModel.from_model(source, slice_width=args.slice_width)
            fresh.modifiers = fit.model.modifiers
            fit.model = fresh
        return fit.weighted_residues(trial)

    def batch():
        start = time.perf_counter()
        values = [objective(trial) for trial in proposals]
        return time.perf_counter() - start, np.asarray(values)

    for _ in range(2):
        batch()
    samples = []
    while not samples or sum(samples) < 0.25:
        elapsed, values = batch()
        samples.append(elapsed)

    states = fit.model.state_profiles()
    n_groups = len(fit.model.snapshot.groups)
    if len(states) != args.states:
        raise RuntimeError(f"Expected {args.states} physical states, got {len(states)}")
    result = dict(
        seconds_per_trial=sum(samples) / (16 * len(samples)),
        batch_seconds=samples,
        setup_seconds=setup,
        points=rods[0].l.size,
        min_l=float(rods[0].l.min()),
        max_l=float(rods[0].l.max()),
        physical_states=len(states),
        domain_groups=n_groups,
        inputs_sha256=inputs.hexdigest(),
        unique_solver_stacks=len(set(fit.model._stack_keys.values())),
        slabs=[len(s.total.values) for s in states],
        residuals=values.tolist(),
        build=_build_info(args.revision_root),
    )
    if args.diagnostics:
        objective_calls = 0

        def fit_objective(x):
            nonlocal objective_calls
            objective_calls += 1
            return objective(x)

        start = time.perf_counter()
        opt = least_squares(fit_objective, initial, bounds=fit.get_bounds())
        result["least_squares"] = dict(
            seconds=time.perf_counter() - start,
            nfev=opt.nfev,
            njev=opt.njev,
            objective_calls=objective_calls,
            success=opt.success,
            chi2=2 * opt.cost,
            x=opt.x.tolist(),
        )
        if not opt.success:
            raise RuntimeError(f"Fixed-start optimization failed: {opt.message}")
        if args.worker == "cached":
            # This is the original crystal's full DWBA observable on the same
            # measured points. It has different physics from the edited XRR
            # objective and is reported separately from the paired speedup.
            dwba_fit = CTRopt.CTROptimizer(source, rods)
            dwba_fit.set_dwba()
            dwba_fit.prepareFit()
            dwba_times = []
            for _ in range(3):
                start = time.perf_counter()
                dwba_fit.weighted_residues()
                dwba_times.append(time.perf_counter() - start)
            result["native_dwba_seconds"] = statistics.median(dwba_times)
            result["accuracy"] = _accuracy(
                fit, source, rods, name, args, [*proposals, opt.x]
            )
            fit.flat_prediction(opt.x)
            start = time.perf_counter()
            validation = fit.model.validate_dwba(source, rods).rods[0]
            result["validation"] = dict(
                seconds=time.perf_counter() - start,
                max_abs_delta_sigma=float(np.max(abs(validation.difference_sigma))),
                accepted_points=int(np.count_nonzero(validation.accepted)),
                accepted_max_l=float(rods[0].l[validation.accepted].max())
                if np.any(validation.accepted)
                else None,
            )
    return result


def _history_settings(report):
    """Return comparable host, workload and runtime settings across releases."""
    worker = report["pairs"][0]["cached"]
    build = worker["build"]
    settings = {
        key: report[key]
        for key in (
            "machine",
            "host",
            "cpu",
            "workload",
            "case",
            "slice_width",
            "threads",
        )
    }
    settings.update(
        {
            key: worker[key]
            for key in (
                "points",
                "min_l",
                "max_l",
                "physical_states",
                "domain_groups",
                "inputs_sha256",
            )
        }
    )
    settings.update({key: build[key] for key in ("python", "numpy", "scipy")})
    settings["native_abi"] = Path(build["native"]).name
    return settings


def _compare_baseline(report, baseline_path, prior_path):
    """Flag a historical slowdown and require independent confirmation to fail."""
    content = baseline_path.read_bytes()
    baseline = json.loads(content)
    if not baseline.get("accuracy_passed"):
        raise ValueError("The historical baseline must have passed mesh convergence")
    try:
        previous, current = _history_settings(baseline), _history_settings(report)
    except KeyError as error:
        raise ValueError(f"Historical comparison manifest lacks {error}") from error
    differences = [key for key in current if previous[key] != current[key]]
    if differences:
        raise ValueError("Incompatible historical workload: " + ", ".join(differences))

    def median_time(data):
        return statistics.median(
            p["cached"]["seconds_per_trial"] for p in data["pairs"]
        )

    ratio = median_time(report) / median_time(baseline)
    comparison = dict(
        candidate_to_baseline=ratio,
        threshold=1.20,
        baseline_sha256=hashlib.sha256(content).hexdigest(),
        status="repeat_required" if ratio > 1.20 else "passed",
    )
    if prior_path is not None:
        prior = json.loads(prior_path.read_bytes())
        check = prior.get("historical_comparison", {})
        build = report["pairs"][0]["cached"]["build"]
        old_build = prior["pairs"][0]["cached"]["build"]
        if (
            check.get("status") != "repeat_required"
            or check.get("baseline_sha256") != comparison["baseline_sha256"]
            or _history_settings(prior) != current
            or any(old_build[k] != build[k] for k in ("native_sha256", "python_sha256"))
        ):
            raise ValueError("Confirmation must use the flagged candidate and baseline")
        if ratio > 1.20:
            comparison["status"] = "confirmed_slowdown"
    return comparison


def main():
    """Run fresh-process pairs, validate accuracy, and save timings as JSON."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--case", choices=["film", "cap", "combined"], default="combined"
    )
    parser.add_argument("--pairs", type=int, default=7)
    parser.add_argument(
        "--threads", type=int, default=1, help="Optical solver threads (0 for auto)"
    )
    parser.add_argument("--max-l", type=float, default=0.12)
    parser.add_argument("--slice-width", type=float, default=0.5)
    parser.add_argument("--states", type=int, choices=[1, 4, 8], default=1)
    parser.add_argument(
        "--ensemble", choices=["domains", "terraces"], default="domains"
    )
    parser.add_argument(
        "--revision-root", type=Path, help="Git checkout of a mirrored build"
    )
    parser.add_argument("--output", type=Path)
    parser.add_argument(
        "--baseline", type=Path, help="Historical fixed-host result JSON"
    )
    parser.add_argument(
        "--confirm-slowdown",
        type=Path,
        help="Previously flagged result from an independent run for this candidate",
    )
    parser.add_argument(
        "--worker", choices=["cached", "rebuild"], help=argparse.SUPPRESS
    )
    parser.add_argument("--diagnostics", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.pairs <= 0 or args.slice_width <= 0:
        parser.error("--pairs and --slice-width must be positive")
    if args.threads < 0:
        parser.error("--threads must be nonnegative")
    if args.worker:
        from orgui.datautils.xrayutils import ctr_threads

        with ctr_threads(args.threads):
            print(json.dumps(_measure(args)))
        return
    if args.output is None:
        parser.error("--output is required for a benchmark run")
    if args.confirm_slowdown and not args.baseline:
        parser.error("--confirm-slowdown requires --baseline")
    if args.output.resolve() in {
        path.resolve() for path in (args.baseline, args.confirm_slowdown) if path
    }:
        parser.error("--output must differ from the reference reports")

    import numpy as np

    env = os.environ.copy()
    env.update(
        dict.fromkeys(
            (
                "OPENBLAS_NUM_THREADS",
                "OMP_NUM_THREADS",
                "MKL_NUM_THREADS",
                "NUMEXPR_NUM_THREADS",
            ),
            "1",
        )
    )
    runs, ratios = [], []
    saved_per_trial = []
    for index in range(args.pairs):
        pair = {}
        order = ("cached", "rebuild") if index % 2 == 0 else ("rebuild", "cached")
        for worker in order:
            cmd = [
                sys.executable,
                "-m",
                "benchmarks.benchmark_optical_profile_fit",
                "--worker",
                worker,
                "--threads",
                str(args.threads),
                "--case",
                args.case,
                "--max-l",
                str(args.max_l),
                "--slice-width",
                str(args.slice_width),
                "--states",
                str(args.states),
                "--ensemble",
                args.ensemble,
            ]
            if args.revision_root:
                cmd.extend(["--revision-root", str(args.revision_root.resolve())])
            if index == 0:
                cmd.append("--diagnostics")
            pair[worker] = json.loads(subprocess.check_output(cmd, env=env, text=True))
        cached, rebuild = pair["cached"], pair["rebuild"]
        a = np.asarray(cached.pop("residuals"))
        b = np.asarray(rebuild.pop("residuals"))
        np.testing.assert_allclose(a, b, atol=1e-10, rtol=1e-12)
        pair["max_residual_difference"] = float(np.max(abs(a - b)))
        if index == 0:
            np.testing.assert_allclose(
                cached["least_squares"]["chi2"],
                rebuild["least_squares"]["chi2"],
                atol=1e-8,
                rtol=1e-7,
            )
        ratios.append(rebuild["seconds_per_trial"] / cached["seconds_per_trial"])
        saved_per_trial.append(
            rebuild["seconds_per_trial"] - cached["seconds_per_trial"]
        )
        runs.append(pair)
    accuracy = runs[0]["cached"]["accuracy"]
    accurate = (
        accuracy["max_delta_R_over_error"] < 0.1
        and accuracy["fine_vs_finest_over_error"] < 0.02
    )
    saved = statistics.median(saved_per_trial)
    report = dict(
        case=args.case,
        machine=platform.node(),
        host=platform.platform(),
        cpu=platform.processor(),
        workload="finite-film RuO2/TiO2"
        if args.states == 1
        else (
            "synthetic finite-film terraces"
            if args.ensemble == "terraces"
            else "synthetic domains"
        ),
        slice_width=args.slice_width,
        threads=args.threads,
        pairs=runs,
        accuracy_passed=accurate,
        speedup_ratios=ratios,
        median_speedup=statistics.median(ratios),
        conservative_amortization_trials=statistics.median(
            p["cached"]["setup_seconds"] for p in runs
        )
        / saved
        if saved > 0
        else None,
    )
    if args.baseline and accurate:
        report["historical_comparison"] = _compare_baseline(
            report, args.baseline, args.confirm_slowdown
        )
    args.output.write_text(json.dumps(report, indent=2), encoding="utf-8")
    if not accurate:
        raise SystemExit(
            f"Mesh accuracy gate failed: {accuracy}. Use a finer --slice-width."
        )
    print(
        f"{args.case}: median speedup {report['median_speedup']:.2f}x "
        f"({args.pairs} paired runs)"
    )
    if args.baseline:
        check = report["historical_comparison"]
        print(f"Cached latency / baseline: {check['candidate_to_baseline']:.3f}")
        if check["status"] == "repeat_required":
            print(
                "Repeat this benchmark independently with the same --baseline, "
                f"--confirm-slowdown {args.output} and a new --output."
            )
        if check["status"] == "confirmed_slowdown":
            raise SystemExit("Confirmed historical latency regression above 20%.")


if __name__ == "__main__":
    main()
