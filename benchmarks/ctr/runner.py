"""Time comparable model evaluations and check all outputs against a baseline."""

import argparse
from collections.abc import Callable, Sequence
from contextlib import ExitStack
from dataclasses import dataclass
from importlib import import_module
import json
import os
from pathlib import Path
import platform
from time import perf_counter_ns

import numpy as np

from orgui import __version__
from orgui.datautils.xrayutils import CTRuc, ctr_fitting_info


@dataclass(frozen=True)
class Case:
    """Set up a persistent context and return a function of the trial index."""

    label: str
    setup: Callable[[ExitStack], Callable[[int], object]]
    approximate: bool = False


@dataclass(frozen=True)
class Group:
    """Compare cases against the first case on the same sequence of inputs."""

    title: str
    cases: Sequence[Case]
    calls: int = 1
    rtol: float = 2e-10
    atol: float = 1e-9


def _measure(group, rounds, *, fitting):
    results = []
    reference = []
    for index, case in enumerate(group.cases):
        samples = []
        max_error = 0.0
        # Isolate native factors between variants, retaining them between calls.
        CTRuc.clear_form_factor_cache()
        with ExitStack() as stack:
            run = case.setup(stack)
            outputs = []
            for block in range(rounds + 2):
                if block == 2:
                    CTRuc.reset_form_factor_cache_stats()
                    warm = ctr_fitting_info()
                elapsed = 0
                for j in range(group.calls):
                    i = block * group.calls + j
                    start = perf_counter_ns()
                    output = run(i)
                    elapsed += perf_counter_ns() - start
                    # Preserve results even when the evaluator reuses an array.
                    outputs.append(np.array(output, copy=True))
                    del output
                if block >= 2:
                    samples.append(elapsed / (group.calls * 1e6))
            cache = CTRuc.form_factor_cache_stats()
            fit_cache = ctr_fitting_info(since=warm)
            fields = fit_cache["dwba_fields"]
            if fields is not None:
                # Counts in ctr_fitting_info are cumulative even with since=.
                fields = dict(fields)
                for key in ("hits", "misses", "evictions"):
                    fields[key] -= warm["dwba_fields"][key]
        if index == 0:
            reference = outputs
        for i, (value, baseline) in enumerate(zip(outputs, reference, strict=True)):
            if not value.size or not np.isfinite(value).all():
                raise ValueError(f"{case.label}, trial {i}: invalid output")
            if value.shape != baseline.shape:
                raise ValueError(f"{case.label}, trial {i}: shape mismatch")
            if index and not case.approximate:
                np.testing.assert_allclose(
                    value, baseline, rtol=group.rtol, atol=group.atol,
                    err_msg=f"{case.label}, trial {i}",
                )
            max_error = max(max_error, float(np.max(abs(value - baseline))))
        if fitting and all(np.array_equal(v, outputs[0]) for v in outputs):
            raise ValueError(f"{case.label}: unchanged output across fit trials")
        results.append(dict(label=case.label, ms=samples, max_error=max_error,
                            approximate=case.approximate, factor_cache=cache,
                            fit_cache=fit_cache, field_cache=fields))
    return dict(title=group.title, calls=group.calls, rows=results,
                rtol=group.rtol, atol=group.atol)


def _render(groups):
    lines = []
    for group in groups:
        rows = group["rows"]
        base = np.median(rows[0]["ms"])
        lines += [
            f".. list-table:: {group['title']}",
            "   :header-rows: 1", "",
            "   * - Setting", "     - Median (ms)", "     - P25–P75 (ms)",
            "     - Speedup", "     - Max abs. Δ",
        ]
        for i, row in enumerate(rows):
            low, med, high = np.percentile(row["ms"], [25, 50, 75])
            error = f"{row['max_error']:.3g}" if i else "—"
            note = " (approx.)" if row["approximate"] else ""
            lines += [
                f"   * - {row['label']}{note}", f"     - {med:.4g}",
                f"     - {low:.4g}–{high:.4g}",
                f"     - {base / med:.2f}×", f"     - {error}",
            ]
        calls = group["calls"]
        if any(r["field_cache"] and r["field_cache"]["entries"] for r in rows):
            lines += ["", "Timed field lookups (hits / misses / evictions)", ""]
            for row in rows:
                fields = row["field_cache"]
                if fields:
                    lines.append(f"* {row['label']}: {fields['hits']:,} / "
                                 f"{fields['misses']:,} / {fields['evictions']:,}")
        rounds = len(rows[0]["ms"])
        lines += [
            "", f"{rounds} {'round' if rounds == 1 else 'rounds'} of {calls} "
            f"{'call' if calls == 1 else 'calls'} each. "
            f"Exact comparisons use ``rtol={group['rtol']:g}`` and "
            f"``atol={group['atol']:g}``.", "",
        ]
    return "\n".join(lines)


def main():
    """Run selected comparisons and optionally save their raw samples."""
    paths = ("kinematic", "dwba", "xrr")
    modes = ("evaluation", "fitting")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--path", choices=paths)
    parser.add_argument("--mode", choices=modes)
    parser.add_argument("--rounds", default=15, type=int)
    parser.add_argument("--json", type=Path, help="Save per-round means in ms")
    args = parser.parse_args()
    if args.rounds < 1:
        parser.error("--rounds must be positive")
    CTRuc.set_accel_backend("cpp")
    report = dict(orgui=__version__, python=platform.python_version(),
                  numpy=np.__version__, platform=platform.platform(),
                  logical_cpus=os.cpu_count(), pages={})
    for path in (args.path,) if args.path else paths:
        module = import_module(f".{path}", __package__)
        for mode in (args.mode,) if args.mode else modes:
            page = f"{path}_{mode}"
            print(page, flush=True)
            groups = [_measure(g, args.rounds, fitting=mode == "fitting")
                      for g in getattr(module, mode)()]
            report["pages"][page] = groups
            print(_render(groups), flush=True)
    if args.json:
        args.json.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
