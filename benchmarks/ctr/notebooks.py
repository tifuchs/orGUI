"""Run one benchmark from Jupyter or refresh its saved plots from results.json."""

import argparse
import io
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from textwrap import fill

from datautils import styles
import matplotlib as mpl
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.font_manager import get_font_names
from matplotlib.ticker import MaxNLocator, NullFormatter, NullLocator
import numpy as np


_ROOT = Path(__file__).resolve().parents[2]


def measure(path, mode, rounds=15):
    """Run the same sequential CLI as the published suite in a clean process."""
    with TemporaryDirectory() as directory:
        target = Path(directory) / "samples.json"
        subprocess.run(
            [sys.executable, "-m", "benchmarks.ctr", "--path", path, "--mode", mode,
             "--rounds", str(rounds), "--json", str(target)],
            cwd=_ROOT, check=True, stdout=subprocess.DEVNULL,
        )
        return json.loads(target.read_text(encoding="utf-8"))["pages"][f"{path}_{mode}"]


def _figure(group, quartiles):
    """Compare the spread of call times (a) and relative median speed (b)."""
    rows = group["rows"]
    labels = [fill(row["label"], 26, break_on_hyphens=False) for row in rows]
    size = styles.figsize("double", height=.68 + .39 * len(rows))
    fig = Figure(figsize=size, dpi=300, layout="constrained")
    FigureCanvasAgg(fig)
    runtime, speed = fig.subplots(1, 2, sharey=True, width_ratios=(1.35, 1))
    runtime.set_yticks(range(len(rows)), labels)
    runtime.set_ylim(len(rows) - .5, -.5)
    runtime.yaxis.set_minor_locator(NullLocator())
    runtime.set_xlabel(styles.axis_label(quantity="Time per call", unit="ms"))
    speed.set_xlabel("Speedup relative to first setting")
    ratios = quartiles[1, 0] / quartiles[1]
    times = np.asarray([row["ms"] for row in rows])
    for ax, data, margin in ((runtime, times, .06), (speed, ratios, .29)):
        # Show small differences on narrow ranges and resolve fast variants
        # on broad ranges. The speedup labels need space beyond the last point.
        log = data.max() / data.min() > 15
        values = np.log10(data) if log else data
        span = max(np.ptp(values), .04 * values.max())
        left = .32 if ax is speed and ratios.min() < 1 else .07
        limits = values.min() - left * span, values.max() + margin * span
        if log:
            ax.set_xscale("log")
            ax.set_xlim(10 ** limits[0], 10 ** limits[1])
            ax.xaxis.set_major_formatter("{x:g}")
            ax.xaxis.set_minor_formatter(NullFormatter())
        else:
            ax.set_xlim(max(0, limits[0]), limits[1])
            ax.xaxis.set_major_locator(MaxNLocator(nbins=5, min_n_ticks=3))
    grey = styles.CATEGORICAL["grey"]
    speed.axvline(1, color=grey, lw=1.5, zorder=0)
    for i, row in enumerate(rows):
        low, med, high = quartiles[:, i]
        color = styles.CATEGORICAL["blue" if row["approximate"] else "red"]
        # Offset the samples from the summary, so narrow IQRs stay visible.
        runtime.plot(row["ms"], np.full(len(row["ms"]), i - .12), "o",
                     color="black", ms=2, markeredgewidth=0)
        runtime.plot([low, high], [i + .12] * 2, color=color, lw=1.5)
        runtime.plot(med, i + .12, "D", color=color, ms=3)
        speed.plot([1, ratios[i]], [i, i], color=color)
        speed.plot(ratios[i], i, "s" if row["approximate"] else "o",
                   color=color, markerfacecolor="white" if row["approximate"]
                   else color, ms=4)
        slower = ratios[i] < 1
        speed.annotate(f"{ratios[i]:.2f}×", (ratios[i], i),
                       xytext=(-5 if slower else 5, 0),
                       ha="right" if slower else "left",
                       textcoords="offset points", va="center")
    styles.label_panels(fig)
    return fig


def _plot(group, quartiles, export=None):
    """Render a notebook PNG and optionally save matching print files."""
    journal = styles.journal
    try:
        with mpl.rc_context():
            styles.use("JACS_comm")
            # Avoid requesting the Linux fallback on Windows with Arial installed.
            if "Arial" in get_font_names():
                mpl.rcParams["font.family"] = "Arial"
            fig = _figure(group, quartiles)
            buffer = io.BytesIO()
            fig.savefig(buffer, format="png", dpi=300)
            if export is not None:
                export.with_suffix(".png").write_bytes(buffer.getvalue())
                fig.savefig(export.with_suffix(".pdf"))
                styles.check_figure_colors(fig)
            return buffer.getvalue()
    finally:
        styles.set_journal(journal)


def _table(group, quartiles):
    rows = group["rows"]
    counters = any(r["factor_cache"]["hits"] or r["factor_cache"]["misses"]
                   for r in rows)
    header = ["Setting", "Median (ms)", "P25–P75 (ms)", "Speedup", "Max abs. Δ"]
    if counters:
        header.append("Process hits / misses")
    # Pandoc uses the delimiter lengths to allocate column widths in Sphinx.
    lines = [f"**{group['title']}**", "", " | ".join(header),
             " | ".join(["----------"] + ["---:"] * (len(header) - 1))]
    for i, row in enumerate(rows):
        low, med, high = quartiles[:, i]
        error = f"{row['max_error']:.3g}" if i else "—"
        label = row["label"] + (" **(approx.)**" if row["approximate"] else "")
        cells = [label, f"{med:.4g}", f"{low:.4g}–{high:.4g}",
                 f"{quartiles[1, 0] / med:.2f}×", error]
        if counters:
            cache = row["factor_cache"]
            cells.append(f"{cache['hits']:,} / {cache['misses']:,}")
        lines.append(" | ".join(cells))
    rounds, calls = len(rows[0]["ms"]), group["calls"]
    lines += ["", f"{rounds} rounds of {calls} {'call' if calls == 1 else 'calls'} "
              f"each. Exact comparisons use `rtol={group['rtol']:g}` and "
              f"`atol={group['atol']:g}`."]
    if any((r["field_cache"] or {}).get("entries") for r in rows):
        lines += [
            "", "**Electric fields after warm-up**", "",
            "Setting | Limit | Entries | Hits | Misses | Evictions | Capacity limited",
            "---------- | ---: | ---: | ---: | ---: | ---: | ---:",
        ]
        for row in rows:
            fields = row["field_cache"]
            if fields is None:
                continue
            limit = fields["capacity"]
            cells = [row["label"], "Mixed" if limit is None else f"{limit:,}"]
            cells.extend(f"{fields[k]:,}" for k in (
                "entries", "hits", "misses", "evictions",
            ))
            cells.append("Yes" if fields["capacity_limited"] else "No")
            lines.append(" | ".join(cells))
    for row in rows:
        cache = row["fit_cache"]["dwba"]
        if cache is not None and cache["hits"] + cache["misses"]:
            lines += [
                "", f"**{row['label']}** recorded {cache['hits']} fit-local table "
                f"hits and {cache['misses']} misses, including setup and warm-up. "
                f"It retained {cache['entries']} "
                f"{'table' if cache['entries'] == 1 else 'tables'} "
                f"({cache['resident_bytes'] / 1024**2:.2f} MiB).",
            ]
    return "\n".join(lines)


def _outputs(group, export=None):
    quartiles = np.percentile([r["ms"] for r in group["rows"]], [25, 50, 75], axis=1)
    return _plot(group, quartiles, export), _table(group, quartiles)


def compare(group):
    """Display runtime, speedup and numerical agreement for a measured group."""
    from IPython.display import Image, Markdown, display

    chart, table = _outputs(group)
    display(Image(data=chart, width=840, alt=group["title"]), Markdown(table))


def main():
    """Refresh static notebook outputs from the saved run without retiming."""
    import base64
    import nbformat

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figures", type=Path, help="Also export PNG and PDF panels")
    args = parser.parse_args()
    if args.figures is not None:
        args.figures.mkdir(parents=True, exist_ok=True)
    source = Path(__file__).with_name("results.json")
    report = json.loads(source.read_text(encoding="utf-8"))
    for name, groups in report["pages"].items():
        path = _ROOT / "doc" / "source" / "benchmarks" / f"{name}.ipynb"
        nb = nbformat.read(path, as_version=4)
        code = [cell for cell in nb.cells if cell.cell_type == "code"]
        for i, (cell, group) in enumerate(zip(code[1:], groups, strict=True)):
            if cell.source.strip() != f"compare(groups[{i}])":
                raise ValueError(f"Unexpected result cell {i} in {path}")
            target = args.figures / f"{name}_{i + 1}" if args.figures else None
            chart, table = _outputs(group, target)
            cell.outputs = [
                nbformat.v4.new_output(
                    "display_data",
                    data={"image/png": base64.b64encode(chart).decode()},
                    metadata={"image/png": {"width": 840}},
                ),
                nbformat.v4.new_output("display_data", data={"text/markdown": table}),
            ]
        nbformat.validate(nb)
        nbformat.write(nb, path)


if __name__ == "__main__":
    main()
