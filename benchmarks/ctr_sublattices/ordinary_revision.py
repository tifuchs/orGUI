"""Compare the ordinary-film objective with HEAD under identical dependencies.

Only tracked Python modules are overlaid in an isolated subprocess. Installed
native binaries, dependency versions, benchmark objective and machine are shared.
Run ``python -m benchmarks.ctr_sublattices.ordinary_revision --output tmp``.
"""

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def main():
    """Snapshot HEAD modules and report ordinary-model before/after medians."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("tmp"))
    parser.add_argument("--points", type=int, nargs="+", default=[32, 512, 4096])
    parser.add_argument("--rounds", type=int, default=5)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--calculations", nargs="+", default=["kinematic", "dwba"])
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    files = subprocess.check_output(
        ["git", "ls-tree", "-r", "--name-only", "HEAD",
         "orgui/datautils/xrayutils"],
        text=True).splitlines()
    with tempfile.TemporaryDirectory(prefix="ctr-before-",
                                     dir=args.output) as directory:
        overlay = Path(directory).resolve()
        for filename in files:
            relative = Path(filename).relative_to("orgui/datautils/xrayutils")
            if not filename.endswith(".py") or relative.parent != Path("."):
                continue
            target = overlay / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(subprocess.check_output(
                ["git", "show", f"HEAD:{filename}"]))
        for label in ["before", "after"]:
            env = os.environ.copy()
            if label == "before":
                env["ORGUI_BENCHMARK_MODULE_OVERLAY"] = str(overlay)
            else:
                env.pop("ORGUI_BENCHMARK_MODULE_OVERLAY", None)
            output = args.output / f"sublattice_ordinary_{label}.json"
            subprocess.run([
                sys.executable, "-m", "benchmarks.ctr_sublattices.model_performance",
                "--ordinary-only", "--points", *map(str, args.points),
                "--rounds", str(args.rounds), "--repeats", str(args.repeats),
                "--calculations", *args.calculations, "--output", str(output),
            ], env=env, check=True)
    before, after = [json.loads((args.output / f"sublattice_ordinary_{label}.json")
                               .read_text()) for label in ["before", "after"]]
    for old, new in zip(before["timings"], after["timings"], strict=True):
        print(json.dumps({"points": old["points_per_rod"],
                          "calculation": old["calculation"], "mode": old["mode"],
                          "ratio_after_before": (new["seconds"]["ordinary"]
                                                 / old["seconds"]["ordinary"])}))


if __name__ == "__main__":
    main()
