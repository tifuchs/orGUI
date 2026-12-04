"""Replay the private four-orientation seed through the public optimizer API.

Run separately from the timed fixed-kernel benchmark. This checks both
optimizer entry points, file loading, acquisition modes and rod scaling.
"""

import argparse
import json
from pathlib import Path
import tempfile

from .benchmark_ctr_domain_seed import FILES, TARGET, _checked, _hash, _model

import numpy as np

from orgui.datautils.xrayutils.CTRcalc import SXRDCrystal
from orgui.datautils.xrayutils.CTRopt import CTROptAngleCorrection, CTROptimizer
from orgui.datautils.xrayutils.CTRplotutil import CTR, CTRCollection
from orgui.datautils.xrayutils.CTRresolution import GaussianResolution


def _inputs(root):
    fit = root.parent / "FIT"
    fit46 = fit / "FIT-046_1V2-bulk-dwf-reference"
    modes_file = fit / "FIT-045_1V2-kinematic-surface-comparison/1V2/selection.npz"
    grid_file = fit46 / "resolution_grid.npz"
    coefficients_file = fit46 / "report.json"
    with np.load(root / FILES["grid"]) as frozen:
        data = frozen["data"]
    with np.load(modes_file) as records:
        keep = np.any(records["data"][:, :2] != 0, axis=1)
        np.testing.assert_array_equal(records["data"][keep], data)
        modes = records["modes"][keep]
        np.testing.assert_array_equal(np.unique(modes), [0, 1])
        labels = np.array(["rocking", "stationary"])[modes]
        angles = np.rec.fromarrays(
            [records[k][keep] for k in ("gamma", "delta")], names=["gamma", "delta"]
        )
    pars = json.loads(coefficients_file.read_text())["results"][0][
        "resolution_parameters"
    ]
    widths = {
        "rocking": GaussianResolution(*pars[30:33]),
        "stationary": GaussianResolution(*pars[33:36]),
    }
    with np.load(grid_file) as full:
        original = full["hkl"]
        # Quadrature weights were computed before the old sparse kernel dropped
        # nodes with no retained coefficient. Preserve those original spacings.
        np.testing.assert_array_equal(full["data"][keep], data)
        calculated_widths = np.empty(len(data))
        for label, function in widths.items():
            rows = labels == label
            calculated_widths[rows] = function.width(*data[rows, :3].T, angles[rows])
        _checked(calculated_widths, full["widths"][keep], atol=1e-15)
    rods = []
    grid = {}
    groups = {}
    for hk in np.unique(data[:, :2], axis=0):
        rows = np.flatnonzero(np.all(data[:, :2] == hk, axis=1))
        rod = CTR(tuple(hk), *data[rows, 2:5].T, resolution_labels=labels[rows])
        rod.angles = angles[rows]
        rods.append(rod)
        groups[rod.ctr_id] = rows
        grid[rod.ctr_id] = original[np.all(original[:, :2] == hk, axis=1), 2]
    hashes = {
        path.name: _hash(path) for path in (modes_file, grid_file, coefficients_file)
    }
    return CTRCollection(rods), widths, grid, groups, hashes


def main():
    """Check the complete native optimizer prediction against the archived seed."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ctr-root", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument(
        "--refine-grid",
        action="store_true",
        help="Halve spacing near Bragg centers and extend each tail by 0.1 L",
    )
    args = parser.parse_args()
    if args.output.exists():
        parser.error("Choose a new output path")
    root = args.ctr_root
    metadata = json.loads((root / FILES["metadata"]).read_text())
    rods, widths, grid, groups, hashes = _inputs(root)
    with np.load(root / FILES["reference"]) as archive:
        data, amplitude, scales, residual = (
            archive[k] for k in ("data", "amplitude", "scales", "residual")
        )
    report = {
        "input_sha256": hashes,
        "observations": len(data),
        "rods": len(rods),
        "source_nodes": sum(map(len, grid.values())),
    }
    with tempfile.TemporaryDirectory() as folder:
        snapshot = Path(folder) / "four_tilt.xtal"
        _model(root, metadata, native=True).toFile(snapshot)
        model = SXRDCrystal.fromFile(snapshot, forward_model=True)
        for cls in (CTROptimizer, CTROptAngleCorrection):
            opt = cls(model, rods)
            if isinstance(opt, CTROptAngleCorrection):
                opt.useAnglecorr = False
            opt.set_resolution(widths, calculation="convolve", grid=grid)
            opt.prepareFit()
            # The optimizer sorts rods. Compare each to its source observations.
            predicted = np.empty_like(amplitude)
            for rod in opt.calculated_CTRs:
                predicted[groups[rod.ctr_id]] = rod.sfI
            group = np.unique(data[:, :2], axis=0, return_inverse=True)[1]
            unscaled = np.empty_like(amplitude)
            native_scales = np.empty_like(scales)
            for calculation in opt._scaled_calculations():
                rows = groups[calculation.values.ctr.ctr_id]
                unscaled[rows] = calculation.values.prediction
                native_scales[group[rows[0]]] = calculation.scale
            residual_native = (predicted - data[:, 3]) / data[:, 4]
            chi = float(np.mean(residual_native**2))
            report[cls.__name__] = {
                "chi2_N": chi,
                "max_broadened_amplitude_error": _checked(
                    unscaled, amplitude, atol=1e-9
                ),
                "max_scale_error": _checked(native_scales, scales, atol=1e-12),
                "max_prediction_error": _checked(
                    predicted, amplitude * scales[group], atol=1e-9
                ),
                "max_residual_error_sigma": _checked(
                    residual_native, residual, atol=1e-7, rtol=0
                ),
                "chi2_N_error": _checked(chi, TARGET, atol=1e-8, rtol=0),
            }
            if args.refine_grid and cls is CTROptimizer:
                extended = {}
                for key, nodes in grid.items():
                    mids = (nodes[1:] + nodes[:-1]) / 2
                    near_core = abs(mids - np.round(mids)) <= 0.015
                    tails = np.arange(1, 51) * 0.002
                    extended[key] = np.unique(
                        np.r_[
                            nodes,
                            mids[near_core],
                            nodes[0] - tails,
                            nodes[-1] + tails,
                        ]
                    )
                opt.set_resolution(widths, calculation="convolve", grid=extended)
                opt.prepareFit()
                refined = np.empty_like(predicted)
                for rod in opt.calculated_CTRs:
                    refined[groups[rod.ctr_id]] = rod.sfI
                refined_chi = np.mean(((refined - data[:, 3]) / data[:, 4]) ** 2)
                report["refined_grid"] = {
                    "source_nodes": sum(map(len, extended.values())),
                    "chi2_N": float(refined_chi),
                    "change_in_chi2_N": float(refined_chi - chi),
                    "max_change_sigma": float(
                        np.max(abs(refined - predicted) / data[:, 4])
                    ),
                }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
