"""Generated DWBA angles must follow the actual scan, including sample nodes."""

from unittest.mock import patch

import numpy as np
import pytest

from .. import CTRcalc, CTRopt, CTRplotutil, CTRresolution
from .test_CTRopt_dwba import _crystal, _ctr, _generated_angles
from .test_CTRwater import _water


def _optimizer(*, measured=False, wet=False):
    crystal = _crystal(fit_x=True)
    if wet:
        crystal = CTRcalc.SXRDCrystal(crystal.uc_bulk, _water("step_sharp"))
    rod = _ctr(
        crystal, hk=(0.2, 0.0), l_values=[0.6, 0.8, 1.0], records=measured,
        geometry=CTRplotutil.CTRScanGeometry("in", angle=0.04),
    )
    fit = CTRopt.CTROptimizer(crystal, CTRplotutil.CTRCollection([rod]))
    fit.set_dwba()
    return fit


def _count_solves():
    return patch.object(
        CTRplotutil, "_calculate_angles_zmode",
        wraps=CTRplotutil._calculate_angles_zmode,
    )


@pytest.mark.parametrize("measured", [False, True])
def test_sampled_trials_reuse_generated_records_and_preserve_residuals(measured):
    """Solve each central and displaced grid once as the atom moves in plane."""
    fit = _optimizer(measured=measured)
    fit.set_resolution(CTRresolution.BoxResolution(0.03), quadrature_order=5)
    with _count_solves() as solve:
        fit.prepareFit()
        a = fit.weighted_residues([0.17])
        b = fit.weighted_residues([0.34])
        np.testing.assert_array_equal(fit.weighted_residues([0.17]), a)
        assert not np.array_equal(a, b)
        assert [call.args[2].size for call in solve.call_args_list] == [3, 15]
        fit._dwba_angle_cache.clear()
        np.testing.assert_array_equal(fit.weighted_residues([0.34]), b)
        assert solve.call_count == 4


def test_sample_nodes_and_custom_resolution_stay_live():
    """An edited central record or a changed width cannot poison the next solve."""
    seen = []

    class _VariableBox(CTRresolution.BoxResolution):
        def width(self, h, k, l, angles=None):  # noqa: E741
            """Record the supplied angle array and use the current width in r.l.u."""
            seen.append(angles)
            return np.full_like(l, width)

    width = 0.03
    fit = _optimizer()
    fit.set_resolution(_VariableBox(width), quadrature_order=5)
    with _count_solves() as solve:
        fit.prepareFit()
        initial = fit.flat_prediction()
        seen[0]["omega"] += 0.1
        seen[1]["omega"] += 0.2
        np.testing.assert_array_equal(fit.flat_prediction(), initial)
        assert solve.call_count == 2
        width = 0.05
        assert not np.array_equal(fit.flat_prediction(), initial)
        assert solve.call_count == 3
        fit.set_resolution(CTRresolution.BoxResolution(width), quadrature_order=7)
        fit.flat_prediction()
        assert solve.call_args.args[2].size == 21


def test_generated_cache_does_not_override_measured_angles_or_branch_checks():
    """Switch to measured records and validate them even when a grid is warm."""
    fit = _optimizer()
    fit.set_resolution(CTRresolution.BoxResolution(0.03), quadrature_order=5)
    fit.prepareFit()
    rod = fit.CTRs[0]
    rod.angles = _generated_angles(fit.xtal, rod)
    fit.flat_prediction()
    rod.angles["omega"] += 0.02
    with pytest.raises(ValueError, match="do not reproduce every measured"):
        fit.flat_prediction()
    rod.angles = _generated_angles(
        fit.xtal, rod, geometry=CTRplotutil.CTRScanGeometry("in", 0.04, mirrorx=True)
    )
    with pytest.raises(ValueError, match="scattering branch"):
        fit.flat_prediction()


@pytest.mark.parametrize(
    "change", ["harr", "karr", "l", "angle", "branch", "energy", "U", "B",
               "transform", "ambient"],
)
def test_generated_records_follow_geometry_inputs(change):
    """Every input that can move the scattering direction must invalidate reuse."""
    fit = _optimizer(wet=change == "ambient")
    crystal, rod = fit.xtal, fit.CTRs[0]
    old = fit._dwba_central_angles(rod)
    if change in {"harr", "karr", "l"}:
        getattr(rod, change)[1] += 0.01
    elif change == "angle":
        rod.scan_geometry = CTRplotutil.CTRScanGeometry("in", 0.05)
    elif change == "branch":
        rod.scan_geometry = CTRplotutil.CTRScanGeometry("in", 0.04, mirrorx=True)
    elif change == "energy":
        crystal.setEnergy(11000.)
    elif change == "U":
        crystal.dwba.set_orientation([[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]])
    elif change == "B":
        crystal.uc_bulk.B_mat[0, 0] *= 1.05
    elif change == "transform":
        crystal.uc_bulk.refHKLTransform[0, 0] *= 1.05
    else:
        crystal.weights[0] *= 0.5
    expected = _generated_angles(crystal, rod)
    assert not np.array_equal(old, expected)
    np.testing.assert_array_equal(fit._dwba_central_angles(rod), expected)


def test_callbacks_and_repreparation_invalidate_records():
    """Callbacks can edit crystal state even when their parameters repeat."""
    fit = _optimizer()
    fit.register_fit_callback(lambda crystal, x: None, [0.], [1.], [0.5])
    with _count_solves() as solve:
        fit.prepareFit()
        fit.flat_prediction([0.5, 0.17])
        fit.flat_prediction([0.5, 0.17])
        fit.prepareFit()
        assert solve.call_count == 4


@pytest.mark.parametrize("bound", ["entries", "bytes", "oversize"])
def test_cache_limits_do_not_truncate_scans(monkeypatch, bound):
    """Evict the least recently used grid or skip retention for oversized scans."""
    fit = _optimizer()
    rod = fit.CTRs[0]
    expected = _generated_angles(fit.xtal, rod)
    if bound == "entries":
        monkeypatch.setattr(CTRopt, "_DWBA_ANGLE_CACHE_ENTRIES", 2)
    else:
        size = 2 * expected.nbytes if bound == "bytes" else expected.nbytes - 1
        monkeypatch.setattr(CTRopt, "_DWBA_ANGLE_CACHE_BYTES", size)
    with _count_solves() as solve:
        for angle in [0.04, 0.05, 0.04, 0.06, 0.04, 0.05]:
            rod.scan_geometry = CTRplotutil.CTRScanGeometry("in", angle)
            records = fit._dwba_central_angles(rod)
            if angle == 0.04:
                np.testing.assert_array_equal(records, expected)
        assert solve.call_count == (6 if bound == "oversize" else 4)
