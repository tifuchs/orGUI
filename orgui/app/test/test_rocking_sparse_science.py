"""Scientific contracts shared by dense and windowed rocking curves."""

from dataclasses import replace
from types import SimpleNamespace

import numpy as np
import pytest

from orgui.app import scan_integration as integration
from orgui.app.config_data import CorrectionState
from orgui.app.rocking_schedule import prepare_rocking_schedule
from orgui.app.rocking_sparse_science import (
    _finalize_sparse_rocking_line,
    _peak_frame_geometry,
    _row_fields,
)
from orgui.app.rocking_geometry import background_strip_support
from orgui.app.rocking_sparse_writer import _SparseRockingWriter
from orgui.app.test import test_scan_integration as dense_tests
from orgui.datautils.xrayutils.corrections.beamprofile import gaussian_profile


context = dense_tests.context


def _two_rows(ctx):
    lines = [dense_tests._prepared_line(ctx, x) for x in (3, 6)]
    entry = dict(lines[0], result_name="sparse", point_indices=np.array([41, 62]))
    for key in ("xy", "geometry"):
        entry[key] = np.concatenate([line[key] for line in lines])
    entry["rois"] = {
        k: [line["rois"][k][0] for line in lines] for k in lines[0]["rois"]
    }
    reflections = dict(entry["reflections"])
    for k in ("angles", "s_masked", "hkl_masked"):
        reflections[k] = np.concatenate([line["reflections"][k] for line in lines])
    reflections["angles"][:, 3] = -np.deg2rad([0, 120])
    entry["reflections"] = reflections
    return entry


@pytest.mark.parametrize("ambiguous", [False, True])
def test_covered_science_and_peak_metadata(context, ambiguous):
    ctx, scan, f = context
    theta = np.array([0.0, 5.0, 13.0, 20.0, 355.0, 360.0, 365.0])
    scan.axis = theta
    opts = ctx.scanSelector.get_integration_options()
    opts["advanced"]["fitted_background"] = ambiguous
    opts["normalization"] = opts["footprint"] = True
    settings = {
        "version": 1,
        "enabled": True,
        "shape": {"kind": "rectangle", "dimensions_m": [0.01, 0.01]},
        "reference_incidence_deg": 0.5,
        "azimuth_source": "auto",
        "horizontal": {"analytical": True, "shape": "Top hat", "shape_values": [800.0]},
    }
    ctx.config_snapshot.corrections = CorrectionState(
        sample_interception=settings,
        total_flux_calibrated=False,
    )
    scan.exposure_time = np.linspace(1.0, 2.0, len(scan))
    footprint = SimpleNamespace(
        beamProfile=lambda: gaussian_profile(150e-6), sampleLength=lambda: 0.01
    )
    ctx = replace(
        ctx,
        getMuOm=lambda: (np.deg2rad(0.5), -np.deg2rad(theta)),
        getArmAngles=lambda: (np.arange(len(scan)) * 0.1, np.arange(len(scan)) * 0.01),
        scanSelector=integration.prepared_selector(
            opts,
            0,
            [0, 0, 0],
            [0, 0, 1],
            [3, 3],
            footprint,
        ),
        _frame_policy_cache={},
    )
    entry = _two_rows(ctx)
    sch = prepare_rocking_schedule(theta, [0, 120], 5.0)
    mask = np.array([1, 1, 0, 0, 1, 1, 1], bool)
    ctx = replace(ctx, _interception_required_frames=mask)
    images = np.arange(len(theta), dtype=float)
    # The second ROI is never covered. The first has a finite zero signal
    # at the first frame when the fit is defined.
    raw = np.stack(
        [
            8 + images,
            4 + images * 0,
            images + 8,
            np.full_like(images, 0 if ambiguous else 4),
            4 + images * 0,
            4 + images * 0,
            4 + images * 0,
            4 + images * 0,
            *np.zeros((4, len(images))),
            8 + images,
            8 + images,
            images * 0,
            16 + 2 * images,
        ],
        axis=1,
    )
    w = _SparseRockingWriter(ctx.database, sch, [entry], half_width_deg=5, moments=True)
    ids = sch.frame_ids
    w.write_packed(ids, raw[ids].copy())
    w.finish_extraction()
    _finalize_sparse_rocking_line(
        ctx,
        w,
        entry,
        np.ones(2),
        np.ones(2),
        geometry_provider=None,
        curve_tile=2,
        scan_metadata=None,
    )
    w.close()
    rois = f["scan/measurement/sparse/rois"]
    np.testing.assert_array_equal(rois["point_index"], [41, 62])
    np.testing.assert_array_equal(rois["alpha"][0, mask], np.full(5, 0.5))
    np.testing.assert_allclose(rois["gamma_arm_pk"][:], [0, 0.3])
    np.testing.assert_equal(rois["axis"][0, mask], theta[mask])
    # No output field or detector position leaks across source-frame gaps.
    assert np.isnan(rois["theta"][0, ~mask]).all() and np.isnan(rois["theta"][1]).all()
    assert "ctr_curve_v3" not in rois.parent
    assert rois.parent.attrs["orgui_schema_version"] == 4
    illum = rois["C_illumination"][:]
    assert np.isfinite(illum[0, mask]).all() and np.isnan(illum[1]).all()
    np.testing.assert_equal(rois["C_norm"][:], scan.exposure_time)
    np.testing.assert_array_equal(
        rois["interception_required"][:],
        np.stack((mask, np.zeros_like(mask))),
    )
    from silx.io.nxdata import get_default

    default = get_default(f["scan"])
    assert default is not None and default.is_valid, default.issues if default else None
    assert default.signal.id == rois[rois.attrs["signal"]].id
    assert rois["frame_angle"].id == f["scan/instrument/positioners/th"].id
    np.testing.assert_array_equal(rois["frame_angle"], theta)
    assert rois["croi"].attrs["units"] == "counts"
    assert rois["croi_bgroi_covariance"].attrs["units"] == "counts^2"
    assert rois["Cfactors_croi"].attrs["statistic"] == "sum"
    denom = rois["Cfactor_croi"].attrs["mean_denominator"]
    assert rois.parent[denom].id == rois["Cfactors_croi_pix"].id
    assert rois["Pfactor_croi"].attrs["statistic"] == "unity"
    assert "ctr_croibg" not in rois
    assert "croibg_variance" not in rois
    for key in ("croibg_bgimg", "croibg_bgimg_errors"):
        assert key not in rois
    if ambiguous:
        np.testing.assert_array_equal(
            rois["fitted_background_ambiguous"][:], [True, False]
        )
        assert np.isnan(rois["croibg"][0, :]).all()
        assert np.isnan(rois["croibg_errors"][0, :]).all()
    else:
        np.testing.assert_equal(rois["croibg"][0, mask], np.zeros(5))
        assert np.isfinite(rois["croibg_errors"][0, mask]).all()


def test_peak_arm_selection_preserves_return_visits_and_invalid_rows(context):
    ctx, scan, _ = context
    theta = np.array([360.0, 0.0, 5.0, 11.0, np.nan, -1.0, -5.0])
    ctx = replace(
        ctx,
        getMuOm=lambda: (0.0, -np.deg2rad(theta)),
        getArmAngles=lambda: (np.arange(7.0), -np.arange(7.0)),
    )
    peaks = np.zeros((3, 6))
    peaks[:, 3] = -np.deg2rad([0.0, 8.0, np.nan])
    g, d = _peak_frame_geometry(ctx, np.rad2deg(peaks[:, 0]), -np.rad2deg(peaks[:, 3]))
    np.testing.assert_equal(g, [0, 2, np.nan])
    np.testing.assert_equal(d, [0, -2, np.nan])


def test_impossible_fit_from_clipping_or_detector_mask():
    mask = np.ones((3, 4), bool)
    mask[1, 2] = False
    rects = np.zeros((5, 3, 2, 2), dtype=np.int64)
    rects[1, 1] = [[0, 2], [0, 2]]
    rects[2, 2] = [[2, 3], [1, 2]]
    rows = np.arange(3)
    np.testing.assert_equal(
        background_strip_support({"rectangles": rects}, rows, mask),
        [False, False, True],
    )
    np.testing.assert_equal(
        background_strip_support({"rectangles": rects}, rows, None), [False, True, True]
    )


def test_indexed_geometry_agrees_with_full_axis_including_single_frame(context):
    from orgui.datautils.xrayutils import HKLVlieg, unitcells
    from orgui.datautils.xrayutils.DetectorCalibration import Detector2D_SXRD

    ctx, scan, _ = context
    det = Detector2D_SXRD()
    det.detector.pixel1 = det.detector.pixel2 = 1e-4
    det.dist = 0.4
    det.poni1 = det.poni2 = 0.001
    cell = unitcells.unitcell("Pt100")
    cell.setEnergy(20000)
    ub = HKLVlieg.UBCalculator(cell, 20)
    ub.defaultU()
    gamma = np.array([0, 0.01, 0.01, 0.03, 0.03, 0.03, 0])
    delta = 0.5 * gamma
    ctx = replace(
        ctx,
        getArmAngles=lambda: (gamma, delta),
        armFrameGroups=lambda n: [
            (np.where(gamma == v)[0], v, 0.5 * v) for v in np.unique(gamma)
        ],
        ubcalc=SimpleNamespace(
            detectorCal=det, n=1.0, chi=0.0, phi=0.0, angles=HKLVlieg.VliegAngles(ub)
        ),
    )
    xy = np.array([[2.0, 3.0], [4.0, 1.0]])
    full = integration.fixed_roi_geometry(ctx, xy)
    for frames in ([2], [4, 1, 6, 0], [5, 3], []):
        indexed = integration.fixed_roi_geometry(ctx, xy, frame_ids=frames)
        np.testing.assert_allclose(indexed, full[:, frames], rtol=1e-13, atol=1e-15)


@pytest.mark.parametrize("calibrated", [False, True])
def test_detector_background_correction_and_zero_fills(context, calibrated):
    ctx, scan, f = context
    if calibrated:
        opts = ctx.scanSelector.get_integration_options()
        opts["normalization"] = True
        scan.exposure_time = np.linspace(2.0, 3.0, len(scan))
        scan.ic2 = np.linspace(3.0, 5.0, len(scan))
        ctx.config_snapshot.corrections = CorrectionState(
            total_flux_calibrated=True, total_incident_flux=5000.0,
            primary_monitor="ic2", primary_monitor_kind="rate",
            monitor_reference_reading=5.0,
        )
        ctx = replace(ctx, scanSelector=integration.prepared_selector(
            opts, 0, [0, 0, 0], [0, 0, 1], [3, 3], None,
        ))
    entry = _two_rows(ctx)
    # A lazy source must serve only this row and its covered frame indices.
    stored_geometry = f.create_dataset("supplied_geometry", data=entry["geometry"])

    class LazyGeometry:
        shape = stored_geometry.shape

        def __getitem__(self, key):
            row, frames, _ = key
            assert row == 0
            np.testing.assert_equal(frames, [0])
            return stored_geometry[key]

    entry["geometry"] = LazyGeometry()
    sch = prepare_rocking_schedule(scan.axis, [scan.axis[0], 120], 0)
    ctx = replace(ctx, background_image=np.ones((12, 12)), _frame_policy_cache={})
    w = _SparseRockingWriter(
        ctx.database, sch, [entry], half_width_deg=0, background=True
    )
    ids = sch.frame_ids
    raw = np.tile([12.0, 4, 8, 4, 4, 4, 4, 4, 2, 4, 4, 4], (len(ids), 1))
    w.write_packed(ids, raw)
    w.finish_extraction()
    _finalize_sparse_rocking_line(
        ctx,
        w,
        entry,
        np.ones(2),
        np.ones(2),
        geometry_provider=None,
        curve_tile=2,
        scan_metadata=None,
    )
    w.close()
    rois = f["scan/measurement/sparse/rois"]
    assert rois["croibg"][0, 0] == 6.0
    assert rois["croibg_bgimg"][0, 0] == 8.0
    assert rois["croibg_bgimg_errors"][0, 0] == pytest.approx(np.sqrt(12 + 0.5**2 * 8))
    assert np.isnan(rois["croibg_bgimg"][1]).all()
    if calibrated:
        relative = scan.exposure_time * scan.ic2
        np.testing.assert_allclose(rois["C_norm"][:], 1000.0 * relative)
        for suffix in ("", "_errors"):
            np.testing.assert_allclose(
                rois["croibg_q" + suffix][0, 0],
                rois["croibg" + suffix][0, 0] / (1000.0 * relative[0]),
            )
            np.testing.assert_allclose(
                rois["croibg_m" + suffix][0, 0],
                rois["croibg" + suffix][0, 0] / relative[0],
            )
            assert np.isnan(rois["croibg_q" + suffix][1]).all()
        assert rois["croibg_q"].attrs["scale_convention"] == "total_flux_calibrated"
        assert rois["croibg_m"].attrs["scale_convention"] == "total_flux_relative"
        assert list(rois["croibg_q"].attrs["applied_corrections"]) == ["monitor"]


@pytest.mark.parametrize("axis", ["th", "mu"])
@pytest.mark.parametrize("override", [True, False])
def test_explicit_motor_predictions_and_full_trace_arm(context, axis, override):
    ctx, scan, _ = context
    scan.axisname = axis
    axis_values = np.arange(len(scan), dtype=float)
    mu, omega = (
        (0.0, -np.deg2rad(axis_values))
        if axis == "th"
        else (np.deg2rad(axis_values), 0.0)
    )
    ctx = replace(
        ctx,
        fscan=scan,
        getMuOm=lambda: (mu, omega),
        getArmAngles=lambda: (axis_values * 0.02, axis_values * 0.01),
    )
    entry = _two_rows(ctx)
    entry["peak_centers_deg"] = np.array([4.0, np.nan])
    if not override:
        entry["reflections"] = {}
    fields = _row_fields(
        ctx,
        entry,
        entry["xy"],
        integration._rocking_center_array(entry["rois"]),
        np.arange(2),
    )
    motor = "theta" if axis == "th" else "alpha"
    np.testing.assert_equal(fields[f"rois/{motor}_pk"], [4.0, np.nan])
    np.testing.assert_equal(fields["rois/gamma_arm_pk"], [0.08, np.nan])
    if not override:
        other = "alpha" if axis == "th" else "theta"
        assert f"rois/{other}_pk" not in fields
    if axis == "th" and not override:
        np.testing.assert_equal(fields["rois/alpha_at_peak_deg"], [0.0, np.nan])
    else:
        assert "rois/alpha_at_peak_deg" not in fields


def test_explicit_theta_measured_incidence_uses_first_matching_frame(context):
    ctx, scan, _ = context
    theta = [360.0, 0.0, 6.0, 14.0, np.nan, 9.0, -1.0]
    incidence = np.array([0.5, 0.7, 1.0, 2.5, 0.0, np.nan, 3.0])
    ctx = replace(
        ctx,
        getMuOm=lambda: (np.deg2rad(incidence), -np.deg2rad(theta)),
        getArmAngles=lambda: (0.1, 0.0),
    )
    gamma, _, measured = _peak_frame_geometry(
        ctx, None, np.array([0.0, 14.0, 9.0, np.nan]), include_incidence=True
    )
    np.testing.assert_allclose(gamma, [0.1, 0.1, 0.1, np.nan])
    np.testing.assert_allclose(measured, [0.5, 2.5, np.nan, np.nan])
