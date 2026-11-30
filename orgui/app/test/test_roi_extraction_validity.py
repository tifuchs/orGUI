"""Measured ROI support for strip subtraction and polarization."""

from dataclasses import replace
from types import SimpleNamespace

import numpy as np
import pytest

from orgui.app import scan_integration as integration
from orgui.app.config_data import CorrectionState
from orgui.app.test import test_scan_integration as scan_tests
from orgui.datautils.xrayutils.corrections.beamprofile import gaussian_profile

context = scan_tests.context


@pytest.mark.parametrize("half_width", [None, 0, 1])
@pytest.mark.parametrize("strips", ["missing", "disabled", "clipped"])
def test_missing_background_uses_requested_strips(context, half_width, strips):
    """The same measured frame has one net estimate at every extraction width."""
    ctx, scan, file = context
    get_image = scan.get_raw_img

    def image(frame):
        result = get_image(frame)
        if frame == 2:
            result.img[2:4, [1, 4]] = np.nan
        return result

    scan.get_raw_img = image
    entry = scan_tests._prepared_line(ctx)
    options = ctx.scanSelector.get_integration_options()
    # Explicit script rectangles may differ from the current selector.
    if strips == "missing":
        options["region"].update(left=0, right=0)
    else:
        for key in ("left", "right"):
            entry["rois"][key] = [(slice(2, 2), slice(2, 4))]
    ctx = replace(
        ctx,
        fscan=scan,
        scanSelector=integration.prepared_selector(
            options,
            0,
            [0, 0, 0],
            [0, 0, 1],
            [3, 3],
            None,
        ),
    )
    window = (
        {}
        if half_width is None
        else dict(peak_centers_deg=[2.0], peak_window_half_width_deg=half_width)
    )
    result = integration.integrate_rocking_scan(
        ctx, lines=[entry], use_background_strips=True if strips == "clipped" else None,
        **window,
    )
    assert result["status"] == "success", result
    data = file[result["paths"][0] + "/rois"]
    assert data["croi"][0, 2] == 408 and data["bgroi_pix"][0, 2] == 0
    expected = 408. if strips == "disabled" else np.nan
    np.testing.assert_equal(data["croibg"][0, 2], expected)
    np.testing.assert_equal(data["croibg_errors"][0, 2], np.sqrt(expected))


@pytest.mark.parametrize("workflow", ["stationary", "rocking", "sparse"])
@pytest.mark.parametrize("mode", ["pixel", "center", "extinct", "missing_arm"])
def test_saved_polarization_uses_measured_pixel_centers(context, workflow, mode):
    """Clip the pixel quadrature to the detector; keep the center-mode ray."""
    ctx, scan, file = context
    det = ctx.ubcalc.detectorCal
    extinct = mode == "extinct"
    det.polarizationArray = lambda: np.full((12, 12), 0.0 if extinct else 1.0)
    det.getPolarization = lambda: (0.0, 1.0)
    det.armAtReference = lambda gamma, delta: np.asarray(gamma) == 0.0

    def at_points(row, column, alpha, gamma=None, delta=None):
        value = 1.0 if gamma is None else 1.0 / (1.0 + 0.1 * row)
        return np.broadcast_to(
            value, np.broadcast_shapes(np.shape(alpha), np.shape(row))
        )

    det.polarizationAtPoints = at_points
    det.polarizationAtPointsFrames = lambda row, col, alpha, gamma, delta: (
        np.broadcast_to(1.0 / (1.0 + 0.1 * row), (len(alpha), len(row)))
    )
    options = ctx.scanSelector.get_integration_options()
    options["region"]["vsize"] = 10
    options.update(
        polarization=True,
        polarization_mode="center" if mode == "center" else "pixel",
        lorentz=True,
        normalization=True,
        footprint=True,
    )
    scan.exposure_time = np.ones(len(scan))
    ctx.config_snapshot.corrections = CorrectionState(
        total_flux_calibrated=True,
        total_incident_flux=1000.0,
        horizontal_interception="full",
    )
    footprint = SimpleNamespace(
        beamProfile=lambda: gaussian_profile(10e-6), sampleLength=lambda: 0.1
    )
    ray = np.zeros((len(scan), 9))
    ray[:, 4], ray[:, 5], ray[:, 6:] = 0.1, scan.axis, [3.0, 1.0, 1.0]
    other = ray.copy()
    other[:, -1] = 0
    ctx = replace(
        ctx,
        fscan=scan,
        getROIloc=lambda: (ray, other),
        getArmAngles=lambda: (
            np.where((mode == "missing_arm") & (scan.axis == 2), np.nan, 0.1),
            np.zeros(len(scan)),
        ),
        getMuOm=lambda: (0.1, -np.deg2rad(scan.axis)),
        scanSelector=integration.prepared_selector(
            options, 0, [0, 0, 0], [0, 0, 1], [3, 1], footprint
        ),
    )
    if workflow == "stationary":
        result = integration.integrate_stationary_scan(ctx)
        owner = "counters"
    else:
        entry = scan_tests._prepared_line(ctx)
        entry["xy"][0, 1] = 1.0
        entry["rois"]["center"] = [(slice(2, 4), slice(0, 6))]
        window = (
            dict(peak_centers_deg=[2.0], peak_window_half_width_deg=0)
            if workflow == "sparse"
            else {}
        )
        result = integration.integrate_rocking_scan(ctx, lines=[entry], **window)
        owner = "rois"
    assert result["status"] == "success", result
    group = next(iter(file["scan/measurement"].values()))
    data = group[owner]

    def value(key):
        return data[key][2] if workflow == "stationary" else data[key][0, 2]

    if extinct or mode == "missing_arm":
        assert np.isnan(value("Pfactor_croi"))
        assert np.isnan(value("croibg_p"))
        assert np.isfinite(value("croibg_q"))
        if workflow == "stationary" and extinct:
            assert "F2_hkl" not in data and "R_hkl" not in data
        elif workflow == "stationary":
            assert np.isnan(value("F2_hkl")) and np.isnan(value("R_hkl"))
    else:
        expected = 1.1 if mode == "center" else np.mean(1.0 + 0.1 * np.arange(6))
        assert value("Pfactor_croi") == pytest.approx(expected)
