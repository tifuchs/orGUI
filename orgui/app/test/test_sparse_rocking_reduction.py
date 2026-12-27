"""Peak-window readers use original source indices and physical HDF5 runs."""

from dataclasses import replace
from types import MethodType, SimpleNamespace
import io
import json

import h5py
import numpy as np
import pytest
from silx.io.dictdump import dicttonx

from orgui.app.config_data import (
    CURVE_CORRECTIONS_GROUP,
    ConfigData,
    CurveCorrectionRecord,
    curve_correction_record_to_nxdict,
)
from orgui.app.peak1Dintegr import RockingPeakIntegrator
from orgui.app import scan_integration
from orgui.app.test import test_scan_integration as extraction_tests
from orgui.app.test.test_peak1Dintegr import _solid_angle_detector
from orgui.app.rocking_tiles import _FrameRuns
from orgui.datautils.xrayutils.corrections.beamprofile import gaussian_profile
from orgui import logger_utils
from silx.gui import qt


context = extraction_tests.context


def _aperture_span(detector, center, y_edges, x_edges, alpha):
    """Independent scalar intersection on each of four detector edges."""
    from scipy.optimize import brentq

    def angles(r, c):
        return np.asarray(detector.surfaceAnglesPoint(r, c, alpha, 0.0, 0.0)).reshape(2)

    azimuth = angles(*center)[1]
    lo, hi = y_edges
    left, right = x_edges
    corners = np.array([(lo, left), (hi, left), (hi, right), (lo, right)])
    gammas = []
    for a, b in zip(corners, np.roll(corners, -1, axis=0), strict=True):
        def offset(t):
            return angles(*(a + t * (b - a)))[1] - azimuth
        if offset(0.0) * offset(1.0) <= 0:
            t = brentq(offset, 0.0, 1.0)
            gammas.append(angles(*(a + t * (b - a)))[0])
    return np.ptp(gammas)


class _Reader(RockingPeakIntegrator):
    def __init__(self, h5, axis):
        _Reader._app = qt.QApplication.instance() or qt.QApplication([])
        qt.QMainWindow.__init__(self)
        # The scientific adapter uses only these captured settings.
        self.database = SimpleNamespace(nxfile=h5, config_target=SimpleNamespace())
        self._currentRoInfo = {
            "name": "/scan/measurement/line",
            "axisname": "th",
            "axis": axis,
        }
        self.footprint_action = "keep"
        self.lorentzButton = SimpleNamespace(isChecked=lambda: True)

    def _rocking_normalization(self, aux, size):
        return aux["monitor"], ("monitor",)


def test_full_fixed_pixel_windows_survive_failed_replacement(context, monkeypatch):
    """Open a full pixel scan, supply manual bands and reduce it by ROI index."""
    ctx, scan, file = context
    entry = extraction_tests._prepared_line(ctx)
    entry["reflections"] = {"xy_1": entry["xy"]}
    saved = scan_integration.integrate_rocking_scan(ctx, lines=[entry])
    assert saved["status"] == "success", saved
    path, = saved["paths"]
    source = file[path]
    assert "coverage" not in source and "s" not in source["rois"]
    reader = _Reader(file, scan.axis)
    reader._currentRoInfo = reader.get_rocking_scan_info(path)
    assert reader._currentRoInfo["type"] == "fixed_pixel"
    reader._idx = 0
    reader.plotRoCurve = lambda idx: None
    reader._refreshReductionCorrectionStatus = lambda: None
    bands = {"peakpos": [3.], "sig_1": {"from": [1.], "to": [4.], "anchor": [True]}}
    reader.setROIinfo(bands)
    original = source["integration"]
    with pytest.raises(KeyError, match="anchor"):
        reader.setROIinfo({"peakpos": [3.], "sig_1": {"from": [2.], "to": [5.]}})
    assert original.id == source["integration"].id
    with monkeypatch.context() as patch:
        def failed_write(*args, **kwargs):
            raise OSError("window write interrupted")
        patch.setattr("orgui.app.peak1Dintegr.dictdump.dicttonx", failed_write)
        with pytest.raises(OSError, match="interrupted"):
            reader.setROIinfo(bands)
    assert original.id == source["integration"].id
    assert "_orgui_integration_work" not in file
    reader.setROIinfo({**bands, "bg_1": {"from": [5.], "to": [6.], "anchor": [False]}})
    assert reader.get_roi1D_info(0)["bg_1"]["type"] == "background"
    reader.lorentzButton = SimpleNamespace(isChecked=lambda: False)
    reader.footprintAction = SimpleNamespace(currentData=lambda: "keep")
    reader._rocking_normalization = MethodType(
        RockingPeakIntegrator._rocking_normalization, reader
    )
    monkeypatch.setattr(ConfigData, "from_gui", lambda target: ctx.config_snapshot)
    reader.integrate()
    result, = source["measurement"].values()
    assert result.attrs["axes"] == "point_index"
    assert np.isfinite(result[result.attrs["signal"]][()]).all()
    assert "F2_hkl" not in result["counters"]


@pytest.mark.parametrize("axisname,peak_motor", [("th", "theta"), ("mu", "alpha")])
def test_fixed_pixel_extraction_then_select_and_reduce(
    context, monkeypatch, axisname, peak_motor,
):
    """A detector-pixel row can be selected and saved without a reflection solution."""
    from orgui.app.orGUI import orGUI

    ctx, scan, file = context
    scan.axisname = axisname
    incidence = np.linspace(1.0, 2.2, len(scan)) if axisname == "th" else scan.axis
    theta = scan.axis if axisname == "th" else np.ones(len(scan))
    ctx = replace(ctx, fscan=scan,
                  getMuOm=lambda: (np.deg2rad(incidence), -np.deg2rad(theta)))
    window = SimpleNamespace(
        fscan=scan,
        scanSelector=ctx.scanSelector,
        ubcalc=ctx.ubcalc,
        _rocking_window=lambda width: width,
        _run_scan_integration=lambda job, **kwargs: job(ctx),
    )
    window._integrate_windowed_entries = MethodType(
        orGUI._integrate_windowed_entries, window
    )
    geometry = extraction_tests._prepared_line(ctx)["geometry"]
    monkeypatch.setattr(scan_integration, "fixed_roi_geometry",
                        lambda context, xy, *, frame_ids: geometry[:, frame_ids])
    result = orGUI.rocking_static_extraction(
        window, [[3, 3]], [2], [2],
        peak_centers_deg=[3.0], peak_window_half_width_deg=2.0,
    )
    assert result["status"] == "success", result
    path, = result["paths"]
    group = file[path]
    assert "s" not in group["rois"] and "HKL_pk" not in group["rois"]

    reader = _Reader(file, scan.axis)
    view = {}
    reader.curveSlider = qt.QObject()
    reader.curveSlider.setAxis = lambda axis, label: view.update(axis=axis, label=label)
    reader.curveSlider.setIndex = lambda idx: None
    reader.plotROIselect = SimpleNamespace(
        setGraphTitle=lambda title: view.update(title=title),
        addCurve=lambda axis, y, **kwargs: view.update(curve_axis=axis),
        clear=lambda: None, resetZoom=lambda: None, setActiveCurve=lambda curve: None,
    )
    reader.roiwidget = SimpleNamespace(roiTable=SimpleNamespace(clear=lambda: None))
    reader.autozoom_checkbox = SimpleNamespace(isChecked=lambda: False)
    reader._refreshReductionCorrectionStatus = lambda: None
    reader.set_roscan(path)
    assert view["label"] == "pixel ROI index"
    assert "pixel ROI 0" in view["title"]
    np.testing.assert_equal(view["curve_axis"], [1, 2, 3, 4, 5])
    np.testing.assert_equal(view["axis"], [0])
    for band, a, b in (("sig", 1, 3), ("bg", 4, 5)):
        group.create_dataset(f"integration/{band}/from", data=[a])
        group.create_dataset(f"integration/{band}/to", data=[b])
    reader._rocking_normalization = MethodType(
        RockingPeakIntegrator._rocking_normalization, reader
    )
    detector = _solid_angle_detector()
    reader._stored_detector = lambda obj: detector
    reader.lorentzButton = SimpleNamespace(isChecked=lambda: True)
    reader.footprintAction = SimpleNamespace(currentData=lambda: "keep")
    reader.database.add_nxdict = lambda ddict, **kw: dicttonx(ddict, file, **kw)
    monkeypatch.setattr(ConfigData, "from_gui", lambda target: ctx.config_snapshot)
    reader.integrate(on_incomplete="raise")
    reduced = group["measurement/static_rocking_scan"]
    assert reduced.attrs["axes"] == "point_index"
    assert reduced["point_index"].id == reduced["trajectory/point_index"].id
    assert "s" not in reduced["trajectory"]
    np.testing.assert_equal(reduced["trajectory/point_index"][:], [0])
    np.testing.assert_equal(reduced["sixc_angles/" + peak_motor][:], [3.0])
    assert np.isnan(reduced["hkl/h"][:]).all()
    assert np.isfinite(reduced[reduced.attrs["signal"]][:]).all()
    expected = _aperture_span(
        detector, (3, 3), (1.5, 3.5), (1.5, 3.5), np.deg2rad(incidence[3]))
    np.testing.assert_allclose(reduced["reduction/detector_acceptance"][:], expected)


@pytest.mark.parametrize("shape", (False, True))
def test_replace_footprint_on_runs_with_no_physical_incidence(tmp_path, shape):
    """Selecting only excluded values preserves their full-trajectory NaNs."""
    axis = np.arange(10, dtype=float)
    with h5py.File(tmp_path / "beam.h5", "w") as h5:
        g = _line(h5, axis, versioned=True)
        profile = gaussian_profile(150e-6)
        cfg = {
            "version": 1,
            "enabled": True,
            "reference_incidence_deg": 0.5,
            "shape": {"kind": "rectangle", "dimensions_m": [0.01, 0.01]},
            "horizontal": {
                "analytical": True,
                "shape": "Top hat",
                "shape_values": [800],
            },
        }
        record = g[CURVE_CORRECTIONS_GROUP]
        alpha = np.deg2rad([0.5, -1, 0, 0.5, 0.2, 0.2, 0.3, 0.3, 0.4, 0.5])
        record["illumination"]["alpha"] = np.tile(alpha, (2, 1))
        record.require_group("profile")["sample_azimuth_rad"] = np.deg2rad(axis)
        record["profile"]["sample_interception_json"] = json.dumps(cfg)
        reader = _Reader(h5, axis)
        reader._replacement_shape = (cfg, profile) if shape else None
        reader._replacement_beam = None if shape else (0.01, profile, 1.0)
        reader.replacement_illumination_convention = "total_flux_H"
        reader.footprint_action = "apply"
        dense = reader.get_all_ro_curves(rows=slice(0, 1))["croibg"]
        cv = g.create_group("coverage")
        cv.attrs["version"] = 1
        cv["row_offsets"], cv["frame_start"], cv["frame_stop"] = (
            [0, 2, 2],
            [1, 7],
            [3, 9],
        )
        for begin, end in ((1, 3), (7, 9)):
            runs = _FrameRuns([begin], [end], 10)
            sparse = reader.get_all_ro_curves(rows=slice(0, 1), frame_runs=runs)
            np.testing.assert_allclose(
                sparse["croibg"], dense[:, begin:end], equal_nan=True
            )


def _line(h5, axis, versioned):
    axis = np.asarray(axis)
    n, f = 2, len(axis)
    data = np.arange(1, n * f + 1, dtype=float).reshape(n, f)
    q = np.linspace(1, 2, f)
    scans = h5.create_group("scan")
    scans.create_dataset("auxillary/monitor", data=q)
    g = scans.create_group("measurement/line")
    for key, value in dict(
        alpha=np.full_like(data, 1.0),
        theta=np.tile(axis, (n, 1)),
        gamma=np.full_like(data, 20.0),
        delta=np.full_like(data, 15.0),
        s=np.arange(n),
        x=np.ones(n),
        y=np.ones(n),
        alpha_pk=np.ones(n),
        theta_pk=np.full(n, -1.0),
        vsize=np.ones(n),
        hsize=np.ones(n),
        croibg=data,
        croibg_errors=np.sqrt(data),
        ctr_croibg=data,
        ctr_croibg_errors=np.sqrt(data),
        gamma_arm_pk=np.array([0.23, np.nan]),
        delta_arm_pk=np.array([0.4, np.nan]),
    ).items():
        g.create_dataset("rois/" + key, data=value)
    for band, a, b in (("sig", 1.0, 3.0), ("bg", 7.0, 8.0)):
        g.create_dataset(f"integration/{band}/from", data=np.full(n, a))
        g.create_dataset(f"integration/{band}/to", data=np.full(n, b))
    if versioned:
        record = CurveCorrectionRecord(
            algorithm="framewise_ctr_total_flux_v1",
            output_quantity="rocking_ctr_photon_curve",
            scale_convention="total_flux_relative",
            normalization_status="applied",
            normalization_divisor=q,
            illumination_status="applied",
            illumination_convention="total_flux_H",
            illumination_divisor=np.full_like(data, 0.7),
            base_croibg=data,
            base_croibg_variance=data,
        )
        dicttonx(
            {CURVE_CORRECTIONS_GROUP: curve_correction_record_to_nxdict(record)},
            h5,
            h5path=g.name,
        )
    return g


@pytest.mark.parametrize("versioned", (False, True))
def test_sparse_reduction_matches_dense_quadrature_and_reads_only_required_runs(
    tmp_path, monkeypatch, versioned
):
    axis = np.array([0.0, 1.0, 2.0, 3.0, 4.0, 1.0, 6.0, 7.0, 8.0, 10.0])
    with h5py.File(tmp_path / "scan.h5", "w") as h5:
        g = _line(h5, axis, versioned)
        reader = _Reader(h5, axis)
        progress = SimpleNamespace(update=lambda *a: None, wasCanceled=lambda: False)

        def science(row, **kwargs):
            return reader._integrate_curve_tile(
                g, slice(row, row + 1), progress, detector=None, **kwargs
            )[0]

        dense = science(0)
        cv = g.create_group("coverage")
        cv.attrs["version"] = 1
        cv["row_offsets"] = [0, 2, 2]
        cv["frame_start"] = [1, 6]
        cv["frame_stop"] = [4, 9]
        # A duplicate acquisition angle at index 5 must not replace an
        # endpoint from the first visit. Only [1:4] and [7:9] are required.
        original = h5py.Dataset.__getitem__
        ranges = []

        def guarded(ds, key):
            if ds.ndim == 2 or ds.name.endswith(("/monitor", "/normalization/divisor")):
                frame = key[-1] if isinstance(key, tuple) else key
                assert isinstance(frame, slice) and (frame.start, frame.stop) in (
                    (1, 4),
                    (7, 9),
                    (0, 0),
                ), (ds.name, key)
                ranges.append((frame.start, frame.stop))
            return original(ds, key)

        monkeypatch.setattr(h5py.Dataset, "__getitem__", guarded)
        result = science(0)
        for key in ("croibg", "croibg_errors", "F2_hkl", "F2_hkl_errors"):
            np.testing.assert_allclose(result[key], dense[key])
        for key in dense["auxil"]["monitor"]:
            np.testing.assert_equal(
                result["auxil"]["monitor"][key], dense["auxil"]["monitor"][key]
            )
        assert result["coverage_complete"][0]
        assert set(ranges) == {(1, 4), (7, 9)}
        assert np.isnan(science(1)["F2_hkl"]).all()
        # Include one missing frame at the right signal boundary.
        g["integration/sig/to"][0] = 4.0
        partial = science(0)
        assert np.isnan(partial["croibg"][0])
        assert not partial["coverage_complete"][0]
        assert not partial["int_data"]["sig"]["coverage_complete"][0]
        assert partial["int_data"]["bg"]["coverage_complete"][0]
        np.testing.assert_allclose(
            partial["int_data"]["bg"]["cnts"], dense["int_data"]["bg"]["cnts"]
        )
        with pytest.raises(ValueError, match="row 0, bands sig"):
            science(0, on_incomplete="raise")


def test_sparse_api_dense_shape_and_plot_reads(tmp_path, monkeypatch):
    axis = np.arange(10, dtype=float)
    with h5py.File(tmp_path / "plot.h5", "w") as h5:
        g = _line(h5, axis, versioned=True)
        cv = g.create_group("coverage")
        cv.attrs["version"] = 1
        cv["row_offsets"], cv["frame_start"], cv["frame_stop"] = (
            [0, 2, 2],
            [1, 6],
            [4, 9],
        )
        reader = _Reader(h5, axis)
        original = h5py.Dataset.__getitem__

        def bounded(ds, key):
            if ds.ndim == 2 or ds.name.endswith("/normalization/divisor"):
                assert isinstance(key, tuple)
                assert (key[-1].start, key[-1].stop) in ((1, 4), (6, 9), (0, 0))
            return original(ds, key)

        monkeypatch.setattr(h5py.Dataset, "__getitem__", bounded)
        curve = reader.get_ro_curve(0)
        np.testing.assert_array_equal(curve["axis"], axis)
        data = curve["croibg"]
        np.testing.assert_array_equal(
            np.isfinite(data),
            [False, True, True, True, False, False, True, True, True, False],
        )
        assert np.isnan(reader.get_ro_curve(1)["croibg"]).all()
        all_curves = reader.get_all_ro_curves()
        assert all_curves["croibg"].shape == (2, 10)
        np.testing.assert_equal(all_curves["croibg"][0], data)
        runs = _FrameRuns.from_row(cv, 0, 10)
        compact = reader.get_all_ro_curves(0, frame_runs=runs)
        np.testing.assert_equal(compact["axis"], [1, 2, 3, 6, 7, 8])
        np.testing.assert_allclose(compact["croibg"], data[np.isfinite(data)])
        gamma, delta = reader._rocking_peak_arm_angles(g["rois"])
        np.testing.assert_equal(gamma, [0.23, np.nan])
        np.testing.assert_equal(delta, [0.4, np.nan])

        plotted = {}

        def draw(x, y, **kwargs):
            plotted.update(axis=x, curve=y, errors=kwargs["yerror"])
            return "row"

        g["integration/sig/anchor"] = [True, False]
        g["integration/bg/anchor"] = [False, True]
        reader._currentRoInfo.update(
            type="static", HKL_pk=[[1, 2, 3], [2, 3, 4]], s=[0, 1]
        )
        reader.plotROIselect = SimpleNamespace(
            setGraphTitle=lambda t: None,
            clear=lambda: None,
            addCurve=draw,
            setActiveCurve=lambda item: None,
        )
        reader.roiwidget = SimpleNamespace(roiTable=SimpleNamespace(clear=lambda: None))
        reader.curveSlider = qt.QObject()
        reader.curveSlider.setIndex = lambda i: None
        reader.get_roi1D_info = lambda i: {}
        reader.autozoom_checkbox = SimpleNamespace(isChecked=lambda: False)
        reader._idx = 1
        reader.onToPreviousAnchor()
        assert reader._idx == 0
        np.testing.assert_equal(plotted["axis"], [1, 2, 3, np.nan, 6, 7, 8])
        assert np.isnan(plotted["curve"][3]) and np.isnan(plotted["errors"][3])
        reader.onToNextAnchor()
        assert reader._idx == 1
        assert all(values.size == 0 for values in plotted.values())


@pytest.mark.parametrize(
    "sparse,historical", [(False, False), (True, False), (False, True)],
)
def test_save_mixed_acceptance_across_tiles(tmp_path, monkeypatch, sparse, historical):
    axis = np.arange(10, dtype=float)
    with h5py.File(tmp_path / "mixed.h5", "w") as h5:
        g = _line(h5, axis, True)
        # Keep a valid second tile so that a final-tile status would be wrong.
        for key in ("omega_pk", "delta_pk", "gamma_pk", "chi_pk", "phi_pk"):
            g["rois"][key] = np.ones(2)
        g["rois/HKL_pk"] = np.ones((2, 3))
        for key in ("delta_arm_pk", "gamma_arm_pk"):
            g["rois/" + key][:] = 0.0
        # Row 1's asymmetric aperture is deliberately distinct from the
        # centered reconstruction and from row 0's bounds.
        g["rois/y"][:] = [20, 30]
        g["rois/vsize"][:] = [5, 10]
        if historical:
            # Two distinct three-pixel intervals fit this rounded center.
            g["rois/y"][0], g["rois/vsize"][0] = 617.5, 3
        else:
            edges = g[CURVE_CORRECTIONS_GROUP].require_group("geometry")
            for key, values in dict(x_start=[0, 0], x_stop=[2, 2],
                                    y_start=[18, 28], y_stop=[23, 38]).items():
                edges["roi_" + key] = values
        if sparse:
            cv = g.create_group("coverage")
            cv.attrs["version"] = 1
            cv["row_offsets"], cv["frame_start"], cv["frame_stop"] = [0, 0, 1], [1], [9]
        elif not historical:
            g["rois/alpha_pk"][0] = np.nan
        reader = _Reader(h5, axis)
        reader.rocking_batch_options = scan_integration.BatchOptions(curves=1)
        detector = _solid_angle_detector()
        reader._stored_detector = lambda _: detector
        reader._refreshReductionCorrectionStatus = lambda: None
        reader.footprintAction = SimpleNamespace(currentData=lambda: "keep")
        reader.database.add_nxdict = lambda ddict, **kw: dicttonx(ddict, h5, **kw)
        monkeypatch.setattr(ConfigData, "from_gui", lambda _: SimpleNamespace(
            to_nxdict=lambda **kwargs: {}
        ))
        monkeypatch.setattr(logger_utils, "_LOGGING_CONTEXT", "cli")
        reader.integrate()
        reduced = g["measurement/static_rocking_scan"]
        reduction = reduced["reduction"]
        if historical:
            np.testing.assert_equal(
                reduction["detector_acceptance_bounds_ambiguous"][:], [True, False],
            )
            edge_rows = [24.5, 34.5]
        else:
            assert reduction.attrs["detector_acceptance_bounds"] == "stored"
            edge_rows = [27.5, 37.5]
        edge_cols = (0.5, 1.5) if historical else (-0.5, 1.5)
        expected_width = _aperture_span(
            detector, (30, 1), edge_rows, edge_cols, np.deg2rad(1.0))
        assert reduction["detector_acceptance"][1] == pytest.approx(expected_width)
        assert not reduction.attrs["acceptance_applied"]
        np.testing.assert_equal(
            reduction["detector_acceptance_valid"][:], [False, True],
        )
        for key in ("reduction/detector_acceptance", "counters/F2_hkl",
                    "counters/F2_hkl_errors"):
            np.testing.assert_equal(np.isfinite(reduced[key][:]), [False, True])
        np.testing.assert_equal(
            np.isfinite(reduced["counters/croibg"][:]), [not sparse, True],
        )


def test_edited_bands_are_on_disk_before_reduction(tmp_path, monkeypatch):
    """An interrupted reduction can restart with the last edited window bounds."""
    checkpoint = tmp_path / "before_reduction.h5"
    edited = np.linspace(0.5, 2.0, 946)
    backing = io.BytesIO()
    with h5py.File(backing, "w") as file:
        source = file.create_group("scan/measurement/line")
        bound = source.create_dataset(
            "integration/sig/from", data=np.zeros_like(edited), compression="gzip"
        )
        file.flush()
        bound[:] = edited
        reader = _Reader(file, np.arange(10.0))

        def stop_at_reduction_start(*args, **kwargs):
            checkpoint.write_bytes(backing.getvalue())
            raise RuntimeError("interrupted")

        monkeypatch.setattr(reader, "_prepareFootprintAction", stop_at_reduction_start)
        with pytest.raises(RuntimeError, match="interrupted"):
            reader.integrate()

    with h5py.File(checkpoint) as saved:
        np.testing.assert_array_equal(
            saved["scan/measurement/line/integration/sig/from"][:], edited
        )


def test_save_incomplete_flags_and_strict_atomic_failure(tmp_path, monkeypatch):
    axis = np.arange(10, dtype=float)
    with h5py.File(tmp_path / "reduce.h5", "w") as h5:
        g = _line(h5, axis, False)
        cv = g.create_group("coverage")
        cv.attrs["version"] = 1
        cv["row_offsets"], cv["frame_start"], cv["frame_stop"] = [0, 1, 1], [1], [9]
        for key in ("omega_pk", "delta_pk", "gamma_pk", "chi_pk", "phi_pk"):
            g["rois"][key] = np.ones(2)
        g["rois"]["HKL_pk"] = np.ones((2, 3))
        reader = _Reader(h5, axis)
        reader.lorentzButton = SimpleNamespace(isChecked=lambda: False)
        reader.footprintAction = SimpleNamespace(currentData=lambda: "keep")
        reader._refreshReductionCorrectionStatus = lambda: None
        written = []
        reader.database.add_nxdict = lambda data, **kwargs: written.append(data)
        snapshot = SimpleNamespace(to_nxdict=lambda **kwargs: {})
        monkeypatch.setattr(ConfigData, "from_gui", lambda target: snapshot)
        monkeypatch.setattr(logger_utils, "_LOGGING_CONTEXT", "cli")
        with pytest.raises(ValueError, match="row 1, bands"):
            reader.integrate(on_incomplete="raise")
        assert not written
        reader.integrate()
        counts = written[0]["static_rocking_scan"]["counters"]
        np.testing.assert_equal(counts["coverage_complete"], [True, False])
        assert np.isnan(counts["croibg"][1])
        assert np.isfinite(counts["croibg"][0])
        for band in ("sig", "bg"):
            np.testing.assert_equal(
                counts["integrated"][band]["coverage_complete"], [True, False]
            )
