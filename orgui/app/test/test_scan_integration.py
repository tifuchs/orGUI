"""Routing, batching and persistence regressions for scan extraction."""

from collections import Counter
from dataclasses import replace
from types import SimpleNamespace

import h5py
import numpy as np
import pytest
from silx.io.dictdump import dicttonx

from orgui import logger_utils
from orgui.app import scan_integration as integration
from orgui.app.config_data import (
    CorrectionState,
    ROIState,
    roi_from_nxdict,
    roi_to_nxdict,
)
from orgui.app.peak1Dintegr import RockingPeakIntegrator


class ReductionDriver:
    """Run the shared reduction adapter without creating a main window."""

    integrate = RockingPeakIntegrator.integrate
    _integrate_curve_tile = RockingPeakIntegrator._integrate_curve_tile
    get_all_ro_curves = RockingPeakIntegrator.get_all_ro_curves
    _prepareFootprintAction = RockingPeakIntegrator._prepareFootprintAction
    _rocking_normalization = RockingPeakIntegrator._rocking_normalization
    _rocking_acceptance = RockingPeakIntegrator._rocking_acceptance
    _rocking_solid_angle_mean = RockingPeakIntegrator._rocking_solid_angle_mean
    _legacy_rocking_curve_group = staticmethod(
        RockingPeakIntegrator._legacy_rocking_curve_group
    )
    _storedCurveCorrectionRecord = staticmethod(
        RockingPeakIntegrator._storedCurveCorrectionRecord
    )

    def _refreshReductionCorrectionStatus(self):
        pass

    def _stored_detector(self, group):
        return None


class Scan:
    axisname = "th"
    auxillary_counters = ()
    supports_concurrent_read = True

    def __init__(self, frames=7):
        self.axis = np.arange(frames, dtype=float)
        self.reads = Counter()

    def __len__(self):
        return len(self.axis)

    def get_raw_img(self, i):
        """Produce two distinguishable peaks with a constant background."""
        self.reads[i] += 1
        image = np.full((12, 12), 5.0)
        image[2:4, 2:4] = 100 + i
        image[2:4, 7:9] = 200 + i
        return SimpleNamespace(img=image)


class Database:
    compression = None

    def __init__(self, file):
        self.nxfile = file

    def isOpen(self):
        """Return whether the test database is usable."""
        return bool(self.nxfile.id.valid)

    def _requireOpenFile(self):
        return self.nxfile


@pytest.fixture
def context(tmp_path, monkeypatch):
    """Provide a captured test job with an isolated writable HDF5 file."""
    monkeypatch.setattr(logger_utils, "_LOGGING_CONTEXT", "cli")
    scan = Scan()
    file = h5py.File(tmp_path / "batch.h5", "w")
    database = Database(file)
    options = {
        key: False
        for key in (
            "mask",
            "solid_angle",
            "polarization",
            "lorentz",
            "footprint",
            "normalization",
        )
    }
    options.update(
        region={"hsize": 2, "vsize": 2, "left": 1, "right": 1, "top": 0, "bottom": 0},
        advanced={
            "fitted_background": False,
            "detector_inclination": False,
            "project_sample_size": False,
        },
    )
    selector = integration.prepared_selector(
        options, 0, [0, 0, 0], [0, 0, 1], [3, 3], None
    )
    snapshot = SimpleNamespace(
        corrections=CorrectionState(),
        unit_cell=SimpleNamespace(uc_area=1.0),
        ub_calculator=SimpleNamespace(getLambda=lambda: 1.0),
        to_nxdict=lambda **kwargs: {"@NX_class": "NXcollection"},
    )

    def save(data, description):
        """Save test results to the isolated output file."""
        dicttonx(data, file, update_mode="add")
        file.flush()

    captured = integration._CapturedScan(scan, scan.get_raw_img(0))
    ctx = integration.IntegrationContext(
        fscan=captured,
        scanSelector=selector,
        ubcalc=SimpleNamespace(
            detectorCal=SimpleNamespace(detector=SimpleNamespace(shape=(12, 12))),
            chi=0.0,
            phi=0.0,
        ),
        database=database,
        config_snapshot=snapshot,
        activescanname="scan",
        background_image=None,
        numberthreads=2,
        owner=None,
        integrdataPlot=SimpleNamespace(
            getAllCurves=lambda: [], addCurve=lambda *a, **kw: None
        ),
        getMuOm=lambda: (np.zeros(len(scan)), -np.deg2rad(scan.axis)),
        getArmAngles=lambda: (np.zeros(len(scan)), np.zeros(len(scan))),
        getROIloc=None,
        get_detector_mask=lambda shape: None,
        _repair_config_for_image=lambda shape: (False, None, [], []),
        _saveIntegrationResult=save,
    )
    yield ctx, scan, file
    file.close()


def _prepared_line(ctx, x=3, identifier="first"):
    centers = [(slice(x - 1, x + 1), slice(2, 4))]
    rois = {
        "center": centers,
        "left": [(slice(x - 2, x - 1), slice(2, 4))],
        "right": [(slice(x + 1, x + 2), slice(2, 4))],
        "top": [(slice(x - 1, x + 1), slice(2, 2))],
        "bottom": [(slice(x - 1, x + 1), slice(4, 4))],
    }
    geometry = np.zeros((1, len(ctx.fscan), 6))
    geometry[0, :, 0] = x
    geometry[0, :, 3:5] = 0.1
    geometry[0, :, 5] = ctx.fscan.axis
    return {
        "id": identifier,
        "xy": np.array([[x, 3.0]]),
        "rois": rois,
        "name": identifier,
        "geometry": geometry,
        "reflections": {
            "H_0": np.array([x, 0, 0]),
            "H_1": np.array([0, 0, 1]),
            "angles": np.array([[0.0, 0.1, 0.1, 0.0, 0.0, 0.0]]),
            "s_masked": np.array([1.0]),
            "hkl_masked": np.array([[x, 0, 1]]),
        },
    }


@pytest.mark.parametrize("auto_plot", [True, False])
def test_rocking_auto_plot_preserves_saved_curve(context, auto_plot):
    """Extraction saves the same curve with automatic plotting on or off."""
    ctx, scan, file = context
    plotted = []
    ctx.integrdataPlot.addCurve = lambda x, y, **kwargs: plotted.append(y.copy())
    result = integration.integrate_rocking_scan(
        replace(ctx, auto_plot_rocking=auto_plot), lines=[_prepared_line(ctx)]
    )
    assert result["status"] == "success", result
    saved = file["scan/measurement/first/rois/croibg"][0]
    np.testing.assert_allclose(saved, 4 * (95 + scan.axis))
    assert len(plotted) == int(auto_plot)
    if auto_plot:
        np.testing.assert_array_equal(plotted[0], saved)


@pytest.mark.parametrize("total_flux", [False, True])
@pytest.mark.parametrize("angle_mode", ["counter", "auto", "fixed_incidence"])
def test_shape_extraction_and_bounded_curve_replacement(
    context, monkeypatch, total_flux, angle_mode,
):
    """Both conventions save actual angles and re-read/rebuild shape divisors."""
    from orgui.app.ctr_layout import read_extraction
    from orgui.app.sample_interception_config import shape_frame_factors
    from orgui.datautils.xrayutils.corrections.beamprofile import gaussian_profile

    ctx, scan, file = context
    settings = {
        "version": 1, "enabled": True,
        "shape": {"kind": "rectangle", "dimensions_m": [.01, .01]},
        "reference_incidence_deg": .36, "normal_rotation_confirmed": True,
        "azimuth_source": "phi", "horizontal": {
            "analytical": True, "shape": "Top hat", "shape_values": [20000],
        },
    }
    scan.phi = np.linspace(0, 90, len(scan))
    if angle_mode == "auto":
        settings["azimuth_source"] = "auto"
    elif angle_mode == "fixed_incidence":
        settings.update(incidence_source="fixed", fixed_incidence_deg=0.6)
    scan.exposure_time = np.ones(len(scan))
    profile = gaussian_profile(160e-6)
    footprint = SimpleNamespace(beamProfile=lambda: profile, sampleLength=lambda: .01)
    options = ctx.scanSelector.get_integration_options()
    options["footprint"] = options["normalization"] = True
    ctx.config_snapshot.corrections = CorrectionState(
        sample_interception=settings,
        total_flux_calibrated=False if total_flux else None,
    )
    ctx = replace(
        ctx,
        getMuOm=lambda: (np.full(len(scan), np.deg2rad(0.36)), -np.deg2rad(scan.axis)),
        scanSelector=integration.prepared_selector(
            options,
            0,
            [0, 0, 0],
            [0, 0, 1],
            [3, 3],
            footprint,
        ),
    )
    from orgui.app import sample_interception_config

    evaluated_shapes = []

    def evaluate(*args, **kwargs):
        """Count the frame vectors sent to the real overlap calculation."""
        evaluated_shapes.append(np.shape(args[2]))
        return shape_frame_factors(*args, **kwargs)

    monkeypatch.setattr(sample_interception_config, "shape_frame_factors", evaluate)
    first = _prepared_line(ctx)
    for key in first["rois"]:
        first["rois"][key] *= 3
    first["xy"] = np.repeat(first["xy"], 3, axis=0)
    first["geometry"] = np.repeat(first["geometry"], 3, axis=0)
    for key in ("s_masked", "angles", "hkl_masked"):
        first["reflections"][key] = np.repeat(first["reflections"][key], 3, axis=0)
    result = integration.integrate_rocking_scan(
        ctx, lines=[first, _prepared_line(ctx, 8, "second")],
        batch_options=integration.BatchOptions(curves=2),
    )
    assert result["status"] == "success", result
    assert evaluated_shapes == [(len(scan),)]
    for name, rows in (("first", 3), ("second", 1)):
        saved = read_extraction(file[f"scan/measurement/{name}"])
        expected = integration.integration_corrections.frame_correction_policy(
            ctx.fscan, ctx.config_snapshot.corrections, len(scan),
            use_normalization=True, use_illumination=True,
            alpha=saved.alpha, omega=ctx.getMuOm()[1],
            beam_profile=profile, sample_length=.01,
        )
        for field in ("illumination_divisor", "intercepted_fraction",
                      "normalization_divisor"):
            np.testing.assert_array_equal(
                getattr(saved, field), getattr(expected, field)
            )
        for field in ("sample_incidence_rad", "sample_azimuth_rad",
                      "interception_valid", "interception_error_H"):
            np.testing.assert_array_equal(saved.profile_provenance[field],
                                          expected.interception_provenance[field])
        assert saved.base_croibg.shape == (rows, len(scan))
    group = file["scan/measurement/first"]
    record = read_extraction(group)
    assert record.algorithm == (
        "shape_interception_total_flux_v1"
        if total_flux
        else "shape_interception_legacy_v1"
    )
    np.testing.assert_allclose(
        record.profile_provenance["sample_azimuth_rad"],
        -np.deg2rad(scan.axis) if angle_mode == "auto" else np.deg2rad(scan.phi),
    )
    np.testing.assert_allclose(
        record.profile_provenance["sample_incidence_rad"],
        np.deg2rad(0.6 if angle_mode == "fixed_incidence" else 0.36),
    )
    driver = ReductionDriver()
    driver._currentRoInfo = {"name": group.name, "axisname": "th", "axis": scan.axis}
    driver.database = SimpleNamespace(nxfile=file)
    driver.footprintAction = SimpleNamespace(currentData=lambda: "apply")
    replacement_settings = dict(settings, orientation_deg=45)
    driver.integrationCorrection = SimpleNamespace(
        sampleInterceptionSettings=lambda: replacement_settings,
        beamProfile=lambda: profile,
    )
    driver._prepareFootprintAction(group, lazy=True)
    curve = driver.get_all_ro_curves(rows=slice(0, 1))
    factors = shape_frame_factors(
        replacement_settings, profile,
        np.deg2rad(0.6) if angle_mode == "fixed_incidence" else record.alpha[0:1],
        -np.deg2rad(scan.axis) if angle_mode == "auto" else np.deg2rad(scan.phi),
    )
    divisor = factors[0 if total_flux else 2]
    np.testing.assert_allclose(curve["croibg"], record.base_croibg[0:1]/divisor)
    np.testing.assert_allclose(
        curve["croibg_errors"], np.sqrt(record.base_croibg_variance[0:1]) / divisor
    )


@pytest.mark.parametrize("total_flux", [False, True])
def test_stationary_shape_divisor_is_applied_once(context, monkeypatch, total_flux):
    """Saved stationary signal/errors and record agree under either convention."""
    from orgui.app.ctr_layout import read_extraction
    from orgui.app.integration_corrections import corrected_curve_from_record
    from orgui.datautils.xrayutils.corrections.beamprofile import gaussian_profile
    from orgui.app import sample_interception_config

    evaluate = sample_interception_config.shape_frame_factors
    evaluations = []

    def counted(*args, **kwargs):
        """Record overlap evaluations across lines and successive jobs."""
        evaluations.append(np.shape(args[2]))
        return evaluate(*args, **kwargs)

    monkeypatch.setattr(sample_interception_config, "shape_frame_factors", counted)

    ctx, scan, file = context
    scan.phi = np.linspace(0, 90, len(scan))
    scan.exposure_time = np.arange(1., len(scan)+1)
    ctx.config_snapshot.corrections = CorrectionState(
        sample_interception={
            "version": 1, "enabled": True,
            "shape": {"kind": "rectangle", "dimensions_m": [.01, .01]},
            "reference_incidence_deg": .36, "normal_rotation_confirmed": True,
            "azimuth_source": "phi", "horizontal": {
                "analytical": True, "shape": "Top hat", "shape_values": [20000],
            },
        },
        total_flux_calibrated=False if total_flux else None,
    )
    profile = gaussian_profile(160e-6)
    options = ctx.scanSelector.get_integration_options()
    options["footprint"] = options["normalization"] = True
    ctx = replace(
        ctx,
        getMuOm=lambda: (np.full(len(scan), np.deg2rad(0.36)), -np.deg2rad(scan.axis)),
        scanSelector=integration.prepared_selector(
            options,
            0,
            [0, 0, 0],
            [0, 0, 1],
            [3, 3],
            SimpleNamespace(beamProfile=lambda: profile, sampleLength=lambda: 0.01),
        ),
    )

    def geometry(line):
        array = np.zeros((len(scan), 9))
        array[:, 0] = line["H_0"][0]
        array[:, 2] = array[:, 5] = scan.axis
        array[:, 3:5] = .1
        array[:, 6:8] = [line["H_0"][0], 3]
        array[:, -1] = 1
        other = array.copy()
        other[:, -1] = 0
        return array, other

    result = integration.integrate_stationary_scan(
        ctx, lines=[
            {"id": "first", "H_0": [3, 0, 0], "H_1": [0, 0, 1]},
            {"id": "second", "H_0": [8, 0, 0], "H_1": [0, 0, 1]},
        ],
        geometry_provider=geometry,
    )
    assert result["status"] == "success", result
    assert evaluations == [(len(scan),)]
    group = next(
        group for group in file["scan/measurement"].values()
        if group.attrs.get("orgui_schema_version") == 4
    )
    record = read_extraction(group)
    signal, errors, _, _ = corrected_curve_from_record(record)
    np.testing.assert_allclose(group["counters/croibg_ef"][()], signal)
    np.testing.assert_allclose(group["counters/croibg_ef_errors"][()], errors)
    name = "C_illumination" if total_flux else "C_illum_area"
    np.testing.assert_allclose(group["counters"][name][()], record.illumination_divisor)

    # A subsequent job must evaluate fresh settings even with the same context.
    ctx.config_snapshot.corrections.sample_interception["orientation_deg"] = 45
    result = integration.integrate_stationary_scan(
        ctx, lines=[{"id": "third", "H_0": [3, 0, 0], "H_1": [0, 0, 1]}],
        geometry_provider=geometry,
    )
    assert result["status"] == "success", result
    assert evaluations == [(len(scan),), (len(scan),)]


@pytest.mark.parametrize("accelerator", [False, True])
@pytest.mark.parametrize("frames", [1, 3, 64])
def test_rocking_batch_routing_and_singleton_shapes(
    context, monkeypatch, accelerator, frames
):
    """Pin line routing, source reads and singleton shapes across batch sizes."""
    ctx, scan, file = context
    if accelerator and not integration.HAS_ACCEL:
        pytest.skip("Compiled ROI accelerator unavailable")
    monkeypatch.setattr(integration, "HAS_ACCEL", accelerator)
    result = integration.integrate_rocking_scan(
        ctx,
        lines=[_prepared_line(ctx), _prepared_line(ctx, 8, "second")],
        batch_options=integration.BatchOptions(frames=frames, curves=1),
    )
    assert result["status"] == "success", result
    for name, counts in (("first", 95), ("second", 195)):
        group = file[f"scan/measurement/{name}"]
        assert group.attrs["orgui_line_id"] == name
        assert group["rois/s"].shape == (1,)
        assert group["rois/H_0"].shape == (1, 3)
        np.testing.assert_allclose(group["rois/croibg"][0], 4 * (counts + scan.axis))
    assert scan.reads == {i: 1 for i in range(len(scan))}
    assert "_orgui_integration_work" not in file


@pytest.mark.parametrize("mode", ["stationary", "single", "rocking"])
@pytest.mark.parametrize("total_flux", [False, True])
def test_interception_only_for_frames_with_roi_data(
    context, monkeypatch, mode, total_flux,
):
    """Union all lines/intersections, preserving alignment and usable results."""
    import json
    from orgui.app import sample_interception_config
    from orgui.app.ctr_layout import read_extraction
    from orgui.app.integration_corrections import corrected_curve_from_record
    from orgui.datautils.xrayutils.corrections.beamprofile import gaussian_profile

    ctx, scan, file = context
    scan.exposure_time = np.arange(1., len(scan) + 1)
    alpha = np.deg2rad(np.linspace(.2, .8, len(scan)))
    omega = -np.deg2rad(scan.axis)
    settings = {
        "version": 1, "enabled": True,
        "shape": {"kind": "rectangle", "dimensions_m": [.01, .01]},
        "offset_m": [.001, .002], "azimuth_source": "auto",
        "horizontal": {
            "analytical": True, "shape": "Top hat", "shape_values": [20000],
        },
    }
    ctx.config_snapshot.corrections = CorrectionState(
        sample_interception=settings,
        total_flux_calibrated=False if total_flux else None,
    )
    profile = gaussian_profile(160e-6)
    options = ctx.scanSelector.get_integration_options()
    options["footprint"] = options["normalization"] = True
    usable = np.zeros((len(scan), 2), dtype=bool)
    usable[[1, 2], 0] = True
    usable[[2, 4, 5], 1] = True

    def geometry(line):
        """Include an S2-only frame and frames needed only by the later line."""
        column = int(line["id"] == "second")
        array = np.zeros((len(scan), 9))
        array[:, 0] = line["H_0"][0]
        array[:, 2] = array[:, 5] = scan.axis
        array[:, 3:5] = .1
        array[:, 6:8] = [line["H_0"][0], 3]
        array[:, -1] = usable[:, column]
        other = array.copy()
        other[:, -1] = 0
        if column:
            array[5, -1] = 0
            other[5, -1] = 1
        return array, other

    lines = [
        {"id": "first", "H_0": [3, 0, 0], "H_1": [0, 0, 1]},
        {"id": "second", "H_0": [8, 0, 0], "H_1": [0, 0, 1]},
    ]
    ctx = replace(
        ctx, getMuOm=lambda: (alpha, omega), getROIloc=lambda: geometry(lines[0]),
        scanSelector=integration.prepared_selector(
            options, 0, [3, 0, 0], [0, 0, 1], [3, 3],
            SimpleNamespace(beamProfile=lambda: profile, sampleLength=lambda: .01),
        ),
    )
    overlap = sample_interception_config.overlap
    evaluated = []

    def counted(*args, **kwargs):
        """Record the actual acquisition angles entering numerical overlap."""
        evaluated.append((args[3].copy(), args[4].copy()))
        return overlap(*args, **kwargs)

    monkeypatch.setattr(sample_interception_config, "overlap", counted)
    if mode == "rocking":
        prepare = integration._prepare_roi_worker

        def prepare_sparse(*args, **kwargs):
            """Emulate per-frame masked detector ROIs at the worker boundary."""
            worker, *factors = prepare(*args, **kwargs)

            def read(index):
                """Leave valid zero-signal frames in the extracted curves."""
                groups = worker(index)
                for group in groups:
                    group[~usable[index]] = 0
                # Equal peak and background density: zero net signal is data.
                if index == 1:
                    groups[0][0, 0] = groups[0][0, 2] * (
                        groups[0][0, 1] / groups[0][0, 3]
                    )
                return groups

            return read, *factors

        monkeypatch.setattr(integration, "_prepare_roi_worker", prepare_sparse)
        result = integration.integrate_rocking_scan(
            ctx, lines=[_prepared_line(ctx), _prepared_line(ctx, 8, "second")],
            batch_options=integration.BatchOptions(frames=2, curves=1),
        )
    else:
        result = integration.integrate_stationary_scan(
            ctx, lines=None if mode == "single" else lines,
            geometry_provider=geometry,
        )
    assert result["status"] == "success", result
    required = usable[:, 0] if mode == "single" else usable.any(axis=1)
    assert len(evaluated) == 1
    np.testing.assert_array_equal(evaluated[0][0], alpha[required])
    np.testing.assert_array_equal(evaluated[0][1], omega[required])
    monkeypatch.setattr(sample_interception_config, "overlap", overlap)
    for group in file["scan/measurement"].values():
        if group.attrs.get("orgui_schema_version") != 4:
            continue
        record = read_extraction(group)
        reference = integration.integration_corrections.frame_correction_policy(
            ctx.fscan, ctx.config_snapshot.corrections, len(scan),
            use_normalization=True, use_illumination=True, alpha=record.alpha,
            omega=omega, beam_profile=profile, sample_length=.01,
        )
        divisor = np.asarray(record.illumination_divisor)
        mask = np.broadcast_to(required, divisor.shape)
        np.testing.assert_array_equal(
            record.profile_provenance["interception_required"], mask
        )
        assert np.isnan(divisor[~mask]).all()
        np.testing.assert_array_equal(
            divisor[mask], reference.illumination_divisor[mask]
        )
        np.testing.assert_array_equal(
            record.normalization_divisor, reference.normalization_divisor
        )
        alignment = json.loads(record.profile_provenance["sample_interception_json"])
        assert alignment["reference_incidence_deg"] == pytest.approx(.2)
        # Unused factors change, but no saved usable intensity or error changes.
        full_record = replace(
            record, illumination_divisor=reference.illumination_divisor
        )
        for actual, expected in zip(corrected_curve_from_record(record)[:2],
                                    corrected_curve_from_record(full_record)[:2]):
            np.testing.assert_array_equal(actual, expected)


def test_line_configuration_round_trip():
    """Ordered line identities survive typed config serialization."""
    lines = [
        {"id": "rod_a", "H_0": [1, 0, 0], "H_1": [0, 0, 1]},
        {"id": "rod_b", "H_0": [0, 1, 0], "H_1": [0, 0, 1]},
    ]
    restored = roi_from_nxdict(roi_to_nxdict(ROIState(lines={"rocking": lines})))
    assert restored.lines == {"rocking": lines}
    assert roi_from_nxdict({}).lines == {}


def test_shape_policy_cache_cancellation_and_validation(context, monkeypatch):
    """Cancelled overlap is not cached; reuse still validates captured state."""
    ctx, scan, _ = context
    cache = {}
    ctx = replace(ctx, _frame_policy_cache=cache)
    state = CorrectionState(sample_interception={"enabled": True})
    cancelled = [True]
    finished = []
    calls = []
    progress = SimpleNamespace(
        update=lambda value: None,
        wasCanceled=lambda: cancelled[0],
        finish=lambda: finished.append(True),
    )
    monkeypatch.setattr(
        logger_utils, "create_progress_logger", lambda *a, **kw: progress
    )

    def evaluate(*args, **kwargs):
        """Exercise cancellation before returning a reusable policy."""
        calls.append(True)
        kwargs["progress"](1, len(scan))
        return object()

    monkeypatch.setattr(integration.integration_corrections,
                        "frame_correction_policy", evaluate)
    kwargs = dict(use_illumination=True, use_normalization=False,
                  alpha=np.full(len(scan), 0.01))
    with pytest.raises(integration.IntegrationCancelled):
        integration._frame_policy_with_progress(
            ctx, ctx.fscan, state, len(scan), **kwargs
        )
    assert not cache
    cancelled[0] = False
    policy = integration._frame_policy_with_progress(
        ctx, ctx.fscan, state, len(scan), **kwargs
    )
    assert integration._frame_policy_with_progress(
        ctx, ctx.fscan, state, len(scan), **kwargs
    ) is policy
    assert len(calls) == len(finished) == 2

    def invalidate():
        """Reject a stale captured context on a cache hit."""
        raise integration.IntegrationCancelled()

    with pytest.raises(integration.IntegrationCancelled):
        integration._frame_policy_with_progress(
            replace(ctx, validate=invalidate), ctx.fscan, state, len(scan), **kwargs
        )
    assert len(calls) == 2


def test_stationary_reflectivity_matches_intercepted_photon_ratio(context):
    """Recover net photons / intercepted photons after a calibrated F2 reduction."""
    from orgui.datautils.xrayutils.corrections.beamprofile import gaussian_profile

    ctx, scan, file = context
    alpha = np.deg2rad(np.linspace(0.5, 3.5, len(scan)))
    scan.exposure_time = 1.0 + scan.axis
    flux = 10_000.
    ctx.config_snapshot.corrections = CorrectionState(
        total_flux_calibrated=True, total_incident_flux=flux,
        horizontal_interception="fraction", horizontal_intercepted_fraction=0.8,
    )
    profile = gaussian_profile(160e-6)
    footprint = SimpleNamespace(beamProfile=lambda: profile, sampleLength=lambda: .01)
    options = ctx.scanSelector.get_integration_options()
    options.update(lorentz=True, normalization=True, footprint=True,
                   polarization=True, polarization_mode="center")
    ctx.ubcalc.detectorCal.getPolarization = lambda: (0., 1.)
    ctx.ubcalc.detectorCal.polarizationAtPointsFrames = (
        lambda row, col, alpha, *args: np.cos(2 * alpha[:, None]) ** 2
    )
    ray = np.zeros((len(scan), 9))
    ray[:, 4] = alpha
    ray[:, 5] = scan.axis
    ray[:, 6:] = [3., 3., 1.]
    other = ray.copy()
    other[:, -1] = 0
    ctx = replace(
        ctx, getMuOm=lambda: (alpha, np.zeros_like(alpha)),
        getROIloc=lambda: (ray, other),
        scanSelector=integration.prepared_selector(
            options, 0, [0, 0, 0], [0, 0, 1], [3, 3], footprint
        ),
    )
    result = integration.integrate_stationary_scan(ctx)
    assert result["status"] == "success", result
    roi = next(iter(file["scan/measurement"].values()))
    values, errors = (roi["counters/" + k][()] for k in ("R_hkl", "R_hkl_errors"))
    incident = flux * scan.exposure_time * .8 * profile.flux_on_sample(alpha, .01)
    np.testing.assert_allclose(values, 4 * (95 + scan.axis) / incident)
    # Equal-area signal and background regions each contain four pixels.
    net_variance = 4 * (100 + scan.axis) + 4 * 5
    np.testing.assert_allclose(errors, np.sqrt(net_variance) / incident)
    counters = roi["counters"]
    photons = flux * scan.exposure_time
    np.testing.assert_allclose(counters["croibg_q"], 4 * (95 + scan.axis) / photons)
    np.testing.assert_allclose(
        counters["croibg_q_errors"], np.sqrt(net_variance) / photons
    )
    np.testing.assert_allclose(counters["croibg_e"], counters["croibg_q"][()] * flux)
    assert counters["F2_hkl"].attrs["scale_convention"] == "relative_structure_factor"
    assert counters["croibg_q"].attrs["scale_convention"] == "total_flux_calibrated"
    assert counters["R_hkl"].attrs["polarization_channel"] == "incident_beam"
    np.testing.assert_array_equal(
        file["scan/auxillary/exposure_time"], scan.exposure_time
    )
    assert roi["s"].id == roi["trajectory/s"].id
    assert roi["F2_hkl"].id == counters["F2_hkl"].id


@pytest.mark.parametrize("kind", ["rate", "integrated"])
def test_stationary_relative_f2_and_monitor_provenance(context, kind):
    """Calibrating identical source data preserves relative F2 and its error."""
    from orgui.datautils.xrayutils.corrections.beamprofile import gaussian_profile

    ctx, scan, file = context
    n = len(scan)
    scan.exposure_time = np.linspace(1.0, 3.0, n)
    scan.ic2 = np.linspace(4.0, 7.0, n)
    alpha = np.linspace(0.04, 0.08, n)
    gamma = np.linspace(0.10, 0.20, n)
    ctx.ubcalc.phi = 0.02
    ctx.ubcalc.detectorCal.getPolarization = lambda: (0.1, 0.8)
    ray = np.zeros((n, 9))
    ray[:, 4], ray[:, 5] = gamma, scan.axis
    ray[:, 6:] = [3.0, 3.0, 1.0]
    other = ray.copy()
    other[:, -1] = 0
    profile = gaussian_profile(160.0e-6)
    footprint = SimpleNamespace(beamProfile=lambda: profile, sampleLength=lambda: 0.01)
    options = ctx.scanSelector.get_integration_options()
    options.update(lorentz=True, normalization=True, footprint=True, polarization=False)
    ctx = replace(
        ctx,
        getMuOm=lambda: (alpha, np.zeros_like(alpha)),
        getROIloc=lambda: (ray, other),
        scanSelector=integration.prepared_selector(
            options, 0, [0, 0, 0], [0, 0, 1], [3, 3], footprint
        ),
    )
    for calibrated in (False, True):
        reference_time = 3.0 if kind == "integrated" else None
        ctx.config_snapshot.corrections = CorrectionState(
            primary_monitor="ic2",
            primary_monitor_kind=kind,
            primary_monitor_unit="adu",
            total_flux_calibrated=calibrated,
            total_incident_flux=1200.0,
            monitor_reference_reading=4.0,
            monitor_reference_exposure_s=reference_time,
            horizontal_interception="fraction",
            horizontal_intercepted_fraction=0.8,
        )
        line_ctx = replace(ctx, activescanname="abs" if calibrated else "rel")
        result = integration.integrate_stationary_scan(line_ctx)
        assert result["status"] == "success", result
    relative = next(iter(file["rel/measurement"].values()))
    absolute = next(iter(file["abs/measurement"].values()))
    c = 1200.0 / 4.0 * (reference_time or 1.0)
    qr = scan.ic2 if kind == "integrated" else scan.ic2 * scan.exposure_time
    assert absolute["absolute_scale/relative_to_photons"][()] == c
    assert "R_hkl" not in relative["counters"]
    for key in ("F2_hkl", "F2_hkl_errors"):
        np.testing.assert_allclose(absolute["counters"][key], relative["counters"][key])
    counters = absolute["counters"]
    np.testing.assert_allclose(counters["C_norm"], c * qr)
    np.testing.assert_allclose(counters["croibg_m"], 4 * (95 + scan.axis) / qr)
    np.testing.assert_allclose(counters["croibg_q"], counters["croibg_m"][()] / c)
    np.testing.assert_allclose(
        counters["croibg_q_errors"], counters["croibg_m_errors"][()] / c
    )
    components = list(absolute["normalization/components"].asstr()[()])
    paths = list(absolute["normalization/source_paths"].asstr()[()])
    assert components[-1] == "primary_monitor:ic2:" + kind
    assert paths[-1] == "../../auxillary/ic2"
    np.testing.assert_array_equal(file["abs/auxillary/ic2"], scan.ic2)
    assert file["abs/auxillary/ic2"].attrs["units"] == "adu"
    if kind == "rate":
        assert paths[0] == "../../auxillary/exposure_time"
        np.testing.assert_array_equal(
            file["abs/auxillary/exposure_time"], scan.exposure_time
        )
    # With omega, chi, delta zero the positive phi rotation tips the surface
    # normal towards the incident ray. Exact glancing angles are alpha+phi
    # and gamma-phi. Polarization is retained in F2 and is not applied again.
    intercepted = 0.8 * profile.flux_on_sample(alpha + 0.02, 0.01)
    np.testing.assert_allclose(
        counters["R_hkl"], 4 * (95 + scan.axis) / (c * qr * intercepted)
    )
    multiplier = 1 / (c * np.sin(alpha + 0.02) * np.sin(gamma - 0.02))
    np.testing.assert_allclose(counters["R_hkl"], counters["F2_hkl"][()] * multiplier)
    np.testing.assert_allclose(
        counters["R_hkl_errors"],
        counters["F2_hkl_errors"][()] * multiplier,
    )


@pytest.mark.parametrize("rocking", [False, True])
def test_reusing_scan_validates_normalization_sources(context, rocking):
    """A conflicting reused monitor must leave the original result readable."""
    ctx, scan, file = context
    scan.ic2 = np.array([5.])
    scan.exposure_time = .25
    state = CorrectionState(
        primary_monitor="ic2",
        primary_monitor_kind="rate",
        primary_monitor_unit="adu",
        total_flux_calibrated=False,
    )
    ctx.config_snapshot.corrections = state
    options = ctx.scanSelector.get_integration_options()
    options["normalization"] = True
    ray = np.zeros((len(scan), 9))
    ray[:, 4:] = np.column_stack(
        (np.ones(len(scan)), scan.axis, np.tile([3.0, 3.0, 1.0], (len(scan), 1)))
    )
    other = ray.copy()
    other[:, -1] = 0.0
    ctx = replace(
        ctx,
        getROIloc=lambda: (ray, other),
        scanSelector=integration.prepared_selector(
            options, 0, [0, 0, 0], [0, 0, 1], [3, 3], None
        ),
    )

    def integrate():
        """Use the normal acquisition entry point and reopen the result."""
        if rocking:
            return integration.integrate_rocking_scan(ctx, lines=[_prepared_line(ctx)])
        return integration.integrate_stationary_scan(ctx)

    assert integrate()["status"] == "success"
    paths = set(file["scan/measurement"])
    channel = file["scan/auxillary/ic2"]
    np.testing.assert_array_equal(channel[()], np.full(len(scan), 5.0))
    np.testing.assert_array_equal(
        file["scan/auxillary/exposure_time"], np.full(len(scan), 0.25)
    )
    owner = "rois" if rocking else "counters"
    group = file["scan/measurement"][next(iter(paths))]
    divisor = group[owner + "/C_norm"]
    # Same measured values supplied in a different broadcast form remain valid.
    scan.ic2 = np.full(len(scan), 5.0)
    assert integrate()["status"] == "success"
    paths = set(file["scan/measurement"])
    scan.ic2[-1] = 6.0
    conflict = integrate()
    assert (
        conflict["status"] == "error"
        and "Conflicting source-frame" in conflict["traceback"]
    )
    scan.ic2[-1] = 5.0
    state.primary_monitor_unit = "photons/s"
    conflict = integrate()
    assert (
        conflict["status"] == "error" and "Conflicting units" in conflict["traceback"]
    )
    assert paths == set(file["scan/measurement"])
    assert channel.attrs["units"] == "adu"
    np.testing.assert_array_equal(channel[()], np.full(len(scan), 5.0))
    np.testing.assert_array_equal(divisor[()], np.full(len(scan), 1.25))


def test_preexisting_monitor_shape_is_part_of_its_identity(context):
    """Reject an existing unordered image/grid as a source-frame channel."""
    from orgui.app.ctr_extraction import scan_auxiliary

    _, scan, file = context
    scan.ic2 = np.ones(len(scan))
    state = CorrectionState(primary_monitor="ic2", primary_monitor_kind="integrated")
    group = file.create_group("legacy_scan")
    group["auxillary/ic2"] = np.ones((len(scan), 1))
    with pytest.raises(ValueError, match="Conflicting source-frame readings"):
        scan_auxiliary(scan, state, True, existing=group)
    assert group["auxillary/ic2"].shape == (len(scan), 1)


def test_rocking_writer_keeps_normalization_names_as_shared_metadata(context):
    """Appending ROI rows must preserve the shared source-frame divisor."""
    from orgui.app.database import RockingBatchWriter
    from orgui.app.ctr_extraction import public_extraction
    from orgui.app.ctr_layout import read_extraction
    from orgui.app.config_data import (
        CurveCorrectionRecord, curve_correction_record_to_nxdict,
    )

    ctx, scan, file = context
    components = ("exposure", "primary_monitor:monitor:rate")
    writer = RockingBatchWriter(ctx.database, len(scan), 2)
    for value in (1.0, 2.0):
        base = np.full((1, len(scan)), value)
        record = CurveCorrectionRecord(
            algorithm="framewise_ctr_total_flux_v1",
            output_quantity="rocking_ctr_photon_curve",
            scale_convention="total_flux_relative",
            normalization_status="applied",
            normalization_divisor=np.ones(len(scan)),
            normalization_unit="relative_fluence",
            normalization_components=components,
            base_croibg=base, base_croibg_variance=base,
        )
        sigma = np.sqrt(base)
        data = {"rois": {"croibg": base, "croibg_errors": sigma,
                         "ctr_croibg": base, "ctr_croibg_errors": sigma}}
        public_extraction(
            data, curve_correction_record_to_nxdict(record),
            ctx.scanSelector.get_integration_options(), ctx.config_snapshot.corrections,
            rocking=True,
        )
        writer.append_tile("ctr", data)
    stored = writer.group["results/ctr"]
    restored = read_extraction(stored)
    assert restored.normalization_components == components
    assert restored.normalization_divisor.shape == (len(scan),)
    np.testing.assert_equal(restored.base_croibg[:, 0], [1.0, 2.0])
    writer.close(state="aborted")


@pytest.mark.parametrize("accelerator", [False, True])
def test_stationary_lines_read_once_and_route(context, monkeypatch, accelerator):
    """Pin stationary multi-line routing and one read per source frame."""
    ctx, scan, file = context
    if accelerator and not integration._roi_sum_accel.HAS_ACCEL_BACKEND:
        pytest.skip("Compiled ROI accelerator unavailable")
    monkeypatch.setattr(integration, "HAS_ACCEL", accelerator)
    lines = [
        {"id": "first", "H_0": [3, 0, 0], "H_1": [0, 0, 1]},
        {"id": "second", "H_0": [8, 0, 0], "H_1": [0, 0, 1]},
    ]

    def geometry(line):
        """Return distinguishable trajectories with an invalid second intersection."""
        array = np.zeros((len(scan), 9))
        array[:, 0] = line["H_0"][0]
        array[:, 2] = array[:, 5] = scan.axis
        array[:, 3:5] = 0.1
        array[:, 6:8] = [line["H_0"][0], 3]
        array[:, -1] = 1
        other = array.copy()
        other[:, -1] = 0
        return array, other

    result = integration.integrate_stationary_scan(
        ctx, lines=lines, geometry_provider=geometry
    )
    assert result["status"] == "success", result
    groups = [
        g for g in file["scan/measurement"].values() if g.attrs.get("orgui_line_id")
    ]
    for identifier, counts in (("first", 95), ("second", 195)):
        group = next(g for g in groups if g.attrs["orgui_line_id"] == identifier)
        np.testing.assert_allclose(
            group["counters/croibg"][()], 4 * (counts + scan.axis)
        )
    assert scan.reads == {i: 1 for i in range(len(scan))}


@pytest.mark.parametrize("total_flux", [False, True])
@pytest.mark.parametrize("lorentz", [False, True])
def test_reduction_tiles_match_full_nested_results(
    context, monkeypatch, total_flux, lorentz
):
    """Bounds, errors and auxiliary outputs use global curve order across tiles."""
    from orgui.app.config_data import (
        ConfigData,
        CurveCorrectionRecord,
        CURVE_CORRECTIONS_GROUP,
        curve_correction_record_to_nxdict,
    )

    ctx, scan, file = context
    entry = _prepared_line(ctx)
    for key in entry["rois"]:
        entry["rois"][key] *= 5
    entry["xy"] = np.repeat(entry["xy"], 5, axis=0)
    entry["geometry"] = np.repeat(entry["geometry"], 5, axis=0)
    for key in ("s_masked", "angles", "hkl_masked"):
        entry["reflections"][key] = np.repeat(entry["reflections"][key], 5, axis=0)
    result = integration.integrate_rocking_scan(
        ctx, lines=[entry], batch_options=integration.BatchOptions(frames=3, curves=2)
    )
    assert result["status"] == "success", result
    group = file["scan/measurement/first"]
    group["rois/alpha"][:] = 1.2
    if total_flux:
        # Explicitly reconstruct a historical calibrated v3 reduction input.
        del group.attrs["orgui_schema_version"]
        record = CurveCorrectionRecord(
            algorithm="framewise_ctr_total_flux_v1",
            output_quantity="rocking_ctr_photon_curve",
            scale_convention="total_flux_calibrated",
            normalization_status="applied",
            normalization_divisor=np.arange(1.0, 8.0),
            illumination_status="applied",
            illumination_convention="total_flux_H",
            illumination_divisor=np.linspace(0.2, 1.0, 35).reshape(5, 7),
            base_croibg=group["rois/croibg"][()],
            base_croibg_variance=group["rois/croibg_errors"][()] ** 2,
            alpha=np.deg2rad(group["rois/alpha"][()]),
            profile_provenance={
                "wavelength_angstrom": 1.0,
                "unitcell_area_angstrom2": 1.0,
            },
        )
        dicttonx(
            {CURVE_CORRECTIONS_GROUP: curve_correction_record_to_nxdict(record)}, group
        )
    roi_info = {
        "sig_1": {"from": np.array([1.0, 2.0, 1.0, 2.0, 3.0]), "to": np.full(5, 4.0)},
        "bg_1": {"from": np.zeros(5), "to": np.ones(5)},
        "bg_2": {"from": np.full(5, 5.0), "to": np.full(5, 6.0)},
    }
    dicttonx({"integration": roi_info}, group, update_mode="add")
    dicttonx(
        {"exposure_time": np.arange(1.0, 8.0)},
        file["scan/auxillary"],
        update_mode="add",
    )
    driver = ReductionDriver()
    driver._currentRoInfo = {"name": group.name, "axisname": "th", "axis": scan.axis}
    driver.footprintAction = SimpleNamespace(currentData=lambda: "keep")
    driver.lorentzButton = SimpleNamespace(isChecked=lambda: lorentz)
    saved = []
    driver.database = SimpleNamespace(
        nxfile=file,
        config_target=None,
        add_nxdict=lambda data, **kwargs: saved.append(data),
    )
    monkeypatch.setattr(
        "orgui.app.rocking_counters.save_rocking_reduction",
        lambda db, parent, name, data, divisor: saved.append(data),
    )
    monkeypatch.setattr(ConfigData, "from_gui", lambda gui: ctx.config_snapshot)
    detector_reads = []
    record_reads = []
    read_record = RockingPeakIntegrator._storedCurveCorrectionRecord

    def stored_detector(scangroup):
        """Count geometry rebuilds across complete reduction runs."""
        detector_reads.append(scangroup.name)
        return None

    def stored_record(curvegroup):
        """Count correction parsing across complete reduction runs."""
        record_reads.append(curvegroup.name)
        return read_record(curvegroup)

    monkeypatch.setattr(driver, "_stored_detector", stored_detector)
    monkeypatch.setattr(driver, "_storedCurveCorrectionRecord", stored_record)
    monkeypatch.setattr(
        RockingPeakIntegrator, "_storedCurveCorrectionRecord",
        staticmethod(stored_record),
    )
    for size in (5, 1, 2):
        driver.rocking_batch_options = integration.BatchOptions(curves=size)
        driver.integrate()

    assert len(detector_reads) == (3 if lorentz else 0)
    assert len(record_reads) == 3

    def compare(a, b):
        """Compare every nested reduced array and metadata field."""
        assert a.keys() == b.keys()
        for key in a:
            if isinstance(a[key], dict):
                compare(a[key], b[key])
            elif isinstance(a[key], np.ndarray):
                if a[key].dtype.kind in "OSU":
                    np.testing.assert_array_equal(a[key], b[key])
                else:
                    np.testing.assert_allclose(a[key], b[key])
            else:
                assert a[key] == b[key]

    compare(saved[0], saved[1])
    compare(saved[0], saved[2])


def test_failed_source_does_not_publish_or_leave_staging(context):
    """Abort extraction cleanly when a source image cannot be read."""
    ctx, scan, file = context
    original = scan.get_raw_img

    def broken(index):
        """Inject an I/O failure into an otherwise usable test job."""
        if index == 4:
            raise OSError("source disconnected")
        return original(index)

    scan.get_raw_img = broken
    result = integration.integrate_rocking_scan(
        ctx,
        lines=[_prepared_line(ctx)],
        batch_options=integration.BatchOptions(frames=2, curves=1),
    )
    assert result["status"] == "error"
    assert not result["paths"]
    assert "scan" not in file
    assert "_orgui_integration_work" not in file


def test_cancelled_assembly_publishes_only_completed_lines(context, monkeypatch):
    """Remove a cancelled line before it can be published."""
    ctx, scan, file = context
    progress = SimpleNamespace(
        value=0,
        update=lambda value: setattr(progress, "value", value),
        wasCanceled=lambda: progress.value >= len(scan) + 1,
        finish=lambda: None,
    )
    monkeypatch.setattr(
        logger_utils, "create_progress_logger", lambda *a, **kw: progress
    )
    result = integration.integrate_rocking_scan(
        ctx, lines=[_prepared_line(ctx), _prepared_line(ctx, 8, "second")]
    )
    assert result["status"] == "cancelled"
    assert not result["paths"]
    assert "scan" not in file
    assert "_orgui_integration_work" not in file


def _run_preflight_mode(ctx, mode):
    if mode == "rocking":
        return integration.integrate_rocking_scan(ctx, lines=[_prepared_line(ctx)])
    if mode == "single":
        return integration.integrate_stationary_scan(ctx)
    return integration.integrate_stationary_scan(
        ctx, lines=[{"id": "first", "H_0": [3, 0, 0], "H_1": [0, 0, 1]}],
        geometry_provider=lambda line: pytest.fail("geometry before preflight"),
    )


@pytest.mark.parametrize("mode", ["rocking", "stationary", "single"])
@pytest.mark.parametrize("problem, expected", [
    ("missing_exposure", "exposure_time is required"),
    ("invalid_exposure", "exposure_time must"),
    ("missing_monitor", "no primary monitor"),
    ("invalid_monitor", "monitor must"),
    ("counter_shape", "broadcast"),
    ("missing_flux", "requires total_incident_flux"),
    ("missing_reference", "reference_monitor is required"),
    ("missing_reference_exposure", "reference_exposure is required"),
])
def test_normalization_preflight_precedes_extraction(context, mode, problem, expected):
    """Validate every frame's counters before workers or geometry are started."""
    ctx, scan, file = context
    scan.ic2 = np.ones(len(scan))
    scan.exposure_time = np.ones(len(scan))
    state = CorrectionState(
        primary_monitor="ic2", primary_monitor_kind="rate",
        total_flux_calibrated=False,
    )
    if problem == "missing_exposure":
        del scan.exposure_time
    elif problem == "invalid_exposure":
        scan.exposure_time[-1] = np.nan
    elif problem == "missing_monitor":
        del scan.ic2
    elif problem == "invalid_monitor":
        scan.ic2[-1] = 0.0
    elif problem == "counter_shape":
        scan.ic2 = np.ones(len(scan) - 1)
    else:
        state.total_flux_calibrated = True
        if problem != "missing_flux":
            state.total_incident_flux = 1000.0
        if problem == "missing_reference_exposure":
            state.primary_monitor_kind = "integrated"
            state.monitor_reference_reading = 10.0
    ctx.config_snapshot.corrections = state
    options = ctx.scanSelector.get_integration_options()
    options["normalization"] = True
    ctx.scanSelector.get_integration_options = lambda: options
    reads = scan.reads.copy()
    result = _run_preflight_mode(ctx, mode)
    assert result["status"] == "error"
    assert result["message"].startswith("Correction preflight failed:")
    assert expected in result["message"]
    assert scan.reads == reads
    assert not list(file)


@pytest.mark.parametrize("mode", ["rocking", "stationary", "single"])
@pytest.mark.parametrize("problem, expected", [
    ("horizontal", "horizontal_interception"),
    ("shape", "unsupported sample-interception settings version"),
    ("azimuth", "missing_motor"),
    ("profile", "finite positive peak density"),
])
def test_footprint_preflight_precedes_extraction(context, mode, problem, expected):
    """Footprint settings fail early without performing overlap quadrature."""
    from orgui.datautils.xrayutils.corrections.beamprofile import top_hat_profile

    ctx, scan, file = context
    profile = top_hat_profile(300e-6)
    settings = {}
    if problem in {"shape", "azimuth"}:
        settings = {
            "enabled": True, "version": 1 if problem == "azimuth" else 99,
            "shape": {"kind": "rectangle", "dimensions_m": [.01, .01]},
            "azimuth_source": "missing_motor" if problem == "azimuth" else "auto",
            "normal_rotation_confirmed": True,
            "horizontal": {
                "analytical": True, "shape": "Top hat", "shape_values": [20000],
            },
        }
    elif problem == "profile":
        profile = SimpleNamespace(peak_density=np.nan)
    ctx.config_snapshot.corrections = CorrectionState(
        total_flux_calibrated=False, sample_interception=settings,
    )
    options = ctx.scanSelector.get_integration_options()
    options["footprint"] = True
    ctx = replace(
        ctx, getMuOm=lambda: (np.full(len(scan), .01), np.zeros(len(scan))),
        scanSelector=integration.prepared_selector(
            options, 0, [3, 0, 0], [0, 0, 1], [3, 3],
            SimpleNamespace(beamProfile=lambda: profile, sampleLength=lambda: .01),
        ),
    )
    reads = scan.reads.copy()
    result = _run_preflight_mode(ctx, mode)
    assert result["status"] == "error"
    assert result["message"].startswith("Correction preflight failed:")
    assert expected in result["message"]
    assert scan.reads == reads
    assert not list(file)


@pytest.mark.parametrize("normalize, kind", [(False, "rate"), (True, "integrated")])
def test_preflight_preserves_optional_exposure(context, normalize, kind):
    """Disabled normalization and integrated monitors need no frame exposure."""
    ctx, scan, _ = context
    scan.ic2 = np.ones(len(scan))
    ctx.config_snapshot.corrections = CorrectionState(
        primary_monitor="ic2", primary_monitor_kind=kind,
        total_flux_calibrated=False,
    )
    options = ctx.scanSelector.get_integration_options()
    options["normalization"] = normalize
    ctx.scanSelector.get_integration_options = lambda: options
    result = integration.integrate_rocking_scan(ctx, lines=[_prepared_line(ctx)])
    assert result["status"] == "success", result


@pytest.mark.parametrize("existing", [False, True])
def test_missing_exposure_preflight_keeps_database_usable(
    context, monkeypatch, existing
):
    """A correction failure does no extraction and leaves the database usable."""
    ctx, scan, file = context
    if existing:
        file["scan/title"] = "previous scan"
        file["scan/measurement/previous"] = [123.0]
    scan.ic2 = np.ones(len(scan))
    ctx.config_snapshot.corrections = CorrectionState(
        primary_monitor="ic2", primary_monitor_kind="rate",
        total_flux_calibrated=False,
    )
    options = ctx.scanSelector.get_integration_options()
    options["normalization"] = True
    ctx.scanSelector.get_integration_options = lambda: options
    refreshed = []
    ctx.database.sync_integration_results = lambda: refreshed.append(True)

    def finish():
        assert "_orgui_integration_work" not in file
        assert refreshed == [True]

    monkeypatch.setattr(
        logger_utils, "create_progress_logger",
        lambda *a, **kw: SimpleNamespace(
            update=lambda value: None, wasCanceled=lambda: False, finish=finish
        ),
    )
    reads_before = scan.reads.copy()
    result = integration.integrate_rocking_scan(ctx, lines=[_prepared_line(ctx)])
    assert result["status"] == "error"
    assert "exposure_time is required for a rate monitor" in result["traceback"]
    assert not result["paths"]
    assert scan.reads == reads_before
    assert refreshed == []
    if existing:
        assert file["scan/title"].asstr()[()] == "previous scan"
        np.testing.assert_array_equal(file["scan/measurement/previous"], [123.0])
        assert list(file["scan/measurement"]) == ["previous"]
    else:
        assert "scan" not in file

    # The same database supports a retry once the missing metadata is supplied.
    scan.exposure_time = np.ones(len(scan))
    refreshed.clear()
    result = integration.integrate_rocking_scan(ctx, lines=[_prepared_line(ctx)])
    assert result["status"] == "success"
    assert result["paths"] == ["/scan/measurement/first"]


def test_cancel_after_publication_keeps_completed_line(context, monkeypatch):
    """Cancellation during a later line leaves a previously published line usable."""
    from orgui.app.database import RockingBatchWriter

    ctx, scan, file = context
    cancelled = [False]
    progress = SimpleNamespace(
        update=lambda value: None, wasCanceled=lambda: cancelled[0], finish=lambda: None
    )
    monkeypatch.setattr(
        logger_utils, "create_progress_logger", lambda *a, **kw: progress
    )
    publish = RockingBatchWriter.publish

    def completed(writer, *args, **kwargs):
        """Cancel immediately after a complete line is published."""
        result = publish(writer, *args, **kwargs)
        cancelled[0] = True
        return result

    monkeypatch.setattr(RockingBatchWriter, "publish", completed)
    result = integration.integrate_rocking_scan(
        ctx, lines=[_prepared_line(ctx), _prepared_line(ctx, 8, "second")]
    )
    assert result["status"] == "cancelled"
    assert result["paths"] == ["/scan/measurement/first"]
    np.testing.assert_allclose(
        file["scan/measurement/first/rois/croibg"][0], 4 * (95 + scan.axis)
    )
    assert "second" not in file["scan/measurement"]
    assert "_orgui_integration_work" not in file


def test_failed_publication_removes_new_scan_metadata(context, monkeypatch):
    """A failed result move must roll back the newly published scan shell."""
    ctx, _, file = context
    move = h5py.Group.move

    def fail_result_move(group, source, target):
        if "/results/" in source:
            raise OSError("result move failed")
        return move(group, source, target)

    monkeypatch.setattr(h5py.Group, "move", fail_result_move)
    result = integration.integrate_rocking_scan(ctx, lines=[_prepared_line(ctx)])
    assert result["status"] == "error"
    assert "result move failed" in result["traceback"]
    assert not result["paths"]
    assert "scan" not in file
    assert "_orgui_integration_work" not in file


@pytest.mark.parametrize("accelerator", [False, True])
def test_mask_and_background_image_across_rocking_tiles(
    context, monkeypatch, accelerator
):
    """Masked signal scaling and background-image subtraction retain their formula."""
    ctx, scan, file = context
    if accelerator and not integration._roi_sum_accel.HAS_ACCEL_BACKEND:
        pytest.skip("Compiled ROI accelerator unavailable")
    monkeypatch.setattr(integration, "HAS_ACCEL", accelerator)
    options = ctx.scanSelector.get_integration_options()
    options["mask"] = True
    mask = np.zeros((12, 12), dtype=bool)
    mask[2, 2] = True
    background = np.full((12, 12), 2.0)
    background[2:4, 2:4] = 10.0
    ctx = replace(
        ctx,
        background_image=background,
        scanSelector=integration.prepared_selector(
            options, 0, [0, 0, 0], [0, 0, 1], [3, 3], None
        ),
        get_detector_mask=lambda shape: mask,
    )
    result = integration.integrate_rocking_scan(
        ctx,
        lines=[_prepared_line(ctx), _prepared_line(ctx, 8, "second")],
        batch_options=integration.BatchOptions(frames=3, curves=1),
    )
    assert result["status"] == "success", result
    np.testing.assert_allclose(
        file["scan/measurement/first/rois/croibg"][0], 4 * (87 + scan.axis)
    )
    np.testing.assert_allclose(
        file["scan/measurement/second/rois/croibg"][0], 4 * (195 + scan.axis)
    )
    assert scan.reads == {i: 1 for i in range(len(scan))}


def test_masked_line_does_not_shift_other_line(context):
    """Dropping masked rows preserves other line IDs and sampling indices."""
    ctx, scan, file = context
    options = ctx.scanSelector.get_integration_options()
    options["mask"] = True
    mask = np.zeros((12, 12), dtype=bool)
    mask[2:4, 2:4] = True
    ctx = replace(
        ctx,
        scanSelector=integration.prepared_selector(
            options, 0, [0, 0, 0], [0, 0, 1], [3, 3], None
        ),
        get_detector_mask=lambda shape: mask,
    )
    second = _prepared_line(ctx, 8, "second")
    second["point_indices"] = np.array([19])
    result = integration.integrate_rocking_scan(
        ctx, lines=[_prepared_line(ctx), second]
    )
    assert result["status"] == "success", result
    assert result["paths"] == ["/scan/measurement/second"]
    assert "first" not in file["scan/measurement"]
    assert file["scan/measurement/second/rois/point_index"][0] == 19


@pytest.mark.parametrize("compression", [None, "gzip", "lzf"])
def test_writer_reuses_compression_and_persists_batch_options(context, compression):
    """Final groups preserve the database's existing compression choice."""
    ctx, scan, file = context
    ctx.database.compression = compression
    result = integration.integrate_rocking_scan(
        ctx,
        lines=[_prepared_line(ctx)],
        batch_options=integration.BatchOptions(frames=3, curves=1, memory_mib=8),
    )
    assert result["status"] == "success", result
    group = file["scan/measurement/first"]
    assert group["rois/croibg"].compression == compression
    assert group.attrs["orgui_frame_batch"] == 3
    assert group.attrs["orgui_memory_mib"] == 8


def test_reduction_cancellation_prevents_any_save(context, monkeypatch):
    """A cancellation cannot reach the old partial-array aggregation branch."""
    ctx, scan, file = context
    result = integration.integrate_rocking_scan(ctx, lines=[_prepared_line(ctx)])
    assert result["status"] == "success"
    group = file["scan/measurement/first"]
    driver = ReductionDriver()
    driver.database = SimpleNamespace(
        nxfile=file, add_nxdict=lambda *a, **kw: pytest.fail("partial save")
    )
    driver._currentRoInfo = {"name": group.name, "axisname": "th", "axis": scan.axis}
    driver.footprintAction = SimpleNamespace(currentData=lambda: "keep")
    progress = SimpleNamespace(wasCanceled=lambda: True, finish=lambda: None)
    monkeypatch.setattr(
        logger_utils, "create_progress_logger", lambda *a, **kw: progress
    )
    with pytest.raises(integration.IntegrationCancelled):
        driver.integrate()


def test_live_footprint_replacement_reads_only_requested_rows(context, monkeypatch):
    """Live beam settings must not force a full incidence or base-curve read."""
    from orgui.app.config_data import (
        CurveCorrectionRecord,
        CURVE_CORRECTIONS_GROUP,
        curve_correction_record_to_nxdict,
    )
    from orgui.app.integration_corrections import framewise_illumination_divisor
    from orgui.datautils.xrayutils.corrections.beamprofile import top_hat_profile

    ctx, scan, file = context
    base = np.arange(1.0, 36.0).reshape(5, 7)
    alpha = np.linspace(0.01, 0.03, 35).reshape(5, 7)
    record = CurveCorrectionRecord(
        algorithm="framewise_ctr_total_flux_v1",
        output_quantity="rocking_ctr_photon_curve",
        scale_convention="total_flux_relative",
        normalization_status="applied",
        normalization_divisor=np.arange(1.0, 8.0),
        illumination_status="applied",
        illumination_convention="total_flux_H",
        illumination_divisor=np.ones((5, 7)),
        alpha=alpha,
        base_croibg=base,
        base_croibg_variance=base,
    )
    dicttonx(
        {"curve": {CURVE_CORRECTIONS_GROUP: curve_correction_record_to_nxdict(record)}},
        file,
    )
    driver = ReductionDriver()
    driver.database = SimpleNamespace(nxfile=file)
    driver._currentRoInfo = {"name": "/curve", "axisname": "th", "axis": scan.axis}
    driver.footprintAction = SimpleNamespace(currentData=lambda: "apply")
    profile = top_hat_profile(3e-4)
    driver.integrationCorrection = SimpleNamespace(
        beamProfile=lambda: profile,
        sampleLength=lambda: 0.01,
        horizontalInterceptedFraction=lambda: 1.0,
    )
    original = h5py.Dataset.__getitem__
    reads = []

    def read(dataset, key):
        """Reject unbounded reads of per-curve test data."""
        if dataset.ndim == 2:
            assert isinstance(key, slice), (dataset.name, key)
            assert key.start == 1 and key.stop == 3
            reads.append(dataset.name)
        return original(dataset, key)

    monkeypatch.setattr(h5py.Dataset, "__getitem__", read)
    driver._prepareFootprintAction(file["curve"], lazy=True)
    curve = driver.get_all_ro_curves(rows=slice(1, 3))
    illumination = framewise_illumination_divisor(
        alpha[1:3], 0.01, profile, horizontal_fraction=1.0
    )[0]
    np.testing.assert_allclose(
        curve["croibg"], base[1:3] / np.arange(1.0, 8.0) / illumination
    )
    assert reads


def test_plugin_filter_and_failed_writer_setup(context, monkeypatch):
    """Plugin filter mappings work, and setup failures leave no temporary job."""
    from orgui.app.database import RockingBatchWriter

    plugin = pytest.importorskip("hdf5plugin")
    ctx, scan, file = context
    ctx.database.compression = plugin.LZ4()
    result = integration.integrate_rocking_scan(ctx, lines=[_prepared_line(ctx)])
    assert result["status"] == "success", result
    dataset = file["scan/measurement/first/rois/croibg"]
    assert dataset.id.get_create_plist().get_filter(0)[0] == plugin.LZ4.filter_id
    original = h5py.Group.create_dataset

    def broken(group, name, *a, **kw):
        """Inject an I/O failure into an otherwise usable test job."""
        if name == "counters/2":
            raise OSError("cannot allocate staging dataset")
        return original(group, name, *a, **kw)

    monkeypatch.setattr(h5py.Group, "create_dataset", broken)
    with pytest.raises(OSError, match="cannot allocate"):
        RockingBatchWriter(ctx.database, 7, 1)
    assert "_orgui_integration_work" not in file


def test_main_window_guard_restores_controls_and_blocks_reentry(context):
    """Progress event processing cannot start a second job against captured state."""
    from orgui.app.orGUI import orGUI

    ctx, _, _ = context

    class Control:
        enabled = True

        def isEnabled(self):
            """Return the captured control state."""
            return self.enabled

        def setEnabled(self, value):
            """Update the captured control state."""
            self.enabled = value

    central, menu = Control(), Control()
    window = SimpleNamespace(
        centralWidget=lambda: central,
        menuBar=lambda: menu,
        _integration_context=lambda: ctx,
    )

    def operation(captured):
        """Verify that the outer job rejects reentry during progress events."""
        assert captured is ctx
        assert not central.enabled and not menu.enabled
        second = orGUI._run_scan_integration(window, lambda ctx: pytest.fail("reentry"))
        assert second["status"] == "error"
        return {"status": "success"}

    assert orGUI._run_scan_integration(window, operation)["status"] == "success"
    assert central.enabled and menu.enabled
    assert not window._scan_integration_active
    with pytest.raises(OSError):
        orGUI._run_scan_integration(
            window, lambda ctx: (_ for _ in ()).throw(OSError("failed"))
        )
    assert central.enabled and menu.enabled
    assert not window._scan_integration_active


@pytest.mark.parametrize("background", [False, True])
def test_rocking_frames_fill_final_datasets_once(context, monkeypatch, background):
    """Raw outputs are preallocated, filled once, and published without copies."""
    from orgui.app import database

    ctx, scan, file = context
    if background:
        ctx = replace(ctx, background_image=np.ones((12, 12)))
    writer_type = database._RockingFrameWriter
    original_write = writer_type.write_frames
    identities = {}
    writes = []
    pool_count = []
    executor = integration.concurrent.futures.ThreadPoolExecutor

    def pool(*args, **kwargs):
        """Count pool lifetimes across frame batches."""
        pool_count.append(1)
        return executor(*args, **kwargs)

    def capture(writer, start, buffer):
        """Observe final arrays before the first frame block is persisted."""
        assert "counters" not in writer.group
        for name, size in writer._lines:
            group = writer.group[f"results/{name}"]
            for key in ("croi", "bgroi", "h"):
                assert group[f"rois/{key}"].shape == (size, len(scan))
            dataset = group["rois/croi"]
            identities[name] = h5py.h5o.get_info(dataset.id).addr
        writes.append(start)
        original_write(writer, start, buffer)

    monkeypatch.setattr(writer_type, "write_frames", capture)
    monkeypatch.setattr(integration.concurrent.futures, "ThreadPoolExecutor", pool)
    monkeypatch.setattr(database, "dicttonx", lambda *a, **kw: pytest.fail("dictdump"))
    monkeypatch.setattr(h5py.Dataset, "resize", lambda *a, **kw: pytest.fail("resize"))
    result = integration.integrate_rocking_scan(
        ctx, lines=[_prepared_line(ctx), _prepared_line(ctx, 8, "second")],
        batch_options=integration.BatchOptions(frames=3, curves=1),
    )
    assert result["status"] == "success", result
    assert writes == [0, 3, 6]
    assert len(pool_count) == 1
    assert scan.reads == {i: 1 for i in range(len(scan))}
    for name, address in identities.items():
        group = file[f"scan/measurement/{name}"]
        assert h5py.h5o.get_info(group["rois/croi"].id).addr == address
        assert "ctr_curve_v3" not in group
        assert group["rois"].attrs["uncertainty_model"] == "poisson"
        assert "croi_variance" not in group["rois"]


@pytest.mark.parametrize("degree", [2, 3, 4])
def test_polynomial_covariance_survives_rocking_batches(context, degree):
    """Saved variances follow fit influence weights, rather than fitted counts."""
    ctx, scan, file = context
    options = ctx.scanSelector.get_integration_options()
    options["advanced"].update(fitted_background=True, fitted_background_order=degree)
    ctx = replace(ctx, scanSelector=integration.prepared_selector(
        options, 0, [0, 0, 0], [0, 0, 1], [3, 3], None
    ))
    line = _prepared_line(ctx)
    line["rois"].update(
        left=[(slice(0, 2), slice(0, 6))],
        right=[(slice(4, 6), slice(0, 6))],
        top=[(slice(2, 4), slice(0, 2))],
        bottom=[(slice(2, 4), slice(4, 6))],
    )
    signal_coordinates = np.array([(x, y) for y in range(2, 4) for x in range(2, 4)])
    background_coordinates = np.array([
        (x, y) for y in range(6) for x in range(6)
        if not (2 <= x < 4 and 2 <= y < 4)
    ])

    def design(coordinates):
        """Independent full-rank polynomial design in raw pixel coordinates."""
        x, y = coordinates.T
        return np.array([
            x**px * y**py for total in range(degree + 1)
            for px in range(total + 1) for py in [total - px]
        ]).T.astype(float)

    weights = np.linalg.lstsq(
        design(background_coordinates).T, design(signal_coordinates).sum(axis=0),
        rcond=None,
    )[0]
    variance_prediction = 5.0 * np.dot(weights, weights)
    result = integration.integrate_rocking_scan(
        ctx, lines=[line], batch_options=integration.BatchOptions(frames=3, curves=1)
    )
    assert result["status"] == "success", result
    group = file["scan/measurement/first"]
    base = group["rois"]
    count = 4.0 * (100.0 + scan.axis)
    np.testing.assert_allclose(base["croi_variance"][0], count)
    np.testing.assert_allclose(base["bgroi_variance"][0],
                               variance_prediction * (32.0 / 4.0)**2, rtol=1e-9)
    np.testing.assert_allclose(base["croi_bgroi_covariance"][0], 0.0)
    np.testing.assert_allclose(group["rois/croibg_errors"][0]**2,
                               count + variance_prediction, rtol=1e-9)
    assert base["croi_variance"].id != base["croi"].id
    assert base["bgroi_variance"].id != base["bgroi"].id
    assert base.attrs["uncertainty_model"] == "linear_poisson_covariance_v1"


def test_polynomial_covariance_survives_stationary_trajectories(context):
    """Moving-ROI counter groups retain fitted moments through saved errors."""
    ctx, scan, file = context
    options = ctx.scanSelector.get_integration_options()
    options["advanced"].update(fitted_background=True, fitted_background_order=4)
    options["region"].update(left=2, right=2, top=2, bottom=2)
    ctx = replace(ctx, scanSelector=integration.prepared_selector(
        options, 0, [0, 0, 0], [0, 0, 1], [3, 3], None
    ))

    def geometry(line):
        """A fixed valid trajectory plus the absent second intersection."""
        array = np.zeros((len(scan), 9))
        array[:, 0] = line["H_0"][0]
        array[:, 2] = array[:, 5] = scan.axis
        array[:, 3:5] = .1
        array[:, 6:8] = [3., 3.]
        array[:, -1] = 1.
        other = array.copy()
        other[:, -1] = 0.
        return array, other

    result = integration.integrate_stationary_scan(
        ctx, lines=[{"id": "first", "H_0": [3, 0, 0], "H_1": [0, 0, 1]}],
        geometry_provider=geometry,
    )
    assert result["status"] == "success", result
    group = next(g for g in file["scan/measurement"].values()
                 if "counters" in g and np.any(g["counters/croi"][()] > 0))
    base = group["counters"]
    signal_variance = base["croi_variance"][()]
    background_variance = base["bgroi_variance"][()]
    assert not np.allclose(background_variance, base["bgroi"][()])
    np.testing.assert_array_equal(base["croi_bgroi_covariance"][()], 0.)
    expected = signal_variance + (4.0 / 16.0)**2 * background_variance
    np.testing.assert_allclose(group["counters/croibg_errors"][()]**2, expected)


@pytest.mark.parametrize("stationary", [False, True])
@pytest.mark.parametrize("background", ["sum", "fit", "image"])
def test_repair_moments_survive_extraction(context, stationary, background):
    """Repair covariance survives batching, trajectories and NeXus persistence."""
    from orgui.app import _roi_sum_cpp as native

    ctx, scan, file = context
    mask = np.zeros((12, 12), dtype=bool)
    mask[2, 2] = True
    gaps = np.empty((0, 2), dtype=np.int32)
    repair = SimpleNamespace(max_component_pixels=4, max_span=3,
                             radius=1, min_valid_neighbors=2)
    options = ctx.scanSelector.get_integration_options()
    options["mask"] = True
    if background == "fit":
        options["advanced"].update(fitted_background=True, fitted_background_order=4)
    bg = np.ones((12, 12))
    bg[2:4, 2:4] = 2.
    ctx = replace(
        ctx, get_detector_mask=lambda shape: mask,
        _repair_config_for_image=lambda shape: (True, repair, gaps, gaps),
        background_image=bg if background == "image" else None,
        scanSelector=integration.prepared_selector(
            options, 0, [0, 0, 0], [0, 0, 1], [3, 3], None),
    )
    if stationary:
        def geometry(line):
            """One valid intersection and one absent intersection."""
            first = np.zeros((len(scan), 9))
            first[:, 0] = 3.
            first[:, 2] = first[:, 5] = scan.axis
            first[:, 3:5] = .1
            first[:, 6:8] = [3., 3.]
            first[:, -1] = 1.
            second = first.copy()
            second[:, -1] = 0.
            return first, second

        result = integration.integrate_stationary_scan(
            ctx, lines=[{"id": "first", "H_0": [3, 0, 0], "H_1": [0, 0, 1]}],
            geometry_provider=geometry,
        )
    else:
        result = integration.integrate_rocking_scan(
            ctx, lines=[_prepared_line(ctx)],
            batch_options=integration.BatchOptions(frames=3, curves=1),
        )
    assert result["status"] == "success", result
    owner = "counters" if stationary else "rois"
    group = next(g for g in file["scan/measurement"].values()
                 if owner in g and np.any(g[owner + "/croi"][()] > 0))
    base = counters = group[owner]
    vc, vb, cov = [np.asarray(base[key]).ravel() for key in (
        "croi_variance", "bgroi_variance", "croi_bgroi_covariance")]
    assert base.attrs["uncertainty_model"] == (
        "median_poisson_neighborhood_plugin_v1")
    assert base["croi_variance"].id != base["croi"].id
    assert np.all(cov > 0.)
    ratio = np.asarray(counters["croi_pix"]).ravel() / np.asarray(
        counters["bgroi_pix"]).ravel()
    expected = vc + ratio**2*vb - 2*ratio*cov
    np.testing.assert_allclose(
        np.asarray(counters["croibg_errors"]).ravel()**2, expected)
    if background != "fit":
        peak = 100. + scan.axis
        rates = (peak + 5.) / 2.
        values = np.array([native._median_poisson_moments(4, rate) for rate in rates])
        np.testing.assert_allclose(vc, peak + 2*rates + values[:, 1] + 4*values[:, 2])
        np.testing.assert_allclose(vb, 15. + rates)
        np.testing.assert_allclose(cov, values[:, 2])
    if background == "image":
        # The fixed reference's three valid center pixels are area-normalized
        # to the four-pixel repaired center; its center/background ratio is2.
        alternate = vc + 4*vb - 4*cov
        np.testing.assert_allclose(
            np.asarray(counters["croibg_bgimg_errors"]).ravel()**2, alternate)


def test_rocking_frame_buffers_overlap_writing_without_reuse(context):
    """Next-batch work runs while the collector owns the current buffer."""
    from threading import Event

    ctx, _, _ = context
    next_batch = Event()
    seen = []

    def worker(i):
        """Expose next-batch activity and return distinguishable frames."""
        if i >= 3:
            next_batch.set()
        seen.append(i)
        return (np.full((2, 4), i, dtype=float),) * 2

    progress = SimpleNamespace(update=lambda value: None, wasCanceled=lambda: False)
    batches = integration._rocking_frame_batches(
        ctx, worker, worker(0), 7, 2, 3, 2, progress
    )
    try:
        start, first = next(batches)
        assert start == 0
        saved = first.copy()
        assert next_batch.wait(3), "writer blocked next-batch extraction"
        np.testing.assert_array_equal(first, saved)
        # No scan-wide prefetch: only two bounded buffers can be queued.
        assert max(seen) < 6
        collected = [(start, first.copy())]
        collected.extend((start, values.copy()) for start, values in batches)
    finally:
        batches.close()
    assert sorted(seen) == list(range(7))
    for start, values in collected:
        for j in range(values.shape[1]):
            np.testing.assert_array_equal(values[:, j], start + j)


@pytest.mark.parametrize("groups", [2, 3])
@pytest.mark.parametrize("roi_count", [1, 32000])
def test_extraction_array_budget_includes_workers_and_two_buffers(groups, roi_count):
    """Frame size and worker count obey the shared numerical-array budget."""
    options = integration.BatchOptions(memory_mib=64)
    frames, workers = options.extraction_sizes(10000, roi_count, groups, 16)
    bytes_per_result = roi_count * groups * 4 * 8
    peak = ((2 * frames + workers) * bytes_per_result
            + frames * roi_count * 8)
    assert peak <= options.memory_mib * 2**20
    assert frames >= 1 and 1 <= workers <= 16


def test_preallocated_rows_compact_only_masked_curves(context):
    """Dropped ROI rows preserve raw counters, denominators and point indices."""
    ctx, scan, file = context
    first, second = _prepared_line(ctx), _prepared_line(ctx, 8)
    line = dict(first)
    line["xy"] = np.concatenate([first["xy"], second["xy"]] * 2)
    line["geometry"] = np.concatenate([first["geometry"], second["geometry"]] * 2)
    line["rois"] = {k: (v + second["rois"][k]) * 2 for k, v in first["rois"].items()}
    line["reflections"] = dict(first["reflections"])
    for key in ("angles", "s_masked", "hkl_masked"):
        line["reflections"][key] = np.repeat(first["reflections"][key], 4, axis=0)
    line["point_indices"] = np.array([11, 22, 33, 44])
    options = ctx.scanSelector.get_integration_options()
    options["mask"] = True
    mask = np.zeros((12, 12), dtype=bool)
    mask[2:4, 2:4] = True
    ctx = replace(
        ctx, get_detector_mask=lambda shape: mask,
        scanSelector=integration.prepared_selector(
            options, 0, [0, 0, 0], [0, 0, 1], [3, 3], None
        ),
    )
    result = integration.integrate_rocking_scan(
        ctx, lines=[line], batch_options=integration.BatchOptions(frames=3, curves=1)
    )
    assert result["status"] == "success", result
    group = file["scan/measurement/first"]
    np.testing.assert_array_equal(group["rois/point_index"], [22, 44])
    np.testing.assert_allclose(
        group["rois/croi"], np.tile(4 * (200 + scan.axis), (2, 1))
    )
    np.testing.assert_array_equal(group["rois/Cfactors_croi_pix"], np.full((2, 7), 4.0))
    assert group["rois/croi"].shape == (2, 7)
    assert "ctr_curve_v3" not in group


def test_fixed_roi_geometry_reuses_pixel_direction(context, monkeypatch):
    """Scalar detector positions broadcast over changing incidence and arm groups."""
    from orgui.datautils.xrayutils.DetectorCalibration import Detector2D_SXRD

    ctx, scan, _ = context
    dc = Detector2D_SXRD()
    dc.detector.pixel1 = dc.detector.pixel2 = 1e-4
    dc.dist = 0.4
    dc.poni1 = dc.poni2 = 0.001
    mu = np.linspace(.006, .015, len(scan))
    om = -np.deg2rad(scan.axis)
    groups = [(slice(0, 3), 0., 0.), (slice(3, 7), .02, .1)]
    ctx = replace(
        ctx, getMuOm=lambda: (mu, om),
        getArmAngles=lambda: (np.r_[np.zeros(3), np.full(4, .02)],
                              np.r_[np.zeros(3), np.full(4, .1)]),
        ubcalc=SimpleNamespace(
            detectorCal=dc, n=1 - 1e-6, chi=0., phi=0.,
            angles=SimpleNamespace(anglesToHkl=lambda a, d, g, o, c, p: (a, d, g)),
        ),
    )
    pixels = np.array([[3., 4.], [7., 9.]])
    expected = np.zeros((2, len(scan), 6))
    original = dc.crystalAnglesPoint
    for i, (x, y) in enumerate(pixels):
        for selection, ga, da in groups:
            a = mu[selection]
            gamma, delta, alpha = original(
                np.full(a.size, y), np.full(a.size, x), a, ctx.ubcalc.n, ga, da
            )
            expected[i, selection, :5] = np.array([alpha, delta, gamma, delta, gamma]).T
        expected[i, :, 5] = scan.axis
    calls = []
    batch = dc.surfaceAnglesPointFrames

    def counted(y, x, *args):
        """Record shared pixel positions in each batched geometry call."""
        calls.append((np.size(y), np.size(x)))
        return batch(y, x, *args)

    monkeypatch.setattr(dc, "surfaceAnglesPointFrames", counted)
    actual = integration.fixed_roi_geometry(ctx, pixels)
    np.testing.assert_allclose(actual, expected, atol=1e-12, rtol=1e-12)
    assert calls == [(2, 2)]


@pytest.mark.parametrize("sparse", [False, True])
def test_rocking_writer_preserves_measured_external_exit(context, sparse):
    """HKL uses crystal rays but a detector position always describes a vacuum ray."""
    ctx, scan, file = context
    ctx.ubcalc.n = 0.999995
    ctx.ubcalc.angles = SimpleNamespace(anglesToHkl=lambda a, d, g, o, c, p: (a, d, g))
    exits = np.deg2rad([.1, .2, .3, .4, .5, .6, .7])

    def rays(y, x, mu, gamma_arm, delta_arm):
        angles = np.broadcast_to(gamma_arm[:, None], (len(mu), len(x)))
        return angles, np.full_like(angles, .1)

    ctx.ubcalc.detectorCal.surfaceAnglesPointFrames = rays
    ctx = replace(ctx, getArmAngles=lambda: (exits, np.zeros_like(exits)))
    entry = _prepared_line(ctx)
    del entry["geometry"]
    # Use the full scan even for the sparse writer; compare identical samples.
    result = integration.integrate_rocking_scan(
        ctx, lines=[entry], peak_window_half_width_deg=10.0 if sparse else None,
    )
    assert result["status"] == "success", result
    group = file[result["paths"][0]]["rois"]
    assert group.attrs["gamma_angle_frame"] == "external"
    np.testing.assert_allclose(group["gamma"][0], np.rad2deg(exits))
    np.testing.assert_allclose(group["gamma_pk"], np.rad2deg([0.1]))
    assert group["l"][0, 0] == 0.0
    assert group["l"][0, 1] == pytest.approx(np.arccos(np.cos(exits[1]) / ctx.ubcalc.n))


def test_failed_final_dataset_preallocation_cleans_private_job(context, monkeypatch):
    """An allocation failure publishes nothing and leaves no dangling job."""
    ctx, scan, file = context
    create = h5py.Group.create_dataset

    def fail(group, name, *args, **kwargs):
        """Fail after some final datasets have already been created."""
        if name == "rois/croi":
            raise OSError("cannot allocate final counter")
        return create(group, name, *args, **kwargs)

    monkeypatch.setattr(h5py.Group, "create_dataset", fail)
    result = integration.integrate_rocking_scan(ctx, lines=[_prepared_line(ctx)])
    assert result["status"] == "error"
    assert "cannot allocate final counter" in result["traceback"]
    assert not result["paths"]
    assert "scan" not in file
    assert "_orgui_integration_work" not in file
    assert scan.reads == {0: 1}


def test_direct_frame_write_count_does_not_scale_with_roi_chunks(context, monkeypatch):
    """A hundred ROIs still require one HDF5 write per counter and frame block."""
    from orgui.app.database import _RockingFrameWriter

    ctx, scan, _ = context
    writer = _RockingFrameWriter(
        ctx.database, len(scan), [{"result_name": "line", "xy": np.zeros((100, 2))}],
        frame_batch=3, curve_batch=2,
    )
    original = h5py.Dataset.__setitem__
    writes = []

    def counted(dataset, key, value):
        """Count raw writes, excluding the small completion marker."""
        if "/rois/" in dataset.name:
            writes.append(dataset.name)
        return original(dataset, key, value)

    monkeypatch.setattr(h5py.Dataset, "__setitem__", counted)
    values = np.arange(2 * 7 * 100 * 4, dtype=float).reshape(2, 7, 100, 4)
    try:
        for start in (0, 3, 6):
            writer.write_frames(start, values[:, start:start + 3])
        assert len(writes) == 8 * 3
        restored = writer.read_line_curves("line", 0, 100)
        for field in range(8):
            np.testing.assert_array_equal(
                restored[field], values[field // 4, ..., field % 4]
            )
    finally:
        writer.close("cancelled")


@pytest.mark.parametrize(
    "mode,concurrent", [("ram", True), ("bounded", True), ("bounded", False)]
)
def test_windowed_rocking_reads_union_once_and_keeps_dense_coordinates(
    context, mode, concurrent
):
    from threading import Barrier

    ctx, scan, file = context
    ctx = replace(ctx, fscan=scan)
    scan.reads.clear()  # The legacy fixture constructs a separate dense setup probe.
    scan.supports_concurrent_read = concurrent
    read = scan.get_raw_img
    barrier = Barrier(2, timeout=5)

    def get_image(frame):
        if concurrent and frame in (2, 3):
            barrier.wait()
        return read(frame)

    scan.get_raw_img = get_image
    lines = [_prepared_line(ctx, 3, "left"), _prepared_line(ctx, 8, "right")]
    original_cache_limit = file.id.get_mdc_config().max_size
    result = integration.integrate_rocking_scan(
        ctx,
        lines=lines,
        peak_centers_deg=[2.5, 3.5],
        peak_window_half_width_deg=0.5,
        batch_options=integration.BatchOptions(frames=4, memory_mib=32, storage=mode),
    )
    assert result["status"] == "success", result
    assert file.id.get_mdc_config().max_size == original_cache_limit
    assert result["selected_frames"] == 3 and result["active_pairs"] == 4
    assert result["workers"] == (2 if concurrent else 1)
    assert scan.reads == Counter({2: 1, 3: 1, 4: 1})
    for path, ids, signal in zip(
        result["paths"], ([2, 3], [3, 4]), (100, 200), strict=True
    ):
        group = file[path]
        actual = group["rois/croi"][0]
        mask = np.zeros(len(scan), dtype=bool)
        mask[ids] = True
        np.testing.assert_equal(actual[mask], (signal + np.array(ids)) * 4)
        assert np.isnan(actual[~mask]).all()
        assert group["coverage/frame_start"][:].tolist() == [ids[0]]
        assert group["coverage/frame_stop"][:].tolist() == [ids[-1] + 1]


def test_windowed_empty_and_failed_read_never_publish(context):
    ctx, scan, file = context
    ctx = replace(ctx, fscan=scan)
    scan.reads.clear()
    line = _prepared_line(ctx)
    original_cache_limit = file.id.get_mdc_config().max_size

    def run(peak):
        return integration.integrate_rocking_scan(
            ctx,
            lines=[line],
            peak_centers_deg=[peak],
            peak_window_half_width_deg=0,
            batch_options=integration.BatchOptions(memory_mib=32),
        )

    assert run(100)["status"] == "no_coverage"
    assert not scan.reads

    def fail(frame):
        raise OSError("bad detector image")

    scan.get_raw_img = fail
    result = run(3)
    assert result["status"] == "error" and "bad detector image" in result["message"]
    assert result["paths"] == [] and not list(file)
    assert file.id.get_mdc_config().max_size == original_cache_limit


def test_bounded_write_overlaps_reads_and_workers_wait_to_reuse_buffer(
    context, monkeypatch
):
    from threading import Event
    from orgui.app.rocking_sparse_writer import _SparseRockingWriter

    ctx, scan, _ = context
    ctx = replace(ctx, fscan=scan)
    scan.reads.clear()
    next_batch = Event()
    read = scan.get_raw_img

    def get_image(i):
        if i == 2:
            next_batch.set()
        return read(i)

    scan.get_raw_img = get_image
    write = _SparseRockingWriter.write_packed

    def write_batch(self, ids, values):
        if ids[0] == 0:
            before = values.copy()
            assert next_batch.wait(5)
            assert 4 not in scan.reads
            np.testing.assert_equal(values, before)
        return write(self, ids, values)

    monkeypatch.setattr(_SparseRockingWriter, "write_packed", write_batch)
    result = integration.integrate_rocking_scan(
        ctx,
        lines=[_prepared_line(ctx)],
        peak_window_half_width_deg=180,
        batch_options=integration.BatchOptions(
            frames=2, memory_mib=32, storage="bounded"
        ),
    )
    assert result["status"] == "success", result
    assert scan.reads == Counter(range(len(scan)))


def test_cancel_while_first_ram_batch_is_reading(context, monkeypatch):
    from threading import Event

    ctx, scan, file = context
    ctx = replace(ctx, fscan=scan)
    scan.reads.clear()
    release = Event()
    started = Event()
    read = scan.get_raw_img

    def get_image(i):
        started.set()
        assert release.wait(5)
        return read(i)

    scan.get_raw_img = get_image
    progress = SimpleNamespace(
        update=lambda value: release.set() if started.is_set() else None,
        wasCanceled=lambda: release.is_set(),
        finish=lambda: None,
    )
    monkeypatch.setattr(logger_utils, "create_progress_logger", lambda *args: progress)
    result = integration.integrate_rocking_scan(
        ctx, lines=[_prepared_line(ctx)], peak_window_half_width_deg=180
    )
    assert result["status"] == "cancelled", result
    assert result["paths"] == [] and not list(file)
    assert 1 <= len(scan.reads) < len(scan)


@pytest.mark.parametrize("failure", ["setup", "second_line", "cleanup"])
def test_windowed_hdf5_failure_preserves_committed_paths(context, monkeypatch, failure):
    """Reopening after a transient HDF5 error exposes only committed lines."""
    from orgui.app.rocking_sparse_writer import _SparseRockingWriter

    ctx, scan, file = context
    ctx = replace(ctx, fscan=scan)
    filename = file.filename
    lines = [_prepared_line(ctx), _prepared_line(ctx, 8, "second")]
    original_set = h5py.AttributeManager.__setitem__
    original_flush = _SparseRockingWriter._flush
    injected = False

    def set_attribute(attrs, name, value):
        nonlocal injected
        if failure == "setup" and not injected and name == "memory_mib":
            injected = True
            raise OSError("injected job metadata failure")
        return original_set(attrs, name, value)

    def flush(writer):
        nonlocal injected
        if not injected and (
            (failure == "second_line" and "/scan/measurement/second" in file)
            or (failure == "cleanup" and writer.group.attrs["state"] == "complete")
        ):
            injected = True
            raise OSError("injected publication or close failure")
        return original_flush(writer)

    monkeypatch.setattr(h5py.AttributeManager, "__setitem__", set_attribute)
    monkeypatch.setattr(_SparseRockingWriter, "_flush", flush)
    result = integration.integrate_rocking_scan(
        ctx,
        lines=lines,
        peak_window_half_width_deg=4,
        batch_options=integration.BatchOptions(storage="bounded"),
    )
    assert injected and result["status"] == "error", result
    committed = {"setup": [], "second_line": ["first"], "cleanup": ["first", "second"]}
    names = committed[failure]
    assert result["paths"] == [f"/scan/measurement/{n}" for n in names]
    file.close()
    with h5py.File(filename) as saved:
        assert "_orgui_integration_work" not in saved
        if names:
            assert sorted(saved["scan/measurement"]) == names
            assert saved["scan/measurement"].attrs["default"] == names[-1]
        else:
            assert "scan" not in saved


def test_cancel_during_ram_line_write_stops_before_publication(context, monkeypatch):
    """A cancelled retained-RAM job discards the current unpublished output."""
    from orgui.app.rocking_sparse_writer import _SparseRockingWriter

    ctx, scan, file = context
    ctx = replace(ctx, fscan=scan)
    writes = []
    original = _SparseRockingWriter.write_derived

    def write(writer, name, rows, frames, values, **kwargs):
        writes.append(frames.copy())
        original(writer, name, rows, frames, values, **kwargs)

    monkeypatch.setattr(_SparseRockingWriter, "write_derived", write)
    progress = SimpleNamespace(
        update=lambda value: None, wasCanceled=lambda: bool(writes), finish=lambda: None
    )
    monkeypatch.setattr(logger_utils, "create_progress_logger", lambda *args: progress)
    result = integration.integrate_rocking_scan(
        ctx,
        lines=[_prepared_line(ctx)],
        peak_window_half_width_deg=180,
        batch_options=integration.BatchOptions(storage="ram", frames=2),
    )
    assert result["status"] == "cancelled" and result["paths"] == []
    assert len(writes) == 1
    assert not list(file)


@pytest.mark.parametrize("sparse", [False, True])
def test_missing_detector_pixels_preserve_photon_scale(context, sparse):
    """Measure the actual finite area in every frame, including all-missing ROIs."""
    ctx, scan, file = context
    read = scan.get_raw_img

    def sample(i):
        frame = read(i)
        if i == 1:
            frame.img[2, 2] = np.inf
        if i == 2:
            frame.img[2:4, 2:4] = np.nan
        return frame

    scan.get_raw_img = sample
    ctx = replace(ctx, fscan=scan)
    coverage = (
        dict(peak_centers_deg=[2.0], peak_window_half_width_deg=2.0) if sparse else {}
    )
    result = integration.integrate_rocking_scan(
        ctx, lines=[_prepared_line(ctx)], **coverage
    )
    assert result["status"] == "success", result
    rois = file[result["paths"][0] + "/rois"]
    np.testing.assert_equal(rois["croi_pix"][0, :3], [4.0, 3.0, 0.0])
    np.testing.assert_allclose(rois["croibg"][0, :3], [380.0, 384.0, np.nan])
    np.testing.assert_allclose(
        rois["croibg_errors"][0, 1], (4 / 3) * np.sqrt(303 + (0.75**2) * 20)
    )


def test_legacy_negative_monitor_preserves_positive_sigma(context):
    """Signed monitor ratios retain nonnegative counting uncertainties."""
    ctx, scan, file = context
    scan.ic2 = np.full(len(scan), -2.0)
    ctx.config_snapshot.corrections = CorrectionState(
        monitor_corrections=("ic2",),
        normalize_exposure=False,
    )
    options = ctx.scanSelector.get_integration_options()
    options["normalization"] = True
    ray = np.zeros((len(scan), 9))
    ray[:, 6:] = [3.0, 3.0, 1.0]
    other = ray.copy()
    other[:, -1] = 0.0
    ctx = replace(
        ctx,
        getROIloc=lambda: (ray, other),
        scanSelector=integration.prepared_selector(
            options,
            0,
            [0, 0, 0],
            [0, 0, 1],
            [3, 3],
            None,
        ),
    )
    result = integration.integrate_stationary_scan(ctx)
    assert result["status"] == "success", result
    counters = next(iter(file["scan/measurement"].values()))["counters"]
    assert counters["croibg_m"][0] == -190.0
    assert counters["croibg_m_errors"][0] == pytest.approx(np.sqrt(420.0) / 2)
    assert counters["croibg_m"].attrs["units"] == "counts/legacy_counter_product"


@pytest.mark.parametrize("geometry", [
    "mixed", "all_at_horizon", "tilted_specular", "missing_refracted_exit",
    "measured_subcritical_exit", "missing_crystal_point",
    "inconsistent_incidence", "mixed_incidence",
])
def test_stationary_reflected_beam_geometry(context, geometry):
    """Check the exit horizon and the absolute specular yield of a tilted surface."""
    from orgui.datautils.xrayutils.corrections.beamprofile import gaussian_profile

    ctx, scan, file = context
    scan.exposure_time = np.ones(len(scan))
    alpha = np.full(len(scan), np.deg2rad(10.0))
    gamma = np.zeros(len(scan))
    if geometry == "mixed":
        gamma[1] = -alpha[1]
        gamma[2:] = alpha[2:]
    elif geometry == "tilted_specular":
        ctx.ubcalc.phi = np.deg2rad(5.0)
        gamma[:] = np.deg2rad(20.0)
    elif geometry == "missing_refracted_exit":
        ctx.ubcalc.n = 0.999995
        ctx.ubcalc.phi = np.deg2rad(-5.0)
        gamma[:] = np.nan
    elif geometry == "measured_subcritical_exit":
        ctx.ubcalc.n = 0.99999
        alpha[:] = np.deg2rad(0.2)
    elif geometry == "missing_crystal_point":
        ctx.ubcalc.n = 0.999995
        gamma[:] = np.arccos(np.cos(alpha) / ctx.ubcalc.n)
        gamma[0] = np.nan
    elif geometry in ("inconsistent_incidence", "mixed_incidence"):
        gamma[:] = alpha
    ray = np.zeros((len(scan), 9))
    ray[:, 4] = gamma
    ray[:, 6:] = [3.0, 3.0, 1.0]
    if geometry in ("measured_subcritical_exit", "missing_crystal_point"):
        ray = np.column_stack((ray[:, :8], alpha, ray[:, 8]))
    other = ray.copy()
    other[:, -1] = 0.0
    ctx.ubcalc.detectorCal.getPolarization = lambda: (0.0, 1.0)
    ctx.config_snapshot.corrections = CorrectionState(
        total_flux_calibrated=True,
        total_incident_flux=1000.0,
        horizontal_interception="full",
    )
    if geometry in ("inconsistent_incidence", "mixed_incidence"):
        scan.measured_incidence = np.full(len(scan), 20.0)
        if geometry == "mixed_incidence":
            scan.measured_incidence[1:] = 10.0
        ctx.config_snapshot.corrections.sample_interception = {
            "version": 1, "enabled": True,
            "shape": {"kind": "rectangle", "dimensions_m": [.1, .1]},
            "reference_incidence_deg": 10., "normal_rotation_confirmed": True,
            "incidence_source": "measured_incidence", "azimuth_source": "auto",
            "horizontal": {
                "analytical": True, "shape": "Top hat", "shape_values": [100.]
            },
        }
    profile = gaussian_profile(10e-6)
    footprint = SimpleNamespace(beamProfile=lambda: profile, sampleLength=lambda: 0.1)
    options = ctx.scanSelector.get_integration_options()
    options.update(footprint=True, normalization=True, lorentz=True)
    ctx = replace(
        ctx,
        getROIloc=lambda: (ray, other),
        getMuOm=lambda: (alpha, np.zeros_like(alpha)),
        scanSelector=integration.prepared_selector(
            options, 0, [0, 0, 0], [0, 0, 1], [3, 3], footprint
        ),
    )
    if geometry == "measured_subcritical_exit":
        from orgui.app.orGUI import orGUI

        ctx.ubcalc.detectorCal.surfaceAnglesPointFrames = (
            lambda y, x, mu, ga, da: (mu[:, None], np.zeros((len(mu), 1)))
        )
        ctx.ubcalc.angles = SimpleNamespace(
            anglesToHkl=lambda a, d, g, o, c, p: (a, d, g)
        )
        selector = integration.prepared_selector(
            options, 1, [0, 0, 0], [0, 0, 1], [3, 3], footprint
        )
        window = SimpleNamespace(
            fscan=ctx.fscan, scanSelector=selector, ubcalc=ctx.ubcalc,
            getStaticROIparams=lambda xy, **kw: integration.fixed_roi_geometry(
                ctx, xy, **kw
            ),
        )
        ctx = replace(
            ctx, scanSelector=selector,
            getROIloc=lambda: orGUI.getROIloc(window, include_external_exit=True),
        )
    result = integration.integrate_stationary_scan(ctx)
    assert result["status"] == "success", result
    group = next(iter(file["scan/measurement"].values()))
    counters = group["counters"]
    assert counters["croibg_q"][0] == 0.38
    if geometry == "tilted_specular":
        # Physical incidence and exit are both 15 degrees. The entire beam
        # is intercepted, so the measured photon fraction is the flux R.
        np.testing.assert_allclose(counters["R_hkl"], counters["croibg_q"])
        np.testing.assert_allclose(
            counters["R_hkl_errors"], counters["croibg_q_errors"]
        )
    elif geometry in ("mixed_incidence", "missing_crystal_point"):
        for key in ("F2_hkl", "F2_hkl_errors", "R_hkl", "R_hkl_errors"):
            assert np.isnan(counters[key][0])
            assert np.isfinite(counters[key][1:]).all()
        np.testing.assert_allclose(counters["R_hkl"][1:], counters["croibg_q"][1:])
    elif geometry in ("all_at_horizon", "missing_refracted_exit",
                      "measured_subcritical_exit", "inconsistent_incidence"):
        expected = {"measured_subcritical_exit": "unresolved_crystal_exit",
                    "missing_refracted_exit": "unresolved_crystal_exit",
                    "inconsistent_incidence": "inconsistent_footprint_incidence"}
        assert (
            group.attrs["structure_factor_unavailable_reason"]
            == expected.get(geometry, "no_valid_stationary_points")
        )
        assert "F2_hkl" not in counters and "R_hkl" not in counters
        if geometry == "measured_subcritical_exit":
            np.testing.assert_allclose(group["sixc_angles/gamma"], 0.2)
            assert group["sixc_angles"].attrs["gamma_angle_frame"] == "external"
        elif geometry == "missing_refracted_exit":
            assert np.isnan(group["sixc_angles/gamma"][:]).all()
    else:
        for key in ("F2_hkl", "F2_hkl_errors", "R_hkl", "R_hkl_errors"):
            assert np.isnan(counters[key][:2]).all()
            assert np.isfinite(counters[key][2:]).all()


@pytest.mark.parametrize("sparse", [True, False])
@pytest.mark.parametrize("curves", [1, 2])
def test_scaled_reference_missing_strips_are_undefined(context, sparse, curves):
    """The scaled reference estimator and sigma have the same missing-data mask."""
    from orgui.app.test.test_rocking_sparse_science import _two_rows

    ctx, scan, file = context
    entry = _two_rows(ctx)
    # The second ROI retains its signal pixels; only its strips are masked.
    mask = np.zeros((12, 12), dtype=bool)
    for name in ("left", "right", "top", "bottom"):
        mask[entry["rois"][name][1][::-1]] = True
    options = ctx.scanSelector.get_integration_options()
    options["mask"] = True
    ctx = replace(
        ctx,
        fscan=scan,
        background_image=np.full((12, 12), 2.0),
        get_detector_mask=lambda shape: mask,
        scanSelector=integration.prepared_selector(
            options, 0, [0, 0, 0], [0, 0, 1], [3, 3], None
        ),
    )
    coverage = (
        dict(peak_centers_deg=[2.0, 2.0], peak_window_half_width_deg=1.0)
        if sparse
        else {}
    )
    result = integration.integrate_rocking_scan(
        ctx,
        lines=[entry],
        batch_options=integration.BatchOptions(curves=curves),
        **coverage,
    )
    assert result["status"] == "success", result
    rois = file[result["paths"][0] + "/rois"]
    assert rois["bgroi_pix"][1, 2] == 0.0
    for key in ("croibg_bgimg", "croibg_bgimg_errors"):
        assert np.isfinite(rois[key][0, 2])
        assert np.isnan(rois[key][1, 2])
