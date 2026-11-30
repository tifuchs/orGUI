import logging
import copy
from types import SimpleNamespace

import numpy as np
import pytest
from silx.gui import qt

from orgui.app.orGUI import (
    _correction_region_counters,
    _display_roi_geometry,
    _rocking_arm_snapshot,
    _warn_masked_peak_scaling,
    orGUI,
)
from orgui.app.QReflectionSelector import (
    AutoBraggOptionsDialog,
    AutoBraggStatusDialog,
    QReflectionSelector,
    _local_detector_pixel_angular_tolerance,
    _reflection_mismatch_score,
)
from orgui.app.QUBCalculator import (
    QUBCalculator,
    QUBFitDialog,
    _DeprecatedFitOption,
)
from orgui.backend.scans import SimulationScan
from orgui.datautils.xrayutils import DetectorCalibration, HKLVlieg


class FakeLinearDetector:
    def surfaceAnglesPoint(self, y, x, alpha_i):
        x = np.asarray(x, dtype=float)
        y = np.asarray(y, dtype=float)
        alpha_i = np.asarray(alpha_i, dtype=float)
        return 2.0e-4 * y + alpha_i, 1.0e-4 * x


def test_correction_counters_share_mask_across_center_and_backgrounds():
    correction = np.arange(30, dtype=float).reshape(5, 6) + 1.0
    mask = np.zeros_like(correction, dtype=bool)
    mask[1, 2] = True
    mask[3, 4] = True
    center = (slice(1, 4), slice(1, 3))
    backgrounds = [
        (slice(0, 1), slice(1, 3)),
        (slice(4, 6), slice(3, 5)),
    ]

    counters = _correction_region_counters(
        correction, mask, center, backgrounds
    )

    valid = np.where(mask, np.nan, correction)
    expected_center = valid[1:3, 1:4]
    expected_background = np.concatenate(
        [valid[1:3, 0:1].ravel(), valid[3:5, 4:6].ravel()]
    )
    np.testing.assert_allclose(
        counters,
        [
            np.nansum(expected_center),
            np.sum(np.isfinite(expected_center)),
            np.nansum(expected_background),
            np.sum(np.isfinite(expected_background)),
        ],
    )


def test_masked_peak_scaling_warning_explains_nonphysical_recovery(caplog):
    with caplog.at_level(logging.WARNING):
        _warn_masked_peak_scaling([8.0, 10.0], [10.0, 10.0], "Test ROI")

    assert "not a physical recovery of peak intensity" in caplog.text


def test_rocking_arm_snapshot_is_per_frame_and_unit_tagged():
    """A saved rocking extraction retains the arm history needed later."""
    gamma = np.deg2rad([0.0, 15.0, 30.0])
    delta = np.deg2rad([0.0, 20.0, 40.0])

    snapshot = _rocking_arm_snapshot(gamma, delta, (2, 3))

    assert snapshot["@detector_arm_unit"] == "rad"
    assert snapshot["@detector_arm_angle_frame"] == "prim"
    np.testing.assert_allclose(snapshot["gamma_arm"], [gamma, gamma])
    np.testing.assert_allclose(snapshot["delta_arm"], [delta, delta])


class FakeScan:
    axisname = "th"
    axis = np.array([0.0, 1.0, 2.0])
    omega = np.array([0.0, 1.0, 2.0])

    def __len__(self):
        return len(self.axis)


class FakeDetectorCalibration:
    def surfaceAnglesPoint(self, y, x, mu, gamma_arm=None, delta_arm=None):
        return np.array([0.5]), np.array([0.25])


class FakeBraggParent:
    fscan = SimpleNamespace(axisname="th")

    def axisToImageNo(self, axisval):
        if 0.0 <= axisval <= 2.0:
            return int(axisval)
        raise ValueError("axis outside scan")


class FakeAction:
    def __init__(self, checked=False):
        self._checked = checked

    def isChecked(self):
        return self._checked

    def setChecked(self, checked):
        self._checked = checked


class FakeLabel:
    def __init__(self):
        self.text = None
        self.style = None

    def setText(self, text):
        self.text = text

    def setStyleSheet(self, style):
        self.style = style


class FakePlotAxis:
    def __init__(self, limits):
        self.limits = limits

    def getLimits(self):
        return self.limits

    def setLimits(self, low, high):
        self.limits = (low, high)


class FakeCentralPlot:
    def __init__(self, xlimits=(0.0, 100.0), ylimits=(0.0, 100.0)):
        self.xaxis = FakePlotAxis(xlimits)
        self.yaxis = FakePlotAxis(ylimits)

    def getXAxis(self):
        return self.xaxis

    def getYAxis(self):
        return self.yaxis


def make_gui(reflections=None):
    gui = orGUI.__new__(orGUI)
    gui.fscan = FakeScan()
    gui.ubcalc = SimpleNamespace(
        detectorCal=FakeDetectorCalibration(),
        mu=0.1,
        chi=0.2,
        phi=0.3,
    )
    gui.reflectionSel = SimpleNamespace(reflections=reflections or [])
    return gui


def make_auto_intersect_gui():
    gui = orGUI.__new__(orGUI)
    gui.fscan = SimpleNamespace(axisname="th")
    gui.ubcalc = SimpleNamespace(
        detectorCal=SimpleNamespace(detector=np.zeros((100, 100))),
        viewReflectionAutoAct=FakeAction(True),
        set_resolved_view_reflection_intersect=lambda intersect: None,
    )
    gui.scanSelector = SimpleNamespace(
        roiTrackingAutoAct=FakeAction(True),
        set_resolved_roi_tracking_intersect=lambda intersect: None,
    )
    gui.centralPlot = FakeCentralPlot()
    gui._last_reflection_intersect = None
    gui.axisToImageNo = lambda axisval: int(round(axisval))
    gui.changed_images = []
    gui.centered_xy = []
    gui._onChangeImage = lambda imageno: gui.changed_images.append(imageno)
    gui._onCenterGraph = lambda xy: gui.centered_xy.append(tuple(xy))
    return gui


def reflection_dict(xy_1, xy_2):
    angles = np.zeros(6)
    return {
        "angles_1": angles.copy(),
        "angles_2": angles.copy(),
        "xy_1": np.array(xy_1, dtype=float),
        "xy_2": np.array(xy_2, dtype=float),
    }


def test_auto_bragg_options_show_shared_controls_and_contextual_advanced_fields():
    """Basic controls apply until matching and retry overrides are entered."""
    app = qt.QApplication.instance() or qt.QApplication([])
    selector = qt.QWidget()
    selector.orparent = SimpleNamespace(fscan=SimpleNamespace(axisname="mu"))
    dialog = AutoBraggOptionsDialog(selector)
    dialog.show()
    assert dialog.advancedTabs.isHidden()
    assert "mu" in dialog.rockingLabel.text()
    options = dialog.get_options()
    assert options["hkl_candidate_mode"] == "detector_position"
    assert options["exclude_horizon"] == "none"
    assert options["qnorm_tolerance"] == pytest.approx(0.05)
    assert options["confirmation_angle_tolerances_deg"] == pytest.approx((.1, .1, .3))
    assert options["assignment_angle_tolerances_deg"] == pytest.approx((.4, .4, .3))
    assert options["adaptive_confirmation_angle_tolerances_deg"] == pytest.approx(
        (.3, .3, .9)
    )
    assert options["additional_q_tolerance"] == pytest.approx(.25)
    assert options["adaptive_after_candidates"] == 5
    assert "roi_size" not in options and "fine_roi_size" not in options
    fields = (dialog.roiVSize, dialog.roiHSize,
              dialog.fineRoiVSize, dialog.fineRoiHSize)
    assert not any(field.isEnabled() for field in fields)
    dialog.manualRoiGroup.setChecked(True)
    assert all(field.isEnabled() for field in fields)
    assert [field.value() for field in fields] == [80, 80, 40, 40]
    for field, value in zip(fields, (70, 90, 24, 36)):
        field.setValue(value)
    expected = dict(options, roi_size=(70, 90), fine_roi_size=(24, 36))
    assert dialog.get_options() == expected
    dialog.manualRoiGroup.setChecked(False)
    assert dialog.get_options() == options
    for index, excluded in enumerate(("below", "above"), start=1):
        dialog.sampleHorizon.setCurrentIndex(index)
        assert dialog.get_options()["exclude_horizon"] == excluded

    dialog.advancedButton.click()
    assert dialog.advancedTabs.isVisible()
    assert dialog.assignmentReflections.isVisible()
    assert dialog.maxSeedHypotheses.isHidden()
    assert not options["intensity_ratio_check"]
    assert options["peak_alpha"] == pytest.approx(.01)
    assert "peak_half_width" not in options
    dialog.intensityRatioCheck.setChecked(True)
    dialog.peakAlphaPercent.setValue(.25)
    assert dialog.get_options()["peak_alpha"] == pytest.approx(.0025)
    dialog.hklMode.setCurrentIndex(1)
    assert dialog.assignmentReflections.isHidden()
    assert dialog.maxSeedHypotheses.isVisible()
    assert dialog.adaptiveScaleDetectorFilter.isHidden()

    dialog.detectorTolerance.setValue(.2)
    dialog.deltaTolerance.setValue(.12)
    dialog.retryMultiplier.setValue(2.)
    dialog.retryAssignmentGamma.setValue(.72)
    dialog.retryRocking.setValue(.4)
    dialog.adaptiveQnormTolerance.setValue(.5)
    dialog.advancedButton.click()
    options = dialog.get_options()
    assert options["confirmation_angle_tolerances_deg"] == pytest.approx((.12, .2, .3))
    assert options["adaptive_confirmation_angle_tolerances_deg"] == pytest.approx(
        (.24, .4, .4)
    )
    assert options["adaptive_assignment_angle_tolerances_deg"] == pytest.approx(
        (.96, .72, .4)
    )
    assert options["additional_q_tolerance"] == pytest.approx(.25)
    dialog.qnormTolerance.setValue(.6)
    assert dialog.get_options()["adaptive_qnorm_tolerance"] == pytest.approx(.6)
    dialog.close()
    app.processEvents()


def test_auto_bragg_add_calculated_error_initializes_status(monkeypatch):
    app = qt.QApplication.instance() or qt.QApplication([])

    class FakeParent:
        autoBraggOptionsDialog = None

        class orparent:
            @staticmethod
            def autoAddCalculatedBraggReflections(*args, **kwargs):
                raise ValueError("No scan loaded")

    warnings = []
    monkeypatch.setattr(
        "orgui.app.QReflectionSelector.qutils.warning_detailed_message",
        lambda *args: warnings.append(args),
    )

    dialog = AutoBraggStatusDialog()
    dialog.refl_selector = FakeParent()
    dialog._onAddCalculated()

    assert dialog.stats["rejected"] == 1
    assert "No scan loaded" in dialog.logText.toPlainText()
    assert warnings
    app.processEvents()
    dialog.close()


def test_image_number_converters_reject_stale_indices():
    gui = make_gui()

    assert gui.imageNoToAxis(1) == pytest.approx(1.0)
    assert gui.imageNoToOmega(1) == pytest.approx(np.deg2rad(1.0))

    with pytest.raises(IndexError):
        gui.imageNoToAxis(3)
    with pytest.raises(IndexError):
        gui.imageNoToOmega(3)
    with pytest.raises(IndexError):
        gui.getMuOm(3)


@pytest.mark.parametrize(
    "omega", [-12.5, np.float64(-12.5), np.array(-12.5), np.array([-12.5])]
)
def test_image_number_to_omega_accepts_fixed_motor_values(omega):
    """A fixed omega in degrees applies to every valid image in a scan."""
    gui = make_gui()
    gui.fscan.omega = omega

    for imageno in range(len(gui.fscan)):
        assert gui.imageNoToOmega(imageno) == pytest.approx(np.deg2rad(-12.5))
    for imageno in [-1, len(gui.fscan)]:
        with pytest.raises(IndexError):
            gui.imageNoToOmega(imageno)


def test_get_reflections_accepts_scalar_omega_from_mu_scan():
    """UB reference rows retain fixed omega while the incidence motor scans."""
    reflections = [
        SimpleNamespace(hkl=np.array(hkl), xy=np.array([10.0, 20.0]), imageno=i)
        for i, hkl in enumerate([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    ]
    gui = make_gui(reflections)
    gui.fscan = SimulationScan((2, 2), 0.1, 0.3, 3, axis="mu", fixed=12.5)

    hkls, angles = gui.getReflections()

    np.testing.assert_array_equal(hkls, [refl.hkl for refl in reflections])
    assert angles.shape == (2, 6)
    np.testing.assert_allclose(angles[:, 0], np.deg2rad([0.1, 0.2]))
    np.testing.assert_allclose(angles[:, 3], np.deg2rad(-12.5))


def test_get_reflections_skips_stale_image_numbers(caplog):
    reflections = [
        SimpleNamespace(
            hkl=np.array([1.0, 0.0, 0.0]),
            xy=np.array([10.0, 20.0]),
            imageno=1,
        ),
        SimpleNamespace(
            hkl=np.array([0.0, 1.0, 0.0]),
            xy=np.array([30.0, 40.0]),
            imageno=5,
        ),
    ]
    gui = make_gui(reflections)

    with caplog.at_level(logging.WARNING, logger="orgui.app.orGUI"):
        hkls, angles = gui.getReflections()

    assert hkls.tolist() == [[1.0, 0.0, 0.0]]
    assert angles.shape == (1, 6)
    assert angles[0, 3] == pytest.approx(gui.getMuOm(1)[1])
    assert "Skipping stale reflection" in caplog.text


def test_change_image_skips_stale_image_numbers(caplog):
    gui = make_gui()
    gui.scanSelector = SimpleNamespace(
        slider=SimpleNamespace(
            setValue=lambda imageno: pytest.fail("stale image should not be selected"),
            value=lambda: pytest.fail("stale image should not be plotted"),
        )
    )
    gui.plotImage = lambda imageno: pytest.fail("stale image should not be plotted")

    with caplog.at_level(logging.WARNING, logger="orgui.app.orGUI"):
        gui._onChangeImage(4)

    assert "Skipping request to display stale image number" in caplog.text


def test_auto_view_reflection_uses_only_selectable_intersect():
    gui = make_auto_intersect_gui()
    refldict = reflection_dict((-1.0, 20.0), (40.0, 50.0))

    orGUI.onViewCalculatedReflection(gui, refldict, 0)

    assert gui._last_reflection_intersect == 2
    assert gui.changed_images == [0]
    assert gui.centered_xy == [(40.0, 50.0)]


def test_auto_view_reflection_uses_previous_when_both_selectable():
    gui = make_auto_intersect_gui()
    gui._last_reflection_intersect = 2
    refldict = reflection_dict((10.0, 20.0), (40.0, 50.0))

    orGUI.onViewCalculatedReflection(gui, refldict, 0)

    assert gui._last_reflection_intersect == 2
    assert gui.centered_xy == [(40.0, 50.0)]


def test_auto_view_reflection_uses_nearest_center_without_previous():
    gui = make_auto_intersect_gui()
    refldict = reflection_dict((49.0, 50.0), (90.0, 90.0))

    orGUI.onViewCalculatedReflection(gui, refldict, 0)

    assert gui._last_reflection_intersect == 1
    assert gui.centered_xy == [(49.0, 50.0)]


def test_auto_roi_tracking_uses_previous_when_both_visible():
    gui = make_auto_intersect_gui()
    gui._last_reflection_intersect = 1
    gui.scanSelector.scanstab = SimpleNamespace(currentIndex=lambda: 0)
    gui.scanSelector.roiTrackingAct = FakeAction(True)
    gui.scanSelector.roiTrackingS1Act = FakeAction(False)
    gui.scanSelector.roiTrackingS2Act = FakeAction(False)
    gui.imageno = 0
    gui.getROIloc = lambda image_no: (
        np.array([[0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 12.0, 15.0, True]]),
        np.array([[0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 80.0, 85.0, True]]),
    )

    orGUI._centerTrackedROI(gui, 0)

    assert gui._last_reflection_intersect == 1
    assert gui.centered_xy == [(12.0, 15.0)]


def test_view_reflection_intersect_returns_auto_mode():
    calculator = QUBCalculator.__new__(QUBCalculator)
    calculator.viewReflectionAutoAct = FakeAction(True)
    calculator.viewReflectionS1Act = FakeAction(False)
    calculator.viewReflectionS2Act = FakeAction(False)

    assert QUBCalculator.viewReflectionIntersect(calculator) == 0


def test_view_reflection_unresolved_auto_label_shows_sx():
    calculator = QUBCalculator.__new__(QUBCalculator)
    calculator.viewReflectionLabel = FakeLabel()

    QUBCalculator._set_view_reflection_label(calculator, None)

    assert calculator.viewReflectionLabel.text == "SX"
    assert "#555555" in calculator.viewReflectionLabel.style


def test_bragg_reflection_list_skips_stale_image_numbers(caplog):
    selector = QReflectionSelector.__new__(QReflectionSelector)
    selector.showBraggReflections = False
    selector.reflBragg = []
    selector.plot = SimpleNamespace(removeMarker=lambda identifier: None)
    selector.orparent = FakeBraggParent()

    hkls = np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    yx = np.array([[20.0, 10.0], [40.0, 30.0]])
    angles = np.zeros((2, 6))
    angles[0, 2] = -0.1
    angles[0, 3] = np.deg2rad(-1.0)
    angles[1, 3] = np.deg2rad(-5.0)

    with caplog.at_level(logging.WARNING, logger="orgui.app.QReflectionSelector"):
        selector.setBraggReflections(hkls, yx, angles)

    assert len(selector.reflBragg) == 1
    assert selector.reflBragg[0].hkl.tolist() == [1.0, 0.0, 0.0]
    assert selector.reflBragg[0].imageno == 1
    assert selector.reflBragg[0].predicted_gamma == -0.1
    assert "Skipping Bragg reflection" in caplog.text


def test_reflection_mismatch_tolerates_table_update_in_progress():
    class FakeModel:
        def __init__(self, shape):
            self.data = np.empty(shape)
            self.colors = None

        def getData(self):
            return self.data

        def setArrayColors(self, bgcolors=None, fgcolors=None):
            self.colors = bgcolors

    class FakeViewport:
        def update(self):
            pass

    def fake_editor(shape):
        return SimpleNamespace(
            model=FakeModel(shape),
            view=SimpleNamespace(viewport=lambda: FakeViewport()),
        )

    selector = QReflectionSelector.__new__(QReflectionSelector)
    selector.orparent = None
    selector.reflections = [
        SimpleNamespace(xy=np.array([10.0, 20.0]), imageno=0),
        SimpleNamespace(xy=np.array([30.0, 40.0]), imageno=1),
    ]
    selector.refleditor = fake_editor((2, 6))
    selector.refleditor_angles = fake_editor((0, 9))
    selector.ubcalc = SimpleNamespace(
        detectorCal=FakeLinearDetector(),
        mu=0.0,
        ubCal=SimpleNamespace(getK=lambda: 35.0),
    )
    selector.pixelMismatchLimit = SimpleNamespace(value=lambda: 1.0)
    label = SimpleNamespace(text=None)
    selector.mismatchLabel = SimpleNamespace(
        setText=lambda text: setattr(label, "text", text)
    )
    mismatch = {
        "angle_mismatch": np.array([0.01, 0.02]),
        "norm_mismatch": np.array([0.1, 0.2]),
        "relative_norm_mismatch": np.array([0.03, 0.04]),
    }

    selector.setReflectionMismatch(mismatch)

    assert selector.refleditor.model.colors.shape == (2, 6, 3)
    assert selector.refleditor.model.colors[0, 0].tolist() == [205, 245, 205]
    assert selector.refleditor.model.colors[1, 0].tolist() == [255, 190, 190]
    assert selector.refleditor_angles.model.colors is None
    assert label.text.startswith("Mismatch:")


def test_reflection_mismatch_colors_pixel_resolved_rows_blue():
    class FakeModel:
        def __init__(self):
            self.data = np.empty((2, 6))
            self.colors = None

        def getData(self):
            return self.data

        def setArrayColors(self, bgcolors=None, fgcolors=None):
            self.colors = bgcolors

    class FakeViewport:
        def update(self):
            pass

    selector = QReflectionSelector.__new__(QReflectionSelector)
    selector.orparent = None
    selector.reflections = [
        SimpleNamespace(xy=np.array([10.0, 20.0]), imageno=0),
        SimpleNamespace(xy=np.array([30.0, 40.0]), imageno=1),
    ]
    selector.refleditor = SimpleNamespace(
        model=FakeModel(),
        view=SimpleNamespace(viewport=lambda: FakeViewport()),
    )
    selector.refleditor_angles = SimpleNamespace(
        model=SimpleNamespace(
            getData=lambda: np.empty((0, 9)),
            setArrayColors=lambda bgcolors=None, fgcolors=None: None,
        ),
        view=SimpleNamespace(viewport=lambda: FakeViewport()),
    )
    selector.ubcalc = SimpleNamespace(
        detectorCal=FakeLinearDetector(),
        mu=0.0,
        ubCal=SimpleNamespace(getK=lambda: 35.0),
    )
    selector.pixelMismatchLimit = SimpleNamespace(value=lambda: 1.0)
    selector.mismatchLabel = SimpleNamespace(setText=lambda text: None)
    mismatch = {
        "angle_mismatch": np.array([5e-5, 0.02]),
        "norm_mismatch": np.array([0.001, 0.2]),
        "relative_norm_mismatch": np.array([0.0, 1.0]),
    }

    selector.setReflectionMismatch(mismatch)

    assert selector.refleditor.model.colors[0, 0].tolist() == [185, 220, 255]
    assert selector.refleditor.model.colors[1, 0].tolist() == [255, 190, 190]


def test_local_detector_pixel_tolerance_uses_position_gradient():
    xy = np.array([[10.0, 20.0], [30.0, 40.0]])
    alpha_i = np.array([0.0, 0.01])

    tolerance = _local_detector_pixel_angular_tolerance(
        FakeLinearDetector(), xy, alpha_i
    )

    assert tolerance == pytest.approx([1.0e-4, 1.0e-4])


def test_local_detector_pixel_tolerance_uses_finer_axis_for_rectangular_pixels():
    xy = np.array([[10.0, 20.0]])
    alpha_i = np.array([0.0])

    tolerance = _local_detector_pixel_angular_tolerance(
        FakeLinearDetector(), xy, alpha_i
    )

    assert tolerance[0] == pytest.approx(1.0e-4)
    assert tolerance[0] < 2.0e-4


def test_reflection_mismatch_does_not_blue_rectangular_pixel_coarse_axis_only():
    class FakeModel:
        def __init__(self):
            self.data = np.empty((2, 6))
            self.colors = None

        def getData(self):
            return self.data

        def setArrayColors(self, bgcolors=None, fgcolors=None):
            self.colors = bgcolors

    class FakeViewport:
        def update(self):
            pass

    selector = QReflectionSelector.__new__(QReflectionSelector)
    selector.orparent = None
    selector.reflections = [
        SimpleNamespace(xy=np.array([10.0, 20.0]), imageno=0),
        SimpleNamespace(xy=np.array([30.0, 40.0]), imageno=1),
    ]
    selector.refleditor = SimpleNamespace(
        model=FakeModel(),
        view=SimpleNamespace(viewport=lambda: FakeViewport()),
    )
    selector.refleditor_angles = SimpleNamespace(
        model=SimpleNamespace(
            getData=lambda: np.empty((0, 9)),
            setArrayColors=lambda bgcolors=None, fgcolors=None: None,
        ),
        view=SimpleNamespace(viewport=lambda: FakeViewport()),
    )
    selector.ubcalc = SimpleNamespace(
        detectorCal=FakeLinearDetector(),
        mu=0.0,
        ubCal=SimpleNamespace(getK=lambda: 35.0),
    )
    selector.pixelMismatchLimit = SimpleNamespace(value=lambda: 1.0)
    selector.mismatchLabel = SimpleNamespace(setText=lambda text: None)
    mismatch = {
        "angle_mismatch": np.array([1.5e-4, 5.0e-5]),
        "norm_mismatch": np.array([35.0 * 1.5e-4, 35.0 * 5.0e-5]),
        "relative_norm_mismatch": np.array([1.0, 0.0]),
    }

    selector.setReflectionMismatch(mismatch)

    assert selector.refleditor.model.colors[0, 0].tolist() == [255, 190, 190]
    assert selector.refleditor.model.colors[1, 0].tolist() == [185, 220, 255]


def test_reflection_mismatch_score_uses_pixel_absolute_thresholds():
    mismatch = {
        "angle_mismatch": np.array([0.5, 1.0, 3.0]) * 0.001,
        "norm_mismatch": np.array([0.25, 2.0, 1.0]) * 0.01,
    }

    score = _reflection_mismatch_score(
        mismatch, angular_tolerance=0.001, norm_tolerance=0.01
    )

    assert score == pytest.approx([0.5, 2.0, 3.0])


def test_set_reflections_synchronizes_both_tables():
    selector = QReflectionSelector.__new__(QReflectionSelector)
    selector.reflections = []
    selector.activeReflection = None
    selector.nextNo = 0
    selector._showReferenceReflections = False
    selector.plot = SimpleNamespace(removeMarker=lambda identifier: None)
    update_calls = []
    selector.updateEditor = lambda: update_calls.append(True)
    reflections = [
        SimpleNamespace(identifier="old-0"),
        SimpleNamespace(identifier="old-1"),
    ]

    selector.setReflections(reflections)

    assert update_calls == [True]
    assert [refl.identifier for refl in selector.reflections] == [
        "ref_0",
        "ref_1",
    ]


def test_add_reflection_refreshes_mismatch_through_editor_update():
    selector = QReflectionSelector.__new__(QReflectionSelector)
    selector.reflections = []
    selector.nextNo = 0
    selector._showReferenceReflections = False
    refresh_calls = []
    selector.updateEditor = lambda: refresh_calls.append(True)
    selector.setReflectionActive = lambda identifier: None

    selector.addReflection(
        {"x": 10.0, "y": 20.0},
        imageno=3,
        hkl=np.array([1.0, 0.0, 0.0]),
    )

    assert refresh_calls == [True]
    assert len(selector.reflections) == 1


def test_u_change_refreshes_mismatch():
    calls = []
    calculator = SimpleNamespace(
        ubCal=SimpleNamespace(setU=lambda value: calls.append(("setU", value))),
        updateReflectionMismatch=lambda: calls.append(("refresh", None)),
        sigReplotRequest=SimpleNamespace(
            emit=lambda value: calls.append(("replot", value))
        ),
    )
    u_matrix = np.eye(3)

    QUBCalculator._onUchanged(calculator, u_matrix)

    assert calls[0][0] == "setU"
    assert np.array_equal(calls[0][1], u_matrix)
    assert calls[1:] == [("refresh", None), ("replot", True)]


def test_lattice_change_refreshes_mismatch():
    calls = []
    lattice = object()
    calculator = SimpleNamespace(
        ubCal=SimpleNamespace(
            setLattice=lambda value: calls.append(("setLattice", value))
        ),
        updateReflectionMismatch=lambda: calls.append(("refresh", None)),
        sigReplotRequest=SimpleNamespace(
            emit=lambda value: calls.append(("replot", value))
        ),
    )

    QUBCalculator._onCrystalParamsChanged(calculator, lattice, 0.999)

    assert calculator.crystal is lattice
    assert calculator.n == 0.999
    assert calls == [
        ("setLattice", lattice),
        ("refresh", None),
        ("replot", True),
    ]


def test_setting_reflection_handler_refreshes_mismatch():
    calls = []
    calculator = SimpleNamespace(
        updateReflectionMismatch=lambda: calls.append("refresh")
    )

    def reflection_handler():
        return np.empty((0, 3)), np.empty((0, 6))

    QUBCalculator.setReflectionHandler(calculator, reflection_handler)

    assert calculator.reflections is reflection_handler
    assert calls == ["refresh"]


def test_experiment_fit_recovers_detector_distance():
    lattice = HKLVlieg.Lattice([3.9, 4.1, 5.2], [90.0, 90.0, 90.0])
    detector = DetectorCalibration.Detector2D_SXRD()
    detector.setFit2D(1000.0, 500.0, 600.0, pixelX=100.0, pixelY=100.0)
    detector.wavelength = 12.39842 / 70.0 * 1e-10
    xy = np.array([[300.0, 400.0], [700.0, 450.0], [350.0, 800.0], [800.0, 900.0]])
    expected_u = HKLVlieg.Rotation.from_euler("xyz", [0.1, -0.2, 0.3]).as_matrix()
    wavevector = 2 * np.pi / (detector.wavelength * 1e10)
    angles = []
    q_phi = []
    for index, (x, y) in enumerate(xy):
        gamma, delta = detector.surfaceAnglesPoint(np.array([y]), np.array([x]), 0.01)
        position = np.array(
            [0.01, delta[0], gamma[0], -0.3 + 0.15 * index, 0.02, -0.04]
        )
        angles.append(position)
        q_phi.append(HKLVlieg.calculate_q_phi(position, wavevector))
    angles = np.asarray(angles)
    q_phi = np.asarray(q_phi)
    hkls = np.linalg.solve(expected_u @ lattice.B_mat, q_phi.T).T

    starting_detector = copy.deepcopy(detector)
    starting_detector.dist = 0.85
    starting_detector.reset()
    reset_calls = []
    original_reset = starting_detector.reset

    def counted_reset():
        reset_calls.append(True)
        original_reset()

    starting_detector.reset = counted_reset
    ub_calculator = HKLVlieg.UBCalculator(lattice, 70.0)
    ub_calculator.setU(np.eye(3))
    calculator = SimpleNamespace(
        mainGui=SimpleNamespace(
            getReflectionFitData=lambda include_arm_angles=False: (
                (hkls, angles, xy, np.zeros((len(hkls), 2)))
                if include_arm_angles else (hkls, angles, xy)
            ),
            reflectionSel=SimpleNamespace(updateEditor=lambda: None),
        ),
        detectorCal=starting_detector,
        crystal=lattice,
        ubCal=ub_calculator,
        n=1.0,
        mu=0.01,
        chi=0.02,
        phi=-0.04,
        crystalparams=SimpleNamespace(setValues=lambda *args: None),
        machineParams=SimpleNamespace(setValues=lambda *args: None),
        uedit=SimpleNamespace(setU=lambda *args: None),
        updateReflectionMismatch=lambda: None,
        sigReplotRequest=SimpleNamespace(emit=lambda *args: None),
    )

    rms = QUBCalculator.fitExperiment(calculator, {"dist"})

    assert calculator.detectorCal.dist == pytest.approx(1.0)
    assert calculator.ubCal.getU() == pytest.approx(expected_u)
    assert rms < 1e-10
    assert reset_calls == [True]


def test_deprecated_lattice_fit_option_redirects_to_dialog():
    modes = []
    dialog = SimpleNamespace(
        setLegacyLatticeMode=lambda mode: modes.append(mode),
        legacyLatticeMode=lambda: modes[-1] if modes else "none",
    )
    calculator = SimpleNamespace(fitDialog=dialog)
    option = _DeprecatedFitOption(calculator, "scale", "latscale")

    with pytest.warns(DeprecationWarning):
        option.setChecked(True)
    with pytest.warns(DeprecationWarning):
        assert option.isChecked()

    assert modes == ["scale"]


def test_legacy_scale_mode_routes_calc_u_to_new_fit_api():
    fit_calls = []
    calculator = SimpleNamespace(
        reflections=lambda: (
            np.ones((4, 3)),
            np.ones((4, 6)),
        ),
        ubCal=SimpleNamespace(
            calculateUFromReflections=lambda hkls, angles: None,
            getU=lambda: np.eye(3),
        ),
        uedit=SimpleNamespace(setU=lambda value: None),
        updateReflectionMismatch=lambda: None,
        sigReplotRequest=SimpleNamespace(emit=lambda value: None),
        fitDialog=SimpleNamespace(legacyLatticeMode=lambda: "scale"),
        fitExperiment=lambda parameters: fit_calls.append(parameters),
    )

    QUBCalculator._onCalcU(calculator)

    assert fit_calls == [{"lattice_scale"}]


def test_lattice_only_fit_does_not_copy_trial_detector(monkeypatch):
    true_lattice = HKLVlieg.Lattice([3.9, 4.1, 5.2], [90.0, 90.0, 90.0])
    starting_lattice = HKLVlieg.Lattice(true_lattice.a * 1.2, [90.0, 90.0, 90.0])
    expected_u = HKLVlieg.Rotation.from_euler("xyz", [0.1, -0.2, 0.3]).as_matrix()
    angles = np.deg2rad(
        [
            [0.2, 4.0, 2.0, 10.0, 1.0, -3.0],
            [0.2, 7.0, -1.0, 15.0, 1.0, -3.0],
            [0.2, 3.0, 5.0, 25.0, 1.0, -3.0],
            [0.2, -2.0, 6.0, 35.0, 1.0, -3.0],
        ]
    )
    energy = 70.0
    wavevector = 2 * np.pi / (12.39842 / energy)
    q_phi = np.array(
        [HKLVlieg.calculate_q_phi(position, wavevector) for position in angles]
    )
    hkls = np.linalg.solve(expected_u @ true_lattice.B_mat, q_phi.T).T

    detector = SimpleNamespace(
        dist=1.0,
        poni1=0.0,
        poni2=0.0,
        rot1=0.0,
        rot2=0.0,
        rot3=0.0,
        energy=energy,
        reset=lambda: None,
    )
    ub_calculator = HKLVlieg.UBCalculator(starting_lattice, energy)
    ub_calculator.setU(np.eye(3))
    calculator = SimpleNamespace(
        mainGui=SimpleNamespace(
            getReflectionFitData=lambda include_arm_angles=False: (
                (hkls, angles, np.zeros((len(hkls), 2)), np.zeros((len(hkls), 2)))
                if include_arm_angles
                else (hkls, angles, np.zeros((len(hkls), 2)))
            ),
            reflectionSel=SimpleNamespace(updateEditor=lambda: None),
        ),
        detectorCal=detector,
        crystal=starting_lattice,
        ubCal=ub_calculator,
        n=1.0,
        mu=0.01,
        chi=0.0,
        phi=0.0,
        crystalparams=SimpleNamespace(setValues=lambda *args: None),
        machineParams=SimpleNamespace(setValues=lambda *args: None),
        uedit=SimpleNamespace(setU=lambda *args: None),
        sigReplotRequest=SimpleNamespace(emit=lambda *args: None),
    )
    monkeypatch.setattr(
        "orgui.app.QUBCalculator.copy.deepcopy",
        lambda value: pytest.fail("lattice-only fit copied detector geometry"),
    )

    QUBCalculator.fitExperiment(calculator, {"lattice_scale"})

    assert starting_lattice.a == pytest.approx(true_lattice.a)


def test_export_detector_poni_uses_current_detector_geometry():
    calls = []
    detector = SimpleNamespace(save=lambda filename: calls.append(filename))
    calculator = SimpleNamespace(detectorCal=detector)

    QUBCalculator.exportDetectorPoni(calculator, "refined.poni")

    assert calls == ["refined.poni"]


def test_fit_dialog_updates_mean_discrepancies():
    class FakeLabel:
        def __init__(self):
            self.text = None

        def setText(self, text):
            self.text = text

    dialog = SimpleNamespace(
        calculator=SimpleNamespace(
            getReflectionMismatch=lambda: {
                "angle_mismatch": np.deg2rad([1.0, 3.0]),
                "norm_mismatch": np.array([0.1, 0.3]),
            }
        ),
        meanQLabel=FakeLabel(),
        meanAngleLabel=FakeLabel(),
    )

    QUBFitDialog.updateDiscrepancy(dialog)

    assert dialog.meanQLabel.text == ("Mean Q discrepancy: 0.2 Angstrom^-1")
    assert dialog.meanAngleLabel.text == ("Mean angle discrepancy: 2 deg")


def test_fit_dialog_reset_restores_opening_state():
    calls = []
    state = {"marker": "opening"}
    dialog = SimpleNamespace(
        _savedState=state,
        _restoreState=lambda value: calls.append(("restore", value)),
        setCurrentValues=lambda: calls.append(("values", None)),
        updateDiscrepancy=lambda: calls.append(("discrepancy", None)),
        rmsLabel=SimpleNamespace(setText=lambda text: calls.append(("rms", text))),
    )

    QUBFitDialog.resetParameters(dialog)

    assert calls == [
        ("restore", state),
        ("values", None),
        ("discrepancy", None),
        ("rms", "RMS relative Q discrepancy: unavailable"),
    ]


@pytest.mark.parametrize(
    ("center", "top", "bottom", "expected_top", "expected_bottom"),
    [
        (
            (slice(2, 8), slice(0, 4)),
            (slice(2, 8), slice(0, 0)),
            (slice(2, 8), slice(4, 7)),
            3,
            0,
        ),
        (
            (slice(2, 8), slice(6, 10)),
            (slice(2, 8), slice(3, 6)),
            (slice(2, 8), slice(10, 10)),
            0,
            3,
        ),
    ],
)
def test_display_roi_geometry_maps_clipped_detector_rows_to_plot_sides(
    center, top, bottom, expected_top, expected_bottom
):
    left = (slice(0, 2), center[1])
    right = (slice(8, 10), center[1])

    geometry = _display_roi_geometry(center, left, right, top, bottom)

    assert geometry == (
        (center[0].start, center[1].start),
        (6, 4),
        2,
        2,
        expected_top,
        expected_bottom,
    )


class FakeArmPolarizationDetector:
    """A detector whose polarization falls off with the arm angle.

    Lets the per-frame arm factor be written in closed form, independently of
    the real z-axis expression, so a failure points at the plumbing rather
    than at the physics.
    """

    def polarizationAtPoints(
        self, row, column, alpha_i, gamma_arm=None, delta_arm=None
    ):
        arm = 0.0 if gamma_arm is None else float(gamma_arm)
        return np.full(np.shape(row), 1.0 - 0.5 * arm**2, dtype=float)

    def polarizationAtPointsFrames(self, row, column, alpha_i, gamma_arm, delta_arm):
        """The batched counterpart, same closed form, one arm per frame."""
        gamma_arm = np.asarray(gamma_arm, dtype=float)
        factor = 1.0 - 0.5 * gamma_arm**2
        return np.broadcast_to(
            factor.reshape(factor.shape + (1,) * np.ndim(row)),
            factor.shape + np.shape(row),
        ).astype(float)


def test_the_polarization_arm_factor_follows_a_moving_arm():
    """Finding F5: the factor is per frame and one at the calibrated position.

    ``_polarizationArmFactor`` reads the arm from ``getArmAngles``, sharing
    that convention with every other arm consumer in the application, and
    returns what an intensity corrected at the calibrated position has to be
    multiplied by.
    """
    arms = np.array([0.0, 0.1, 0.2])
    stub = SimpleNamespace(getArmAngles=lambda: (arms, np.zeros_like(arms)))

    got = orGUI._polarizationArmFactor(
        stub, FakeArmPolarizationDetector(), 300.0, 240.0, 20.0, 20.0, 0.01
    )

    np.testing.assert_allclose(got, 1.0 / (1.0 - 0.5 * arms**2), rtol=1e-12)
    assert got[0] == 1.0, "no arm rotation must leave the intensity alone"


def test_the_polarization_arm_factor_broadcasts_a_constant_arm():
    """The constant-arm shortcut must agree with the per-frame path.

    A fixed arm is evaluated once and broadcast to keep the cost off the
    common path, so the two branches have to give the same number.
    """
    constant = np.full(4, 0.2)
    varying = np.array([0.2, 0.2, 0.2, 0.2000001])
    detector = FakeArmPolarizationDetector()

    fast = orGUI._polarizationArmFactor(
        SimpleNamespace(getArmAngles=lambda: (constant, np.zeros(4))),
        detector, 300.0, 240.0, 20.0, 20.0, 0.01,
    )
    looped = orGUI._polarizationArmFactor(
        SimpleNamespace(getArmAngles=lambda: (varying, np.zeros(4))),
        detector, 300.0, 240.0, 20.0, 20.0, 0.01,
    )

    assert fast.shape == (4,)
    np.testing.assert_allclose(fast, 1.0 / (1.0 - 0.5 * 0.2**2), rtol=1e-12)
    np.testing.assert_allclose(looped[:3], fast[:3], rtol=1e-12)


@pytest.mark.parametrize("sample_limit, expected_batches", [
    (4096, [14, 14, 14, 8]), (16384, [50]),
])
def test_the_polarization_arm_factor_batches_a_varying_arm_on_one_region(
    monkeypatch, sample_limit, expected_batches
):
    """One fixed 17-by-17 sampling grid is shared across bounded frame batches."""
    from orgui.datautils.xrayutils.corrections import detector

    monkeypatch.setattr(detector, "_ROCKING_SAMPLE_LIMIT", sample_limit)
    calls = SimpleNamespace(points=0, frames=[])

    class CountingDetector(FakeArmPolarizationDetector):
        def polarizationAtPoints(self, *args, **kwargs):
            calls.points += 1
            return super().polarizationAtPoints(*args, **kwargs)

        def polarizationAtPointsFrames(
            self, row, column, alpha_i, gamma_arm, delta_arm
        ):
            calls.frames.append(len(gamma_arm))
            return super().polarizationAtPointsFrames(
                row, column, alpha_i, gamma_arm, delta_arm
            )

    arms = np.linspace(0.0, 0.3, 50)
    stub = SimpleNamespace(getArmAngles=lambda: (arms, np.zeros_like(arms)))

    got = orGUI._polarizationArmFactor(
        stub, CountingDetector(), 300.0, 240.0, 20.0, 20.0, 0.01
    )

    np.testing.assert_allclose(got, 1.0 / (1.0 - 0.5 * arms**2), rtol=1e-12)
    assert calls.frames == expected_batches
    assert calls.points == 1, "only the shared 'at home' evaluation, also batched"


def test_the_polarization_arm_factor_still_loops_when_the_region_also_moves():
    """A stationary scan tracking a rod has no single shared region to batch.

    There, the per-frame region position is itself an array -- the ROI
    follows the reflection across the detector -- so batching on "one
    region" does not apply and the per-frame loop, unchanged, is still the
    correct fallback.
    """
    row = np.array([300.0, 310.0, 320.0])
    column = np.array([240.0, 242.0, 244.0])
    arm = np.array([0.0, 0.1, 0.2])
    stub = SimpleNamespace(getArmAngles=lambda: (arm, np.zeros_like(arm)))

    got = orGUI._polarizationArmFactor(
        stub, FakeArmPolarizationDetector(), row, column, 20.0, 20.0, 0.01
    )

    np.testing.assert_allclose(got, 1.0 / (1.0 - 0.5 * arm**2), rtol=1e-12)
