"""The integration settings must survive a save and a reload, in full.

Before the typed NeXus layout, reloading a configuration restored three of
the seven correction switches and none of the region-of-interest settings, so
a saved dataset could not be reproduced from what was stored with it. These
tests drive the real :class:`~orgui.app.QScanSelector.QScanSelector` widgets
rather than a stand-in, because the gap was in the wiring between the widgets
and :class:`~orgui.app.config_data.ConfigData`, not in either alone.
"""

from types import SimpleNamespace
from unittest.mock import Mock

import numpy as np
import pytest
from silx.gui import qt

from orgui.app.config_data import ROIState, roi_from_nxdict, roi_to_nxdict
from orgui.app.QScanSelector import QScanSelector
from orgui.app.orGUI import orGUI
from orgui.backend import backends
from orgui.backend.scans import SimulationScan


@pytest.fixture(scope="module")
def qapp():
    application = qt.QApplication.instance()
    if application is None:
        application = qt.QApplication([])
    return application


class _StubMainWindow(qt.QMainWindow):
    """The smallest parent a selector will build against.

    ``QScanSelector.__init__`` reads two attributes off its parent -- the
    plot the alpha slider drives and the current image legend -- and also
    passes it to child dialogs as a Qt parent, so it has to be a real
    widget rather than a namespace.
    """

    def __init__(self):
        super().__init__()
        from silx.gui.plot import Plot2D

        self.centralPlot = Plot2D(parent=self)
        self.currentAddImageLabel = "image"


def _make_selector():
    parent = _StubMainWindow()
    selector = QScanSelector(parent)
    # Keep the parent alive for as long as the selector needs it.
    selector._test_parent = parent
    return selector


@pytest.fixture
def selector(qapp):
    """Destroy the selector's whole widget tree before its callbacks are GC'd."""
    widget = _make_selector()
    yield widget
    parent = widget._test_parent
    # parentmainwindow is a Python reference, not the selector's Qt parent.
    widget.deleteLater()
    qapp.sendPostedEvents(widget, qt.QEvent.DeferredDelete)
    parent.deleteLater()
    qapp.sendPostedEvents(parent, qt.QEvent.DeferredDelete)


def test_scan_switch_resets_image_controls_before_plotting(selector, monkeypatch):
    """Opening a shorter scan from a later frame plots its first frame once."""
    selector.setAxis(np.array([1., 2., 3., 4.]))
    selector.slider.setValue(3)
    new_scan = SimulationScan((2, 2), 12, 13, 2)
    monkeypatch.setattr(backends, "openScan", lambda *_: new_scan)
    changes = []
    selector.sigImageNoChanged.connect(changes.append)
    main = SimpleNamespace(
        scanSelector=selector, autoLoadAct=qt.QAction(None), imageno=3,
    )
    plotted = []
    main.plotImage = lambda: plotted.append((
        main.fscan, main.imageno, selector.slider.value(), selector.noSelector.value(),
        selector.axisSelector.value(),
    ))

    node = SimpleNamespace(attrs={"NX_class": "NXentry"}, local_filename="new.nxs")
    monkeypatch.setattr(selector.hdfTreeView, "selectedH5Nodes", lambda: [node])
    selector.bt_autodetect_enable.setChecked(False)
    backend = Mock()
    backend.parse_h5_node.return_value = {"scanno": 2, "name": "2.1"}
    monkeypatch.setitem(backends.fscans, selector.btid.currentText(), backend)
    selector.sigScanChanged.connect(
        lambda selection: orGUI._onScanChanged(main, selection)
    )
    selector._onNEXUSDoubleClicked(qt.QModelIndex())

    assert plotted == [(new_scan, 0, 0, 0, 12.)]
    assert changes == []
    selector.noSelector.setValue(1)
    assert changes == [1]
    assert selector.axisSelector.value() == 13.


def test_empty_scan_axis_clears_selector_without_emitting(selector):
    """A range update with no frames cannot select a frame, even transiently."""
    selector.setAxis(np.array([2., 3.]))
    selector.slider.setValue(1)
    changes = []
    selector.sigImageNoChanged.connect(changes.append)
    selector.setAxis(np.array([]))
    assert selector.slider.maximum() == 0
    assert selector.noSelector.value() == 0
    assert changes == []
    selector.setAxis(np.array([5.]))
    assert selector.axisSelector.value() == 5.


@pytest.mark.parametrize("axis, count", [([], 0), ([], 2), ([2., 3.], 0)])
def test_invalid_backend_scan_keeps_previous_scan(
    selector, monkeypatch, caplog, axis, count,
):
    """An unusable scan cannot replace the current image or start autoload."""
    previous = SimulationScan((2, 2), 1, 2, 2)
    selector.setAxis(previous.axis)
    selector.slider.setValue(1)
    main = SimpleNamespace(
        fscan=previous, activescanname="previous", hdffile="previous.nxs",
        scanSelector=selector, plotImage=Mock(), loadAll=Mock(), images_loaded=True,
        autoLoadAct=Mock(isChecked=lambda: True),
    )
    candidate = SimulationScan((2, 2), 1, 2, count)
    candidate.axis = np.array(axis)
    monkeypatch.setattr(backends, "openScan", lambda *_: candidate)

    orGUI._onScanChanged(main, {"file": "new.nxs", "beamtime": "test", "name": "2.1"})

    assert main.fscan is previous
    assert (main.activescanname, main.hdffile) == ("previous", "previous.nxs")
    assert main.images_loaded
    assert selector.slider.maximum() == selector.slider.value() == 1
    main.plotImage.assert_not_called()
    main.loadAll.assert_not_called()
    assert "2.1" in caplog.text


#: Every switch off its default, so a dropped one is visible.
SWITCHES = {
    "mask": True,
    "solid_angle": True,
    "polarization": True,
    "lorentz": True,
    "footprint": True,
    "normalization": True,
}

REGION = {
    "hsize": 21.0,
    "vsize": 7.0,
    "left": 19.0,
    "right": 18.0,
    "top": 4.0,
    "bottom": 3.0,
    "auto_hsize": True,
    "auto_vsize": True,
}

ADVANCED = {
    "detector_inclination": True,
    "project_sample_size": True,
    "offset_x": 1.5,
    "offset_y": -2.5,
    "sample_size_x": 5e-4,
    "sample_size_y": 7e-3,
    "sample_size_z": 5e-3,
    "factor": 1.25,
    "fitted_background": True,
    "fitted_background_order": 2,
}

ROCKING = {"delta_s": 0.0019, "max_s": 5.0}


@pytest.mark.parametrize("half_width", [0.0, 5.0, 1.234567891234e-11])
def test_peak_window_round_trip(selector, tmp_path, half_width):
    """Distinguish zero width from full coverage and keep degree precision."""
    from silx.io.dictdump import dicttonx, nxtodict

    key = "peak_window_half_width_deg"
    assert key not in selector.get_integration_options()["rocking_scan"]
    selector.set_integration_options({"rocking_scan": {key: half_width}})
    selector.set_integration_options({"rocking_scan": {"delta_s": 0.002}})
    assert selector.peak_window_half_width_deg() == half_width
    path = tmp_path / "window.h5"
    state = ROIState(rocking_scan=selector.get_integration_options()["rocking_scan"])
    dicttonx({"roi": roi_to_nxdict(state)}, path)
    stored = nxtodict(path)["roi"]
    assert stored["rocking_scan"]["@peak_window_half_width_unit"] == "deg"
    assert stored["rocking_scan"]["@unit"] == "rlu"
    selector.set_integration_options({"rocking_scan": {key: None}})
    assert selector.peak_window_half_width_deg() is None
    selector.set_integration_options({
        "rocking_scan": roi_from_nxdict(stored).rocking_scan,
    })
    assert selector.peak_window_half_width_deg() == half_width


def test_edit_shared_rocking_window(selector, monkeypatch):
    key = "peak_window_half_width_deg"

    def edit(dialog):
        enabled = dialog.findChild(qt.QCheckBox, "angle_window_toggle")
        width = dialog.findChild(qt.QLineEdit)
        ok = dialog.findChild(qt.QDialogButtonBox).button(qt.QDialogButtonBox.Ok)
        assert not enabled.isChecked() and not width.isEnabled()
        enabled.click()
        assert enabled.isChecked()
        assert width.isEnabled() and float(width.text()) == 5.0
        width.clear()
        assert not ok.isEnabled()
        width.setText("1.234567891234e-11")
        assert ok.isEnabled()
        return qt.QDialog.Accepted

    monkeypatch.setattr(qt.QDialog, "exec", edit)
    selector.edit_rocking_window()
    assert selector.get_integration_options()["rocking_scan"][key] == 1.234567891234e-11

    def disable(dialog):
        enabled = dialog.findChild(qt.QCheckBox, "angle_window_toggle")
        assert enabled.isChecked()
        enabled.click()
        assert not dialog.findChild(qt.QLineEdit).isEnabled()
        return result

    monkeypatch.setattr(qt.QDialog, "exec", disable)
    result = qt.QDialog.Rejected
    selector.edit_rocking_window()
    assert selector.peak_window_half_width_deg() == 1.234567891234e-11
    result = qt.QDialog.Accepted
    selector.edit_rocking_window()
    assert key not in selector.get_integration_options()["rocking_scan"]


@pytest.mark.parametrize("value", [-1.0, np.nan, np.inf])
def test_invalid_peak_window_is_rejected_before_enabling(selector, value):
    with pytest.raises(ValueError, match="half-width"):
        selector.set_integration_options({
            "rocking_scan": {"peak_window_half_width_deg": value},
        })
    assert selector.peak_window_half_width_deg() is None


def test_every_setting_round_trips_through_the_widgets(selector):
    """Set everything, read it back, get the same thing."""
    selector.set_integration_options({
        **SWITCHES,
        "region": REGION,
        "advanced": ADVANCED,
        "rocking_scan": ROCKING,
    })

    options = selector.get_integration_options()

    for name, value in SWITCHES.items():
        assert options[name] == value, name
    assert options["region"] == pytest.approx(REGION)
    assert options["advanced"] == pytest.approx(ADVANCED)
    assert options["rocking_scan"] == pytest.approx(ROCKING)


@pytest.mark.parametrize("order", range(5))
def test_background_polynomial_degree_survives_widget_and_nexus_mapping(
    selector, order,
):
    """Degree 3/4 uses the existing persisted field without changing defaults."""
    advanced = dict(ADVANCED, fitted_background_order=order)
    selector.set_integration_options({"advanced": advanced})
    options = selector.get_integration_options()
    assert options["advanced"]["fitted_background_order"] == order
    state = ROIState(advanced=dict(options["advanced"]))
    restored = roi_from_nxdict(roi_to_nxdict(state))
    selector.set_integration_options({"advanced": restored.advanced})
    assert selector.roioptions.get_background_fit_order() == order


def test_restoring_delta_s_does_not_re_clip_it(selector):
    """The stored value is already the resolution-clipped one.

    Assigning it normally triggers ``onRoSChanged``, which solves for the
    step that keeps rod points one pixel apart and writes the result back.
    Re-running that against whatever scan is loaded would not restore what
    was saved, so the setter blocks it.
    """
    selector.set_integration_options({"rocking_scan": {"delta_s": 0.0019}})

    assert selector.roscanDeltaS.value() == pytest.approx(0.0019)


@pytest.mark.parametrize("background_order", [2, 4])
def test_the_settings_survive_a_nexus_group(selector, tmp_path, background_order):
    """Widgets -> ROIState -> NeXus -> ROIState -> widgets is the identity."""
    from silx.io.dictdump import dicttonx, nxtodict

    selector.set_integration_options({
        "region": REGION,
        "advanced": dict(ADVANCED, fitted_background_order=background_order),
        "rocking_scan": ROCKING,
    })
    options = selector.get_integration_options()
    state = ROIState(
        region=dict(options["region"]),
        advanced=dict(options["advanced"]),
        rocking_scan=dict(options["rocking_scan"]),
    )

    path = tmp_path / "roi.h5"
    dicttonx({"roi": roi_to_nxdict(state)}, path)
    restored = roi_from_nxdict(nxtodict(path)["roi"])

    fresh = _make_selector()
    try:
        fresh.set_integration_options({
            "region": restored.region,
            "advanced": restored.advanced,
            "rocking_scan": restored.rocking_scan,
        })
        after = fresh.get_integration_options()
    finally:
        parent = fresh._test_parent
        fresh.deleteLater()
        qt.QApplication.sendPostedEvents(fresh, qt.QEvent.DeferredDelete)
        parent.deleteLater()
        qt.QApplication.sendPostedEvents(parent, qt.QEvent.DeferredDelete)

    assert after["region"] == pytest.approx(options["region"])
    assert after["advanced"] == pytest.approx(options["advanced"])
    assert after["rocking_scan"] == pytest.approx(options["rocking_scan"])


def test_a_legacy_option_dictionary_is_still_accepted(selector):
    """``startup_setup.py``-style scripts keep working for a cycle."""
    with pytest.deprecated_call():
        selector.set_integration_options({
            "solidAngle": True,
            "advanced": {
                "DetectorInclination": True,
                "ProjectSampleSize": True,
                "xoffset": 0.0,
                "yoffset": 0.0,
                "sizeX": 5e-4,
                "sizeY": 7e-3,
                "sizeZ": 5e-3,
                "factor": 1.0,
            },
        })

    options = selector.get_integration_options()
    assert options["solid_angle"] is True
    assert options["advanced"]["detector_inclination"] is True
    assert options["advanced"]["sample_size_y"] == pytest.approx(7e-3)
    # and the legacy spelling still reads off the result, with a warning
    with pytest.deprecated_call():
        assert options["solidAngle"] is True


def test_multiple_lines_round_trip_and_legacy_restore(selector, tmp_path):
    """Ordered line collections survive HDF5 and reset on legacy config restore."""
    from silx.io.dictdump import dicttonx, nxtodict

    lines = {
        "stationary": [{"id": "a", "H_0": [1, 0, 0], "H_1": [0, 0, 1]}],
        "rocking": [
            {"id": "b", "H_0": [0, 1, 0], "H_1": [0, 0, 1]},
            {"id": "c", "H_0": [1, 1, 0], "H_1": [0, 0, 1]},
        ],
    }
    selector.set_integration_options({"lines": lines})
    path = tmp_path / "lines.h5"
    dicttonx({"roi": roi_to_nxdict(ROIState(lines=lines))}, path)
    restored = roi_from_nxdict(nxtodict(path)["roi"])
    selector.set_integration_options({"lines": restored.lines})
    assert selector.get_integration_options()["lines"] == lines
    selector.set_integration_options({"lines": roi_from_nxdict({}).lines})
    assert selector.get_integration_lines("stationary") == []
    assert selector.get_integration_lines("rocking") == []


@pytest.mark.parametrize("mode", ["stationary", "rocking"])
def test_editing_lines_updates_both_modes(selector, mode):
    """Edits and clearing propagate to both modes without sharing mutable data."""
    lines = [{"id": "rod", "H_0": [1, 0, 0], "H_1": [0, 0, 1]}]
    selector.set_integration_lines(mode, lines)
    for target in ("stationary", "rocking"):
        assert selector.get_integration_lines(target) == lines
    lines[0]["H_0"][0] = 9
    returned = selector.get_integration_lines(mode)
    returned[0]["H_0"][0] = 8
    assert selector.get_integration_lines("stationary")[0]["H_0"] == [1, 0, 0]
    assert selector.get_integration_lines("rocking")[0]["H_0"] == [1, 0, 0]
    selector.set_integration_lines(mode, [])
    assert selector.get_integration_lines("stationary") == []
    assert selector.get_integration_lines("rocking") == []


@pytest.mark.parametrize("mode", ["stationary", "rocking"])
@pytest.mark.parametrize("empty_other", [False, True])
def test_saved_single_mode_lines_apply_to_both_modes(
    selector, tmp_path, mode, empty_other
):
    """Reload old one-mode HDF5 lists into both extraction modes."""
    from silx.io.dictdump import dicttonx, nxtodict

    lines = [
        {"id": "first", "H_0": [-2, 0, 0], "H_1": [0, 0, 1]},
        {"id": "second", "H_0": [-3, 0, 0], "H_1": [0, 0, 1]},
    ]
    other = "rocking" if mode == "stationary" else "stationary"
    saved = {mode: lines}
    if empty_other:
        saved[other] = []
    path = tmp_path / "single_mode_lines.h5"
    dicttonx({"roi": roi_to_nxdict(ROIState(lines=saved))}, path)
    restored = roi_from_nxdict(nxtodict(path)["roi"])
    selector.set_integration_options({"lines": restored.lines})
    expected = {"stationary": lines, "rocking": lines}
    assert selector.get_integration_options()["lines"] == expected
    # A subsequent save records both lists, so older readers also see them.
    path = tmp_path / "shared_lines.h5"
    options = selector.get_integration_options()
    dicttonx({"roi": roi_to_nxdict(ROIState(lines=options["lines"]))}, path)
    assert roi_from_nxdict(nxtodict(path)["roi"]).lines == expected


def test_separate_line_lists_can_be_set_explicitly(selector):
    """Scripts can opt out of sharing without changing the other mode."""
    lines = [{"id": "rod", "H_0": [1, 0, 0], "H_1": [0, 0, 1]}]
    selector.set_integration_lines("stationary", lines)
    selector.set_integration_lines("rocking", [], shared=False)
    assert selector.get_integration_lines("stationary") == lines
    assert selector.get_integration_lines("rocking") == []


def test_an_unknown_option_is_ignored(selector):
    """What lets an older orGUI open a newer configuration."""
    selector.set_integration_options({"mask": True, "from_the_future": 1})

    assert selector.get_integration_options()["mask"] is True


def test_sample_sizes_are_stored_in_meter(selector):
    """The widgets show micrometer; the dictionary and the file use meter."""
    selector.set_integration_options({"advanced": {**ADVANCED, "sample_size_y": 7e-3}})

    assert selector.get_integration_options()["advanced"][
        "sample_size_y"
    ] == pytest.approx(7e-3)
    assert np.isclose(selector.roioptions._sizeYsample.value(), 7000.0)
