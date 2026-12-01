"""Curve selection and window edits in the rocking integrator."""

import numpy as np
import pytest
from silx.gui import qt

from orgui.app.peak1Dintegr import RockingPeakIntegrator
from orgui.app.qutils import DataRangeSlider
from orgui.app.test import test_database

database = test_database.database


@pytest.fixture
def reader(database, request):
    """Open a small fixed-pixel scan with distinct signal windows."""
    n = getattr(request, "param", 2)
    file = database.nxfile
    file["scan/instrument/positioners/mu"] = np.arange(5.0)
    source = file.create_group("scan/measurement/line")
    source.attrs["orgui_meta"] = "rocking"
    for key in ("point_index", "x", "y"):
        source["rois/" + key] = np.arange(n)
    source["rois/alpha_pk"] = [2.0, 2.1][:n]
    source["rois/croibg"] = np.arange(5. * n).reshape(n, 5)
    source["rois/croibg_errors"] = np.ones((n, 5))
    source["integration/peakpos"] = [2.0, 2.1][:n]
    source["integration/sig_1/from"] = [1.0, 1.2][:n]
    source["integration/sig_1/to"] = [3.0, 3.2][:n]
    source["integration/sig_1/anchor"] = [False, True][:n]

    widget = RockingPeakIntegrator(database)
    try:
        widget.set_roscan(source.name)
        yield widget, source
    finally:
        widget.deleteLater()
        qt.QApplication.sendPostedEvents(widget, qt.QEvent.DeferredDelete)


def test_slider_uses_row_index_for_buttons_drag_and_axis_reset():
    """A displayed coordinate can represent more than one distinct row."""
    test_database._getQApplication()
    slider = DataRangeSlider(data=np.array([0., 0.000001, 2.]))
    events = []
    slider.sigValueChanged.connect(events.append)
    slider.nextButton.click()
    assert slider.getIndex() == 1
    assert slider.getValue() == 0.000001
    assert slider.lineEdit().text() == "0.00000"
    slider.lastButton.click()
    assert slider.getIndex() == 2
    slider.slider.setValue(1)
    slider.lineEdit().setText("2")
    slider.lineEdit().editingFinished.emit()
    assert [event["idx"] for event in events] == [1, 2, 1, 2]
    slider.setAxis(np.array([5., 6., 7.]))
    assert slider.slider.value() == slider.getIndex() == 0
    assert slider.lineEdit().text() == "5.00000"


def test_navigation_after_deleting_last_band(reader):
    widget, source = reader
    del source["integration/sig_1"]
    widget.onToNextAnchor()
    widget.onToPreviousAnchor()
    assert widget._idx == widget.curveSlider.getIndex() == 0


def test_failed_band_read_keeps_editor_on_previous_row(reader, monkeypatch, caplog):
    widget, source = reader
    get_bands = widget.get_roi1D_info

    def broken_band(row):
        if row == 1:
            raise OSError("unreadable band")
        return get_bands(row)

    monkeypatch.setattr(widget, "get_roi1D_info", broken_band)
    widget.curveSlider.nextButton.click()
    assert "unreadable band" in caplog.text
    assert widget.curveSlider.getIndex() == widget._idx == 0
    widget.roiwidget.roiTable.roidict["sig_1"].setFrom(1.5)
    np.testing.assert_equal(source["integration/sig_1/from"][:], [1.5, 1.2])


@pytest.mark.parametrize("rollback_fails", [False, True])
def test_partial_redraw_rolls_back_or_blocks_edits(reader, monkeypatch, rollback_fails):
    widget, source = reader
    table = widget.roiwidget.roiTable
    update = table._updateRoiInfo
    failed = False

    def fail_once_or_always(*args, **kwargs):
        nonlocal failed
        if not failed or rollback_fails:
            failed = True
            raise RuntimeError("interrupted ROI display")
        return update(*args, **kwargs)

    with monkeypatch.context() as patch:
        patch.setattr(table, "_updateRoiInfo", fail_once_or_always)
        widget.curveSlider.nextButton.click()
    assert widget.curveSlider.getIndex() == 0
    assert not table.isModelSetting
    if rollback_fails:
        assert widget._idx is None
        widget.onRoiChanged("sig_1")
    else:
        assert widget._idx == 0
        assert table.roidict["sig_1"].getFrom() == 1.0
    np.testing.assert_equal(source["integration/sig_1/from"][:], [1.0, 1.2])
    widget.curveSlider.nextButton.click()
    assert widget.curveSlider.getIndex() == widget._idx == 1
    table.roidict["sig_1"].setFrom(1.4)
    np.testing.assert_equal(source["integration/sig_1/from"][:], [1.0, 1.4])


def test_failed_scan_switch_blocks_old_editor(reader):
    widget, source = reader
    source.parent.copy(source, "broken")
    broken = source.parent["broken"]
    del broken["integration/sig_1/to"]
    with pytest.raises(KeyError):
        widget.set_roscan(broken.name)
    assert widget._idx is None
    widget.roiwidget.roiTable.roidict["sig_1"].setFrom(1.5)
    np.testing.assert_equal(broken["integration/sig_1/from"][:], [1., 1.2])


@pytest.mark.parametrize("ext", ["csv", "dat"])
@pytest.mark.parametrize("reader", [1], indirect=True)
def test_single_row_anchor_text_round_trip(reader, tmp_path, ext):
    widget, source = reader
    bands = dict(peakpos=[2.0], sig_1={"from": [1.5], "to": [2.5], "anchor": [True]})
    widget.setROIinfo(bands)
    path = tmp_path / ("anchor." + ext)
    widget.saveAnchorROI(path)
    source["integration/sig_1/from"][0] = 0
    widget.loadAnchorROI(path)
    np.testing.assert_equal(source["integration/sig_1/from"][:], [1.5])
    np.testing.assert_equal(source["integration/sig_1/anchor"][:], [True])


@pytest.mark.parametrize("positions", [[2.0], [2.0, 2.0], [2.0, np.nan]])
def test_invalid_interpolation_preserves_windows(reader, positions):
    widget, source = reader
    original = source["integration"]
    bands = dict(peakpos=positions, sig_1={
        "from": [1.5] * len(positions), "to": [2.5] * len(positions),
        "anchor": [True] * len(positions),
    })
    with pytest.raises(ValueError, match="Interpolation requires"):
        widget.setROIinfo(bands)
    assert original.id == source["integration"].id
    np.testing.assert_equal(original["sig_1/from"][:], [1.0, 1.2])
