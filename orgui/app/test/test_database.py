"""Tests for the resilience of the orGUI database against I/O errors.

The database file can become unavailable at any time, e.g. if the drive
holding it is disconnected (issue #23). orGUI must report this and keep
operating instead of terminating.
"""

import os
import sys
import threading
from types import SimpleNamespace
from unittest.mock import Mock

import h5py
import numpy as np
import pytest
from silx.gui import qt

from orgui.app.database import DataBase, DBUnavailableError
from orgui.app.qutils import RobustHdf5TreeModel


_QAPP = None


def _getQApplication():
    """Return the application instance, keeping a reference to it."""
    global _QAPP
    _QAPP = qt.QApplication.instance() or qt.QApplication([])
    return _QAPP


def _writeError(*args, **kwargs):
    raise RuntimeError(
        "Can't decrement id ref count (file write failed: errno = 22, "
        "error message = 'Invalid argument')"
    )


@pytest.fixture
def database(tmp_path, monkeypatch):
    """Provide a database and destroy its Qt children before cyclic GC."""
    monkeypatch.chdir(tmp_path)
    _getQApplication()
    db = DataBase(None)
    yield db
    db.closeSafe()
    # Destroy Qt children while their Python callbacks are still alive.
    # Cyclic GC can otherwise clear silx's NoArgPartial before the tree
    # model emits destroyed, which aborts PyQt during a later test.
    db.deleteLater()
    qt.QApplication.sendPostedEvents(db, qt.QEvent.DeferredDelete)


def test_temporary_database_is_open_after_creation(database):
    assert database.isOpen()
    assert os.path.isfile(database._filepath)


def _undeclared_stationary(group, use_polarization, inverse_polarization):
    """Write a pre-schema-4 calibrated stationary result into ``group``."""
    profile = group.create_group("ctr_curve_v3/profile")
    profile["wavelength_angstrom"] = 1.5
    profile["unitcell_area_angstrom2"] = 30.
    identity = group.create_group("ctr_curve_v3/identity")
    identity["scale_convention"] = "total_flux_calibrated"
    switches = group.create_group(
        "configuration/orgui/integration_corrections/switches")
    switches["use_polarization"] = use_polarization
    angles = group.create_group("sixc_angles")
    angles.attrs["unit"] = "deg"
    angles["alpha"] = [1., 2.]
    angles["gamma"] = [3., 5.]
    group["counters/F2_hkl"] = [1e4, 2e4]
    group["counters/F2_hkl_errors"] = [10., 20.]
    group["counters/Pfactor_croi"] = np.full(2, inverse_polarization)
    return group


def test_stationary_reflectivity_without_polarization(tmp_path):
    """Polarization off: the stored inverse factor of 0 must not void the curve."""
    from orgui.app.database import _absolute_f2_source, _reflectivity_curve

    with h5py.File(tmp_path / "stationary.h5", "w") as f:
        off = _undeclared_stationary(f.create_group("off"), False, 0.)
        unit = _undeclared_stationary(f.create_group("unit"), True, 1.)
        assert _absolute_f2_source(off) == off
        value, error = _reflectivity_curve(off, off)
        expected, expected_error = _reflectivity_curve(unit, unit)
        assert np.all(np.isfinite(value)) and np.all(value > 0)
        np.testing.assert_allclose(value, expected, rtol=1e-14)
        np.testing.assert_allclose(error, expected_error, rtol=1e-14)
        # With polarization applied, a zero stored factor stays invalid.
        on = _undeclared_stationary(f.create_group("on"), True, 0.)
        assert np.all(np.isnan(_reflectivity_curve(on, on)[0]))


@pytest.mark.parametrize("select_counter", [False, True])
def test_plot_absolute_reflectivity_from_rocking_reduction(database, select_counter):
    """The menu plots calibrated peak reflectivity and its one-sigma error."""
    from orgui.datautils.xrayutils.corrections.measurement import total_flux_prefactor

    source = database.nxfile.create_group("scan/measurement/rocking")
    profile = source.create_group("ctr_curve_v3/profile")
    profile["wavelength_angstrom"] = 1.5
    profile["unitcell_area_angstrom2"] = 30.
    config = source.create_group("configuration")
    switches = config.create_group("orgui/integration_corrections/switches")
    switches["use_polarization"] = True
    detector = config.create_group("instrument/detector_SXRD")
    detector["polarization_axis"] = 0.
    detector["polarization"] = 1.
    roi = source.create_group("measurement/rod")
    roi.attrs["orgui_meta"] = "roi"
    angles = roi.create_group("sixc_angles")
    angles.attrs["unit"] = "deg"
    angles["alpha"] = [10., 20., 0.]
    angles["gamma"] = [10., 30., 5.]
    angles["delta"] = [0., 0., 0.]
    axis = "trajectory/s" if select_counter else "trajectory/point_index"
    roi.attrs["axes"] = axis
    roi[axis] = [1., 2., 3.]
    roi["counters/F2_hkl"] = [1e4, 2e4, 3e4]
    roi["counters/F2_hkl_errors"] = [10., 20., 30.]
    reduction = roi.create_group("reduction")
    reduction.attrs.update(
        scale_convention="total_flux_calibrated_incomplete",
        illumination_convention="total_flux_H", active_area_applied=True,
        acceptance_applied=True,
    )
    db_plot = database.plot = Mock()
    selected = roi["counters/F2_hkl"] if select_counter else roi
    node = SimpleNamespace(h5py_object=selected, ntype=type(selected), name="F2_hkl")

    def actions():
        menu = qt.QMenu()
        database._fillNexusTreeviewMenu(SimpleNamespace(
            source=lambda: SimpleNamespace(selectedH5Nodes=lambda: [node]),
            menu=lambda: menu,
        ))
        return menu, {a.text(): a for a in menu.actions()}

    menu, items = actions()
    items["Plot absolute reflectivity"].trigger()
    args, kwargs = db_plot.addCurve.call_args
    alpha, gamma = np.deg2rad([[10., 20.], [10., 30.]])
    scale = (total_flux_prefactor(1.5, 30.) * np.cos(alpha + gamma) ** 2
             / (np.sin(alpha) * np.sin(gamma)))
    assert kwargs["xlabel"] == axis
    np.testing.assert_array_equal(args[0], [1., 2., 3.])
    np.testing.assert_allclose(args[1], [1e4 * scale[0], 2e4 * scale[1], np.nan])
    np.testing.assert_allclose(kwargs["yerror"], [10 * scale[0], 20 * scale[1], np.nan])
    reduction.attrs["acceptance_applied"] = False
    assert "Plot absolute reflectivity" not in actions()[1]
    reduction["detector_acceptance_valid"] = [False, True, False]
    menu, items = actions()
    items["Plot absolute reflectivity"].trigger()
    args, kwargs = db_plot.addCurve.call_args
    np.testing.assert_allclose(args[1], [np.nan, 2e4 * scale[1], np.nan])
    np.testing.assert_allclose(kwargs["yerror"], [np.nan, 20 * scale[1], np.nan])
    reduction["detector_acceptance_valid"][:] = False
    assert "Plot absolute reflectivity" not in actions()[1]
    del reduction["detector_acceptance_valid"]
    reduction.attrs.update(
        acceptance_applied=True, scale_convention="total_flux_relative"
    )
    assert "Plot absolute reflectivity" not in actions()[1]


def test_close_does_not_keep_a_stale_file_handle(database):
    database.close()

    assert not database.isOpen()
    with pytest.raises(DBUnavailableError):
        database.add_nxdict({"@NX_class": "NXcollection", "counter": 1})


def test_failed_close_detaches_and_allows_a_new_database(database, tmp_path):
    nxfile = database.nxfile
    nxfile.close = _writeError  # simulate a disconnected drive

    with pytest.raises(Exception):
        database.close()

    # orGUI must not hold on to the broken file, otherwise no new database
    # can be created afterwards.
    assert not database.isOpen()
    assert database.hdf5model.rowCount() == 0

    database.createNewDBFile(str(tmp_path / "new_database.h5"))
    assert database.isOpen()
    database.add_nxdict({"@NX_class": "NXcollection", "counter": 1}, h5path="/entry")
    assert "entry/counter" in database.nxfile


def test_close_safe_reports_failure_without_raising(database):
    database.nxfile.close = _writeError

    assert database.closeSafe() is False
    assert not database.isOpen()
    assert database.closeSafe() is True  # nothing left to close


def test_failed_integration_flush_detaches_unusable_database(database, tmp_path):
    nxfile = database.nxfile
    nxfile.flush = _writeError  # buffered write fails after dicttonx returns
    nxfile.close = _writeError  # disconnected drive also fails on close

    with pytest.raises(RuntimeError, match="file write failed"):
        database.add_nxdict({"entry": {"counter": 1}})

    assert not database.isOpen()
    assert database.hdf5model.rowCount() == 0

    database.createNewDBFile(str(tmp_path / "recovered.h5"))
    database.add_nxdict({"entry": {"counter": 2}})
    assert database.nxfile["entry/counter"][()] == 2


def test_fallback_database_is_created_if_the_new_database_fails(database, monkeypatch):
    monkeypatch.setattr(
        qt.QFileDialog,
        "getSaveFileName",
        staticmethod(
            lambda *args, **kwargs: (
                os.path.join(os.getcwd(), "missing_drive", "database.h5"),
                "",
            )
        ),
    )

    database.onNewDatabase()  # must not raise, the directory does not exist

    # a temporary database keeps orGUI operational
    assert database.isOpen()
    database.add_nxdict({"@NX_class": "NXcollection", "counter": 1}, h5path="/entry")


def test_robust_tree_model_removes_file_which_cannot_be_closed(tmp_path, monkeypatch):
    """A failed close removes the row without escaping into Qt callbacks."""
    _getQApplication()
    filename = str(tmp_path / "data.h5")
    with h5py.File(filename, "w") as h5:
        h5["counter"] = 1

    model = RobustHdf5TreeModel(ownFiles=True)
    model.insertFile(filename)
    assert model.rowCount() == 1

    h5file = model.data(
        model.index(0, 0), role=RobustHdf5TreeModel.H5PY_OBJECT_ROLE
    ).file
    try:
        with monkeypatch.context() as patch:
            patch.setattr(h5file, "close", _writeError)
            model.removeH5pyObject(h5file)  # must not raise into the Qt event loop
            assert model.rowCount() == 0
    finally:
        # The failed close leaves the file in silx's owned-file list. Restore
        # real I/O before its destroyed callback retries closing that file.
        h5file.close()
        model.deleteLater()
        qt.QApplication.sendPostedEvents(model, qt.QEvent.DeferredDelete)


@pytest.fixture
def exception_hook(database, monkeypatch):
    """Install the production hook with dialogs captured instead of opened."""
    from orgui.app.orGUI import UncaughtHook
    import importlib

    module = importlib.import_module("orgui.app.orGUI")
    # Record the original hook before the constructor changes it.
    monkeypatch.setattr(sys, "excepthook", sys.excepthook)
    hook = UncaughtHook()
    hook.set_orgui(SimpleNamespace(database=database))
    monkeypatch.setattr(module.logger, "warning", Mock())
    monkeypatch.setattr(sys, "exit", Mock())
    yield hook, module.logger.warning
    qt.QApplication.processEvents()


def _hdf5_error(filename, error_type=OSError):
    # Reproduce Cython's traceback, which enters sys.excepthook directly
    # instead of raising through the application's try/except boundary.
    error = error_type(
        f"Write through page buffer failed (file write failed: "
        f"filename = '{filename}', errno = 22, error message = 'Invalid argument')"
    )
    try:
        exec(compile("raise error", "h5py/_objects.pyx", "exec"), {"error": error})
    except error_type:
        return sys.exc_info()


@pytest.mark.parametrize("error_type", [OSError, RuntimeError])
def test_hdf5_finalizer_failure_recovers_without_exit(
    database, exception_hook, tmp_path, error_type
):
    """HDF5 finalizer errors disable writes now and close on the GUI thread."""
    hook, warning = exception_hook
    old_file = database.nxfile
    error = _hdf5_error(database._filepath, error_type)
    hook.exception_hook(*error)
    hook.exception_hook(*error)  # one failure can produce several callbacks

    assert not database.isOpen()
    assert database.nxfile is old_file  # no HDF5 re-entry from the hook
    assert old_file.id.valid
    with pytest.raises(DBUnavailableError, match="Create or open"):
        database.add_nxdict({"entry": {"counter": 1}})
    assert not warning.called

    qt.QApplication.processEvents()
    assert database.nxfile is None
    assert database.hdf5model.rowCount() == 0
    assert not old_file.id.valid
    warning.assert_called_once()
    assert "create or open" in warning.call_args.kwargs["extra"]["description"]
    sys.exit.assert_not_called()

    database.createNewDBFile(str(tmp_path / "replacement.h5"))
    database.add_nxdict({"entry": {"counter": 2}})
    assert database.nxfile["entry/counter"][()] == 2


def test_recovery_close_error_does_not_reenter_fatal_hook(
    database, exception_hook, monkeypatch, tmp_path
):
    """A second finalizer error during failed close still permits reopening."""
    hook, warning = exception_hook
    old_file = database.nxfile
    original_close = old_file.close
    error = _hdf5_error(database._filepath)

    def failed_close():
        hook.exception_hook(*error)
        raise error[1]

    monkeypatch.setattr(old_file, "close", failed_close)
    try:
        hook.exception_hook(*error)
        qt.QApplication.processEvents()
        assert database.nxfile is None
        assert database.hdf5model.rowCount() == 0
        warning.assert_called_once()
        sys.exit.assert_not_called()
        database.createNewDBFile(str(tmp_path / "reconnected.h5"))
        database.add_nxdict({"entry": {"counter": 3}})
        assert database.nxfile["entry/counter"][()] == 3
    finally:
        original_close()


def test_queued_recovery_does_not_close_replacement(
    database, exception_hook, tmp_path
):
    """Delayed recovery and finalizers must not invalidate a new database."""
    hook, _ = exception_hook
    error = _hdf5_error(database._filepath)
    hook.exception_hook(*error)
    database.createNewDBFile(str(tmp_path / "replacement.h5"))
    replacement = database.nxfile
    qt.QApplication.processEvents()
    hook.exception_hook(*error)  # late finalizer from the previous database
    qt.QApplication.processEvents()
    assert database.nxfile is replacement
    assert database.isOpen()
    database.add_nxdict({"entry": {"counter": 4}})
    sys.exit.assert_not_called()


def test_missing_database_is_nonfatal(database, exception_hook):
    """A GUI action with no open database requests a replacement."""
    hook, warning = exception_hook
    database.close()
    try:
        database._requireOpenFile()
    except DBUnavailableError:
        hook.exception_hook(*sys.exc_info())
    qt.QApplication.processEvents()
    warning.assert_called_once()
    sys.exit.assert_not_called()


def test_database_recovery_does_not_swallow_unrelated_errors(
    database, exception_hook
):
    """Only identified HDF5 storage failures qualify for database recovery."""
    hook, _ = exception_hook
    error = _hdf5_error("another_file.h5")
    assert not hook._is_database_io_error(error[1], error[2])
    assert not hook._is_database_io_error(ValueError("bad shape"), error[2])
    assert not hook._is_database_io_error(
        OSError(f"file write failed: {database._filepath}"), None
    )
    assert database.isOpen()


def test_finalizer_error_during_flush_does_not_report_success(
    database, exception_hook, monkeypatch
):
    """An unraisable HDF5 error must also abort the enclosing integration save."""
    hook, _ = exception_hook
    error = _hdf5_error(database._filepath)
    monkeypatch.setattr(database.nxfile, "flush", lambda: hook.exception_hook(*error))
    with pytest.raises(DBUnavailableError):
        database.add_nxdict({"entry": {"counter": 1}})
    qt.QApplication.processEvents()
    assert database.nxfile is None
    sys.exit.assert_not_called()


def test_recovery_from_worker_closes_on_gui_thread(
    database, exception_hook, monkeypatch
):
    """A native callback on a worker must not close HDF5 or touch widgets."""
    hook, _ = exception_hook
    error = _hdf5_error(database._filepath)
    close = database.closeSafe
    close_threads = []

    def record_close():
        close_threads.append(threading.get_ident())
        return close()

    monkeypatch.setattr(database, "closeSafe", record_close)
    worker = threading.Thread(target=hook.exception_hook, args=error)
    worker.start()
    worker.join(timeout=5)
    assert not worker.is_alive()
    assert not close_threads
    qt.QApplication.processEvents()
    assert close_threads == [threading.get_ident()]
    sys.exit.assert_not_called()


def test_recovery_during_close_does_not_close_twice(
    database, exception_hook, monkeypatch
):
    """Processing Qt events during shutdown must not re-enter file closure."""
    hook, _ = exception_hook
    error = _hdf5_error(database._filepath)
    close = database.nxfile.close
    tracked_close = Mock(wraps=close)
    monkeypatch.setattr(database.nxfile, "close", tracked_close)
    monkeypatch.setattr(
        database, "_waitForPendingOperations", qt.QApplication.processEvents
    )
    hook.exception_hook(*error)
    database.close()
    tracked_close.assert_called_once()
    assert not database._closing
    sys.exit.assert_not_called()


def test_failed_integration_restores_controls(database, exception_hook):
    """An aborted job releases its busy flag and re-enables the GUI controls."""
    from orgui.app.orGUI import orGUI

    hook, _ = exception_hook
    controls = [qt.QWidget(), qt.QWidget()]
    owner = SimpleNamespace(
        centralWidget=lambda: controls[0],
        menuBar=lambda: controls[1],
        _integration_context=lambda: None,
    )
    error = _hdf5_error(database._filepath)

    def operation(context):
        assert not any(widget.isEnabled() for widget in controls)
        hook.exception_hook(*error)
        database._requireOpenFile()

    with pytest.raises(DBUnavailableError):
        orGUI._run_scan_integration(owner, operation)
    assert all(widget.isEnabled() for widget in controls)
    assert not owner._scan_integration_active
    qt.QApplication.processEvents()
    sys.exit.assert_not_called()


def test_open_existing_database_after_recovery(
    database, exception_hook, tmp_path
):
    """Recovery supports opening an existing file as well as creating one."""
    filename = tmp_path / "existing.h5"
    with h5py.File(filename, "w") as file:
        file["counter"] = 5
    hook, _ = exception_hook
    hook.exception_hook(*_hdf5_error(database._filepath))
    qt.QApplication.processEvents()
    database.openDBFile(str(filename))
    assert database.isOpen()
    assert database.nxfile["counter"][()] == 5


def test_programming_error_keeps_existing_fatal_policy(
    database, exception_hook, monkeypatch
):
    """The recovery branch does not silently swallow unrelated exceptions."""
    from orgui.app import qutils

    hook, _ = exception_hook
    monkeypatch.setattr(
        qutils, "critical_detailed_message", lambda *a: qt.QMessageBox.Discard
    )
    hook.exception_hook(ValueError, ValueError("unexpected bug"), None)
    sys.exit.assert_called_once_with(1)


def test_render_failure_defers_dialogs_and_preserves_database_save(
    database, exception_hook, monkeypatch, tmp_path
):
    """A paint failure cannot recurse through the error or save dialog."""
    from orgui.app import qutils

    hook, _ = exception_hook
    database.add_nxdict({"entry": {"counter": 42}})
    destination = tmp_path / "recovered.h5"
    # No GL context is needed: the regression concerns Qt callback ordering
    # and disabling paint events, not the driver-specific access violation.
    canvas = qt.QOpenGLWidget()

    def paintGL():
        """Reproduce the traceback boundary without crashing a GL driver."""
        raise OSError("exception: access violation reading 0x1928")

    try:
        paintGL()
    except OSError:
        error = sys.exc_info()

    def nested_events():
        assert not canvas.updatesEnabled()
        hook.exception_hook(*error)
        qt.QApplication.processEvents()

    def error_dialog(*args):
        nested_events()
        return qt.QMessageBox.Save

    def save_dialog(*args):
        nested_events()
        return str(destination), "NEXUS Files (*.h5)"

    report = Mock(side_effect=error_dialog)
    save = Mock(side_effect=save_dialog)
    monkeypatch.setattr(qutils, "critical_detailed_message", report)
    monkeypatch.setattr(qt.QFileDialog, "getSaveFileName", save)
    try:
        hook.exception_hook(*error)
        hook.exception_hook(*error)
        assert canvas.updatesEnabled()
        report.assert_not_called()
        save.assert_not_called()
        sys.exit.assert_not_called()

        qt.QApplication.processEvents()
        report.assert_called_once()
        save.assert_called_once()
        sys.exit.assert_called_once_with(1)
        with h5py.File(destination, "r") as saved:
            assert saved["entry/counter"][()] == 42
        assert database.nxfile is None
    finally:
        canvas.deleteLater()


def test_fatal_error_from_worker_reports_on_gui_thread(
    database, exception_hook, monkeypatch
):
    """Uncaught worker callbacks queue fatal dialogs on the GUI thread."""
    from orgui.app import qutils

    hook, _ = exception_hook
    dialog_threads = []

    def error_dialog(*args):
        dialog_threads.append(threading.get_ident())
        return qt.QMessageBox.Discard

    monkeypatch.setattr(qutils, "critical_detailed_message", error_dialog)
    worker = threading.Thread(
        target=hook.exception_hook,
        args=(RuntimeError, RuntimeError("callback failed"), None),
    )
    worker.start()
    worker.join(timeout=5)
    assert not worker.is_alive()
    assert not dialog_threads
    qt.QApplication.processEvents()
    assert dialog_threads == [threading.get_ident()]
    sys.exit.assert_called_once_with(1)


def test_save_database_pins_display_and_sparse_sources(database, tmp_path):
    """A saved copy keeps dataset identities and same-file VDS mappings."""
    file = database.nxfile
    scan = file.create_group("scan")
    line = scan.create_group("measurement/line")
    line["rois/counts"] = [4, 5, 6]
    line["display"] = line["rois/counts"]
    scan["instrument/motor"] = [2., 3., 4.]
    layout = h5py.VirtualLayout(shape=(3,), dtype=float)
    layout[:] = h5py.VirtualSource(".", "/scan/instrument/motor", shape=(3,))
    line.create_virtual_dataset("angle", layout)
    scan["measurement"].attrs["default"] = "line"
    database.rename_node(line, "renamed")
    assert scan["measurement"].attrs["default"] == "renamed"
    destination = tmp_path / "export.h5"
    database.saveNewDBFile(str(destination))
    result = database.nxfile["scan/measurement/renamed"]
    assert result["display"].id == result["rois/counts"].id
    assert result["angle"].is_virtual
    np.testing.assert_array_equal(result["angle"][()], [2., 3., 4.])


def test_save_as_captures_external_virtual_axis(database, tmp_path):
    raw = tmp_path / "motor.h5"
    with h5py.File(raw, "w") as file:
        file["axis"] = [1., 2., 3.]
    database.createNewDBFile(str(tmp_path / "input.h5"))
    file = database.nxfile
    layout = h5py.VirtualLayout(shape=(3,), dtype=float)
    layout[:] = h5py.VirtualSource(raw.name, "/axis", shape=(3,))
    axis = file.create_virtual_dataset("axis", layout, fillvalue=-999)
    axis.attrs["units"] = "deg"
    file["display/axis"] = axis
    file["axis_ref"] = np.array([axis.ref], dtype=h5py.ref_dtype)
    file.attrs["axis_region"] = axis.regionref[1:]
    axis.make_scale("motor")
    file["counts"] = [4, 5, 6]
    file["counts"].dims[0].attach_scale(axis)
    folder = tmp_path / "export"
    folder.mkdir()
    database.saveDBFile(folder / "saved.h5")
    with h5py.File(folder / "saved.h5", "r") as saved:
        assert saved["axis"].id == saved["display/axis"].id
        assert saved["axis"].attrs["units"] == "deg"
        np.testing.assert_equal(saved["axis"][()], [1., 2., 3.])
        assert saved[saved["axis_ref"][0]].id == saved["axis"].id
        region = saved.attrs["axis_region"]
        assert saved[region].id == saved["axis"].id
        np.testing.assert_equal(saved["axis"][region], [2., 3.])
        assert saved["counts"].dims[0][0].id == saved["axis"].id


def _stationary(name):
    return {"scan": {
        "@orgui_meta": "scan", "@default": "measurement",
        "auxillary": {"ic": [5., 5., 5.], "ic@units": "adu"},
        "measurement": {"@default": name, name: {
            "@orgui_schema_version": 4, "@NX_class": "NXdata",
            "@signal": "croibg", "@axes": "s",
            ">croibg": "counters/croibg", ">s": "trajectory/s",
            "trajectory": {"s": [1.]},
            "counters": {"croibg": [5.], "croibg_errors": [1.]},
        }},
    }}


@pytest.mark.parametrize("kind", ["stationary", "rocking"])
@pytest.mark.parametrize("codec", ["gzip", "blosc"])
def test_measurement_filters_only_numeric_arrays(tmp_path, kind, codec, monkeypatch):
    """Both publishers preserve string metadata and filter numeric counters."""
    from orgui.app.database import _publish_stationary
    from orgui.app.rocking_counters import save_rocking_reduction

    compression = (
        pytest.importorskip("hdf5plugin").Blosc() if codec == "blosc" else codec
    )
    filter_id = compression.filter_id if codec == "blosc" else h5py.h5z.FILTER_DEFLATE
    filename = tmp_path / "measurement.h5"
    mapping = _stationary("result")
    result = mapping["scan"]["measurement"]["result"]
    labels = ["exposure", "monitor_μ"]
    result["normalization"] = {
        "components": np.asarray(labels, dtype=h5py.string_dtype()),
        "components@role": "sources",
        "source_paths": ["../../auxillary/" + label for label in labels],
    }
    # Enforce the boundary before invoking any native filter during this test.
    create = h5py.Group.create_dataset

    def _check_filter(group, name, *args, **kwargs):
        if kwargs.get("compression") is not None:
            assert np.asarray(kwargs["data"]).dtype.kind in "biufc"
        return create(group, name, *args, **kwargs)

    monkeypatch.setattr(h5py.Group, "create_dataset", _check_filter)
    with h5py.File(filename, "w") as file:
        if kind == "stationary":
            _publish_stationary(file, mapping, compression)
        else:
            save_rocking_reduction(
                SimpleNamespace(compression=compression), file.create_group("scan"),
                "result", result,
            )
    with h5py.File(filename) as file:
        saved = file["scan/measurement/result"]
        for name in ("components", "source_paths"):
            ds = saved["normalization/" + name]
            assert ds.id.get_create_plist().get_nfilters() == 0
            assert h5py.check_string_dtype(ds.dtype).length is None
            np.testing.assert_array_equal(ds.asstr()[:], result["normalization"][name])
        assert saved["normalization/components"].attrs["role"] == "sources"
        signal = saved["croibg"]
        assert signal.id == saved["counters/croibg"].id
        assert signal.id.get_create_plist().get_filter(0)[0] == filter_id
        np.testing.assert_array_equal(signal[:], [5.0])


def test_stationary_publication_is_atomic_and_updates_default(database, monkeypatch):
    file = database.nxfile
    scan = file.create_group("scan")
    scan["auxillary/ic"] = 5.
    scan["auxillary/ic"].attrs["description"] = "ion chamber"
    create = h5py.Group.create_dataset

    def fail_errors(group, name, *args, **kwargs):
        if str(name).endswith("croibg_errors"):
            raise OSError("injected write failure")
        return create(group, name, *args, **kwargs)

    with monkeypatch.context() as patch:
        patch.setattr(h5py.Group, "create_dataset", fail_errors)
        with pytest.raises((OSError, ValueError)):
            database.add_nxdict(_stationary("first"))
    assert "measurement" not in scan
    assert scan["auxillary/ic"].shape == ()
    assert "_orgui_integration_work" not in file
    flush = file.flush

    def fail_public_link():
        if "measurement/first" in scan:
            raise OSError("injected stationary commit failure")
        return flush()

    with monkeypatch.context() as patch:
        patch.setattr(file, "flush", fail_public_link)
        with pytest.raises(OSError, match="stationary commit"):
            database.add_nxdict(_stationary("first"))
    assert "measurement" not in scan
    assert scan["auxillary/ic"].shape == ()
    assert "default" not in scan.attrs
    assert "_orgui_integration_work" not in file
    database.add_nxdict(_stationary("first"))
    np.testing.assert_equal(scan["auxillary/ic"][()], [5., 5., 5.])
    assert scan["auxillary/ic"].attrs["description"] == "ion chamber"
    assert scan["auxillary/ic"].attrs["units"] == "adu"
    database.add_nxdict(_stationary("second"))
    measurement = scan["measurement"]
    assert measurement.attrs["default"] == "second"
    database.delete_node(measurement["second"])
    assert measurement.attrs["default"] == "first"
    database.delete_node(measurement["first"])
    assert "default" not in measurement.attrs
    missing_branch = _stationary("survivor")
    missing_branch["scan"]["measurement"]["@default"] = "masked"
    database.add_nxdict(missing_branch)
    assert measurement.attrs["default"] == "survivor"


def test_dense_publication_rolls_back_flush_and_can_retry(database, monkeypatch):
    from orgui.app.database import RockingBatchWriter

    file = database.nxfile
    scan = file.create_group("scan")
    scan["auxillary/ic"] = 5.
    scan.create_group("measurement/old")
    scan["measurement"].attrs["default"] = "old"
    writer = RockingBatchWriter(database, 3, 1)
    writer.group["committed_frames"][:] = True
    writer.append_tile("new", {"rois": {"croibg": [[1., 2., 3.]]}})
    metadata = {"scan": {"auxillary": {"ic": [5., 5., 5.]}, "measurement": {}}}
    original_flush = file.flush

    def fail_new_result():
        if "measurement/new" in scan:
            raise OSError("injected last flush")
        return original_flush()

    with monkeypatch.context() as patch:
        patch.setattr(file, "flush", fail_new_result)
        with pytest.raises(OSError, match="last flush"):
            writer.publish("scan", "new", scan_metadata=metadata)
    assert database.isOpen()
    assert not writer.published
    assert set(scan["measurement"]) == {"old"}
    assert scan["measurement"].attrs["default"] == "old"
    assert scan["auxillary/ic"].shape == ()
    writer.publish("scan", "new", scan_metadata=metadata)
    writer.close()
    assert scan["measurement"].attrs["default"] == "new"
    np.testing.assert_equal(scan["auxillary/ic"][()], [5., 5., 5.])
