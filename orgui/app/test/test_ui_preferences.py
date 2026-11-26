"""Tests for versioned portable GUI preferences."""

from silx.gui import qt

from orgui.app.ui_preferences import (
    APPLICATION_NAME,
    OPENGL_KEY,
    ORGANIZATION_NAME,
    ROI_MEMORY_KEY,
    STYLE_KEY,
    apply_saved_ui_preferences,
    configure_application_identity,
    install_roi_memory_action,
)


def _settings(tmp_path):
    return qt.QSettings(str(tmp_path / "preferences.ini"), qt.QSettings.IniFormat)


def test_global_roi_limit_preserves_other_options(tmp_path, monkeypatch):
    """Keyboard menu action applies one budget across extraction and reduction."""
    from types import SimpleNamespace
    from orgui.app.scan_integration import BatchOptions

    app = qt.QApplication.instance() or qt.QApplication([])
    window = qt.QMainWindow()
    window.roPkIntegrTab = SimpleNamespace()
    window.rocking_batch_options = BatchOptions(curves=3)
    settings = _settings(tmp_path)
    settings.setValue(ROI_MEMORY_KEY, 1024)
    menu = window.menuBar().addMenu("&Config")
    action = install_roi_memory_action(menu, window, settings)
    assert action in menu.actions() and "&" in action.text()
    assert window.rocking_batch_options == BatchOptions(curves=3, memory_mib=1024)
    assert window.roPkIntegrTab.rocking_batch_options.memory_mib == 1024

    answers = iter([(512, False), (4096, True)])
    monkeypatch.setattr(qt.QInputDialog, "getInt", lambda *a: next(answers))
    action.trigger()
    assert window.rocking_batch_options.memory_mib == 1024
    action.trigger()
    assert window.rocking_batch_options == BatchOptions(curves=3, memory_mib=4096)
    assert window.roPkIntegrTab.rocking_batch_options.memory_mib == 4096
    assert settings.value(ROI_MEMORY_KEY, type=int) == 4096
    window.deleteLater()
    app.sendPostedEvents(window, qt.QEvent.DeferredDelete)


def test_configure_application_identity_uses_portable_names():
    """QSettings uses the stable application identity on every platform."""
    application = qt.QApplication.instance() or qt.QApplication([])

    configure_application_identity(application)

    assert application.organizationName() == ORGANIZATION_NAME
    assert application.applicationName() == APPLICATION_NAME


def test_saved_preferences_apply_valid_style_and_opengl(tmp_path):
    """Saved versioned values configure startup before plots are created."""
    application = qt.QApplication.instance() or qt.QApplication([])
    original_style = application.style().objectName()
    settings = _settings(tmp_path)
    style = next(iter(qt.QStyleFactory.keys()))
    settings.setValue(STYLE_KEY, style)
    settings.setValue(OPENGL_KEY, True)

    assert apply_saved_ui_preferences(application, settings=settings) is True
    assert application.style().objectName().lower() == style.lower()

    application.setStyle(qt.QStyleFactory.create(original_style))


def test_invalid_or_missing_preferences_leave_defaults_unchanged(tmp_path):
    """Unknown styles and absent backend settings safely retain defaults."""
    application = qt.QApplication.instance() or qt.QApplication([])
    original_style = application.style().objectName()
    settings = _settings(tmp_path)
    settings.setValue(STYLE_KEY, "not-an-installed-style")

    assert apply_saved_ui_preferences(application, settings=settings) is False
    assert application.style().objectName() == original_style


def test_opengl_command_line_override_wins_over_saved_choice(tmp_path):
    """The explicit command-line OpenGL request overrides a saved false value."""
    application = qt.QApplication.instance() or qt.QApplication([])
    settings = _settings(tmp_path)
    settings.setValue(OPENGL_KEY, False)

    assert apply_saved_ui_preferences(application, settings=settings) is False
    assert apply_saved_ui_preferences(
        application, force_opengl=True, settings=settings
    ) is True


def test_matplotlib_override_leaves_saved_opengl_preference_intact(tmp_path):
    """A recovery launch bypasses saved OpenGL without rewriting preferences."""
    application = qt.QApplication.instance() or qt.QApplication([])
    settings = _settings(tmp_path)
    settings.setValue(OPENGL_KEY, True)

    assert apply_saved_ui_preferences(
        application, force_matplotlib=True, settings=settings
    ) is False
    assert settings.value(OPENGL_KEY, False, type=bool) is True
    assert apply_saved_ui_preferences(application, settings=settings) is True
