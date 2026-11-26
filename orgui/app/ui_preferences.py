"""Versioned, per-user preferences for the graphical interface."""

from dataclasses import replace

from silx.gui import qt


ORGANIZATION_NAME = "orSXRD_Soft"
APPLICATION_NAME = "orGUI"
STYLE_KEY = "ui/v1/style"
OPENGL_KEY = "ui/v1/opengl"
ROI_MEMORY_KEY = "integration/v1/roi_memory_mib"


def install_roi_memory_action(menu, window, settings=None):
    """Add the global ROI RAM limit to the Config menu and restore its saved value.

    The setting is a per-job limit in MiB shared by all rocking lines and
    workers. Preserve other batch options supplied by scripts.
    """
    from .scan_integration import BatchOptions

    settings = settings if settings is not None else qt.QSettings()

    def apply_limit(value):
        for target in (window, window.roPkIntegrTab):
            options = getattr(target, "rocking_batch_options", None) or BatchOptions()
            target.rocking_batch_options = replace(options, memory_mib=value)

    max_mib = 2**31 - 1  # QInputDialog's upper bound is a signed Qt int.
    if settings.contains(ROI_MEMORY_KEY):
        try:
            saved = int(settings.value(ROI_MEMORY_KEY))
        except (TypeError, ValueError, OverflowError):
            saved = 0
        if 1 <= saved <= max_mib:
            apply_limit(saved)

    def edit_limit():
        # GUI-only: invoked from the Config menu.
        options = getattr(window, "rocking_batch_options", None) or BatchOptions()
        value, accepted = qt.QInputDialog.getInt(
            window, "ROI integration RAM limit",
            "Shared by all lines, counters and workers in one job.\n"
            "ROI integration &RAM limit (MiB)",
            min(max_mib, max(1, round(options.memory_mib))), 1, max_mib,
        )
        if accepted:
            apply_limit(value)
            settings.setValue(ROI_MEMORY_KEY, value)

    action = menu.addAction("ROI integration &RAM limit…")
    action.triggered.connect(edit_limit)
    return action


def configure_application_identity(application):
    """Configure the portable QSettings identity for an application."""
    application.setOrganizationName(ORGANIZATION_NAME)
    application.setApplicationName(APPLICATION_NAME)


def apply_saved_ui_preferences(
    application, force_opengl=False, settings=None, *, force_matplotlib=False
):
    """Apply saved GUI preferences before the main window is constructed.

    :param QApplication application: Qt application receiving the widget style.
    :param bool force_opengl: Whether a command-line request overrides the
        saved OpenGL preference for this launch.
    :param QSettings settings: Optional settings store, used by tests.
    :param bool force_matplotlib: Disable OpenGL for this launch without changing
        the saved preference. Takes precedence over ``force_opengl``.
    :returns: Whether newly constructed plots should use OpenGL.
    :rtype: bool
    """
    settings = settings if settings is not None else qt.QSettings()
    style_name = settings.value(STYLE_KEY, "", type=str)
    if style_name:
        style = qt.QStyleFactory.create(style_name)
        if style is not None:
            application.setStyle(style)

    if force_matplotlib:
        return False
    return force_opengl or settings.value(OPENGL_KEY, False, type=bool)
