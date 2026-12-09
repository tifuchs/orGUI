"""Thread limits shared by native CTR kernels, independent of model imports."""

from contextlib import contextmanager
from contextvars import ContextVar
import operator
import os
import struct
from threading import local


_MAX_THREADS = (1 << (8 * struct.calcsize("i") - 1)) - 1
_context_threads = ContextVar("orgui_ctr_threads", default=None)
_factor_tables = ContextVar("orgui_kinematic_factor_tables", default=())
_default_threads = None


def _thread_count(value):
    threads = operator.index(value)
    if not 0 <= threads <= _MAX_THREADS:
        raise ValueError(f"threads must be between 0 and {_MAX_THREADS}")
    return threads


def get_ctr_threads():
    """Return the effective per-call thread limit, including the calling thread.

    In descending priority, the sources are the current context, the process
    default, and the ORGUI_CTR_THREADS environment variable. With no setting,
    return 1 for serial execution. An explicit 0 requests automatic selection.
    """
    override = _context_threads.get()
    if override is not None:
        return override[0]
    threads = _default_threads
    if threads is not None:
        return threads
    value = os.environ.get("ORGUI_CTR_THREADS")
    if value is None:
        return 1
    try:
        return _thread_count(int(value))
    except ValueError as exc:
        raise ValueError(
            f"ORGUI_CTR_THREADS must be an integer between 0 and {_MAX_THREADS}"
        ) from exc


def _thread_settings(requested=None):
    override = _context_threads.get()
    threads = get_ctr_threads() if requested is None else requested
    if override is None or threads == 1:
        return threads, False, None
    _, force, callers = override
    team = getattr(callers, "team", None)
    if team is None or (os.name == "posix" and not team.in_current_process):
        from ._CTRnative import _CTRcalc_cpp

        team = callers.team = _CTRcalc_cpp._CTRWorkerTeam()
    return threads, force and threads > 0, team


def _kinematic_settings():
    return _thread_settings(), _factor_tables.get()


@contextmanager
def use_prepared_form_factors(*tables):
    """Share prepared form factors for kinematic calls in this context.

    :param tables: Immutable tables returned by UnitCell.prepare_form_factors.
    """
    from ._CTRnative import _CTRcalc_cpp

    if _CTRcalc_cpp is None:
        raise RuntimeError("Prepared form factors require the native CTR extension")
    if not all(isinstance(table, _CTRcalc_cpp._KinematicFactors) for table in tables):
        raise TypeError("Expected tables returned by UnitCell.prepare_form_factors")
    token = _factor_tables.set(tables + _factor_tables.get())
    try:
        yield
    finally:
        _factor_tables.reset(token)


def set_default_ctr_threads(threads):
    """Set the process-wide limit for subsequent threaded CTR calculations.

    Pass 1 for serial execution, 0 for automatic selection, or None to
    restore the environment default. Active context overrides still apply.
    """
    global _default_threads
    _default_threads = None if threads is None else _thread_count(threads)


@contextmanager
def ctr_threads(threads, *, force=False):
    """Override the native CTR thread limit in the current execution context.

    Use around a fit or calculation. Positive limits include the calling
    thread. Use 0 to request automatic selection even with a fixed default.
    Nested contexts restore the enclosing setting, including on exceptions.
    Keep the context open across fit iterations to reuse native helpers.

    :param bool force:
        Assign one contiguous scan range to each distinct native thread in
        kinematic, DWBA and XRR kernels. This bypasses the kinematic small-work
        cutoff. The point count and hardware thread count still cap the team.
    """
    threads = _thread_count(threads)
    if force and threads == 0:
        raise ValueError("force=True requires a positive thread count")
    # Copied contexts can run concurrently on different Python threads.
    # Each caller owns its team, and nested limits reuse the outer team's helpers.
    enclosing = _context_threads.get()
    callers = local() if enclosing is None else enclosing[2]
    token = _context_threads.set((threads, bool(force), callers))
    try:
        yield
    finally:
        _context_threads.reset(token)
