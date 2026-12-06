"""Thread limits shared by native CTR kernels, independent of model imports."""

from contextlib import contextmanager
from contextvars import ContextVar
import operator
import os
import struct


_MAX_THREADS = (1 << (8 * struct.calcsize("i") - 1)) - 1
_context_threads = ContextVar("orgui_ctr_threads", default=None)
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
    threads = _context_threads.get()
    if threads is not None:
        return threads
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


def set_default_ctr_threads(threads):
    """Set the process-wide limit for subsequent threaded CTR calculations.

    Pass 1 for serial execution, 0 for automatic selection, or None to
    restore the environment default. Active context overrides still apply.
    """
    global _default_threads
    _default_threads = None if threads is None else _thread_count(threads)


@contextmanager
def ctr_threads(threads):
    """Override the native CTR thread limit in the current execution context.

    Use around a fit or calculation. Positive limits include the calling
    thread. Use 0 to request automatic selection even with a fixed default.
    Nested contexts restore the enclosing setting, including on exceptions.
    """
    token = _context_threads.set(_thread_count(threads))
    try:
        yield
    finally:
        _context_threads.reset(token)
