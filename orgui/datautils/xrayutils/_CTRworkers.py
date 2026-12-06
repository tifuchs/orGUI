"""Worker limits shared by native CTR kernels, independent of model imports."""

from contextlib import contextmanager
from contextvars import ContextVar
import operator
import os
import struct


_MAX_WORKERS = (1 << (8 * struct.calcsize("i") - 1)) - 1
_context_workers = ContextVar("orgui_ctr_workers", default=None)
_default_workers = None


def _worker_count(value):
    workers = operator.index(value)
    if not 0 <= workers <= _MAX_WORKERS:
        raise ValueError(f"workers must be between 0 and {_MAX_WORKERS}")
    return workers


def get_ctr_workers():
    """Return the effective per-call worker limit, including the calling thread.

    In descending priority, the sources are the current context, the process
    default, and the ORGUI_CTR_WORKERS environment variable. With no setting,
    return 0 so each parallel kernel can choose workers for its workload.
    """
    workers = _context_workers.get()
    if workers is not None:
        return workers
    workers = _default_workers
    if workers is not None:
        return workers
    value = os.environ.get("ORGUI_CTR_WORKERS")
    if value is None:
        return 0
    try:
        return _worker_count(int(value))
    except ValueError as exc:
        raise ValueError(
            f"ORGUI_CTR_WORKERS must be an integer between 0 and {_MAX_WORKERS}"
        ) from exc


def set_default_ctr_workers(workers):
    """Set the process-wide limit for subsequent threaded CTR calculations.

    Pass 1 for serial execution, 0 for automatic selection, or None to
    restore the environment default. Active context overrides still apply.
    """
    global _default_workers
    _default_workers = None if workers is None else _worker_count(workers)


@contextmanager
def ctr_workers(workers):
    """Override the native CTR worker limit in the current execution context.

    Use around a fit or calculation. Positive limits include the calling
    thread. Use 0 to request automatic selection even with a fixed default.
    Nested contexts restore the enclosing setting, including on exceptions.
    """
    token = _context_workers.set(_worker_count(workers))
    try:
        yield
    finally:
        _context_workers.reset(token)
