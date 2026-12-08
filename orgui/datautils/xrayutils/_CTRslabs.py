"""Shared optical slab resolution in angstroms."""

from contextlib import contextmanager
from contextvars import ContextVar
import math

import numpy as np

_NODES, _WEIGHTS = np.polynomial.legendre.leggauss(8)
_MEAN_WEIGHTS = _WEIGHTS / 2

_DEFAULT_SLAB_SIZE = 0.25
_default_slab_size = _DEFAULT_SLAB_SIZE


_skip_rtol = ContextVar("ctr_slab_skip_rtol", default=0.0)


def _slab_rtol(value=None):
    if value is None:
        return _skip_rtol.get()
    value = float(value)
    if not math.isfinite(value) or value < 0.0:
        raise ValueError("slab_skip_rtol must be finite and nonnegative")
    return value


@contextmanager
def slab_skipping(rtol):
    """Set the relative slab-merging tolerance for XRR and DWBA in this context.

    Compare delta and beta separately against the last retained finite slab.
    Zero (the default) merges identical indices only. The tolerance controls
    optical contrast, not the error in the calculated scattering amplitude.
    """
    token = _skip_rtol.set(_slab_rtol(rtol))
    try:
        yield
    finally:
        _skip_rtol.reset(token)


def _width(value):
    size = float(value)
    if not math.isfinite(size) or size <= 0:
        raise ValueError("Optical slab size must be positive and finite (Å)")
    return size


def get_default_slab_size():
    """Return the process-wide target width for smooth optical profiles (Å)."""
    return _default_slab_size


def set_default_slab_size(size):
    """Set the target width in Å for crystals without a resolution override."""
    global _default_slab_size
    _default_slab_size = _width(size)

def _slab_edges(boundaries, size):
    """Subdivide finite intervals while preserving every supplied interface."""
    boundaries = np.asarray(boundaries, dtype=float)
    if (boundaries.ndim != 1 or boundaries.size == 0
            or not np.all(np.isfinite(boundaries)) or np.any(np.diff(boundaries) <= 0)):
        raise ValueError("interfaces must be finite and strictly increasing")
    parts = [np.linspace(a, b, max(1, math.ceil((b - a) / size)) + 1)[:-1]
             for a, b in zip(boundaries[:-1], boundaries[1:])]
    return np.concatenate([*parts, boundaries[-1:]])


def _slab_quadrature(edges):
    """Eight-point Gauss nodes and normalized weights for each slab mean."""
    half = np.diff(edges) / 2
    return edges[:-1, None] + half[:, None] * (1 + _NODES), _MEAN_WEIGHTS
