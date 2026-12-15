"""Fit-scoped storage for kinematic amplitudes at exact numerical inputs."""

from collections import OrderedDict
from contextlib import contextmanager, nullcontext
from contextvars import ContextVar
from operator import index
from threading import Lock
from weakref import WeakKeyDictionary

import numpy as np

from ._CTRthreads import ctr_threads, get_ctr_threads

try:
    # The existing native buffer binding is independent of reconstruction state.
    from ._reciprocal_reconstruction_cpp import xxh3_128 as _digest
except ImportError:
    from hashlib import sha256

    def _digest(buffer):
        return sha256(buffer).digest()


_fit_cache = ContextVar("orgui_ctr_fit_cache", default=None)
_rod_batch = ContextVar("orgui_ctr_rod_batch", default=None)
_material_grid = ContextVar("orgui_ctr_material_grid", default=None)


@contextmanager
def _kinematic_rod_batch(model):
    """Share detached preparations only during one fixed-parameter rod loop."""
    # A user-supplied forward evaluator can update the model between rods.
    if (_fit_cache.get() is None
            or {"F", "F2", "evaluate_kinematic"}.intersection(
                getattr(model, "__dict__", {}))):
        yield
        return
    token = _rod_batch.set((model, {}))
    try:
        yield
    finally:
        _rod_batch.reset(token)


def _rod_preparations(model):
    batch = _rod_batch.get()
    return batch[1] if batch is not None and batch[0] is model else None


def _array_key(value):
    """Snapshot small numeric inputs directly and bound the cost of large keys."""
    array = np.asarray(value)
    # Most transforms and occupancies fit in a few cache lines. Keep their
    # exact bytes. Large mutable grids need a fresh content key on each call.
    if array.nbytes <= 256:
        content = array.tobytes()
    else:
        content = _digest(np.ascontiguousarray(array).view(np.uint8))
    return array.shape, array.dtype.str, content


def _fingerprint(*values):
    """Return an ordered, hashable snapshot of the numerical inputs."""
    return tuple(map(_array_key, values))


def _grid_fingerprint(h, k, ell):
    grid = _material_grid.get()
    if grid is not None and h is grid[0] and k is grid[1] and ell is grid[2]:
        return grid[3]
    return _fingerprint(h, k, ell)


@contextmanager
def _native_material_grid(h, k, ell):
    """Share one HKL signature inside a synchronous native component sum."""
    signature = _grid_fingerprint(h, k, ell)
    token = _material_grid.set((h, k, ell, signature))
    try:
        yield signature
    finally:
        _material_grid.reset(token)


class _AmplitudeCache:
    def __init__(self, capacity):
        self.capacity = capacity
        self.entries = OrderedDict()
        self._last_material = WeakKeyDictionary()
        self.size = 0
        self.lock = Lock()

    def _prefer_batch(self, owner, states):
        """Keep cell-level reuse when at least half the cells stay fixed."""
        with self.lock:
            previous, batch = self._last_material.get(owner, ((), True))
            if previous != states:
                # Compare consecutive structures, not consecutive rods. This
                # only selects a kernel. Cache hits still require complete keys.
                unchanged = sum(a == b for a, b in zip(previous, states))
                batch = 2 * unchanged < len(states)
                self._last_material[owner] = states, batch
            return batch

    def evaluate(self, key, compute, *args):
        """Return a caller-owned amplitude and retain only successful results."""
        with self.lock:
            if key in self.entries:
                self.entries.move_to_end(key)
                return self.entries[key].copy()
        result = compute(*args)
        size = max(1, result.nbytes)
        if self.capacity is None or size <= self.capacity:
            with self.lock:
                if key not in self.entries:
                    while (self.capacity is not None
                           and self.size + size > self.capacity):
                        _, old = self.entries.popitem(last=False)
                        self.size -= max(1, old.nbytes)
                    self.entries[key] = result.copy()
                    self.size += size
        return result


@contextmanager
def ctr_fitting(threads=None, *, force=False, max_cache_bytes=256 * 1024**2):
    """Reuse kinematic structure factors across evaluations in one fitting context.

    Place the complete fit inside the context. Cached amplitudes are matched
    by the actual component structure and evaluated HKL in r.l.u., including
    changes made in place. Nested contexts have independent caches.

    :param threads: Optional native thread limit with the semantics of
        :func:`ctr_threads`. Omit to inherit the effective thread setting.
    :param bool force: Use the forced scheduling policy of :func:`ctr_threads`.
    :param max_cache_bytes: Maximum retained amplitude-array bytes. Least
        recently used entries are evicted first. Pass None for an unlimited
        cache or zero for thread control alone.
    """
    capacity = None if max_cache_bytes is None else index(max_cache_bytes)
    if capacity is not None and capacity < 0:
        raise ValueError("max_cache_bytes must be nonnegative or None")
    if force and threads is None:
        threads = get_ctr_threads()
    policy = ctr_threads(threads, force=force) if threads is not None else nullcontext()
    with policy:
        token = _fit_cache.set(_AmplitudeCache(capacity) if capacity != 0 else None)
        try:
            yield
        finally:
            _fit_cache.reset(token)
