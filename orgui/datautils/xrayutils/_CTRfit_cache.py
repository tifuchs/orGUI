"""Fit-scoped resources for kinematic, DWBA and XRR evaluations."""

from collections import OrderedDict
from contextlib import ExitStack, contextmanager
from contextvars import ContextVar
from operator import index
from threading import Lock
from weakref import WeakKeyDictionary, WeakSet

import numpy as np

from ._CTRslabs import slab_skipping
from ._CTRthreads import ctr_threads, get_ctr_threads, use_prepared_form_factors

try:
    # The existing native buffer binding is independent of reconstruction state.
    from ._reciprocal_reconstruction_cpp import xxh3_128 as _digest
except ImportError:
    from hashlib import sha256

    def _digest(buffer):
        return sha256(buffer).digest()


_fit_cache = ContextVar("orgui_ctr_fit_cache", default=None)
_dwba_factors = ContextVar("orgui_ctr_dwba_factors", default=None)
_dwba_fields = ContextVar("orgui_ctr_dwba_fields", default=None)
_rod_batch = ContextVar("orgui_ctr_rod_batch", default=None)
_material_grid = ContextVar("orgui_ctr_material_grid", default=None)
_MIB = 1024**2
_DWBA_DEFAULT_BYTES = 32 * _MIB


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
        self.hits = self.misses = self.evictions = self.oversized = 0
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
                self.hits += 1
                self.entries.move_to_end(key)
                return self.entries[key].copy()
            self.misses += 1
        result = compute(*args)
        size = max(1, result.nbytes)
        if self.capacity is None or size <= self.capacity:
            with self.lock:
                if key not in self.entries:
                    while (self.capacity is not None
                           and self.size + size > self.capacity):
                        _, old = self.entries.popitem(last=False)
                        self.size -= max(1, old.nbytes)
                        self.evictions += 1
                    self.entries[key] = result.copy()
                    self.size += size
        else:
            with self.lock:
                self.oversized += 1
        return result


def estimate_ctr_cache_bytes(reflections, atoms, *, rods=1, amplitudes=3):
    """Suggest fit-cache budgets for two evaluations, rounded up to whole MiB.

    :param int reflections: Total evaluated points across all rods, including
        any additional resolution nodes. Count a recurring grid once.
    :param int atoms: Explicit atom sites including film repeats and the bulk
        motif. Used as a proxy for distinct scattering rows per occupied
        medium, summed over media. If known, use that sum for a closer estimate.
    :param int rods: Number of separate grids sharing those points.
    :param int amplitudes: Kinematic complex arrays retained per grid and
        trial. Three is typical of the example substrate and film.
    :returns: Byte limits suitable for ``ctr_fitting(**limits)``.
    :raises ValueError: If a count is nonpositive or rods exceed reflections.

    Kinematic amplitudes cost 16 bytes per point per array. For layered DWBA
    assume one medium per row, two distinct complex factor vectors per row,
    and varying incident and exit angles. Repeated sites can share vectors.
    Separate optical states, additional bulk repeats or four distinct wave
    grids can require more. Check actual residency with ``ctr_fitting_info()``.
    Process caches, prepared kinematic tables and solver scratch are separate.
    """
    points, sites, grids, arrays = map(index, (reflections, atoms, rods, amplitudes))
    if min(points, sites, grids, arrays) <= 0 or grids > points:
        raise ValueError("Counts must be positive with rods <= reflections")

    def _budget(size):
        return (2 * size + _MIB - 1) // _MIB * _MIB

    # Native 64-bit key: three sizes, Qxy and two field maps, then each
    # medium's ID/count, two complex kz arrays and a 13-double factor row.
    key = 24 * grids + 32 * points + sites * (120 * grids + 32 * points)
    # Four shared pointers per row, with opposite channels sharing payloads.
    factors = sites * (64 * grids + 32 * points)
    return {
        "max_cache_bytes": _budget(16 * points * arrays),
        "dwba_cache_bytes": _budget(key + factors),
    }


def _validate_field_capacity(capacity):
    if (isinstance(capacity, (bool, np.bool_))
            or not isinstance(capacity, (int, np.integer))
            or capacity < 1):
        raise ValueError("Field cache capacity must be a positive integer.")
    return int(capacity)


class _FieldScope:
    """Track field work without keeping temporary domain crystals alive."""

    def __init__(self, capacity):
        self.capacity = capacity
        self.states = WeakSet()
        self.hits = self.misses = self.evictions = 0

    def statistics(self):
        """Count a cache shared by several domain states only once."""
        caches = {id(s._field_cache): s._field_cache for s in self.states}
        capacity = self.capacity
        if capacity is None:
            limits = {s._field_cache_capacity for s in self.states}
            if len(limits) == 1:
                capacity = limits.pop()
        return dict(hits=self.hits, misses=self.misses, evictions=self.evictions,
                    entries=sum(map(len, caches.values())), capacity=capacity)


@contextmanager
def _field_scope(capacity):
    parent = _dwba_fields.get()
    if capacity is None and parent is not None:
        capacity = parent.capacity
    fields = _FieldScope(capacity)
    token = _dwba_fields.set(fields)
    try:
        yield
    finally:
        _dwba_fields.reset(token)
        if capacity is not None:
            for state in fields.states:
                # The outer scope must also restore crystals first used here.
                if parent is not None:
                    parent.states.add(state)
                state._trim_field_cache(state._effective_field_capacity())


def ctr_fitting_info(*, since=None):
    """Report the current native thread limit and fit-local cache statistics.

    The ``kinematic`` and ``dwba`` entries are None for disabled caches.
    Otherwise they report hits, misses, evictions, oversized results, entries,
    resident bytes and budget bytes. DWBA counts tables per native request.
    Each table is charged for its key and the unique factor vectors it pins.
    The ``dwba_fields`` entry counts field hits and misses by distinct angle
    across crystals used in this context. ``entries`` sums live field caches.
    ``capacity`` is the per-cache entry limit or ``None`` when unknown or mixed.
    Prepared scans can bypass field lookups. Outside a fit this entry is None.

    :param since: Optional earlier snapshot from this context. Only the two
        flags are relative to that snapshot. Counts remain cumulative.
    :returns: Statistics per enabled cache. ``cache_miss`` flags any lookup
        that required computation or a lower-level lookup. ``capacity_limited``
        flags eviction or a result too large to retain. Repeat an unchanged
        evaluation after warm-up to distinguish capacity misses from changes
        to the model. Without a snapshot both flags cover the whole context.
    """
    cache = _fit_cache.get()
    kinematic = None
    if cache is not None:
        with cache.lock:
            kinematic = dict(
                hits=cache.hits, misses=cache.misses, evictions=cache.evictions,
                oversized=cache.oversized, entries=len(cache.entries),
                resident_bytes=cache.size, budget_bytes=cache.capacity,
            )
    factors = _dwba_factors.get()
    fields = _dwba_fields.get()
    info = dict(threads=get_ctr_threads(), kinematic=kinematic,
                dwba=None if factors is None else factors.statistics(),
                dwba_fields=None if fields is None else fields.statistics())
    for name in ("kinematic", "dwba", "dwba_fields"):
        stats = info[name]
        if stats is None:
            continue
        baseline = since[name] if since is not None else {}
        if baseline is None or any(
            stats.get(k, 0) < baseline.get(k, 0)
            for k in ("hits", "misses", "evictions", "oversized")
        ):
            raise ValueError("Use an earlier snapshot from this fitting context")
        stats["cache_miss"] = stats["misses"] > baseline.get("misses", 0)
        stats["capacity_limited"] = any(
            stats.get(k, 0) > baseline.get(k, 0) for k in ("evictions", "oversized")
        )
    return info


@contextmanager
def ctr_fitting(threads=None, *, force=False, max_cache_bytes=256 * 1024**2,
                dwba_cache_bytes=None, dwba_field_cache_capacity=None,
                form_factors=(), slab_skip_rtol=None):
    """Set cache budgets, optical tolerance and native threads for a fit.

    Use one context around ``opt.prepareFit()`` and the minimizer. The
    optimizer opens and closes a fresh DWBA batch for each evaluation
    and reuses the XRR structural profile while it remains valid. Both
    work with the default arguments and outside this context.

    :param threads:
        Native thread limit including the caller. ``None`` inherits the
        current setting (normally one). Use ``1`` for serial execution,
        ``0`` for automatic selection or a positive integer for a limit.
    :type threads: int or None
    :param bool force:
        With ``False`` (default), the scheduler can use fewer workers on
        small scans. ``True`` requests one contiguous range per worker and
        requires a positive effective thread limit. The hardware and
        number of independent points still limit the team.
    :param max_cache_bytes:
        Byte budget for kinematic component amplitudes. The default is
        256 MiB. The least recently used arrays are evicted first.
        Use ``0`` to disable this cache or ``None`` for no limit.
    :type max_cache_bytes: int or None
    :param dwba_cache_bytes:
        Byte budget for layered DWBA form-factor tables across trials.
        The default ``None`` allows 32 MiB when the native extension supports
        these tables. Memory grows on demand. Set ``0`` to disable the tables
        while keeping automatic batching, fields and the process cache.
    :type dwba_cache_bytes: int or None
    :param dwba_field_cache_capacity:
        Positive entry limit for each DWBA electric-field cache. ``None``
        inherits the enclosing limit or each crystal's setting (initially
        16,384 entries). On exit the previous limit applies again and
        excess entries are discarded. Evicted fields are not restored.
        This works independently of ``dwba_cache_bytes``.
    :type dwba_field_cache_capacity: int or None
    :param form_factors:
        Iterable of kinematic tables prepared with
        :meth:`~orgui.datautils.xrayutils.CTRuc.UnitCell.prepare_form_factors`.
        The default ``()`` adds no tables. For one table, pass ``(table,)``.
        DWBA computes its own factors from the live wavevectors.
    :param slab_skip_rtol:
        Relative tolerance for merging adjacent DWBA and XRR slabs.
        ``None`` inherits the surrounding tolerance (normally zero).
        ``0`` merges only identical optical media. A positive value
        allows differences in both delta and beta and can change the
        predicted intensity.
    :type slab_skip_rtol: float or None
    :returns:
        A context manager that yields ``None``. Nested contexts have
        independent fit caches. Read :func:`~orgui.datautils.xrayutils.ctr_fitting_info`
        before exit to inspect the current caches.
    :raises ValueError:
        For negative budgets, invalid field capacity or thread limit,
        forced automatic scheduling or a negative or nonfinite optical tolerance.
    :raises RuntimeError:
        If the requested form-factor tables require unavailable native support.
    """
    capacity = None if max_cache_bytes is None else index(max_cache_bytes)
    if capacity is not None and capacity < 0:
        raise ValueError("max_cache_bytes must be nonnegative or None")
    from ._CTRnative import _CTRcalc_cpp

    supported = hasattr(_CTRcalc_cpp, "_DWBAFactorCache")
    if dwba_cache_bytes is None:
        dwba_cache_bytes = _DWBA_DEFAULT_BYTES if supported else 0
    dwba_budget = index(dwba_cache_bytes)
    if dwba_budget < 0:
        raise ValueError("dwba_cache_bytes must be nonnegative")
    if dwba_field_cache_capacity is not None:
        dwba_field_cache_capacity = _validate_field_capacity(dwba_field_cache_capacity)
    factors = None
    if dwba_budget:
        if not supported:
            raise RuntimeError(
                "DWBA fit tables require the updated native CTR extension"
            )
        factors = _CTRcalc_cpp._DWBAFactorCache(dwba_budget)
    if force and threads is None:
        threads = get_ctr_threads()
    with ExitStack() as stack:
        if threads is not None:
            stack.enter_context(ctr_threads(threads, force=force))
        if slab_skip_rtol is not None:
            stack.enter_context(slab_skipping(slab_skip_rtol))
        tables = tuple(form_factors)
        if tables:
            stack.enter_context(use_prepared_form_factors(*tables))
        token = _fit_cache.set(_AmplitudeCache(capacity) if capacity != 0 else None)
        stack.callback(_fit_cache.reset, token)
        stack.callback(_dwba_factors.reset, _dwba_factors.set(factors))
        stack.enter_context(_field_scope(dwba_field_cache_capacity))
        yield
