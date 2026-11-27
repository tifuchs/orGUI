"""Frame scheduling and allocation planning for peak-window rocking scans."""

from dataclasses import dataclass
from operator import index

import numpy as np


def rocking_schedule_prepare_bytes(frame_count, roi_count):
    """Bound scheduler-owned numeric storage during preparation, in bytes.

    Includes float64 input conversions, masks, stable sorting, searches and
    packed offsets. Call before allocating geometry if it shares the budget.
    The caller accounts separately for its own source arrays and geometry.
    """
    frame_count, roi_count = index(frame_count), index(roi_count)
    if min(frame_count, roi_count) < 0:
        raise ValueError("Frame and ROI counts must be nonnegative")
    return 112 * frame_count + 64 * roi_count + 8


@dataclass(frozen=True)
class RockingSchedule:
    """Immutable numerical schedule indexed by original source frame.

    Apply `roi_order` once to geometry, line/row IDs, and original point IDs.
    For a frame's half-open interval `[first, stop)`, ranks above the end
    wrap back to rank zero. Each rank contributes one consecutive output
    slot starting at `frame_offsets[frame]`. The two resulting native slices
    refer to the same geometry. No ROI is visited twice in one frame.
    """

    roi_order: np.ndarray
    first: np.ndarray
    stop: np.ndarray
    frame_offsets: np.ndarray
    frame_ids: np.ndarray
    valid_frames: np.ndarray
    valid_peaks: np.ndarray
    max_active_rois: int

    @property
    def nbytes(self):
        """Return the bytes in the owned schedule arrays."""
        return (
            self.roi_order.nbytes
            + self.first.nbytes
            + self.stop.nbytes
            + self.frame_offsets.nbytes
            + self.frame_ids.nbytes
            + self.valid_frames.nbytes
            + self.valid_peaks.nbytes
        )


def _signed_degrees(values):
    # Preserve small angles about zero without first adding 180 degrees.
    result = np.fmod(values, 360.0)
    np.subtract(result, 360.0, where=result >= 180.0, out=result)
    np.add(result, 360.0, where=result < -180.0, out=result)
    return result


def _two_sum(a, b):
    # Error-free transformation of addition for finite IEEE 754 numbers.
    # Retain the low part when a rounded endpoint sits on a predicted peak.
    result = a + b
    recovered_b = result - a
    error = (a - (result - recovered_b)) + (b - recovered_b)
    return result, error


def _search_bound(frames, width, lower, periodic):
    with np.errstate(over="ignore", invalid="ignore", under="ignore"):
        bound, error = _two_sum(frames, -width if lower else width)
        wrapped = False
        if periodic:
            if lower:
                wrapped = (bound < -180) | ((bound == -180) & (error < 0))
                np.add(bound, 360, where=wrapped, out=bound)
            else:
                wrapped = (bound > 180) | ((bound == 180) & (error >= 0))
                np.subtract(bound, 360, where=wrapped, out=bound)
            # Subtraction of one turn is exact here. A point close to zero
            # after wrapping can now represent the low part of the sum.
            bound, error = _two_sum(bound, error)
        np.nextafter(
            bound,
            np.inf if lower else -np.inf,
            where=error > 0 if lower else error < 0,
            out=bound,
        )
    return bound, wrapped


def prepare_rocking_schedule(
    motor_deg, peak_centers_deg, half_width_deg, *, axis="th", budget_bytes=None
):
    """Prepare angle-sorted ranges and frame-major packed offsets using NumPy.

    :param motor_deg: Measured degree readbacks in source-frame order.
    :param peak_centers_deg: Predicted centers in original detector-valid ROI order.
    :param half_width_deg: Inclusive symmetric half-width in motor degrees.
    :param axis: `th` uses a 360-degree period; `mu` is a linear coordinate.
    :param budget_bytes: Optional scheduler-only preparation allowance in bytes.
    """
    width = float(half_width_deg)
    if not np.isfinite(width) or width < 0 or axis not in ("th", "mu"):
        raise ValueError("Expected a finite nonnegative half-width and a th or mu axis")
    if getattr(motor_deg, "ndim", 1) != 1 or getattr(peak_centers_deg, "ndim", 1) != 1:
        raise ValueError("Motor samples and peak centers must be one-dimensional")
    nf, nr = len(motor_deg), len(peak_centers_deg)
    prepare_bytes = rocking_schedule_prepare_bytes(nf, nr)
    if budget_bytes is not None and prepare_bytes > index(budget_bytes):
        raise MemoryError(f"Schedule preparation requires {prepare_bytes} bytes")
    if nf * nr > np.iinfo(np.int64).max:
        raise OverflowError("Packed frame offsets exceed int64 capacity")
    frames = np.asarray(motor_deg, dtype=np.float64)
    peaks = np.asarray(peak_centers_deg, dtype=np.float64)
    if frames.ndim != 1 or peaks.ndim != 1:
        raise ValueError("Motor samples and peak centers must be one-dimensional")
    valid_frames = np.isfinite(frames)
    valid_peaks = np.isfinite(peaks)
    ranks = np.flatnonzero(valid_peaks)
    finite_peaks = peaks[ranks]
    frames = np.where(valid_frames, frames, 0.0)
    if axis == "th":
        frames = _signed_degrees(frames)
        finite_peaks = _signed_degrees(finite_peaks)
    order = np.argsort(finite_peaks, kind="stable")
    sorted_peaks = finite_peaks[order]
    roi_order = ranks[order]

    if axis == "th" and width >= 180.0:
        first = np.zeros(nf, dtype=np.int64)
        stop = np.full(nf, len(order), dtype=np.int64)
    else:
        lower, low_wrap = _search_bound(frames, width, True, axis == "th")
        upper, high_wrap = _search_bound(frames, width, False, axis == "th")
        first = np.searchsorted(sorted_peaks, lower, side="left").astype(
            np.int64, copy=False
        )
        stop = np.searchsorted(sorted_peaks, upper, side="right").astype(
            np.int64, copy=False
        )
        if axis == "th":
            np.add(stop, len(order), where=low_wrap | high_wrap, out=stop)
    first[~valid_frames] = 0
    stop[~valid_frames] = 0
    counts = stop - first
    offsets = np.empty(nf + 1, dtype=np.int64)
    offsets[0] = 0
    np.cumsum(counts, out=offsets[1:])
    frame_ids = np.flatnonzero(counts)
    roi_order.flags.writeable = first.flags.writeable = stop.flags.writeable = False
    offsets.flags.writeable = frame_ids.flags.writeable = False
    valid_frames.flags.writeable = valid_peaks.flags.writeable = False
    return RockingSchedule(
        roi_order,
        first,
        stop,
        offsets,
        frame_ids,
        valid_frames,
        valid_peaks,
        int(counts.max(initial=0)),
    )


@dataclass(frozen=True)
class RockingMemoryCosts:
    """Component-declared live allocations in bytes, excluding packed counters.

    `shared_bytes` live across all phases in addition to the schedule.
    `prepare_bytes` is extra preparation workspace. Include raw, converted
    and corrected images, native scratch and queued-task overhead in
    `worker_bytes`. Bounded batches keep those allocations across writes.
    Full-scan RAM releases the worker pool before collection.
    `write_bytes` includes fixed collector and HDF5 allowances. Routing
    scales by batch frames and pairs; gather and selection by line pairs.
    `finalize_bytes` and `bytes_per_curve` cover finalization workspace
    (including complete-frame-axis temporaries). Input and output geometry
    retained for later phases belongs in shared storage.
    """

    shared_bytes: int = 0
    prepare_bytes: int = 0
    worker_bytes: int = 0
    write_bytes: int = 0
    bytes_per_batch_frame: int = 0
    bytes_per_batch_pair: int = 0
    bytes_per_line_pair: int = 0
    finalize_bytes: int = 0
    bytes_per_curve: int = 0

    def __post_init__(self):
        sizes = (
            self.shared_bytes,
            self.prepare_bytes,
            self.worker_bytes,
            self.write_bytes,
            self.bytes_per_batch_frame,
            self.bytes_per_batch_pair,
            self.bytes_per_line_pair,
            self.finalize_bytes,
            self.bytes_per_curve,
        )
        # Validation is over the fixed component contract, never over data.
        if min(map(index, sizes)) < 0:
            raise ValueError("Component byte costs must be nonnegative integers")


@dataclass(frozen=True)
class RockingMemoryPlan:
    """Reserved packed-buffer layout and peak numerical bytes by phase."""

    storage: str
    workers: int
    frame_count: int
    batch_width: int
    buffer_count: int
    buffer_capacity: int
    field_count: int
    curve_tile: int
    prepare_bytes: int
    extract_bytes: int
    write_bytes: int
    finalize_bytes: int

    @property
    def batch_starts(self):
        """Return source starts without allocating a per-batch table."""
        return (
            range(0, self.frame_count, self.batch_width) if self.workers else range(0)
        )

    def allocate_buffers(self):
        """Reserve C-contiguous float64 [buffer, packed pair, counter] storage."""
        return np.empty(
            (self.buffer_count, self.buffer_capacity, self.field_count),
            dtype=np.float64,
        )


def _batch_capacities(offsets, widths, counts):
    """Largest population of any aligned batch, including each short final batch."""
    # All widths share a flat table of their non-overlapping batch starts.
    ends = np.cumsum(counts)
    groups = ends - counts
    starts = np.arange(ends[-1], dtype=np.int64) - np.repeat(groups, counts)
    steps = np.repeat(widths, counts)
    starts *= steps
    stops = np.minimum(starts + steps, offsets.size - 1)
    sizes = offsets[stops] - offsets[starts]
    return np.maximum.reduceat(sizes, groups)


def _one_capacity(offsets, width):
    # At most one additional int64 per source frame, already covered by the
    # scheduler preparation high-water bound. The views cost no backing store.
    stops = offsets[width::width]
    pairs = stops - offsets[: stops.size * width : width]
    return max(
        int(pairs.max(initial=0)), int(offsets[-1] - offsets[stops.size * width])
    )


def plan_rocking_memory(
    schedule,
    *,
    budget_bytes,
    workers,
    field_count,
    costs,
    storage="auto",
    frames=None,
    curves=32,
    chunk_frames=64,
    max_line_pairs=None,
):
    """Size packed buffers, frame batches, private workers and finalization tiles.

    :param schedule: Prepared `RockingSchedule`, with no per-pair index table.
    :param int budget_bytes: Authoritative job allowance; includes the schedule.
    :param int workers: Maximum frame concurrency allowed by caller and backend.
    :param int field_count: Enabled float64 counter fields per packed pair.
    :param costs: `RockingMemoryCosts` for the selected kernels, writer and decoder.
    :param storage: `auto`, `ram` (retain all counters) or `bounded` (direct HDF5).
    :param frames: Optional explicit source-frame ceiling per dispatched batch.
    :param curves: Maximum rows in a finalization tile.
    :param chunk_frames: Prefer batches aligned to this frame chunk length.
    :param max_line_pairs: Optional certified bound on pairs in the busiest line.
        Omitting it conservatively charges the entire batch for line workspace.
    :raises MemoryError: If the required phases exceed the available budget.
    """
    budget, workers, fields = index(budget_bytes), index(workers), index(field_count)
    curves, chunk = index(curves), index(chunk_frames)
    nf, nr = schedule.first.size, schedule.valid_peaks.size
    cap = max(1, nf) if frames is None else index(frames)
    if min(budget, workers, fields, curves, chunk, cap) <= 0:
        raise ValueError("Budget, workers, fields and batch limits must be positive")
    if storage not in ("auto", "ram", "bounded"):
        raise ValueError("Storage must be auto, ram or bounded")
    total = int(schedule.frame_offsets[-1])
    line_cap = total if max_line_pairs is None else index(max_line_pairs)
    if line_cap < 0 or (total and line_cap == 0):
        raise ValueError("Invalid busiest-line pair bound")
    cap = min(cap, max(1, nf))
    shared = schedule.nbytes + costs.shared_bytes
    prep = (
        rocking_schedule_prepare_bytes(nf, nr)
        + costs.prepare_bytes
        + costs.shared_bytes
    )
    if prep > budget:
        raise MemoryError(f"Preparation requires {prep} bytes; budget is {budget}")
    if not total:
        return RockingMemoryPlan(
            storage, 0, nf, cap, 0, 0, fields, 0, prep, shared, shared, shared
        )

    workers = min(workers, cap, len(schedule.frame_ids))
    curves = min(curves, nr)
    item_bytes = fields * np.dtype(np.float64).itemsize
    # Guard the vectorized byte arithmetic before casting any size to int64.
    limit = np.iinfo(np.int64).max
    if (
        max(
            budget,
            shared
            + 2 * total * item_bytes
            + workers * costs.worker_bytes
            + costs.write_bytes
            + nf * costs.bytes_per_batch_frame
            + total * costs.bytes_per_batch_pair
            + min(total, line_cap) * costs.bytes_per_line_pair
            + costs.finalize_bytes
            + curves * costs.bytes_per_curve,
        )
        > limit
    ):
        raise OverflowError("Working-set byte counts exceed int64 capacity")

    def evaluate(width, pairs, buffers, ram):
        capacity = np.where(ram, total, pairs)
        packed = buffers * capacity * item_bytes
        extract_base = shared + packed
        write_base = (
            extract_base
            + costs.write_bytes
            + width * costs.bytes_per_batch_frame
            + pairs * costs.bytes_per_batch_pair
            + np.minimum(pairs, line_cap) * costs.bytes_per_line_pair
        )
        final_base = shared + costs.finalize_bytes + np.where(ram, packed, 0)
        curve_tile = np.where(final_base <= budget, curves, 0)
        if costs.bytes_per_curve:
            curve_tile = np.minimum(
                curve_tile, (budget - final_base) // costs.bytes_per_curve
            )
        active = np.minimum(workers, width)
        if costs.worker_bytes:
            headroom = budget - np.where(ram, extract_base, write_base)
            active = np.minimum(active, headroom // costs.worker_bytes)
        active = np.where((write_base <= budget) & (curve_tile >= 1), active, 0)
        return active, capacity, curve_tile, extract_base, write_base, final_base

    def materialize(width, pairs, buffers, ram, preparation):
        active, capacity, tile, extract, write, final = evaluate(
            width, pairs, buffers, ram
        )
        if active < 1:
            # Report the limiting phase at one worker and one retained row.
            peak, phase = max(
                (int(extract) + costs.worker_bytes, "extraction"),
                (int(write) + (0 if ram else costs.worker_bytes), "write"),
                (int(final) + costs.bytes_per_curve, "finalization"),
            )
            raise MemoryError(f"{phase} requires {peak} bytes; budget is {budget}")
        worker_bytes = int(active) * costs.worker_bytes
        return RockingMemoryPlan(
            "ram" if ram else "bounded",
            int(active),
            nf,
            int(width),
            int(buffers),
            int(capacity),
            fields,
            int(tile),
            preparation,
            int(extract) + worker_bytes,
            int(write) + (0 if ram else worker_bytes),
            int(final) + int(tile) * costs.bytes_per_curve,
        )

    # The entire acquisition is the common generous-budget case. It needs no
    # candidate table, no second output buffer and no implicit 64-frame cap.
    ram_allowed = storage != "bounded"
    cap_pairs = total if cap == nf else _one_capacity(schedule.frame_offsets, cap)
    fallback = None
    if ram_allowed:
        if evaluate(cap, cap_pairs, 1, True)[0] > 0:
            fallback = materialize(cap, cap_pairs, 1, True, prep)
            if storage == "ram" or (cap == nf and fallback.workers == workers):
                return fallback
        elif evaluate(1, schedule.max_active_rois, 1, True)[0] > 0:
            fallback = materialize(1, schedule.max_active_rois, 1, True, prep)
    if storage != "ram" and cap == nf and evaluate(nf, total, 1, False)[0] == workers:
        return materialize(nf, total, 1, False, prep)
    # A single frame minimizes routing workspace even when all packed counters
    # are retained. Establish feasibility before allocating the search table.
    if fallback is None:
        fallback = materialize(1, schedule.max_active_rois, 1, storage == "ram", prep)
    chunk = min(chunk, cap + 1)
    subchunk = min(cap, chunk - 1)
    nwidths = subchunk + cap // chunk + 2
    # Upper bound on search arrays (all width candidates, both buffer counts,
    # and retained RAM at the same widths). Avoid large planning allocations
    # when the budget is already almost completely consumed by the schedule.
    candidate_bytes = nwidths * 512
    if shared + candidate_bytes > budget:
        return fallback
    widths = np.unique(
        np.concatenate(
            (
                np.arange(1, subchunk + 1, dtype=np.int64),
                np.arange(chunk, cap + 1, chunk, dtype=np.int64),
                [workers, cap],
            )
        )
    )
    nbatches = (nf - 1) // widths + 1
    search_bytes = candidate_bytes + int(nbatches.sum()) * 64
    if shared + search_bytes <= budget:
        pairs = _batch_capacities(schedule.frame_offsets, widths, nbatches)
        prep = max(prep, shared + search_bytes)
    else:
        # Some very small budgets cannot hold the exact all-width search.
        # Evaluate safe capacities without that table, still considering every
        # width and concurrency. Refine the selected width before allocating.
        pairs = np.minimum(total, widths * schedule.max_active_rois)
        pairs[-1] = cap_pairs
        prep = max(prep, shared + candidate_bytes)

    # RAM dispatch width bounds retained-row routing temporaries. It does
    # not change the one packed buffer spanning the whole acquisition.
    if ram_allowed:
        ram_active = evaluate(widths, pairs, 1, True)[0]
        best = len(widths) - 1 - np.argmax(ram_active[::-1])
        if ram_active[best] > 0:
            fallback = materialize(widths[best], pairs[best], 1, True, prep)
            if storage == "ram" or (cap == nf and fallback.workers == workers):
                return fallback
    overlap = widths < nf
    buffers = np.concatenate(
        (
            np.ones(widths.size, dtype=np.int64),
            np.full(np.count_nonzero(overlap), 2, dtype=np.int64),
        )
    )
    widths = np.concatenate((widths, widths[overlap]))
    pairs = np.concatenate((pairs, pairs[overlap]))
    active = evaluate(widths, pairs, buffers, False)[0]
    best = np.lexsort((widths, widths % chunk == 0, buffers, active))[-1]
    # At equal concurrency, an explicit smaller ceiling prefers bounded
    # overlapped output. Otherwise prefer a single retained RAM buffer.
    if fallback.storage == "ram" and (
        fallback.workers > active[best]
        or (cap == nf and fallback.workers == active[best])
    ):
        return fallback
    width, capacity = int(widths[best]), int(pairs[best])
    buffer_count = int(buffers[best])
    if shared + search_bytes > budget and width < nf:
        # Views of equally spaced prefix sums count complete batches; a scalar
        # accounts for the final short batch. Release the search candidates
        # before reserving this temporary.
        del widths, pairs, nbatches, buffers, active, overlap
        capacity = _one_capacity(schedule.frame_offsets, width)
    return materialize(width, capacity, buffer_count, False, prep)
