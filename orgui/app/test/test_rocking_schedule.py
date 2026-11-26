"""Regression checks for peak-window selection and deterministic working RAM."""

from dataclasses import replace

import numpy as np
import pytest

from orgui.app.rocking_schedule import (
    RockingMemoryCosts,
    plan_rocking_memory,
    prepare_rocking_schedule,
    rocking_schedule_prepare_bytes,
)


def _original_rois(schedule, frame):
    rank = np.arange(schedule.first[frame], schedule.stop[frame])
    return schedule.roi_order[rank % len(schedule.roi_order)]


def test_source_indices_and_duplicate_centers():
    """Pin pre-mask offsets, equal-angle ordering and the repeated source visit."""
    schedule = prepare_rocking_schedule(
        np.array([0, 5, 13, 20, 355, 360, 365], dtype=np.float32), [0, 120, 10, 10], 5
    )
    np.testing.assert_array_equal(schedule.roi_order, [0, 2, 3, 1])
    np.testing.assert_array_equal(schedule.frame_ids, [0, 1, 2, 4, 5, 6])
    np.testing.assert_array_equal(schedule.frame_offsets, [0, 1, 4, 6, 6, 7, 8, 11])
    assert schedule.frame_offsets.dtype == np.int64
    assert schedule.max_active_rois == 3
    np.testing.assert_array_equal(_original_rois(schedule, 6), [0, 2, 3])


@pytest.mark.parametrize("width", [0, 5, 179, np.nextafter(180.0, 0), 180, 360, 745])
@pytest.mark.parametrize("axis", ["mu", "th"])
def test_ranges_against_brute_force(axis, width):
    """Inclusive bounds, an out-of-order axis, missing data and the signed seam."""
    axis_deg = np.array([365, 0, np.nan, -120, 179, -180, 90, 546, np.inf, -719])
    peaks = np.array([0, -179, 179, 720, np.nan, 90, np.inf, 181, -np.inf, -90, 1])
    schedule = prepare_rocking_schedule(axis_deg, peaks, width, axis=axis)
    with np.errstate(invalid="ignore"):
        distance = axis_deg[:, None] - peaks
        if axis == "th":
            distance = (distance + 180) % 360 - 180
        oracle = np.abs(distance) <= width
    for f in range(len(axis_deg)):
        np.testing.assert_array_equal(
            np.sort(_original_rois(schedule, f)), np.flatnonzero(oracle[f])
        )
    np.testing.assert_array_equal(np.diff(schedule.frame_offsets), oracle.sum(axis=1))
    np.testing.assert_array_equal(schedule.valid_frames, np.isfinite(axis_deg))
    np.testing.assert_array_equal(schedule.valid_peaks, np.isfinite(peaks))


def test_zero_width_has_no_implicit_angular_tolerance():
    """Close to zero the equality predicate preserves a representable difference."""
    schedule = prepare_rocking_schedule([0], [0, 1e-14, -1e-14], 0)
    np.testing.assert_array_equal(_original_rois(schedule, 0), [0])


@pytest.mark.parametrize("width", [-1, np.inf, np.nan])
def test_invalid_width(width):
    with pytest.raises(ValueError):
        prepare_rocking_schedule([], [], width)


def test_prepare_budget_and_zero_coverage():
    minimum = rocking_schedule_prepare_bytes(2, 3)
    with pytest.raises(MemoryError, match=f"requires {minimum} bytes"):
        prepare_rocking_schedule([0, 1], [10, 20, 30], 0, budget_bytes=minimum - 1)
    schedule = prepare_rocking_schedule([0, 1], [10, 20, 30], 0, budget_bytes=minimum)
    plan = plan_rocking_memory(
        schedule,
        budget_bytes=minimum,
        workers=4,
        field_count=16,
        costs=RockingMemoryCosts(worker_bytes=100_000, write_bytes=100_000),
    )
    assert plan.workers == plan.buffer_count == plan.curve_tile == 0
    assert plan.allocate_buffers().nbytes == 0
    assert list(plan.batch_starts) == []


def test_full_scan_and_explicit_cap():
    schedule = prepare_rocking_schedule(np.zeros(224), np.zeros(67), 5)
    common = dict(
        budget_bytes=20_000_000,
        workers=8,
        field_count=16,
        costs=RockingMemoryCosts(worker_bytes=16384),
    )
    full = plan_rocking_memory(schedule, **common)
    assert (full.storage, full.batch_width, full.buffer_count) == ("ram", 224, 1)
    assert full.buffer_capacity == 224 * 67
    assert full.allocate_buffers().nbytes == 224 * 67 * 16 * 8
    assert plan_rocking_memory(schedule, frames=1_000, **common) == full
    bounded = plan_rocking_memory(schedule, frames=16, chunk_frames=4, **common)
    assert (bounded.storage, bounded.batch_width, bounded.buffer_count) == (
        "bounded",
        16,
        2,
    )
    assert bounded.allocate_buffers().shape == (2, 16 * 67, 16)
    direct = plan_rocking_memory(schedule, storage="bounded", **common)
    assert (direct.storage, direct.batch_width, direct.buffer_count) == (
        "bounded",
        224,
        1,
    )


def test_busiest_batch_is_the_last_short_one():
    axis = np.zeros(18)
    axis[-2:] = 90
    schedule = prepare_rocking_schedule(axis, np.repeat([0, 90], [1, 31]), 0)
    plan = plan_rocking_memory(
        schedule,
        frames=8,
        chunk_frames=4,
        budget_bytes=1_000_000,
        workers=4,
        field_count=12,
        costs=RockingMemoryCosts(),
    )
    assert list(plan.batch_starts) == [0, 8, 16]
    assert plan.buffer_capacity == 62


def test_minimum_budget_and_limiting_phase():
    schedule = prepare_rocking_schedule([0, 9], [0, 0, 9], 0)
    costs = RockingMemoryCosts(
        write_bytes=3000,
        bytes_per_batch_frame=2,
        bytes_per_batch_pair=200,
        bytes_per_line_pair=10,
        worker_bytes=2000,
    )
    minimum = schedule.nbytes + 2 * 8 * 8 + 3000 + 2 + 2 * 200 + 10 + 2000
    kw = dict(
        storage="bounded", workers=2, field_count=8, max_line_pairs=1, costs=costs
    )
    with pytest.raises(MemoryError, match=f"write requires {minimum} bytes"):
        plan_rocking_memory(schedule, budget_bytes=minimum - 1, **kw)
    plan = plan_rocking_memory(schedule, budget_bytes=minimum, **kw)
    assert (plan.workers, plan.buffer_count, plan.batch_width) == (1, 1, 1)
    assert plan.write_bytes == minimum


def test_worker_lifetime_and_curve_tile_accounting():
    schedule = prepare_rocking_schedule(np.zeros(4), np.zeros(10), 1)
    costs = RockingMemoryCosts(
        worker_bytes=10_000,
        write_bytes=19_000,
        finalize_bytes=3000,
        bytes_per_curve=5200,
    )
    # Whole-scan RAM releases workers before writing. Bounded writer + one
    # worker cannot fit, but the one-worker full-scan plan can.
    budget = schedule.nbytes + 4 * 10 * 8 * 8 + 19_000
    plan = plan_rocking_memory(
        schedule, budget_bytes=budget, workers=4, field_count=8, costs=costs
    )
    assert plan.storage == "ram" and plan.workers == 1
    assert plan.write_bytes == budget and plan.curve_tile == 3
    assert plan.finalize_bytes == budget - 19_000 + 3000 + 3 * 5200
    with pytest.raises(MemoryError, match="finalization"):
        plan_rocking_memory(
            schedule,
            budget_bytes=budget,
            workers=4,
            field_count=8,
            costs=replace(costs, finalize_bytes=budget),
            storage="ram",
        )


@pytest.mark.parametrize(
    ("write_bytes", "allowance", "ram_workers", "bounded_workers"),
    [(19_000, 19_000, 1, 0), (10_000, 20_000, 2, 1)],
)
def test_capped_auto_can_retain_ram_to_preserve_concurrency(
    write_bytes, allowance, ram_workers, bounded_workers
):
    """Capped dispatch can release workers before collecting a retained result."""
    schedule = prepare_rocking_schedule(np.zeros(4), np.zeros(10), 1)
    packed_bytes = 4 * 10 * 8 * 8
    options = dict(
        budget_bytes=schedule.nbytes + packed_bytes + allowance,
        frames=2,
        workers=4,
        field_count=8,
        costs=RockingMemoryCosts(worker_bytes=10_000, write_bytes=write_bytes),
    )
    ram = plan_rocking_memory(schedule, storage="ram", **options)
    if bounded_workers:
        bounded = plan_rocking_memory(schedule, storage="bounded", **options)
        assert bounded.workers == bounded_workers
    else:
        with pytest.raises(MemoryError, match="write"):
            plan_rocking_memory(schedule, storage="bounded", **options)
    auto = plan_rocking_memory(schedule, **options)
    assert auto.storage == "ram" and auto.workers == ram_workers
    assert auto.allocate_buffers().nbytes == packed_bytes
    assert list(auto.batch_starts) == [0, 2]
    assert auto.extract_bytes == ram.extract_bytes
    assert auto.write_bytes == ram.write_bytes


@pytest.mark.parametrize(("budget", "buffers"), [(150_000, 1), (350_000, 2)])
def test_modes_respect_actual_phase_capacities(budget, buffers):
    schedule = prepare_rocking_schedule(np.zeros(224), np.zeros(300), 5)
    costs = RockingMemoryCosts(
        worker_bytes=300, bytes_per_batch_pair=30, bytes_per_curve=12_500
    )
    plan = plan_rocking_memory(
        schedule,
        budget_bytes=budget,
        workers=4,
        field_count=8,
        chunk_frames=8,
        costs=costs,
    )
    assert plan.workers == 4 and plan.buffer_count == buffers
    assert plan.storage == "bounded"
    assert (
        max(
            plan.prepare_bytes,
            plan.extract_bytes,
            plan.write_bytes,
            plan.finalize_bytes,
        )
        <= budget
    )
    assert plan.extract_bytes == (
        schedule.nbytes + plan.allocate_buffers().nbytes + 4 * costs.worker_bytes
    )
    assert plan.write_bytes == plan.extract_bytes + plan.buffer_capacity * 30


@pytest.mark.parametrize(
    "frames, peaks, width, axis",
    [
        pytest.param(np.arange(50), [10, 17, 28, 39], 3, "mu", id="linear-monotone"),
        pytest.param(
            np.tile(np.r_[0:25, 24:-1:-1], 3),
            [4, 15, 22],
            5,
            "th",
            id="zigzag-with-return-visits",
        ),
        pytest.param(
            np.tile(np.r_[166:190, 190:166:-1], 2),
            [-179, 179, 176, -176, 172, -172],
            6,
            "th",
            id="wrapped-ranks",
        ),
        pytest.param(
            np.tile(np.r_[162:184, 184:162:-1], 2),
            [-179, -176],
            8,
            "th",
            id="wrap-with-empty-rank-tail",
        ),
        pytest.param(
            np.r_[np.arange(17), np.nan, np.arange(17)],
            [np.nan, 8, np.inf, 9, -np.inf],
            4,
            "th",
            id="unavailable-peaks-and-frame",
        ),
        pytest.param(np.arange(85), [-179, 0, 179], 180, "th", id="full-capped-at-64"),
        pytest.param([0, 1, 2], [1], 4, "mu", id="shorter-than-minimum-chunk"),
        pytest.param(np.arange(10), np.array([112, 123]), 1, "mu", id="no-coverage"),
        pytest.param(np.arange(10), np.array([]), 1, "th", id="no-rois"),
        pytest.param(np.array([]), [1, 3, 5], 1, "th", id="no-source-frames"),
    ],
)
def test_frame_chunks_follow_brute_force_mean_run_length(frames, peaks, width, axis):
    """A visit is consecutive in source order, including across the theta seam."""
    from orgui.app.rocking_extraction import _rocking_chunk_frames

    frames = np.asarray(frames, dtype=float)
    peaks = np.asarray(peaks, dtype=float)
    valid = np.isfinite(frames[:, None]) & np.isfinite(peaks)
    with np.errstate(invalid="ignore"):
        delta = frames[:, None] - peaks
        if axis == "th":
            delta = (delta + 180) % 360 - 180
        covered = valid & (np.abs(delta) <= width)
    pairs = np.count_nonzero(covered)
    if pairs:
        starts = covered.copy()
        starts[1:] &= ~covered[:-1]
        mean_run = pairs / np.count_nonzero(starts)
        expected = min(
            len(frames), next(c for c in (4, 8, 16, 32, 64) if c >= min(mean_run, 64))
        )
    else:
        expected = 1
    schedule = prepare_rocking_schedule(frames, peaks, width, axis=axis)
    assert _rocking_chunk_frames(schedule) == expected
