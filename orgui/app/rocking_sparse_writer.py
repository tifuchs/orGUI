"""Direct, collector-owned HDF5 output for scheduled rocking-scan counters."""

from contextlib import ExitStack, closing
from operator import index

import h5py
import numpy as np

from .database import _RockingFrameWriter
from .rocking_schedule import RockingMemoryCosts
from .rocking_virtual_angles import (
    _BROADCAST_ROWS,
    _angle_mapping_bytes,
    _covered_angle_layouts,
    _shared_sources,
)


_COMPACTION_POINTS = 16384
_COVERAGE_PROBES = 65536
_BUFFERED_RUNS = 8192
_ANGLE_PATHS = frozenset(("rois/alpha", "rois/omega", "rois/theta"))


def sparse_writer_memory_costs(frame_count, roi_count, line_count, *, hdf5_bytes=0):
    """Return conservative collector allocation allowances for the RAM planner.

    :param int hdf5_bytes: Additional allowance for library metadata, filter
        workspace and handles. Per-dataset HDF5 raw chunk caches are disabled.
        This value is separate from the point-selection allowance per sample.
    """
    frames, rois, lines, library = map(
        index, (frame_count, roi_count, line_count, hdf5_bytes)
    )
    if min(frames, rois, lines, library) < 0:
        raise ValueError("Negative sparse writer allocation size")
    return RockingMemoryCosts(
        shared_bytes=64 * rois + 16 * frames + 32 * (lines + 1) + library,
        prepare_bytes=16 * rois,
        bytes_per_batch_frame=64,
        bytes_per_batch_pair=96,
        bytes_per_line_pair=128,
        finalize_bytes=max(
            192 * frames + 16 * 1024 + 256 * min(_COMPACTION_POINTS, frames * rois),
            64 * frames
            + 48 * min(_COVERAGE_PROBES, frames * rois)
            + 16 * min(_BUFFERED_RUNS, frames * rois),
        ),
    )


def _indices(values, label):
    values = np.asarray(values)
    if values.ndim != 1 or (values.size and values.dtype.kind not in "iu"):
        raise ValueError(f"{label} must be a one-dimensional integer array")
    return values.astype(np.int64, copy=False)


def _runs(mask):
    """Return starts and exclusive stops for the True runs in one row."""
    boundaries = np.flatnonzero(np.diff(mask, prepend=False, append=False))
    return boundaries[::2], boundaries[1::2]


def _field_path(path):
    parts = path.split("/")
    if (
        len(parts) < 2
        or parts[0] not in ("rois", "ctr_curve_v3")
        or any(p in ("", ".", "..") for p in parts)
    ):
        raise ValueError(f"Expected a line-relative field path, got {path!r}")


def _point_write(datasets, coordinates, columns):
    """Reuse one HDF5 file selection for all fields at the same positions."""
    if not len(coordinates):
        return
    with (
        closing(datasets[0].id.get_space()) as target,
        closing(h5py.h5s.create_simple((len(coordinates),))) as source,
    ):
        target.select_elements(coordinates)
        for dataset, column in zip(datasets, columns, strict=True):
            dataset.id.write(source, target, np.ascontiguousarray(column))


def _write_rectangles(datasets, rows, frames, order, values):
    """Write complete ROI rows as rectangles covering only occupied chunks."""
    chunk_rows, chunk_frames = datasets[0].chunks
    sorted_rows = rows[order]
    first_row, last_row = sorted_rows[0], sorted_rows[-1] + 1
    row_origin = first_row // chunk_rows
    frame_origin = frames.min() // chunk_frames
    height = (last_row - 1) // chunk_rows - row_origin + 1
    width = frames.max() // chunk_frames - frame_origin + 1
    # A scattered selection can have a much larger bounding box than payload.
    # Bound both the routing grid and the largest fill-padded field buffer by
    # the existing per-sample collector allowance.
    occupied = None
    if int(height) * int(width) <= len(rows):
        grid = np.zeros((height, width), dtype=bool)
        grid[rows // chunk_rows - row_origin,
             frames // chunk_frames - frame_origin] = True
        if np.count_nonzero(grid) * chunk_rows * chunk_frames <= 8 * len(rows):
            occupied = grid
    if occupied is None:
        coords = np.column_stack((sorted_rows, frames[order])).astype(np.uint64)
        _point_write(datasets, coords, (field[order] for field in values))
        return

    changes = np.flatnonzero(np.any(occupied[1:] != occupied[:-1], axis=1)) + 1
    boundaries = np.r_[0, changes, height]
    for top, bottom in zip(boundaries[:-1], boundaries[1:], strict=True):
        starts, stops = _runs(occupied[top])
        if not len(starts):
            continue
        # Adjacent RAM flushes may share a physical chunk. Limit the
        # assignment to rows owned by this flush, including at its edges.
        lo = max(first_row, (row_origin + top) * chunk_rows)
        hi = min(last_row, (row_origin + bottom) * chunk_rows)
        begin, end = np.searchsorted(sorted_rows, [lo, hi])
        slots = order[begin:end]
        starts = (starts + frame_origin) * chunk_frames
        stops = np.minimum((stops + frame_origin) * chunk_frames,
                           datasets[0].shape[1])
        if len(starts) > 1:
            band = np.searchsorted(stops, frames[slots], side="right")
            slots = slots[np.argsort(band, kind="stable")]
            offsets = np.cumsum(np.bincount(band))
        else:
            offsets = [len(slots)]
        pos = 0
        for left, right, stop in zip(starts, stops, offsets, strict=True):
            part = slots[pos:stop]
            at = (rows[part] - lo) * (right - left) + frames[part] - left
            for dataset, field in zip(datasets, values, strict=True):
                block = np.full((hi - lo, right - left), dataset.fillvalue,
                                dtype=dataset.dtype)
                block.ravel()[at] = field[part]
                dataset[lo:hi, left:right] = block
                del block
            pos = stop


class _RowCompactor:
    """Move bounded groups of occupied samples without materializing dense rows."""

    def __init__(self, datasets, capacity):
        self.datasets = datasets
        self.capacity = capacity
        self.from_coords, self.to_coords, self.clear_coords = np.empty(
            (3, capacity, 2), dtype=np.uint64
        )
        self.moved = self.cleared = 0

    def add(self, src, dest, frames, stale):
        """Append one moved row; old-only destination samples receive NaN."""
        for pos in range(0, max(len(frames), len(stale)), self.capacity):
            take = frames[pos : pos + self.capacity]
            clear = stale[pos : pos + self.capacity]
            if max(self.moved + len(take), self.cleared + len(clear)) > self.capacity:
                self.flush()
            sl = slice(self.moved, self.moved + len(take))
            self.from_coords[sl, 0] = src
            self.from_coords[sl, 1] = take
            self.to_coords[sl, 0] = dest
            self.to_coords[sl, 1] = take
            sl = slice(self.cleared, self.cleared + len(clear))
            self.clear_coords[sl, 0] = dest
            self.clear_coords[sl, 1] = clear
            self.moved += len(take)
            self.cleared += len(clear)

    def flush(self):
        """Read all live sources for a field before changing its destinations."""
        with ExitStack() as stack:

            def file_space(coords):
                target = stack.enter_context(closing(self.datasets[0].id.get_space()))
                target.select_elements(coords)
                return target

            def mem_space(n):
                return stack.enter_context(closing(h5py.h5s.create_simple((n,))))

            if self.moved:
                src = file_space(self.from_coords[: self.moved])
                dest = file_space(self.to_coords[: self.moved])
                mem = mem_space(self.moved)
                values = np.empty(self.moved, dtype=np.float64)
            if self.cleared:
                stale = file_space(self.clear_coords[: self.cleared])
                clear_mem = mem_space(self.cleared)
                nans = np.full(self.cleared, np.nan)
            for dataset in self.datasets:
                if self.moved:
                    dataset.id.read(mem, src, values)
                if self.cleared:
                    dataset.id.write(clear_mem, stale, nans)
                if self.moved:
                    dataset.id.write(mem, dest, values)
        self.moved = self.cleared = 0


class _SparseRockingWriter(_RockingFrameWriter):
    """Collect packed frame results directly into the destination file.

    The caller owns the immutable schedule and the line/point ID tables. In
    bounded mode, raw storage initially uses original line rows. In RAM mode,
    supply the retained original rows for every line before the first write
    to give the raw fields their final row numbers immediately. The collector
    validates that choice against all measured center-pixel counters.
    """

    _allow_empty_rois = True

    def __init__(
        self,
        database,
        schedule,
        lines,
        *,
        half_width_deg,
        chunk_frames=256,
        chunk_rows=1,
        max_points_per_write=None,
        background=False,
        moments=False,
        retained_rows=None,
        shared_angles=None,
        angle_mapping_budget_bytes=None,
    ):
        self._schedule = schedule
        self._shared_angles = dict(shared_angles or {})
        self._angle_budget = angle_mapping_budget_bytes
        self._virtual_angle_lines = set()
        for path, vector in self._shared_angles.items():
            if (path not in _ANGLE_PATHS or not isinstance(vector, np.ndarray)
                    or vector.shape != schedule.first.shape
                    or vector.dtype != np.float64 or vector.flags.writeable):
                raise ValueError("Expected immutable float64 acquisition-angle vectors")
        self._chunk_frames = index(chunk_frames)
        self._chunk_rows = index(chunk_rows)
        self._point_limit = (
            None if max_points_per_write is None else index(max_points_per_write)
        )
        self._half_width = float(half_width_deg)
        if (
            min(self._chunk_frames, self._chunk_rows) < 1
            or (self._point_limit is not None and self._point_limit < 1)
            or not np.isfinite(self._half_width)
            or self._half_width < 0
        ):
            raise ValueError("Invalid chunk length, write capacity or angular window")
        self._points = {
            entry["result_name"]: _indices(entry["point_indices"], "point_indices")
            for entry in lines
        }
        if not self._points or len(self._points) != len(lines):
            raise ValueError("Expected distinct result names for the scan lines")
        if any(not n or "/" in n or n in {".", ".."} for n in self._points):
            raise ValueError("Expected a single HDF5 group name per line")
        lengths = np.fromiter(map(len, self._points.values()), dtype=np.int64)
        self._line_offsets = np.empty(len(lengths) + 1, dtype=np.int64)
        self._line_offsets[0] = 0
        np.cumsum(lengths, out=self._line_offsets[1:])
        total = int(self._line_offsets[-1])
        if len(schedule.valid_peaks) != total:
            raise ValueError("Line sizes disagree with the original schedule ROI count")
        self._starts = dict(zip(self._points, self._line_offsets[:-1], strict=True))
        self._rank = np.full(total, -1, dtype=np.int64)
        self._rank[schedule.roi_order] = np.arange(len(schedule.roi_order))
        self._covered = np.zeros(total, dtype=bool)
        self._valid = np.zeros(total, dtype=bool)
        self._packed_buffer = None
        self.line_write_peak_bytes = 0
        self._expected = np.diff(schedule.frame_offsets) > 0
        self._complete = np.zeros_like(self._expected)
        self._finished = False
        self._failed = False
        self._finalized = {}
        self._sample_paths = set()
        self._row_paths = set()
        self._selection = None
        self._destination = None
        if retained_rows is not None:
            if set(retained_rows) != set(self._points):
                raise ValueError("Supply final row selections for all lines")
            self._selection = {}
            self._destination = np.full(total, -1, dtype=np.int64)
            for name, rows in retained_rows.items():
                rows = _indices(rows, "retained_rows")
                if np.any(np.diff(rows) <= 0) or (
                    len(rows) and (rows[0] < 0 or rows[-1] >= len(self._points[name]))
                ):
                    raise ValueError("Retained rows must be increasing original rows")
                self._selection[name] = rows
                self._destination[self._starts[name] + rows] = np.arange(len(rows))
        lines_for_schema = [
            {"result_name": name, "xy": range(len(points))}
            for name, points in self._points.items()
        ]
        super().__init__(
            database,
            len(self._complete),
            lines_for_schema,
            frame_batch=self._chunk_frames,
            curve_batch=1,
            background=background,
            moments=moments,
        )
        if self._shared_angles:
            with closing(self.file.id.get_access_plist()) as access:
                _, upper = access.get_libver_bounds()
            if (not hasattr(h5py, "VirtualLayout")
                    or not hasattr(h5py.h5f, "LIBVER_V110")
                    or upper < h5py.h5f.LIBVER_V110):
                # Honor an explicit HDF5 1.8-compatible destination.
                self._shared_angles.clear()

    def _allocate(self, background):
        if self._selection is not None:
            self._capacities = {k: len(v) for k, v in self._selection.items()}
        super()._allocate(background)
        self._sample_paths.update(f"rois/{key}" for key in self._FRAME_FIELDS)
        self._sample_paths.update(f"rois/{key}" for key in self._raw_fields)
        self._sample_paths.update(
            (
                "rois/croibg_bgimg",
                "rois/croibg_bgimg_errors",
                "ctr_curve_v3/base/croibg_variance",
                "ctr_curve_v3/illumination/alpha",
            )
        )
        self._row_paths.update(
            f"rois/{key}"
            for key in (
                "chi",
                "phi",
                "x",
                "y",
                "hsize",
                "vsize",
                "point_index",
            )
        )

    def _create_row_dataset(self, name, path, shape, dtype=np.float64):
        group = self.group.require_group(f"results/{name}")
        rows = self._capacities[name]
        shape = (rows,) + tuple(shape)
        kwargs = dict(self.filters)
        if np.dtype(dtype).kind == "f":
            kwargs["fillvalue"] = np.nan
        chunks = (
            (min(rows or 1, self._chunk_rows), min(self.frames, self._chunk_frames))
            if shape[1:] == (self.frames,)
            else True
        )
        dataset = group.create_dataset(
            path,
            shape=shape,
            maxshape=(rows or None,) + shape[1:],
            dtype=dtype,
            chunks=chunks,
            rdcc_nslots=1,
            rdcc_nbytes=0,
            rdcc_w0=0.75,
            **kwargs,
        )
        self._datasets[name][path] = dataset
        return dataset

    def _check_open(self):
        if self._failed:
            raise RuntimeError("Sparse writer failed; discard unpublished results")

    def _frames_complete(self):
        return self._finished and not self._failed

    def _flush(self):
        # Keep the handle live during publication so a failed flush after
        # the link move can roll back that line without losing prior lines.
        self.database._requireOpenFile()
        self.file.flush()
        self.database._requireOpenFile()

    def write_packed(self, frame_ids, values):
        """Write complete frames in the supplied order using their scheduled ranks.

        :param frame_ids: Unique active source frames, in any completion order.
        :param values: C-contiguous float64 array of shape (pairs, raw fields).
            Within each frame the rows follow increasing cyclic schedule rank.
        """
        self._check_open()
        if self._finished:
            raise ValueError("Extraction has already finished")
        frames = _indices(frame_ids, "frame_ids")
        if np.any((frames < 0) | (frames >= self.frames)):
            raise ValueError("Source frame outside the acquisition")
        if (
            not np.all(self._expected[frames])
            or np.any(self._complete[frames])
            or np.unique(frames).size != frames.size
        ):
            raise ValueError("Duplicate or unscheduled source frame")
        counts = self._schedule.stop[frames] - self._schedule.first[frames]
        count = int(counts.sum(dtype=np.int64))
        values = np.asarray(values)
        if (
            values.dtype != np.float64
            or not values.flags.c_contiguous
            or values.shape != (count, len(self._raw_fields))
        ):
            raise ValueError("Packed buffer shape, dtype or contiguity mismatch")
        if not count:
            return
        starts = np.cumsum(counts, dtype=np.int64) - counts
        ranks = np.arange(count, dtype=np.int64)
        ranks -= np.repeat(starts - self._schedule.first[frames], counts)
        ranks %= len(self._schedule.roi_order)
        original = self._schedule.roi_order[ranks]
        columns = np.repeat(frames, counts)
        order = np.lexsort((columns, original))
        boundaries = np.searchsorted(original[order], self._line_offsets)
        try:
            for i, name in enumerate(self._points):
                slots = order[boundaries[i] : boundaries[i + 1]]
                if not len(slots):
                    continue
                rows = original[slots] - self._starts[name]
                if self._destination is not None:
                    rows = self._destination[original[slots]]
                    keep = rows >= 0
                    rows, slots = rows[keep], slots[keep]
                limit = self._point_limit or max(1, len(slots))
                datasets = [self._datasets[name][f"rois/{k}"] for k in self._raw_fields]
                for start in range(0, len(slots), limit):
                    part = slice(start, start + limit)
                    idx = slots[part]
                    coords = np.empty((len(idx), 2), dtype=np.uint64)
                    coords[:, 0] = rows[part]
                    coords[:, 1] = columns[idx]
                    _point_write(
                        datasets, coords, (values[idx, k] for k in range(len(datasets)))
                    )
            self._covered[original] = True
            self._valid[original[values[:, 1] > 0]] = True
            self._complete[frames] = True
        except Exception:
            self._failed = True
            raise

    def finish_extraction(self):
        """Seal the exact source-frame set before beginning line publication."""
        self._check_open()
        if self._finished:
            return
        if not np.array_equal(self._complete, self._expected):
            raise ValueError("Missing scheduled frames")
        try:
            for name, rows in (self._selection or {}).items():
                if not np.array_equal(rows, self._retained(name)):
                    raise ValueError("Precomputed retained rows disagree with counters")
            self.group["committed_frames"][:] = self._complete
            self.group.attrs["state"] = "assembling"
            self._finished = True
        except Exception:
            self._failed = True
            raise

    def use_packed_buffer(self, values, completed, covered, valid):
        """Use the complete frame-major RAM buffer as the source for publication."""
        self._check_open()
        shape = (int(self._schedule.frame_offsets[-1]), len(self._raw_fields))
        if (self._finished or self._selection is None or self._complete.any()
                or values.shape != shape or values.dtype != np.float64
                or not values.flags.c_contiguous):
            raise ValueError("Expected a complete retained rocking buffer")
        self._packed_buffer = values
        self._complete[:] = completed
        self._covered[:] = covered
        self._valid[:] = valid

    def _line_slice(self, name):
        start = self._starts[name]
        return slice(start, start + len(self._points[name]))

    def _retained(self, name):
        part = self._line_slice(name)
        if not self._covered[part].any():
            return np.empty(0, dtype=np.int64)
        return np.flatnonzero(self._valid[part] | ~self._covered[part])

    def retained_rows(self, name):
        """Return original rows that survive measured center-pixel filtering."""
        if not self._frames_complete():
            raise ValueError("Finish extraction before selecting final rows")
        return self._retained(name)

    def line_status(self, name):
        """Distinguish a wholly uncovered line from a fully masked line."""
        rows = self.retained_rows(name)
        if rows.size:
            return "success"
        return (
            "all_masked"
            if self._covered[self._line_slice(name)].any()
            else "no_coverage"
        )

    def _active(self, ranks, frames):
        first = self._schedule.first[frames]
        stop = self._schedule.stop[frames]
        wrap = ranks + len(self._schedule.roi_order)
        return (ranks >= 0) & (
            ((first <= ranks) & (ranks < stop)) | ((first <= wrap) & (wrap < stop))
        )

    def _write_coverage(self, name, rows, coverage):
        """Append CSR runs in original row and source-frame order."""
        arrays = [
            coverage.create_dataset(
                key,
                shape=(0,),
                maxshape=(None,),
                dtype=np.int64,
                rdcc_nslots=1,
                rdcc_nbytes=0,
                rdcc_w0=0.75,
            )
            for key in ("frame_start", "frame_stop")
        ]
        counts = np.zeros(len(rows) + 1, dtype=np.int64)
        frames = self._schedule.frame_ids
        if len(rows) and len(frames):
            # The comparison tile is bounded by 65,536 predicates or one
            # active acquisition row, whichever is larger. Filter wholly
            # uncovered rows before broadcasting the rank comparisons.
            tile_rows = max(1, _COVERAGE_PROBES // len(frames))
            covered = self._covered[self._line_slice(name)]
            ranks = self._rank[self._line_slice(name)]
            gaps = np.diff(frames) != 1
            capacity = min(_BUFFERED_RUNS, len(rows) * len(frames))
            buffer = np.empty((2, capacity), dtype=np.int64)
            used = written = 0

            def flush():
                nonlocal used, written
                for array, part in zip(arrays, buffer, strict=True):
                    array.resize(written + used, axis=0)
                    array[written : written + used] = part[:used]
                written += used
                used = 0

            for begin in range(0, len(rows), tile_rows):
                tile = rows[begin : begin + tile_rows]
                local = np.flatnonzero(covered[tile])
                if not len(local):
                    continue
                active = self._active(ranks[tile[local], None], frames)
                edges = active.copy()
                edges[:, 1:] &= ~active[:, :-1] | gaps
                counts[begin + local + 1] = np.count_nonzero(edges, axis=1)
                starts = frames[np.flatnonzero(edges) % len(frames)]
                edges[:] = active
                edges[:, :-1] &= ~active[:, 1:] | gaps
                stops = frames[np.flatnonzero(edges) % len(frames)] + 1
                pos = 0
                while pos < len(starts):
                    n = min(len(starts) - pos, capacity - used)
                    buffer[0, used : used + n] = starts[pos : pos + n]
                    buffer[1, used : used + n] = stops[pos : pos + n]
                    used += n
                    pos += n
                    if used == capacity:
                        flush()
            if used:
                flush()
        np.cumsum(counts, out=counts)
        coverage.create_dataset("row_offsets", data=counts)

    def _compact_rows(self, name, rows):
        """Move only destinations or sources with historical counter samples."""
        covered = self._covered[self._line_slice(name)]
        moved = np.flatnonzero(
            (rows != np.arange(len(rows))) & (covered[rows] | covered[: len(rows)])
        )
        if not len(moved):
            return
        capacity = min(
            self.frames * len(rows),
            _COMPACTION_POINTS,
            self._point_limit or _COMPACTION_POINTS,
        )
        datasets = [self._datasets[name][f"rois/{k}"] for k in self._raw_fields]
        compactor = _RowCompactor(datasets, capacity)
        ranks = self._rank[self._line_slice(name)]
        for dest in moved:
            src = rows[dest]
            active = self._active(ranks[src], slice(None))
            stale = self._active(ranks[dest], slice(None)) & ~active
            compactor.add(src, dest, np.flatnonzero(active), np.flatnonzero(stale))
        compactor.flush()

    def finalize_rows(self, name):
        """Compact raw fields in place, trim their aliases and save coverage runs."""
        rows = self.retained_rows(name)
        if name in self._finalized:
            raise ValueError("Row map already finalized")
        group = self.group[f"results/{name}"]
        try:
            coverage = group.create_group("coverage")
            coverage.attrs.update(
                version=1, peak_window_half_width_deg=self._half_width, units="deg"
            )
            self._write_coverage(name, rows, coverage)
            if self._shared_angles and len(rows):
                runs = len(coverage["frame_start"])
                charge = _angle_mapping_bytes(len(rows), runs, len(self._shared_angles))
                if runs and (
                    self._angle_budget is None or charge <= self._angle_budget
                ):
                    self._virtual_angle_lines.add(name)
                    self.line_write_peak_bytes = max(self.line_write_peak_bytes, charge)
            if self._selection is None:
                self._compact_rows(name, rows)
            for dataset in self._datasets[name].values():
                if dataset.shape[0] != len(rows):
                    dataset.resize(len(rows), axis=0)
            group["rois"].create_dataset("point_index", data=self._points[name][rows])
            self._finalized[name] = rows
            self._rows[name] = len(rows)
        except Exception:
            self._failed = True
            raise
        return rows

    def virtual_angle_paths(self, name):
        """Return the degree-valued frame fields supplied from a shared snapshot."""
        return self._shared_angles.keys() if name in self._virtual_angle_lines else ()

    def read_covered(self, name, row):
        """Read raw counters only for the covered runs of a finalized line row."""
        self._check_open()
        original = self._finalized[name]
        row = index(row)
        if row < 0 or row >= len(original):
            raise IndexError("Final ROI row outside line")
        rank = self._rank[self._starts[name] + original[row]]
        active = self._active(rank, slice(None))
        frames = np.flatnonzero(active)
        values = np.empty((len(frames), len(self._raw_fields)), dtype=np.float64)
        starts, stops = _runs(active)
        offset = 0
        for begin, end in zip(starts, stops, strict=True):
            dest = slice(offset, offset + end - begin)
            for col, path in enumerate(self._raw_fields):
                values[dest, col] = self._datasets[name][f"rois/{path}"][row, begin:end]
            offset = dest.stop
        return frames, values

    def read_covered_tile(self, name, rows):
        """Read all raw fields at covered coordinates of a bounded final-row tile.

        Return the tile's boolean coverage and a (fields, covered pairs) array
        in row-major order. RAM mode gathers directly from the packed buffer.
        Bounded mode reuses one HDF5 selection across the raw counter datasets.
        """
        self._check_open()
        rows = _indices(rows, "rows")
        original = self._finalized[name]
        if np.any((rows < 0) | (rows >= len(original))) or np.any(np.diff(rows) <= 0):
            raise ValueError("Expected distinct increasing final rows")
        ranks = self._rank[self._starts[name] + original[rows]]
        active = self._active(ranks[:, None], slice(None))
        local, frames = np.nonzero(active)
        if self._packed_buffer is not None:
            schedule = self._schedule
            position = (ranks[local] - schedule.first[frames]) % len(schedule.roi_order)
            slots = schedule.frame_offsets[frames] + position
            return active, self._packed_buffer[slots].T
        raw = np.empty((len(self._raw_fields), len(frames)), dtype=np.float64)
        if not len(frames):
            return active, raw
        datasets = [self._datasets[name][f"rois/{field}"] for field in self._raw_fields]
        with (
            closing(datasets[0].id.get_space()) as source,
            closing(h5py.h5s.create_simple((len(frames),))) as target,
        ):
            coords = np.column_stack((rows[local], frames)).astype(np.uint64)
            source.select_elements(coords)
            for dataset, dest in zip(datasets, raw, strict=True):
                dataset.id.read(target, source, dest)
        return active, raw

    def write_derived(self, name, rows, frame_ids, fields, *, complete_rows=False):
        """Write sampled fields for aligned final-row/source-frame coordinates.

        Keys are canonical line-relative paths such as `rois/croibg`.
        RAM publication also supplies raw counters at the same coordinates.
        Set `complete_rows` only when this call owns all samples in its ROI rows.
        """
        self._check_open()
        original = self._finalized[name]
        rows = _indices(rows, "rows")
        frames = _indices(frame_ids, "frame_ids")
        if (
            rows.shape != frames.shape
            or np.any((rows < 0) | (rows >= len(original)))
            or np.any((frames < 0) | (frames >= self.frames))
        ):
            raise ValueError("Invalid derived field coordinates")
        ranks = self._rank[self._starts[name] + original[rows]]
        if not self._active(ranks, frames).all():
            raise ValueError("Derived coordinates outside scheduled coverage")
        order = np.lexsort((frames, rows))
        if len(order) > 1 and np.any(
            (np.diff(rows[order]) == 0) & (np.diff(frames[order]) == 0)
        ):
            raise ValueError("Duplicate derived coordinates")
        datasets = []
        values = []
        try:
            for path, value in fields.items():
                _field_path(path)
                if path in self.virtual_angle_paths(name):
                    raise ValueError(f"Snapshot supplies this sampled angle: {path}")
                if path in self._row_paths:
                    raise ValueError(f"Expected a sampled field: {path}")
                if (self._packed_buffer is None and path in {
                    f"rois/{k}" for k in self._raw_fields
                }) or (
                    path.startswith("ctr_curve_v3/")
                    and path.removeprefix("ctr_curve_v3/") in self._aliases
                ):
                    raise ValueError(f"Raw or aliased field: {path}")
                value = np.asarray(value)
                flag = path in {
                    "ctr_curve_v3/profile/interception_valid",
                    "ctr_curve_v3/profile/interception_required",
                }
                if value.shape != rows.shape or value.dtype.kind not in (
                    "fb" if flag else "f"
                ):
                    raise ValueError(f"Unexpected sampled dtype or shape for {path}")
                dataset = self._datasets[name].get(path)
                if dataset is None:
                    dataset = self._create_row_dataset(
                        name, path, (self.frames,), value.dtype
                    )
                    dataset.resize(len(original), axis=0)
                if dataset.shape != (len(original), self.frames):
                    raise ValueError(f"Expected a sampled field: {path}")
                datasets.append(dataset)
                values.append(value)
                self._sample_paths.add(path)
            if not datasets:
                return
            if (len(order) and complete_rows and self._packed_buffer is not None
                    and self._point_limit is None):
                _write_rectangles(datasets, rows, frames, order, values)
                return
            limit = self._point_limit or max(1, len(order))
            for start in range(0, len(order), limit):
                slots = order[start : start + limit]
                coords = np.column_stack((rows[slots], frames[slots])).astype(np.uint64)
                _point_write(datasets, coords, (v[slots] for v in values))
        except Exception:
            self._failed = True
            raise

    def write_row_fields(self, name, rows, fields):
        """Write aligned final-row geometry/peak metadata, including uncovered rows."""
        self._check_open()
        final_count = len(self._finalized[name])
        rows = _indices(rows, "rows")
        if np.any(np.diff(rows) <= 0) or np.any((rows < 0) | (rows >= final_count)):
            raise ValueError("Expected distinct increasing final rows")
        selection = rows
        if len(rows) and rows[-1] - rows[0] + 1 == len(rows):
            selection = slice(rows[0], rows[-1] + 1)
        try:
            for path, values in fields.items():
                _field_path(path)
                if (
                    path in self._sample_paths
                    or path == "rois/point_index"
                    or path.removeprefix("ctr_curve_v3/") in self._aliases
                ):
                    raise ValueError(f"Expected a writable row metadata field: {path}")
                values = np.asarray(values)
                if values.ndim == 0 or values.shape[0] != len(rows):
                    raise ValueError(f"Row field shape mismatch at {path}")
                dataset = self._datasets[name].get(path)
                if dataset is None:
                    dataset = self._create_row_dataset(
                        name, path, values.shape[1:], values.dtype
                    )
                    dataset.resize(final_count, axis=0)
                dataset[selection] = values
                self._row_paths.add(path)
        except Exception:
            self._failed = True
            raise

    def _publish_virtual_angles(self, scan_name, name, rollback):
        """Resolve source paths in the final scan before moving the staged line."""
        # A new NXentry moves into place with the first line. For existing
        # scans, undo only the links created by this attempt if publication
        # fails. Previously committed snapshots have independent job IDs.
        scan = (self.file[scan_name] if scan_name in self.file else
                self.group.require_group(f"scan_metadata/{scan_name}"))
        parent = scan
        for part in ("instrument", "rocking_angle_snapshots"):
            if part in parent:
                parent = parent[part]
            else:
                child = parent.create_group(part)
                rollback.callback(parent.__delitem__, part)
                parent = child
        source_root = f"/{scan_name}/instrument/rocking_angle_snapshots/{self.job_id}"
        nrows = min(_BROADCAST_ROWS, max(self._capacities.values()))
        if self.job_id not in parent:
            snapshot = parent.create_group(self.job_id)
            rollback.callback(parent.__delitem__, self.job_id)
            _shared_sources(snapshot, source_root, self._shared_angles,
                            nrows, self.filters)
        line = self.group[f"results/{name}"]
        layouts = _covered_angle_layouts(line["coverage"], self.frames,
                                         nrows, source_root, self._shared_angles)
        for path, layout in layouts.items():
            # The materialized schema reserved an empty placeholder. No
            # samples were written to it and none of these fields has aliases.
            attrs = dict(line[path].attrs)
            del self._datasets[name][path]
            del line[path]
            line.create_virtual_dataset(path, layout, fillvalue=np.nan).attrs.update(
                attrs
            )

    def publish(
        self, scan_name, name, *, line_id=None, scan_metadata=None, metadata=None
    ):
        """Publish one finalized line, preserving earlier lines after failure."""
        self._check_open()
        if name not in self._finalized:
            raise ValueError("Finalize rows before publication")
        target = f"/{scan_name}/measurement/{name}"
        if target in self.file:
            raise ValueError(f"Result path already exists: {target}")
        parents = (f"/{scan_name}", f"/{scan_name}/measurement")
        old_defaults = {
            path: self.file[path].attrs.get("default") if path in self.file else None
            for path in parents
        }
        try:
            if scan_name not in self.file and scan_metadata is None:
                scan_metadata = {
                    scan_name: {
                        "@NX_class": "NXentry",
                        "measurement": {"@NX_class": "NXcollection"},
                    }
                }
            if metadata:
                self._write_metadata(self.group[f"results/{name}"], metadata)
            with ExitStack() as rollback:
                if name in self._virtual_angle_lines:
                    self._publish_virtual_angles(scan_name, name, rollback)
                target = super().publish(
                    scan_name, name, line_id=line_id, scan_metadata=scan_metadata
                )
                rollback.pop_all()
                return target
        except Exception:
            self._failed = True
            if self.file.id.valid:
                if target in self.file:
                    del self.file[target]
                if target in self.published:
                    self.published.remove(target)
                for path, previous in old_defaults.items():
                    if path in self.file:
                        attrs = self.file[path].attrs
                        if previous is not None:
                            attrs["default"] = previous
                        elif "default" in attrs:
                            del attrs["default"]
            raise
