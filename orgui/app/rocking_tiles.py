"""Bounded HDF5 views and assembly of reduced rocking results."""

from contextlib import closing

import h5py
import numpy as np

from .ctr_layout import _ConvertedField


class _CoveredCurveTile:
    """Covered samples in output order, with one file selection per counter."""

    def __init__(self, offsets, starts, stops, rows, frame_count, *, row_origin=0):
        self.rows = np.asarray(rows, dtype=np.intp)
        first = min(rows, default=0)
        last = max(rows, default=-1)
        offsets = offsets[first - row_origin:last - row_origin + 2]
        if len(offsets) != last - first + 2 or np.any(np.diff(offsets) < 0):
            raise ValueError("Invalid rocking coverage offsets")
        counts = np.diff(offsets)[self.rows - first]
        run_rows = np.repeat(np.arange(len(rows)), counts)
        # Select this slice's runs, including stepped and reversed ROI slices.
        run_ids = np.arange(len(run_rows)) + np.repeat(
            offsets[self.rows - first] - offsets[0] - (np.cumsum(counts) - counts),
            counts,
        )
        runs = slice(offsets[0], offsets[-1])
        starts = starts[runs][run_ids]
        stops = stops[runs][run_ids]
        lengths = stops - starts
        same_row = run_rows[1:] == run_rows[:-1]
        if (np.any(lengths <= 0) or np.any(starts < 0) or np.any(stops > frame_count)
                or np.any(same_row & (starts[1:] <= stops[:-1]))):
            raise ValueError("Invalid rocking coverage runs")
        self.local_rows = np.repeat(run_rows, lengths)
        self.frames = np.arange(len(self.local_rows)) + np.repeat(
            starts - (np.cumsum(lengths) - lengths), lengths
        )
        self.coords = np.column_stack((self.rows[self.local_rows], self.frames)).astype(
            np.uint64
        )

    def read(self, value):
        """Gather a field at covered positions, respecting broadcast dimensions."""
        if isinstance(value, _ConvertedField):
            return value.operation(self.read(value.dataset))
        if value is None:
            return None
        if not len(self.frames):
            return np.empty(0)
        shape = np.shape(value)
        if not shape:
            return np.asarray(value)
        coords = self.coords
        inverse = None
        if len(shape) == 1 or 1 in shape:
            # Read each shared value once even when many ROIs use the same frame.
            column = self.frames if shape[-1] != 1 else np.zeros_like(self.frames)
            if len(shape) == 2 and shape[0] != 1:
                column = coords[:, 0]
            unique, inverse = np.unique(column, return_inverse=True)
            if len(shape) == 1:
                coords = unique[:, None]
            elif shape[0] == 1:
                coords = np.column_stack((np.zeros_like(unique), unique))
            else:
                coords = np.column_stack((unique, np.zeros_like(unique)))
            coords = np.ascontiguousarray(coords, dtype=np.uint64)
        if isinstance(value, h5py.Dataset):
            if value.is_virtual:
                # HDF5 cannot reliably project point selections through nested
                # virtual mappings. Read the bounded tile and gather in RAM;
                # this also preserves the caller's order for reversed rows.
                first = coords.min(axis=0)
                last = coords.max(axis=0) + 1
                bounds = tuple(slice(a, b) for a, b in zip(first, last, strict=True))
                result = value[bounds][tuple((coords - first).T)]
            else:
                result = np.empty(len(coords), dtype=value.dtype)
                with (closing(value.id.get_space()) as source,
                      closing(h5py.h5s.create_simple(result.shape)) as dest):
                    source.select_elements(coords)
                    value.id.read(dest, source, result)
        else:
            result = np.asarray(value)[tuple(coords.T)]
        return result if inverse is None else result[inverse]


def _covered_curve_tiles(coverage, rows, frame_count):
    if coverage.attrs.get("version") != 1:
        raise ValueError("Unsupported rocking coverage version")
    # Bound both the number of HDF5 chunks in a selection and gather workspace.
    span = min(128, max(1, 131072 // max(1, frame_count)))
    batch = max(1, 1 + (span - 1) // abs(rows.step))
    offsets, starts, stops = (coverage[k] for k in (
        "row_offsets", "frame_start", "frame_stop",
    ))
    for start in range(0, max(1, len(rows)), batch):
        yield start, _CoveredCurveTile(
            offsets, starts, stops, rows[start:start + batch], frame_count,
        )


class _BandAxis:
    """Nearest finite motor positions, in original acquisition order."""

    def __init__(self, axis):
        self.axis = np.asarray(axis, dtype=float)
        self.indices = np.flatnonzero(np.isfinite(self.axis))
        self.values = self.axis[self.indices]
        self.minimum = np.min(self.values) if self.values.size else np.nan
        self.maximum = np.max(self.values) if self.values.size else np.nan

    def bounds(self, low, high):
        """Locate one continuous monotonic passage between the nearest endpoints."""
        if not (self.minimum <= low <= self.maximum
                and self.minimum <= high <= self.maximum):
            return None
        a = self.indices[np.argmin(np.abs(self.values - low))]
        b = self.indices[np.argmin(np.abs(self.values - high))]
        section = slice(min(a, b), max(a, b) + 1)
        steps = np.diff(self.axis[section])
        if not (np.all(np.isfinite(steps)) and
                (np.all(steps >= 0) or np.all(steps <= 0))):
            return None
        return section


class _FrameRuns:
    """Ordered, disjoint half-open intervals in original acquisition coordinates."""

    def __init__(self, starts, stops, frame_count):
        self.starts = np.asarray(starts, dtype=np.int64)
        self.stops = np.asarray(stops, dtype=np.int64)
        self.frame_count = frame_count
        if (
            self.starts.shape != self.stops.shape
            or self.starts.ndim != 1
            or np.any(self.starts < 0)
            or np.any(self.stops > frame_count)
            or np.any(self.stops <= self.starts)
            or np.any(self.starts[1:] <= self.stops[:-1])
        ):
            raise ValueError("Invalid rocking coverage runs")
        self.size = int(np.sum(self.stops - self.starts))

    @classmethod
    def from_row(cls, coverage, row, frame_count):
        """Read the covered source-frame runs for one published ROI row."""
        if coverage.attrs.get("version") != 1:
            raise ValueError("Unsupported rocking coverage version")
        begin, end = coverage["row_offsets"][row : row + 2]
        return cls(
            coverage["frame_start"][begin:end],
            coverage["frame_stop"][begin:end],
            frame_count,
        )

    def read(self, dataset, rows=()):
        """Read the selected frame hyperslabs, preserving leading row dimensions."""
        if not isinstance(dataset, (np.ndarray, _RowDataset)) and not hasattr(
            dataset, "dtype"
        ):
            dataset = np.asarray(dataset)
        prefix = () if isinstance(rows, tuple) and not rows else (rows,)
        parts = [
            dataset[prefix + (slice(a, b),)]
            for a, b in zip(self.starts, self.stops, strict=True)
        ]
        if not parts:
            return dataset[prefix + (slice(0, 0),)]
        return parts[0] if len(parts) == 1 else np.concatenate(parts, axis=-1)

    def for_bands(self, axis, roi_info):
        """Map full-axis band endpoints to compact slices, marking gaps with None."""
        if not isinstance(axis, _BandAxis):
            axis = _BandAxis(axis)
        bounds = {}
        for name, band in roi_info.items():
            if name.startswith(("sig", "bg")):
                part = axis.bounds(band["from"][0], band["to"][0])
                if part is None:
                    bounds[name] = None
                    continue
                begin, end = part.start, part.stop
                run = np.searchsorted(self.starts, begin, side="right") - 1
                bounds[name] = (
                    (begin, end) if run >= 0 and end <= self.stops[run] else None
                )
        merged = []
        for a, b in sorted(pair for pair in bounds.values() if pair is not None):
            if merged and a <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], b)
            else:
                merged.append([a, b])
        pairs = np.asarray(merged, dtype=np.int64).reshape(-1, 2)
        selected = _FrameRuns(pairs[:, 0], pairs[:, 1], self.frame_count)
        offsets = np.cumsum(selected.stops - selected.starts) - selected.stops
        slices = {}
        for name, pair in bounds.items():
            if pair is None:
                slices[name] = None
            else:
                a, b = pair
                shift = offsets[np.searchsorted(selected.starts, a, side="right") - 1]
                slices[name] = slice(a + shift, b + shift)
        return selected, slices


class _RowDataset:
    def __init__(self, dataset, rows, frames=None):
        self.dataset = dataset
        self.rows = rows
        self.frames = frames
        leading = (
            (len(range(*rows.indices(dataset.shape[0]))),)
            if isinstance(rows, slice)
            else ()
        )
        self.shape = leading + (dataset.shape[1:] if frames is None else (frames.size,))
        self.ndim = len(self.shape)
        self.attrs = getattr(dataset, "attrs", {})

    def __array__(self, dtype=None, copy=None):
        rows = self.rows
        reverse = isinstance(rows, slice) and rows.step is not None and rows.step < 0
        if reverse:
            indices = range(*rows.indices(self.dataset.shape[0]))
            rows = (slice(indices[-1], indices[0] + 1, -indices.step)
                    if indices else slice(0, 0))
        values = (
            self.dataset[rows]
            if self.frames is None
            else self.frames.read(self.dataset, rows)
        )
        if reverse:
            values = values[::-1]
        array = np.asarray(values, dtype=dtype)
        return array.copy() if copy else array

    def __getitem__(self, key):
        # Reading a tile first also supports the old [:, 0][()] idiom.
        # This allocation is bounded by the chosen curve count, never R*F.
        return np.asarray(self)[key]


class _RowGroup:
    def __init__(self, group, rows, frames=None):
        self.group = group
        self.rows = rows
        self.frames = frames
        self.attrs = getattr(group, "attrs", {})

    def __contains__(self, key):
        return key in self.group

    def __getitem__(self, key):
        dataset = self.group[key]
        if dataset.ndim == 0:
            return dataset
        frames = (
            self.frames
            if dataset.ndim == 2
            and key in {"alpha", "theta", "delta", "gamma", "gamma_arm", "delta_arm"}
            else None
        )
        if frames is None and isinstance(self.frames, _ReductionRow):
            return self.frames.row_field(dataset)
        return _RowDataset(dataset, self.rows, frames)


def _read_roi_tile(group, rows):
    result = {}
    for name, item in group.items():
        if hasattr(item, "items"):
            result[name] = _read_roi_tile(item, rows)
        else:
            if np.ndim(item):
                result[name] = item[rows]
            else:
                result[name] = item[()] if isinstance(item, h5py.Dataset) else item
    return result


class _ReductionRow:
    """One ROI's selected bands within the tile's shared counter reads."""

    def __init__(self, runs, tile, part, row, rows, sampled, metadata):
        self.runs = runs
        self.frame_count, self.size = runs.frame_count, runs.size
        self.tile, self.part = tile, part
        self.row, self.rows = row, rows
        self.sampled, self.metadata = sampled, metadata

    def read(self, dataset, rows=()):
        """Gather a dataset once per tile and expose this ROI's frame values."""
        if isinstance(dataset, _ConvertedField):
            return dataset.operation(self.read(dataset.dataset, rows))
        if not isinstance(dataset, h5py.Dataset):
            return self.runs.read(dataset, rows)
        if dataset not in self.sampled:
            self.sampled[dataset] = self.tile.read(dataset)
        values = self.sampled[dataset][self.part]
        if dataset.ndim == 2 and isinstance(rows, slice):
            return values[None, :]
        return values

    def row_field(self, dataset):
        """Read ROI metadata for the tile and preserve the leading row axis."""
        if dataset not in self.metadata:
            self.metadata[dataset] = dataset[self.rows]
        return self.metadata[dataset][self.row:self.row + 1]


def _reduction_selections(group, count, tile_size, axis):
    """Batch integration bounds, coverage and requested fields for neighbouring ROIs."""
    coverage = group.get("coverage")
    if coverage is None:
        for start in range(0, count, tile_size):
            yield slice(start, min(start + tile_size, count)), None
        return
    if coverage.attrs.get("version") != 1:
        raise ValueError("Unsupported rocking coverage version")
    band_axis = _BandAxis(axis)
    for start in range(0, count, tile_size):
        end = min(start + tile_size, count)
        rows = slice(start, end)
        bands = _read_roi_tile(group["integration"], rows)
        offsets = coverage["row_offsets"][start:end + 1]
        if len(offsets) != end - start + 1 or np.any(np.diff(offsets) < 0):
            raise ValueError("Invalid rocking coverage offsets")
        extent = slice(offsets[0], offsets[-1])
        starts, stops = (coverage[key][extent] for key in ("frame_start", "frame_stop"))
        offsets -= offsets[0]
        selections = []
        for i in range(end - start):
            roi_info = _read_roi_tile(bands, slice(i, i + 1))
            part = slice(offsets[i], offsets[i + 1])
            runs = _FrameRuns(starts[part], stops[part], len(axis))
            frames, slices = runs.for_bands(band_axis, roi_info)
            selections.append((roi_info, frames, slices))
        selected = [frames for _, frames, _ in selections]
        run_offsets = np.cumsum([0, *(len(f.starts) for f in selected)])
        tile = _CoveredCurveTile(
            run_offsets, np.concatenate([f.starts for f in selected]),
            np.concatenate([f.stops for f in selected]), range(start, end),
            len(axis), row_origin=start,
        )
        sampled, metadata = {}, {}
        first = 0
        for i, (info, frames, slices) in enumerate(selections):
            part = slice(first, first + frames.size)
            selection = _ReductionRow(frames, tile, part, i, rows, sampled, metadata)
            yield slice(start + i, start + i + 1), (info, selection, slices)
            first = part.stop


def _store_reduced_tile(result, tile, rows, count):
    """Fill scalar-per-curve outputs, releasing each processed tile immediately."""
    for key, value in tile.items():
        if isinstance(value, dict):
            _store_reduced_tile(result.setdefault(key, {}), value, rows, count)
        elif isinstance(value, np.ndarray) and value.size:
            if key not in result:
                result[key] = np.empty((count, *value.shape[1:]), dtype=value.dtype)
            result[key][rows] = value
        else:
            # Unused corrections are empty arrays. Metadata is common to the line.
            result[key] = value
