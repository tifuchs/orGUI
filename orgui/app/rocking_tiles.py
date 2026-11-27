"""Bounded HDF5 views and assembly of reduced rocking results."""

from contextlib import closing

import h5py
import numpy as np


class _CoveredCurveTile:
    """Covered samples in output order, with one file selection per counter."""

    def __init__(self, offsets, starts, stops, rows, frame_count):
        self.rows = np.asarray(rows, dtype=np.intp)
        first = min(rows, default=0)
        last = max(rows, default=-1)
        offsets = offsets[first:last + 2]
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
        prefix = () if rows == () else (rows,)
        parts = [
            dataset[prefix + (slice(a, b),)]
            for a, b in zip(self.starts, self.stops, strict=True)
        ]
        if not parts:
            return dataset[prefix + (slice(0, 0),)]
        return parts[0] if len(parts) == 1 else np.concatenate(parts, axis=-1)

    def for_bands(self, axis, roi_info):
        """Map full-axis band endpoints to compact slices, marking gaps with None."""
        bounds = {}
        for name, band in roi_info.items():
            if name.startswith(("sig", "bg")):
                a = int(np.argmin(np.abs(axis - band["from"][0])))
                b = int(np.argmin(np.abs(axis - band["to"][0])))
                begin, end = min(a, b), max(a, b) + 1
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
        values = (
            self.dataset[self.rows]
            if self.frames is None
            else self.frames.read(self.dataset, self.rows)
        )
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
        self.attrs = group.attrs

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
        return _RowDataset(dataset, self.rows, frames)


def _read_roi_tile(group, rows):
    result = {}
    for name, item in group.items():
        if hasattr(item, "items"):
            result[name] = _read_roi_tile(item, rows)
        else:
            result[name] = item[rows] if item.ndim else item[()]
    return result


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
