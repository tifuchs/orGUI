"""Bounded HDF5 views and assembly of reduced rocking results."""

import numpy as np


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
