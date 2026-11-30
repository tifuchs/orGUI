"""Packed counting with NumPy for rectangular ROIs and fixed detector fields."""

from operator import index
from threading import Lock

import numpy as np

from .rocking_schedule import RockingMemoryCosts


def numpy_packed_roi_memory_costs(center, left, right, top, bottom, *, has_background):
    """Size a packed NumPy plan before expanding its rectangle pixel addresses.

    Inputs are validated integer pixel bounds in (ROI, x/y, low/high) order.
    The caller budgets resident detector fields and any input conversions
    separately. The estimate itself needs at most 32 bytes per ROI.
    """
    rows = len(center)
    fields = 12 if has_background else 8
    size_index = np.dtype(np.intp).itemsize
    slots = 0
    # Five geometry families, independent of image, ROI or pixel count.
    for rectangles in (center, left, right, top, bottom):
        if rectangles.shape != (rows, 2, 2) or rectangles.dtype != np.int64:
            raise ValueError("expected matching int64 ROI rectangle arrays")
        widths = rectangles[:, 0, 1] - rectangles[:, 0, 0]
        heights = rectangles[:, 1, 1] - rectangles[:, 1, 0]
        np.multiply(widths, heights, out=widths)
        np.maximum(widths, 1, out=widths)
        slots += int(widths.sum(dtype=np.int64))
    shared = slots * (size_index + 9) + (5 * rows + 1) * size_index + 8 * rows * fields
    worker = 9 * slots + 5 * rows * (8 + size_index)
    # During prepare, pixel generation temporarily retains the rectangle
    # index, offsets within the rectangle, stride and pixel arithmetic.
    # The static counters then use one complete worker scratch.
    return RockingMemoryCosts(
        shared_bytes=shared,
        prepare_bytes=400 * rows + max(64 * slots, worker),
        worker_bytes=worker,
    )


class _Scratch:
    def __init__(self, plan):
        self.owner = plan
        self.lock = Lock()
        self.values = np.empty(plan._pixels.size, dtype=np.float64)
        self.invalid = np.empty(plan._pixels.size, dtype=bool)
        self.starts = np.empty(plan._offsets.size - 1, dtype=np.intp)
        self.sums = np.empty(self.starts.shape, dtype=np.float64)


class _NumpyPackedRoiPlan:
    """Store the pixel addresses and fixed counters for a sorted ROI list."""

    def __init__(self, mask, correction, center, left, right, top, bottom, background):
        self._shape = mask.shape
        if mask.ndim != 2 or not mask.size:
            raise ValueError("the detector mask must be a nonempty 2D array")
        if correction.shape != mask.shape or (
            background is not None and background.shape != mask.shape
        ):
            raise ValueError("detector fields must have the same shape as the mask")
        regions = np.stack((center, left, right, top, bottom), axis=1)
        if regions.ndim != 4 or regions.shape[2:] != (2, 2):
            raise ValueError("ROI rectangles must have shape (ROI, 2, 2)")
        self._roi_count = len(regions)
        corners = regions.reshape(-1, 2, 2)
        lower = corners[:, :, 0]
        upper = corners[:, :, 1]
        if (
            np.any(lower < 0)
            or np.any(upper < lower)
            or np.any(upper > mask.shape[::-1])
        ):
            raise ValueError("ROI bounds must lie inside the image")

        width, height = (upper - lower).T
        area = width * height
        # An empty rectangle gets a single masked address so reduceat produces
        # a zero for that rectangle even when its neighbour is nonempty.
        slots = np.maximum(area, 1)
        self._offsets = np.empty(len(slots) + 1, dtype=np.intp)
        self._offsets[0] = 0
        np.cumsum(slots, out=self._offsets[1:])
        rect = np.repeat(np.arange(len(slots), dtype=np.intp), slots)
        within = np.arange(len(rect), dtype=np.intp) - self._offsets[rect]
        stride = np.maximum(width, 1)[rect]
        self._pixels = (
            (lower[rect, 1] + within // stride) * mask.shape[1]
            + lower[rect, 0]
            + within % stride
        ).astype(np.intp, copy=False)
        self._invalid = area[rect] == 0
        self._pixels[self._invalid] = 0
        self._invalid |= mask.ravel()[self._pixels]
        del rect, within, stride

        self._pixel_correction = correction.ravel()[self._pixels]
        self._pixel_correction[~np.isfinite(self._pixel_correction)] = 0.0
        self.field_count = 8 if background is None else 12
        self._static = np.zeros((self._roi_count, self.field_count), dtype=np.float64)
        scratch = self.make_scratch()
        if self._roi_count and background is not None:
            self._sum_field(
                background, 0, self._roi_count, self._static[:, 8:12], scratch
            )
        self.scratch_bytes = (
            scratch.values.nbytes
            + scratch.invalid.nbytes
            + scratch.starts.nbytes
            + scratch.sums.nbytes
        )
        self.storage_bytes = (
            self._pixels.nbytes
            + self._offsets.nbytes
            + self._invalid.nbytes
            + self._pixel_correction.nbytes
            + self._static.nbytes
        )

    def make_scratch(self):
        """Allocate private work arrays once per concurrent worker."""
        return _Scratch(self)

    def _sum_field(self, image, first, stop, out, scratch):
        region_first, region_stop = 5 * first, 5 * stop
        start, end = self._offsets[region_first], self._offsets[region_stop]
        values = scratch.values[: end - start]
        invalid = scratch.invalid[: end - start]
        starts = scratch.starts[: region_stop - region_first]
        sums = scratch.sums[: len(starts)]
        # All prepared addresses lie within the detector. The 'raise' mode of
        # np.take buffers its output even for this case.
        np.take(image.ravel(), self._pixels[start:end], out=values, mode="clip")
        np.isfinite(values, out=invalid)
        np.logical_not(invalid, out=invalid)
        np.logical_or(invalid, self._invalid[start:end], out=invalid)
        np.copyto(values, 0.0, where=invalid)
        np.subtract(self._offsets[region_first:region_stop], start, out=starts)

        def reduce(columns):
            np.add.reduceat(values, starts, out=sums)
            by_roi = sums.reshape(-1, 5)
            columns[:, 0] = by_roi[:, 0]
            np.sum(by_roi[:, 1:], axis=1, out=columns[:, 2])

        reduce(out)
        np.logical_not(invalid, out=values)
        reduce(out[:, 1:])
        if out.shape[1] >= 8:
            # Apply the identical per-frame pixel selection to the factor map.
            np.copyto(values, self._pixel_correction[start:end])
            np.copyto(values, 0.0, where=invalid)
            reduce(out[:, 4:])
            out[:, 5] = out[:, 1]
            out[:, 7] = out[:, 3]

    def _write_range(self, image, first, stop, out, scratch):
        if first < stop:
            out[:] = self._static[first:stop]
            self._sum_field(image, first, stop, out, scratch)

    def _sum_into(self, image, first, stop, out, scratch, cyclic):
        first, stop = index(first), index(stop)
        count = self._roi_count
        if not (0 <= first <= count and first <= stop <= first + count):
            raise ValueError("invalid active ROI range")
        if not cyclic and stop > count:
            raise ValueError("invalid active ROI range")
        if (
            not isinstance(image, np.ndarray)
            or image.shape != self._shape
            or image.dtype != np.float64
            or not image.flags.c_contiguous
        ):
            raise ValueError("image must be a C-contiguous float64 detector array")
        if (
            not isinstance(out, np.ndarray)
            or out.shape != (stop - first, self.field_count)
            or out.dtype != np.float64
            or not out.flags.c_contiguous
            or not out.flags.writeable
            or np.shares_memory(image, out)
        ):
            raise ValueError(
                "out must be a writable disjoint C-contiguous float64 counter array"
            )
        if not isinstance(scratch, _Scratch) or scratch.owner is not self:
            raise ValueError("scratch must belong to this ROI plan")
        if not scratch.lock.acquire(blocking=False):
            raise ValueError("scratch is in use by another worker")
        try:
            split = min(stop, count)
            self._write_range(image, first, split, out[: split - first], scratch)
            if stop > count:
                self._write_range(image, 0, stop - count, out[split - first :], scratch)
        finally:
            scratch.lock.release()

    def sum_into(self, image, first, stop, out, scratch):
        """Write all counters for the contiguous half-open ROI range to out."""
        self._sum_into(image, first, stop, out, scratch, False)

    def sum_cyclic_into(self, image, first, stop, out, scratch):
        """Write at most one cycle of ROIs, wrapping stop across the angular seam."""
        self._sum_into(image, first, stop, out, scratch, True)
