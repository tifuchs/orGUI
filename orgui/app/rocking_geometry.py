"""Detector ROI and scan-frame geometry for rocking curves."""

from operator import index

import numpy as np


def background_strip_support(entry, rows, mask=None):
    """Test whether any strip pixel in each ROI survives clipping and masking."""
    if "rectangles" in entry:
        strips = entry["rectangles"][1:, rows]
    else:
        strips = np.array([
            [((x.start, x.stop), (y.start, y.stop))
             for x, y in (entry["rois"][key][row] for row in rows)]
            for key in ("left", "right", "top", "bottom")
        ])
    possible = (strips[..., 1] > strips[..., 0]).all(axis=2).any(axis=0)
    if mask is not None:
        for i in np.flatnonzero(possible):
            possible[i] = any(
                not mask[y0:y1, x0:x1].all() for (x0, x1), (y0, y1) in strips[:, i]
            )
    return possible


def requested_background_strips(entry, rows):
    """Use the requested widths before clipping, or the supplied script rectangles."""
    if "use_background_strips" in entry:
        return np.full(len(rows), entry["use_background_strips"], dtype=bool)
    return background_strip_support(entry, rows)


def nearest_peak_frames(axes_deg):
    """Return the earliest nearest frame and a validity flag for each peak.

    Each pair contains measured motor angles (frames or curves by frames) and
    one predicted angle per curve, in degrees. Sum squared circular distances
    across the supplied motors. A frame must be finite on all supplied axes.
    """
    distance = None
    for measured, peak in axes_deg:
        delta = (measured - peak[:, None] + 180.0) % 360.0 - 180.0
        np.square(delta, out=delta)
        if distance is None:
            distance = delta
        else:
            distance += delta
    # Map NaN distances to infinity in place. argmin prefers the earliest
    # source frame on a tie, including repeated visits to the same angle.
    np.fmin(distance, np.inf, out=distance)
    nearest = np.argmin(distance, axis=1)
    return nearest, np.isfinite(distance[np.arange(nearest.size), nearest])


def rocking_geometry_prepare_bytes(roi_count, detector_shape, *, repair=False):
    """Bound numeric storage for rectangle preparation, sorting and repair coverage.

    Includes the five int64 rectangle arrays and their angle-sorted copy.
    Input detector fields, upstream projection and native plans are additional.
    The three operations run consecutively, so their scratch does not overlap.
    """
    rows = index(roi_count)
    height, width = map(index, detector_shape)
    if rows < 0 or min(height, width) <= 0:
        raise ValueError("Expected a nonnegative ROI count and positive detector shape")
    rectangles = 5 * rows * 4 * np.dtype(np.int64).itemsize
    # Allow input conversions, both-axis grouped median sorts and their
    # workspace, and the floating-point arrays used for clipping and rounding.
    prepare = rectangles + 384 * rows
    # np.take with its default bounds checking can buffer its output. Selecting
    # validated ranks with mode='clip' only needs the two rectangle arrays.
    reorder = 3 * rectangles
    coverage = 0
    if repair:
        itemsize = 4 if rows <= np.iinfo(np.int32).max else 8
        coverage = (
            2 * rectangles + itemsize * (height + 1) * (width + 1) + height * width
        )
    # NumPy iterators may buffer strided inputs/outputs (notably the two
    # in-place cumulative sums over the cropped detector array). This
    # allowance also covers the corners' indexed updates.
    iterator_bytes = 4 * np.getbufsize() * np.dtype(np.float64).itemsize
    return max(prepare, reorder, coverage) + iterator_bytes


def pixel_edge(index):
    """Return the pyFAI coordinate of the edge before pixel index ``index``."""
    return index - 0.5


def _center_bounds(xy, size_xy, limits_xy, *, historical=False):
    """Return clipped half-open slices for pixel-centred detector coordinates.

    A single pixel uses the nearest index (ties to even). Preserve the
    original placement of larger windows and of all historical extractions.
    """
    centers = np.clip(xy, 0, limits_xy)
    half = size_xy // 2
    starts = np.rint(centers - half)
    stops = np.rint(centers + half)
    odd = (size_xy % 2) != 0
    extend_left = centers >= pixel_edge(np.floor(centers) + 1)
    if not historical:
        # For one pixel both rounded bounds already equal the nearest index.
        # Keep the last available pixel if rounding reaches the detector stop.
        extend_left = extend_left & ((size_xy != 1) | (starts == limits_xy))
    starts -= odd & extend_left
    stops += odd & ~extend_left
    return np.clip(starts, 0, limits_xy), np.clip(stops, 0, limits_xy)


def rebuild_rocking_bounds(center, clipped_size, limit):
    """Infer half-open pixel bounds for a historical centered rocking ROI.

    Apply the historical extraction rule to all possible nominal pixel sizes.
    A one-pixel slice must describe the counts originally read, even when
    the predicted centre lies outside that pixel's physical edges.
    Return (start, stop, ambiguous). Edges are NaN without a unique solution.
    Only multiple distinct candidate intervals set the ambiguity flag.
    """
    center, size = np.broadcast_arrays(center, clipped_size)
    valid = np.isfinite(center) & (size > 0) & (size <= limit)
    start = np.full(center.shape, np.nan)
    ambiguous = np.zeros(center.shape, dtype=bool)
    # Increasing the nominal size by four extends *both* unclipped edges
    # by two pixels. This preserves the writer's half-to-even tie behavior.
    # Within each such series the intervals are nested, so binary search
    # finds its only possible interval of the requested clipped width.
    for first in (1, 2, 3, 4):
        count = (2 * limit + 2 - first) // 4 + 1
        low = np.zeros(center.shape, dtype=np.intp)
        high = np.full(center.shape, count, dtype=np.intp)
        while np.any(low < high):
            mid = (low + high) // 2
            left, right = _center_bounds(
                center, first + 4 * mid, limit, historical=True
            )
            smaller = (right - left < size) & (low < high)
            high = np.where(smaller, high, mid)
            low = np.where(smaller, mid + 1, low)
        left, right = _center_bounds(center, first + 4 * low, limit, historical=True)
        match = valid & (low < count) & (right - left == size)
        ambiguous |= match & np.isfinite(start) & (start != left)
        start = np.where(match, left, start)
    start[ambiguous] = np.nan
    return start, start + size, ambiguous


def _strip_edges(start, stop, limits_xy, strips):
    """Return the four outer edges given center bounds in detector (x, y)."""
    left, right, top, bottom = strips
    width, height = limits_xy
    return (
        np.clip(start[..., 0] - left, 0, width),
        np.clip(stop[..., 0] + right, 0, width),
        np.clip(start[..., 1] - top, 0, height),
        np.clip(stop[..., 1] + bottom, 0, height),
    )


def _background_slice_keys(centers, detector_shape, strips):
    """Adapt shared numeric strip edges to the legacy four lists of slice pairs."""
    if len(centers) == 0:
        return [], [], [], []
    start = np.array([(x.start, y.start) for x, y in centers], dtype=np.float64)
    stop = np.array([(x.stop, y.stop) for x, y in centers], dtype=np.float64)
    left, right, top, bottom = _strip_edges(start, stop, detector_shape[::-1], strips)
    # Keep the transverse slice supplied by the center callback, including its step.
    return (
        [(slice(int(edge), x.start), y) for (x, y), edge in zip(centers, left)],
        [(slice(x.stop, int(edge)), y) for (x, y), edge in zip(centers, right)],
        [(x, slice(int(edge), y.start)) for (x, y), edge in zip(centers, top)],
        [(x, slice(y.stop, int(edge))) for (x, y), edge in zip(centers, bottom)],
    )


def _line_spacing_size(xy):
    """Return the automatic ROI size along each supplied detector axis in pixels."""
    return np.ceil(np.median(np.abs(np.diff(xy, axis=0)), axis=0))


def _auto_sizes(xy, line_index, sizes, automatic):
    """Apply ceil(median(abs(diff))) separately within each non-singleton line."""
    same_line = line_index[1:] == line_index[:-1]
    if not same_line.any():
        return
    if same_line.all():
        sizes[:, automatic] = _line_spacing_size(xy[:, automatic])
        return
    group = np.empty(len(xy), dtype=np.intp)
    group[0] = 0
    np.cumsum(~same_line, out=group[1:])
    # Each line contributes one fewer spacing than points. Sorting within
    # groups keeps memory proportional to the actual number of visible ROIs.
    spacing = np.abs(np.diff(xy, axis=0)[same_line]).T
    spacing_group = np.broadcast_to(group[1:][same_line], spacing.shape)
    order = np.lexsort((spacing, spacing_group), axis=1)
    sorted_spacing = np.take_along_axis(spacing, order, axis=1)
    counts = np.bincount(group) - 1
    stop = counts.cumsum()
    multi = counts > 0
    middle = stop[multi] - 1 - (counts[multi] - 1) // 2
    lower_middle = middle - (counts[multi] % 2 == 0)
    by_line = np.zeros((len(counts), 2), dtype=np.float64)
    by_line[multi] = np.ceil(
        (sorted_spacing[:, lower_middle] + sorted_spacing[:, middle]).T * 0.5
    )
    np.copyto(sizes, by_line[group], where=multi[group, None] & automatic)


def prepare_rocking_rectangles(
    xy,
    line_index,
    detector_shape,
    size_xy,
    strips,
    *,
    auto_size_xy=(False, False),
    size_exact=None,
):
    """Prepare center, left, right, top and bottom rectangles in detector pixels.

    :param xy: Visible detector centers in original sampling order, shape (N, 2).
    :param line_index: Nondecreasing integer line ordinals of the N centers.
    :param detector_shape: Detector height and width in image array order.
    :param size_xy: Nominal horizontal and vertical ROI sizes in pixels.
    :param strips: Background strip widths in left, right, top, bottom order.
    :param auto_size_xy: Axes whose per-line spacing sets the signal ROI size.
    :param size_exact: Optional per-point sizes from ROIutils.calc_corrections.
    :returns: Contiguous int64 array (5, N, 2, 2). Each rectangle stores
        (x, y) axes with inclusive start and exclusive stop on each axis.
    """
    xy = np.asarray(xy, dtype=np.float64)
    lines = np.asarray(line_index)
    shape = np.asarray(detector_shape)
    background = np.asarray(strips)
    automatic = np.asarray(auto_size_xy, dtype=bool)
    if xy.ndim != 2 or xy.shape[1] != 2 or not np.isfinite(xy).all():
        raise ValueError("xy must contain finite (x, y) detector coordinates")
    if (
        lines.shape != (len(xy),)
        or (lines.size and lines.dtype.kind not in "iu")
        or np.any(lines[1:] < lines[:-1])
    ):
        raise ValueError("Expected one ordered integer line index per center")
    if shape.shape != (2,) or shape.dtype.kind not in "iu" or np.any(shape <= 0):
        raise ValueError("Expected positive integer detector height and width")
    if (
        background.shape != (4,)
        or background.dtype.kind not in "iu"
        or np.any(background < 0)
        or np.any(background > np.iinfo(np.int64).max)
    ):
        raise ValueError("Expected four nonnegative integer background widths")
    if automatic.shape != (2,):
        raise ValueError("Expected horizontal and vertical automatic size flags")
    size = np.asarray(size_xy if size_exact is None else size_exact, dtype=np.float64)
    expected = (2,) if size_exact is None else xy.shape
    if size.shape != expected or not np.isfinite(size).all() or np.any(size < 0):
        raise ValueError("Expected finite nonnegative ROI sizes in (x, y) order")
    if automatic.any():
        size = np.broadcast_to(size, xy.shape).copy()
        _auto_sizes(xy, lines, size, automatic)
    limits = shape[::-1]
    start, stop = _center_bounds(xy, size, limits)
    rectangles = np.empty((5, len(xy), 2, 2), dtype=np.int64)
    rectangles[0, :, :, 0] = start
    rectangles[0, :, :, 1] = stop
    rectangles[1:] = rectangles[0]
    left, right, top, bottom = _strip_edges(start, stop, limits, background)
    rectangles[1, :, 0, 0] = left
    rectangles[1, :, 0, 1] = start[:, 0]
    rectangles[2, :, 0, 0] = stop[:, 0]
    rectangles[2, :, 0, 1] = right
    rectangles[3, :, 1, 0] = top
    rectangles[3, :, 1, 1] = start[:, 1]
    rectangles[4, :, 1, 0] = stop[:, 1]
    rectangles[4, :, 1, 1] = bottom
    return rectangles


def rocking_repair_region(center, detector_shape):
    """Return the union of the center rectangles for the repair covariance plan.

    :param center: Integer pixel bounds of shape (N, 2, 2), x axis first,
        with exclusive stops as returned by :func:`prepare_rocking_rectangles`.
    :param detector_shape: Detector height and width in image array order.
    :returns: Boolean detector image. Preparation also uses a signed
        (height + 1, width + 1) corner-count array, normally int32.
    """
    center = np.asarray(center)
    height, width = detector_shape
    if center.ndim != 3 or center.shape[1:] != (2, 2) or center.dtype.kind not in "iu":
        raise ValueError("Expected integer center rectangles in (x, y) order")
    x0, x1 = center[:, 0, 0], center[:, 0, 1]
    y0, y1 = center[:, 1, 0], center[:, 1, 1]
    if (
        np.any(x0 < 0)
        or np.any(x0 > x1)
        or np.any(x1 > width)
        or np.any(y0 < 0)
        or np.any(y0 > y1)
        or np.any(y1 > height)
    ):
        raise ValueError("Repair rectangles must already be clipped to the detector")
    dtype = np.int32 if len(center) <= np.iinfo(np.int32).max else np.int64
    corners = np.zeros((height + 1, width + 1), dtype=dtype)
    np.add.at(corners, (y0, x0), 1)
    np.add.at(corners, (y1, x0), -1)
    np.add.at(corners, (y0, x1), -1)
    np.add.at(corners, (y1, x1), 1)
    counts = corners[:-1, :-1]
    np.cumsum(counts, axis=0, dtype=dtype, out=counts)
    np.cumsum(counts, axis=1, dtype=dtype, out=counts)
    return counts > 0
