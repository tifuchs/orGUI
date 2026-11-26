"""Batch detector projection and adaptive sampling of reciprocal-space lines."""

import logging

import numpy as np

logger = logging.getLogger(__name__)


def _projection_bytes_per_point(omega_readbacks_rad):
    # Two diffraction solutions, refraction, clipping and sort workspace.
    size = 1024
    if omega_readbacks_rad is None:
        return size
    omega = np.asarray(omega_readbacks_rad)
    if not omega.size:
        return size
    # calcReflection additionally broadcasts each point against an offset
    # for every represented turn. Bounding the distinct turns needs only
    # the range and number of motor readbacks, including nonmonotone scans.
    branches = omega.size
    with np.errstate(over="ignore", invalid="ignore"):
        span = (np.max(omega) - np.min(omega)) / (2 * np.pi)
    if np.isfinite(span):
        branches = min(branches, int(np.ceil(span)) + 1)
    return size + 40 * branches


def _grid_counts(maximum, widths, max_points):
    with np.errstate(over="ignore"):
        intervals = np.rint(maximum / widths)
    if np.any(intervals + 1 > max_points):
        raise MemoryError("Reciprocal-space sampling exceeds the rocking RAM limit")
    if np.any(intervals < 0):
        raise ValueError("Maximum sampling distance must admit a nonempty grid")
    return intervals.astype(np.int64) + 1


def _sample_lines(
    calc, h0, h1, indices, count, maximum, which, shape, offset, max_points
):
    total = int(count.sum())
    # Two diffraction solutions, refraction transforms, detector projection,
    # ragged indices and their sort workspace coexist during sampling.
    if total > max_points or np.any(count < 1):
        raise MemoryError("Reciprocal-space sampling exceeds the rocking RAM limit")
    start = np.cumsum(count) - count
    group = np.repeat(np.arange(len(count)), count)
    point = np.arange(total) - start[group]
    step = maximum / np.maximum(count - 1, 1)
    s = point * step[group]
    s[(count[group] > 1) & (point == count[group] - 1)] = maximum
    idx = indices[group]
    hkl = h0[idx] + h1[idx] * s[:, None]
    ref = calc(hkl)
    xy = np.asarray(ref[f"xy_{which}"]).reshape(-1, 2)
    # The legacy detector mask is applied before the pixel offsets.
    visible = ((xy >= 0) & (xy < shape[::-1])).all(axis=1)
    return (
        group[visible],
        point[visible],
        xy[visible] + offset,
        s[visible],
        np.asarray(ref[f"angles_{which}"]).reshape(-1, 6)[visible],
        hkl[visible],
        step,
    )


def _spacing(projected, line_count):
    groups, _, xy, *_ = projected
    same = groups[:-1] == groups[1:]
    distance = np.linalg.norm(np.diff(xy, axis=0)[same], axis=1)
    group = groups[1:][same]
    order = np.lexsort((distance, group))
    count = np.bincount(group, minlength=line_count)
    stop = np.cumsum(count)
    valid = count > 0
    mid = stop[valid] - 1 - (count[valid] - 1) // 2
    spacing = np.full(line_count, np.inf)
    spacing[valid] = (
        distance[order[mid]] + distance[order[mid - (count[valid] % 2 == 0)]]
    ) * 0.5
    return spacing


def _adaptive_widths(spacings, widths, initial):
    """Solve the same bracketed one-pixel equation simultaneously across lines."""
    target = 1.0000001
    which = np.flatnonzero(initial < 1)
    if not len(which):
        return widths
    xprev = widths[which].copy()
    xcur = np.full_like(xprev, 5.0)
    fprev = initial[which] - target
    fcur = spacings(which, xcur) - target
    bracket = fcur >= 0
    if not np.all(bracket):
        logger.warning(
            "Cannot resolve detector sampling for line indices %s; "
            "using the configured step",
            which[~bracket],
        )
    which, xprev, xcur = which[bracket], xprev[bracket], xcur[bracket]
    fprev, fcur = fprev[bracket], fcur[bracket]
    try:
        from ._roi_sum_cpp import _brent_rocking_widths
    except ImportError:
        _brent_rocking_widths = None
    if _brent_rocking_widths is not None and which.size:
        widths[which] = _brent_rocking_widths(which, xprev, fprev, fcur, spacings)
        return widths
    xblk, fblk = xprev.copy(), fprev.copy()
    spre = xcur - xprev
    scur = spre.copy()
    # Brent's sequential convergence control is shared by the entire batch.
    # Grid construction, geometry and every per-line update are array operations.
    for _ in range(100):
        if not len(which):
            break
        reset = (fprev != 0) & (fcur != 0) & (np.signbit(fprev) != np.signbit(fcur))
        xblk[reset], fblk[reset] = xprev[reset], fprev[reset]
        spre[reset] = scur[reset] = xcur[reset] - xprev[reset]
        swap = np.abs(fblk) < np.abs(fcur)
        xprev[swap], fprev[swap] = xcur[swap], fcur[swap]
        xcur[swap], fcur[swap] = xblk[swap], fblk[swap]
        xblk[swap], fblk[swap] = xprev[swap], fprev[swap]
        delta = (2e-12 + 4 * np.finfo(float).eps * np.abs(xcur)) / 2
        bisect = (xblk - xcur) / 2
        done = (fcur == 0) | (np.abs(bisect) < delta)
        widths[which[done]] = xcur[done]
        if done.all():
            break
        with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
            prev = (fprev - fcur) / (xprev - xcur)
            blk = (fblk - fcur) / (xblk - xcur)
            trial = np.where(
                xprev == xblk,
                -fcur * (xcur - xprev) / (fcur - fprev),
                -fcur * (fblk * blk - fprev * prev) / (blk * prev * (fblk - fprev)),
            )
        interp = (
            (np.abs(spre) > delta)
            & (np.abs(fcur) < np.abs(fprev))
            & (2 * np.abs(trial) < np.minimum(np.abs(spre), 3 * np.abs(bisect) - delta))
        )
        spre = np.where(interp, scur, bisect)
        scur = np.where(interp, trial, bisect)
        active = ~done
        xprev, fprev = xcur[active], fcur[active]
        xcur = (
            xprev
            + np.where(np.abs(scur) > delta, scur, np.copysign(delta, bisect))[active]
        )
        which = which[active]
        xblk, fblk, spre, scur = xblk[active], fblk[active], spre[active], scur[active]
        fcur = spacings(which, xcur) - target
    else:
        raise RuntimeError("Adaptive detector sampling failed to converge")
    return widths


def prepare_line_samples(
    calc,
    lines,
    seed,
    maximum,
    intersection,
    shape,
    offset,
    budget,
    *,
    adaptive,
    omega_readbacks_rad=None,
):
    """Project a batch of reciprocal-space lines with independent sampling in r.l.u.

    The returned line records retain original sampling-point indices, selected
    intersection angles in radians and detector coordinates in pixels.

    :param omega_readbacks_rad: Original omega trajectory in radians used by
        the reflection calculator to choose an angular branch.
    """
    if not len(lines):
        return []
    if not np.isfinite(seed) or seed <= 0 or not np.isfinite(maximum):
        raise ValueError("Expected a finite positive sampling step and finite maximum")
    h0 = np.asarray([line["H_0"] for line in lines], dtype=float)
    h1 = np.asarray([line["H_1"] for line in lines], dtype=float)
    ids = np.arange(len(lines))
    widths = np.full(len(lines), seed, dtype=float)
    point_bytes = _projection_bytes_per_point(omega_readbacks_rad)
    max_points = budget // point_bytes

    def sample(which, counts):
        return _sample_lines(
            calc,
            h0,
            h1,
            which,
            counts,
            maximum,
            intersection,
            shape,
            offset,
            max_points,
        )

    counts = _grid_counts(maximum, widths, max_points)
    data = sample(ids, counts)
    if adaptive:
        spacing = _spacing(data, len(lines))
        if (spacing < 1).any():
            del data
            # Trial widths with the same rounded grid give identical
            # coordinates. Cache only their scalar median in pixel units.
            upper_count = _grid_counts(maximum, np.array([5.0]), max_points)[0]
            stride = int(max(counts.max(), upper_count)) + 1
            cache_bytes = len(lines) * stride * np.dtype(np.float64).itemsize
            if cache_bytes > budget:
                raise MemoryError(
                    "Reciprocal-space sampling exceeds the rocking RAM limit"
                )
            max_points = (budget - cache_bytes) // point_bytes
            cache = np.full((len(lines), stride), np.nan)
            cache[ids, counts] = spacing

            def spacings(which, trial):
                count = _grid_counts(maximum, trial, max_points)
                values = cache[which, count]
                missing = np.isnan(values)
                if missing.any():
                    subset = which[missing]
                    count = count[missing]
                    values[missing] = _spacing(sample(subset, count), len(subset))
                    cache[subset, count] = values[missing]
                return values

            widths = _adaptive_widths(spacings, widths, spacing)
            del cache
            max_points = budget // point_bytes
            counts = _grid_counts(maximum, widths, max_points)
            data = sample(ids, counts)
    groups, points, xy, s, angles, hkl, effective = data
    effective = np.where(counts == 1, widths, effective)
    bounds = np.searchsorted(groups, np.arange(len(lines) + 1))
    entries = []
    # Only heterogeneous publication metadata is split into line records.
    for i, line in enumerate(lines):
        part = slice(bounds[i], bounds[i + 1])
        entry = dict(
            xy=xy[part],
            point_indices=points[part],
            intersection=intersection,
            name=("rocking_[{:.2f} {:.2f} {:.2f}]_H0_[{:.2f} {:.2f} {:.2f}]_H1").format(
                *h0[i], *h1[i]
            ),
            reflections=dict(
                angles=angles[part],
                H_0=h0[i],
                H_1=h1[i],
                s_masked=s[part],
                hkl_masked=hkl[part],
            ),
        )
        if "id" in line:
            entry.update(id=line["id"], effective_delta_s=effective[i])
        entries.append(entry)
    return entries
