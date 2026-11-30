# /*##########################################################################
#
# Copyright (c) 2020-2025 Timo Fuchs
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in
# all copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
# THE SOFTWARE.
#
# ###########################################################################*/
__author__ = "Timo Fuchs"
__credits__ = []
__copyright__ = "Copyright 2025 Timo Fuchs"
__license__ = "MIT License"
__maintainer__ = "Timo Fuchs"
__email__ = "tfuchs@cornell.edu"

import logging
import concurrent.futures
import threading
import numpy as np

from . import _peak_search_accel

logger = logging.getLogger(__name__)


def center_of_mass(img, mask=()):
    M = img[mask].sum()

    # y_indices is the row index (0,1,2...), x_indices is the column index (0,1,2...)
    y_indices, x_indices = np.indices(img.shape)

    # Compute weighted sums along each axis
    x_center = (img[mask] * x_indices[mask]).sum() / M
    y_center = (img[mask] * y_indices[mask]).sum() / M

    return x_center, y_center


def center_of_mass_1d(arr, mask=()):
    M = arr[mask].sum()
    indices = np.squeeze(np.indices(arr.shape))

    # Compute weighted sums
    com = (arr[mask] * indices[mask]).sum() / M

    return com


def roiCoords(yxcenter, yxsize, det_shape):
    ydetsize, xdetsize = det_shape
    ycenter, xcenter = yxcenter
    ysize, xsize = yxsize

    rangex = np.array([xcenter - xsize / 2, xcenter + xsize / 2])
    rangey = np.array([ycenter - ysize / 2, ycenter + ysize / 2])
    rangex = rangex.round(0)
    rangey = rangey.round(0)

    rangex = np.clip(rangex, 0, xdetsize).astype(int)
    rangey = np.clip(rangey, 0, ydetsize).astype(int)

    return rangey, rangex


def calc_image_range(fscan, axis_range, **kargs):
    max_workers = kargs.get("max_workers", 1)
    excluded_images = kargs.get("excluded_images", [])
    background_image = kargs.get("background_image", None)
    check_cancelled = kargs.get("check_cancelled")

    idx_1 = np.argmin(np.abs(fscan.axis - axis_range[0]))
    idx_2 = np.argmin(np.abs(fscan.axis - axis_range[1]))
    if idx_1 < idx_2:
        idx_min = idx_1
        idx_max = idx_2
    else:
        idx_min = idx_2
        idx_max = idx_1
    idx_min = max(0, idx_min)
    idx_max = min(idx_max, len(fscan) - 1)

    if check_cancelled is not None:
        check_cancelled()
    image = fscan.get_raw_img(0)
    # global imgsum
    # global imgmax
    imgsum = np.zeros_like(image.img, dtype=np.float64)
    imgmax = np.zeros_like(image.img, dtype=np.float64)
    rocking_curve = np.full(len(list(range(idx_min, idx_max + 1))), np.nan, dtype=float)
    rocking_axis = fscan.axis[idx_min : idx_max + 1]
    rocking_bounds = kargs.get("fixed_roi_bounds")
    if rocking_bounds is not None:
        image_shape = np.asarray(image.img.shape)[:, None]
        rocking_bounds = np.clip(rocking_bounds, 0, image_shape)
        if np.any(rocking_bounds[:, 0] >= rocking_bounds[:, 1]):
            raise ValueError("Projected ROI does not overlap the measured image")
    elif "rocking_curve" in kargs:
        params = kargs["rocking_curve"]
        rocking_bounds = roiCoords(
            np.asarray(params["xy_start"])[::-1], (params["ysize"], params["xsize"]),
            image.img.shape,
        )
    shared_counts = kargs.get("return_rocking_counts", False)
    if background_image is not None and background_image.shape != image.img.shape:
        background_image = None
    raw_counts = None
    core_counts = core_bounds = None
    if shared_counts or "count_roi" in kargs:
        if shared_counts:
            if rocking_bounds is None or "count_roi" in kargs:
                raise ValueError("Shared counts require one rocking ROI")
            start, stop = np.asarray(rocking_bounds).T
        else:
            # Preserve the explicit independent aperture for existing callers.
            xy, size = kargs["count_roi"]
            center = np.rint(xy).astype(int)[::-1]
            start = center - np.asarray(size) // 2
            stop = np.minimum(start + size, image.img.shape)
            start = np.maximum(0, start)
        region = tuple(slice(a, b) for a, b in zip(start, stop))
        mask = kargs.get("mask")
        usable = None if mask is None else ~np.asarray(mask[region], dtype=bool)
        background_sum = 0.
        if shared_counts and background_image is not None:
            background_patch = background_image[region]
            finite = np.isfinite(background_patch)
            usable = finite if usable is None else usable & finite
            background_sum = background_patch[usable].sum(dtype=np.float64)
        raw_counts = np.full(rocking_curve.shape, np.nan)
        if np.all(stop > start) and (
            shared_counts or np.all((center >= 0) & (center < image.img.shape))
        ):
            # Overlapping cores sample the same fixed pixels in every frame.
            shape = stop - start
            core = (shape + 1) // 2
            span = shape - core
            rows, cols = [np.unique([0, n // 2, n]) for n in span]
            slices = [(slice(y, y + core[0]), slice(x, x + core[1]))
                      for y in rows for x in cols]
            core_bounds = np.array([
                [start[1] + x.start, start[0] + y.start,
                 start[1] + x.stop, start[0] + y.stop] for y, x in slices
            ])
            core_counts = np.full((len(raw_counts), len(slices)), np.nan)
    lock = threading.Lock()

    with concurrent.futures.ThreadPoolExecutor(
        max_workers=max_workers
    ) as executor:  # speedup only for the file reads
        def readfile_max(idx, imgno):
            if imgno in excluded_images:  # skip if excluded
                return imgno
            image = fscan.get_raw_img(imgno)  # here speedup during file read
            if core_counts is not None:
                patch = image.img[region]
                pixels = patch if usable is None else patch[usable]
                if (pixels.size and np.all(np.isfinite(pixels))
                        and np.all(pixels >= 0) and np.all(pixels == np.floor(pixels))):
                    raw_counts[idx] = pixels.sum(dtype=np.float64)
                    if usable is not None:
                        patch = np.where(usable, patch, 0)
                    core_counts[idx] = [patch[s].sum(dtype=np.float64) for s in slices]
            img = image.img.astype(np.float64, order="C", copy=False)
            if background_image is not None:
                img = img.astype(np.float64, order="C", copy=True)
                np.subtract(img, background_image, out=img)
            if shared_counts and np.isfinite(raw_counts[idx]):
                rocking_curve[idx] = raw_counts[idx] - background_sum
            elif rocking_bounds is not None:
                # Ordinary refinement also accepts images in non-count units.
                rocking_curve[idx] = _peak_search_accel.masked_roi_sum(
                    image.img, kargs.get("mask"), background_image,
                    *rocking_bounds[0], *rocking_bounds[1],
                )
            with lock:
                imgsum[:] += img
                np.maximum(imgmax, img, out=imgmax)

            return imgno

        # Limit outstanding reads for cancellable searches so abort never has
        # to drain an entire rocking window. Callbacks run on the caller thread.
        limit = idx_max - idx_min + 1 if check_cancelled is None else (max_workers or 1)
        pending = set()
        next_image = idx_min
        while next_image <= idx_max or pending:
            if check_cancelled is not None:
                check_cancelled()
            while next_image <= idx_max and len(pending) < limit:
                future = executor.submit(readfile_max, next_image - idx_min, next_image)
                pending.add(future)
                next_image += 1
            done, pending = concurrent.futures.wait(
                pending, return_when=concurrent.futures.FIRST_COMPLETED,
                timeout=0.05 if check_cancelled is not None else None,
            )
            for future in done:
                try:
                    future.result()
                except Exception:
                    logger.warning("Cannot read image.", exc_info=True)
    return {
        "max": imgmax,
        "sum": imgsum,
        "rocking_curve": rocking_curve,
        "rocking_axis": rocking_axis,
        "rocking_bounds": rocking_bounds,
        "raw_counts": raw_counts,
        "core_counts": core_counts,
        "core_bounds": core_bounds,
        "first_frame": idx_min,
    }


def find_COM_Image(xy_start, xsize, ysize, fscan, axis_range, **kargs):
    """Find detector and rocking-curve center of mass for a local peak.

    :param xy_start:
        Initial detector coordinate ``(x, y)`` in pixels.
    :param int xsize:
        Horizontal ROI size in pixels.
    :param int ysize:
        Vertical ROI size in pixels.
    :param fscan:
        Active scan object.
    :param axis_range:
        Two scan-axis values bounding the local rocking search.
    :param bool return_rocking_curve:
        If ``True``, include ``rocking_curve`` and ``rocking_axis`` in the
        returned dictionary. The curve is the ROI-summed trace already
        calculated during the search.
    :param tuple count_roi:
        Optional fixed aperture given as ((x, y), (height, width)) in pixels.
        Return its raw masked photon sums per frame, the first frame index,
        and the detector pixel count for automatic peak significance testing.
    :param bool return_rocking_counts:
        Return raw photon and spatial core counts from the rocking curve's
        own ROI, mask and frames, before detector background subtraction.
    :param fixed_roi_bounds: Optional half-open (row, column) bounds held
        fixed for the detector centroid and all rocking frames in this pass.
    :param numpy.ndarray background_image:
        Optional static detector background image subtracted from scan images
        when its shape matches the detector image shape.
    :returns:
        Dictionary with ``xy``, ``axis_com``, ``com_frame`` and ``axis_peak``.
        Optionally includes ``rocking_curve`` and ``rocking_axis``.
    :rtype: dict
    """
    kargs["rocking_curve"] = {"xy_start": xy_start, "xsize": xsize, "ysize": ysize}
    return_rocking_curve = kargs.pop("return_rocking_curve", False)
    images = calc_image_range(fscan, axis_range, **kargs)

    img_max = images["max"]

    yxcenter = np.array(xy_start)[::-1]
    yxsizestart = np.array([ysize, xsize])

    deltapix = 1
    counter = 0

    # optimize peak position
    fixed_bounds = (None if kargs.get("fixed_roi_bounds") is None
                    else images["rocking_bounds"])
    while deltapix > 0.1 and counter < 10:
        yxcenter_old = np.copy(yxcenter)
        yxcoords = (roiCoords(yxcenter, yxsizestart, img_max.shape)
                    if fixed_bounds is None else fixed_bounds)
        if "mask" in kargs:
            submask = np.logical_not(
                kargs["mask"][slice(*yxcoords[0]), slice(*yxcoords[1])]
            )
        else:
            submask = ()
        subimage = img_max[slice(*yxcoords[0]), slice(*yxcoords[1])]
        com = np.array(center_of_mass(subimage, submask))[::-1]

        yxcenter = com + np.array([yxcoords[0][0], yxcoords[1][0]])
        if fixed_bounds is not None:
            break
        deltapix = np.linalg.norm(yxcenter - yxcenter_old)
        counter += 1

    # find COM and peak of the rocking curve
    ro_curve = images["rocking_curve"]
    ro_mask = np.logical_not(np.isnan(ro_curve))

    com_ro = center_of_mass_1d(ro_curve, ro_mask)
    com_idx = round(com_ro)
    axis_com = images["rocking_axis"][com_idx]

    peak_idx = np.nanargmax(ro_curve)
    axis_peak = images["rocking_axis"][peak_idx]

    result = {"xy": yxcenter[::-1], "axis_com": axis_com, "axis_peak": axis_peak,
              "com_frame": int(images["first_frame"] + com_idx)}
    if kargs.get("return_rocking_counts") or "count_roi" in kargs:
        result.update(raw_counts=images["raw_counts"],
                      core_counts=images["core_counts"],
                      core_bounds=images["core_bounds"],
                      first_frame=images["first_frame"], detector_pixels=img_max.size)
    if return_rocking_curve:
        result["rocking_curve"] = images["rocking_curve"]
        result["rocking_axis"] = images["rocking_axis"]
    return result
