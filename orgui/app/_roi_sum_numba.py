"""Optional Numba ROI summing kernels.

This backend mirrors the non-polynomial C++ ROI summing API. Polynomial
background fitting remains C++ only.
"""

from __future__ import annotations

from numba import njit
import numpy as np


@njit(inline="always")
def _sum_region(data, mask, correction, roi, row):
    total = 0.0
    count = 0.0
    correction_sum = 0.0
    for y in range(roi[row, 1, 0], roi[row, 1, 1]):
        for x in range(roi[row, 0, 0], roi[row, 0, 1]):
            value = data[y, x]
            if not mask[y, x] and np.isfinite(value):
                total += value
                count += 1
                if np.isfinite(correction[y, x]):
                    correction_sum += correction[y, x]
    return total, count, correction_sum


@njit(nogil=True, cache=True)
def processImage_Carr(image, mask, correction, center, left, right, top, bottom,
                      all_counters, correction_counters):
    """Sum finite measured pixels and their corresponding correction factors."""
    all_counters[:] = 0.
    correction_counters[:] = 0.
    for i in range(center.shape[0]):
        for j, roi in enumerate((center, left, right, top, bottom)):
            col = 0 if j == 0 else 2
            signal, pixels, factors = _sum_region(image, mask, correction, roi, i)
            all_counters[i, col] += signal
            all_counters[i, col + 1] += pixels
            correction_counters[i, col] += factors
            correction_counters[i, col + 1] += pixels


@njit(nogil=True, cache=True)
def processImage_bg_Carr(image, background, mask, correction,
                         center, left, right, top, bottom, all_counters,
                         correction_counters, background_counters):
    """Count reference-image coverage independently of the measured frame."""
    processImage_Carr(image, mask, correction, center, left, right, top, bottom,
                      all_counters, correction_counters)
    background_counters[:] = 0.
    for i in range(center.shape[0]):
        for j, roi in enumerate((center, left, right, top, bottom)):
            col = 0 if j == 0 else 2
            total, pixels, _ = _sum_region(background, mask, background, roi, i)
            background_counters[i, col] += total
            background_counters[i, col + 1] += pixels


@njit(nogil=True, cache=True)
def calcMaxSum(image, sum_image, max_image):
    for y in range(image.shape[0]):
        for x in range(image.shape[1]):
            value = image[y, x]
            sum_image[y, x] += value
            if np.isnan(value) or value > max_image[y, x]:
                max_image[y, x] = value


@njit(nogil=True, cache=True)
def calcBgSub(image, background):
    for y in range(image.shape[0]):
        for x in range(image.shape[1]):
            image[y, x] -= background[y, x]


@njit(nogil=True, cache=True)
def calcMaxSum_bg(image, sum_image, max_image, background):
    for y in range(image.shape[0]):
        for x in range(image.shape[1]):
            value = image[y, x] - background[y, x]
            sum_image[y, x] += value
            if np.isnan(value) or value > max_image[y, x]:
                max_image[y, x] = value
