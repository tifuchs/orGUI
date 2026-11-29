# /*##########################################################################
#
# Copyright (c) 2026 Timo Fuchs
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
"""Reducing per-pixel corrections onto a summed region of interest.

A region of interest is summed pixel by pixel, but its correction factors are
reported and applied per region. This module holds the bookkeeping that
bridges the two, and the container the applied factors are carried in.
"""

import numpy as np

__all__ = [
    "CorrectionFactors",
    "roi_mean_correction",
    "roi_difference_variance",
    "reduce_roi_counters",
]


class CorrectionFactors(dict):
    """Per-image correction divisors, plus the names of what was applied.

    A plain dict of ``name -> array`` with two conveniences: :attr:`applied`
    lists the corrections that actually contributed, and :meth:`divisor`
    multiplies a chosen subset together.
    """

    def __init__(self, factors, applied):
        super().__init__(factors)
        #: Names of the corrections that contributed, in application order.
        self.applied = tuple(applied)

    def divisor(self, *names):
        """Product of the named factors, or 1.0 when none are present.

        :param names: Factor names to multiply. Missing names are skipped,
            so a caller can ask for a correction that was not enabled.
        :rtype: numpy.ndarray or float
        """
        product = 1.0
        for name in names:
            if name in self:
                product = product * self[name]
        return product


def roi_mean_correction(correction_sum, pixel_count):
    """Mean per-pixel correction over one region of interest.

    The ROI summing accumulates the correction array over the same pixels it
    sums the counts over, giving ``correction_sum`` and the number of valid
    pixels ``pixel_count``. An ROI-summed intensity is corrected by the
    *mean* of the correction across those pixels.

    The nominal ROI area must not enter here: the integrated intensity is
    already rescaled from the valid pixels to the nominal ROI area when the
    background is subtracted. Multiplying by the area a second time scaled
    every corrected intensity by the size of its ROI, and because the
    projected ROI size varies over the detector, two measurements of one rod
    taken on different parts of it were scaled apart.

    :param correction_sum: Summed correction array over the ROI.
    :param pixel_count: Number of valid pixels contributing to that sum.
    :returns: The mean correction, and 0 where no pixel was valid.
    :rtype: numpy.ndarray
    """
    correction_sum = np.asarray(correction_sum, dtype=np.float64)
    pixel_count = np.asarray(pixel_count, dtype=np.float64)
    return np.divide(
        correction_sum,
        pixel_count,
        out=np.zeros_like(correction_sum),
        where=pixel_count > 0,
    )


def roi_difference_variance(signal_variance, background_variance,
                            covariance, background_scale):
    """Propagate the counting variance of ``signal - scale * background``.

    :param signal_variance: Signal-sum variance, in squared photon counts.
    :param background_variance: Background-estimator variance in the same units.
    :param covariance: Covariance of those two estimators, in squared counts.
    :param background_scale: Dimensionless multiplier of the background.
    :returns: Variance in squared photon counts. Tiny negative roundoff is
        clipped to zero; materially inconsistent moments remain NaN.
    """
    signal_variance, background_variance, covariance, scale = np.broadcast_arrays(
        np.asarray(signal_variance, dtype=np.float64),
        np.asarray(background_variance, dtype=np.float64),
        np.asarray(covariance, dtype=np.float64),
        np.asarray(background_scale, dtype=np.float64),
    )
    total = signal_variance + scale**2 * background_variance
    cross = 2.0 * scale * covariance
    variance = total - cross
    tolerance = 32.0 * np.finfo(float).eps * np.maximum(
        1.0, np.abs(total) + np.abs(cross)
    )
    return np.where(variance >= -tolerance, np.maximum(variance, 0.0), np.nan)


def reduce_roi_counters(signal, signal_pixels, background, background_pixels,
                        nominal_pixels, *, background_image=None, moments=None):
    """Reduce one ROI's frame counters to intensities and one-sigma count errors.

    The four frame vectors hold center and background-strip sums (counts)
    and their valid pixel counts. The clipped nominal center area in pixels
    may be a scalar or one value per frame. Strip and reference-image
    availability are evaluated over this curve. Missing pixels within a
    curve with available strips retain the original division semantics.

    :param background_image: Optional tuple of the same four counters from
        the reference background image. Its counting error is neglected.
    :param moments: Optional center variance, strip variance and covariance
        (counts squared) from fitted-background or repaired-pixel extraction.
    :returns: Ordinary intensity and error, followed by alternate intensity
        and error using a strip-scaled reference image. The two alternate
        values are None when that estimate is unavailable.
    """
    signal = np.asarray(signal, dtype=np.float64)
    signal_pixels = np.asarray(signal_pixels, dtype=np.float64)
    background = np.asarray(background, dtype=np.float64)
    background_pixels = np.asarray(background_pixels, dtype=np.float64)
    if signal.ndim != 1:
        raise ValueError("Expected frame counters from a single ROI")

    area_scale = nominal_pixels / signal_pixels
    has_strips = np.any(background_pixels)
    has_image = background_image is not None and np.any(background_image[1])
    net_signal = signal
    net_background = background
    alternate = alternate_error = None
    if has_image:
        image_signal, image_pixels, image_background, image_bg_pixels = background_image
        reference_center = image_signal * (signal_pixels / image_pixels)
        net_signal = signal - reference_center
        if has_strips:
            reference_strips = image_background * (background_pixels / image_bg_pixels)
            net_background = background - reference_strips
            reference_scale = background / reference_strips
            alternate = (signal - reference_scale * reference_center) * area_scale

    if has_strips:
        strip_scale = signal_pixels / background_pixels
        net_signal = net_signal - strip_scale * net_background
    intensity = net_signal * area_scale

    if moments is None:
        variance = signal + strip_scale**2 * background if has_strips else signal
        error = np.sqrt(variance) * area_scale
        if alternate is not None:
            # Historical Poisson estimate also used for scaled reference
            # images; its reference_scale uncertainty is not propagated.
            alternate_error = error.copy()
    else:
        scale = roi_mean_correction(signal_pixels, background_pixels)
        variance = roi_difference_variance(*moments, scale)
        valid_area_scale = np.where(signal_pixels > 0, area_scale, np.nan)
        error = np.sqrt(variance) * valid_area_scale
        if alternate is not None:
            scale = roi_mean_correction(reference_center, reference_strips)
            variance = roi_difference_variance(*moments, scale)
            alternate_error = np.sqrt(variance) * valid_area_scale
    return intensity, error, alternate, alternate_error
