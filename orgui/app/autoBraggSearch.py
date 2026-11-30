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
"""Automatic Bragg peak search and UB seed ranking."""

from __future__ import annotations

import concurrent.futures
import copy
from dataclasses import dataclass
import logging

import numpy as np
from scipy.stats import binom, hypergeom

from ..datautils.xrayutils import HKLVlieg, ReciprocalNavigation as rn
from . import _peak_search_accel
from . import imagePeakFinder

logger = logging.getLogger(__name__)
DEFAULT_PEAK_ALPHA = 0.01


@dataclass(frozen=True)
class RockingEvidence:
    """Raw on/off counts, estimated excess counts and one-sided probabilities."""

    on: int
    off: int
    excess: float
    local_p: float
    scan_p: float
    half_width: int = 1
    spot_p: float | None = None
    core_counts: tuple[int, int] | None = None


def rocking_count_test(counts, offsets, exposure, trials=1, half_width=1, *,
                       core_counts=None, core_trials=1, refined_offset=0):
    """Test for a positive count excess around the supplied centre frame.

    :param counts: Independent raw photon counts in a fixed masked detector ROI.
    :param offsets: Frame indices relative to the centre of the signal window.
    :param exposure: Positive exposure times in seconds, or equal weights.
    :param int trials: Number of candidate windows for Bonferroni correction.
    :param half_width: Signal half-width in frames. With None, compare half-widths
        0, 1, 2, 4, ... that leave a guard frame and background on each side.
        Include the number of widths in the Bonferroni correction.
    :param core_counts: Optional raw counts in the aperture containing the
        refined spot, a subset of the ROI used for counts. Require the core's
        share of the ROI counts to increase in the signal window.
    :param int core_trials: Number of possible core apertures in the ROI.
    :param int refined_offset: Frame offset that the signal window must contain.
    :returns: Count evidence, or None for missing sidebands or invalid data.
    """
    counts = np.asarray(counts, dtype=float)
    offsets = np.asarray(offsets)
    if counts.ndim != 1 or offsets.shape != counts.shape:
        raise ValueError("counts and frame offsets must be matching 1D arrays")
    if not isinstance(trials, (int, np.integer)) or trials < 1:
        raise ValueError("trials must be a positive integer")
    if half_width is not None and (
        not isinstance(half_width, (int, np.integer)) or half_width < 0
    ):
        raise ValueError("half_width must be None or a nonnegative integer in frames")
    if not np.any(offsets == 0):
        return None
    # Choose the family before looking at counts. Each width needs at least
    # one measured sideband frame beyond the guard on both sides.
    largest = int(min(-offsets.min(), offsets.max())) - 2
    if largest < 0:
        return None
    widths = [half_width]
    if half_width is None:
        widths = [0] + [2**i for i in range(largest.bit_length())]
    elif half_width > largest:
        return None
    exposure = np.broadcast_to(np.asarray(exposure, dtype=float), counts.shape)
    valid = (np.isfinite(counts) & (counts >= 0) & (counts == np.floor(counts))
             & np.isfinite(exposure) & (exposure > 0))
    if core_counts is not None:
        core_counts = np.asarray(core_counts, dtype=float)
        if core_counts.shape != counts.shape:
            raise ValueError("core counts must match the ROI curve")
        if not isinstance(core_trials, (int, np.integer)) or core_trials < 1:
            raise ValueError("core_trials must be a positive integer")
        valid &= ((core_counts >= 0) & (core_counts <= counts)
                  & (core_counts == np.floor(core_counts)))
    distance = np.abs(offsets)
    best = None
    best_key = (np.inf, np.inf)
    for width in widths:
        if abs(refined_offset) > width:
            continue
        on = distance <= width
        off = distance > width + 1
        if not valid[on | off].all():
            continue
        x, y = int(counts[on].sum()), int(counts[off].sum())
        e_on, e_off = exposure[on].sum(), exposure[off].sum()
        q = e_on / (e_on + e_off)
        local_p = float(binom.sf(x - 1, x + y, q))
        spot_p = None
        core_totals = None
        joint_p = local_p
        if core_counts is not None:
            core_on = int(core_counts[on].sum())
            core_off = int(core_counts[off].sum())
            core_totals = (core_on, core_off)
            # One-sided Fisher exact test on [core, surrounding ROI] x [on, off].
            # Conditional on the margins, common-mode flux changes cancel.
            spot_p = 1.
            if core_on * y > core_off * x:
                spot_p = float(hypergeom.sf(core_on - 1, x + y, core_on + core_off, x))
            joint_p = max(local_p, core_trials * spot_p)
        # Very bright peaks can underflow at several widths. Use log mass
        # at the observed count to distinguish those extreme tails.
        key = (joint_p, binom.logpmf(x, x + y, q) if joint_p == 0 else local_p)
        if key < best_key:
            best_key = key
            best = RockingEvidence(x, y, x - y * e_on / e_off, local_p,
                                   min(1., trials * len(widths) * joint_p), width,
                                   spot_p, core_totals)
    return best


@dataclass
class ImageMaximum:
    """Highest usable detector pixel in one scan image.

    :param int imageno:
        Image index in the active scan.
    :param numpy.ndarray xy:
        Detector coordinate ``(x, y)`` in pixels.
    :param float value:
        Pixel intensity in detector counts or backend-native intensity units.
    :param float sharpness:
        Robust increase score relative to preceding image maxima.
    :param float derivative_sharpness:
        Robust score of the current max-trace step relative to preceding
        first differences.
    :param float prominence:
        Candidate prominence relative to the rolling baseline, in
        backend-native intensity units.
    """

    imageno: int
    xy: np.ndarray
    value: float
    sharpness: float = np.nan
    derivative_sharpness: float = np.nan
    prominence: float = np.nan


@dataclass
class RefinedPeak:
    """Refined detector and scan-axis position of a candidate peak.

    :param ImageMaximum candidate:
        Initial single-image maximum.
    :param numpy.ndarray xy:
        Refined detector coordinate ``(x, y)`` in pixels.
    :param int imageno:
        Image index closest to the refined rocking-curve center.
    :param float axis_value:
        Scan-axis value in the scan's stored unit, usually deg.
    :param float value:
        Initial maximum pixel intensity.
    """

    candidate: ImageMaximum
    xy: np.ndarray
    imageno: int
    axis_value: float
    value: float
    rocking_curve: np.ndarray | None = None
    rocking_axis: np.ndarray | None = None
    evidence: RockingEvidence | None = None


@dataclass
class UBSeed:
    """Candidate UB seed derived from one indexed Bragg peak.

    :param numpy.ndarray U:
        Orientation matrix.
    :param numpy.ndarray hkl:
        Candidate Miller indices in r.l.u.
    :param RefinedPeak peak:
        Refined peak used to construct the seed.
    :param float score:
        Lower is better. Q-norm assignment uses the median indexing error.
        Angular detector-position assignment uses the norm of the delta,
        gamma, and rocking residuals divided by their respective tolerances.
    :param float norm_mismatch:
        Absolute Q-norm mismatch in Angstrom^-1 for the seed peak.
    :param float position_mismatch:
        Detector-position mismatch in pixels for the seed peak, if this seed
        came from predicted detector-position matching.
    """

    U: np.ndarray
    hkl: np.ndarray
    peak: RefinedPeak
    score: float
    norm_mismatch: float
    position_mismatch: float = np.nan


def _masked_maximum(img, mask=None):
    """Return max value and ``(x, y)`` for an image while ignoring masked pixels.

    :param numpy.ndarray img:
        Detector image.
    :param numpy.ndarray mask:
        Optional boolean mask where ``True`` pixels are invalid.
    :returns:
        Tuple ``(value, xy)``.
    :rtype: tuple[float, numpy.ndarray]
    """
    arr = np.asarray(img)
    if mask is not None:
        arr = np.where(mask, -np.inf, arr)
    flat = int(np.nanargmax(arr))
    y, x = np.unravel_index(flat, arr.shape)
    return float(arr[y, x]), np.array([x, y], dtype=float)


def _compatible_background(background_image, image_shape):
    """Return a background image only when it matches ``image_shape``."""
    if background_image is None:
        return None
    if np.shape(background_image) != tuple(image_shape):
        return None
    return background_image


def far_from_mask(mask, xy, distance):
    """Return whether ``xy`` is at least ``distance`` pixels from masked pixels.

    :param numpy.ndarray mask:
        Boolean mask where ``True`` pixels are invalid.
    :param numpy.ndarray xy:
        Detector coordinate ``(x, y)`` in pixels.
    :param int distance:
        Rejection distance in pixels.
    :rtype: bool
    """
    if mask is None or distance <= 0:
        return True
    x, y = np.rint(xy).astype(int)
    if y < 0 or x < 0 or y >= mask.shape[0] or x >= mask.shape[1]:
        return False
    y0 = max(0, y - distance)
    y1 = min(mask.shape[0], y + distance + 1)
    x0 = max(0, x - distance)
    x1 = min(mask.shape[1], x + distance + 1)
    return not np.any(mask[y0:y1, x0:x1])


def _robust_location_scale(values):
    """Return median and robust standard-deviation estimate for ``values``."""
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    if values.size == 0:
        return np.nan, np.nan
    median = float(np.median(values))
    mad = float(np.median(np.abs(values - median)))
    return median, 1.4826 * mad


def _robust_z(value, values):
    """Return robust z-score for ``value`` against previous ``values``."""
    median, scale = _robust_location_scale(values)
    if not np.isfinite(median):
        return np.nan
    if not np.isfinite(scale) or scale <= np.finfo(float).eps:
        scale = np.std(values)
    if not np.isfinite(scale) or scale <= np.finfo(float).eps:
        scale = np.finfo(float).eps
    return float((value - median) / scale)


def iter_sharp_peak_candidates(
    fscan,
    mask=None,
    background_image=None,
    excluded_images=(),
    burn_in=5,
    history=20,
    min_history=5,
    level_z=6.0,
    derivative_z=6.0,
    lookahead=2,
    min_prominence_z=4.0,
    refractory=3,
    mask_distance=3,
    max_workers=1,
    prefetch=None,
    maximum_mask_for_frame=None,
    check_cancelled=None,
):
    """Yield sharp max-trace peak candidates while reading images sequentially.

    This is an online detector for the 1-D trace
    ``max(image_i)``. It never needs the full scan. Each image is read at most
    once by this detector, and candidates are emitted as soon as a rolling
    robust level/derivative test plus a short lookahead confirmation passes.
    If the caller rejects a yielded candidate, iteration can continue from the
    next unread image.

    :param orgui.backend.scans.Scan fscan:
        Active scan object.
    :param numpy.ndarray mask:
        Optional boolean mask where ``True`` pixels are invalid.
    :param numpy.ndarray background_image:
        Optional static detector background image. If its shape matches each
        scan image, candidate maxima are calculated from ``image - background``.
    :param excluded_images:
        Iterable of image indices to skip.
    :param int burn_in:
        Number of initial images ignored for candidate triggering.
    :param int history:
        Number of preceding max values used for rolling baseline estimation.
    :param int min_history:
        Minimum finite baseline points required before triggering.
    :param float level_z:
        Minimum robust z-score of the current max value.
    :param float derivative_z:
        Minimum robust z-score of the current first difference.
    :param int lookahead:
        Number of following images read to confirm a local maximum.
    :param float min_prominence_z:
        Minimum candidate prominence relative to rolling baseline scale.
    :param int refractory:
        Number of images skipped after yielding a candidate to avoid repeated
        candidates from one broad peak.
    :param int mask_distance:
        Reject maxima within this many pixels of a masked pixel.
    :param int max_workers:
        Worker count used for bounded image-read prefetch.
    :param int prefetch:
        Maximum number of queued images. Defaults to
        ``max(lookahead + 1, max_workers)``.
    :param callable maximum_mask_for_frame:
        Optional image-index resolver returning the combined detector and
        horizon mask for maximum selection. The proximity check always uses
        the detector mask alone.
    :param callable check_cancelled:
        Optional caller-thread checkpoint that raises
        :class:`concurrent.futures.CancelledError` to stop reading.
    :yields:
        :class:`ImageMaximum` candidates ordered by acquisition.
    """
    excluded = {int(i) for i in np.atleast_1d(excluded_images)}
    n_images = len(fscan)
    detector = _peak_search_accel.PeakCandidateDetector(
        n_images,
        int(burn_in),
        int(history),
        int(min_history),
        float(level_z),
        float(derivative_z),
        int(lookahead),
        float(min_prominence_z),
        int(refractory),
    )
    max_workers = max(1, int(max_workers))
    if prefetch is None:
        prefetch = max(int(lookahead) + 1, max_workers)
    prefetch = max(1, int(prefetch))

    def maximum_mask(index):
        if maximum_mask_for_frame is None or index in excluded:
            return mask
        return maximum_mask_for_frame(index)

    def read_maximum(index, frame_mask):
        if index in excluded:
            return index, False, np.nan, np.nan, np.nan
        try:
            image = fscan.get_raw_img(index).img
            background = _compatible_background(background_image, image.shape)
            maximum = _peak_search_accel.masked_maximum(
                image,
                frame_mask,
                background,
                0,
            )
        except Exception:
            logger.warning(
                "Skipping image %s without finite pixels.",
                index,
                exc_info=True,
            )
            return index, False, np.nan, np.nan, np.nan
        if not maximum.valid or not np.isfinite(maximum.value):
            return index, False, np.nan, np.nan, np.nan
        if not far_from_mask(mask, np.array([maximum.x, maximum.y]), mask_distance):
            return index, False, np.nan, np.nan, np.nan
        return index, True, maximum.value, maximum.x, maximum.y

    def candidates_from_result(result, finish=False):
        index, valid, value, x, y = result
        for candidate in detector.push(index, valid, value, x, y, finish):
            yield ImageMaximum(
                int(candidate.index),
                np.array([candidate.x, candidate.y], dtype=float),
                float(candidate.value),
                float(candidate.sharpness),
                float(candidate.derivative_sharpness),
                float(candidate.prominence),
            )

    if max_workers == 1:
        for imageno in range(n_images):
            if check_cancelled is not None:
                check_cancelled()
            result = read_maximum(imageno, maximum_mask(imageno))
            yield from candidates_from_result(result)
        for candidate in detector.finish():
            yield ImageMaximum(
                int(candidate.index),
                np.array([candidate.x, candidate.y], dtype=float),
                float(candidate.value),
                float(candidate.sharpness),
                float(candidate.derivative_sharpness),
                float(candidate.prominence),
            )
        return

    executor = concurrent.futures.ThreadPoolExecutor(max_workers=max_workers)
    try:
        futures = {}
        completed = {}
        submit_index = 0
        consume_index = 0

        def submit_until_full():
            nonlocal submit_index
            while submit_index < n_images and submit_index - consume_index < prefetch:
                if check_cancelled is not None:
                    check_cancelled()
                frame_mask = maximum_mask(submit_index)
                future = executor.submit(read_maximum, submit_index, frame_mask)
                futures[future] = submit_index
                submit_index += 1

        submit_until_full()
        while consume_index < n_images:
            if check_cancelled is not None:
                check_cancelled()
            if consume_index not in completed:
                done, _pending = concurrent.futures.wait(
                    futures,
                    timeout=0.05 if check_cancelled is not None else None,
                    return_when=concurrent.futures.FIRST_COMPLETED,
                )
                for future in done:
                    futures.pop(future)
                    result = future.result()
                    completed[result[0]] = result
                submit_until_full()
            while consume_index in completed:
                result = completed.pop(consume_index)
                yield from candidates_from_result(result)
                consume_index += 1
                submit_until_full()

        for candidate in detector.finish():
            yield ImageMaximum(
                int(candidate.index),
                np.array([candidate.x, candidate.y], dtype=float),
                float(candidate.value),
                float(candidate.sharpness),
                float(candidate.derivative_sharpness),
                float(candidate.prominence),
            )
    finally:
        executor.shutdown(wait=True, cancel_futures=True)


def refine_peak_3d(
    fscan,
    candidate,
    axis_half_width=1.0,
    roi_size=None,
    fine_axis_half_width=0.4,
    fine_roi_size=None,
    mask=None,
    background_image=None,
    excluded_images=(),
    max_workers=1,
    check_cancelled=None,
    peak_half_width=None,
    roi_at_frame=None,
):
    """Refine one Bragg-peak candidate by detector COM and rocking COM.

    :param orgui.backend.scans.Scan fscan:
        Active scan object.
    :param ImageMaximum candidate:
        Initial maximum candidate.
    :param float axis_half_width:
        First-pass scan-axis half-width around the candidate image, in the
        scan's stored unit, usually deg.
    :param tuple roi_size:
        First-pass ``(vertical, horizontal)`` ROI size in pixels.
    :param float fine_axis_half_width:
        Second-pass scan-axis half-width around the first-pass rocking COM, in
        the scan's stored unit, usually deg.
    :param tuple fine_roi_size:
        Second-pass ``(vertical, horizontal)`` ROI size in pixels.
    :param numpy.ndarray mask:
        Optional boolean mask where ``True`` pixels are invalid.
    :param numpy.ndarray background_image:
        Optional static detector background image subtracted from scan images
        when its shape matches the detector image shape.
    :param excluded_images:
        Iterable of image indices to skip.
    :param int max_workers:
        Worker count used by the existing image-range peak search.
    :param callable check_cancelled:
        Optional caller-thread cancellation checkpoint during image reads.
    :param peak_half_width: Optional fixed count-test half-width in frames.
        By default select the window from the raw rocking counts.
    :param roi_at_frame: Optional callable returning half-open row and column
        bounds for a frame and (x, y) pixel anchor. Explicit pixel sizes override
        it per pass. Without either, the coarse/fine sizes are 80/40 pixels.
    :returns:
        Refined peak.
    :rtype: RefinedPeak
    """
    kwargs = {
        "excluded_images": excluded_images,
        "max_workers": max_workers,
    }
    if check_cancelled is not None:
        kwargs["check_cancelled"] = check_cancelled
    if mask is not None:
        kwargs["mask"] = mask
    if background_image is not None:
        kwargs["background_image"] = background_image
    def refine_pass(frame, xy, half_width, size, default_size, collect_counts):
        bounds = None
        if size is None:
            size = (default_size, default_size)
            if roi_at_frame is not None:
                bounds = roi_at_frame(frame, xy)
                size = bounds[:, 1] - bounds[:, 0]
        axis = fscan.axis[frame]
        return imagePeakFinder.find_COM_Image(
            xy, size[1], size[0], fscan, [axis - half_width, axis + half_width],
            fixed_roi_bounds=bounds, return_rocking_curve=collect_counts,
            return_rocking_counts=collect_counts, **kwargs,
        )

    coarse = refine_pass(candidate.imageno, candidate.xy, axis_half_width,
                         roi_size, 80, False)
    result = refine_pass(
        coarse["com_frame"], coarse["xy"], fine_axis_half_width, fine_roi_size, 40, True
    )
    imageno = result["com_frame"]
    # A projected rectangle is determined by its integer pixel and frame.
    # Extra round-to-even size variants only arise for explicit pixel spans.
    evidence = _refined_count_evidence(fscan, result, excluded_images, peak_half_width,
                                       () if fine_roi_size is None else fine_roi_size)
    return RefinedPeak(
        candidate=candidate,
        xy=np.asarray(result["xy"], dtype=float),
        imageno=imageno,
        axis_value=float(result["axis_com"]),
        value=candidate.value,
        rocking_curve=result.get("rocking_curve"),
        rocking_axis=result.get("rocking_axis"),
        evidence=evidence,
    )


def _refined_count_evidence(scan, fine, excluded, half_width, roi_size):
    """Test the shared fine curve at its measured rocking and detector centroid."""
    bounds = fine["core_bounds"]
    if bounds is None:
        return None
    xy = fine["xy"]
    # Pixel coordinates denote centres. The physical edge is half a pixel
    # before either exclusive slice bound.
    inside = np.all((xy >= bounds[:, :2] - .5) & (xy < bounds[:, 2:] - .5), axis=1)
    indices = np.flatnonzero(inside)
    if not indices.size:
        return None
    centers = (bounds[indices, :2] + bounds[indices, 2:] - 1) / 2
    core = indices[np.argmin(np.linalg.norm(centers - xy, axis=1))]
    counts = fine["raw_counts"]
    frames = fine["first_frame"] + np.arange(len(counts))
    included = ~np.isin(frames, list(excluded))
    times = getattr(scan, "exposure_time", None)
    times = np.asarray(1. if times is None else times, dtype=float)
    if times.size != 1 and times.shape != (len(scan),):
        return None
    times = np.broadcast_to(times.reshape(-1), (len(scan),))
    # The coarse COM picks the fine frame range, then the fine COM picks a
    # centre within it. Count both choices in the scan-wide search bound.
    # roiCoords rounds both pixel edges: an odd requested span can give three
    # integer widths depending on whether its edges land on half-pixels.
    shapes = 3 ** sum(int(size) % 2 for size in roi_size)
    trials = len(scan) * fine["detector_pixels"] * len(frames) * shapes
    return rocking_count_test(
        counts[included], frames[included] - fine["com_frame"], times[frames[included]],
        trials, half_width, core_counts=fine["core_counts"][included, core],
        core_trials=len(bounds),
    )


def estimate_rocking_intensity(peak, peak_half_width=1):
    """Estimate background-subtracted integrated rocking intensity.

    :param RefinedPeak peak:
        Refined peak with ``rocking_curve`` and ``rocking_axis`` populated by
        :func:`refine_peak_3d`.
    :param int peak_half_width:
        Half-width in curve samples around the rocking maximum used as the
        signal window.
    :returns:
        Dictionary with ``intensity``, ``background``, and window metadata, or
        ``None`` if no finite rocking curve is available.
    :rtype: dict or None
    """
    if peak.rocking_curve is None:
        return None
    curve = np.asarray(peak.rocking_curve, dtype=float)
    finite = np.isfinite(curve)
    if not np.any(finite):
        return None
    peak_index = int(np.nanargmax(curve))
    start = max(0, peak_index - peak_half_width)
    stop = min(curve.size, peak_index + peak_half_width + 1)
    signal_mask = np.zeros(curve.size, dtype=bool)
    signal_mask[start:stop] = True
    background_mask = finite & ~signal_mask
    signal = curve[signal_mask & finite]
    if signal.size == 0:
        return None
    if np.any(background_mask):
        background_values = curve[background_mask]
        background = float(np.nanmedian(background_values))
        mad = float(np.nanmedian(np.abs(background_values - background)))
        background_scale = 1.4826 * mad
    else:
        background = 0.0
        background_scale = np.nan
    if not np.isfinite(background_scale) or background_scale <= np.finfo(float).eps:
        background_scale = float(np.nanstd(curve[background_mask]))
    if not np.isfinite(background_scale) or background_scale <= np.finfo(float).eps:
        background_scale = np.finfo(float).eps
    intensity = float(np.nansum(signal - background))
    prominence = float(curve[peak_index] - background)
    return {
        "intensity": intensity,
        "background": background,
        "background_scale": background_scale,
        "prominence": prominence,
        "prominence_z": prominence / background_scale,
        "peak_index": peak_index,
        "start": start,
        "stop": stop,
        "points": int(signal.size),
    }


def angles_from_peak(peak, detector, angle_resolver, chi, phi, arm_resolver=None):
    """Return measured Vlieg angles at a refined peak's frame.

    :param RefinedPeak peak: Refined position, with ``xy`` in pixels.
    :param detector: Calibrated detector geometry, including its arm reference.
    :param callable angle_resolver: Return ``(mu, omega)`` in rad by image index.
    :param float chi: Fixed diffractometer chi in rad.
    :param float phi: Fixed diffractometer phi in rad.
    :param callable arm_resolver:
        Optional image-index resolver of primary-beam-frame
        ``(gamma_arm, delta_arm)`` in rad, e.g. ``orGUI.getArmAngles``.
        Omission preserves the calibrated detector position.
    :returns: ``[mu, delta, gamma, omega, chi, phi]`` in rad, in the
        surface-frame Vlieg convention used by :func:`HKLVlieg.calculate_q_phi`.
    :rtype: numpy.ndarray
    """
    mu, omega = angle_resolver(peak.imageno)
    arm = () if arm_resolver is None else arm_resolver(peak.imageno)
    gamma, delta = detector.surfaceAnglesPoint(
        np.array([peak.xy[1]]), np.array([peak.xy[0]]), mu, *arm
    )
    return np.array([mu, float(delta[0]), float(gamma[0]), omega, chi, phi])


def q_phi_from_peak(peak, detector, angle_resolver, chi, phi, k, arm_resolver=None):
    """Calculate the measured Q vector for a refined peak.

    :param RefinedPeak peak:
        Refined detector and image position.
    :param DetectorCalibration.Detector2D_SXRD detector:
        Detector geometry.
    :param callable angle_resolver:
        Callable returning ``(mu, omega)`` in rad for an image index.
    :param float chi:
        Diffractometer chi angle in rad.
    :param float phi:
        Diffractometer phi angle in rad.
    :param float k:
        Incident wave-vector magnitude in Angstrom^-1.
    :param callable arm_resolver:
        Optional per-image primary-beam-frame arm angles in rad; see
        :func:`angles_from_peak`. Omission uses the calibrated position.
    :returns:
        Momentum transfer in the phi frame in Angstrom^-1.
    :rtype: numpy.ndarray
    """
    pos = angles_from_peak(
        peak, detector, angle_resolver, chi, phi, arm_resolver
    )
    return HKLVlieg.calculate_q_phi(pos, k).flatten()


def _deduplicate_structure_equivalent(hkls, structure_factor, norms, decimals=6):
    """Drop sign-inverted reflections with equal structure factor and Q norm.

    This is intentionally conservative: only reflections with the same
    absolute Miller indices, rounded complex structure factor, and
    reciprocal-vector norm are merged. Reflections with equal structure factor
    but different Q, or with unrelated HKL directions, remain separate.
    The first occurrence is kept, so callers should sort before deduplication
    when they want a specific representative.
    """
    if len(hkls) == 0:
        return hkls, structure_factor, norms
    keys = np.column_stack(
        [
            np.round(np.abs(hkls), decimals),
            np.round(np.real(structure_factor), decimals),
            np.round(np.imag(structure_factor), decimals),
            np.round(norms, decimals),
        ]
    )
    _unique, idx = np.unique(keys, axis=0, return_index=True)
    idx = np.sort(idx)
    return hkls[idx], structure_factor[idx], norms[idx]


def allowed_bragg_by_qnorm(xtal, qnorm, tolerance, max_q=None, qnorm_scale=1.0):
    """Find allowed Bragg reflections with reciprocal-vector norm near ``qnorm``.

    :param CTRcalc.UnitCell or CTRcalc.SXRDCrystal xtal:
        Crystal used to calculate allowed reflections.
    :param float qnorm:
        Observed momentum-transfer norm in Angstrom^-1.
    :param float tolerance:
        Maximum absolute norm mismatch in Angstrom^-1.
    :param float max_q:
        Optional maximum reflection norm in Angstrom^-1.
    :param float qnorm_scale:
        Multiplicative scale applied to predicted reciprocal-vector norms
        before comparing them with the measured Q norm. Values larger than
        one correspond to direct lattice constants smaller than configured.
    :returns:
        Tuple ``(hkls, norms)`` sorted by norm mismatch.
    :rtype: tuple[numpy.ndarray, numpy.ndarray]
    """
    search_q = max_q if max_q is not None else qnorm + tolerance
    hkls, (structure_factor, norms) = rn.allowedReflections_G(
        xtal, maxQ=search_q, negative=True, returnF=True
    )
    finite = np.isfinite(norms)
    nonzero = np.linalg.norm(hkls, axis=1) > 0
    scaled_norms = norms * qnorm_scale
    close = np.abs(scaled_norms - qnorm) <= tolerance
    mask = finite & nonzero & close
    hkls = hkls[mask]
    structure_factor = structure_factor[mask]
    norms = norms[mask]
    order = np.argsort(np.abs(scaled_norms[mask] - qnorm))
    hkls = hkls[order]
    structure_factor = structure_factor[order]
    norms = norms[order]
    hkls, _structure_factor, norms = _deduplicate_structure_equivalent(
        hkls, structure_factor, norms
    )
    return hkls, norms


def allowed_bragg_in_q_region(xtal, qnorm, tolerance, max_q=None, qnorm_scale=1.0):
    """Return allowed Bragg reflections in a small Q-norm shell.

    :param CTRcalc.UnitCell or CTRcalc.SXRDCrystal xtal:
        Crystal used to calculate allowed reflections and structure factors.
    :param float qnorm:
        Center Q norm in Angstrom^-1.
    :param float tolerance:
        Half-width of the Q-norm shell in Angstrom^-1.
    :param float max_q:
        Optional global maximum Q norm in Angstrom^-1.
    :param float qnorm_scale:
        Multiplicative scale applied to predicted reciprocal-vector norms
        before comparing them with the measured Q norm. Values larger than
        one correspond to direct lattice constants smaller than configured.
    :returns:
        ``(hkls, intensity, norms)`` sorted by decreasing ``abs(F)**2`` and
        with likely symmetry-equivalent reflections removed.
    :rtype: tuple[numpy.ndarray, numpy.ndarray, numpy.ndarray]
    """
    search_q = max_q if max_q is not None else qnorm + tolerance
    hkls, (structure_factor, norms) = rn.allowedReflections_G(
        xtal, maxQ=search_q, negative=True, returnF=True
    )
    nonzero = np.linalg.norm(hkls, axis=1) > 0
    scaled_norms = norms * qnorm_scale
    close = np.abs(scaled_norms - qnorm) <= tolerance
    mask = nonzero & close
    hkls = hkls[mask]
    structure_factor = structure_factor[mask]
    norms = norms[mask]
    intensity = np.abs(structure_factor) ** 2
    order = np.argsort(intensity)[::-1]
    hkls = hkls[order]
    structure_factor = structure_factor[order]
    norms = norms[order]
    hkls, structure_factor, norms = _deduplicate_structure_equivalent(
        hkls, structure_factor, norms
    )
    intensity = np.abs(structure_factor) ** 2
    order = np.argsort(intensity)[::-1]
    return hkls[order], intensity[order], norms[order]


def allowed_bragg_same_q(xtal, qnorm, tolerance=1e-6, max_q=None):
    """Return all allowed Bragg reflections with the same configured Q norm.

    :param CTRcalc.UnitCell or CTRcalc.SXRDCrystal xtal:
        Crystal used to calculate allowed reflections and structure factors.
    :param float qnorm:
        Configured reciprocal-vector norm in Angstrom^-1.
    :param float tolerance:
        Absolute norm tolerance in Angstrom^-1 for grouping same-Q
        reflections.
    :param float max_q:
        Optional global maximum Q norm in Angstrom^-1.
    :returns:
        ``(hkls, intensity, norms)`` sorted by decreasing ``abs(F)**2`` and
        with likely symmetry-equivalent reflections removed.
    :rtype: tuple[numpy.ndarray, numpy.ndarray, numpy.ndarray]
    """
    search_q = max_q if max_q is not None else qnorm + tolerance
    hkls, (structure_factor, norms) = rn.allowedReflections_G(
        xtal, maxQ=search_q, negative=True, returnF=True
    )
    nonzero = np.linalg.norm(hkls, axis=1) > 0
    close = np.abs(norms - qnorm) <= tolerance
    mask = nonzero & close
    hkls = hkls[mask]
    structure_factor = structure_factor[mask]
    norms = norms[mask]
    intensity = np.abs(structure_factor) ** 2
    order = np.argsort(intensity)[::-1]
    hkls = hkls[order]
    structure_factor = structure_factor[order]
    norms = norms[order]
    hkls, structure_factor, norms = _deduplicate_structure_equivalent(
        hkls, structure_factor, norms
    )
    intensity = np.abs(structure_factor) ** 2
    order = np.argsort(intensity)[::-1]
    return hkls[order], intensity[order], norms[order]


def allowed_bragg_with_intensity(xtal, max_q):
    """Return allowed Bragg reflections sorted by predicted intensity.

    :param CTRcalc.UnitCell or CTRcalc.SXRDCrystal xtal:
        Crystal used to calculate allowed reflections and structure factors.
    :param float max_q:
        Maximum reciprocal-vector norm in Angstrom^-1.
    :returns:
        ``(hkls, intensity, norms)`` sorted by decreasing ``abs(F)**2``.
    :rtype: tuple[numpy.ndarray, numpy.ndarray, numpy.ndarray]
    """
    hkls, (structure_factor, norms) = rn.allowedReflections_G(
        xtal, maxQ=max_q, negative=True, returnF=True
    )
    nonzero = np.linalg.norm(hkls, axis=1) > 0
    hkls = hkls[nonzero]
    structure_factor = structure_factor[nonzero]
    norms = norms[nonzero]
    intensity = np.abs(structure_factor) ** 2
    order = np.argsort(intensity)[::-1]
    hkls = hkls[order]
    structure_factor = structure_factor[order]
    norms = norms[order]
    hkls, structure_factor, norms = _deduplicate_structure_equivalent(
        hkls, structure_factor, norms
    )
    intensity = np.abs(structure_factor) ** 2
    order = np.argsort(intensity)[::-1]
    return hkls[order], intensity[order], norms[order]


def estimate_qnorm_scale(
    peaks,
    detector,
    angle_resolver,
    ub_calculator,
    xtal,
    chi,
    phi,
    tolerance,
    max_q=None,
    hkl_filter=None,
    arm_resolver=None,
    check_cancelled=None,
):
    """Estimate systematic reciprocal-length scale from unmatched peaks.

    :param list[RefinedPeak] peaks:
        Refined candidate peaks that did not produce a confirmed seed.
    :param DetectorCalibration.Detector2D_SXRD detector:
        Detector geometry.
    :param callable angle_resolver:
        Callable returning ``(mu, omega)`` in rad for an image index.
    :param HKLVlieg.UBCalculator ub_calculator:
        UB calculator providing lattice, energy, and wave-vector magnitude.
    :param CTRcalc.UnitCell or CTRcalc.SXRDCrystal xtal:
        Crystal used to search allowed Bragg reflections.
    :param float chi:
        Diffractometer chi angle in rad.
    :param float phi:
        Diffractometer phi angle in rad.
    :param float tolerance:
        Broad Q-norm half-width in Angstrom^-1 used for tentative matches.
    :param float max_q:
        Optional maximum allowed reflection norm in Angstrom^-1.
    :param callable hkl_filter:
        Optional vectorized predicate ``hkl_filter(peak, hkls, norms)`` that
        returns a boolean mask. If provided, only accepted reflections are used
        for the closest-Q tentative match.
    :param callable check_cancelled:
        Optional caller-thread cancellation checkpoint between peak matches.
    :param callable arm_resolver:
        Optional per-image primary-beam-frame arm angles in rad; see
        :func:`angles_from_peak`.
    :returns:
        Dictionary with ``qnorm_scale`` and diagnostic match information, or
        ``None`` if too few finite tentative matches are available.
    :rtype: dict or None
    """
    ratios = []
    matches = []
    for peak in peaks:
        if check_cancelled is not None:
            check_cancelled()
        q_phi = q_phi_from_peak(
            peak, detector, angle_resolver, chi, phi, ub_calculator.getK(),
            arm_resolver=arm_resolver,
        )
        qnorm = float(np.linalg.norm(q_phi))
        hkls, _intensity, norms = allowed_bragg_in_q_region(
            xtal, qnorm, tolerance, max_q=max_q
        )
        if hkl_filter is not None and len(hkls) > 0:
            keep = np.asarray(hkl_filter(peak, hkls, norms), dtype=bool)
            if keep.shape != norms.shape:
                raise ValueError("hkl_filter must return one mask value per HKL")
            hkls = hkls[keep]
            norms = norms[keep]
        if len(norms) == 0:
            continue
        index = int(np.argmin(np.abs(norms - qnorm)))
        norm = float(norms[index])
        if norm <= np.finfo(float).eps:
            continue
        ratio = qnorm / norm
        ratios.append(ratio)
        matches.append(
            {
                "peak": peak,
                "qnorm": qnorm,
                "hkl": np.asarray(hkls[index], dtype=float),
                "configured_norm": norm,
                "qnorm_scale": ratio,
            }
        )
    if len(ratios) < 2:
        return None
    ratios = np.asarray(ratios, dtype=float)
    median = float(np.median(ratios))
    scatter = float(1.4826 * np.median(np.abs(ratios - median)))
    return {
        "qnorm_scale": median,
        "direct_lattice_scale": 1.0 / median,
        "scatter": scatter,
        "matches": matches,
    }


def seed_u_from_single_reflection(ub_calculator, pos, hkl):
    """Build a UB seed using the existing one-reflection z-mode solver.

    :param HKLVlieg.UBCalculator ub_calculator:
        UB calculator initialized with the desired default geometry.
    :param numpy.ndarray pos:
        Six-circle angles ``[alpha, delta, gamma, omega, chi, phi]`` in rad.
    :param numpy.ndarray hkl:
        Candidate Miller indices in r.l.u.
    :returns:
        Candidate orientation matrix from
        :meth:`HKLVlieg.UBCalculator.zmodeUSingleRefl`.
    :rtype: numpy.ndarray
    """
    trial = copy.deepcopy(ub_calculator)
    trial.zmodeUSingleRefl(pos, hkl)
    return np.asarray(trial.getU(), dtype=float)


def score_u_against_observed_q(U, lattice, observed_q, norm_tolerance):
    """Score a U matrix by how closely observed Q vectors index as allowed hkls.

    :param numpy.ndarray U:
        Candidate orientation matrix.
    :param HKLVlieg.Lattice lattice:
        Lattice defining the B matrix.
    :param numpy.ndarray observed_q:
        Observed Q vectors in the phi frame, in Angstrom^-1, shaped ``(N, 3)``.
    :param float norm_tolerance:
        Q-norm tolerance in Angstrom^-1 used to scale the score.
    :returns:
        Median indexing residual in reciprocal-lattice units.
    :rtype: float
    """
    observed_q = np.atleast_2d(np.asarray(observed_q, dtype=float))
    hkl_float = np.linalg.solve(U @ lattice.B_mat, observed_q.T).T
    hkl_round = np.rint(hkl_float)
    q_round = (U @ lattice.B_mat @ hkl_round.T).T
    q_error = np.linalg.norm(q_round - observed_q, axis=1)
    scaled_q_error = q_error / max(norm_tolerance, np.finfo(float).eps)
    hkl_error = np.linalg.norm(hkl_float - hkl_round, axis=1)
    return float(np.median(hkl_error + scaled_q_error))


def rank_ub_seeds(
    peaks,
    detector,
    angle_resolver,
    ub_calculator,
    xtal,
    chi,
    phi,
    qnorm_tolerance=0.05,
    max_q=None,
    qnorm_scale=1.0,
    arm_resolver=None,
    check_cancelled=None,
):
    """Rank automatic UB seeds from refined Bragg-peak candidates.

    :param list[RefinedPeak] peaks:
        Refined peak candidates.
    :param DetectorCalibration.Detector2D_SXRD detector:
        Detector geometry.
    :param callable angle_resolver:
        Callable returning ``(mu, omega)`` in rad for an image index.
    :param HKLVlieg.UBCalculator ub_calculator:
        UB calculator providing lattice, energy, and the current/default U.
    :param CTRcalc.UnitCell or CTRcalc.SXRDCrystal xtal:
        Crystal used to search allowed Bragg reflections.
    :param float chi:
        Diffractometer chi angle in rad.
    :param float phi:
        Diffractometer phi angle in rad.
    :param float qnorm_tolerance:
        Q-norm matching tolerance in Angstrom^-1.
    :param float max_q:
        Optional maximum allowed reflection norm in Angstrom^-1.
    :param float qnorm_scale:
        Multiplicative scale applied to predicted reciprocal-vector norms
        before Q-shell matching.
    :param callable arm_resolver:
        Optional per-image primary-beam-frame arm angles in rad; see
        :func:`angles_from_peak`.
    :param callable check_cancelled:
        Optional caller-thread cancellation checkpoint between HKL hypotheses.
    :returns:
        Candidate UB seeds sorted by increasing score.
    :rtype: list[UBSeed]
    """
    if not peaks:
        return []
    positions = []
    observed_q = []
    for peak in peaks:
        pos = angles_from_peak(
            peak, detector, angle_resolver, chi, phi, arm_resolver
        )
        positions.append(pos)
        observed_q.append(HKLVlieg.calculate_q_phi(pos, ub_calculator.getK()).flatten())
    observed_q = np.asarray(observed_q)
    seeds = []
    for peak, pos, q_phi in zip(peaks, positions, observed_q):
        qnorm = float(np.linalg.norm(q_phi))
        hkls, norms = allowed_bragg_by_qnorm(
            xtal,
            qnorm,
            qnorm_tolerance,
            max_q=max_q,
            qnorm_scale=qnorm_scale,
        )
        for hkl, norm in zip(hkls, norms):
            if check_cancelled is not None:
                check_cancelled()
            try:
                U = seed_u_from_single_reflection(ub_calculator, pos, hkl)
            except Exception:
                logger.debug(
                    "Cannot calculate one-reflection UB seed for hkl=%s",
                    hkl,
                    exc_info=True,
                )
                continue
            score = score_u_against_observed_q(
                U, ub_calculator.lattice, observed_q, qnorm_tolerance
            )
            seeds.append(
                UBSeed(
                    U=U,
                    hkl=np.asarray(hkl, dtype=float),
                    peak=peak,
                    score=score,
                    norm_mismatch=abs(float(norm) * qnorm_scale - qnorm),
                )
            )
    return sorted(seeds, key=lambda seed: (seed.score, seed.norm_mismatch))
