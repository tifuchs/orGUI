# /*##########################################################################
#
# Copyright (c) 2020-2026 Timo Fuchs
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
"""Automatic UB seeding and reflection validation workflow."""

from concurrent.futures import CancelledError
from contextlib import ExitStack
from functools import lru_cache, partial
import logging

import numpy as np
from silx.gui import qt

from .. import logger_utils
from . import autoBraggSearch


logger = logging.getLogger(__name__)


def _count_options(options):
    alpha = float(options.get("peak_alpha", autoBraggSearch.DEFAULT_PEAK_ALPHA))
    width = options.get("peak_half_width")
    if not 0 < alpha < 1:
        raise ValueError("peak_alpha must be a probability between zero and one")
    if width is not None and (not isinstance(width, (int, np.integer)) or width < 0):
        raise ValueError("peak_half_width must be a nonnegative integer in frames")
    return alpha, width


def _significant_peak(peak, alpha, status_callback):
    evidence = peak.evidence
    accepted = evidence is not None and evidence.scan_p <= alpha
    if evidence is None:
        reason = ("count test unavailable: check raw counts, exposure, both sidebands "
                  "in the fine rocking window and the refined position in its ROI")
    else:
        spot = ""
        if evidence.core_counts is not None:
            core_on, core_off = evidence.core_counts
            spot = f"core on/off={core_on}/{core_off}, spot p={evidence.spot_p:.3g}, "
        reason = (f"window={2 * evidence.half_width + 1} frames, "
                  f"on/off={evidence.on}/{evidence.off}, excess={evidence.excess:.4g} "
                  f"counts, rocking p={evidence.local_p:.3g}, "
                  f"{spot}scan p={evidence.scan_p:.3g} (limit {alpha:.3g})")
    message = (f"Rocking test at refined image {peak.imageno} "
               f"(candidate {peak.candidate.imageno}): {reason}.")
    if status_callback is not None:
        event = "peak_significance" if accepted else "rejected"
        status_callback(event, message=message)
    logger.info(message)
    return accepted


def _same_peak(first, second):
    return first.imageno == second.imageno and np.linalg.norm(first.xy - second.xy) < 2


def _horizon_filter(exclude_horizon):
    """Return a predicate on surface-frame gamma (rad), or None for both sides."""
    if exclude_horizon == "none":
        return None
    if exclude_horizon == "below":
        return lambda gamma: gamma >= 0
    if exclude_horizon == "above":
        return lambda gamma: gamma <= 0
    raise ValueError("exclude_horizon must be 'none', 'below', or 'above'")


def _selectable_solutions(refldict, gamma_allowed):
    """Yield in-scan detector solutions on the requested side of the horizon."""
    for solution in (1, 2):
        if not refldict.get(f"selectable_{solution}", False):
            continue
        if f"imageno_{solution}" not in refldict:
            continue
        if gamma_allowed is None or gamma_allowed(refldict[f"angles_{solution}"][2]):
            yield solution


def _angle_limits(options, stage, default=None):
    """Return optional positive (delta, gamma, rocking) half-widths in degrees."""
    key = f"{stage}_angle_tolerances_deg"
    value = options.get(key, default)
    if value is None:
        return None
    limits = np.asarray(value, dtype=float)
    if limits.shape != (3,) or not np.all(np.isfinite(limits) & (limits > 0)):
        raise ValueError(f"{key} requires three finite positive half-widths in degrees")
    return limits


def _peak_angle_errors(measured, predicted, axisname):
    """Compare Vlieg angles in radians; return |Δδ|, |Δγ|, |Δrocking| in degrees."""
    # The scan coordinate is mu = alpha or th = -omega. Absolute differences
    # are sign-invariant, and the motor displacement retains its unwrapped span.
    rocking_index = {"mu": 0, "th": 3}[axisname]
    indices = [1, 2, rocking_index]
    diff = np.asarray(measured, dtype=float)[indices] - np.asarray(predicted)[indices]
    diff[0] = np.arctan2(np.sin(diff[0]), np.cos(diff[0]))
    return np.abs(np.rad2deg(diff))


def _angle_error_text(errors):
    """Format detector and rocking residuals in degrees for the status dialog."""
    return f"|Δδ|={errors[0]:.3g}°, |Δγ|={errors[1]:.3g}°, |Δrocking|={errors[2]:.3g}°"


class AutoBraggWorkflow:
    """Run automatic Bragg/UB workflows against an existing ``orGUI`` window.

    The workflow keeps orchestration separate from the main window while
    delegating access to scan, detector, UB, and reflection state back to the
    supplied ``orGUI`` instance.
    """

    def __init__(self, gui, check_cancelled=None):
        """Create the workflow adapter.

        :param gui: Existing ``orGUI`` main-window instance.
        :param callable check_cancelled:
            Optional caller-thread checkpoint that raises
            :class:`concurrent.futures.CancelledError` to abort.
        """
        self.gui = gui
        self._cancel_callback = check_cancelled

    def _checkpoint(self):
        if self._cancel_callback is not None:
            self._cancel_callback()

    def __getattr__(self, name):
        """Delegate unknown attributes to the wrapped ``orGUI`` instance."""
        return getattr(self.gui, name)

    def _roi_resolver(self, limits):
        if limits is None:
            return None
        return partial(self._project_detector_roi, np.deg2rad(limits[:2]))

    def _project_detector_roi(self, half_widths, frame, xy):
        """Return half-open (row, column) bounds of the four surface-angle corners."""
        detector = self.ubcalc.detectorCal
        shape = np.asarray(detector.detector.shape)
        # A discrete anchor gives one possible aperture per frame and pixel for
        # the scan-wide count test, including after data-driven recentering.
        row, col = np.rint(xy[::-1])
        if not (0 <= row < shape[0] and 0 <= col < shape[1]):
            raise ValueError("Angular ROI centre is outside the detector")
        mu, _ = self.getMuOm(frame)
        arm = self.getArmAngles(frame)
        gamma, delta = detector.surfaceAnglesPoint(
            np.array([row]), np.array([col]), mu, *arm,
        )
        d_delta, d_gamma = half_widths
        gammas = gamma[0] + d_gamma * np.array([-1, -1, 1, 1])
        deltas = delta[0] + d_delta * np.array([-1, 1, -1, 1])
        # The calibration reports principal surface angles. A very wide
        # interval must not fold back onto the detector through the inverse.
        if np.any(np.abs(gammas) >= np.pi / 2) or np.any(np.abs(deltas) >= np.pi / 2):
            grange, drange = detector.rangegamdel(mu, *arm)
            gammas = np.clip(gammas, *grange)
            deltas = np.clip(deltas, *drange)
        corners = detector.pixelsSurfaceAngles(gammas, deltas, mu, *arm)
        if not np.isfinite(corners).all():
            raise ValueError("Cannot project the angular ROI onto the detector")
        # Integer coordinates denote pixel centres. Include the pixel touched
        # by each extremum and clip the half-open slices to the measured image.
        lo = np.clip(np.floor(corners.min(axis=0) + .5), 0, shape).astype(int)
        hi = np.clip(np.floor(corners.max(axis=0) + .5) + 1, 0, shape).astype(int)
        if not np.all((lo <= (row, col)) & ((row, col) < hi)):
            raise ValueError("Projected angular ROI does not contain its centre")
        return np.column_stack((lo, hi))

    def _horizon_mask_resolver(self, gamma_allowed, detector_mask):
        """Resolve a maximum-search mask from each frame's incidence and arm angles."""
        detector = self.ubcalc.detectorCal
        shape = detector.detector.shape
        mu, _omega = self.getMuOm()
        mu, gamma_arm, delta_arm = (
            np.broadcast_to(angle, (len(self.fscan),))
            for angle in (mu, *self.getArmAngles())
        )

        @lru_cache(maxsize=1)
        def mask_at_angles(alpha, arm_gamma, arm_delta):
            """Combine the detector mask with the excluded surface-gamma range."""
            # Bound temporary geometry arrays on large area detectors.
            mask = np.empty(shape, dtype=bool)
            for start in range(0, shape[0], 64):
                self._checkpoint()
                block = mask[start:start + 64]
                rows, cols = np.indices(block.shape)
                gamma, _delta = detector.surfaceAnglesPoint(
                    (rows + start).ravel(), cols.ravel(), alpha, arm_gamma, arm_delta
                )
                block[:] = ~gamma_allowed(gamma.reshape(block.shape))
            if detector_mask is not None:
                np.logical_or(mask, detector_mask, out=mask)
            return mask

        return lambda i: mask_at_angles(mu[i], gamma_arm[i], delta_arm[i])

    def autoFindBraggReference(self, **kwargs):
        """Search the active scan for a Bragg peak and seed the UB matrix.

        The search streams the max-pixel trace image by image, emits the first
        sharp post-burn-in peak candidate after a short lookahead confirmation,
        and validates that candidate immediately. If refinement or Bragg
        indexing fails, the stream continues from the next unread image until a
        valid seed is found or the scan ends.

        :param int burn_in:
            Number of initial images ignored for sharp-increase detection.
            Defaults to ``5``.
        :param float min_sharpness:
            Minimum robust level z-score for automatic candidates. Defaults to
            ``6``.
        :param float min_derivative_sharpness:
            Minimum robust first-difference z-score for automatic candidates.
            Defaults to ``6``.
        :param int lookahead:
            Number of following images read to confirm a local peak-like max
            trace candidate. Defaults to ``2``.
        :param int max_candidates:
            Maximum number of streamed candidates to validate before giving up.
            Defaults to no explicit limit.
        :param float peak_alpha:
            Maximum scan-adjusted Poisson p-value (default 0.01).
        :param int peak_half_width:
            Optional fixed signal half-width in frames. Omit for automatic selection.
        :param float qnorm_tolerance:
            Allowed Q-norm mismatch in Angstrom^-1 when matching Bragg
            reflections. Defaults to ``0.05``.
        :param tuple confirmation_angle_tolerances_deg:
            Optional positive ``(delta, gamma, rocking)`` half-widths in degrees.
            Omission uses the original pixel and image tolerances.
        :param tuple assignment_angle_tolerances_deg:
            First-peak angular limits. By default the detector half-widths
            are four times the confirmation limits. The rocking half-width
            weights the first-peak ranking.
        :param tuple adaptive_confirmation_angle_tolerances_deg:
            Confirmation limits for a broadened search, in the same order
            and units. Defaults to three times the confirmation limits.
        :param tuple adaptive_assignment_angle_tolerances_deg:
            First-peak limits for a broadened search, in the same order
            and units. Defaults to three times the initial assignment limits.
        :param str exclude_horizon:
            Exclude reflections below (negative surface gamma) or above
            (positive surface gamma) the sample horizon. Defaults to ``"none"``.
        :returns:
            Best UB seed, or ``None`` if no reliable seed was found.
        :rtype: orgui.app.autoBraggSearch.UBSeed or None

        .. note::
           CLI-capable when scan, mask, detector, and crystal state are already
           configured. The method updates the reference-reflection table and U.
        """
        with ExitStack() as resources:
            return self._findBraggReference(resources, **kwargs)

    def _findBraggReference(self, resources, **kwargs):
        self._checkpoint()
        peak_alpha, peak_half_width = _count_options(kwargs)
        if self.fscan is None:
            raise ValueError("No scan loaded")
        gamma_allowed = _horizon_filter(kwargs.get("exclude_horizon", "none"))
        status_callback = kwargs.get("status_callback", None)

        def report(event, **fields):
            if status_callback is not None:
                status_callback(event, **fields)

        burn_in = kwargs.get("burn_in", 5)
        history = kwargs.get("history", 20)
        min_history = kwargs.get("min_history", 5)
        min_sharpness = kwargs.get("min_sharpness", 6.0)
        min_derivative_sharpness = kwargs.get("min_derivative_sharpness", 6.0)
        min_prominence_sharpness = kwargs.get("min_prominence_sharpness", 4.0)
        lookahead = kwargs.get("lookahead", 2)
        refractory = kwargs.get("refractory", 3)
        max_candidates = kwargs.get("max_candidates", None)
        mask_distance = kwargs.get("mask_distance", 3)
        qnorm_tolerance = kwargs.get("qnorm_tolerance", 0.05)
        adaptive_after_candidates = kwargs.get("adaptive_after_candidates", 5)
        adaptive_qnorm_tolerance = kwargs.get(
            "adaptive_qnorm_tolerance", max(0.25, 5.0 * qnorm_tolerance)
        )
        adaptive_assignment_pixel_tolerance = kwargs.get(
            "adaptive_assignment_pixel_tolerance",
            max(100.0, 3.0 * kwargs.get("assignment_pixel_tolerance", 30.0)),
        )
        adaptive_confirmation_pixel_tolerance = kwargs.get(
            "adaptive_confirmation_pixel_tolerance",
            max(
                30.0,
                3.0 * kwargs.get("confirmation_pixel_tolerance", 8.0),
            ),
        )
        adaptive_confirmation_image_tolerance = kwargs.get(
            "adaptive_confirmation_image_tolerance",
            max(8, 2 * kwargs.get("confirmation_image_tolerance", 3)),
        )
        confirmation_limits = _angle_limits(kwargs, "confirmation")
        assignment_limits = _angle_limits(
            kwargs, "assignment",
            None if confirmation_limits is None else confirmation_limits * [4, 4, 1],
        )
        retry_assignment_limits = _angle_limits(
            kwargs, "adaptive_assignment",
            None if assignment_limits is None else 3 * assignment_limits,
        )
        retry_confirmation_limits = _angle_limits(
            kwargs, "adaptive_confirmation",
            None if confirmation_limits is None else 3 * confirmation_limits,
        )
        adaptive_scale_detector_filter = kwargs.get(
            "adaptive_scale_detector_filter", True
        )
        adaptive_scale_detector_fraction = kwargs.get(
            "adaptive_scale_detector_fraction", 0.25
        )
        adaptive_scale_outlier_q_tolerance = kwargs.get(
            "adaptive_scale_outlier_q_tolerance",
            adaptive_qnorm_tolerance,
        )
        adaptive_scale_outlier_angle_fraction = kwargs.get(
            "adaptive_scale_outlier_angle_fraction",
            adaptive_scale_detector_fraction,
        )
        hkl_candidate_mode = kwargs.get("hkl_candidate_mode", "detector_position")
        if hkl_candidate_mode == "qnorm":
            logger.warning(
                "Automatic Bragg HKL assignment uses Q-norm search. This "
                "checks more hypotheses and may take longer than detector "
                "position matching."
            )
        elif hkl_candidate_mode != "detector_position":
            raise ValueError(
                "hkl_candidate_mode must be 'detector_position' or 'qnorm'"
            )
        axis_half_width = kwargs.get("axis_half_width", 1.0)
        fine_axis_half_width = kwargs.get("fine_axis_half_width", 0.4)
        roi_size = kwargs.get("roi_size")
        fine_roi_size = kwargs.get("fine_roi_size")

        mask = self.get_detector_mask()
        if mask is None:
            if logger_utils.get_logging_context() == "gui":
                # GUI-only: user-triggered automatic Bragg search confirmation.
                btn = qt.QMessageBox.question(
                    self.gui,
                    "Automatic Bragg search without mask",
                    "No detector mask is set. Automatic Bragg search will "
                    "continue without masked-pixel rejection or mask-aware "
                    "peak refinement.\n\nDo you want to continue?",
                    qt.QMessageBox.Yes | qt.QMessageBox.No,
                    qt.QMessageBox.No,
                )
                if btn != qt.QMessageBox.Yes:
                    report(
                        "failed",
                        message=(
                            "Automatic Bragg search cancelled because no "
                            "detector mask is set."
                        ),
                    )
                    return None
            logger.warning(
                "Automatic Bragg search is running without a detector mask. "
                "Masked-pixel rejection and mask-aware peak refinement will "
                "be disabled."
            )
            report(
                "warning",
                message=(
                    "No detector mask is set; masked-pixel rejection and "
                    "mask-aware peak refinement are disabled."
                ),
            )

        excluded_images = self.excludedImagesDialog.getData()
        self.ubcalc.crystal.setEnergy(self.ubcalc.ubCal.getEnergy() * 1e3)
        max_q = kwargs.get("max_q")
        self._checkpoint()
        if max_q is None:
            # Peak indexing and confirmation must cover the detector's reach
            # over the scan, including Q beyond the calibration image.
            _lower, upper = self._qRangePerFrame((len(self.fscan),))
            max_q = float(np.max(upper))

        logger.info("Start online automatic Bragg max-pixel search")
        report(
            "start",
            message=(
                f"Started automatic Bragg search: mode={hkl_candidate_mode}, images={len(self.fscan)}"  # noqa: E501
            ),
            images_read=0,
        )
        candidate_count = 0
        refined_peaks = []
        unmatched_peaks = []
        qnorm_scale = 1.0
        adaptive_matching = False
        last_scale_fit_count = 0
        scale_revalidation_done = False

        def scale_fit_detector_filter(peak, hkls, norms):
            """Filter scale-fit HKLs by broad predicted detector position."""
            if (
                not adaptive_scale_detector_filter
                or hkl_candidate_mode != "detector_position"
            ):
                return np.ones(len(hkls), dtype=bool)
            if len(hkls) == 0:
                return np.zeros(0, dtype=bool)
            try:
                refldict = self.ubcalc.calcReflection(np.asarray(hkls, dtype=float))
            except Exception:
                logger.debug(
                    "Cannot calculate vectorized detector-position filter "
                    "for adaptive Q-scale fit.",
                    exc_info=True,
                )
                return np.zeros(len(hkls), dtype=bool)
            detvsize, dethsize = self.ubcalc.detectorCal.detector.shape
            half_width = adaptive_scale_detector_fraction * np.array(
                [dethsize, detvsize], dtype=float
            )
            observed_xy = np.asarray(peak.xy, dtype=float)
            keep = np.zeros(len(hkls), dtype=bool)
            gamma_arm, delta_arm = self.getArmAngles(peak.imageno)
            for solution in (1, 2):
                positions = np.atleast_2d(refldict[f"angles_{solution}"])
                xy = self.ubcalc.detectorCal.pixelsSurfaceAngles(
                    positions[:, 2], positions[:, 1], positions[:, 0],
                    gamma_arm, delta_arm,
                )[:, ::-1]
                finite = np.all(np.isfinite(xy), axis=1)
                in_region = np.all(
                    np.abs(xy - observed_xy) <= half_width,
                    axis=1,
                )
                if gamma_allowed is not None:
                    in_region &= gamma_allowed(positions[:, 2])
                keep |= finite & in_region
            return keep

        def filter_scale_fit_matches(qscale_fit):
            """Return provisional scale-fit matches without obvious outliers."""
            if qscale_fit is None:
                return []
            matches = list(qscale_fit.get("matches", ()))
            if not matches:
                return []
            scale = qscale_fit["qnorm_scale"]
            q_residual = np.array(
                [
                    abs(match["configured_norm"] * scale - match["qnorm"])
                    for match in matches
                ]
            )
            q_keep = q_residual <= adaptive_scale_outlier_q_tolerance
            if hkl_candidate_mode != "detector_position":
                for match, residual in zip(matches, q_residual):
                    match["scaled_q_residual"] = float(residual)
                return [match for match, keep in zip(matches, q_keep) if keep]

            hkls = np.asarray([match["hkl"] for match in matches], dtype=float)
            try:
                refldict = self.ubcalc.calcReflection(hkls)
                predicted_1 = np.atleast_2d(
                    np.asarray(refldict["angles_1"], dtype=float)
                )[:, [1, 2]]
                predicted_2 = np.atleast_2d(
                    np.asarray(refldict["angles_2"], dtype=float)
                )[:, [1, 2]]
            except Exception:
                logger.debug(
                    "Cannot calculate vectorized delta/gamma outlier check "
                    "for adaptive Q-scale fit.",
                    exc_info=True,
                )
                predicted_1 = np.full((len(matches), 2), np.inf)
                predicted_2 = np.full((len(matches), 2), np.inf)

            peaks = [match["peak"] for match in matches]
            measured = np.array(
                [self._automaticPeakAngles(peak)[[1, 2]] for peak in peaks]
            )
            try:
                widths = []
                for peak in peaks:
                    self._checkpoint()
                    mu, _omega = self.getMuOm(peak.imageno)
                    gamrange, delrange = self.ubcalc.detectorCal.rangegamdel(
                        mu, *self.getArmAngles(peak.imageno)
                    )
                    widths.append([np.ptp(delrange), np.ptp(gamrange)])
                angle_half_width = (
                    adaptive_scale_outlier_angle_fraction * np.asarray(widths)
                )
            except CancelledError:
                raise
            except Exception:
                logger.debug(
                    "Cannot calculate detector delta/gamma range for "
                    "adaptive Q-scale outlier check.",
                    exc_info=True,
                )
                angle_half_width = np.full(2, np.inf, dtype=float)

            residual_1 = np.abs(predicted_1 - measured)
            residual_2 = np.abs(predicted_2 - measured)
            angle_keep_1 = np.all(residual_1 <= angle_half_width, axis=1)
            angle_keep_2 = np.all(residual_2 <= angle_half_width, axis=1)
            if gamma_allowed is not None:
                for predicted, residual, keep in (
                    (predicted_1, residual_1, angle_keep_1),
                    (predicted_2, residual_2, angle_keep_2),
                ):
                    excluded = ~gamma_allowed(predicted[:, 1])
                    keep[excluded] = False
                    residual[excluded] = np.inf
            delgam_error = np.minimum(
                np.linalg.norm(residual_1, axis=1),
                np.linalg.norm(residual_2, axis=1),
            )
            keep = q_keep & (angle_keep_1 | angle_keep_2)
            for match, qres, dgerr in zip(matches, q_residual, delgam_error):
                match["scaled_q_residual"] = float(qres)
                match["delgam_error"] = float(dgerr)
            return [match for match, keep_match in zip(matches, keep) if keep_match]

        def validate_automatic_peak(
            peak,
            current_qnorm_tolerance,
            current_assignment_pixel_tolerance,
            current_confirmation_pixel_tolerance,
            current_confirmation_image_tolerance,
            broadened,
        ):
            """Try HKL assignment and second-peak confirmation for ``peak``."""
            self._checkpoint()
            if hkl_candidate_mode == "qnorm":
                seeds = autoBraggSearch.rank_ub_seeds(
                    [peak],
                    self.ubcalc.detectorCal,
                    self.getMuOm,
                    self.ubcalc.ubCal,
                    self.ubcalc.crystal,
                    self.ubcalc.chi,
                    self.ubcalc.phi,
                    qnorm_tolerance=current_qnorm_tolerance,
                    max_q=max_q,
                    qnorm_scale=qnorm_scale,
                    arm_resolver=self.getArmAngles,
                    check_cancelled=self._cancel_callback,
                )
            else:
                seeds = self._rankAutomaticSeedsByDetectorPosition(
                    peak,
                    q_tolerance=current_qnorm_tolerance,
                    max_q=max_q,
                    pixel_tolerance=current_assignment_pixel_tolerance,
                    angle_limits=(
                        retry_assignment_limits if broadened else assignment_limits
                    ),
                    max_reflections=kwargs.get("assignment_reflections", 40),
                    qnorm_scale=qnorm_scale,
                    gamma_allowed=gamma_allowed,
                )
            if not seeds:
                return None, None, "no HKL hypotheses in local Q region"
            report(
                "hkl_hypotheses",
                count=len(seeds),
                message=(
                    f"Testing {len(seeds)} HKL hypotheses for candidate image {peak.imageno}."  # noqa: E501
                ),
            )

            if hkl_candidate_mode == "detector_position":
                seed_hypotheses = seeds
            else:
                seed_hypotheses = seeds[: kwargs.get("max_seed_hypotheses", 12)]
            for candidate_seed in seed_hypotheses:
                self._checkpoint()
                confirmation = self._confirmAutomaticBraggSeed(
                    candidate_seed,
                    mask=mask,
                    excluded_images=excluded_images,
                    max_q=max_q,
                    axis_half_width=axis_half_width,
                    fine_axis_half_width=fine_axis_half_width,
                    roi_size=roi_size,
                    fine_roi_size=fine_roi_size,
                    pixel_tolerance=current_confirmation_pixel_tolerance,
                    image_tolerance=current_confirmation_image_tolerance,
                    angle_limits=(
                        retry_confirmation_limits if broadened else confirmation_limits
                    ),
                    max_reflections=kwargs.get("confirmation_reflections", 12),
                    gamma_allowed=gamma_allowed,
                    intensity_ratio_check=kwargs.get("intensity_ratio_check", False),
                    intensity_ratio_tolerance=kwargs.get(
                        "intensity_ratio_tolerance", 0.5
                    ),
                    peak_alpha=peak_alpha,
                    peak_half_width=peak_half_width,
                    status_callback=status_callback,
                )
                if confirmation is not None:
                    if np.isfinite(confirmation["predicted_intensity_ratio"]):
                        intensity_message = (
                            "intensity ratio obs/calc={:.3g}/{:.3g}".format(
                                confirmation["observed_intensity_ratio"],
                                confirmation["predicted_intensity_ratio"],
                            )
                        )
                    else:
                        intensity_message = (
                            "scan p seed/confirmation={:.3g}/{:.3g}".format(
                                peak.evidence.scan_p,
                                confirmation["peak"].evidence.scan_p,
                            )
                        )
                    angle_errors = confirmation.get("angle_errors_deg")
                    if angle_errors is None:
                        position_message = (
                            f"pixel error={confirmation['pixel_error']:.3g}, "
                            f"image error={confirmation['image_error']}"
                        )
                    else:
                        position_message = _angle_error_text(angle_errors)
                    report(
                        "confirmation",
                        message=(
                            f"Confirmed hkl={candidate_seed.hkl} with second "
                            f"hkl={confirmation['hkl']}; {position_message}, "
                            f"{intensity_message}"
                        ),
                    )
                    return candidate_seed, confirmation, None
            return None, None, "no second Bragg peak confirmed the HKL assignment"

        def accept_automatic_seed(seed, confirmation):
            """Apply a confirmed automatic UB seed and add reference peaks."""
            self._checkpoint()
            self.ubcalc.ubCal.setU(seed.U)
            self.ubcalc.uedit.setU(seed.U)
            eventdict = {"x": seed.peak.xy[0], "y": seed.peak.xy[1]}
            refl = self.reflectionSel.addReflection(
                eventdict, seed.peak.imageno, seed.hkl
            )
            if confirmation is not None:
                confirm_eventdict = {
                    "x": confirmation["peak"].xy[0],
                    "y": confirmation["peak"].xy[1],
                }
                self.reflectionSel.addReflection(
                    confirm_eventdict,
                    confirmation["peak"].imageno,
                    confirmation["hkl"],
                )
            extra_q_tolerance = (
                adaptive_qnorm_tolerance if adaptive_matching else qnorm_tolerance
            )
            try:
                extra_count = self._addAutomaticObservedReflections(
                    refined_peaks,
                    seed,
                    confirmation,
                    q_tolerance=extra_q_tolerance,
                    score_tolerance_deg=2.0,
                    intensity_ratio_check=kwargs.get("intensity_ratio_check", False),
                    intensity_ratio_tolerance=kwargs.get(
                        "intensity_ratio_tolerance", 0.5
                    ),
                    peak_alpha=peak_alpha,
                    status_callback=status_callback,
                )
            finally:
                self.reflectionSel.setReflectionActive(refl.identifier)
                self._onChangeImage(seed.peak.imageno)
                self._onCenterGraph(seed.peak.xy)
                self.ubcalc.updateReflectionMismatch()
                self.ubcalc.sigReplotRequest.emit(False)
            if extra_count:
                report(
                    "accepted",
                    message=(
                        f"Added {extra_count} additional observed Bragg reference "
                        "reflection(s) after U confirmation."
                    ),
                )
            logger.info(
                "Automatic Bragg seed selected hkl=%s at image %s, xy=%s, "
                "score=%.4g, norm mismatch=%.4g Angstrom^-1.",
                seed.hkl,
                seed.peak.imageno,
                seed.peak.xy,
                seed.score,
                seed.norm_mismatch,
            )
            report(
                "success",
                message=(
                    f"Selected hkl={seed.hkl} at image={seed.peak.imageno}, xy=({seed.peak.xy[0]:.2f}, {seed.peak.xy[1]:.2f}), "  # noqa: E501
                    f"norm mismatch={seed.norm_mismatch:.4g}"
                ),
            )
            return seed

        candidates = autoBraggSearch.iter_sharp_peak_candidates(
            self.fscan,
            mask=mask,
            background_image=self.background_image,
            excluded_images=excluded_images,
            burn_in=burn_in,
            history=history,
            min_history=min_history,
            level_z=min_sharpness,
            derivative_z=min_derivative_sharpness,
            lookahead=lookahead,
            min_prominence_z=min_prominence_sharpness,
            refractory=refractory,
            mask_distance=mask_distance,
            max_workers=self.numberthreads,
            check_cancelled=self._cancel_callback,
            maximum_mask_for_frame=(
                self._horizon_mask_resolver(gamma_allowed, mask)
                if gamma_allowed is not None else None
            ),
        )
        close_stream = getattr(candidates, "close", None)
        if close_stream is not None:
            resources.callback(close_stream)
        for maximum in candidates:
            report(
                "candidate",
                message=(
                    f"Candidate {candidate_count + 1}: image={maximum.imageno}, xy=({maximum.xy[0]:.2f}, {maximum.xy[1]:.2f}), "  # noqa: E501
                    f"max={maximum.value:.4g}, z={maximum.sharpness:.3g}, dz={maximum.derivative_sharpness:.3g}"  # noqa: E501
                ),
                images_read=min(
                    len(self.fscan),
                    maximum.imageno + lookahead + 1,
                ),
            )
            candidate_count += 1
            if max_candidates is not None and candidate_count > max_candidates:
                logger.warning(
                    "Automatic Bragg search stopped after %s rejected candidates.",
                    max_candidates,
                )
                report(
                    "failed",
                    message=(f"Stopped after {max_candidates} rejected candidates."),
                )
                return None
            if hkl_candidate_mode == "detector_position":
                seed_limits = (retry_assignment_limits if adaptive_matching
                               else assignment_limits)
            else:
                seed_limits = (retry_confirmation_limits if adaptive_matching
                               else confirmation_limits)
            try:
                peak = autoBraggSearch.refine_peak_3d(
                    self.fscan,
                    maximum,
                    roi_at_frame=self._roi_resolver(seed_limits),
                    axis_half_width=axis_half_width,
                    peak_half_width=peak_half_width,
                    roi_size=roi_size,
                    fine_axis_half_width=fine_axis_half_width,
                    fine_roi_size=fine_roi_size,
                    mask=mask,
                    background_image=self.background_image,
                    excluded_images=excluded_images,
                    max_workers=self.numberthreads,
                    check_cancelled=self._cancel_callback,
                )
            except CancelledError:
                raise
            except Exception:
                logger.warning(
                    "Skipping automatic Bragg candidate in image %s after "
                    "3D peak refinement failed.",
                    maximum.imageno,
                    exc_info=True,
                )
                report(
                    "rejected",
                    message=(
                        f"Rejected candidate image {maximum.imageno}: 3D refinement failed."  # noqa: E501
                    ),
                )
                continue
            if not autoBraggSearch.far_from_mask(mask, peak.xy, mask_distance):
                logger.info(
                    "Skipping automatic Bragg candidate in image %s because "
                    "the refined peak is too close to masked pixels.",
                    peak.imageno,
                )
                report(
                    "rejected",
                    message=(
                        f"Rejected candidate image {peak.imageno}: refined peak is too "
                        "close to masked pixels."
                    ),
                )
                continue
            if gamma_allowed is not None and not gamma_allowed(
                self._automaticPeakAngles(peak)[2]
            ):
                report(
                    "rejected",
                    message=(
                        f"Rejected refined peak in image {peak.imageno} "
                        "on the excluded side of the sample horizon."
                    ),
                )
                continue
            report(
                "refined",
                message=(
                    f"Refined candidate: image={peak.imageno}, axis={peak.axis_value:.5g}, "  # noqa: E501
                    f"xy=({peak.xy[0]:.2f}, {peak.xy[1]:.2f})"
                ),
            )
            if not _significant_peak(peak, peak_alpha, status_callback):
                continue
            refined_peaks.append(peak)
            if (
                not scale_revalidation_done
                and len(unmatched_peaks) >= adaptive_after_candidates
                and len(unmatched_peaks) > last_scale_fit_count
            ):
                broadening_started = not adaptive_matching
                qscale_fit = autoBraggSearch.estimate_qnorm_scale(
                    unmatched_peaks,
                    self.ubcalc.detectorCal,
                    self.getMuOm,
                    self.ubcalc.ubCal,
                    self.ubcalc.crystal,
                    self.ubcalc.chi,
                    self.ubcalc.phi,
                    adaptive_qnorm_tolerance,
                    max_q=max_q,
                    hkl_filter=scale_fit_detector_filter,
                    arm_resolver=self.getArmAngles,
                    check_cancelled=self._cancel_callback,
                )
                last_scale_fit_count = len(unmatched_peaks)
                adaptive_matching = True
                if qscale_fit is not None:
                    qnorm_scale = qscale_fit["qnorm_scale"]
                    if broadening_started:
                        logger.warning(
                            "Automatic Bragg search broadened the Q shell "
                            "from %.4g to %.4g Angstrom^-1 after %s "
                            "unmatched candidates. Tentative reciprocal Q "
                            "scale is %.5g (direct lattice scale %.5g, "
                            "scatter %.3g).",
                            qnorm_tolerance,
                            adaptive_qnorm_tolerance,
                            len(unmatched_peaks),
                            qnorm_scale,
                            qscale_fit["direct_lattice_scale"],
                            qscale_fit["scatter"],
                        )
                        report(
                            "adaptive",
                            message=(
                                "Q shell broadened from {:.4g} to {:.4g} "
                                "Angstrom^-1 after {} unmatched candidates. "
                                "Tentative reciprocal Q scale={:.5g} "
                                "(direct lattice scale={:.5g}, scatter={:.3g}).".format(
                                    qnorm_tolerance,
                                    adaptive_qnorm_tolerance,
                                    len(unmatched_peaks),
                                    qnorm_scale,
                                    qscale_fit["direct_lattice_scale"],
                                    qscale_fit["scatter"],
                                )
                            ),
                        )
                    else:
                        report(
                            "adaptive",
                            message=(
                                "Recomputed adaptive Q scale from {} "
                                "unmatched candidates: reciprocal scale={:.5g} "
                                "(direct lattice scale={:.5g}, scatter={:.3g}).".format(
                                    len(unmatched_peaks),
                                    qnorm_scale,
                                    qscale_fit["direct_lattice_scale"],
                                    qscale_fit["scatter"],
                                )
                            ),
                        )
                    inlier_matches = filter_scale_fit_matches(qscale_fit)
                    if len(inlier_matches) >= adaptive_after_candidates:
                        qnorm_scale = float(
                            np.median(
                                [match["qnorm_scale"] for match in inlier_matches]
                            )
                        )
                        report(
                            "adaptive",
                            message=(
                                "Scale-fit outlier check kept {}/{} "
                                "provisional reflections; rechecking their "
                                "automatic UB validation with inlier Q "
                                "scale {:.5g}.".format(
                                    len(inlier_matches),
                                    len(qscale_fit["matches"]),
                                    qnorm_scale,
                                )
                            ),
                        )
                        for match in inlier_matches:
                            seed, confirmation, _reason = validate_automatic_peak(
                                match["peak"],
                                adaptive_qnorm_tolerance,
                                adaptive_assignment_pixel_tolerance,
                                adaptive_confirmation_pixel_tolerance,
                                adaptive_confirmation_image_tolerance,
                                broadened=True,
                            )
                            if seed is not None:
                                return accept_automatic_seed(seed, confirmation)
                        report(
                            "adaptive",
                            message=(
                                f"Rechecked {len(inlier_matches)} scale-fit provisional "  # noqa: E501
                                "reflections; no second-peak confirmation "
                                "was found."
                            ),
                        )
                        scale_revalidation_done = True
                    else:
                        report(
                            "adaptive",
                            message=(
                                "Scale-fit outlier check kept {}/{} "
                                "provisional reflections; continuing the "
                                "stream until at least {} remain.".format(
                                    len(inlier_matches),
                                    len(qscale_fit["matches"]),
                                    adaptive_after_candidates,
                                )
                            ),
                        )
                else:
                    if broadening_started:
                        logger.warning(
                            "Automatic Bragg search broadened the Q shell "
                            "from %.4g to %.4g Angstrom^-1 after %s "
                            "unmatched candidates. No reliable Q-scale fit "
                            "was available.",
                            qnorm_tolerance,
                            adaptive_qnorm_tolerance,
                            len(unmatched_peaks),
                        )
                        report(
                            "adaptive",
                            message=(
                                f"Q shell broadened from {qnorm_tolerance:.4g} to {adaptive_qnorm_tolerance:.4g} "  # noqa: E501
                                f"Angstrom^-1 after {len(unmatched_peaks)} unmatched candidates. "  # noqa: E501
                                "No reliable Q-scale fit was available."
                            ),
                        )
                    else:
                        report(
                            "adaptive",
                            message=(
                                f"Rechecked adaptive Q-scale fit from {len(unmatched_peaks)} "  # noqa: E501
                                "unmatched candidates; no reliable Q-scale "
                                "fit was available."
                            ),
                        )

            current_qnorm_tolerance = (
                adaptive_qnorm_tolerance if adaptive_matching else qnorm_tolerance
            )
            current_assignment_pixel_tolerance = (
                adaptive_assignment_pixel_tolerance
                if adaptive_matching
                else kwargs.get("assignment_pixel_tolerance", 30.0)
            )
            current_confirmation_pixel_tolerance = (
                adaptive_confirmation_pixel_tolerance
                if adaptive_matching
                else kwargs.get("confirmation_pixel_tolerance", 8.0)
            )
            current_confirmation_image_tolerance = (
                adaptive_confirmation_image_tolerance
                if adaptive_matching
                else kwargs.get("confirmation_image_tolerance", 3)
            )

            seed, confirmation, rejection_reason = validate_automatic_peak(
                peak,
                current_qnorm_tolerance,
                current_assignment_pixel_tolerance,
                current_confirmation_pixel_tolerance,
                current_confirmation_image_tolerance,
                broadened=adaptive_matching,
            )
            if seed is None:
                logger.warning(
                    "Skipping automatic Bragg candidate in image %s because %s.",
                    peak.imageno,
                    rejection_reason,
                )
                report(
                    "rejected",
                    message=(
                        f"Rejected candidate image {peak.imageno}: {rejection_reason}."
                    ),
                )
                unmatched_peaks.append(peak)
                continue
            return accept_automatic_seed(seed, confirmation)

        self._checkpoint()
        logger.warning(
            "Automatic Bragg search reached the end of the scan without a "
            "valid Bragg seed."
        )
        report(
            "failed",
            message="Reached the end of the scan without a valid Bragg seed.",
            images_read=len(self.fscan),
        )
        return None

    def _rankAutomaticSeedsByDetectorPosition(
        self,
        peak,
        q_tolerance=0.05,
        max_q=None,
        pixel_tolerance=30.0,
        max_reflections=40,
        qnorm_scale=1.0,
        gamma_allowed=None,
        angle_limits=None,
    ):
        """Rank HKL hypotheses by predicted detector position.

        :param orgui.app.autoBraggSearch.RefinedPeak peak:
            Refined first peak.
        :param float q_tolerance:
            Q-shell half-width around the measured peak norm in Angstrom^-1.
        :param float max_q:
            Optional maximum allowed reflection norm in Angstrom^-1.
        :param float pixel_tolerance:
            Maximum detector-position mismatch in pixels for candidate seeds.
        :param int max_reflections:
            Maximum intensity-sorted HKLs from the Q shell to test.
        :param float qnorm_scale:
            Multiplicative scale applied to predicted reciprocal-vector norms
            before Q-shell matching.
        :returns:
            Candidate seeds sorted by detector mismatch, then intensity rank.
        :rtype: list[orgui.app.autoBraggSearch.UBSeed]
        """
        q_phi = autoBraggSearch.q_phi_from_peak(
            peak,
            self.ubcalc.detectorCal,
            self.getMuOm,
            self.ubcalc.chi,
            self.ubcalc.phi,
            self.ubcalc.ubCal.getK(),
            arm_resolver=self.getArmAngles,
        )
        qnorm = float(np.linalg.norm(q_phi))
        hkls, intensity, norms = autoBraggSearch.allowed_bragg_in_q_region(
            self.ubcalc.crystal,
            qnorm,
            q_tolerance,
            max_q=max_q,
            qnorm_scale=qnorm_scale,
        )
        if len(hkls) > 0:
            expanded = []
            seen = set()
            for hkl, inten, norm in zip(
                hkls[:max_reflections],
                intensity[:max_reflections],
                norms[:max_reflections],
            ):
                self._checkpoint()
                same_q_tolerance = max(1e-6, 1e-5 * max(1.0, abs(norm)))
                group_hkls, group_intensity, group_norms = (
                    autoBraggSearch.allowed_bragg_same_q(
                        self.ubcalc.crystal,
                        float(norm),
                        tolerance=same_q_tolerance,
                        max_q=max_q,
                    )
                )
                if len(group_hkls) == 0:
                    group_hkls = np.asarray([hkl], dtype=float)
                    group_intensity = np.asarray([inten], dtype=float)
                    group_norms = np.asarray([norm], dtype=float)
                for group_hkl, group_inten, group_norm in zip(
                    group_hkls, group_intensity, group_norms
                ):
                    key = tuple(np.round(group_hkl, 8))
                    if key in seen:
                        continue
                    seen.add(key)
                    expanded.append((group_hkl, group_inten, group_norm))
            if expanded:
                hkls = np.asarray([item[0] for item in expanded], dtype=float)
                intensity = np.asarray([item[1] for item in expanded], dtype=float)
                norms = np.asarray([item[2] for item in expanded], dtype=float)
                order = np.argsort(intensity)[::-1]
                hkls = hkls[order]
                intensity = intensity[order]
                norms = norms[order]
        pos = self._automaticPeakAngles(peak)
        previous_u = np.asarray(self.ubcalc.ubCal.getU()).copy()
        seeds = []
        try:
            for hkl, _intensity, norm in zip(
                hkls,
                intensity,
                norms,
            ):
                self._checkpoint()
                try:
                    refldict = self.searchPixelCoordHKL(hkl)
                except Exception:
                    logger.debug(
                        "Cannot predict first-peak HKL hypothesis %s",
                        hkl,
                        exc_info=True,
                    )
                    continue
                solution_mismatches = []
                for solution in _selectable_solutions(refldict, gamma_allowed):
                    predicted_xy = np.asarray(refldict[f"xy_{solution}"], dtype=float)
                    predicted_imageno = refldict[f"imageno_{solution}"]
                    pixel_error = np.linalg.norm(peak.xy - predicted_xy)
                    image_error = abs(peak.imageno - int(predicted_imageno))
                    if angle_limits is None:
                        score = pixel_error + image_error
                    else:
                        errors = _peak_angle_errors(
                            pos, refldict[f"angles_{solution}"], self.fscan.axisname
                        )
                        normalized = errors / angle_limits
                        if not (
                            np.all(normalized[:2] <= 1) and np.isfinite(normalized[2])
                        ):
                            continue
                        score = np.linalg.norm(normalized)
                    solution_mismatches.append((score, pixel_error))
                if not solution_mismatches:
                    continue
                score, pixel_error = min(solution_mismatches)
                if angle_limits is None and pixel_error > pixel_tolerance:
                    continue
                try:
                    U = autoBraggSearch.seed_u_from_single_reflection(
                        self.ubcalc.ubCal, pos, hkl
                    )
                except Exception:
                    logger.debug(
                        "Cannot calculate one-reflection UB seed for hkl=%s",
                        hkl,
                        exc_info=True,
                    )
                    continue
                seeds.append(
                    autoBraggSearch.UBSeed(
                        U=U,
                        hkl=np.asarray(hkl, dtype=float),
                        peak=peak,
                        score=float(score),
                        norm_mismatch=abs(float(norm) * qnorm_scale - qnorm),
                        position_mismatch=float(pixel_error),
                    )
                )
        finally:
            self.ubcalc.ubCal.setU(previous_u)
        if angle_limits is not None:
            return sorted(seeds, key=lambda seed: (seed.score, seed.norm_mismatch))
        return sorted(
            seeds,
            key=lambda seed: (
                seed.position_mismatch,
                seed.norm_mismatch,
                seed.score,
            ),
        )

    def _automaticReflectionIntensity(self, hkl):
        """Return calculated ``abs(F)**2`` for one Bragg reflection."""
        hkl = np.asarray(hkl, dtype=float)
        h = np.asarray([hkl[0]], dtype=float)
        k = np.asarray([hkl[1]], dtype=float)
        l = np.asarray([hkl[2]], dtype=float)  # noqa: E741
        if hasattr(self.ubcalc.crystal, "uc_bulk"):
            structure_factor = self.ubcalc.crystal.uc_bulk.F_uc(h, k, l)[0]
        else:
            structure_factor = self.ubcalc.crystal.F_uc(h, k, l)[0]
        return float(np.abs(structure_factor) ** 2)

    def _addAutomaticObservedReflections(
        self,
        peaks,
        seed,
        confirmation,
        q_tolerance,
        score_tolerance_deg=2.0,
        intensity_ratio_check=False,
        intensity_ratio_tolerance=0.5,
        status_callback=None,
        peak_alpha=autoBraggSearch.DEFAULT_PEAK_ALPHA,
    ):
        """Add already-observed peaks that match the confirmed UB matrix.

        :param list[orgui.app.autoBraggSearch.RefinedPeak] peaks:
            Refined peaks already observed during the automatic search.
        :param orgui.app.autoBraggSearch.UBSeed seed:
            Accepted seed reflection.
        :param dict confirmation:
            Accepted confirmation reflection dictionary.
        :param float q_tolerance:
            Maximum Q-norm mismatch in Angstrom^-1.
        :param float score_tolerance_deg:
            Maximum angular UB mismatch in deg.
        :param bool intensity_ratio_check:
            If true, require each added reflection intensity to match the mean
            observed/calculated intensity scale within tolerance.
        :param float intensity_ratio_tolerance:
            Maximum fractional deviation from the mean intensity scale.
        :param callable status_callback:
            Optional automatic-search status callback for GUI/CLI feedback.
        :returns:
            Number of additional reflections added.
        :rtype: int
        """
        if not peaks:
            return 0
        accepted = []
        for accepted_peak in (seed.peak, confirmation.get("peak")):
            if accepted_peak is not None:
                accepted.append(accepted_peak)
        intensity_scale = []
        if intensity_ratio_check:
            intensity_refs = [
                (seed.peak, seed.hkl),
                (confirmation.get("peak"), confirmation.get("hkl")),
            ]
            for ref_peak, ref_hkl in intensity_refs:
                if ref_peak is None or ref_hkl is None:
                    continue
                ref_intensity = autoBraggSearch.estimate_rocking_intensity(ref_peak)
                ref_f2 = self._automaticReflectionIntensity(ref_hkl)
                if (
                    ref_intensity is not None
                    and ref_intensity["intensity"] > 0.0
                    and ref_f2 > 0.0
                ):
                    intensity_scale.append(ref_intensity["intensity"] / ref_f2)

        added = 0
        tested_peaks = []
        for peak in peaks:
            self._checkpoint()
            if any(_same_peak(peak, existing) for existing in accepted):
                continue
            if any(_same_peak(peak, existing) for existing in tested_peaks):
                continue
            tested_peaks.append(peak)
            if not _significant_peak(peak, peak_alpha, status_callback):
                continue
            angles = self._automaticPeakAngles(peak)
            try:
                h, k, l = self.ubcalc.angles.anglesToHkl(*angles)  # noqa: E741
            except Exception:
                logger.debug(
                    "Cannot convert observed automatic peak at image %s, xy=%s to HKL.",
                    peak.imageno,
                    peak.xy,
                    exc_info=True,
                )
                continue
            measured_hkl = np.asarray([h, k, l], dtype=float).reshape(3)
            rounded_hkl = np.rint(measured_hkl).astype(float)
            if not np.all(np.isfinite(measured_hkl)) or np.allclose(rounded_hkl, 0.0):
                continue

            if status_callback is not None:
                status_callback(
                    "observed_hkl",
                    message=(
                        f"Observed peak image={peak.imageno}, xy=({peak.xy[0]:.2f}, {peak.xy[1]:.2f}): "  # noqa: E501
                        f"HKL from angles=({measured_hkl[0]:.3f}, {measured_hkl[1]:.3f}, {measured_hkl[2]:.3f}), rounded={rounded_hkl}."  # noqa: E501
                    ),
                )
            logger.info(
                "Automatic observed peak image=%s, xy=%s gives HKL=%s; rounded to %s.",
                peak.imageno,
                peak.xy,
                measured_hkl,
                rounded_hkl,
            )
            try:
                mismatch = self.ubcalc.getReflectionMismatch(
                    np.atleast_2d(rounded_hkl),
                    np.atleast_2d(angles),
                )
            except Exception:
                logger.debug(
                    "Cannot score observed automatic peak hkl=%s",
                    rounded_hkl,
                    exc_info=True,
                )
                continue
            angular_mismatch_deg = float(
                np.rad2deg(np.asarray(mismatch["angle_mismatch"])[0])
            )
            q_mismatch = float(np.asarray(mismatch["norm_mismatch"])[0])
            message = (
                f"Observed peak image={peak.imageno} rounded hkl={rounded_hkl}: angular "  # noqa: E501
                f"mismatch={angular_mismatch_deg:.4g} deg, Q mismatch={q_mismatch:.4g} Angstrom^-1 "  # noqa: E501
                f"(limits {score_tolerance_deg:.4g} deg, {q_tolerance:.4g} Angstrom^-1)."  # noqa: E501
            )
            logger.info(message)
            if status_callback is not None:
                status_callback("observed_hkl_test", message=message)
            if angular_mismatch_deg > score_tolerance_deg or q_mismatch > q_tolerance:
                continue
            intensity_message = ""
            peak_intensity = None
            if intensity_ratio_check:
                peak_intensity = autoBraggSearch.estimate_rocking_intensity(peak)
                peak_f2 = self._automaticReflectionIntensity(rounded_hkl)
                if (
                    peak_intensity is None
                    or peak_intensity["intensity"] <= 0.0
                    or peak_f2 <= 0.0
                    or not intensity_scale
                ):
                    logger.info(
                        "Rejected observed automatic Bragg reflection hkl=%s "
                        "at image %s because intensity scale could not be "
                        "tested.",
                        rounded_hkl,
                        peak.imageno,
                    )
                    continue
                observed_scale = peak_intensity["intensity"] / peak_f2
                mean_scale = float(np.mean(intensity_scale))
                scale_error = abs(observed_scale - mean_scale) / mean_scale
                intensity_message = f", intensity scale={observed_scale:.4g}, mean scale={mean_scale:.4g}, relerr={scale_error:.3g}"  # noqa: E501
                message = (
                    f"Observed peak image={peak.imageno} rounded hkl={rounded_hkl} intensity check: "  # noqa: E501
                    f"scale={observed_scale:.4g}, mean scale={mean_scale:.4g}, relerr={scale_error:.3g} "  # noqa: E501
                    f"(limit {intensity_ratio_tolerance:.3g})."
                )
                logger.info(message)
                if status_callback is not None:
                    status_callback("observed_intensity_test", message=message)
                if scale_error > intensity_ratio_tolerance:
                    continue
            self._checkpoint()
            self.reflectionSel.addReflection(
                {"x": peak.xy[0], "y": peak.xy[1]},
                peak.imageno,
                rounded_hkl,
            )
            if (
                intensity_ratio_check
                and peak_intensity is not None
                and peak_intensity["intensity"] > 0.0
            ):
                intensity_scale.append(observed_scale)
            added += 1
            logger.info(
                "Added observed automatic Bragg reflection hkl=%s at image "
                "%s, xy=%s, angular mismatch=%.4g deg, Q mismatch=%.4g "
                "Angstrom^-1%s.",
                rounded_hkl,
                peak.imageno,
                peak.xy,
                angular_mismatch_deg,
                q_mismatch,
                intensity_message,
            )
        return added

    def _automaticPeakAngles(self, peak):
        """Return Vlieg angles in rad for one refined automatic peak."""
        return autoBraggSearch.angles_from_peak(
            peak, self.ubcalc.detectorCal, self.getMuOm,
            self.ubcalc.chi, self.ubcalc.phi, arm_resolver=self.getArmAngles,
        )

    def _recalculateAutomaticUFromReflections(self):
        """Recalculate U from current reference reflections without dialogs."""
        hkls, angles = self.getReflections()
        if len(hkls) < 1:
            raise ValueError("At least one reflection is required")
        if len(hkls) == 1:
            self.ubcalc.ubCal.zmodeUSingleRefl(angles[0], hkls[0])
        elif len(hkls) == 2:
            self.ubcalc.ubCal.setPrimaryReflection(angles[0], hkls[0])
            self.ubcalc.ubCal.setSecondayReflection(angles[1], hkls[1])
            self.ubcalc.ubCal.calculateU()
        else:
            self.ubcalc.ubCal.calculateUFromReflections(hkls, angles)
        self.ubcalc.uedit.setU(self.ubcalc.ubCal.getU())
        self.ubcalc.updateReflectionMismatch()
        self.ubcalc.sigReplotRequest.emit(False)

    def _automaticReflectionIntensityScale(
        self,
        refl,
        mask=None,
        axis_half_width=1.0,
        fine_axis_half_width=0.4,
        roi_size=None,
        fine_roi_size=None,
        roi_at_frame=None,
    ):
        """Return observed/calculated intensity scale for one reflection."""
        candidate = autoBraggSearch.ImageMaximum(
            int(refl.imageno),
            np.asarray(refl.xy, dtype=float),
            np.nan,
        )
        peak = autoBraggSearch.refine_peak_3d(
            self.fscan,
            candidate,
            roi_at_frame=roi_at_frame,
            axis_half_width=axis_half_width,
            roi_size=roi_size,
            fine_axis_half_width=fine_axis_half_width,
            fine_roi_size=fine_roi_size,
            mask=mask,
            background_image=self.background_image,
            excluded_images=self.excludedImagesDialog.getData(),
            max_workers=self.numberthreads,
            check_cancelled=self._cancel_callback,
        )
        intensity = autoBraggSearch.estimate_rocking_intensity(peak)
        f2 = self._automaticReflectionIntensity(refl.hkl)
        if intensity is None or intensity["intensity"] <= 0.0 or f2 <= 0.0:
            return None, peak
        return intensity["intensity"] / f2, peak

    def autoAddCalculatedBraggReflections(self, count, **kwargs):
        """Validate and add calculated Bragg reflections from the current UB.

        :param int count:
            Number of additional reflections to add.
        :param tuple confirmation_angle_tolerances_deg:
            Optional ``(delta, gamma, rocking)`` half-widths in degrees for
            comparing each refined peak with its unrounded calculated solution.
            The angular search uses a separate ``additional_q_tolerance``
            (default 0.25 Angstrom^-1) for its final Q-norm mismatch check.
        :param kwargs:
            Automatic Bragg options from
            :class:`orgui.app.QReflectionSelector.AutoBraggOptionsDialog`.
        :returns:
            Number of accepted reflections.
        :rtype: int

        .. note::
           GUI-only. This method mutates the reference-reflection table,
           performs local image peak searches, and emits GUI update signals.
        """
        self._checkpoint()
        if self.fscan is None:
            raise ValueError("No scan loaded")
        count = int(count)
        if count <= 0:
            return 0
        gamma_allowed = _horizon_filter(kwargs.get("exclude_horizon", "none"))
        status_callback = kwargs.get("status_callback", None)

        def report(event, **fields):
            if status_callback is not None:
                status_callback(event, **fields)

        angle_limits = _angle_limits(kwargs, "confirmation")
        q_tolerance = kwargs.get(
            "additional_q_tolerance",
            0.25 if angle_limits is not None else kwargs.get(
                "adaptive_qnorm_tolerance",
                kwargs.get("qnorm_tolerance", 0.05),
            ),
        )
        score_tolerance_deg = kwargs.get("additional_score_tolerance_deg", 2.0)
        peak_alpha, peak_half_width = _count_options(kwargs)
        intensity_ratio_check = kwargs.get("intensity_ratio_check", False)
        intensity_ratio_tolerance = kwargs.get("intensity_ratio_tolerance", 0.5)
        axis_half_width = kwargs.get("axis_half_width", 1.0)
        fine_axis_half_width = kwargs.get("fine_axis_half_width", 0.4)
        roi_size = kwargs.get("roi_size")
        fine_roi_size = kwargs.get("fine_roi_size")
        roi_at_frame = self._roi_resolver(angle_limits)
        pixel_tolerance = kwargs.get(
            "additional_pixel_tolerance",
            kwargs.get("confirmation_pixel_tolerance", 8.0),
        )
        image_tolerance = kwargs.get(
            "additional_image_tolerance",
            kwargs.get("confirmation_image_tolerance", 3),
        )

        mask = self.get_detector_mask()
        if mask is None:
            logger.warning(
                "Adding calculated Bragg reflections without a detector mask."
            )
            report(
                "warning",
                message=(
                    "No detector mask is set; additional calculated "
                    "reflections will be refined without mask rejection."
                ),
            )

        intensity_scale = []
        if intensity_ratio_check:
            for refl in list(self.reflectionSel.reflections):
                self._checkpoint()
                try:
                    scale, _peak = self._automaticReflectionIntensityScale(
                        refl,
                        roi_at_frame=roi_at_frame,
                        mask=mask,
                        axis_half_width=axis_half_width,
                        fine_axis_half_width=fine_axis_half_width,
                        roi_size=roi_size,
                        fine_roi_size=fine_roi_size,
                    )
                except CancelledError:
                    raise
                except Exception:
                    logger.debug(
                        "Cannot estimate intensity scale for hkl=%s",
                        refl.hkl,
                        exc_info=True,
                    )
                    continue
                if scale is not None and np.isfinite(scale):
                    intensity_scale.append(float(scale))
            report(
                "additional_intensity_scale",
                message=(
                    f"Built intensity scale list from {len(intensity_scale)} current reference "  # noqa: E501
                    "reflection(s)."
                ),
            )

        added = 0
        rejected = 0
        attempted_hkls = set()
        candidate_options = {}
        if self._cancel_callback is not None:
            candidate_options["check_cancelled"] = self._cancel_callback
        while added < count:
            self._checkpoint()
            candidates = self.reflectionSel.getBraggCandidates(
                recalculate=True, **candidate_options
            )
            if not candidates:
                break
            accepted_this_round = False
            for candidate_refl in candidates:
                self._checkpoint()
                hkl = np.asarray(candidate_refl.hkl, dtype=float)
                key = tuple(np.round(hkl, 8))
                if key in attempted_hkls:
                    continue
                if gamma_allowed is not None and not gamma_allowed(
                    candidate_refl.predicted_gamma
                ):
                    continue
                attempted_hkls.add(key)
                report(
                    "additional_candidate",
                    message=(
                        f"Testing calculated Bragg hkl={hkl} at image={candidate_refl.imageno}, "  # noqa: E501
                        f"xy=({candidate_refl.xy[0]:.2f}, {candidate_refl.xy[1]:.2f})."
                    ),
                )
                maximum = autoBraggSearch.ImageMaximum(
                    int(candidate_refl.imageno),
                    np.asarray(candidate_refl.xy, dtype=float),
                    np.nan,
                )
                try:
                    peak = autoBraggSearch.refine_peak_3d(
                        self.fscan,
                        maximum,
                        roi_at_frame=roi_at_frame,
                        axis_half_width=axis_half_width,
                        peak_half_width=peak_half_width,
                        roi_size=roi_size,
                        fine_axis_half_width=fine_axis_half_width,
                        fine_roi_size=fine_roi_size,
                        mask=mask,
                        background_image=self.background_image,
                        excluded_images=self.excludedImagesDialog.getData(),
                        max_workers=self.numberthreads,
                        check_cancelled=self._cancel_callback,
                    )
                except CancelledError:
                    raise
                except Exception:
                    rejected += 1
                    logger.debug(
                        "Cannot refine calculated Bragg hkl=%s",
                        hkl,
                        exc_info=True,
                    )
                    report(
                        "rejected",
                        message=(
                            f"Rejected calculated hkl={hkl}: 3D peak search failed."
                        ),
                    )
                    continue
                pixel_error = float(
                    np.linalg.norm(peak.xy - np.asarray(candidate_refl.xy, dtype=float))
                )
                image_error = abs(int(peak.imageno) - int(candidate_refl.imageno))
                if angle_limits is None and (
                    pixel_error > pixel_tolerance or image_error > image_tolerance
                ):
                    rejected += 1
                    report(
                        "rejected",
                        message=(
                            f"Rejected calculated hkl={hkl}: refined peak moved "
                            f"{pixel_error:.4g} px and {image_error} image(s) (limits {pixel_tolerance:.4g} px, {image_tolerance})."  # noqa: E501
                        ),
                    )
                    continue

                angles = self._automaticPeakAngles(peak)
                if angle_limits is not None:
                    errors = _peak_angle_errors(
                        angles, candidate_refl.predicted_angles, self.fscan.axisname
                    )
                    if not np.all(errors <= angle_limits):
                        rejected += 1
                        # A different intersection of this HKL can still match.
                        attempted_hkls.discard(key)
                        report(
                            "rejected",
                            message=(
                                f"Rejected calculated hkl={hkl}: "
                                f"{_angle_error_text(errors)} "
                                f"(limits {_angle_error_text(angle_limits)})."
                            ),
                        )
                        continue
                if gamma_allowed is not None and not gamma_allowed(angles[2]):
                    rejected += 1
                    attempted_hkls.discard(key)  # Another solution may still qualify.
                    report(
                        "rejected",
                        message=(
                            f"Rejected calculated hkl={hkl}: refined peak "
                            "is on the excluded side of the sample horizon."
                        ),
                    )
                    continue
                try:
                    mismatch = self.ubcalc.getReflectionMismatch(
                        np.atleast_2d(hkl),
                        np.atleast_2d(angles),
                    )
                except Exception:
                    rejected += 1
                    logger.debug(
                        "Cannot score calculated Bragg hkl=%s",
                        hkl,
                        exc_info=True,
                    )
                    continue
                angular_mismatch_deg = float(
                    np.rad2deg(np.asarray(mismatch["angle_mismatch"])[0])
                )
                q_mismatch = float(np.asarray(mismatch["norm_mismatch"])[0])
                report(
                    "additional_mismatch",
                    message=(
                        f"Calculated hkl={hkl}: angular mismatch={angular_mismatch_deg:.4g} deg, "  # noqa: E501
                        f"Q mismatch={q_mismatch:.4g} Angstrom^-1 (limits {score_tolerance_deg:.4g} deg, "  # noqa: E501
                        f"{q_tolerance:.4g} Angstrom^-1)."
                    ),
                )
                if (
                    angular_mismatch_deg > score_tolerance_deg
                    or q_mismatch > q_tolerance
                ):
                    rejected += 1
                    continue

                scale_message = ""
                if not _significant_peak(peak, peak_alpha, status_callback):
                    rejected += 1
                    attempted_hkls.discard(key)
                    continue
                observed_scale = None
                if intensity_ratio_check:
                    intensity = autoBraggSearch.estimate_rocking_intensity(peak)
                    f2 = self._automaticReflectionIntensity(hkl)
                    if (
                        intensity is None
                        or intensity["intensity"] <= 0.0
                        or f2 <= 0.0
                        or not intensity_scale
                    ):
                        rejected += 1
                        report(
                            "rejected",
                            message=(
                                f"Rejected calculated hkl={hkl}: intensity scale "
                                "could not be tested."
                            ),
                        )
                        continue
                    observed_scale = intensity["intensity"] / f2
                    mean_scale = float(np.mean(intensity_scale))
                    scale_error = abs(observed_scale - mean_scale) / mean_scale
                    report(
                        "additional_intensity_test",
                        message=(
                            f"Calculated hkl={hkl} intensity check: scale={observed_scale:.4g}, "  # noqa: E501
                            f"mean scale={mean_scale:.4g}, relerr={scale_error:.3g} (limit {intensity_ratio_tolerance:.3g})."  # noqa: E501
                        ),
                    )
                    if scale_error > intensity_ratio_tolerance:
                        rejected += 1
                        continue
                    scale_message = f", intensity scale={observed_scale:.4g}, mean scale={mean_scale:.4g}, relerr={scale_error:.3g}"  # noqa: E501

                self._checkpoint()
                self.reflectionSel.addReflection(
                    {"x": peak.xy[0], "y": peak.xy[1]},
                    peak.imageno,
                    hkl,
                )
                if intensity_ratio_check and observed_scale is not None:
                    intensity_scale.append(float(observed_scale))
                self._recalculateAutomaticUFromReflections()
                added += 1
                accepted_this_round = True
                logger.info(
                    "Added calculated Bragg reflection hkl=%s at image %s, "
                    "xy=%s, angular mismatch=%.4g deg, Q mismatch=%.4g "
                    "Angstrom^-1%s.",
                    hkl,
                    peak.imageno,
                    peak.xy,
                    angular_mismatch_deg,
                    q_mismatch,
                    scale_message,
                )
                report(
                    "accepted",
                    message=(
                        f"Added calculated hkl={hkl} at image={peak.imageno}, xy=({peak.xy[0]:.2f}, {peak.xy[1]:.2f})"  # noqa: E501
                        f"{scale_message}. Recalculated U."
                    ),
                )
                break
            if not accepted_this_round:
                break

        report(
            "additional_done",
            message=(
                f"Additional calculated Bragg pass complete: added={added}, "
                f"rejected={rejected}."
            ),
        )
        return added

    def _confirmAutomaticBraggSeed(
        self,
        seed,
        mask=None,
        excluded_images=(),
        max_q=None,
        axis_half_width=1.0,
        fine_axis_half_width=0.4,
        roi_size=None,
        fine_roi_size=None,
        pixel_tolerance=8.0,
        image_tolerance=3,
        max_reflections=12,
        status_callback=None,
        intensity_ratio_tolerance=0.5,
        intensity_ratio_check=False,
        gamma_allowed=None,
        angle_limits=None,
        peak_alpha=autoBraggSearch.DEFAULT_PEAK_ALPHA,
        peak_half_width=None,
    ):
        """Confirm an automatic seed by finding another predicted Bragg peak.

        :param orgui.app.autoBraggSearch.UBSeed seed:
            Candidate seed from the first detected Bragg peak.
        :param numpy.ndarray mask:
            Optional boolean detector mask where ``True`` pixels are invalid.
        :param float max_q:
            Maximum reciprocal-vector norm in Angstrom^-1.
        :returns:
            Confirmation dictionary with ``hkl``, predicted reflection, and
            refined peak, or ``None``.
        :rtype: dict or None

        .. note::
           CLI-capable. Temporarily applies ``seed.U`` only while calculating
           predicted positions and always restores the previous U.
        """
        if max_q is None:
            _lower, upper = self._qRangePerFrame((len(self.fscan),))
            max_q = float(np.max(upper))
        hkls, _intensity, _norms = autoBraggSearch.allowed_bragg_with_intensity(
            self.ubcalc.crystal, max_q
        )
        if seed.peak.evidence is None or seed.peak.evidence.scan_p > peak_alpha:
            return None
        seed_intensity = seed_f2 = None
        if intensity_ratio_check:
            seed_intensity = autoBraggSearch.estimate_rocking_intensity(seed.peak)
            seed_f2 = self._automaticReflectionIntensity(seed.hkl)
        previous_u = np.asarray(self.ubcalc.ubCal.getU()).copy()
        try:
            self.ubcalc.ubCal.setU(seed.U)
            tested = 0
            for hkl in hkls:
                self._checkpoint()
                if np.allclose(hkl, seed.hkl):
                    continue
                try:
                    refldict = self.searchPixelCoordHKL(hkl)
                except Exception:
                    logger.debug(
                        "Cannot predict confirmation reflection %s",
                        hkl,
                        exc_info=True,
                    )
                    continue
                solutions = list(_selectable_solutions(refldict, gamma_allowed))
                if gamma_allowed is not None and not solutions:
                    continue
                for solution in solutions:
                    self._checkpoint()
                    predicted_xy = np.asarray(refldict[f"xy_{solution}"], dtype=float)
                    predicted_imageno = refldict[f"imageno_{solution}"]
                    candidate = autoBraggSearch.ImageMaximum(
                        int(predicted_imageno),
                        predicted_xy,
                        np.nan,
                    )
                    try:
                        peak = autoBraggSearch.refine_peak_3d(
                            self.fscan,
                            candidate,
                            roi_at_frame=self._roi_resolver(angle_limits),
                            axis_half_width=axis_half_width,
                            peak_half_width=peak_half_width,
                            roi_size=roi_size,
                            fine_axis_half_width=fine_axis_half_width,
                            fine_roi_size=fine_roi_size,
                            mask=mask,
                            background_image=self.background_image,
                            excluded_images=excluded_images,
                            max_workers=self.numberthreads,
                            check_cancelled=self._cancel_callback,
                        )
                    except CancelledError:
                        raise
                    except Exception:
                        logger.debug(
                            "Cannot refine confirmation reflection %s",
                            hkl,
                            exc_info=True,
                        )
                        continue
                    pixel_error = np.linalg.norm(peak.xy - predicted_xy)
                    image_error = abs(peak.imageno - int(predicted_imageno))
                    angles = None
                    if gamma_allowed is not None or angle_limits is not None:
                        angles = self._automaticPeakAngles(peak)
                    if gamma_allowed is not None and not gamma_allowed(angles[2]):
                        continue
                    errors = None
                    if angle_limits is not None:
                        errors = _peak_angle_errors(
                            angles, refldict[f"angles_{solution}"], self.fscan.axisname
                        )
                        accepted_position = np.all(errors <= angle_limits)
                    else:
                        accepted_position = (
                            pixel_error <= pixel_tolerance
                            and image_error <= image_tolerance
                        )
                    if accepted_position:
                        if _same_peak(seed.peak, peak):
                            continue
                        if not _significant_peak(peak, peak_alpha, status_callback):
                            continue
                        confirm_intensity = None
                        intensity_ok = True
                        observed_ratio = np.nan
                        predicted_ratio = np.nan
                        ratio_error = np.nan
                        if intensity_ratio_check:
                            confirm_intensity = (
                                autoBraggSearch.estimate_rocking_intensity(peak)
                            )
                            confirm_f2 = self._automaticReflectionIntensity(hkl)
                            if (
                                seed_intensity is not None
                                and confirm_intensity is not None
                                and seed_intensity["intensity"] > 0.0
                                and confirm_intensity["intensity"] > 0.0
                                and seed_f2 > 0.0
                                and confirm_f2 > 0.0
                            ):
                                observed_ratio = (
                                    confirm_intensity["intensity"]
                                    / seed_intensity["intensity"]
                                )
                                predicted_ratio = confirm_f2 / seed_f2
                                ratio_error = (
                                    abs(observed_ratio - predicted_ratio)
                                    / predicted_ratio
                                )
                                intensity_ok = ratio_error <= intensity_ratio_tolerance
                            else:
                                intensity_ok = False
                        if not intensity_ok:
                            logger.debug(
                                "Reject confirmation hkl=%s for seed hkl=%s "
                                "because intensity check failed. observed=%s "
                                "predicted=%s relerr=%s",
                                hkl,
                                seed.hkl,
                                observed_ratio,
                                predicted_ratio,
                                ratio_error,
                            )
                            continue
                        return {
                            "hkl": np.asarray(hkl, dtype=float),
                            "solution": solution,
                            "predicted_xy": predicted_xy,
                            "predicted_imageno": int(predicted_imageno),
                            "pixel_error": pixel_error,
                            "angle_errors_deg": errors,
                            "image_error": image_error,
                            "peak": peak,
                            "seed_intensity": seed_intensity,
                            "confirmation_intensity": confirm_intensity,
                            "observed_intensity_ratio": observed_ratio,
                            "predicted_intensity_ratio": predicted_ratio,
                            "intensity_ratio_error": ratio_error,
                        }
                tested += 1
                if status_callback is not None:
                    status_callback(
                        "confirmation_search",
                        message=(
                            f"Tried {tested} confirmation reflections for seed "
                            f"hkl={seed.hkl}."
                        ),
                    )
                if tested >= max_reflections:
                    break
        finally:
            self.ubcalc.ubCal.setU(previous_u)
        return None


def auto_find_bragg_reference(gui, *, check_cancelled=None, **kwargs):
    """Search the active scan for a Bragg reference and seed the UB matrix."""
    return AutoBraggWorkflow(gui, check_cancelled).autoFindBraggReference(**kwargs)


def auto_add_calculated_bragg_reflections(
    gui, count, *, check_cancelled=None, **kwargs
):
    """Validate and add calculated Bragg reflections from the current UB."""
    workflow = AutoBraggWorkflow(gui, check_cancelled)
    return workflow.autoAddCalculatedBraggReflections(count, **kwargs)
