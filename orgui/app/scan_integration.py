"""Stationary and rocking ROI integration outside the main window.

Geometry uses radians and reciprocal-lattice units; image/ROI coordinates
use pixels. This module assembles existing correction physics without
changing its definitions. Only the collecting thread writes output data.
"""

from __future__ import annotations

import concurrent.futures
import copy
import logging
import traceback
from numbers import Integral
from dataclasses import dataclass, replace
from types import SimpleNamespace

import numpy as np
from silx.gui import qt

from .. import logger_utils
from . import ROIutils, integration_corrections
from .config_data import (
    CURVE_CORRECTIONS_GROUP,
    CurveCorrectionRecord,
    curve_correction_record_to_nxdict,
)
from ..datautils.xrayutils.HKLVlieg import crystalAngles_singleArray
from ..datautils.xrayutils.corrections import detector as detector_corrections
from ..datautils.xrayutils.corrections.roi import roi_difference_variance

logger = logging.getLogger(__name__)
try:
    from . import _roi_sum_accel

    HAS_ACCEL = _roi_sum_accel.HAS_ACCEL_BACKEND
except ImportError:
    _roi_sum_accel = None
    HAS_ACCEL = False


def _bounded_results(worker, indices, workers):
    """Yield indexed results with at most ``workers`` live futures."""
    indices = iter(indices)
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
        pending = {}
        try:
            for _ in range(workers):
                i = next(indices, None)
                if i is None:
                    break
                pending[pool.submit(worker, i)] = i
            while pending:
                done, _ = concurrent.futures.wait(
                    pending, return_when=concurrent.futures.FIRST_COMPLETED
                )
                for future in done:
                    i = pending.pop(future)
                    result = future.result()
                    del future
                    yield i, result
                    del result
                    j = next(indices, None)
                    if j is not None:
                        pending[pool.submit(worker, j)] = j
                done.clear()
        finally:
            for future in pending:
                future.cancel()


@dataclass(frozen=True)
class IntegrationContext:
    """Prepared app inputs and callbacks, with no worker widget access.

    ``scanSelector`` is a value-only adapter, not a Qt widget. ``ubcalc``
    holds calibrated numerical state. Callbacks execute on the collector
    except the captured scan's image reader.
    """

    fscan: object
    scanSelector: object
    ubcalc: object
    database: object
    config_snapshot: object
    activescanname: str
    background_image: object
    numberthreads: int
    owner: object
    integrdataPlot: object
    getMuOm: object
    getArmAngles: object
    getROIloc: object
    get_detector_mask: object
    _repair_config_for_image: object
    _saveIntegrationResult: object
    armFrameGroups: object = None
    validate: object = None
    _frame_policy_cache: dict | None = None
    _interception_required_frames: object = None
    _roi_uncertainty_model: str | None = None

    def intkey(self, coordinates):
        """Return clipped center ROI bounds in pixel (x, y) order."""
        return _intkey(self, coordinates)

    def bkgkeys(self, coordinates):
        """Return clipped background ROI bounds in pixel (x, y) order."""
        return _bkgkeys(self, coordinates)

    def _polarizationArmFactor(self, *args):
        return _polarization_arm_factor(self, *args)


class _Value:
    def __init__(self, value):
        self._value = value

    def value(self):
        """Return the captured numeric value."""
        return self._value

    def isChecked(self):
        """Return the captured switch value."""
        return bool(self._value)


def _rocking_angles_deg(mu, omega):
    """Return the three public rocking motor counters from radian inputs."""
    return {"alpha": np.rad2deg(mu), "theta": np.rad2deg(-omega),
            "omega": np.rad2deg(omega)}


class _CapturedScanAngles:
    """Own the acquisition mu/omega snapshot, in radians, for one job."""

    def __init__(self, mu, omega, *, shared=True):
        self._angles = tuple(np.array(v, copy=True) for v in (mu, omega))
        for angle in self._angles:
            angle.flags.writeable = False
        self._shared = shared

    def __call__(self):
        return self._angles

    def _shared_angles_deg(self, frame_count):
        """Export the captured motor counters in source frame order and degrees."""
        return {
            f"rois/{key}": np.broadcast_to(np.asarray(value, dtype=np.float64),
                                           (frame_count,))
            for key, value in _rocking_angles_deg(*self._angles).items()
        }


@dataclass(frozen=True)
class BatchOptions:
    """Execution limits; sizes do not affect scientific results.

    :param int frames: Maximum source frames buffered at once.
    :param int curves: Maximum complete rocking curves assembled at once.
    :param float memory_mib: Working-array budget in MiB, excluding detector
        images and shared maps in the legacy dense path. Windowed extraction
        budgets the shared plans, frame workers, packed counters and writer.
    :param storage: Windowed output buffer strategy: auto, ram or bounded.
    :param bool shared_angle_vds: Allow immutable acquisition angles in windowed
        output to use same-file HDF5 virtual datasets. The default stores
        independently writable angle arrays. With sharing enabled, treat
        ``rois/alpha``, ``rois/omega`` and ``rois/theta`` as read-only. A write
        to a shared source affects every mapped ROI at that frame. HDF5
        Boolean selections on virtual datasets can fail. Read a bounded slice
        and mask it in NumPy, e.g. ``angles[rows, :][mask]``, or select
        ``shared_angle_vds=False`` for direct h5py mask indexing. When copying
        groups between files, include the snapshot at its original absolute
        HDF5 path. Use ``database.rename_node`` to rename a scan. Pass these options as
        ``batch_options`` to :func:`integrate_rocking_scan` or set
        ``window.rocking_batch_options`` before calling ``rocking_extraction``.
    """

    frames: int | None = None
    curves: int = 32
    memory_mib: float = 256.0
    storage: str = "auto"
    shared_angle_vds: bool = False

    def sizes(self, frame_count, roi_count):
        """Return batch sizes within the working-array budget."""
        limit = 64 if self.frames is None else self.frames
        if (
            not isinstance(limit, Integral)
            or not isinstance(self.curves, Integral)
            or frame_count < 1
            or roi_count < 1
            or limit < 1
            or self.curves < 1
            or not np.isfinite(self.memory_mib)
            or self.memory_mib <= 0
        ):
            raise ValueError("Batch sizes and memory budget must be positive")
        budget = self.memory_mib * 2**20
        # Include in-flight worker results alongside the collector's buffer,
        # and the legacy per-ROI dictionaries alongside their stacked tile.
        frames = min(limit, frame_count, int(budget // (roi_count * 192)))
        curves = min(self.curves, roi_count, int(budget // (frame_count * 1280)))
        if frames < 1 or curves < 1:
            raise ValueError("Memory budget cannot hold one frame and curve")
        return frames, curves

    def extraction_sizes(self, frame_count, roi_count, groups, workers):
        """Budget two frame buffers, worker counters and one write transpose.

        The arrays owned by extraction have a deterministic upper bound:
        ``2 * B * R * G * 4 * 8 + W * R * G * 4 * 8 + B * R * 8``
        bytes. Detector images/backend allocations and shared correction maps
        remain excluded as documented by :class:`BatchOptions`.
        """
        self.sizes(frame_count, roi_count)  # Validate the shared options.
        budget = int(self.memory_mib * 2**20)
        result_bytes = roi_count * groups * 4 * 8
        buffer_bytes = 2 * result_bytes + roi_count * 8
        for active in range(min(max(1, int(workers)), frame_count), 0, -1):
            frames = min(64 if self.frames is None else self.frames, frame_count,
                         (budget - active * result_bytes) // buffer_bytes)
            if frames >= 1 and 2 * frames >= active:
                return frames, active
        raise ValueError("Memory budget cannot hold one worker and frame buffers")


class IntegrationCancelled(Exception):
    """Cooperative cancellation that unwinds before saving partial results."""


class _CapturedScan:
    def __init__(self, source, image):
        self._source = source
        self._image = image

    def __len__(self):
        return len(self._source)

    def __getattr__(self, name):
        return getattr(self._source, name)

    def get_raw_img(self, index):
        """Reuse the setup frame; read other source frames on demand."""
        return self._image if index == 0 else self._source.get_raw_img(index)


class _PlotBudget:
    def __init__(self, plot, maximum=30):
        self._plot = plot
        self._remaining = max(0, maximum - len(plot.getAllCurves()))

    def getAllCurves(self):
        """Read plot count on the collecting thread."""
        return self._plot.getAllCurves()

    def addCurve(self, *args, **kwargs):
        """Keep plot payload bounded across all curve tiles."""
        if self._remaining:
            self._plot.addCurve(*args, **kwargs)
            self._remaining -= 1


def normalize_lines(lines):
    """Validate ordered line definitions with vectors in r.l.u.

    :returns: Independent definitions containing id, H_0 and H_1.
    :raises ValueError: For duplicate identifiers or invalid vectors.
    """
    output = []
    identifiers = set()
    for i, line in enumerate(lines):
        identifier = str(line.get("id", f"line_{i + 1}"))
        if not identifier or identifier in identifiers:
            raise ValueError("Line identifiers must be nonempty and unique")
        h0 = np.asarray(line["H_0"], dtype=float)
        h1 = np.asarray(line["H_1"], dtype=float)
        if (
            h0.shape != (3,)
            or h1.shape != (3,)
            or not np.all(np.isfinite([h0, h1]))
            or not np.any(h1)
        ):
            raise ValueError("Lines require finite 3-vectors and nonzero H_1")
        identifiers.add(identifier)
        output.append({"id": identifier, "H_0": h0.tolist(), "H_1": h1.tolist()})
    return output


def _available_name(database, scan_name, stem):
    name, index = stem, 0
    while f"/{scan_name}/measurement/{name}" in database.nxfile:
        name = f"{stem}_{index}"
        index += 1
    return name


def _slice_reflections(reflections, start, stop):
    result = dict(reflections)
    for key in ("angles", "s_masked", "hkl_masked"):
        if key in result:
            result[key] = np.asarray(result[key])[start:stop]
    return result


def _rectangle_key(rectangle):
    return tuple(slice(int(bounds[0]), int(bounds[1])) for bounds in rectangle)


def _validate_context(context):
    if context.validate is not None:
        context.validate()


def _frames_with_roi_data(counters):
    """Return frames with finite ROI counters and at least one centre pixel.

    Counters are (frame, ROI, [centre sum, pixel count, background sum, count]).
    Zero signal and negative background-subtracted signal remain usable.
    """
    return np.any(
        (counters[..., 1] > 0) & np.all(np.isfinite(counters), axis=-1), axis=1
    )


def _frame_policy_with_progress(context, scan, state, size, **kwargs):
    """Reuse scan-wide shape overlap with collector-side cancellation.

    The cache belongs to one integration job with captured correction settings,
    profiles and scan counters. Acquisition angles [rad] repeat across rocking
    ROI rows; evaluate them once per frame and restore the existing row shapes.
    """
    if not (
        kwargs.get("use_illumination")
        and state.sample_interception.get("enabled", False)
    ):
        return integration_corrections.frame_correction_policy(
            scan, state, size, **kwargs
        )
    alpha = np.asarray(kwargs["alpha"], dtype=np.float64)
    output_shape = None
    if alpha.ndim > 1:
        frame_alpha = alpha.reshape(-1, size)[0]
        if np.array_equal(
            alpha, np.broadcast_to(frame_alpha, alpha.shape), equal_nan=True
        ):
            if state.sample_interception.get("incidence_source", "auto") == "auto":
                output_shape = alpha.shape
            alpha = frame_alpha
    kwargs["alpha"] = alpha
    required = context._interception_required_frames
    if required is None:
        required = kwargs.get("required_frames")
    kwargs["required_frames"] = required
    cache = context._frame_policy_cache
    # Keep only the latest policy, so cache memory is independent of line count.
    key = (size, alpha.shape, alpha.tobytes(), kwargs["use_normalization"],
           None if required is None else np.asarray(required, dtype=bool).tobytes())
    cached = None if cache is None else cache.get(key)
    if cached is not None:
        _validate_context(context)
        return _shape_policy_rows(cached, output_shape)
    total = alpha.size if required is None else np.count_nonzero(required)
    # Captured acquisition angles, including the fixed theta of a mu scan.
    kwargs["omega"] = context.getMuOm()[1]
    progress = logger_utils.create_progress_logger(
        context.owner, total, "Calculating sample interception"
    )

    def update(completed, count):
        """Validate captured state whenever GUI progress processes events."""
        progress.update(completed)
        _validate_context(context)
        if progress.wasCanceled():
            raise IntegrationCancelled()
        return True

    try:
        policy = integration_corrections.frame_correction_policy(
            scan, state, size, progress=update, **kwargs
        )
    finally:
        progress.finish()
    if cache is not None:
        cache.clear()
        cache[key] = policy
    return _shape_policy_rows(policy, output_shape)


def _shape_policy_rows(policy, shape):
    """Restore repeated rocking rows without repeating overlap quadrature."""
    if shape is None:
        return policy
    provenance = dict(policy.interception_provenance)
    for name in ("sample_incidence_rad", "interception_valid", "interception_error_H",
                 "interception_required"):
        if name in provenance:
            provenance[name] = np.broadcast_to(provenance[name], shape)
    return replace(
        policy,
        illumination_divisor=np.broadcast_to(policy.illumination_divisor, shape),
        intercepted_fraction=np.broadcast_to(policy.intercepted_fraction, shape),
        interception_provenance=provenance,
    )


def _resolve_mask(context):
    """Resolve a missing requested mask once before any image workers start."""
    options = context.scanSelector.get_integration_options()
    if not options["mask"]:
        return context
    shape = context.ubcalc.detectorCal.detector.shape
    if context.get_detector_mask(shape) is not None:
        return context
    # GUI-only: preserve the existing interactive missing-mask choice.
    if logger_utils.get_logging_context() == "gui":
        answer = qt.QMessageBox.question(
            context.owner,
            "No mask available",
            "No mask was selected with the masking tool.\n"
            "Do you want to continue without mask?",
        )
        if answer != qt.QMessageBox.Yes:
            raise IntegrationCancelled("No mask selected")
    logger.warning("No mask was selected; continuing without a mask")
    options["mask"] = False
    selector = copy.copy(context.scanSelector)
    selector.useMaskBox = _Value(False)
    selector.get_integration_options = lambda: copy.deepcopy(options)
    snapshot = copy.copy(context.config_snapshot)
    snapshot.corrections = replace(snapshot.corrections, use_mask=False)
    return replace(context, scanSelector=selector, config_snapshot=snapshot)


def _preflight_corrections(context):
    """Check enabled correction inputs before extraction or database writes.

    Reuse the numerical normalization policy, including frame-array shapes.
    Footprint geometry uses acquisition angles [rad] and sample lengths [m].
    Shape overlap still waits for the extracted ROI-valid frame mask; only its
    profiles, geometry and angle sources are validated here, without quadrature.
    """
    try:
        size = len(context.fscan)
        if not size:
            return None
        options = context.scanSelector.get_integration_options()
        state = context.config_snapshot.corrections
        integration_corrections.frame_correction_policy(
            context.fscan, state, size,
            use_normalization=options["normalization"], use_illumination=False,
        )
        if options["footprint"]:
            from .sample_interception_config import (
                resolve_shape_inputs, validate_beam_profile,
            )

            dialog = context.scanSelector.correctionsDialog.footprintOptions_shared()
            profile, length = dialog.beamProfile(), dialog.sampleLength()
            validate_beam_profile(profile)
            alpha, omega = context.getMuOm()
            alpha = np.broadcast_to(np.asarray(alpha, dtype=np.float64), (size,))
            settings = state.sample_interception
            if settings.get("enabled", False):
                resolve_shape_inputs(
                    context.fscan, settings, alpha, count=size, omega=omega,
                    base_path=getattr(state, "_profile_root", None),
                )
            else:
                integration_corrections.frame_correction_policy(
                    context.fscan, state, size,
                    use_normalization=options["normalization"],
                    use_illumination=True, alpha=alpha,
                    beam_profile=profile, sample_length=length,
                )
    except Exception as exc:
        message = f"Correction preflight failed: {exc}"
        logger.warning(message, exc_info=True)
        return {
            "status": "error", "message": message,
            "traceback": traceback.format_exc(), "paths": [],
        }
    return None


def integrate_stationary_scan(context, *, lines=None, geometry_provider=None):
    """Integrate multiple stationary lines, retaining counters in memory.

    :param lines: Ordered id/H_0/H_1 definitions in r.l.u.; absent definitions
        retain the current single-line or fixed-pixel workflow.
    :param geometry_provider: Callback returning the two (frame, 9)
        trajectories for one line, including pixel coordinates and validity.
    :returns: Existing status dictionary, including partial saved-line status
        on cancellation or errors.
    """
    error = _preflight_corrections(context)
    if error is not None:
        return error
    try:
        return _integrate_stationary_job(
            replace(_resolve_mask(context), _frame_policy_cache={},
                    _interception_required_frames=None),
            lines, geometry_provider,
        )
    except IntegrationCancelled:
        return {"status": "cancelled", "message": "No mask selected"}
    except Exception:
        details = traceback.format_exc()
        logger.warning("Stationary integration aborted:\n%s", details)
        return {
            "status": "error",
            "message": "Stationary integration aborted",
            "traceback": details,
        }


def _stationary_rectangles(context, trajectories):
    """Prepare moving ROI bounds in frame, region, intersection, axis, limit order."""
    from .rocking_geometry import prepare_rocking_rectangles

    selector = context.scanSelector
    detector = context.ubcalc.detectorCal
    shape = detector.detector.shape
    xy = np.stack([trajectory[:, 6:8] for trajectory in trajectories], axis=1)
    valid = np.stack([t[:, -1] for t in trajectories], axis=1).astype(bool)
    frames, slots = valid.shape
    center_method = getattr(context.intkey, "__func__", None)
    bkg_method = getattr(context.bkgkeys, "__func__", None)
    if center_method is not IntegrationContext.intkey or (
        bkg_method is not IntegrationContext.bkgkeys
    ):
        # Custom contexts may use other region definitions than the GUI.
        bounds = np.zeros((frames, 5, slots, 2, 2), dtype=np.int64)
        centers = np.empty((frames, slots, 2, 2), dtype=np.int64)
        for frame, slot in np.ndindex(frames, slots):
            point = xy[frame, slot]
            center = context.intkey(point)
            centers[frame, slot] = [(s.start, s.stop) for s in center]
            if valid[frame, slot]:
                for i, region in enumerate((center, *context.bkgkeys(point))):
                    bounds[frame, i, slot] = [(s.start, s.stop) for s in region]
        return bounds, centers
    xy = np.clip(xy.reshape(-1, 2), 0, shape[::-1])
    # A missing Ewald intersection may be NaN. Its integration region is
    # empty, and finite clipped bounds retain the legacy metadata for +/-inf.
    xy[~valid.ravel() & ~np.all(np.isfinite(xy), axis=1)] = 0
    sizes = np.array([selector.hsize.value(), selector.vsize.value()], dtype=int)
    strips = [
        getattr(selector, key).value() for key in ("left", "right", "top", "bottom")
    ]
    options = selector.roioptions.get_parameters()
    exact = None
    if (selector.scanstab.currentIndex() != 1
            and (options["project_sample_size"] or options["detector_inclination"])):
        exact = ROIutils.calc_corrections(
            xy, detector, sizes, options if options["project_sample_size"] else None,
            options["detector_inclination"], options["factor"],
        )
    bounds = prepare_rocking_rectangles(
        xy, np.zeros(len(xy), dtype=np.intp), shape, sizes, strips, size_exact=exact,
    )
    bounds = bounds.reshape(5, frames, slots, 2, 2).swapaxes(0, 1)
    # Stored ROI dimensions include clipped invalid positions.
    centers = bounds[:, 0].copy()
    np.copyto(bounds, 0, where=~valid[:, None, :, None, None])
    return bounds, centers


def _integrate_stationary_job(context, lines, geometry_provider):
    lines = normalize_lines(lines or [])
    if not lines or context.scanSelector.scanstab.currentIndex() == 1:
        return _integrate_stationary_line(context)
    frame_count = len(context.fscan)
    if not frame_count:
        return {"status": "error", "message": "No source frames"}
    trajectories = []
    for line in lines:
        pair = geometry_provider(line)
        trajectories.append(
            tuple(
                np.broadcast_to(array, (frame_count, array.shape[-1])) for array in pair
            )
        )
    slots = 2 * len(lines)
    rectangles, centers = _stationary_rectangles(
        context, [trajectory for pair in trajectories for trajectory in pair],
    )
    first = rectangles[0]
    regions = {
        name: [_rectangle_key(rectangle) for rectangle in first[i]]
        for i, name in enumerate(("center", "left", "right", "top", "bottom"))
    }
    prepared = _prepare_rocking_worker(
        context,
        np.zeros((slots, 2)),
        regions,
        frame_rois=rectangles,
    )
    if isinstance(prepared, dict):
        return prepared
    worker = prepared[0]
    context = replace(context, _roi_uncertainty_model=getattr(
        worker, "roi_uncertainty_model", None))
    probe = worker(0)
    arrays = [np.zeros((frame_count, slots, 4), dtype=float) for _ in probe]
    for array, counters in zip(arrays, probe):
        array[0] = counters
    del probe
    workers = (
        context.numberthreads
        if getattr(context.fscan, "supports_concurrent_read", True)
        else 1
    )
    progress = logger_utils.create_progress_logger(
        context.owner, frame_count, "Integrating stationary lines"
    )
    results = _bounded_results(worker, range(1, frame_count), max(1, workers))
    processed = 1
    try:
        for frame, counters in results:
            for array, values in zip(arrays, counters):
                array[frame] = values
            processed += 1
            progress.update(processed)
            _validate_context(context)
            if progress.wasCanceled():
                return {
                    "status": "cancelled",
                    "message": "Cancelled during integration",
                }
    finally:
        results.close()
        progress.finish()
    context = replace(
        context, _interception_required_frames=_frames_with_roi_data(arrays[0])
    )
    completed = []
    for index, line in enumerate(lines):
        _validate_context(context)

        def save(data, description, line=line):
            """Attach the stable line ID before saving its ordinary results."""
            for key, value in data[context.activescanname]["measurement"].items():
                if not key.startswith("@"):
                    value["@orgui_line_id"] = line["id"]
            return context._saveIntegrationResult(data, description)

        result = _integrate_stationary_line(
            replace(context, _saveIntegrationResult=save),
            counters=tuple(
                array[:, 2 * index : 2 * index + 2] for array in arrays[:-1]
            ),
            geometry=trajectories[index],
            line=line,
            polarization_counters=arrays[-1][:, 2 * index : 2 * index + 2],
            center_bounds=centers[:, 2 * index : 2 * index + 2],
            frame_shape=getattr(
                worker, "frame_shape", context.ubcalc.detectorCal.detector.shape
            ),
        )
        if result["status"] != "success":
            result["completed_lines"] = completed
            return result
        completed.append(line["id"])
    return {"status": "success", "completed_lines": completed}


def _rocking_frame_batches(
    context, worker, probe, count, rois, frames, workers, progress,
):
    """Yield frame blocks while one persistent pool fills the next block.

    Each worker owns one frame slice. Futures retain no counter arrays;
    completed counters are copied directly into one of two reusable buffers.
    HDF5 and GUI/progress calls remain exclusively on the collector.
    """
    groups = len(probe)
    buffers = [np.empty((groups, frames, rois, 4)) for _ in range(2)]
    for target, values in zip(buffers[0], probe):
        target[0] = values
    del probe, target, values
    processed = 1
    progress.update(processed)

    def fill(buffer, start, i):
        """Fill the frame slice exclusively owned by this worker."""
        result = worker(i)
        for target, values in zip(buffer, result):
            target[i - start] = values

    def check_cancelled():
        """Check captured state and cancellation on the collector."""
        _validate_context(context)
        if progress.wasCanceled():
            raise IntegrationCancelled()

    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
        pending = [None, None]

        def submit(slot, start):
            """Queue only the frames belonging to one reusable buffer."""
            stop = min(start + frames, count)
            pending[slot] = {
                pool.submit(fill, buffers[slot], start, i)
                for i in range(max(1, start), stop)
            }

        try:
            submit(0, 0)
            if frames < count:
                submit(1, frames)
            for batch, start in enumerate(range(0, count, frames)):
                slot = batch % 2
                while pending[slot]:
                    done, pending[slot] = concurrent.futures.wait(
                        pending[slot], timeout=0.1,
                        return_when=concurrent.futures.FIRST_COMPLETED,
                    )
                    for future in done:
                        future.result()
                    processed += len(done)
                    progress.update(processed)
                    check_cancelled()
                check_cancelled()
                yield start, buffers[slot][:, :min(frames, count - start)]
                # The collector has finished writing this buffer. Refill it
                # while the other buffer is being collected and written.
                next_start = start + 2 * frames
                if next_start < count:
                    submit(slot, next_start)
        finally:
            for futures in pending:
                for future in futures or ():
                    future.cancel()


def _rocking_result_names(context, lines):
    reserved = set()
    lines = [dict(entry) for entry in lines]
    for entry in lines:
        stem = _available_name(context.database, context.activescanname,
                               entry["name"])
        result_name = stem
        suffix = 1
        while (result_name in reserved or
               f"/{context.activescanname}/measurement/{result_name}"
               in context.database.nxfile):
            result_name = f"{stem}_{suffix}"
            suffix += 1
        entry["result_name"] = result_name
        reserved.add(result_name)
    return lines


def _rocking_scan_metadata(context):
    return {
        context.activescanname: {
            "@NX_class": "NXentry",
            "@orgui_meta": "scan",
            "title": str(getattr(context.fscan, "title", "Rocking scan")),
            "instrument": {
                "@NX_class": "NXinstrument",
                "positioners": {
                    "@NX_class": "NXcollection",
                    context.fscan.axisname: context.fscan.axis,
                },
            },
            "auxillary": {
                "@NX_class": "NXcollection",
                **{
                    key: getattr(context.fscan, key)
                    for key in context.fscan.auxillary_counters
                    if getattr(context.fscan, key, None) is not None
                },
            },
            "configuration": context.config_snapshot.to_nxdict(
                role="scan", source="scan_import"
            ),
            "measurement": {"@NX_class": "NXentry"},
        }
    }


def integrate_rocking_scan(
    context,
    xylist=None,
    rois=None,
    refldict=None,
    name=None,
    *,
    geometry=None,
    geometry_provider=None,
    lines=None,
    batch_options=None,
    peak_window_half_width_deg=None,
    peak_centers_deg=None,
):
    """Extract all prepared rocking ROIs once and save bounded curve tiles.

    :param context: Captured :class:`IntegrationContext`.
    :param xylist: Pixel centers for the compatible single-line entry point.
    :param rois: Center/background slice lists, in pixel (x, y) order.
    :param geometry: Optional caller-supplied (ROI, frame, 6) geometry with
        hkl in r.l.u., delta/gamma in radians and scan axis in its stored units.
    :param geometry_provider: Callback taking a bounded array of pixel centers.
    :param lines: Prepared per-line dictionaries; vectors are optional for
        Bragg/fixed-pixel workflows. Each contains xy, rois, reflections, name.
    :param batch_options: Optional :class:`BatchOptions` execution limits.
    :param peak_window_half_width_deg: Optional inclusive angular half-width in degrees.
    :param peak_centers_deg: Explicit predicted motor angles for fixed-pixel ROIs.
    :returns: Existing status dictionary plus published result paths.
    """
    from .database import _RockingFrameWriter

    error = _preflight_corrections(context)
    if error is not None:
        return error
    if lines is None:
        lines = [
            {
                "xy": xylist,
                "rois": rois,
                "reflections": refldict,
                "name": name,
                "geometry": geometry,
            }
        ]
        for key in ("point_indices", "effective_delta_s"):
            if refldict is not None and key in refldict:
                lines[0][key] = refldict[key]
    if peak_window_half_width_deg is not None:
        from .rocking_extraction import integrate_windowed_rocking
        return integrate_windowed_rocking(
            context, lines, peak_window_half_width_deg, peak_centers_deg,
            batch_options or BatchOptions(), geometry_provider,
        )
    skipped = [
        entry.get("id", entry["name"]) for entry in lines if not len(entry["xy"])
    ]
    for identifier in skipped:
        logger.warning("Skipping line %s: no detector-valid ROIs", identifier)
    lines = [entry for entry in lines if len(entry["xy"])]
    if not lines:
        return {"status": "error", "message": "No detector-valid rocking ROIs"}
    xy = np.concatenate([entry["xy"] for entry in lines])
    regions = {
        key: [region for entry in lines for region in entry["rois"][key]]
        for key in ("center", "left", "right", "top", "bottom")
    }
    count = len(context.fscan)
    if count < 1:
        return {"status": "error", "message": "No source frames"}
    options = batch_options or BatchOptions()
    batch_frames, batch_curves = options.sizes(count, len(xy))
    workers = (
        context.numberthreads
        if getattr(context.fscan, "supports_concurrent_read", True)
        else 1
    )
    progress = logger_utils.create_progress_logger(
        context.owner, count + len(xy), "Extracting rocking scan batches"
    )
    writer = None
    state = "failed"
    try:
        context = replace(_resolve_mask(context), _frame_policy_cache={},
                          _interception_required_frames=None)
        prepared = _prepare_rocking_worker(context, xy, regions)
        if isinstance(prepared, dict):
            return prepared
        worker, polarization, background_polarization = prepared
        context = replace(context, _roi_uncertainty_model=getattr(
            worker, "roi_uncertainty_model", None))
        probe = worker(0)
        groups = len(probe)
        batch_frames, workers = options.extraction_sizes(
            count, len(xy), groups, workers
        )
        lines = _rocking_result_names(context, lines)
        writer = _RockingFrameWriter(
            context.database,
            count,
            lines,
            frame_batch=batch_frames,
            curve_batch=batch_curves,
            background=groups >= 3,
            moments=groups == 4,
        )
        writer.group.attrs["frame_batch"] = batch_frames
        writer.group.attrs["curve_batch"] = batch_curves
        writer.group.attrs["memory_mib"] = options.memory_mib
        writer.group.attrs["workers"] = max(1, workers)
        logger.info(
            "Rocking batches: %d frames, %d curves, %d ROIs, %d workers",
            batch_frames,
            batch_curves,
            len(xy),
            workers,
        )
        required_frames = np.zeros(count, dtype=bool)
        batches = _rocking_frame_batches(
            context, worker, probe, count, len(xy), batch_frames, workers, progress
        )
        del probe
        try:
            for start, buffer in batches:
                stop = start + buffer.shape[1]
                required_frames[start:stop] = _frames_with_roi_data(buffer[0])
                writer.write_frames(start, buffer)
        finally:
            batches.close()
        del buffer
        del worker, prepared
        context = replace(context, _interception_required_frames=required_frames)
        writer.group.attrs["state"] = "assembling"
        # Preserve the reader's two-parent scan lookup and scan metadata.
        scan_metadata = _rocking_scan_metadata(context)
        offset = 0
        for entry in lines:
            size = len(entry["xy"])
            result_name = entry["result_name"]
            for start in range(0, size, batch_curves):
                stop = min(start + batch_curves, size)
                if progress.wasCanceled():
                    raise IntegrationCancelled()
                tile_xy = np.asarray(entry["xy"])[start:stop]
                supplied = entry.get("geometry")
                tile_geometry = (
                    np.asarray(supplied[start:stop])
                    if supplied is not None
                    else geometry_provider(tile_xy)
                )
                tile_rois = {
                    key: value[start:stop]
                    for key, value in entry["rois"].items()
                    if key in regions
                }
                counters = writer.read_line_curves(result_name, start, stop)
                selected = np.flatnonzero(np.any(counters[1] > 0, axis=0))
                if not selected.size:
                    progress.update(count + offset + stop)
                    continue
                reflections = _slice_reflections(entry["reflections"], start, stop)
                selection = slice(None) if len(selected) == stop - start else selected
                for key in ("angles", "s_masked", "hkl_masked"):
                    if key in reflections:
                        reflections[key] = reflections[key][selected]
                tile_rois = {
                    key: [value[i] for i in selected]
                    for key, value in tile_rois.items()
                }
                tile = _assemble_rocking_tile(
                    context,
                    tile_xy[selected],
                    tile_rois,
                    tile_geometry[selection],
                    reflections,
                    result_name,
                    [values[:, selection] for values in counters],
                    polarization[offset + start : offset + stop][selected],
                    background_polarization[offset + start : offset + stop][selected],
                    row_offset=start,
                )
                if "status" in tile:
                    return tile
                original = np.asarray(entry.get("point_indices", np.arange(size)))
                tile["rois"]["point_index"] = original[start:stop][selected]
                if "effective_delta_s" in entry:
                    tile["@orgui_effective_delta_s"] = entry["effective_delta_s"]
                if "intersection" in entry:
                    tile["@orgui_intersection"] = entry["intersection"]
                writer.append_tile(result_name, tile, source_rows=start + selected)
                progress.update(count + offset + stop)
                _validate_context(context)
                del tile, tile_geometry, counters
            _validate_context(context)
            if progress.wasCanceled():
                raise IntegrationCancelled()
            published = writer.publish(
                context.activescanname, result_name, line_id=entry.get("id"),
                scan_metadata=scan_metadata,
            )
            if published is None:
                identifier = entry.get("id", entry["name"])
                skipped.append(identifier)
                logger.warning("Skipping line %s: all ROIs are masked out", identifier)
            offset += size
        state = "complete"
        if not writer.published:
            return {
                "status": "error",
                "message": "All rocking ROIs are masked out",
                "paths": [],
                "skipped_lines": skipped,
            }
        return {
            "status": "success",
            "paths": list(writer.published),
            "skipped_lines": skipped,
        }
    except IntegrationCancelled:
        state = "cancelled"
        return {
            "status": "cancelled",
            "message": "Cancelled during rocking integration",
            "paths": [] if writer is None else list(writer.published),
        }
    except Exception:
        message = traceback.format_exc()
        logger.warning("Rocking integration aborted:\n%s", message)
        return {
            "status": "error",
            "message": "Rocking integration aborted",
            "traceback": message,
            "paths": [] if writer is None else list(writer.published),
        }
    finally:
        try:
            if writer is not None:
                try:
                    writer.close(state)
                except Exception:
                    logger.warning(
                        "Cannot clean integration staging data", exc_info=True
                    )
        finally:
            progress.finish()


def prepared_selector(options, mode, h0, h1, xy, footprint):
    """Build a value-only adapter for existing integration calculations.

    :param options: Captured integration options, including pixel ROI sizes.
    :param int mode: Existing stationary/fixed/rocking tab identifier.
    :param h0: Reciprocal-space origin in r.l.u.
    :param h1: Reciprocal-space direction in r.l.u.
    :param xy: Fixed ROI coordinates in detector pixels.
    """
    options = copy.deepcopy(options)
    selector = SimpleNamespace(
        get_integration_options=lambda: copy.deepcopy(options),
        roioptions=SimpleNamespace(get_parameters=lambda: options["advanced"]),
        scanstab=SimpleNamespace(currentIndex=lambda: mode),
        H_0=[_Value(v) for v in h0],
        H_1=[_Value(v) for v in h1],
        xy_static=[_Value(v) for v in xy],
        correctionsDialog=SimpleNamespace(footprintOptions_shared=lambda: footprint),
    )
    for name, value in options["region"].items():
        setattr(selector, name, _Value(value))
    for attr, key in (
        ("useMaskBox", "mask"),
        ("useSolidAngleBox", "solid_angle"),
        ("usePolarizationBox", "polarization"),
    ):
        setattr(selector, attr, _Value(options[key]))
    return selector


def _rocking_arm_snapshot(gamma_arm, delta_arm, curve_shape):
    """Build the unit-tagged per-frame arm fields saved with rocking ROIs."""
    curve_shape = tuple(curve_shape)
    if len(curve_shape) != 2:
        raise ValueError("rocking arm snapshot shape must be (curves, frames)")
    frame_count = curve_shape[1]
    gamma_arm = np.broadcast_to(np.asarray(gamma_arm, dtype=np.float64), (frame_count,))
    delta_arm = np.broadcast_to(np.asarray(delta_arm, dtype=np.float64), (frame_count,))
    return {
        # scan_arm_angles already converted these to true primary-beam
        # scattering angles. Radian storage feeds the geometry API directly.
        "@detector_arm_unit": "rad",
        "@detector_arm_angle_frame": "prim",
        "gamma_arm": np.broadcast_to(gamma_arm, curve_shape).copy(),
        "delta_arm": np.broadcast_to(delta_arm, curve_shape).copy(),
    }


def _polarization_mode(context):
    if not hasattr(context, "scanSelector"):
        return "pixel"
    mode = context.scanSelector.get_integration_options().get(
        "polarization_mode", "pixel"
    )
    if mode not in ("pixel", "center"):
        raise ValueError(f"Unknown polarization mode: {mode!r}")
    return mode


def _prepare_polarization_counter(correction, mask, repair=None,
                                  row_gaps=None, col_gaps=None):
    """Capture fixed correction validity once, then sum only ROI slices.

    The historical polarization pass repaired an all-ones image for every
    frame. Its acceptance therefore depends only on mask/repair geometry,
    not measured counts. Compute that same acceptance once per job. Repaired
    pixels contribute to the center only; background pixels remain masked.
    """
    valid = ~mask
    center_valid = valid
    if correction is not None and repair is not None:
        repaired = np.zeros(mask.shape, dtype=bool)
        _roi_sum_accel.repair_masked_pixels_inplace(
            np.ones(mask.shape, dtype=np.float64), mask, row_gaps, col_gaps,
            repaired, repair.max_component_pixels, repair.max_span,
            repair.radius, repair.min_valid_neighbors,
        )
        center_valid = valid | repaired
    if correction is not None:
        finite = np.isfinite(correction)
        valid = valid & finite
        center_valid = center_valid & finite

    def region_sum(region, available):
        """Sum a correction over the accepted pixels of one ROI."""
        selection = region[::-1]
        accepted = available[selection]
        pixels = np.count_nonzero(accepted)
        summed = (pixels if correction is None
                  else np.sum(correction[selection][accepted]))
        return summed, pixels

    def count(center, backgrounds):
        """Return center and background correction sums and pixel counts."""
        result = np.zeros(4, dtype=np.float64)
        result[:2] = region_sum(center, center_valid)
        for region in backgrounds:
            result[2:] += region_sum(region, valid)
        return result

    return count


def _correction_region_counters(correction, mask, center, backgrounds):
    """Sum one correction array over the exact valid ROI pixels.

    ``center`` and every entry of ``backgrounds`` use orGUI's ``(x, y)``
    slice order. The returned four counters match the accelerated ROI-sum
    contract: center sum/count and combined-background sum/count.
    """
    correction = np.asarray(correction, dtype=np.float64)
    valid = ~np.asarray(mask, dtype=bool)

    def region_values(region):
        """Return correction sum and valid pixel count for one rectangle."""
        values = correction[region[::-1]]
        region_valid = valid[region[::-1]] & np.isfinite(values)
        return float(np.sum(values[region_valid])), float(np.sum(region_valid))

    center_sum, center_pixels = region_values(center)
    background_sum = 0.0
    background_pixels = 0.0
    for region in backgrounds:
        summed, pixels = region_values(region)
        background_sum += summed
        background_pixels += pixels
    return np.array(
        [center_sum, center_pixels, background_sum, background_pixels],
        dtype=np.float64,
    )


def _warn_masked_peak_scaling(valid_pixels, nominal_pixels, context):
    """Warn once that nominal-area scaling cannot reconstruct masked peaks."""
    valid_pixels = np.asarray(valid_pixels, dtype=np.float64)
    nominal_pixels = np.asarray(nominal_pixels, dtype=np.float64)
    incomplete = (nominal_pixels > 0) & (valid_pixels < nominal_pixels)
    if np.any(incomplete):
        logger.warning(
            "%s contains masked or missing center-ROI pixels. Scaling by "
            "nominal ROI area divided by valid-pixel count preserves a flat "
            "density, but it is not a physical recovery of peak intensity "
            "hidden by detector gaps or masks.",
            context,
        )


def _curve_profile_provenance(state):
    """Flat, self-contained beam-profile provenance for a curve record."""
    result = {
        "analytical": state.beam_shape_analytical,
        "shape": state.beam_shape_name,
        "shape_values": np.asarray(state.beam_shape_values, dtype=np.float64)
        if state.beam_shape_values
        else None,
        "profile_file": state.beam_profile_file,
        "profile_content": state.beam_profile_content,
        "profile_unit": state.beam_profile_unit,
        "profile_center": state.beam_profile_center,
        "profile_offset_um": state.beam_profile_offset_um,
        "profile_positions_m": np.asarray(
            state.beam_profile_positions_m, dtype=np.float64
        )
        if state.beam_profile_positions_m
        else None,
        "profile_density_per_m": np.asarray(
            state.beam_profile_density_per_m, dtype=np.float64
        )
        if state.beam_profile_density_per_m
        else None,
    }
    return {name: value for name, value in result.items() if value is not None}


def _intkey(self, coords):
    """Create a center ROI key from detector pixel coordinates.

    The returned key represents the clipped horizontal and vertical bounds
    of the center ROI around ``coords``.

    ROI sizes are read from the current ``hsize`` and ``vsize`` controls.
    In non-fixed scan modes, advanced ROI options may replace those nominal
    sizes with detector-inclination or projected-sample-size corrected
    bounds before clipping to the detector.

    :param numpy.ndarray coords:
        ROI center coordinates ``(x, y)`` in detector pixels.
    :returns:
        ROI key ``(x_bounds, y_bounds)`` clipped to the detector extent.
    :rtype: tuple[slice, slice]

    .. note::
       CLI-capable. ROI dimensions are read from GUI controls.
    """

    vsize = int(self.scanSelector.vsize.value())
    hsize = int(self.scanSelector.hsize.value())

    detvsize, dethsize = self.ubcalc.detectorCal.detector.shape

    coord_restr = np.clip(np.asarray(coords), [0, 0], [dethsize, detvsize])

    roioptions = self.scanSelector.roioptions.get_parameters()
    current_mode = self.scanSelector.scanstab.currentIndex()
    if (
        roioptions["detector_inclination"] or roioptions["project_sample_size"]
    ) and current_mode != 1:
        if roioptions["project_sample_size"]:
            size_exact = ROIutils.calc_corrections(
                coord_restr,
                self.ubcalc.detectorCal,
                np.array([hsize, vsize]),
                roioptions,
                roioptions["detector_inclination"],
                roioptions["factor"],
            )
        else:
            size_exact = ROIutils.calc_corrections(
                coord_restr,
                self.ubcalc.detectorCal,
                np.array([hsize, vsize]),
                None,
                roioptions["detector_inclination"],
                roioptions["factor"],
            )
        hsize = size_exact[0][0]
        vsize = size_exact[0][1]

    vhalfsize = vsize // 2
    hhalfsize = hsize // 2
    fromcoords = np.round(np.asarray(coord_restr) - np.array([hhalfsize, vhalfsize]))
    tocoords = np.round(np.asarray(coord_restr) + np.array([hhalfsize, vhalfsize]))

    if hsize % 2:
        if coord_restr[0] % 1 < 0.5:
            tocoords[0] += 1
        else:
            fromcoords[0] -= 1
    if vsize % 2:
        if coord_restr[1] % 1 < 0.5:
            tocoords[1] += 1
        else:
            fromcoords[1] -= 1

    fromcoords = np.clip(np.asarray(fromcoords), [0, 0], [dethsize, detvsize])
    tocoords = np.clip(np.asarray(tocoords), [0, 0], [dethsize, detvsize])

    loc = tuple(
        slice(int(fromcoord), int(tocoord))
        for fromcoord, tocoord in zip(fromcoords, tocoords)
    )

    # from IPython import embed; embed()

    return loc


def _bkgkeys(self, coords):
    """Create background ROI keys around a center ROI.

    Background keys are derived from the center ROI key returned by
    :meth:`intkey`. The left and right background ROIs extend horizontally
    beside the center ROI and keep the same vertical bounds. The top and
    bottom background ROIs extend vertically above and below the center ROI
    and keep the same horizontal bounds.

    Background widths and heights are read from the current ``left``,
    ``right``, ``top``, and ``bottom`` controls. All bounds are clipped to
    the detector extent.

    :param numpy.ndarray coords:
        Center ROI coordinates ``(x, y)`` in detector pixels.
    :returns:
        Left, right, top, and bottom background ROI keys.
    :rtype: tuple[tuple[slice, slice], tuple[slice, slice], tuple[slice, slice], tuple[slice, slice]]

    .. note::
       CLI-capable. Background sizes are read from GUI controls.
    """  # noqa: E501

    left = int(self.scanSelector.left.value())
    right = int(self.scanSelector.right.value())
    top = int(self.scanSelector.top.value())
    bottom = int(self.scanSelector.bottom.value())

    detvsize, dethsize = self.ubcalc.detectorCal.detector.shape

    croi = self.intkey(coords)
    croi[0]
    croi[1]

    leftkey = (
        slice(int(np.clip(croi[0].start - left, 0, dethsize)), croi[0].start),
        croi[1],
    )
    rightkey = (
        slice(croi[0].stop, int(np.clip(croi[0].stop + right, 0, dethsize))),
        croi[1],
    )

    topkey = (
        croi[0],
        slice(int(np.clip(croi[1].start - top, 0, detvsize)), croi[1].start),
    )
    bottomkey = (
        croi[0],
        slice(croi[1].stop, int(np.clip(croi[1].stop + bottom, 0, detvsize))),
    )
    return leftkey, rightkey, topkey, bottomkey


def _polarization_arm_factor(self, dc, row, column, row_size, column_size, alpha,
                             *, arm_angles=None):
    """Per-frame factor moving the polarization onto the real arm position.

    The per-pixel polarization array is built once, from the calibrated
    geometry. That is correct for a detector whose arm does not move, but
    on a scan that drives the arm the same pixel looks in a different
    direction on every frame and the correction comes out far too small --
    10 % at a scattering angle of 18 degrees, 33 % at 30. This returns
    what the already-corrected intensity has to be multiplied by; see
    ``doc/design/ctr_structure_factor_scale.md`` finding F5.

    The factor is exactly ``1.0`` wherever the arm sits at its calibrated
    reference, because both evaluations then use the same geometry, so a
    fixed-arm scan is untouched without needing to be special-cased. A
    constant arm is evaluated once and broadcast, which keeps the cost off
    the common path.

    A rocking or reflectivity scan tracks one region across many frames
    with the arm (and, for a mu scan, alpha itself) different on every
    one -- so nothing is constant, only the region is. That is the case
    :func:`~.corrections.detector.polarization_arm_correction_frames`
    batches into one call instead of one per frame; evaluating the
    per-frame geometry separately for every frame of a mu scan with
    thousands of s points used to make the reduction take minutes. Only
    when the region also changes frame to frame is the midpoint grid paired
    separately with each frame, in bounded NumPy batches.

    The arm position comes from :meth:`getArmAngles`, so this shares its
    convention with every other arm consumer in the application: a scan
    that knows nothing about an arm reports zero, which is the calibrated
    reference for the default calibration and therefore leaves the
    correction at one.

    In ROI-center mode the extraction maps contain no polarization. Return
    the full inverse polarization at the center instead of an arm ratio.

    :param dc: The calibrated
        :class:`~orgui.datautils.xrayutils.DetectorCalibration.Detector2D_SXRD`.
    :param row: Region centre row per frame, in pixels (orGUI's ``y``).
    :param column: Region centre column per frame, in pixels (``x``).
    :param row_size: Region height per frame, in pixels.
    :param column_size: Region width per frame, in pixels.
    :param alpha: Incidence angle per frame, in radian.
    :returns: The factor per frame.
    :rtype: numpy.ndarray
    """
    gamma_arm, delta_arm = self.getArmAngles() if arm_angles is None else arm_angles
    if _polarization_mode(self) == "center":
        return detector_corrections.roi_center_inverse_polarization(
            dc, row, column, alpha, gamma_arm, delta_arm
        )
    row, column, row_size, column_size, alpha, gamma_arm, delta_arm = (
        np.broadcast_arrays(
            np.asarray(row, dtype=np.float64),
            np.asarray(column, dtype=np.float64),
            np.maximum(np.asarray(row_size, dtype=np.float64), 1.0),
            np.maximum(np.asarray(column_size, dtype=np.float64), 1.0),
            np.asarray(alpha, dtype=np.float64),
            np.asarray(gamma_arm, dtype=np.float64),
            np.asarray(delta_arm, dtype=np.float64),
        )
    )
    if not row.size:
        return np.ones(row.shape, dtype=np.float64)

    def _is_constant(values):
        return np.all(values == values.flat[0])

    if _is_constant(alpha) and _is_constant(gamma_arm) and _is_constant(delta_arm):
        constant = (
            _is_constant(row)
            and _is_constant(column)
            and (_is_constant(row_size) and _is_constant(column_size))
        )
        if constant:
            index = np.unravel_index(0, row.shape)
            factor = detector_corrections.polarization_arm_correction(
                dc,
                row[index],
                column[index],
                row_size[index],
                column_size[index],
                alpha[index],
                float(gamma_arm[index]),
                float(delta_arm[index]),
            )
            return np.full(row.shape, factor)

    region_constant = (
        _is_constant(row)
        and _is_constant(column)
        and _is_constant(row_size)
        and _is_constant(column_size)
    )
    if region_constant:
        index = np.unravel_index(0, row.shape)
        return detector_corrections.polarization_arm_correction_frames(
            dc,
            row[index],
            column[index],
            row_size[index],
            column_size[index],
            alpha.ravel(),
            gamma_arm.ravel(),
            delta_arm.ravel(),
        ).reshape(row.shape)

    if hasattr(dc, "polarizationAtPointPairs"):
        return detector_corrections.paired_roi_arm_factors(
            dc, row, column, row_size, column_size, alpha, gamma_arm, delta_arm)
    # Custom detector adapters which only provide the original scalar API.
    factor = np.ones(row.shape, dtype=np.float64)
    for index in np.ndindex(*row.shape):
        factor[index] = detector_corrections.polarization_arm_correction(
            dc,
            row[index],
            column[index],
            row_size[index],
            column_size[index],
            alpha[index],
            float(gamma_arm[index]),
            float(delta_arm[index]),
        )
    return factor


def _integrate_stationary_line(self, *, counters=None, geometry=None, line=None,
                               polarization_counters=None, center_bounds=None,
                               frame_shape=None):
    """Integrate the active ROI workflow and save data to the database.

    The active tab in ``self.scanSelector.scanstab`` selects the
    integration workflow:

    * ``hklscan`` (tab id ``0``): integrate stationary-scan ROIs whose
      detector
      coordinates are calculated from the reciprocal-space line
      :math:`\\vec{H}_0 + s\\vec{H}_1`. :math:`\\vec{H}_0` and
      :math:`\\vec{H}_1` are numpy vector values in r.l.u. read from the
      ROI controls, and the two Ewald-sphere intersections are integrated
      as separate S1/S2 trajectories.
    * ``fixed`` (tab id ``1``): integrate a stationary detector-pixel ROI
      from the ``xy_static`` controls. The same pixel coordinates are used
      through the scan, while the corresponding reciprocal-space
      coordinates and diffractometer angles are recorded for each image.
    * ``rocking hklscan`` (tab id ``2``): delegate to
      :meth:`rocking_extraction`, which integrates multiple rocking-scan
      ROIs whose coordinates are sampled along
      :math:`\\vec{H}_0 + s\\vec{H}_1`.
    * ``rocking Bragg`` (tab id ``3``): delegate to
      :meth:`rocking_Bragg_extraction`, which calculates Bragg peak
      coordinates from the current crystal, detector, UB, strain, and scan
      state before integrating valid rocking-scan ROIs.

    All modes use the current UI/database state for scan selection, ROI
    sizes, masks, background settings, and correction factors. The
    resulting intensities and metadata are written to the active Nexus
    database file.

    :returns:
        Status dictionary describing success, cancellation, or error.
    :rtype: dict

    .. note::
       CLI-capable when scan, database, and ROI state are preconfigured.
    """

    if frame_shape is None:
        try:
            frame_shape = self.fscan.get_raw_img(0).img.shape
        except Exception:
            logger.exception(
                "Cannot perform stationary scan integration: no images found.",
                extra={
                    "title": "Cannot integrate scan",
                    "description": "Cannot perform stationary scan integration: no images found.",  # noqa: E501
                    "show_dialog": False,
                    "dialog_level": logging.WARNING,
                    "parent": self.owner,
                },
            )
            # print("no images found! %s" % e)
            return {
                "status": "error",
                "message": "No image found in current scan",
                "traceback": traceback.format_exc(),
            }
    if not self.database.isOpen():
        logger.error(
            "Cannot perform stationary scan integration: no database available.",
            extra={
                "title": "Cannot integrate scan",
                "description": "Cannot perform stationary scan integration: no database available.",  # noqa: E501
                "show_dialog": False,
                "dialog_level": logging.WARNING,
                "parent": self.owner,
            },
        )
        # print("No database available")
        return {"status": "error", "message": "No database available"}

    logger.info("Start integration of stationary scan")
    dc = self.ubcalc.detectorCal
    # mu = self.ubcalc.mu

    H_1 = np.array([h.value() for h in self.scanSelector.H_1])
    H_0 = np.array([h.value() for h in self.scanSelector.H_0])
    if line is not None:
        H_0, H_1 = np.asarray(line["H_0"]), np.asarray(line["H_1"])

    vsize = int(self.scanSelector.vsize.value())
    hsize = int(self.scanSelector.hsize.value())

    imgmask = None

    if counters is None and self.scanSelector.useMaskBox.isChecked():
        imgmask = self.get_detector_mask(frame_shape)
        if imgmask is None:
            # GUI-only: compatibility path for direct private helper calls.
            if logger_utils.get_logging_context() == "gui":
                btn = qt.QMessageBox.question(
                    self.owner,
                    "No mask available",
                    """No mask was selected with the masking tool.
    Do you want to continue without mask?""",
                )
                if btn != qt.QMessageBox.Yes:
                    return {
                        "status": "cancelled",
                        "message": "Reason: no mask selected",
                    }
            logger.warn(
                "No mask was selected with the masking tool. Continue without mask."
            )

    use_solid_angle = self.scanSelector.useSolidAngleBox.isChecked()
    use_polarization = self.scanSelector.usePolarizationBox.isChecked()
    pixel_polarization = use_polarization and _polarization_mode(self) == "pixel"
    corr = use_solid_angle or use_polarization

    # The shared multi-line worker has already accumulated both factor maps.
    if counters is None:
        C_arr = detector_corrections.pixel_factors(
            dc, solid_angle=use_solid_angle, polarization=pixel_polarization
        )
        P_arr = detector_corrections.pixel_factors(dc, polarization=pixel_polarization)

    hkl_del_gam_s1, hkl_del_gam_s2 = (
        geometry if geometry is not None else self.getROIloc()
    )

    nodatapoints = len(self.fscan)
    # print(hkl_del_gam_1s.shape)

    if hkl_del_gam_s1.shape[0] == 1:
        hkl_del_gam_1 = np.zeros(
            (nodatapoints, hkl_del_gam_s1.shape[1]), dtype=np.float64
        )
        hkl_del_gam_2 = np.zeros(
            (nodatapoints, hkl_del_gam_s1.shape[1]), dtype=np.float64
        )
        hkl_del_gam_1[:] = hkl_del_gam_s1[0]
        hkl_del_gam_2[:] = hkl_del_gam_s2[0]
    else:
        hkl_del_gam_1, hkl_del_gam_2 = hkl_del_gam_s1, hkl_del_gam_s2

    dataavail = np.logical_or(hkl_del_gam_1[:, -1], hkl_del_gam_2[:, -1])

    croi1_a = np.zeros_like(dataavail, dtype=np.float64)
    cpixel1_a = np.zeros_like(dataavail, dtype=np.float64)
    bgroi1_a = np.zeros_like(dataavail, dtype=np.float64)
    bgpixel1_a = np.zeros_like(dataavail, dtype=np.float64)
    x_coord1_a = hkl_del_gam_1[:, 6]
    y_coord1_a = hkl_del_gam_1[:, 7]

    croi2_a = np.zeros_like(dataavail, dtype=np.float64)
    cpixel2_a = np.zeros_like(dataavail, dtype=np.float64)
    bgroi2_a = np.zeros_like(dataavail, dtype=np.float64)
    bgpixel2_a = np.zeros_like(dataavail, dtype=np.float64)

    bgimg_croi1_a = np.zeros_like(dataavail, dtype=np.float64)
    bgimg_cpixel1_a = np.zeros_like(dataavail, dtype=np.float64)
    bgimg_bgroi1_a = np.zeros_like(dataavail, dtype=np.float64)
    bgimg_bgpixel1_a = np.zeros_like(dataavail, dtype=np.float64)

    Corr_croi1_a = np.zeros_like(dataavail, dtype=np.float64)
    Corr_cpixel1_a = np.zeros_like(dataavail, dtype=np.float64)
    Corr_bgroi1_a = np.zeros_like(dataavail, dtype=np.float64)
    Corr_bgpixel1_a = np.zeros_like(dataavail, dtype=np.float64)

    bgimg_croi2_a = np.zeros_like(dataavail, dtype=np.float64)
    bgimg_cpixel2_a = np.zeros_like(dataavail, dtype=np.float64)
    bgimg_bgroi2_a = np.zeros_like(dataavail, dtype=np.float64)
    bgimg_bgpixel2_a = np.zeros_like(dataavail, dtype=np.float64)

    Corr_croi2_a = np.zeros_like(dataavail, dtype=np.float64)
    Corr_cpixel2_a = np.zeros_like(dataavail, dtype=np.float64)
    Corr_bgroi2_a = np.zeros_like(dataavail, dtype=np.float64)
    Corr_bgpixel2_a = np.zeros_like(dataavail, dtype=np.float64)

    x_coord2_a = hkl_del_gam_2[:, 6]
    y_coord2_a = hkl_del_gam_2[:, 7]

    progress = logger_utils.create_progress_logger(
        self.owner, len(self.fscan), "Integrating stationary scan"
    )

    has_bg_img = (
        self.background_image is not None
        and self.background_image.shape == frame_shape
    )
    roioptions = self.scanSelector.roioptions.get_parameters()
    use_fitted_background = bool(roioptions.get("fitted_background", False))
    fitted_background_order = int(roioptions.get("fitted_background_order", 1))
    if use_fitted_background and not HAS_ACCEL:
        logger.warning(
            "Fitted local background requires the compiled ROI accelerator; "
            "using summed background ROIs instead."
        )
    repair_enabled, repair, row_gaps, col_gaps = self._repair_config_for_image(
        frame_shape
    )
    use_roi_moments = HAS_ACCEL and (
        repair_enabled or (use_fitted_background and not has_bg_img)
    )
    roi_moments = (
        np.zeros((len(self.fscan), 2, 4), dtype=np.float64)
        if use_roi_moments else None
    )

    repair_plan = None
    if counters is None:
        if imgmask is not None:
            mask = np.array(imgmask, dtype=bool, order="C", copy=True)
        else:
            mask = np.zeros(frame_shape, dtype=bool)
        if C_arr is None:
            C_arr = np.ones(frame_shape, dtype=np.float64)
        else:
            C_arr = np.array(C_arr, dtype=np.float64, order="C", copy=True)
        if not repair_enabled:
            C_arr[mask] = 0.0

    if center_bounds is None:
        roi_lists_accel, center_bounds = _stationary_rectangles(
            self, (hkl_del_gam_1, hkl_del_gam_2)
        )
    roi_x_start1_a, roi_x_stop1_a = center_bounds[:, 0, 0].T
    roi_y_start1_a, roi_y_stop1_a = center_bounds[:, 0, 1].T
    roi_x_start2_a, roi_x_stop2_a = center_bounds[:, 1, 0].T
    roi_y_start2_a, roi_y_stop2_a = center_bounds[:, 1, 1].T
    roi_hsize1_a = roi_x_stop1_a - roi_x_start1_a
    roi_vsize1_a = roi_y_stop1_a - roi_y_start1_a
    roi_hsize2_a = roi_x_stop2_a - roi_x_start2_a
    roi_vsize2_a = roi_y_stop2_a - roi_y_start2_a
    if HAS_ACCEL and repair_enabled and counters is None:
        repair_plan = _repair_moment_plan(
            mask, row_gaps, col_gaps, repair, roi_lists_accel[:, 0]
        )

    if counters is None:
        if HAS_ACCEL:
            if (
                self.background_image is not None
                and self.background_image.shape == frame_shape
            ):
                if use_fitted_background:
                    logger.warning(
                        "Fitted local background is ignored when a background "
                        "image is selected."
                    )
                has_bg_img = True
                background_image = self.background_image.astype(
                    np.float64, order="C", copy=True
                )
                background_image[mask] = 0.0

                def sumImage(i):
                    """CLI-safe worker: integrate one stationary image with background."""  # noqa: E501
                    all_counters = np.zeros(
                        (roi_lists_accel[i][0].shape[0],) + (4,), dtype=np.float64
                    )  # need gil for python object creation
                    Carr_counters = np.zeros(
                        (roi_lists_accel[i][0].shape[0],) + (4,), dtype=np.float64
                    )  # need gil for python object creation
                    BgImg_counters = np.zeros(
                        (roi_lists_accel[i][0].shape[0],) + (4,), dtype=np.float64
                    )  # need gil for python object creation
                    moment_counters = (
                        np.zeros_like(all_counters) if repair_enabled else None
                    )
                    if not dataavail[i]:
                        if repair_enabled:
                            return (all_counters, Carr_counters, BgImg_counters,
                                    moment_counters)
                        return all_counters, Carr_counters, BgImg_counters
                    image = self.fscan.get_raw_img(i).img.astype(
                        np.float64, order="C", copy=True
                    )  # unlocks gil during file read
                    if repair_enabled:
                        _roi_sum_accel.processImage_repair_bg_Carr(
                            image,
                            background_image,
                            mask,
                            C_arr,
                            *roi_lists_accel[i],
                            row_gaps,
                            col_gaps,
                            all_counters,
                            Carr_counters,
                            BgImg_counters,
                            repair.max_component_pixels,
                            repair.max_span,
                            repair.radius,
                            repair.min_valid_neighbors,
                            moments=moment_counters,
                            plan=repair_plan,
                        )  # compiled accelerator releases the GIL
                    else:
                        _roi_sum_accel.processImage_bg_Carr(
                            image,
                            background_image,
                            mask,
                            C_arr,
                            *roi_lists_accel[i],
                            all_counters,
                            Carr_counters,
                            BgImg_counters,
                        )  # compiled accelerator releases the GIL
                    if repair_enabled:
                        return (all_counters, Carr_counters, BgImg_counters,
                                moment_counters)
                    return all_counters, Carr_counters, BgImg_counters
            else:

                def sumImage(i):
                    """CLI-safe worker: integrate one stationary image."""
                    all_counters = np.zeros(
                        (roi_lists_accel[i][0].shape[0],) + (4,), dtype=np.float64
                    )  # need gil for python object creation
                    Carr_counters = np.zeros(
                        (roi_lists_accel[i][0].shape[0],) + (4,), dtype=np.float64
                    )  # need gil for python object creation
                    moment_counters = (
                        np.zeros_like(all_counters) if use_roi_moments else None
                    )
                    if not dataavail[i]:
                        if use_roi_moments:
                            return (all_counters, Carr_counters,
                                    np.zeros_like(all_counters), moment_counters)
                        return all_counters, Carr_counters
                    image = self.fscan.get_raw_img(i).img.astype(
                        np.float64, order="C", copy=True
                    )  # unlocks gil during file read
                    if use_fitted_background:
                        _roi_sum_accel.processImage_polybg_Carr(
                            image,
                            mask,
                            C_arr,
                            *roi_lists_accel[i],
                            all_counters,
                            Carr_counters,
                            fitted_background_order,
                            moments=moment_counters,
                            repair_plan=repair_plan,
                        )  # compiled accelerator releases the GIL
                    elif repair_enabled:
                        _roi_sum_accel.processImage_repair_Carr(
                            image,
                            mask,
                            C_arr,
                            *roi_lists_accel[i],
                            row_gaps,
                            col_gaps,
                            all_counters,
                            Carr_counters,
                            repair.max_component_pixels,
                            repair.max_span,
                            repair.radius,
                            repair.min_valid_neighbors,
                            moments=moment_counters,
                            plan=repair_plan,
                        )  # compiled accelerator releases the GIL
                    else:
                        _roi_sum_accel.processImage_Carr(
                            image,
                            mask,
                            C_arr,
                            *roi_lists_accel[i],
                            all_counters,
                            Carr_counters,
                        )  # compiled accelerator releases the GIL
                    if use_roi_moments:
                        return (all_counters, Carr_counters,
                                np.zeros_like(all_counters), moment_counters)
                    return all_counters, Carr_counters

        else:  # not HAS_ACCEL
            if (
                self.background_image is not None
                and self.background_image.shape == frame_shape
            ):
                has_bg_img = True
                background_image = self.background_image.astype(
                    np.float64, order="C", copy=True
                )
                background_image[mask] = 0.0

                def sumImage(i):
                    """CLI-safe worker: integrate one image with background."""
                    all_counters = np.zeros(
                        (2,) + (4,), dtype=np.float64
                    )  # need gil for python object creation
                    Carr_counters = np.zeros(
                        (2,) + (4,), dtype=np.float64
                    )  # need gil for python object creation
                    BgImg_counters = np.zeros(
                        (2,) + (4,), dtype=np.float64
                    )  # need gil for python object creation
                    if not dataavail[i]:
                        return all_counters, Carr_counters, BgImg_counters
                    else:
                        image = self.fscan.get_raw_img(i).img.astype(
                            np.float64, order="C", copy=True
                        )
                        if imgmask is not None:
                            image[imgmask] = np.nan
                            pixelavail = (~imgmask).astype(np.float64)
                        else:
                            pixelavail = np.ones_like(image)

                        for intersect, hkl_del_gam_current in zip(
                            range(2), [hkl_del_gam_1, hkl_del_gam_2]
                        ):
                            if hkl_del_gam_current[i, -1]:
                                key = _rectangle_key(roi_lists_accel[i, 0, intersect])
                                bkgkey = [
                                    _rectangle_key(r[intersect])
                                    for r in roi_lists_accel[i, 1:]
                                ]

                                all_counters[intersect, 0] = np.nansum(image[key[::-1]])
                                Carr_counters[intersect, 0] = np.nansum(
                                    C_arr[key[::-1]]
                                )
                                BgImg_counters[intersect, 0] = np.nansum(
                                    background_image[key[::-1]]
                                )

                                cpixel1 = np.nansum(pixelavail[key[::-1]])
                                all_counters[intersect, 1] = cpixel1
                                Carr_counters[intersect, 1] = cpixel1
                                BgImg_counters[intersect, 1] = cpixel1

                                bgpixel1 = 0.0
                                for bg in bkgkey:
                                    image[bg[::-1]]
                                    all_counters[intersect, 2] += np.nansum(
                                        image[bg[::-1]]
                                    )
                                    Carr_counters[intersect, 2] += np.nansum(
                                        C_arr[bg[::-1]]
                                    )
                                    BgImg_counters[intersect, 2] += np.nansum(
                                        background_image[bg[::-1]]
                                    )
                                    bgpixel1 += np.nansum(pixelavail[bg[::-1]])

                                all_counters[intersect, 3] = bgpixel1
                                Carr_counters[intersect, 3] = bgpixel1
                                BgImg_counters[intersect, 3] = bgpixel1
                        return all_counters, Carr_counters, BgImg_counters
            else:

                def sumImage(i):
                    """CLI-safe worker: integrate one image without acceleration."""
                    all_counters = np.zeros(
                        (2,) + (4,), dtype=np.float64
                    )  # need gil for python object creation
                    Carr_counters = np.zeros(
                        (2,) + (4,), dtype=np.float64
                    )  # need gil for python object creation
                    if not dataavail[i]:
                        return all_counters, Carr_counters
                    else:
                        image = self.fscan.get_raw_img(i).img.astype(
                            np.float64, order="C", copy=True
                        )
                        if imgmask is not None:
                            image[imgmask] = np.nan
                            pixelavail = (~imgmask).astype(np.float64)
                        else:
                            pixelavail = np.ones_like(image)

                        for intersect, hkl_del_gam_current in zip(
                            range(2), [hkl_del_gam_1, hkl_del_gam_2]
                        ):
                            if hkl_del_gam_current[i, -1]:
                                key = _rectangle_key(roi_lists_accel[i, 0, intersect])
                                bkgkey = [
                                    _rectangle_key(r[intersect])
                                    for r in roi_lists_accel[i, 1:]
                                ]

                                all_counters[intersect, 0] = np.nansum(image[key[::-1]])
                                Carr_counters[intersect, 0] = np.nansum(
                                    C_arr[key[::-1]]
                                )

                                cpixel1 = np.nansum(pixelavail[key[::-1]])
                                all_counters[intersect, 1] = cpixel1
                                Carr_counters[intersect, 1] = cpixel1

                                bgpixel1 = 0.0
                                for bg in bkgkey:
                                    image[bg[::-1]]
                                    all_counters[intersect, 2] += np.nansum(
                                        image[bg[::-1]]
                                    )
                                    Carr_counters[intersect, 2] += np.nansum(
                                        C_arr[bg[::-1]]
                                    )
                                    bgpixel1 += np.nansum(pixelavail[bg[::-1]])

                                all_counters[intersect, 3] = bgpixel1
                                Carr_counters[intersect, 3] = bgpixel1
                        return all_counters, Carr_counters

    if polarization_counters is None:
        polarization_counters = np.zeros((nodatapoints, 2, 4), dtype=np.float64)
        polarization_count = _prepare_polarization_counter(
            P_arr, mask, repair if HAS_ACCEL and repair_enabled else None,
            row_gaps, col_gaps,
        )
        image_worker = sumImage

        def sumImage(i):
            """Collect image and polarization counters in the same worker pass."""
            result = image_worker(i)
            for intersect, trajectory in enumerate((hkl_del_gam_1, hkl_del_gam_2)):
                if trajectory[i, -1]:
                    polarization_counters[i, intersect] = polarization_count(
                        _rectangle_key(roi_lists_accel[i, 0, intersect]),
                        [_rectangle_key(r[intersect]) for r in roi_lists_accel[i, 1:]],
                    )
            return result

    cancelled = False
    try:
        results = (
            ((slice(None), counters),)
            if counters is not None
            else _bounded_results(
                sumImage,
                range(len(self.fscan)),
                max(1, self.numberthreads)
                if getattr(self.fscan, "supports_concurrent_read", True)
                else 1,
            )
        )
        for i, result in results:
            try:
                if len(result) == 4:
                    if roi_moments is None:
                        roi_moments = np.zeros((len(self.fscan), 2, 4))
                    roi_moments[i] = result[3]
                    result = result[:3 if has_bg_img else 2]
                if has_bg_img:
                    all_counters, Carr_counters, BgImg_counters = result
                    bgimg_croi1_a[i] = BgImg_counters[..., 0, 0]
                    bgimg_cpixel1_a[i] = BgImg_counters[..., 0, 1]
                    bgimg_bgroi1_a[i] = BgImg_counters[..., 0, 2]
                    bgimg_bgpixel1_a[i] = BgImg_counters[..., 0, 3]
                    bgimg_croi2_a[i] = BgImg_counters[..., 1, 0]
                    bgimg_cpixel2_a[i] = BgImg_counters[..., 1, 1]
                    bgimg_bgroi2_a[i] = BgImg_counters[..., 1, 2]
                    bgimg_bgpixel2_a[i] = BgImg_counters[..., 1, 3]

                else:
                    all_counters, Carr_counters = result
                    bgimg_croi1_a[i] = 0.0
                    bgimg_cpixel1_a[i] = 0.0
                    bgimg_bgroi1_a[i] = 0.0
                    bgimg_bgpixel1_a[i] = 0.0
                    bgimg_croi2_a[i] = 0.0
                    bgimg_cpixel2_a[i] = 0.0
                    bgimg_bgroi2_a[i] = 0.0
                    bgimg_bgpixel2_a[i] = 0.0

                croi1_a[i] = all_counters[..., 0, 0]
                cpixel1_a[i] = all_counters[..., 0, 1]
                bgroi1_a[i] = all_counters[..., 0, 2]
                bgpixel1_a[i] = all_counters[..., 0, 3]
                croi2_a[i] = all_counters[..., 1, 0]
                cpixel2_a[i] = all_counters[..., 1, 1]
                bgroi2_a[i] = all_counters[..., 1, 2]
                bgpixel2_a[i] = all_counters[..., 1, 3]

                Corr_croi1_a[i] = Carr_counters[..., 0, 0]
                Corr_cpixel1_a[i] = Carr_counters[..., 0, 1]
                Corr_bgroi1_a[i] = Carr_counters[..., 0, 2]
                Corr_bgpixel1_a[i] = Carr_counters[..., 0, 3]
                Corr_croi2_a[i] = Carr_counters[..., 1, 0]
                Corr_cpixel2_a[i] = Carr_counters[..., 1, 1]
                Corr_bgroi2_a[i] = Carr_counters[..., 1, 2]
                Corr_bgpixel2_a[i] = Carr_counters[..., 1, 3]
                progress.update(nodatapoints if counters is not None else i + 1)
            except Exception:
                if counters is not None:
                    raise
                logger.warning("Cannot read image:\n%s", traceback.format_exc())
            if progress.wasCanceled():
                cancelled = True
                break
    finally:
        if hasattr(results, "close"):
            results.close()
        progress.finish()
    if cancelled:
        return {"status": "cancelled", "message": "Cancelled during integration"}

    roi_size1 = roi_hsize1_a * roi_vsize1_a
    roi_size2 = roi_hsize2_a * roi_vsize2_a

    # Already accumulated by the image workers, including shared-line jobs.
    P_croi1 = integration_corrections.roi_mean_correction(
        polarization_counters[:, 0, 0], polarization_counters[:, 0, 1]
    )
    P_bgroi1 = integration_corrections.roi_mean_correction(
        polarization_counters[:, 0, 2], polarization_counters[:, 0, 3]
    )
    P_croi2 = integration_corrections.roi_mean_correction(
        polarization_counters[:, 1, 0], polarization_counters[:, 1, 1]
    )
    P_bgroi2 = integration_corrections.roi_mean_correction(
        polarization_counters[:, 1, 2], polarization_counters[:, 1, 3]
    )
    _warn_masked_peak_scaling(
        cpixel1_a,
        np.where(hkl_del_gam_1[:, -1], roi_size1, 0),
        "Stationary S1 extraction",
    )
    _warn_masked_peak_scaling(
        cpixel2_a,
        np.where(hkl_del_gam_2[:, -1], roi_size2, 0),
        "Stationary S2 extraction",
    )

    # Mean correction over the valid pixels of the center ROI. The ROI sum
    # of the correction array must not be rescaled to the nominal ROI area
    # here: croibg already carries that (roi_size / cpixel) factor, so
    # including it again multiplied every corrected intensity by the ROI
    # area. Because the projected ROI size varies over the detector, that
    # scaled two measurements of one rod differently.
    Corr1 = integration_corrections.roi_mean_correction(Corr_croi1_a, Corr_cpixel1_a)
    Corr2 = integration_corrections.roi_mean_correction(Corr_croi2_a, Corr_cpixel2_a)
    croibg1_bgimg_a = None
    croibg1_bgimg_err_a = None

    if np.any(
        bgimg_cpixel1_a
    ):  # assume the background image has no errors (would need a separate error image for that)  # noqa: E501
        bgimg_croi1_norm = bgimg_croi1_a * (cpixel1_a / bgimg_cpixel1_a)
        if np.any(bgpixel1_a):
            bgimg_bgroi1_norm = bgimg_bgroi1_a * (bgpixel1_a / bgimg_bgpixel1_a)

            # method 1: simply subtract bg image from data and then subtract the remaining background  # noqa: E501
            croibg1_a = (
                (croi1_a - bgimg_croi1_norm)
                - (cpixel1_a / bgpixel1_a) * (bgroi1_a - bgimg_bgroi1_norm)
            ) * (roi_size1 / cpixel1_a)
            croibg1_err_a = np.sqrt(
                croi1_a + ((cpixel1_a / bgpixel1_a) ** 2) * bgroi1_a
            ) * (roi_size1 / cpixel1_a)

            # method 2: scale bg image croi and subtract scaled bg image croi. Use ratio of bgroi of image and bg image as scale factor.  # noqa: E501
            factor = bgroi1_a / bgimg_bgroi1_norm
            croibg1_bgimg_a = (croi1_a - factor * bgimg_croi1_norm) * (
                roi_size1 / cpixel1_a
            )
            # NOTE: this error term reuses the unscaled method-1 formula and
            # does not propagate `factor`. It is only exact when the
            # background image is spatially flat across both the center and
            # background ROI footprints; for a structured background image it
            # underestimates or overestimates the true error.
            croibg1_bgimg_err_a = np.sqrt(
                croi1_a + ((cpixel1_a / bgpixel1_a) ** 2) * bgroi1_a
            ) * (roi_size1 / cpixel1_a)

        else:  # not possible if no bgroi is set.
            croibg1_a = (croi1_a - bgimg_croi1_norm) * (roi_size1 / cpixel1_a)
            croibg1_err_a = np.sqrt(croi1_a) * (roi_size1 / cpixel1_a)

    else:  # no background image
        if np.any(bgpixel1_a):
            croibg1_a = (croi1_a - (cpixel1_a / bgpixel1_a) * bgroi1_a) * (
                roi_size1 / cpixel1_a
            )
            croibg1_err_a = np.sqrt(
                croi1_a + ((cpixel1_a / bgpixel1_a) ** 2) * bgroi1_a
            ) * (roi_size1 / cpixel1_a)
        else:
            croibg1_a = croi1_a * (roi_size1 / cpixel1_a)
            croibg1_err_a = np.sqrt(croi1_a) * (roi_size1 / cpixel1_a)

    croibg2_bgimg_a = None
    croibg2_bgimg_err_a = None
    if np.any(
        bgimg_cpixel2_a
    ):  # assume the background image has no errors (would need a separate error image for that)  # noqa: E501
        bgimg_croi2_norm = bgimg_croi2_a * (cpixel2_a / bgimg_cpixel2_a)
        if np.any(bgpixel2_a):
            bgimg_bgroi2_norm = bgimg_bgroi2_a * (bgpixel2_a / bgimg_bgpixel2_a)

            # method 1: simply subtract bg image from data and then subtract the remaining background  # noqa: E501
            croibg2_a = (
                (croi2_a - bgimg_croi2_norm)
                - (cpixel2_a / bgpixel2_a) * (bgroi2_a - bgimg_bgroi2_norm)
            ) * (roi_size2 / cpixel2_a)
            croibg2_err_a = np.sqrt(
                croi2_a + ((cpixel2_a / bgpixel2_a) ** 2) * bgroi2_a
            ) * (roi_size2 / cpixel2_a)

            # method 2: scale bg image croi and subtract scaled bg image croi. Use ratio of bgroi of image and bg image as scale factor.  # noqa: E501
            factor = bgroi2_a / bgimg_bgroi2_norm
            croibg2_bgimg_a = (croi2_a - factor * bgimg_croi2_norm) * (
                roi_size2 / cpixel2_a
            )
            croibg2_bgimg_err_a = np.sqrt(
                croi2_a + ((cpixel2_a / bgpixel2_a) ** 2) * bgroi2_a
            ) * (roi_size2 / cpixel2_a)

        else:  # not possible if no bgroi is set.
            croibg2_a = (croi2_a - bgimg_croi2_norm) * (roi_size2 / cpixel2_a)
            croibg2_err_a = np.sqrt(croi2_a) * (roi_size2 / cpixel2_a)

    else:  # no background image
        if np.any(bgpixel2_a):
            croibg2_a = (croi2_a - (cpixel2_a / bgpixel2_a) * bgroi2_a) * (
                roi_size2 / cpixel2_a
            )
            croibg2_err_a = np.sqrt(
                croi2_a + ((cpixel2_a / bgpixel2_a) ** 2) * bgroi2_a
            ) * (roi_size2 / cpixel2_a)
        else:
            croibg2_a = croi2_a * (roi_size2 / cpixel2_a)
            croibg2_err_a = np.sqrt(croi2_a) * (roi_size2 / cpixel2_a)

    if roi_moments is not None:
        errors = []
        for index, pixels, background_pixels, size in (
            (0, cpixel1_a, bgpixel1_a, roi_size1),
            (1, cpixel2_a, bgpixel2_a, roi_size2),
        ):
            ratio = integration_corrections.roi_mean_correction(
                pixels, background_pixels
            )
            variance = roi_difference_variance(
                roi_moments[:, index, 0], roi_moments[:, index, 1],
                roi_moments[:, index, 2], ratio,
            )
            area_scale = np.divide(
                size, pixels, out=np.full_like(pixels, np.nan), where=pixels > 0
            )
            errors.append(np.sqrt(variance) * area_scale)
        croibg1_err_a, croibg2_err_a = errors
        if croibg1_bgimg_err_a is not None:
            ratio = integration_corrections.roi_mean_correction(
                bgimg_croi1_norm, bgimg_bgroi1_norm
            )
            croibg1_bgimg_err_a = np.sqrt(roi_difference_variance(
                roi_moments[:, 0, 0], roi_moments[:, 0, 1],
                roi_moments[:, 0, 2], ratio,
            )) * (roi_size1 / cpixel1_a)
        if croibg2_bgimg_err_a is not None:
            ratio = integration_corrections.roi_mean_correction(
                bgimg_croi2_norm, bgimg_bgroi2_norm
            )
            croibg2_bgimg_err_a = np.sqrt(roi_difference_variance(
                roi_moments[:, 1, 0], roi_moments[:, 1, 1],
                roi_moments[:, 1, 2], ratio,
            )) * (roi_size2 / cpixel2_a)

    base_signal1 = np.asarray(croibg1_a, dtype=np.float64).copy()
    base_error1 = np.asarray(croibg1_err_a, dtype=np.float64).copy()
    base_signal2 = np.asarray(croibg2_a, dtype=np.float64).copy()
    base_error2 = np.asarray(croibg2_err_a, dtype=np.float64).copy()

    # Geometrical, footprint and normalization corrections. The numerical
    # active area and normalization are intensity divisors. The
    # intercepted-flux fraction is stored only as the numerator from which
    # the active area was constructed, not divided out a second time.
    # Stationary F2 divides by 1/sin(gamma) and has no rod-interception
    # factor (Vlieg 1997, equation 54).
    mu_all, om_all = self.getMuOm()
    alpha_all = np.broadcast_to(
        np.atleast_1d(np.asarray(mu_all, dtype=np.float64)), (nodatapoints,)
    )
    options = self.scanSelector.get_integration_options()
    config_snapshot = self.config_snapshot
    beam_profile = None
    sample_size = None
    if options["footprint"]:
        footprint_dialog = self.scanSelector.correctionsDialog.footprintOptions_shared()  # noqa: E501
        beam_profile = footprint_dialog.beamProfile()
        sample_size = footprint_dialog.sampleLength()  # m
    frame_policy = _frame_policy_with_progress(
        self,
        self.fscan,
        config_snapshot.corrections,
        nodatapoints,
        use_normalization=options["normalization"],
        use_illumination=options["footprint"],
        alpha=alpha_all,
        beam_profile=beam_profile,
        sample_length=sample_size,
        required_frames=(
            ((cpixel1_a > 0) & np.isfinite(base_signal1))
            | ((cpixel2_a > 0) & np.isfinite(base_signal2))
        ),
    )
    versioned_policy = frame_policy.new_contract or bool(
        frame_policy.interception_provenance
    )
    normalization = (
        frame_policy.normalization_divisor
        if frame_policy.normalization_status == "applied"
        else None
    )
    normalization_applied = list(frame_policy.normalization_components)

    pol_arm1 = np.ones(nodatapoints, dtype=np.float64)
    pol_arm2 = np.ones(nodatapoints, dtype=np.float64)
    if use_polarization:
        # Corr1/Corr2 carry the polarization of the calibrated geometry;
        # move it onto the arm position of each frame (finding F5). This is
        # exactly 1 for a detector whose arm does not move, and it is the
        # reflectivity case -- where the arm follows 2*alpha -- that needs
        # it most.
        pol_arm1 = self._polarizationArmFactor(
            dc, y_coord1_a, x_coord1_a, roi_vsize1_a, roi_hsize1_a, alpha_all
        )
        pol_arm2 = self._polarizationArmFactor(
            dc, y_coord2_a, x_coord2_a, roi_vsize2_a, roi_hsize2_a, alpha_all
        )

    (
        croibg1_a,
        croibg1_err_a,
        ctr_croibg1_a,
        ctr_croibg1_err_a,
    ) = integration_corrections.pixel_correction_branches(
        base_signal1, base_error1, Corr1, P_croi1, pol_arm1
    )
    (
        croibg2_a,
        croibg2_err_a,
        ctr_croibg2_a,
        ctr_croibg2_err_a,
    ) = integration_corrections.pixel_correction_branches(
        base_signal2, base_error2, Corr2, P_croi2, pol_arm2
    )
    combined_croi_factor1 = Corr1 * pol_arm1
    combined_croi_factor2 = Corr2 * pol_arm2
    combined_bgroi_factor1 = (
        integration_corrections.roi_mean_correction(Corr_bgroi1_a, Corr_bgpixel1_a)
        * pol_arm1
    )
    combined_bgroi_factor2 = (
        integration_corrections.roi_mean_correction(Corr_bgroi2_a, Corr_bgpixel2_a)
        * pol_arm2
    )
    polarization_croi_factor1 = P_croi1 * pol_arm1
    polarization_croi_factor2 = P_croi2 * pol_arm2
    polarization_bgroi_factor1 = P_bgroi1 * pol_arm1
    polarization_bgroi_factor2 = P_bgroi2 * pol_arm2
    if croibg1_bgimg_a is not None:
        croibg1_bgimg_a *= combined_croi_factor1
        croibg1_bgimg_err_a *= combined_croi_factor1
    if croibg2_bgimg_a is not None:
        croibg2_bgimg_a *= combined_croi_factor2
        croibg2_bgimg_err_a *= combined_croi_factor2

    correction_factors = []
    for hkl_del_gam in (hkl_del_gam_1, hkl_del_gam_2):
        correction_factors.append(
            integration_corrections.stationary_correction_factors(
                alpha_all,
                hkl_del_gam[:, 3],
                hkl_del_gam[:, 4],
                use_lorentz=options["lorentz"],
                use_footprint=(options["footprint"] and not versioned_policy),
                beam_profile=beam_profile,
                sample_size=sample_size,
                normalization=normalization,
                illumination_divisor=(
                    frame_policy.illumination_divisor
                    if versioned_policy
                    and frame_policy.illumination_status == "applied"
                    else None
                ),
                illumination_convention=frame_policy.illumination_convention
                or "total_flux_H",
            )
        )
    factors1, factors2 = correction_factors
    if factors1.applied:
        logger.info(
            "Stationary scan corrections applied: %s%s",
            ", ".join(factors1.applied),
            (
                f" (normalization: {', '.join(normalization_applied)})"
                if normalization_applied
                else ""
            ),
        )

    # Reversible photon-counting base, after polarization but before the
    # framewise normalization and illumination divisors. Detector solid
    # angle remains confined to the diagnostic intensity branch.
    base_croibg1 = np.asarray(ctr_croibg1_a, dtype=np.float64).copy()
    base_croibg1_variance = np.square(np.asarray(ctr_croibg1_err_a, dtype=np.float64))
    base_croibg2 = np.asarray(ctr_croibg2_a, dtype=np.float64).copy()
    base_croibg2_variance = np.square(np.asarray(ctr_croibg2_err_a, dtype=np.float64))

    croibg1_a, croibg1_err_a = integration_corrections.apply_stationary_corrections(
        croibg1_a, croibg1_err_a, factors1
    )
    croibg2_a, croibg2_err_a = integration_corrections.apply_stationary_corrections(
        croibg2_a, croibg2_err_a, factors2
    )
    ctr_croibg1_a, ctr_croibg1_err_a = (
        integration_corrections.apply_stationary_corrections(
            ctr_croibg1_a, ctr_croibg1_err_a, factors1
        )
    )
    ctr_croibg2_a, ctr_croibg2_err_a = (
        integration_corrections.apply_stationary_corrections(
            ctr_croibg2_a, ctr_croibg2_err_a, factors2
        )
    )
    if croibg1_bgimg_a is not None:
        croibg1_bgimg_a, croibg1_bgimg_err_a = (
            integration_corrections.apply_stationary_corrections(
                croibg1_bgimg_a, croibg1_bgimg_err_a, factors1
            )
        )
    if croibg2_bgimg_a is not None:
        croibg2_bgimg_a, croibg2_bgimg_err_a = (
            integration_corrections.apply_stationary_corrections(
                croibg2_bgimg_a, croibg2_bgimg_err_a, factors2
            )
        )

    F2_hkl1 = F2_hkl1_err = F2_hkl2 = F2_hkl2_err = None
    if options["lorentz"]:
        try:
            common_scale = {
                "wavelength": config_snapshot.ub_calculator.getLambda(),
                "unitcell_area": config_snapshot.unit_cell.uc_area,
            }
            F2_hkl1, F2_hkl1_err = integration_corrections.structure_factor_from_policy(
                ctr_croibg1_a,
                ctr_croibg1_err_a,
                factors1,
                frame_policy,
                **common_scale,
            )
            F2_hkl2, F2_hkl2_err = integration_corrections.structure_factor_from_policy(
                ctr_croibg2_a,
                ctr_croibg2_err_a,
                factors2,
                frame_policy,
                **common_scale,
            )
        except ValueError:
            if not versioned_policy:
                raise
            logger.warning(
                "The explicit CTR normalization is incomplete; saving "
                "diagnostic intensity without labeling it F2_hkl.",
                exc_info=True,
            )

    rod_mask1 = np.isfinite(croibg1_a)
    rod_mask2 = np.isfinite(croibg2_a)

    s1_masked = hkl_del_gam_1[:, 5][rod_mask1]
    s2_masked = hkl_del_gam_2[:, 5][rod_mask2]

    croibg1_a_masked = croibg1_a[rod_mask1]
    croibg2_a_masked = croibg2_a[rod_mask2]

    croibg1_err_a_masked = croibg1_err_a[rod_mask1]
    croibg2_err_a_masked = croibg2_err_a[rod_mask2]

    # name = str(H_1) + "*s+" + str(H_0)
    if self.scanSelector.scanstab.currentIndex() == 1:
        x = self.scanSelector.xy_static[0].value()
        y = self.scanSelector.xy_static[1].value()
        name1 = f"pixloc[{x:.2f} {y:.2f}]"
        name2 = f"pixloc[{x:.2f} {y:.2f}]_2"  # does not exist, Just for compatibility
        traj1 = {
            "@NX_class": "NXcollection",
            "@direction": "Fixed pixel coordinates",
            "s": hkl_del_gam_1[:, 5],
        }
        traj2 = {
            "@NX_class": "NXcollection",
            "@direction": "Fixed pixel coordinates",
            "s": hkl_del_gam_2[:, 5],
        }
    else:
        name1 = str(H_1) + "*s1+" + str(H_0)
        name2 = str(H_1) + "*s2+" + str(H_0)
        traj1 = {
            "@NX_class": "NXcollection",
            "@direction": "Intergrated along H_1*s + H_0 in reciprocal space",
            "H_1": H_1,
            "H_0": H_0,
            "s": hkl_del_gam_1[:, 5],
        }
        traj2 = {
            "@NX_class": "NXcollection",
            "@direction": "Intergrated along H_1*s + H_0 in reciprocal space",
            "H_1": H_1,
            "H_0": H_0,
            "s": hkl_del_gam_2[:, 5],
        }

    defaultS1 = croibg1_a_masked.size > croibg2_a_masked.size

    if hasattr(self.fscan, "title"):
        title = str(self.fscan.title)
    else:
        title = f"{self.fscan.axisname}-scan"

    mu, om = self.getMuOm()
    if len(np.asarray(om).shape) == 0:
        om = np.full_like(mu, om)
    if len(np.asarray(mu).shape) == 0:
        mu = np.full_like(om, mu)
    gamma_arm_all, delta_arm_all = self.getArmAngles()
    gamma_arm_all = np.broadcast_to(
        np.asarray(gamma_arm_all, dtype=np.float64), (nodatapoints,)
    ).copy()
    delta_arm_all = np.broadcast_to(
        np.asarray(delta_arm_all, dtype=np.float64), (nodatapoints,)
    ).copy()

    suffix = ""
    i = 0

    while (
        self.activescanname + "/measurement/" + name1 + suffix in self.database.nxfile
    ):
        suffix = f"_{i}"
        i += 1
    availname1 = name1 + suffix

    suffix = ""
    i = 0
    while (
        self.activescanname + "/measurement/" + name2 + suffix in self.database.nxfile
    ):
        suffix = f"_{i}"
        i += 1

    availname2 = name2 + suffix

    auxcounters = {"@NX_class": "NXcollection"}
    for auxname in self.fscan.auxillary_counters:
        if hasattr(self.fscan, auxname):
            cntr = getattr(self.fscan, auxname)
            if cntr is not None:
                auxcounters[auxname] = cntr

    datas1 = {
        "@NX_class": "NXdata",
        "sixc_angles": {
            "@NX_class": "NXpositioner",
            "alpha": np.rad2deg(mu),
            "omega": np.rad2deg(om),
            "theta": np.rad2deg(-1 * om),
            "delta": np.rad2deg(hkl_del_gam_1[:, 3]),
            "gamma": np.rad2deg(hkl_del_gam_1[:, 4]),
            "chi": np.rad2deg(self.ubcalc.chi),
            "phi": np.rad2deg(self.ubcalc.phi),
            "@unit": "deg",
        },
        "hkl": {
            "@NX_class": "NXcollection",
            "h": hkl_del_gam_1[:, 0],
            "k": hkl_del_gam_1[:, 1],
            "l": hkl_del_gam_1[:, 2],
        },
        "counters": {
            "@NX_class": "NXdetector",
            "croibg": croibg1_a,
            "croibg_errors": croibg1_err_a,
            "ctr_croibg": ctr_croibg1_a,
            "ctr_croibg_errors": ctr_croibg1_err_a,
            "croibg_bgimg": croibg1_bgimg_a,  # when None, will not create data set
            "croibg_bgimg_errors": croibg1_bgimg_err_a,  # when None, will not create data set  # noqa: E501
            "croi": croi1_a,
            "bgroi": bgroi1_a,
            "croi_pix": cpixel1_a,
            "bgroi_pix": bgpixel1_a,
            "Cfactors_croi": Corr_croi1_a,
            "Cfactors_bgroi": Corr_bgroi1_a,
            "Cfactor_croi": combined_croi_factor1,
            "Cfactor_bgroi": combined_bgroi_factor1,
            "Pfactor_croi": polarization_croi_factor1,
            "Pfactor_bgroi": polarization_bgroi_factor1,
            "bgimg_croi": bgimg_croi1_a,
            "bgimg_bgroi": bgimg_bgroi1_a,
            # None entries do not create a data set, so only the
            # corrections that were enabled are stored.
            "F2_hkl": F2_hkl1,
            "F2_hkl_errors": F2_hkl1_err,
            "C_Lorentz": factors1.get("C_Lorentz"),
            "C_flux_on_sample": factors1.get("C_flux_on_sample"),
            "C_illum_area": factors1.get("C_illum_area"),
            "C_illumination": factors1.get("C_illumination"),
            "C_norm": factors1.get("C_norm"),
        },
        "pixelcoord": {
            "@NX_class": "NXdetector",
            "x": x_coord1_a,
            "y": y_coord1_a,
            "vsize": vsize,
            "hsize": hsize,
            "vsize_corr": roi_vsize1_a,
            "hsize_corr": roi_hsize1_a,
        },
        "trajectory": traj1,
        "@signal": ("counters/F2_hkl" if F2_hkl1 is not None else "counters/croibg"),
        "@axes": "trajectory/s",
        "@title": self.activescanname + "_" + availname1,
        "@orgui_meta": "roi",
    }

    datas2 = {
        "@NX_class": "NXdata",
        "sixc_angles": {
            "@NX_class": "NXpositioner",
            "alpha": np.rad2deg(mu),
            "omega": np.rad2deg(om),
            "theta": np.rad2deg(-1 * om),
            "delta": np.rad2deg(hkl_del_gam_2[:, 3]),
            "gamma": np.rad2deg(hkl_del_gam_2[:, 4]),
            "chi": np.rad2deg(self.ubcalc.chi),
            "phi": np.rad2deg(self.ubcalc.phi),
            "@unit": "deg",
        },
        "hkl": {
            "@NX_class": "NXcollection",
            "h": hkl_del_gam_2[:, 0],
            "k": hkl_del_gam_2[:, 1],
            "l": hkl_del_gam_2[:, 2],
        },
        "counters": {
            "@NX_class": "NXdetector",
            "croibg": croibg2_a,
            "croibg_errors": croibg2_err_a,
            "ctr_croibg": ctr_croibg2_a,
            "ctr_croibg_errors": ctr_croibg2_err_a,
            "croibg_bgimg": croibg2_bgimg_a,
            "croibg_bgimg_errors": croibg2_bgimg_err_a,
            "croi": croi2_a,
            "bgroi": bgroi2_a,
            "croi_pix": cpixel2_a,
            "bgroi_pix": bgpixel2_a,
            "Cfactors_croi": Corr_croi2_a,
            "Cfactors_bgroi": Corr_bgroi2_a,
            "Cfactor_croi": combined_croi_factor2,
            "Cfactor_bgroi": combined_bgroi_factor2,
            "Pfactor_croi": polarization_croi_factor2,
            "Pfactor_bgroi": polarization_bgroi_factor2,
            "bgimg_croi": bgimg_croi2_a,
            "bgimg_bgroi": bgimg_bgroi2_a,
            # None entries do not create a data set, so only the
            # corrections that were enabled are stored.
            "F2_hkl": F2_hkl2,
            "F2_hkl_errors": F2_hkl2_err,
            "C_Lorentz": factors2.get("C_Lorentz"),
            "C_flux_on_sample": factors2.get("C_flux_on_sample"),
            "C_illum_area": factors2.get("C_illum_area"),
            "C_illumination": factors2.get("C_illumination"),
            "C_norm": factors2.get("C_norm"),
        },
        "pixelcoord": {
            "@NX_class": "NXdetector",
            "x": x_coord2_a,
            "y": y_coord2_a,
            "vsize": vsize,
            "hsize": hsize,
            "vsize_corr": roi_vsize2_a,
            "hsize_corr": roi_hsize2_a,
        },
        "trajectory": traj2,
        "@signal": ("counters/F2_hkl" if F2_hkl2 is not None else "counters/croibg"),
        "@axes": "trajectory/s",
        "@title": self.activescanname + "_" + availname2,
        "@orgui_meta": "roi",
    }

    versioned_policy = frame_policy.new_contract or bool(
        frame_policy.interception_provenance
    )
    profile_provenance = _curve_profile_provenance(config_snapshot.corrections)
    profile_provenance.update(frame_policy.interception_provenance)
    profile_provenance.update(
        {
            "wavelength_angstrom": config_snapshot.ub_calculator.getLambda(),
            "unitcell_area_angstrom2": config_snapshot.unit_cell.uc_area,
            "detector_efficiency_assumed": 1.0,
            "external_transmission_assumed": 1.0,
        }
    )

    def versioned_stationary_curve(
        factors,
        base_croibg,
        base_croibg_variance,
        croi,
        bgroi,
        combined_croi,
        combined_bgroi,
        polarization_croi,
        polarization_bgroi,
        x,
        y,
        width,
        height,
        x_start,
        x_stop,
        y_start,
        y_stop,
        moments,
    ):
        """Build the non-legacy sibling branch for one trajectory."""
        record = CurveCorrectionRecord(
            algorithm=(
                (
                    "shape_interception_total_flux_v1"
                    if frame_policy.interception_provenance
                    else "framewise_ctr_total_flux_v1"
                )
                if frame_policy.new_contract
                else (
                    "shape_interception_legacy_v1"
                    if versioned_policy
                    else "legacy_stationary_roi_v2"
                )
            ),
            output_quantity=(
                "stationary_ctr_photon_curve"
                if frame_policy.new_contract
                else (
                    "stationary_shape_density_curve"
                    if versioned_policy
                    else "stationary_roi_intensity"
                )
            ),
            scale_convention=(
                frame_policy.scale_convention
                if versioned_policy
                else (
                    "legacy_density_area" if options["footprint"] else "legacy_relative"
                )
            ),
            normalization_status=frame_policy.normalization_status,
            illumination_status=frame_policy.illumination_status,
            pixel_correction_status=("applied" if corr else "not_applied"),
            normalization_divisor=frame_policy.normalization_divisor,
            normalization_unit=frame_policy.normalization_unit,
            normalization_components=frame_policy.normalization_components,
            illumination_divisor=frame_policy.illumination_divisor,
            illumination_convention=frame_policy.illumination_convention,
            vertical_intercepted_fraction=(frame_policy.vertical_intercepted_fraction),
            horizontal_intercepted_fraction=(
                frame_policy.horizontal_intercepted_fraction
            ),
            intercepted_fraction=frame_policy.intercepted_fraction,
            alpha=alpha_all,
            base_croi=croi,
            base_croi_variance=croi if moments is None else moments[:, 0],
            base_bgroi=bgroi,
            base_bgroi_variance=bgroi if moments is None else moments[:, 1],
            base_croi_bgroi_covariance=None if moments is None else moments[:, 2],
            roi_uncertainty_model=(
                ("median_poisson_neighborhood_plugin_v1" if repair_enabled
                 else "linear_poisson_covariance_v1")
                if moments is not None else None
            ),
            base_croibg=base_croibg,
            base_croibg_variance=base_croibg_variance,
            combined_croi_factor=combined_croi,
            combined_bgroi_factor=combined_bgroi,
            polarization_croi_factor=polarization_croi,
            polarization_bgroi_factor=polarization_bgroi,
            gamma_arm=gamma_arm_all,
            delta_arm=delta_arm_all,
            roi_x=x,
            roi_y=y,
            roi_width=width,
            roi_height=height,
            roi_x_start=x_start,
            roi_x_stop=x_stop,
            roi_y_start=y_start,
            roi_y_stop=y_stop,
            lorentz_mode=("stationary" if options["lorentz"] else None),
            profile_provenance=profile_provenance,
        )
        return curve_correction_record_to_nxdict(record)

    datas1[CURVE_CORRECTIONS_GROUP] = versioned_stationary_curve(
        factors1,
        base_croibg1,
        base_croibg1_variance,
        croi1_a,
        bgroi1_a,
        combined_croi_factor1,
        combined_bgroi_factor1,
        polarization_croi_factor1,
        polarization_bgroi_factor1,
        x_coord1_a,
        y_coord1_a,
        roi_hsize1_a,
        roi_vsize1_a,
        roi_x_start1_a,
        roi_x_stop1_a,
        roi_y_start1_a,
        roi_y_stop1_a,
        None if roi_moments is None else roi_moments[:, 0],
    )
    datas2[CURVE_CORRECTIONS_GROUP] = versioned_stationary_curve(
        factors2,
        base_croibg2,
        base_croibg2_variance,
        croi2_a,
        bgroi2_a,
        combined_croi_factor2,
        combined_bgroi_factor2,
        polarization_croi_factor2,
        polarization_bgroi_factor2,
        x_coord2_a,
        y_coord2_a,
        roi_hsize2_a,
        roi_vsize2_a,
        roi_x_start2_a,
        roi_x_stop2_a,
        roi_y_start2_a,
        roi_y_stop2_a,
        None if roi_moments is None else roi_moments[:, 1],
    )
    data = {
        self.activescanname: {
            "instrument": {
                "@NX_class": "NXinstrument",
                "positioners": {
                    "@NX_class": "NXcollection",
                    self.fscan.axisname: self.fscan.axis,
                },
            },
            "auxillary": auxcounters,
            "measurement": {
                "@NX_class": "NXentry",
                "@default": availname1 if defaultS1 else availname2,
            },
            "title": f"{title}",
            "configuration": config_snapshot.to_nxdict(
                role="scan", source="scan_import"
            ),
            "@NX_class": "NXentry",
            "@default": "measurement/%s" % (availname1 if defaultS1 else availname2),
            "@orgui_meta": "scan",
        }
    }

    names_to_log = ""

    if np.any(cpixel1_a > 0.0):
        self.integrdataPlot.addCurve(
            s1_masked,
            croibg1_a_masked,
            legend=self.activescanname + "_" + availname1,
            xlabel="trajectory/s",
            ylabel="counters/croibg",
            yerror=croibg1_err_a_masked,
        )

        data[self.activescanname]["measurement"][availname1] = datas1
        data[self.activescanname]["measurement"][availname1]["configuration"] = (
            config_snapshot.to_nxdict(role="integration", source="integration_save")
        )
        names_to_log += availname1
    if np.any(cpixel2_a > 0.0):
        self.integrdataPlot.addCurve(
            s2_masked,
            croibg2_a_masked,
            legend=self.activescanname + "_" + availname2,
            xlabel="trajectory/s",
            ylabel="counters/croibg",
            yerror=croibg2_err_a_masked,
        )

        data[self.activescanname]["measurement"][availname2] = datas2
        data[self.activescanname]["measurement"][availname2]["configuration"] = (
            config_snapshot.to_nxdict(role="integration", source="integration_save")
        )

        names_to_log += availname2

    error = self._saveIntegrationResult(data, f"the scan integration {names_to_log}")
    if error is not None:
        return error
    logger.info(f"stationary scan integrated and saved with name(s) {names_to_log}")
    return {"status": "success"}


def _repair_moment_plan(mask, row_gaps, col_gaps, repair, center_groups):
    """Snapshot repair geometry and prepare model-conditioned Poisson moments."""
    coverage = np.zeros_like(mask)
    for group in center_groups:
        for (x0, x1), (y0, y1) in group:
            coverage[y0:y1, x0:x1] = True
    plan = _roi_sum_accel.PixelRepairPlan(
        mask, row_gaps, col_gaps, repair.max_component_pixels,
        repair.max_span, repair.radius, repair.min_valid_neighbors,
        roi_covariance=True, covariance_region=coverage,
    )
    metadata = plan.configuration()
    if metadata["unsupported_median_components"]:
        logger.warning(
            "%d median repair neighborhoods exceed the validated %d-donor "
            "uncertainty model. Intensities are preserved; uncertainties for "
            "affected ROIs are unavailable (NaN).",
            metadata["unsupported_median_components"], metadata["median_max_donors"],
        )
    return plan


def _prepare_rocking_worker(self, xylist, rois, *, frame_rois=None):
    try:
        image = self.fscan.get_raw_img(0)
    except Exception:
        logger.exception(
            "No image found in current scan.",
            extra={
                "title": "No image found in current scan",
                "description": "Cannot integrate scan: No image found in current scan.",  # noqa: E501
                "show_dialog": True,
                "dialog_level": logging.WARNING,
                "parent": self.owner,
            },
        )
        return {
            "status": "error",
            "message": "No image found in current scan",
            "traceback": traceback.format_exc(),
        }
    if not self.database.isOpen():
        logger.error(
            "Cannot integrate scan: No database available.",
            extra={
                "title": "Cannot integrate scan",
                "description": "Cannot integrate scan: No database available.",
                "show_dialog": True,
                "dialog_level": logging.WARNING,
                "parent": self.owner,
            },
        )
        raise ValueError("No database available")
    dc = self.ubcalc.detectorCal

    imgmask = None

    if self.scanSelector.useMaskBox.isChecked():
        imgmask = self.get_detector_mask(image.img.shape)
        if imgmask is None:
            # GUI-only: compatibility path for direct private helper calls.
            if logger_utils.get_logging_context() == "gui":
                btn = qt.QMessageBox.question(
                    self.owner,
                    "No mask available",
                    """No mask was selected with the masking tool.
    Do you want to continue without mask?""",
                )
                if btn != qt.QMessageBox.Yes:
                    return {
                        "status": "cancelled",
                        "message": "Reason: no mask selected",
                    }
            logger.warning("No mask was selected with the masking tool.")

    use_solid_angle = self.scanSelector.useSolidAngleBox.isChecked()
    use_polarization = self.scanSelector.usePolarizationBox.isChecked()
    pixel_polarization = use_polarization and _polarization_mode(self) == "pixel"
    corr = use_solid_angle or use_polarization
    mask = (
        np.array(imgmask, dtype=bool, order="C", copy=True)
        if imgmask is not None
        else np.zeros(image.img.shape, dtype=bool)
    )

    # One definition of the per-pixel factors, shared with the rocking
    # integration and the reciprocal-space reconstruction. It returns None
    # when neither correction is enabled, so that the reconstruction can
    # skip its multiplication; here the array of ones is required, because
    # the branch below that rebuilds it runs only under HAS_ACCEL and the
    # NumPy-only path would otherwise be handed None.
    C_arr = detector_corrections.pixel_factors(
        dc,
        solid_angle=use_solid_angle,
        polarization=pixel_polarization,
    )
    if C_arr is None:
        C_arr = np.ones(dc.detector.shape, dtype=np.float64)
    P_arr = detector_corrections.pixel_factors(dc, polarization=pixel_polarization)

    def fill_counters(image, pixelavail, key, bkgkey):
        """CLI-safe: sum one center ROI and its background ROIs."""

        cimg = image[key[::-1]]

        # !!!!!!!!!! add mask here  !!!!!!!!!
        croi = np.nansum(cimg)
        cpixel = np.nansum(pixelavail[key[::-1]])
        bgroi = 0.0
        bgpixel = 0.0
        for bg in bkgkey:
            bgimg = image[bg[::-1]]
            bgroi += np.nansum(bgimg)
            bgpixel += np.nansum(pixelavail[bg[::-1]])

        return (croi, cpixel, bgroi, bgpixel)

    background_image = self.background_image
    has_bg_img = False
    roioptions = self.scanSelector.roioptions.get_parameters()
    use_fitted_background = bool(roioptions.get("fitted_background", False))
    fitted_background_order = int(roioptions.get("fitted_background_order", 1))
    if use_fitted_background and not HAS_ACCEL:
        logger.warning(
            "Fitted local background requires the compiled ROI accelerator; "
            "using summed background ROIs instead."
        )
    repair_enabled = False
    roi_lists_accel = None
    if HAS_ACCEL:
        repair_enabled, repair, row_gaps, col_gaps = self._repair_config_for_image(
            image.img.shape
        )
        repair_plan = None
        if corr:
            C_arr = np.ascontiguousarray(C_arr, dtype=np.float64)
        else:
            C_arr = np.ones(image.img.shape, dtype=np.float64)
        if not repair_enabled:
            C_arr[mask] = np.nan

        roi_lists_accel = []
        for roiname in ["center", "left", "right", "top", "bottom"]:
            roi_list = []
            for r in rois[roiname]:
                roi_list.append(
                    np.array([[r[0].start, r[0].stop], [r[1].start, r[1].stop]])
                )
            roi_list = np.ascontiguousarray(np.stack(roi_list), dtype=np.int64)
            roi_lists_accel.append(roi_list)
        if repair_enabled:
            repair_plan = _repair_moment_plan(
                mask, row_gaps, col_gaps, repair,
                (frame[0] for frame in frame_rois) if frame_rois is not None
                else [roi_lists_accel[0]],
            )
        if background_image is not None and background_image.shape == image.img.shape:
            if use_fitted_background:
                logger.warning(
                    "Fitted local background is ignored when a background "
                    "image is selected."
                )
            bg = background_image.astype(np.float64, order="C", copy=True)
            bg[mask] = np.nan
            has_bg_img = True

            def sumImage(i):
                """CLI-safe worker: read and integrate one image with background."""
                image = self.fscan.get_raw_img(i).img.astype(
                    np.float64, order="C", copy=True
                )  # unlocks gil during file read

                all_counters = np.zeros(
                    (roi_lists_accel[0].shape[0],) + (4,), dtype=np.float64
                )  # need gil for python object creation
                Carr_counters = np.zeros(
                    (roi_lists_accel[0].shape[0],) + (4,), dtype=np.float64
                )  # need gil for python object creation
                BgImg_counters = np.zeros(
                    (roi_lists_accel[0].shape[0],) + (4,), dtype=np.float64
                )  # need gil for python object creation
                moment_counters = (
                    np.zeros_like(all_counters) if repair_enabled else None
                )
                if repair_enabled:
                    _roi_sum_accel.processImage_repair_bg_Carr(
                        image,
                        bg,
                        mask,
                        C_arr,
                        *(roi_lists_accel if frame_rois is None else frame_rois[i]),
                        row_gaps,
                        col_gaps,
                        all_counters,
                        Carr_counters,
                        BgImg_counters,
                        repair.max_component_pixels,
                        repair.max_span,
                        repair.radius,
                        repair.min_valid_neighbors,
                        moments=moment_counters,
                        plan=repair_plan,
                    )  # compiled accelerator releases the GIL
                else:
                    _roi_sum_accel.processImage_bg_Carr(
                        image,
                        bg,
                        mask,
                        C_arr,
                        *(roi_lists_accel if frame_rois is None else frame_rois[i]),
                        all_counters,
                        Carr_counters,
                        BgImg_counters,
                    )  # compiled accelerator releases the GIL
                if repair_enabled:
                    return (all_counters, Carr_counters, BgImg_counters,
                            moment_counters)
                return all_counters, Carr_counters, BgImg_counters
        else:
            fit_plan = (
                _roi_sum_accel.PolynomialBackgroundPlan(
                    mask, *roi_lists_accel, fitted_background_order,
                    repair_plan=repair_plan,
                )
                if use_fitted_background and frame_rois is None else None
            )

            def sumImage(i):
                """CLI-safe worker: read and integrate one image."""
                image = self.fscan.get_raw_img(i).img.astype(
                    np.float64, order="C", copy=True
                )  # unlocks gil during file read

                Carr_counters = np.zeros(
                    (roi_lists_accel[0].shape[0],) + (4,), dtype=np.float64
                )  # need gil for python object creation
                all_counters = np.zeros(
                    (roi_lists_accel[0].shape[0],) + (4,), dtype=np.float64
                )  # need gil for python object creation
                moment_counters = (
                    np.empty_like(all_counters)
                    if use_fitted_background or repair_enabled else None
                )
                if fit_plan is not None:
                    fit_plan.process(
                        image, C_arr, all_counters, Carr_counters, moment_counters
                    )
                elif use_fitted_background:
                    _roi_sum_accel.processImage_polybg_Carr(
                        image,
                        mask,
                        C_arr,
                        *(roi_lists_accel if frame_rois is None else frame_rois[i]),
                        all_counters,
                        Carr_counters,
                        fitted_background_order,
                        moments=moment_counters,
                        repair_plan=repair_plan,
                    )  # compiled accelerator releases the GIL
                elif repair_enabled:
                    _roi_sum_accel.processImage_repair_Carr(
                        image,
                        mask,
                        C_arr,
                        *(roi_lists_accel if frame_rois is None else frame_rois[i]),
                        row_gaps,
                        col_gaps,
                        all_counters,
                        Carr_counters,
                        repair.max_component_pixels,
                        repair.max_span,
                        repair.radius,
                        repair.min_valid_neighbors,
                        moments=moment_counters,
                        plan=repair_plan,
                    )  # compiled accelerator releases the GIL
                else:
                    _roi_sum_accel.processImage_Carr(
                        image,
                        mask,
                        C_arr,
                        *(roi_lists_accel if frame_rois is None else frame_rois[i]),
                        all_counters,
                        Carr_counters,
                    )  # compiled accelerator releases the GIL
                if moment_counters is not None:
                    return (all_counters, Carr_counters,
                            np.zeros_like(all_counters), moment_counters)
                return all_counters, Carr_counters

    else:
        has_bg_img = (
            background_image is not None and background_image.shape == image.img.shape
        )

        def sumImage(i):
            """CLI-safe worker: read and integrate one image without acceleration."""  # noqa: E501
            image = self.fscan.get_raw_img(i).img.astype(
                np.float64, order="C", copy=True
            )
            if imgmask is not None:
                image[imgmask] = np.nan
                pixelavail = (~imgmask).astype(np.float64)
            else:
                pixelavail = np.ones_like(image)

            # Keep raw counts and correction factors separate, matching
            # the accelerated path.  Applying C_arr to image here would
            # corrupt the Poisson counts used for error propagation.
            all_counters = np.zeros((xylist.shape[0], 4), dtype=np.float64)
            Carr_counters = np.zeros_like(all_counters)
            correction_image = C_arr.copy()
            if imgmask is not None:
                correction_image[imgmask] = np.nan

            if has_bg_img:
                background = background_image.astype(np.float64, order="C", copy=True)
                if imgmask is not None:
                    background[imgmask] = np.nan
                BgImg_counters = np.zeros_like(all_counters)

            for crnr in range(xylist.shape[0]):
                # set ROI (moved to rocking-function)

                # get roi
                key = (
                    rois["center"][crnr]
                    if frame_rois is None
                    else _rectangle_key(frame_rois[i][0][crnr])
                )
                bgkey = [
                    rois["left"][crnr],
                    rois["right"][crnr],
                    rois["top"][crnr],
                    rois["bottom"][crnr],
                ]
                if frame_rois is not None:
                    bgkey = [_rectangle_key(array[crnr]) for array in frame_rois[i][1:]]
                # fill counters
                all_counters[crnr] = fill_counters(image, pixelavail, key, bgkey)
                Carr_counters[crnr] = fill_counters(
                    correction_image, pixelavail, key, bgkey
                )
                if has_bg_img:
                    BgImg_counters[crnr] = fill_counters(
                        background, pixelavail, key, bgkey
                    )

            if has_bg_img:
                return all_counters, Carr_counters, BgImg_counters
            return all_counters, Carr_counters

    polarization_count = _prepare_polarization_counter(
        P_arr, mask, repair if repair_enabled else None,
        row_gaps if repair_enabled else None, col_gaps if repair_enabled else None,
    )
    if frame_rois is not None:
        image_worker = sumImage

        def sumImage(i):
            """Integrate all stationary lines and their polarization together."""
            result = image_worker(i)
            polarization = np.zeros_like(result[0])
            for crnr in range(xylist.shape[0]):
                polarization[crnr] = polarization_count(
                    _rectangle_key(frame_rois[i][0][crnr]),
                    [_rectangle_key(array[crnr]) for array in frame_rois[i][1:]],
                )
            return (*result, polarization)

        sumImage.frame_shape = image.img.shape
        return sumImage, None, None
    # Fixed rocking ROIs share these factors across all frames.
    polarization_counters = np.array([
        polarization_count(rois["center"][crnr], [
            rois[name][crnr] for name in ("left", "right", "top", "bottom")
        ]) for crnr in range(xylist.shape[0])
    ])
    P_croi = integration_corrections.roi_mean_correction(
        polarization_counters[:, 0], polarization_counters[:, 1]
    )
    P_bgroi = integration_corrections.roi_mean_correction(
        polarization_counters[:, 2], polarization_counters[:, 3]
    )

    sumImage.roi_uncertainty_model = (
        "median_poisson_neighborhood_plugin_v1" if repair_enabled
        else "linear_poisson_covariance_v1" if use_fitted_background else None
    )
    return sumImage, P_croi, P_bgroi


def _rocking_center_array(rois):
    center = rois["center"]
    if isinstance(center, np.ndarray):
        return center
    return np.asarray([
        ((x.start, x.stop), (y.start, y.stop)) for x, y in center
    ], dtype=np.int64).reshape(-1, 2, 2)


def _rocking_roi_edges(center):
    return dict(x_start=center[:, 0, 0], x_stop=center[:, 0, 1],
                y_start=center[:, 1, 0], y_stop=center[:, 1, 1])


def _rocking_peak_fields(refldict, roi_count):
    fields = {}
    if "angles" in refldict:
        for column, key in enumerate(("alpha", "delta", "gamma", "omega",
                                      "chi", "phi")):
            fields[key + "_pk"] = np.rad2deg(refldict["angles"][:, column])
        fields["theta_pk"] = -fields["omega_pk"]
        if "s_masked" in refldict:
            fields["s"] = np.asarray(refldict["s_masked"])
            if "H_1" in refldict:
                fields["H_0"] = np.broadcast_to(refldict["H_0"], (roi_count, 3))
                fields["H_1"] = np.broadcast_to(refldict["H_1"], (roi_count, 3))
                fields["HKL_pk"] = fields["H_0"] + fields["s"][:, None] * fields["H_1"]
            else:
                fields["HKL_pk"] = np.asarray(refldict["hkl_masked"])
    return fields


def _assemble_rocking_tile(
    self,
    xylist,
    rois,
    hkl_del_gam,
    refldict,
    name,
    counters,
    P_croi,
    P_bgroi,
    *,
    row_offset=0,
    frame_ids=None,
):
    """Construct existing output quantities for a bounded group of curves."""
    dc = self.ubcalc.detectorCal
    options = self.scanSelector.get_integration_options()
    use_polarization = options["polarization"]
    corr = options["solid_angle"] or use_polarization
    center = _rocking_center_array(rois)
    rocking_roi_edges = _rocking_roi_edges(center)
    croi1_all = counters[0]
    cpixel1_all = counters[1]
    bgroi1_all = counters[2]
    bgpixel1_all = counters[3]
    Corr_croi1_all = counters[4]
    Corr_cpixel1_all = counters[5]
    Corr_bgroi1_all = counters[6]
    Corr_bgpixel1_all = counters[7]
    bgimg_croi1_all = counters[8]
    bgimg_cpixel1_all = counters[9]
    bgimg_bgroi1_all = counters[10]
    bgimg_bgpixel1_all = counters[11]
    roi_moments = counters[12:16] if len(counters) >= 16 else None
    nominal_rocking_pixels = np.prod(center[:, :, 1] - center[:, :, 0], axis=1)
    _warn_masked_peak_scaling(
        cpixel1_all,
        np.broadcast_to(nominal_rocking_pixels, cpixel1_all.shape),
        "Rocking extraction",
    )

    frame_count, roi_count = croi1_all.shape
    mu, om = self.getMuOm()
    gamma_arm, delta_arm = self.getArmAngles()
    full_count = len(self.fscan) if frame_ids is not None else frame_count
    selection = slice(None) if frame_ids is None else frame_ids
    mu = np.broadcast_to(np.asarray(mu), (full_count,))[selection]
    om = np.broadcast_to(np.asarray(om), (full_count,))[selection]
    gamma_arm = np.broadcast_to(gamma_arm, (full_count,))[selection]
    delta_arm = np.broadcast_to(delta_arm, (full_count,))[selection]
    fields = {
        "@NX_class": "NXcollection", "@default": "croibg",
        "@orgui_meta": "roi rocking",
        **{key: np.broadcast_to(value, (roi_count, frame_count))
           for key, value in _rocking_angles_deg(mu, om).items()},
        "chi": np.broadcast_to(np.atleast_1d(np.rad2deg(self.ubcalc.chi)),
                               (roi_count, np.size(self.ubcalc.chi))),
        "phi": np.broadcast_to(np.atleast_1d(np.rad2deg(self.ubcalc.phi)),
                               (roi_count, np.size(self.ubcalc.phi))),
        "delta": np.rad2deg(hkl_del_gam[:, :, 3]),
        "gamma": np.rad2deg(hkl_del_gam[:, :, 4]),
        "h": hkl_del_gam[:, :, 0], "k": hkl_del_gam[:, :, 1],
        "l": hkl_del_gam[:, :, 2], "axis": hkl_del_gam[:, :, 5],
        "croi": croi1_all.T, "croi_pix": cpixel1_all.T,
        "bgroi": bgroi1_all.T, "bgroi_pix": bgpixel1_all.T,
        "Cfactors_croi": Corr_croi1_all.T, "Cfactors_bgroi": Corr_bgroi1_all.T,
        "bgimg_croi": bgimg_croi1_all.T, "bgimg_bgroi": bgimg_bgroi1_all.T,
        "x": np.asarray(xylist)[:, 0], "y": np.asarray(xylist)[:, 1],
        "vsize": rocking_roi_edges["y_stop"] - rocking_roi_edges["y_start"],
        "hsize": rocking_roi_edges["x_stop"] - rocking_roi_edges["x_start"],
        **_rocking_arm_snapshot(gamma_arm, delta_arm, (roi_count, frame_count)),
    }
    for key in ("croibg", "croibg_errors", "ctr_croibg", "ctr_croibg_errors",
                "Cfactor_croi", "Cfactor_bgroi", "Pfactor_croi", "Pfactor_bgroi"):
        fields[key] = np.empty((roi_count, frame_count))
    if roi_moments is not None:
        for key, values in zip(
            ("croi_variance", "bgroi_variance", "croi_bgroi_covariance",
             "raw_croibg_variance"), roi_moments
        ):
            fields[key] = values.T
    fields.update(_rocking_peak_fields(refldict, roi_count))
    croibg1_bgimg_a = croibg1_bgimg_err_a = None
    arm_factors = None
    if use_polarization and hasattr(dc, "armAtReference"):
        arm_factors = detector_corrections.rocking_polarization_factors(
            dc, fields["y"], fields["x"], fields["vsize"], fields["hsize"],
            mu, gamma_arm, delta_arm, center=_polarization_mode(self) == "center",
        )
    for d in range(croi1_all.shape[1]):
        if frame_ids is not None:
            croibg1_bgimg_a = croibg1_bgimg_err_a = None
        roi_size = nominal_rocking_pixels[d]

        hkl_del_gam_1 = hkl_del_gam[d]

        croi1_a = croi1_all[..., d]
        cpixel1_a = cpixel1_all[..., d]
        bgroi1_a = bgroi1_all[..., d]
        bgpixel1_a = bgpixel1_all[..., d]

        Corr_croi1_a = Corr_croi1_all[..., d]
        Corr_cpixel1_a = Corr_cpixel1_all[..., d]
        # NOTE: Corr_bgroi1_a is stored as Cfactors_bgroi but is not applied.
        # The background is corrected with the center ROI's mean factor; see
        # the audit note in the changelog.
        Corr_bgroi1_a = Corr_bgroi1_all[..., d]

        bgimg_croi1_a = bgimg_croi1_all[..., d]
        bgimg_cpixel1_a = bgimg_cpixel1_all[..., d]
        bgimg_bgroi1_a = bgimg_bgroi1_all[..., d]
        bgimg_bgpixel1_a = bgimg_bgpixel1_all[..., d]

        # Mean correction over the valid pixels of the center ROI; see
        # the stationary path for why the ROI area must not appear here.
        Corr1 = integration_corrections.roi_mean_correction(
            Corr_croi1_a, Corr_cpixel1_a
        )

        if np.any(
            bgimg_cpixel1_a
        ):  # assume the background image has no errors (would need a separate error image for that)  # noqa: E501
            bgimg_croi1_norm = bgimg_croi1_a * (cpixel1_a / bgimg_cpixel1_a)
            if np.any(bgpixel1_a):
                bgimg_bgroi1_norm = bgimg_bgroi1_a * (bgpixel1_a / bgimg_bgpixel1_a)

                # method 1: simply subtract bg image from data and then subtract the remaining background  # noqa: E501
                croibg1_a = (
                    (croi1_a - bgimg_croi1_norm)
                    - (cpixel1_a / bgpixel1_a) * (bgroi1_a - bgimg_bgroi1_norm)
                ) * (roi_size / cpixel1_a)
                croibg1_err_a = np.sqrt(
                    croi1_a + ((cpixel1_a / bgpixel1_a) ** 2) * bgroi1_a
                ) * (roi_size / cpixel1_a)

                # method 2: scale bg image croi and subtract scaled bg image croi. Use ratio of bgroi of image and bg image as scale factor.  # noqa: E501
                factor = bgroi1_a / bgimg_bgroi1_norm
                croibg1_bgimg_a = (croi1_a - factor * bgimg_croi1_norm) * (
                    roi_size / cpixel1_a
                )
                # NOTE: this error term reuses the unscaled method-1 formula and
                # does not propagate `factor`. It is only exact when the
                # background image is spatially flat across both the center and
                # background ROI footprints; for a structured background image it
                # underestimates or overestimates the true error.
                croibg1_bgimg_err_a = np.sqrt(
                    croi1_a + ((cpixel1_a / bgpixel1_a) ** 2) * bgroi1_a
                ) * (roi_size / cpixel1_a)

            else:  # not possible if no bgroi is set.
                croibg1_a = (croi1_a - bgimg_croi1_norm) * (roi_size / cpixel1_a)
                croibg1_err_a = np.sqrt(croi1_a) * (roi_size / cpixel1_a)

        else:  # no background image
            if np.any(bgpixel1_a):
                croibg1_a = (croi1_a - (cpixel1_a / bgpixel1_a) * bgroi1_a) * (
                    roi_size / cpixel1_a
                )
                croibg1_err_a = np.sqrt(
                    croi1_a + ((cpixel1_a / bgpixel1_a) ** 2) * bgroi1_a
                ) * (roi_size / cpixel1_a)
            else:
                croibg1_a = croi1_a * (roi_size / cpixel1_a)
                croibg1_err_a = np.sqrt(croi1_a) * (roi_size / cpixel1_a)

        if roi_moments is not None:
            ratio = integration_corrections.roi_mean_correction(
                cpixel1_a, bgpixel1_a
            )
            variance = roi_difference_variance(
                roi_moments[0][:, d], roi_moments[1][:, d],
                roi_moments[2][:, d], ratio,
            )
            area_scale = np.divide(
                roi_size, cpixel1_a, out=np.full_like(cpixel1_a, np.nan),
                where=cpixel1_a > 0,
            )
            croibg1_err_a = np.sqrt(variance) * area_scale
            if croibg1_bgimg_err_a is not None:
                ratio = integration_corrections.roi_mean_correction(
                    bgimg_croi1_norm, bgimg_bgroi1_norm
                )
                croibg1_bgimg_err_a = np.sqrt(roi_difference_variance(
                    roi_moments[0][:, d], roi_moments[1][:, d],
                    roi_moments[2][:, d], ratio,
                )) * area_scale

        base_croibg1 = np.asarray(croibg1_a, dtype=np.float64).copy()
        base_croibg1_err = np.asarray(croibg1_err_a, dtype=np.float64).copy()
        if arm_factors is not None:
            pol_arm1 = arm_factors[d]
        elif use_polarization:
            # Third-party detector adapters may expose only the scalar API.
            # Corr1 carries the polarization of the calibrated geometry;
            # move it onto the arm position of each frame (finding F5).
            # Exactly 1 for a detector whose arm does not move.
            arm_factor = self._polarizationArmFactor if frame_ids is None else (
                lambda *args: _polarization_arm_factor(
                    self, *args, arm_angles=(gamma_arm, delta_arm)
                )
            )
            pol_arm1 = arm_factor(
                dc,
                xylist[d][1],
                xylist[d][0],
                fields["vsize"][d],
                fields["hsize"][d],
                mu,
            )
        else:
            pol_arm1 = 1.0

        (
            croibg1_a,
            croibg1_err_a,
            ctr_croibg1_a,
            ctr_croibg1_err_a,
        ) = integration_corrections.pixel_correction_branches(
            base_croibg1,
            base_croibg1_err,
            Corr1,
            P_croi[d],
            pol_arm1,
        )
        combined_croi_factor = Corr1 * pol_arm1
        combined_bgroi_factor = (
            integration_corrections.roi_mean_correction(
                Corr_bgroi1_a, Corr_bgpixel1_all[..., d]
            )
            * pol_arm1
        )
        polarization_croi_factor = P_croi[d] * pol_arm1
        polarization_bgroi_factor = P_bgroi[d] * pol_arm1
        if croibg1_bgimg_a is not None:
            croibg1_bgimg_a = croibg1_bgimg_a * combined_croi_factor
            croibg1_bgimg_err_a = croibg1_bgimg_err_a * combined_croi_factor

        for key, values in (
            ("croibg", croibg1_a), ("croibg_errors", croibg1_err_a),
            ("ctr_croibg", ctr_croibg1_a), ("ctr_croibg_errors", ctr_croibg1_err_a),
            ("Cfactor_croi", combined_croi_factor),
            ("Cfactor_bgroi", combined_bgroi_factor),
            ("Pfactor_croi", polarization_croi_factor),
            ("Pfactor_bgroi", polarization_bgroi_factor),
        ):
            fields[key][d] = values
        if croibg1_bgimg_a is not None:
            for key, values in (("croibg_bgimg", croibg1_bgimg_a),
                                ("croibg_bgimg_errors", croibg1_bgimg_err_a)):
                if key not in fields:
                    fields[key] = np.zeros((roi_count, frame_count))
                fields[key][d] = values
        if frame_ids is None and len(self.integrdataPlot.getAllCurves()) < 30:
            valid = np.isfinite(croibg1_a)
            if np.any(valid) and np.ptp(croibg1_a[valid]) > 0:
                self.integrdataPlot.addCurve(
                    hkl_del_gam_1[:, 5][valid], croibg1_a[valid],
                    legend=f"{self.activescanname}_rocking_{row_offset + d}",
                    xlabel=f"trajectory/{self.fscan.axisname}",
                    ylabel="counters/croibg", yerror=croibg1_err_a[valid],
                )
    if frame_ids is not None:
        return fields
    rois = fields
    config_snapshot = self.config_snapshot
    result = {
        "@NX_class": "NXentry", "@default": "rois", "@orgui_meta": "rocking",
        "configuration": config_snapshot.to_nxdict(
            role="integration", source="integration_save"
        ),
        "rois": rois,
    }
    frame_policy = _rocking_curve_policy(self, np.deg2rad(rois["alpha"]))
    result[CURVE_CORRECTIONS_GROUP] = _rocking_curve_record(
        self, rois, rocking_roi_edges, frame_policy, roi_moments is not None, corr
    )
    return result


def _rocking_curve_policy(self, alpha):
    """Resolve normalization and footprint using original scan measurements."""
    config_snapshot = self.config_snapshot
    options = self.scanSelector.get_integration_options()
    beam_profile = sample_length = None
    if options["footprint"]:
        footprint_dialog = self.scanSelector.correctionsDialog.footprintOptions_shared()
        beam_profile = footprint_dialog.beamProfile()
        sample_length = footprint_dialog.sampleLength()
    frame_policy = _frame_policy_with_progress(
        self,
        self.fscan,
        config_snapshot.corrections,
        alpha.shape[-1],
        use_normalization=options["normalization"],
        use_illumination=options["footprint"],
        alpha=alpha,
        beam_profile=beam_profile,
        sample_length=sample_length,
    )
    return frame_policy


def _rocking_curve_record(self, rois, rocking_roi_edges, frame_policy, moments, corr):
    """Construct the shared versioned contract for dense and sparse curves."""
    config_snapshot = self.config_snapshot
    versioned_policy = frame_policy.new_contract or bool(
        frame_policy.interception_provenance
    )
    profile_provenance = _curve_profile_provenance(config_snapshot.corrections)
    profile_provenance.update(frame_policy.interception_provenance)
    profile_provenance.update(
        {
            "wavelength_angstrom": config_snapshot.ub_calculator.getLambda(),
            "unitcell_area_angstrom2": config_snapshot.unit_cell.uc_area,
            "detector_efficiency_assumed": 1.0,
            "external_transmission_assumed": 1.0,
        }
    )
    # The preserved ``rois`` group remains legacy-compatible. An explicit
    # primary-monitor/total-flux setup activates the sibling framewise
    # contract; its Q/H arrays are applied by the rocking reducer before
    # angular aggregation.
    curve_record = CurveCorrectionRecord(
        algorithm=(
            ("shape_interception_total_flux_v1" if frame_policy.interception_provenance
             else "framewise_ctr_total_flux_v1")
            if frame_policy.new_contract
            else ("shape_interception_legacy_v1" if versioned_policy
                  else "legacy_rocking_roi_v2")
        ),
        output_quantity=(
            "rocking_ctr_photon_curve"
            if frame_policy.new_contract
            else ("rocking_shape_density_curve" if versioned_policy
                  else "rocking_roi_curve")
        ),
        scale_convention=(
            frame_policy.scale_convention
            if versioned_policy
            else "legacy_unnormalized"
        ),
        normalization_status=(
            frame_policy.normalization_status
            if versioned_policy
            else "not_applied"
        ),
        illumination_status=(
            frame_policy.illumination_status
            if versioned_policy
            else "not_applied"
        ),
        pixel_correction_status=("applied" if corr else "not_applied"),
        normalization_divisor=(
            frame_policy.normalization_divisor if versioned_policy else None
        ),
        normalization_unit=(
            frame_policy.normalization_unit if versioned_policy else None
        ),
        normalization_components=(
            frame_policy.normalization_components if versioned_policy else ()
        ),
        illumination_divisor=(
            frame_policy.illumination_divisor if versioned_policy else None
        ),
        illumination_convention=(
            frame_policy.illumination_convention if versioned_policy else None
        ),
        vertical_intercepted_fraction=(
            frame_policy.vertical_intercepted_fraction
            if versioned_policy
            else None
        ),
        horizontal_intercepted_fraction=(
            frame_policy.horizontal_intercepted_fraction
            if versioned_policy
            else None
        ),
        intercepted_fraction=(
            frame_policy.intercepted_fraction if versioned_policy else None
        ),
        alpha=np.deg2rad(rois["alpha"]) if "alpha" in rois else None,
        base_croi=rois.get("croi"),
        base_croi_variance=rois.get("croi_variance", rois.get("croi")),
        base_bgroi=rois.get("bgroi"),
        base_bgroi_variance=rois.get("bgroi_variance", rois.get("bgroi")),
        base_croi_bgroi_covariance=rois.get("croi_bgroi_covariance"),
        roi_uncertainty_model=(
            self._roi_uncertainty_model if moments else None
        ),
        base_croibg=rois.get("ctr_croibg"),
        base_croibg_variance=(np.square(rois["ctr_croibg_errors"])
                              if "ctr_croibg_errors" in rois else None),
        combined_croi_factor=rois.get("Cfactor_croi"),
        combined_bgroi_factor=rois.get("Cfactor_bgroi"),
        polarization_croi_factor=rois.get("Pfactor_croi"),
        polarization_bgroi_factor=rois.get("Pfactor_bgroi"),
        gamma_arm=rois.get("gamma_arm"),
        delta_arm=rois.get("delta_arm"),
        roi_x=rois.get("x"),
        roi_y=rois.get("y"),
        roi_width=rois.get("hsize"),
        roi_height=rois.get("vsize"),
        roi_x_start=rocking_roi_edges.get("x_start"),
        roi_x_stop=rocking_roi_edges.get("x_stop"),
        roi_y_start=rocking_roi_edges.get("y_start"),
        roi_y_stop=rocking_roi_edges.get("y_stop"),
        profile_provenance=profile_provenance,
    )
    return curve_correction_record_to_nxdict(curve_record)


def fixed_roi_geometry(self, xy, **kwargs):
    """Calculate hkl, detector angles, and pixel metadata for fixed ROIs.

    :param xy:
        ROI center coordinates in detector pixels.
    :keyword frame_ids:
        Optional vector of source frame indices, in the desired output order.
        Acquisition angles, detector arms and scan coordinates all use this
        same selection.
    :returns:
        Array of shape (ROI, frame, 6): h, k, l in r.l.u., delta and
        gamma in radians, and the source scan axis.
    :rtype: numpy.ndarray

    .. note::
       CLI-safe when scan and UB state are loaded.
    """
    if self.fscan is None:
        raise Exception("No scan loaded!")
    mu, om = self.getMuOm()

    if "mask" in kwargs:
        mask = kwargs["mask"]
        xy = xy[mask]

    source_count = len(self.fscan)
    frame_ids = kwargs.get("frame_ids")
    selection = slice(None)
    if frame_ids is not None:
        selection = np.asarray(frame_ids)
        if (selection.ndim != 1 or (selection.size and selection.dtype.kind not in "iu")
                or np.any(selection < 0) or np.any(selection >= source_count)):
            raise ValueError("Expected valid source frame indices")
        selection = selection.astype(np.intp, copy=False)
        if not selection.size:
            return np.empty((len(xy), 0, 6), dtype=np.float64)
    mu_frames = np.broadcast_to(np.asarray(mu, dtype=np.float64), (source_count,))
    mu_frames = mu_frames[selection]
    om = np.broadcast_to(np.asarray(om), (source_count,))[selection]
    axis = np.broadcast_to(self.fscan.axis, (source_count,))[selection]
    xy = np.asarray(xy)
    result = np.empty((len(xy), len(om), 6), dtype=np.float64)
    if not result.size:
        return result
    if hasattr(self, "getArmAngles") and self.getArmAngles is not None:
        gamma_arm, delta_arm = self.getArmAngles()
        gamma_arm = np.broadcast_to(gamma_arm, (source_count,))[selection]
        delta_arm = np.broadcast_to(delta_arm, (source_count,))[selection]
    else:
        # Older callers supplied only the group-to-frame mapping.
        gamma_arm, delta_arm = np.empty(source_count), np.empty(source_count)
        for indices, ga, da in self.armFrameGroups(source_count):
            gamma_arm[indices], delta_arm[indices] = ga, da
        gamma_arm, delta_arm = gamma_arm[selection], delta_arm[selection]
    chi, phi = self.ubcalc.chi, self.ubcalc.phi
    if np.size(chi) > 1:
        chi = np.broadcast_to(chi, (source_count,))[selection]
    if np.size(phi) > 1:
        phi = np.broadcast_to(phi, (source_count,))[selection]
    alpha = crystalAngles_singleArray(mu_frames, self.ubcalc.n)
    # Direct API callers can request the entire dense scan. Bound conversion
    # temporaries independently of its output size, just as the writer tiles do.
    tile_rows = max(1, 65536 // len(om))
    for begin in range(0, len(xy), tile_rows):
        part = slice(begin, begin + tile_rows)
        _fixed_roi_geometry_tile(self.ubcalc, result[part], xy[part], mu_frames,
                                 alpha, om, chi, phi, gamma_arm, delta_arm)
    result[..., 5] = axis
    return result


def _fixed_roi_geometry_tile(ubcalc, result, xy, mu, alpha, omega, chi, phi, ga, da):
    detector = ubcalc.detectorCal
    shape = result.shape[:2]
    if hasattr(detector, "surfaceAnglesPointFrames"):
        gamma, delta = detector.surfaceAnglesPointFrames(xy[:, 1], xy[:, 0], mu, ga, da)
        gamma = crystalAngles_singleArray(gamma.T, ubcalc.n)
        delta = delta.T
    else:
        # Custom detector calibrations can implement only the old API.
        positions, inverse = np.unique(
            np.column_stack((ga, da)), axis=0, return_inverse=True
        )
        gamma, delta, alpha = np.empty(shape), np.empty(shape), np.empty(shape)
        for group, (g, d) in enumerate(positions):
            take = inverse == group
            g_cr, d_cr, a_cr = detector.crystalAnglesPoint(
                xy[:, 1], xy[:, 0], mu[take, None], ubcalc.n, g, d
            )
            group_frames = np.count_nonzero(take)
            group_shape = (group_frames, len(xy))
            gamma[:, take] = np.broadcast_to(g_cr, group_shape).T
            delta[:, take] = np.broadcast_to(d_cr, group_shape).T
            a_cr = np.asarray(a_cr)
            if a_cr.shape == (group_frames,):
                a_cr = a_cr[:, None]
            alpha[:, take] = np.broadcast_to(a_cr, group_shape).T

    # anglesToHkl takes paired vectors. ROI-major order keeps each ROI's
    # acquisition frame and orientation aligned, including repeated selections.
    def frame_vector(values):
        return np.broadcast_to(values, shape).ravel()

    hkl = ubcalc.angles.anglesToHkl(
        frame_vector(alpha),
        delta.ravel(),
        gamma.ravel(),
        frame_vector(omega),
        frame_vector(chi) if np.size(chi) > 1 else chi,
        frame_vector(phi) if np.size(phi) > 1 else phi,
    )
    result[..., :3] = np.stack(hkl, axis=-1).reshape((*shape, 3))
    result[..., 3] = delta
    result[..., 4] = gamma
