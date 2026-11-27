"""Read scheduled detector frames and publish windowed rocking scans."""

from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from contextlib import ExitStack
from dataclasses import replace
from operator import index
from threading import Event
import logging
import traceback

import numpy as np

from .. import logger_utils
from . import _roi_sum_accel as accel, integration_corrections, scan_integration as si
from .rocking_geometry import rocking_repair_region
from .rocking_schedule import plan_rocking_memory, prepare_rocking_schedule
from .rocking_sparse_writer import _SparseRockingWriter, sparse_writer_memory_costs

logger = logging.getLogger(__name__)
_REGIONS = ("center", "left", "right", "top", "bottom")


def _rocking_chunk_frames(schedule):
    """Choose the frame extent of a single-ROI chunk from mean covered run length."""
    first, stop = schedule.first, schedule.stop
    total = int(schedule.frame_offsets[-1])
    if not total:
        return 1
    # A pair continues a run if the same circular rank was active on the
    # preceding source frame. A translated interval can cross the angle seam.
    n = len(schedule.roi_order)

    def overlap(shift):
        start = np.maximum(first[1:], first[:-1] + shift)
        end = np.minimum(stop[1:], stop[:-1] + shift)
        return int(np.maximum(end - start, 0).sum())

    runs = total - overlap(0) - overlap(n) - overlap(-n)
    mean_ceil = (total + runs - 1) // runs
    return min(len(first), 64, max(4, 1 << (mean_ceil - 1).bit_length()))


def _writer_cache_allowance(file, budget, line_count):
    """Budget HDF5 metadata, handles and filter scratch for this file."""
    saved = file.id.get_mdc_config()
    limit = min(saved.max_size, max(2**20, budget // 4))
    restore = None
    if limit < saved.max_size:
        config = file.id.get_mdc_config()
        config.min_size = min(config.min_size, limit)
        config.max_size = limit
        config.set_initial_size = 1
        config.initial_size = min(config.initial_size, limit)
        file.id.set_mdc_config(config)
        restore = saved
    # Raw dataset chunk caches are disabled. Allow separately for open
    # dataset handles and for the single collector's compression workspace.
    return max(
        limit, file.id.get_mdc_size()[2]
    ) + 2**20 + line_count * 96 * 1024, restore


def _rectangles(entry, shape):
    regions = entry.get("rectangles", entry.get("rois"))
    if isinstance(regions, dict):
        # Compatibility boundary for scripting clients supplying Python slices.
        # The GUI and numeric API pass contiguous rectangle arrays directly.
        def bounds(region):
            x, y = region
            if x.step not in (None, 1) or y.step not in (None, 1):
                raise ValueError("Rocking ROI slices must have unit stride")
            return x.indices(shape[1])[:2], y.indices(shape[0])[:2]

        regions = [[bounds(r) for r in regions[key]] for key in _REGIONS]
    a = np.asarray(regions)
    if a.shape != (5, len(entry["xy"]), 2, 2) or a.dtype.kind not in "iu":
        raise ValueError("Expected five integer pixel rectangles per ROI")
    start, stop = a[..., 0], a[..., 1]
    if np.any(start < 0) or np.any(start > stop) or np.any(stop > shape[::-1]):
        raise ValueError("Rocking rectangles must be clipped to the detector")
    return a.astype(np.int64, copy=False)


def _peak_angles(entries, axis, explicit, roi_count):
    """Validate every line before assigning predictions in detector-valid ROI order."""
    if explicit is None:
        centers = np.empty(roi_count, dtype=np.float64)
    else:
        centers = np.asarray(explicit, dtype=np.float64)
        if centers.shape != (roi_count,):
            raise ValueError(
                "Expected one predicted motor angle per detector-valid ROI"
            )
    start = 0
    for entry in entries:
        count = len(entry["xy"])
        part = slice(start, start + count)
        start += count
        reflections = entry.get("reflections") or {}
        angles = None
        if count and "angles" in reflections:
            angles = np.asarray(reflections["angles"])
            if angles.ndim != 2 or angles.shape[0] != count or angles.shape[1] < 6:
                raise ValueError(
                    f"Expected six reflection angles per ROI in {entry['name']}"
                )
        if explicit is not None:
            entry["peak_centers_deg"] = centers[part]
        elif entry.get("peak_centers_deg") is not None:
            values = np.asarray(entry["peak_centers_deg"])
            if values.shape != (count,):
                raise ValueError(
                    f"Expected one predicted motor angle per ROI in {entry['name']}"
                )
            centers[part] = values
        elif count:
            if angles is None:
                raise ValueError(
                    "Windowed fixed-pixel extraction requires peak_centers_deg"
                )
            centers[part] = np.rad2deg(-angles[:, 3] if axis == "th" else angles[:, 0])
    return centers


def _rectangle_sums(image, rectangles):
    # Integral image with exclusive upper/right pixel edges.
    height, width = image.shape
    sums = np.zeros((height + 1, width + 1), dtype=np.float64)
    interior = sums[1:, 1:]
    np.cumsum(image, axis=0, dtype=np.float64, out=interior)
    np.cumsum(interior, axis=1, out=interior)
    x0, x1 = rectangles[..., 0, 0], rectangles[..., 0, 1]
    y0, y1 = rectangles[..., 1, 0], rectangles[..., 1, 1]
    return sums[y1, x1] - sums[y0, x1] - sums[y1, x0] + sums[y0, x0]


def _polarization(rect, mask, factors, repair):
    valid = ~mask
    if factors is None:
        if mask.any():
            counts = _rectangle_sums(valid, rect)
        else:
            counts = np.prod(rect[..., 1] - rect[..., 0], axis=-1)
        return (counts[0] > 0).astype(float), (counts[1:].sum(axis=0) > 0).astype(float)
    valid &= np.isfinite(factors)
    counts = _rectangle_sums(valid, rect)
    sums = _rectangle_sums(np.where(valid, factors, 0.0), rect)
    if repair[0]:
        _, opts, row_gaps, col_gaps = repair
        repaired = np.zeros_like(mask)
        accel.repair_masked_pixels_inplace(
            np.ones(mask.shape),
            mask,
            row_gaps,
            col_gaps,
            repaired,
            opts.max_component_pixels,
            opts.max_span,
            opts.radius,
            opts.min_valid_neighbors,
        )
        valid |= repaired & np.isfinite(factors)
        counts[0] = _rectangle_sums(valid, rect[0])
        sums[0] = _rectangle_sums(np.where(valid, factors, 0.0), rect[0])
    mean = integration_corrections.roi_mean_correction
    return mean(sums[0], counts[0]), mean(sums[1:].sum(axis=0), counts[1:].sum(axis=0))


def _prepare_kernel(ctx, rect, schedule, budget, job_costs):
    shape = tuple(ctx.ubcalc.detectorCal.detector.shape)
    pixels = int(np.prod(shape))
    nr = rect.shape[1]
    settings = ctx.scanSelector.get_integration_options()
    requested_repair = ctx._repair_config_for_image(shape)
    use_fit = settings["advanced"].get("fitted_background", False)
    bg = ctx.background_image
    if bg is not None and bg.shape != shape:
        bg = None
    pixel_p = settings["polarization"] and si._polarization_mode(ctx) == "pixel"
    repair = requested_repair if requested_repair[0] else (False, None, None, None)
    if accel.ROI_ACCEL_BACKEND == "numpy" and use_fit:
        logger.warning(
            "Fitted local background requires C++; using summed background ROIs"
        )
        use_fit = False
    backend = (
        "cpp"
        if (repair[0] or use_fit) and accel.HAS_CPP_BACKEND
        else accel.ROI_ACCEL_BACKEND
    )
    if use_fit and bg is not None:
        logger.warning(
            "Using the selected background image in place of a fitted local background"
        )
    fit = (
        settings["advanced"].get("fitted_background_order", 1)
        if use_fit and bg is None
        else None
    )
    # Reserve space for conversion, prefix sums, calibration maps and numeric
    # geometry before materializing any detector-sized arrays.
    prepare = (
        pixels * (32 + 16 * bool(pixel_p) + 16 * bool(repair[0])) + 2 * rect.nbytes
    )
    if prepare + job_costs.shared_bytes + schedule.nbytes > budget:
        raise MemoryError("Detector and ROI preparation exceed the rocking RAM limit")
    mask = ctx.get_detector_mask(shape) if settings["mask"] else None
    mask = (
        np.zeros(shape, dtype=bool)
        if mask is None
        else np.ascontiguousarray(mask, dtype=bool)
    )
    prepare_peak = prepare + job_costs.shared_bytes + schedule.nbytes
    if backend == "cpp":
        _, opts, row_gaps, col_gaps = repair
        prepare_peak += accel.packed_roi_prepare_bytes(
            mask,
            len(schedule.roi_order),
            fitted=fit is not None,
            background=bg is not None,
            repair_radius=opts.radius if repair[0] else None,
            row_gaps=row_gaps,
            col_gaps=col_gaps,
            center_rectangles=rect[0],
        )
        if prepare_peak > budget:
            raise MemoryError(
                "Native ROI and repair preparation exceed the rocking RAM limit"
            )
    det = ctx.ubcalc.detectorCal
    corr = si.detector_corrections.pixel_factors(
        det, solid_angle=settings["solid_angle"], polarization=pixel_p
    )
    if corr is None:
        corr = np.ones(shape, dtype=np.float64)
    polar = si.detector_corrections.pixel_factors(det, polarization=pixel_p)
    p_center, p_bg = _polarization(rect, mask, polar, repair)
    del polar
    ordered = np.take(rect, schedule.roi_order, axis=1, mode="clip")
    repair_plan = None
    repair_bytes = 0
    if repair[0]:
        _, opts, rg, cg = repair
        repair_plan = accel.PixelRepairPlan(
            mask,
            rg,
            cg,
            opts.max_component_pixels,
            opts.max_span,
            opts.radius,
            opts.min_valid_neighbors,
            roi_covariance=True,
            covariance_region=rocking_repair_region(ordered[0], shape),
        )
        repair_bytes = repair_plan.configuration()["storage_bytes"]
    elif backend != "cpp":
        from ._roi_sum_packed_numpy import numpy_packed_roi_memory_costs

        estimate = numpy_packed_roi_memory_costs(
            *ordered, has_background=bg is not None
        )
        prepare = max(
            prepare,
            estimate.shared_bytes
            + estimate.prepare_bytes
            + ordered.nbytes
            + corr.nbytes,
        )
    if schedule.nbytes + job_costs.shared_bytes + prepare + repair_bytes > budget:
        raise MemoryError(
            "The prepared ROI and repair geometry exceed the rocking RAM limit"
        )
    plan = accel.make_packed_roi_plan(
        mask,
        corr,
        *ordered,
        background=bg,
        fit_order=fit,
        repair_plan=repair_plan,
        backend=backend,
    )
    # Backends can declare their peak live decode buffers, including the
    # returned image. Allow compressed input, integer pixels, native decoder
    # workspace and float64 output for ordinary file-based detector readers.
    estimate_decode = getattr(ctx.fscan, "estimate_rocking_decode_bytes", None)
    decode_bytes = (
        32 * pixels if estimate_decode is None else index(estimate_decode(shape))
    )
    if decode_bytes < 0:
        raise ValueError("The backend's decode workspace must be nonnegative")
    costs = replace(
        job_costs,
        shared_bytes=job_costs.shared_bytes
        + repair_bytes
        + plan.storage_bytes
        + nr * 16,
        prepare_bytes=max(prepare, job_costs.prepare_bytes),
        worker_bytes=plan.scratch_bytes
        + decode_bytes
        + 8 * pixels
        + 32 * schedule.max_active_rois,
        bytes_per_curve=1280 * len(ctx.fscan),
        finalize_bytes=job_costs.finalize_bytes
        + 512 * len(ctx.fscan)
        + (2**20 if settings["footprint"] else 0)
        + (si.detector_corrections.ROCKING_POLARIZATION_WORKSPACE_BYTES
           if settings["polarization"] else 0),
    )
    model = (
        "median_poisson_neighborhood_plugin_v1"
        if repair[0]
        else "linear_poisson_covariance_v1"
        if fit is not None
        else None
    )
    return plan, p_center, p_bg, costs, model, prepare_peak


def _extract_batch(pool, read, ids, workers, stop, finished):
    # Associate preallocated private scratch with a free slot, independent
    # of the thread the executor chooses for this frame.
    ids = iter(ids)
    pending = {}

    def submit(slot):
        frame = next(ids, None)
        if frame is not None and not stop.is_set():
            pending[pool.submit(read, int(frame), slot)] = slot

    try:
        for slot in range(workers):
            submit(slot)
        while pending:
            done, _ = wait(pending, return_when=FIRST_COMPLETED)
            for future in done:
                slot = pending.pop(future)
                future.result()
                finished()
                submit(slot)
    finally:
        for future in pending:
            future.cancel()


def _batches(ctx, schedule, kernel, plan, buffers, required, progress):
    """Yield a completed batch while workers fill a second reserved buffer."""
    scratch = [kernel.make_scratch() for _ in range(plan.workers)]
    shape = ctx.ubcalc.detectorCal.detector.shape
    converted = np.empty((plan.workers, *shape), dtype=np.float64)
    offsets = schedule.frame_offsets

    stop = Event()
    completed = 0

    def finished():
        nonlocal completed
        completed += 1  # Single dispatch thread.

    def fill(batch, pool):
        start = batch * plan.batch_width
        end = min(len(ctx.fscan), start + plan.batch_width)
        left, right = np.searchsorted(schedule.frame_ids, [start, end])
        ids = schedule.frame_ids[left:right]
        origin = 0 if plan.storage == "ram" else offsets[start]
        buffer = buffers[batch % len(buffers)]

        def read(frame, slot):
            image = np.asarray(ctx.fscan.get_raw_img(frame).img)
            if image.shape != tuple(shape):
                raise ValueError("Decoded image shape differs from calibrated detector")
            if image.dtype != np.float64 or not image.flags.c_contiguous:
                np.copyto(converted[slot], image)
                image = converted[slot]
            values = buffer[offsets[frame] - origin : offsets[frame + 1] - origin]
            kernel.sum_cyclic_into(
                image,
                schedule.first[frame],
                schedule.stop[frame],
                values,
                scratch[slot],
            )
            required[frame] = np.any(
                (values[:, 1] > 0) & np.isfinite(values[:, :4]).all(axis=1)
            )

        _extract_batch(pool, read, ids, plan.workers, stop, finished)
        return ids, buffer[offsets[start] - origin : offsets[end] - origin]

    batches = iter(range(len(plan.batch_starts)))
    with ThreadPoolExecutor(plan.workers) as pool, ThreadPoolExecutor(1) as dispatch:
        future = dispatch.submit(fill, next(batches), pool)
        try:
            while future is not None:
                while not future.done():
                    wait((future,), timeout=0.1)
                    progress.update(completed)
                    si._validate_context(ctx)
                    if progress.wasCanceled():
                        raise si.IntegrationCancelled()
                result = future.result()
                batch = next(batches, None)
                overlap = batch is not None and plan.buffer_count == 2
                future = dispatch.submit(fill, batch, pool) if overlap else None
                yield result
                if batch is not None and not overlap:
                    future = dispatch.submit(fill, batch, pool)
        finally:
            stop.set()


def _retained(schedule, buffers, entries, plan):
    valid = np.zeros(len(schedule.valid_peaks), dtype=bool)
    covered = np.zeros_like(valid)
    for start in plan.batch_starts:
        end = min(start + plan.batch_width, plan.frame_count)
        base, stop = schedule.frame_offsets[[start, end]]
        counts = np.diff(schedule.frame_offsets[start : end + 1])
        ranks = np.arange(stop - base)
        ranks += np.repeat(
            schedule.first[start:end] - (schedule.frame_offsets[start:end] - base),
            counts,
        )
        rows = schedule.roi_order[ranks % len(schedule.roi_order)]
        covered[rows] = True
        valid[rows[buffers[0, base:stop, 1] > 0]] = True
    start = 0
    retained = {}
    for entry in entries:
        end = start + len(entry["xy"])
        mask = covered[start:end]
        retained[entry["result_name"]] = (
            np.flatnonzero(valid[start:end] | ~mask)
            if np.any(mask)
            else np.empty(0, dtype=np.int64)
        )
        start = end
    return retained, covered, valid


def integrate_windowed_rocking(
    ctx, lines, width, explicit_centers, options, geometry_provider
):
    """Extract and publish scheduled ROI/frame pairs under a per-job RAM limit.

    :param width: Inclusive angular half-width in motor degrees.
    :param explicit_centers: Optional motor angles in degrees, in input ROI order.
    :returns: Job status, published paths and execution statistics.
    """
    writer = None
    cleanup = ExitStack()
    state = "failed"
    result = {}
    try:
        axis = ctx.fscan.axisname
        entries = si._rocking_result_names(ctx, lines)
        nr = sum(len(e["xy"]) for e in entries)
        centers = _peak_angles(entries, axis, explicit_centers, nr)
        budget = int(options.memory_mib * 2**20)
        schedule = prepare_rocking_schedule(
            ctx.fscan.axis, centers, width, axis=axis, budget_bytes=budget
        )
        nf = len(ctx.fscan)
        if schedule.first.size != nf:
            raise ValueError("Expected one measured motor angle per source frame")
        stats = dict(
            selected_frames=len(schedule.frame_ids),
            active_pairs=int(schedule.frame_offsets[-1]),
            invalid_motor_frames=int(np.count_nonzero(~schedule.valid_frames)),
            invalid_peak_centers=int(np.count_nonzero(~schedule.valid_peaks)),
        )
        if not stats["selected_frames"]:
            skipped = [e.get("id", e["name"]) for e in entries]
            return dict(
                status="no_coverage",
                paths=[],
                skipped_lines=skipped,
                no_coverage_lines=[
                    e.get("id", e["name"]) for e in entries if len(e["xy"])
                ],
                **stats,
            )
        ctx = replace(si._resolve_mask(ctx), _frame_policy_cache={})
        skip = [e.get("id", e["name"]) for e in entries if not len(e["xy"])]
        entries = [e for e in entries if len(e["xy"])]
        shape = ctx.ubcalc.detectorCal.detector.shape
        rect_bytes = 5 * nr * 4 * np.dtype(np.int64).itemsize
        if schedule.nbytes + 2 * rect_bytes > budget:
            raise MemoryError(
                "Collecting the line rectangles exceeds the rocking RAM limit"
            )
        file = ctx.database._requireOpenFile()
        library_bytes, restore_cache = _writer_cache_allowance(
            file, budget, len(entries)
        )
        if restore_cache is not None:

            def restore_file_cache():
                if file.id.valid:
                    file.id.set_mdc_config(restore_cache)

            cleanup.callback(restore_file_cache)
        for entry in entries:
            entry["rectangles"] = _rectangles(entry, shape)
            if "point_indices" not in entry:
                entry["point_indices"] = np.arange(len(entry["xy"]))
        rect = np.concatenate([e["rectangles"] for e in entries], axis=1)
        costs = sparse_writer_memory_costs(
            nf, nr, len(entries), hdf5_bytes=library_bytes
        )
        costs = replace(
            costs, shared_bytes=costs.shared_bytes + 2 * rect.nbytes + nf * 32
        )
        kernel, pc, pb, costs, model, prepare_peak = _prepare_kernel(
            ctx, rect, schedule, budget, costs
        )
        del rect
        chunk_frames = _rocking_chunk_frames(schedule)
        plan = plan_rocking_memory(
            schedule,
            budget_bytes=budget,
            costs=costs,
            storage=options.storage,
            frames=options.frames,
            curves=options.curves,
            workers=max(1, ctx.numberthreads)
            if getattr(ctx.fscan, "supports_concurrent_read", True)
            else 1,
            field_count=kernel.field_count,
            chunk_frames=chunk_frames,
        )
        # Preserve the selected worker/buffer plan. Share only when the
        # producer declares acquisition-wide values and the three exported
        # float64 vectors plus conversion workspace fit beside that plan.
        angle_bytes = nf * 32
        share_angles = (
            options.shared_angle_vds
            and isinstance(ctx.getMuOm, si._CapturedScanAngles)
            and ctx.getMuOm._shared
            and geometry_provider is None
            and all(e.get("geometry") is None for e in entries)
            and max(plan.extract_bytes, plan.write_bytes, plan.finalize_bytes)
            + angle_bytes <= budget
        )
        if share_angles:
            plan = replace(plan, extract_bytes=plan.extract_bytes + angle_bytes,
                           write_bytes=plan.write_bytes + angle_bytes,
                           finalize_bytes=plan.finalize_bytes + angle_bytes)
        stats.update(
            workers=plan.workers,
            storage=plan.storage,
            frame_batch=plan.batch_width,
            planned_peak_bytes=max(
                prepare_peak,
                plan.prepare_bytes,
                plan.extract_bytes,
                plan.write_bytes,
                plan.finalize_bytes,
            ),
        )
        ctx = replace(ctx, _roi_uncertainty_model=model)

        def open_writer(keep=None):
            nonlocal writer
            angles = ctx.getMuOm._shared_angles_deg(nf) if share_angles else None
            writer = _SparseRockingWriter(
                ctx.database,
                schedule,
                entries,
                half_width_deg=width,
                chunk_frames=256 if plan.storage == "ram" else chunk_frames,
                chunk_rows=32 if plan.storage == "ram" else 1,
                background=plan.field_count >= 12,
                moments=plan.field_count == 16,
                retained_rows=keep,
                shared_angles=angles,
                angle_mapping_budget_bytes=max(0, budget - plan.finalize_bytes),
            )
            cleanup.callback(lambda: writer.close(state))
            writer.group.attrs.update(
                frame_batch=plan.batch_width,
                curve_batch=plan.curve_tile,
                memory_mib=options.memory_mib,
                workers=plan.workers,
            )

        selected = len(schedule.frame_ids)
        finalize_offset = selected
        progress = logger_utils.create_progress_logger(
            ctx.owner, finalize_offset + nr, "Extracting rocking scan"
        )
        cleanup.callback(progress.finish)
        if plan.storage == "bounded":
            open_writer()
        required = np.zeros(nf, dtype=bool)
        completed = np.zeros(nf, dtype=bool)
        buffers = plan.allocate_buffers()
        batches = _batches(ctx, schedule, kernel, plan, buffers, required, progress)
        try:
            for ids, values in batches:
                si._validate_context(ctx)
                if len(ids):
                    if progress.wasCanceled():
                        raise si.IntegrationCancelled()
                    if writer is not None:
                        writer.write_packed(ids, values)
                    else:
                        completed[ids] = True
        finally:
            batches.close()
        del values, kernel
        if writer is None:
            keep, covered, valid = _retained(schedule, buffers, entries, plan)
            open_writer(keep)
            writer.use_packed_buffer(buffers[0], completed, covered, valid)
        del buffers
        writer.finish_extraction()
        ctx = replace(ctx, _interception_required_frames=required)
        metadata = si._rocking_scan_metadata(ctx)
        offset = 0
        no_coverage = []
        for e in entries:
            n = len(e["xy"])
            si._validate_context(ctx)
            if progress.wasCanceled():
                raise si.IntegrationCancelled()
            status = writer.line_status(e["result_name"])
            if status == "success":
                from .rocking_sparse_science import _finalize_sparse_rocking_line

                _finalize_sparse_rocking_line(
                    ctx,
                    writer,
                    e,
                    pc[offset : offset + n],
                    pb[offset : offset + n],
                    geometry_provider=geometry_provider,
                    curve_tile=plan.curve_tile,
                    scan_metadata=metadata,
                    progress=progress,
                    progress_offset=finalize_offset + offset,
                    write_buffer_bytes=(
                        budget - plan.finalize_bytes if plan.storage == "ram" else 0
                    ),
                )
            else:
                identifier = e.get("id", e["name"])
                skip.append(identifier)
                if status == "no_coverage":
                    no_coverage.append(identifier)
            offset += n
            progress.update(finalize_offset + offset)
        state = "complete"
        stats["planned_peak_bytes"] = max(
            stats["planned_peak_bytes"],
            plan.finalize_bytes + writer.line_write_peak_bytes,
        )
        result = dict(
            status="success" if writer.published else "error",
            paths=list(writer.published),
            skipped_lines=skip,
            no_coverage_lines=no_coverage,
            **stats,
        )
        if not writer.published:
            result["message"] = "All covered rocking ROIs are masked out"
    except si.IntegrationCancelled:
        state = "cancelled"
        result = dict(status=state, paths=list(writer.published) if writer else [])
    except Exception as err:
        logger.warning("Windowed rocking extraction aborted", exc_info=True)
        result = dict(
            status="error",
            message=str(err),
            traceback=traceback.format_exc(),
            paths=list(writer.published) if writer else [],
        )
    finally:
        try:
            cleanup.close()
        except Exception as err:
            logger.warning("Windowed rocking cleanup failed", exc_info=True)
            previous = result.get("message")
            result.update(
                status="error",
                message=f"{previous}; cleanup failed: {err}" if previous else str(err),
                traceback=traceback.format_exc(),
                paths=list(writer.published) if writer else [],
            )
    return result
