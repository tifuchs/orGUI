"""Scientific finalization of sparse rocking curves on the collector thread."""

import logging

import numpy as np

from . import scan_integration as science
from .ctr_extraction import (
    _roi_estimator_attributes, public_counter_names, public_extraction,
)
from .rocking_geometry import nearest_peak_frames

logger = logging.getLogger(__name__)


def _peak_frame_geometry(context, alpha_pk, theta_pk, *, include_incidence=False):
    """Resolve arms [rad] and optional measured incidence [deg] at the nearest frame."""
    size = len(context.fscan)
    mu, om = context.getMuOm()
    gamma, delta = (np.broadcast_to(a, (size,)) for a in context.getArmAngles())
    incidence = np.broadcast_to(np.rad2deg(mu), (size,))
    outputs = (gamma, delta, incidence) if include_incidence else (gamma, delta)
    axes = []
    if alpha_pk is not None:
        axes.append((incidence, alpha_pk))
    if theta_pk is not None:
        axes.append((np.broadcast_to(-np.rad2deg(om), (size,)), theta_pk))
    # A fixed-pixel request can supply only its scan motor. In this case
    # there is no prediction for the other coordinate to contribute a term.
    if all(np.all(value == value[0]) for value in outputs):
        finite = np.ones(len(axes[0][1]), dtype=bool)
        trace = np.ones(size, dtype=bool)
        for axis, peak in axes:
            finite &= np.isfinite(peak)
            trace &= np.isfinite(axis)
        ok = finite & np.any(trace)
        return tuple(np.where(ok, value[0], np.nan) for value in outputs)
    nearest, ok = nearest_peak_frames(axes)
    return tuple(np.where(ok, value[nearest], np.nan) for value in outputs)


def _curve_metadata(context, moments, entry):
    options = context.scanSelector.get_integration_options()
    cache = context._frame_policy_cache
    cache_key = "sparse_rocking_frame_policy"
    if cache is not None and cache_key in cache:
        policy = cache[cache_key]
    else:
        alpha = np.broadcast_to(context.getMuOm()[0], (1, len(context.fscan)))
        policy = science._rocking_curve_policy(context, np.deg2rad(np.rad2deg(alpha)))
        if cache is not None:
            cache[cache_key] = policy
    record = science._rocking_curve_record(
        context,
        {},
        {},
        policy,
        moments,
        options["solid_angle"] or options["polarization"],
    )
    metadata = {
        "@NX_class": "NXentry",
        "@default": "rois",
        "@orgui_meta": "rocking",
        "configuration": context.config_snapshot.to_nxdict(
            role="integration", source="integration_save"
        ),
        "rois": {
            "@NX_class": "NXcollection",
            "@orgui_meta": "roi rocking",
            "@detector_arm_unit": "rad",
            "@detector_arm_angle_frame": "prim",
        },
    }
    names = public_counter_names(options, record, rocking=True)
    public_extraction(
        metadata, record, options, context.config_snapshot.corrections, rocking=True,
        detector=context.ubcalc.detectorCal,
        refraction_index=getattr(context.ubcalc, "n", 1.0),
    )
    # The single-row policy was evaluated on the full acquisition. Write shared
    # vectors once and sample ROI-dependent factors only over measured frames.
    sampled = {}
    for group_name in ("rois", "sample_interception"):
        group = metadata.get(group_name, {})
        for key, value in tuple(group.items()):
            if "@" in key or isinstance(value, dict) or np.ndim(value) != 2:
                continue
            if np.shape(value) != (1, len(context.fscan)):
                raise ValueError(f"Invalid frame policy shape for {group_name}/{key}")
            sampled[f"{group_name}/{key}"] = group.pop(key)[0]
    for k in ("effective_delta_s", "intersection"):
        if k in entry:
            metadata[f"@orgui_{k}"] = entry[k]
    return metadata, sampled, names


def _row_fields(context, entry, xy, center, original):
    edges = science._rocking_roi_edges(center)
    result = {
        "rois/x": xy[:, 0],
        "rois/y": xy[:, 1],
        "rois/hsize": edges["x_stop"] - edges["x_start"],
        "rois/vsize": edges["y_stop"] - edges["y_start"],
    }
    for k, values in edges.items():
        result[f"rois/{k}"] = values
    for k in ("chi", "phi"):
        value = np.atleast_1d(np.rad2deg(getattr(context.ubcalc, k)))
        result[f"rois/{k}"] = np.broadcast_to(value, (len(xy), value.size))
    reflections = dict(entry.get("reflections") or {})
    for k in ("angles", "hkl_masked", "s_masked"):
        if k in reflections:
            reflections[k] = np.asarray(reflections[k])[original]
    peak = science._rocking_peak_fields(reflections, len(xy))
    if entry.get("peak_centers_deg") is not None:
        motor_pk = np.asarray(entry["peak_centers_deg"])[original]
        if context.fscan.axisname == "th":
            peak["theta_pk"] = motor_pk
            peak["omega_pk"] = -motor_pk
        elif context.fscan.axisname == "mu":
            peak["alpha_pk"] = motor_pk
    if "alpha_pk" in peak or "theta_pk" in peak:
        names = ["gamma_arm_pk", "delta_arm_pk"]
        include_incidence = "alpha_pk" not in peak and context.fscan.axisname == "th"
        if include_incidence:
            names.append("alpha_at_peak_deg")
        values = _peak_frame_geometry(
            context, peak.get("alpha_pk"), peak.get("theta_pk"),
            include_incidence=include_incidence,
        )
        peak.update(zip(names, values, strict=True))
    result.update({f"rois/{k}": v for k, v in peak.items()})
    return result


def _preview(context, result_name, row, frames, axis, signal, error):
    if len(context.integrdataPlot.getAllCurves()) >= 30:
        return
    valid = np.isfinite(signal)
    if not valid.any() or not np.ptp(signal[valid]) > 0:
        return
    # Silx breaks lines on NaNs. Preserve a break between separate visits.
    gaps = np.flatnonzero(np.diff(frames) != 1) + 1
    context.integrdataPlot.addCurve(
        np.insert(axis, gaps, np.nan),
        np.insert(signal, gaps, np.nan),
        legend=f"{context.activescanname}_{result_name}_{row}",
        xlabel=f"trajectory/{context.fscan.axisname}",
        ylabel="counters/croibg",
        yerror=np.insert(error, gaps, np.nan),
    )


def _possible_fits(entry, rows, mask):
    """Test whether any future frame could supply an unmasked background pixel."""
    # The native fit drops polynomial order down to zero. One finite,
    # unmasked background pixel suffices. Repair applies only to the center.
    if "rectangles" in entry:
        strips = entry["rectangles"][1:, rows]
    else:
        strips = np.array(
            [
                [
                    ((x.start, x.stop), (y.start, y.stop))
                    for x, y in (entry["rois"][key][row] for row in rows)
                ]
                for key in ("left", "right", "top", "bottom")
            ]
        )
    possible = (strips[..., 1] > strips[..., 0]).all(axis=2).any(axis=0)
    if mask is not None:
        for i in np.flatnonzero(possible):
            possible[i] = any(
                not mask[y0:y1, x0:x1].all() for (x0, x1), (y0, y1) in strips[:, i]
            )
    return possible


def _sampled_group(
    context,
    entry,
    selected,
    xy,
    center,
    frames,
    raw,
    pcenter,
    pbackground,
    geometry_provider,
    names,
    fluence,
    calibration,
):
    supplied = entry.get("geometry")
    if isinstance(supplied, np.ndarray):
        geometry = supplied[np.ix_(selected, frames)]
    elif supplied is not None:
        # h5py allows one fancy axis per selection. Select the ROI by scalar
        # and only its covered frames, without converting a full dataset.
        if hasattr(supplied, "shape"):
            geometry = np.stack([supplied[int(row), frames, :] for row in selected])
        else:
            geometry = np.stack([np.asarray(supplied[row])[frames] for row in selected])
    elif geometry_provider is None:
        geometry = science.fixed_roi_geometry(context, xy, frame_ids=frames)
    else:
        # Legacy callbacks have no source-frame argument. Only a bounded
        # group of rows is requested and subsequent work uses covered frames.
        geometry = np.asarray(geometry_provider(xy))[:, frames]
    counters = [field.T for field in raw]
    if len(counters) == 8:
        counters += [np.zeros_like(counters[0])] * 4
    fields = science._assemble_rocking_tile(
        context,
        xy,
        {"center": center},
        geometry,
        {},
        entry["result_name"],
        counters,
        pcenter,
        pbackground,
        frame_ids=frames,
    )
    # Raw counters were collected directly into the destination arrays.
    sampled = {
        f"rois/{key}": fields[key]
        for key in (
            "alpha",
            "theta",
            "omega",
            "delta",
            "gamma",
            "h",
            "k",
            "l",
            "axis",
            "gamma_arm",
            "delta_arm",
            "croibg",
            "croibg_errors",
            "ctr_croibg",
            "ctr_croibg_errors",
            "Cfactor_croi",
            "Cfactor_bgroi",
            "Pfactor_croi",
            "Pfactor_bgroi",
            "croibg_bgimg",
            "croibg_bgimg_errors",
        )
        if key in fields
    }
    if len(raw) == 8:
        for key in ("bgimg_croi", "bgimg_bgroi"):
            sampled[f"rois/{key}"] = fields[key]
    # Rename only the actual signal estimates. The photon and diagnostic
    # branches coincide when solid-angle weighting is off.
    for stem in ("croibg", "ctr_croibg", "croibg_bgimg"):
        for suffix in ("", "_errors"):
            old_key = f"rois/{stem}{suffix}"
            if old_key in sampled:
                sampled[f"rois/{names[stem]}{suffix}"] = sampled.pop(old_key)
    if calibration is not None:
        q = np.asarray(fluence)[frames]
        for key, suffix in (("_base_intensity", ""), ("_base_error", "_errors")):
            measured_yield = fields[key] / q
            sampled[f"rois/{names['bare_calibrated']}{suffix}"] = measured_yield
            sampled[f"rois/{names['bare_relative']}{suffix}"] = (
                measured_yield * calibration
            )
    return sampled


class _LineOutput:
    """Combine computed tiles into a line write within the remaining RAM budget."""

    def __init__(self, writer, name, allowance):
        self.writer = writer
        self.name = name
        self.allowance = allowance
        self.tiles = []
        self.reserved = 0
        self.sample_keys = None

    def append(self, rows, row_fields, sample_rows, frames, fields):
        """Reserve gather and HDF5 selection workspace before retaining a tile."""
        tile = (rows, row_fields, sample_rows, frames, fields)
        if not self.allowance:
            self._write(*tile)
            return
        # The tile currently being computed is already in the planner's science
        # allowance. Charge retained arrays, their concatenation and the sorted
        # coordinates/low-level HDF5 selection used during the combined write.
        payload = rows.nbytes + sample_rows.nbytes + frames.nbytes
        payload += sum(a.nbytes for a in row_fields.values())
        payload += sum(a.nbytes for a in fields.values())
        charge = 2 * payload + 192 * len(frames) + 1024 * (
            len(fields) + len(row_fields) + 1
        )
        if (self.reserved + charge > self.allowance
                or (self.tiles and row_fields.keys() != self.tiles[0][1].keys())
                or (fields and self.sample_keys is not None
                    and fields.keys() != self.sample_keys)):
            self.flush()
        if charge > self.allowance:
            self._write(*tile)
        else:
            self.tiles.append(tile)
            self.reserved += charge
            if fields:
                self.sample_keys = fields.keys()
            self.writer.line_write_peak_bytes = max(
                self.writer.line_write_peak_bytes, self.reserved
            )

    def _write(self, rows, row_fields, sample_rows, frames, fields):
        self.writer.write_row_fields(self.name, rows, row_fields)
        if len(frames):
            self.writer.write_derived(
                self.name, sample_rows, frames, fields, complete_rows=True,
            )

    def flush(self):
        """Write each field for the buffered rows to its final dataset."""
        if not self.tiles:
            return
        if len(self.tiles) == 1:
            self._write(*self.tiles[0])
        else:
            rows, metadata, sample_rows, frames, fields = zip(*self.tiles, strict=True)
            # Scientific fields are common to measured tiles; wholly uncovered
            # tiles contribute row metadata and never allocate sampled chunks.
            measured = [f for f in fields if f]
            row_fields = {k: np.concatenate([m[k] for m in metadata])
                          for k in metadata[0]}
            sampled = {k: np.concatenate([f[k] for f in measured])
                       for k in measured[0]} if measured else {}
            self._write(np.concatenate(rows), row_fields, np.concatenate(sample_rows),
                        np.concatenate(frames), sampled)
        self.tiles.clear()
        self.reserved = 0
        self.sample_keys = None


def _finalize_sparse_rocking_line(
    context,
    writer,
    entry,
    polarization,
    background_polarization,
    *,
    geometry_provider,
    curve_tile,
    scan_metadata,
    progress=None,
    progress_offset=0,
    write_buffer_bytes=0,
):
    """Assemble one line from its original frame and ROI coordinates, then publish."""
    name = entry["result_name"]
    kept = writer.finalize_rows(name)
    if not len(kept):
        return None
    virtual_angles = writer.virtual_angle_paths(name)
    size = len(context.fscan)
    parameters = context.scanSelector.roioptions.get_parameters()
    fitted = (
        bool(parameters.get("fitted_background"))
        and len(writer._raw_fields) == 16
        and (
            context.background_image is None
            or context.background_image.shape
            != context.ubcalc.detectorCal.detector.shape
        )
    )
    mask = None
    if fitted and context.scanSelector.get_integration_options()["mask"]:
        mask = context.get_detector_mask(context.ubcalc.detectorCal.detector.shape)
    metadata, policy_samples, names = _curve_metadata(
        context, len(writer._raw_fields) == 16, entry
    )
    fluence = metadata["rois"].get("C_norm")
    calibration = metadata.get("absolute_scale", {}).get("relative_to_photons")
    all_xy = np.asarray(entry["xy"])
    centers = (
        entry["rectangles"][0]
        if "rectangles" in entry
        else science._rocking_center_array(entry["rois"])
    )
    pending = _LineOutput(writer, name, write_buffer_bytes)
    for start in range(0, len(kept), curve_tile):
        if progress is not None:
            progress.update(progress_offset + int(kept[start]))
        science._validate_context(context)
        if progress is not None and progress.wasCanceled():
            raise science.IntegrationCancelled()
        rows = np.arange(start, min(start + curve_tile, len(kept)))
        original = kept[rows]
        xy, center = all_xy[original], centers[original]
        row_fields = _row_fields(context, entry, xy, center, original)
        active, raw = writer.read_covered_tile(name, rows)
        local, columns = np.nonzero(active)
        counts = active.sum(axis=1)
        offsets = np.cumsum(counts) - counts
        ambiguous = np.zeros(len(rows), dtype=bool)
        if fitted:
            has_background = np.zeros(len(rows), dtype=bool)
            has_background[local[raw[3] > 0]] = True
            ambiguous = (counts > 0) & (counts < size) & ~has_background
            if ambiguous.any():
                ambiguous[ambiguous] = _possible_fits(entry, original[ambiguous], mask)
            row_fields["rois/fitted_background_ambiguous"] = ambiguous
            if ambiguous.any():
                points = np.asarray(entry.get("point_indices", np.arange(len(all_xy))))
                logger.warning(
                    "Indeterminate fitted background in %s at original points %s; "
                    "full-range extraction can resolve these intensities.",
                    name,
                    points[original[ambiguous]],
                )
        if not len(columns):
            pending.append(rows, row_fields, local, columns, {})
            continue
        output = {path: values[columns] for path, values in policy_samples.items()}
        # ROIs with identical visits share a rectangular invocation of the
        # legacy counter equations. Grouping never fills holes or joins visits.
        patterns, groups = np.unique(
            np.packbits(active, axis=1), axis=0, return_inverse=True
        )
        for group in range(len(patterns)):
            members = np.flatnonzero(groups == group)
            frames = np.flatnonzero(active[members[0]])
            if not len(frames):
                continue
            slots = offsets[members, None] + np.arange(len(frames))
            selected = original[members]
            sampled = _sampled_group(
                context,
                entry,
                selected,
                xy[members],
                center[members],
                frames,
                raw[:, slots],
                polarization[selected],
                background_polarization[selected],
                geometry_provider,
                names, fluence, calibration,
            )
            if ambiguous[members].any():
                for role in (
                    "croibg", "ctr_croibg", "bare_calibrated", "bare_relative"
                ):
                    if role in names:
                        sampled["rois/" + names[role]][ambiguous[members]] = np.nan
            for path, values in sampled.items():
                if path in virtual_angles:
                    continue
                if path not in output:
                    output[path] = np.full(len(columns), np.nan, dtype=float)
                output[path][slots] = values
            if len(context.integrdataPlot.getAllCurves()) < 30:
                for j, row in enumerate(selected):
                    _preview(
                        context,
                        name,
                        row,
                        frames,
                        sampled["rois/axis"][j],
                        sampled["rois/" + names["croibg"]][j],
                        sampled["rois/" + names["croibg"] + "_errors"][j],
                    )
        if writer._packed_buffer is not None:
            output.update({f"rois/{key}": values for key, values in
                           zip(writer._raw_fields, raw, strict=True)})
        pending.append(rows, row_fields, rows[local], columns, output)
    science._validate_context(context)
    if progress is not None and progress.wasCanceled():
        raise science.IntegrationCancelled()
    pending.flush()
    if progress is not None and progress.wasCanceled():
        raise science.IntegrationCancelled()
    # The metadata template contains the optional alternate-background pair.
    # It is available only when the alternate estimator ran on measured frames.
    alternate = names["croibg_bgimg"]
    if "rois/" + alternate not in writer._datasets[name]:
        metadata["rois"] = {
            key: value for key, value in metadata["rois"].items()
            if key.split("@", 1)[0] not in (alternate, alternate + "_errors")
        }
    stored = writer.group[f"results/{name}/rois"]
    _roi_estimator_attributes(metadata["rois"], stored,
                              context.scanSelector.get_integration_options(), "rois")
    return writer.publish(
        context.activescanname,
        name,
        line_id=entry.get("id"),
        scan_metadata=scan_metadata or science._rocking_scan_metadata(context),
        metadata=metadata,
    )
