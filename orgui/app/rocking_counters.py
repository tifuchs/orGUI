"""Publish rocking-window integrals under public CTR measurement schema 4."""

from collections.abc import Mapping
from uuid import uuid4

import h5py
import numpy as np
from silx.io.dictdump import dicttonx

from ..datautils.xrayutils.corrections.measurement import relative_f2_flux_multiplier
from ..datautils.xrayutils.HKLVlieg import crystalAngles_singleArray
from .ctr_extraction import rocking_refraction_index
from .ctr_layout import SCHEMA_VERSION, counter_recipe, finalize_ctr_links


def _attributes(group, name, labels, quantity, scale, units, **metadata):
    attrs = dict(
        applied_corrections=np.asarray(labels, dtype=h5py.string_dtype()),
        output_quantity=quantity,
        scale_convention=scale,
        units=units,
        **metadata,
    )
    if any(label in labels for label in ("exposure", "monitor")):
        attrs["normalization_divisor"] = "normalization/C_norm"
    if "footprint" in labels:
        attrs["illumination_metadata"] = "illumination"
    if "out_of_plane_acceptance" in labels:
        attrs["acceptance_divisor"] = "reduction/detector_acceptance"
    for counter in (name, name + "_errors"):
        for key, value in attrs.items():
            group[counter + "@" + key] = (
                value + "_standard_uncertainty"
                if key == "output_quantity" and counter.endswith("_errors")
                else value
            )


def _window_counters(group, stems, incoming, reduced, scale):
    for stem in stems:
        raw = [group.pop("raw_" + stem + suffix) for suffix in ("", "_errors")]
        corrected = [group.pop(stem + suffix) for suffix in ("", "_errors")]
        old_name, raw_labels = counter_recipe(stem, **incoming)
        name, labels = counter_recipe(stem, **reduced)
        if old_name != name:
            group[old_name], group[old_name + "_errors"] = raw
            _attributes(
                group,
                old_name,
                raw_labels,
                "rocking_window_integral",
                scale if incoming.get("normalization") else "detected_counts",
                _integral_units(incoming),
            )
        group[name], group[name + "_errors"] = corrected
        _attributes(
            group,
            name,
            labels,
            "rocking_window_integral",
            scale,
            _integral_units(reduced),
        )


def _integral_units(recipe):
    if recipe.get("calibrated"):
        return "counts deg / photon"
    if recipe.get("normalization") == "exposure":
        return "counts deg / s"
    if recipe.get("normalization") == "monitor":
        return "relative_intensity deg"
    return "counts deg"


def _record_reflectivity(result, source, angles, calibration, corrected, labels):
    scale = source["absolute_scale"]
    required = (
        "assumed_detector_efficiency",
        "assumed_external_transmission",
        "assumed_in_plane_collection",
        "polarization_axis",
        "horizontal_polarization_fraction",
    )
    if any(name not in scale for name in required):
        return
    efficiency, transmission, collection, axis, fraction = (
        float(scale[k][()]) for k in required
    )
    response = efficiency * transmission * collection
    if not all(
        np.isfinite(v) and v > 0 for v in (efficiency, transmission, collection)
    ):
        return
    multiplier, incidence, exit_angle, forward = relative_f2_flux_multiplier(
        calibration,
        *(
            np.deg2rad(angles[k])
            for k in ("alpha", "gamma", "delta", "omega", "chi", "phi")
        ),
        polarization_corrected=corrected,
        polarization_axis=axis,
        polarization=fraction,
    )
    counters = result["counters"]
    if not np.any(np.isfinite(multiplier) & np.isfinite(counters["F2_hkl"])):
        return
    multiplier /= response
    counters["R_hkl"] = counters["F2_hkl"] * multiplier
    counters["R_hkl_errors"] = counters["F2_hkl_errors"] * np.abs(multiplier)
    result["absolute_scale"] = {
        "@NX_class": "NXcollection",
        ">relative_to_photons": scale["relative_to_photons"].name,
        "glancing_incidence": incidence,
        "glancing_incidence@units": "rad",
        "glancing_exit": exit_angle,
        "glancing_exit@units": "rad",
        "polarization_factor": forward,
        **{">" + key: scale[key].name for key in required},
    }
    _attributes(
        counters,
        "R_hkl",
        [*labels, "flux_conversion"],
        "flux_reflectivity",
        "absolute_flux_reflectivity",
        "1",
        source="counters/F2_hkl",
        polarization_channel="incident_beam",
        horizontal_polarization_fraction=fraction,
        polarization_factor="absolute_scale/polarization_factor",
    )


def publish_rocking_counters(result, source, record, metadata, valid, row_axis):
    """Describe new rocking integrals, relative F² and absolute flux reflectivity.

    :param result: NeXus mapping for the new reduction. Updated in place.
    :param source: Immutable extraction HDF5 group.
    :param record: Source correction record.
    :param metadata: Applied per-frame decisions returned by the reducer.
    :param valid: Per-reflection positive, finite detector acceptance.
    :param row_axis: Name of the trajectory coordinate.
    """
    counters = result["counters"]
    input_path = source.attrs["structure_factor_input"]
    source_signals = source["rois"]
    versioned = metadata["versioned_total_flux"]
    diagnostic_path = (
        input_path if versioned else "rois/" + str(source_signals.attrs["default"])
    )
    diagnostic = source[diagnostic_path]
    applied = tuple(diagnostic.attrs["applied_corrections"])
    incoming = dict(
        polarization="polarization" in applied, solid_angle="solid_angle" in applied
    )
    components = metadata["normalization_applied"]
    norm = (
        "monitor"
        if any(x != "exposure" for x in components)
        else "exposure"
        if components
        else None
    )
    calibrated = bool(norm and versioned and record.normalization_unit == "photons")
    footprint = bool(
        metadata["curves"].get("illumination_action")
        in ("applied", "replaced", "applied_here")
        or metadata["apply_legacy_footprint"]
    )
    recipe = dict(
        incoming, normalization=norm, calibrated=calibrated, footprint=footprint
    )
    scale = "detected_counts"
    if norm:
        if calibrated:
            scale = "total_flux_calibrated"
        elif versioned and record.normalization_unit == "relative_fluence":
            scale = "total_flux_relative"
        else:
            scale = "legacy_counter_product"
    if norm:
        normalization = {
            "@NX_class": "NXcollection",
            "@status": "applied",
            "components": np.asarray(components, dtype=h5py.string_dtype()),
        }
        if versioned:
            normalization[">C_norm"] = source["rois/C_norm"].name
            normalization["@divisor_kind"] = record.normalization_unit
            if calibrated:
                normalization[">relative_to_photons"] = source[
                    "absolute_scale/relative_to_photons"
                ].name
        else:
            # A legacy counter product is computed at reduction, on the scan's
            # acquisition axis. Keep the exact product even for sparse ROI bands.
            scan = source.parent.parent
            full_size = source[input_path].shape[-1]
            divisor = np.ones(full_size)
            for component in components:
                channel = (
                    "exposure_time"
                    if component == "exposure"
                    else component.removeprefix("monitor:")
                )
                divisor *= scan["auxillary/" + channel][()]
            normalization["C_norm"] = divisor
            normalization["@divisor_kind"] = "legacy_counter_product"
        normalization["@scale_convention"] = scale
        result["normalization"] = normalization
    if versioned:
        # The versioned reader has already applied Q and the selected H.
        incoming = recipe
    _window_counters(counters, ("croi", "bgroi", "croibg"), incoming, recipe, scale)
    overlaps = []
    has_signal = False
    complete_windows = np.ones_like(valid, dtype=bool)
    angular_factors_valid = np.ones_like(valid, dtype=bool)
    for key, group in counters["integrated"].items():
        if key.startswith(("sig", "bg")):
            has_signal |= key.startswith("sig")
            width = np.asarray(group["int_interval"])
            complete_windows &= np.isfinite(width) & (width > 0)
            angular_factor = group["C_Lorentz_rod"]
            if np.size(angular_factor):
                angular_factors_valid &= (
                    np.isfinite(angular_factor) & (angular_factor > 0)
                )
            group["@NX_class"] = "NXcollection"
            group["@window_role"] = "signal" if key.startswith("sig") else "background"
            # The user can replace integration/ or edit a bound after publication.
            band = source["integration/" + key]
            for field in ("from", "to", "anchor"):
                if field in band:
                    group[field] = band[field][()]
            group["from@units"] = group["to@units"] = group["int_interval@units"] = (
                "deg"
            )
            group["C_Lorentz"] = group.pop("C_Lor")
            for field in (
                "C_norm",
                "C_Lorentz",
                "C_rod",
                "C_Lorentz_rod",
                "C_flux_on_sample",
                "C_illum_area",
            ):
                if np.size(group[field]) and (field != "C_norm" or norm):
                    group[field + "@statistic"] = (
                        "trapezoidal_interval_mean"
                        if field in ("C_Lorentz", "C_rod", "C_Lorentz_rod")
                        else "sample_mean"
                    )
                else:
                    del group[field]
            if np.any(group["overlap"]):
                overlaps.append(key)
            _window_counters(group, ("cnts",), incoming, recipe, scale)

    reduction = result.setdefault("reduction", {"@NX_class": "NXcollection"})
    complete_windows &= has_signal
    reduction["windows_complete"] = complete_windows
    reduction["@source_curve"] = "../.."
    reduction["@source_counter"] = "../../" + diagnostic_path
    reduction["@structure_factor_input"] = "../../" + input_path
    reduction["@photon_curve_used"] = True
    reduction["@normalization_applied"] = ",".join(components) or "none"
    reduction["@overlapping_windows"] = np.asarray(overlaps, dtype=h5py.string_dtype())
    result["@orgui_schema_version"] = SCHEMA_VERSION
    result["@curve_algorithm"] = "rocking_window_integral_v1"
    default = counter_recipe(**recipe)[0]
    if "F2_hkl" not in counters:
        result["@structure_factor_unavailable_reason"] = "lorentz_disabled"
    else:
        # Without Q, H or acceptance a diagnostic window integral remains meaningful.
        reduction["angular_factors_valid"] = angular_factors_valid & complete_windows
        eligible = (np.asarray(valid) & complete_windows & angular_factors_valid
                    & np.isfinite(counters["F2_hkl"]))
        subcritical = np.zeros_like(eligible)
        if row_axis == "point_index" and "gamma_pk" not in source_signals:
            index = rocking_refraction_index(source)
            if index < 1.0:
                # A measured external ray can survive without a propagating
                # crystal exit. An unobserved peak frame is a different case.
                gamma = np.deg2rad(result["sixc_angles"]["gamma"])
                subcritical = np.isfinite(gamma) & (
                    crystalAngles_singleArray(gamma, index) == 0
                )
                eligible &= ~subcritical
        explicit_q = bool(
            versioned
            and norm
            and record.normalization_unit in ("relative_fluence", "photons")
        )
        explicit_h = (
            footprint
            and metadata["curves"].get("illumination_convention") == "total_flux_H"
        )
        if not explicit_q or not explicit_h:
            eligible = np.zeros_like(eligible)
        reason = (
            "missing_detector_acceptance"
            if not np.any(valid)
            else "missing_frame_fluence"
            if not explicit_q
            else "missing_total_flux_illumination"
            if not explicit_h
            else "missing_signal_window"
            if not has_signal
            else "incomplete_windows"
            if not np.any(complete_windows)
            else "invalid_angular_factors"
            if np.any(complete_windows & valid)
            and not np.any(angular_factors_valid & complete_windows & valid)
            else "unresolved_crystal_exit"
            if subcritical.any() and np.all(subcritical | ~valid | ~complete_windows)
            else "no_valid_reflections"
        )
        if np.any(eligible):
            calibration = (
                float(source["absolute_scale/relative_to_photons"][()])
                if calibrated
                else 1.0
            )
            if not np.isfinite(calibration) or calibration <= 0:
                raise ValueError("Invalid v4 fluence calibration")
            for key in ("F2_hkl", "F2_hkl_errors"):
                counters[key] = np.where(eligible, counters[key] * calibration, np.nan)
            photon_labels = list(source[input_path].attrs["applied_corrections"])
            labels = [
                *photon_labels,
                norm,
                "footprint",
                "lorentz",
                "rod_interception",
                "out_of_plane_acceptance",
            ]
            _attributes(
                counters,
                "F2_hkl",
                labels,
                "relative_squared_structure_factor",
                "relative_structure_factor",
                "arbitrary_units",
                source="../../" + input_path,
            )
            reduction["@scale_convention"] = "relative_fluence"
            if calibrated:
                for name in ("F2_hkl", "F2_hkl_errors"):
                    counters[name + "@fluence_calibration"] = (
                        "normalization/relative_to_photons"
                    )
                    counters[name + "@relative_fluence"] = (
                        "C_norm / relative_to_photons"
                    )
                _record_reflectivity(
                    result,
                    source,
                    result["sixc_angles"],
                    calibration,
                    "polarization" in photon_labels,
                    labels,
                )
            default = "F2_hkl"
        else:
            del counters["F2_hkl"], counters["F2_hkl_errors"]
            result["@structure_factor_unavailable_reason"] = reason
            reduction["@structure_factor_unavailable"] = reason
    result.update(
        {
            "@signal": default,
            "@axes": row_axis,
            ">" + default: "counters/" + default,
            ">" + default + "_errors": "counters/" + default + "_errors",
            ">" + row_axis: "trajectory/" + row_axis,
        }
    )


def save_rocking_reduction(database, source, name, result, effective_divisor=None):
    """Publish a complete reduction and its immutable applied divisors together."""
    file = source.file
    root = file.require_group("_orgui_integration_work")
    job = uuid4().hex
    staged = root.create_group(job)
    try:
        compression = getattr(database, "compression", None)
        filters = (
            dict(compression)
            if isinstance(compression, Mapping)
            else {"compression": compression}
        )
        dicttonx(result, file, h5path=staged.name, create_dataset_args=filters)
        if effective_divisor is not None:
            illumination = staged["illumination"]
            key = illumination.attrs["divisor_source"].rsplit("/", 1)[-1]
            illumination[key] = effective_divisor
        finalize_ctr_links(staged)
        for key in ("absolute_scale", "illumination", "normalization"):
            if key in staged:
                group = staged[key]
                for field in list(group):
                    if isinstance(group.get(field, getlink=True), h5py.SoftLink):
                        obj = group[field]
                        del group[field]
                        group[field] = obj
        file.flush()
        new_measurement = "measurement" not in source
        measurement = source.require_group("measurement")
        old_default = measurement.attrs.get("default")
        linked = False
        try:
            measurement[name] = staged
            linked = True
            if new_measurement:
                measurement.attrs["NX_class"] = "NXentry"
            measurement.attrs["default"] = name
            file.flush()
        except Exception:
            if file.id.valid and linked:
                del measurement[name]
                if old_default is not None:
                    measurement.attrs["default"] = old_default
                elif "default" in measurement.attrs:
                    del measurement.attrs["default"]
                if new_measurement and not len(measurement):
                    del source["measurement"]
            raise
    finally:
        if file.id.valid:
            del root[job]
            if not len(root):
                del file["_orgui_integration_work"]
    if hasattr(database, "sync_integration_results"):
        database.sync_integration_results()
