"""Build a public CTR measurement mapping from the two ROI estimator branches."""

import json

import h5py
import numpy as np

from ..datautils.xrayutils.corrections.normalization import frame_fluence
from .config_data import _read_string_array
from .ctr_layout import (
    INTERCEPTION_COUNTERS,
    PROFILE_PATHS,
    SCHEMA_VERSION,
    counter_recipe,
)


def _strings(values):
    return np.asarray(values, dtype=h5py.string_dtype("utf-8"))


def _source(record):
    group = record["normalization"]
    if group["status"] != "applied":
        return None
    components = _read_string_array(group.get("components", ()))
    if any(name.startswith(("monitor:", "primary_monitor:")) for name in components):
        return "monitor"
    if "exposure" in components:
        return "exposure"
    raise ValueError("Applied fluence normalization has no monitor or exposure source")


def _recipes(options, record, rocking):
    source = _source(record)
    calibrated = record["normalization"].get("divisor_unit") == "photons" and bool(
        source
    )
    policy = dict(
        normalization=source if not rocking else None,
        calibrated=calibrated and not rocking,
        footprint=not rocking and record["illumination"]["status"] == "applied",
    )
    polarization = bool(options["polarization"])
    both = dict(polarization=polarization, solid_angle=bool(options["solid_angle"]))
    recipes = {
        "base": counter_recipe(polarization=polarization),
        "croibg": counter_recipe(**both, **policy),
        "ctr_croibg": counter_recipe(polarization=polarization, **policy),
        "croibg_bgimg": counter_recipe("croibg_bgimg", **both, **policy),
    }
    if calibrated:
        recipes["bare_calibrated"] = counter_recipe(
            normalization=source, calibrated=True
        )
        recipes["bare_relative"] = counter_recipe(normalization=source)
    return recipes


def public_counter_names(options, record, rocking=True):
    """Map extraction signal roles to the names that describe the applied operations."""
    return {role: pair[0] for role, pair in _recipes(options, record, rocking).items()}


def fluence_calibration(state):
    """Return incident photons per unit relative fluence for this calibration."""
    kind = state.primary_monitor_kind if state.primary_monitor else None
    return float(
        frame_fluence(
            state.total_incident_flux,
            exposure_time=1.0,
            monitor=1.0 if kind else None,
            monitor_kind=kind,
            reference_monitor=state.monitor_reference_reading if kind else None,
            reference_exposure=state.monitor_reference_exposure_s
            if kind == "integrated"
            else None,
        )
    )


def _put(mapping, path, value):
    for group in path.split("/")[:-1]:
        mapping = mapping.setdefault(group, {"@NX_class": "NXcollection"})
    mapping[path.rsplit("/", 1)[-1]] = value


def _pair(counters, recipe, values, *, quantity, scale, unit, owner):
    name, operations = recipe
    for index, key in enumerate((name, name + "_errors")):
        if values is not None:
            counters[key] = values[index]
        attrs = {
            "output_quantity": quantity
            if index == 0
            else quantity + "_standard_uncertainty",
            "scale_convention": scale,
            "units": unit,
            "applied_corrections": _strings(operations),
        }
        if "monitor" in operations or "exposure" in operations:
            attrs["normalization_divisor"] = owner + "/C_norm"
        if "footprint" in operations:
            attrs["illumination_metadata"] = "illumination"
        for attr, value in attrs.items():
            counters[key + "@" + attr] = value


def _profile_groups(data, counters, record):
    for key, value in record["profile"].items():
        if key in PROFILE_PATHS:
            target = PROFILE_PATHS[key]
            _put(data, target, value)
            unit = {
                "profile_offset_um": "um",
                "profile_positions_m": "m",
                "profile_density_per_m": "1/m",
                "sample_incidence_rad": "rad",
                "sample_azimuth_rad": "rad",
                "wavelength_angstrom": "angstrom",
                "unitcell_area_angstrom2": "angstrom^2",
            }.get(key)
            if unit:
                _put(data, target + "@units", unit)
        elif key in INTERCEPTION_COUNTERS:
            counters[key] = value
        elif key == "sample_interception_json":
            _put(data, "sample_interception/settings", json.loads(value))


def public_extraction(
    data,
    record,
    options,
    state,
    *,
    rocking,
    raw=None,
    photon_base=None,
    detector=None,
    refraction_index=1.0,
):
    """Populate a measurement with public counters and immutable correction metadata.

    :param raw: Pair containing the measured center-minus-background estimate
        and its one-sigma counting error, before pixel or frame corrections.
    :param photon_base: Photon-branch signal and counting error before frame division.
    :param record: Serialized internal extraction recipe with numeric frame divisors.
        A metadata-only record permits bounded writers to fill sample arrays later.
    """
    owner = "rois" if rocking else "counters"
    counters = data[owner]
    recipes = _recipes(options, record, rocking)
    identity = record["identity"]
    norm, illum = record["normalization"], record["illumination"]
    scale = identity["scale_convention"]
    data.update(
        {
            "@orgui_schema_version": SCHEMA_VERSION,
            "@curve_algorithm": identity["algorithm"],
            "@structure_factor_input": owner + "/" + recipes["base"][0],
            "normalization": {
                "@NX_class": "NXcollection",
                "@scale_convention": scale,
                "@status": norm["status"],
            },
            "illumination": {"@NX_class": "NXcollection", "@status": illum["status"]},
        }
    )
    counters["@pixel_correction_status"] = record["pixel_corrections"]["status"]
    counters["@default"] = recipes["croibg"][0]
    normalization = data["normalization"]
    if "components" in norm:
        components = _read_string_array(norm["components"])
        normalization["components"] = _strings(components)
        channels = []
        for part in components:
            if part == "exposure":
                channels.append("exposure_time")
            elif part.startswith("primary_monitor:"):
                channels.append(part.removeprefix("primary_monitor:").rsplit(":", 1)[0])
            elif part.startswith("monitor:"):
                channels.append(part.removeprefix("monitor:"))
        normalization["source_paths"] = _strings(
            ["../../auxillary/" + key for key in channels]
        )
    if "divisor_unit" in norm:
        normalization["@divisor_kind"] = norm["divisor_unit"]
    if "divisor" in norm:
        counters["C_norm"] = norm["divisor"]
        if norm.get("divisor_unit") == "photons":
            counters["C_norm@units"] = "photons"
    if "convention" in illum:
        convention = illum["convention"]
        data["illumination"]["@convention"] = convention
        if "divisor" in illum:
            key = "C_illumination" if convention == "total_flux_H" else "C_illum_area"
            counters[key] = illum["divisor"]
    for field in (
        "vertical_intercepted_fraction",
        "horizontal_intercepted_fraction",
        "intercepted_fraction",
    ):
        if field not in illum:
            continue
        if (
            field == "vertical_intercepted_fraction"
            and counters.get("C_flux_on_sample") is not None
        ):
            # This stationary legacy counter already holds the same vertical fraction.
            data["illumination"]["@vertical_intercepted_fraction"] = (
                owner + "/C_flux_on_sample"
            )
        else:
            counters[field] = illum[field]
    base = record["base"]
    for key in ("croi_variance", "bgroi_variance", "croi_bgroi_covariance"):
        if key in base and "uncertainty_model" in base:
            counters[key] = base[key]
    counters["@uncertainty_model"] = base.get("uncertainty_model", "poisson")
    geometry = record["geometry"]
    coords = counters if rocking else data["pixelcoord"]
    for key in ("x_start", "x_stop", "y_start", "y_stop"):
        if "roi_" + key in geometry:
            coords[key] = geometry["roi_" + key]
    if not rocking:
        for key in ("gamma_arm", "delta_arm"):
            if key in geometry:
                _put(data, "detector_arm/" + key, geometry[key])
                _put(data, "detector_arm/" + key + "@units", "rad")
    if "lorentz_mode" in geometry:
        data["@lorentz_mode"] = geometry["lorentz_mode"]
    _profile_groups(data, counters, record)
    if "components" in norm:
        for key in (
            "primary_monitor",
            "primary_monitor_kind",
            "primary_monitor_unit",
            "monitor_reference_reading",
            "monitor_reference_exposure_s",
            "total_incident_flux",
        ):
            value = getattr(state, key, None)
            if value is not None:
                normalization[key] = value
    normalization["@source_paths_relative_to"] = "measurement_result"

    # Remove old role names before assigning canonical names. Two roles can
    # select the same public dataset when their applied operations coincide.
    values = {}
    for role in ("croibg", "ctr_croibg", "croibg_bgimg"):
        signal = counters.pop(role, None)
        error = counters.pop(role + "_errors", None)
        if signal is not None:
            values[role] = signal, error
    if photon_base is not None:
        values["base"] = photon_base
    elif rocking and "ctr_croibg" in values:
        values["base"] = values["ctr_croibg"]
    elif "croibg" in base:
        values["base"] = (base["croibg"], np.sqrt(base["croibg_variance"]))
    for role in ("croibg", "ctr_croibg", "croibg_bgimg", "base"):
        if role == "croibg_bgimg" and role not in values and values:
            continue
        recipe = recipes[role]
        operations = recipe[1]
        normalized = "monitor" in operations or "exposure" in operations
        calibrated = normalized and norm.get("divisor_unit") == "photons"
        unit = (
            "counts/photon"
            if calibrated
            else "counts/" + norm["divisor_unit"]
            if normalized
            else "counts"
        )
        stored_scale = scale if normalized else "detected_counts"
        quantity = (
            identity["output_quantity"] if role == "base" else "net_roi_intensity"
        )
        _pair(
            counters,
            recipe,
            values.get(role),
            quantity=quantity,
            scale=stored_scale,
            unit=unit,
            owner=owner,
        )

    if "bare_calibrated" in recipes:
        calibration = fluence_calibration(state)
        _put(data, "absolute_scale/assumed_in_plane_collection", 1.0)
        _put(data, "absolute_scale/refraction_index", refraction_index)
        if detector is not None and hasattr(detector, "getPolarization"):
            axis, fraction = detector.getPolarization()
            _put(data, "absolute_scale/polarization_axis", axis)
            _put(data, "absolute_scale/polarization_axis@units", "rad")
            _put(data, "absolute_scale/horizontal_polarization_fraction", fraction)
        _put(data, "absolute_scale/relative_to_photons", calibration)
        for role, factor, label, unit in (
            ("bare_calibrated", 1.0, "total_flux_calibrated", "counts/photon"),
            (
                "bare_relative",
                calibration,
                "total_flux_relative",
                "counts/relative_fluence",
            ),
        ):
            pair = None
            if raw is not None:
                pair = tuple(np.asarray(v) / norm["divisor"] * factor for v in raw)
            _pair(
                counters,
                recipes[role],
                pair,
                quantity="net_roi_yield",
                scale=label,
                unit=unit,
                owner=owner,
            )
            if role == "bare_relative":
                for suffix in ("", "_errors"):
                    counters[recipes[role][0] + suffix + "@fluence_calibration"] = (
                        "absolute_scale/relative_to_photons"
                    )
    if rocking:
        counters["@NX_class"] = "NXdata"
        counters["@gamma_angle_frame"] = "external"
        counters["@signal"] = recipes["croibg"][0]
        counters["@axes"] = _strings([".", "frame_angle"])
        counters["@frame_angle_indices"] = 1
    else:
        signal = (
            "F2_hkl" if counters.get("F2_hkl") is not None else recipes["croibg"][0]
        )
        data.update(
            {
                "@signal": signal,
                "@axes": "s",
                ">s": "trajectory/s",
                ">" + signal: "counters/" + signal,
                ">" + signal + "_errors": "counters/" + signal + "_errors",
            }
        )
    present = {key for key, value in counters.items() if value is not None}
    _roi_estimator_attributes(counters, present, options, owner)
    return data


def _external_exit(gamma, index):
    """Convert the stored crystal exit circle to external radians."""
    from ..datautils.xrayutils.HKLVlieg import vacAngles_singleArray

    if index == 1:
        return gamma
    # Internal zero has no unique external ray below the critical angle.
    gamma = np.asarray(gamma, dtype=float)
    valid = np.isfinite(gamma) & (gamma != 0)
    return np.where(valid, vacAngles_singleArray(gamma, index), np.nan)


def rocking_refraction_index(source):
    """Return the sample index recorded by the rocking extraction, or vacuum."""
    index = source.get("absolute_scale/refraction_index")
    if index is None:
        index = source.get("configuration/orgui/refraction_index")
    return 1.0 if index is None else index[()]


def external_rocking_gamma(source, gamma):
    """Read a rocking ROI exit circle in external radians for angular corrections.

    :param source: Saved extraction containing the per-frame ROI angles.
    :param gamma: Selected samples of `rois/gamma`, already converted to radians.
    """
    if source["rois"].attrs.get("gamma_angle_frame") == "external":
        return gamma
    return _external_exit(gamma, rocking_refraction_index(source))


def stationary_observables(data, options):
    """Publish the relative F2 and calibrated flux at the saved reflection."""
    counters = data["counters"]
    f2 = counters.get("F2_hkl")
    if f2 is None:
        if not options["lorentz"]:
            reason = "stationary_lorentz_disabled"
        elif (
            data["normalization"].get("@divisor_kind")
            not in ("photons", "relative_fluence")
            or data["normalization"]["@status"] != "applied"
        ):
            reason = "missing_frame_fluence"
        elif data.get("@structure_factor_unavailable_reason"):
            return
        else:
            reason = "missing_total_flux_illumination"
        data["@structure_factor_unavailable_reason"] = reason
        return
    normalization = data["normalization"]
    source = (
        "monitor"
        if any("monitor:" in v for v in normalization["components"])
        else "exposure"
    )
    operations = (["polarization"] if options["polarization"] else []) + [
        source,
        "footprint",
        "stationary_lorentz",
    ]
    _pair(
        counters,
        ("F2_hkl", operations),
        None,
        quantity="relative_squared_structure_factor",
        scale="relative_structure_factor",
        unit="arbitrary_units",
        owner="counters",
    )
    absolute = data["absolute_scale"]
    if "relative_to_photons" not in absolute:
        return
    for key in ("F2_hkl", "F2_hkl_errors"):
        counters[key + "@fluence_calibration"] = "absolute_scale/relative_to_photons"
    if "polarization_axis" not in absolute:
        data["@reflectivity_unavailable_reason"] = "missing_incident_polarization"
        return
    angles = data["sixc_angles"]
    alpha, gamma, delta, omega, chi, phi = [
        np.deg2rad(angles[key])
        for key in ("alpha", "gamma", "delta", "omega", "chi", "phi")
    ]
    if angles.get("@gamma_angle_frame") != "external":
        gamma = _external_exit(gamma, absolute["refraction_index"])
    from ..datautils.xrayutils.corrections.measurement import (
        relative_f2_flux_multiplier,
    )

    multiplier, incidence, exit_angle, forward = relative_f2_flux_multiplier(
        absolute["relative_to_photons"],
        alpha,
        gamma,
        delta,
        omega,
        chi,
        phi,
        polarization_corrected=options["polarization"],
        polarization_axis=absolute["polarization_axis"],
        polarization=absolute["horizontal_polarization_fraction"],
    )
    if not np.any(np.isfinite(f2) & np.isfinite(multiplier)):
        data["@reflectivity_unavailable_reason"] = "invalid_reflection_geometry"
        return
    absolute.update(
        {
            "glancing_incidence": incidence,
            "glancing_incidence@units": "rad",
            "glancing_exit": exit_angle,
            "glancing_exit@units": "rad",
            "polarization_factor": forward,
        }
    )
    _pair(
        counters,
        ("R_hkl", operations + ["flux_conversion"]),
        (f2 * multiplier, counters["F2_hkl_errors"] * np.abs(multiplier)),
        quantity="flux_reflectivity",
        scale="absolute_flux_reflectivity",
        unit="1",
        owner="counters",
    )
    for key in ("R_hkl", "R_hkl_errors"):
        counters[key + "@source"] = "counters/" + key.replace("R_hkl", "F2_hkl")
        counters[key + "@polarization_channel"] = "incident_beam"
        counters[key + "@horizontal_polarization_fraction"] = absolute[
            "horizontal_polarization_fraction"
        ]
        counters[key + "@polarization_factor"] = "absolute_scale/polarization_factor"


def scan_auxiliary(scan, state, normalization_enabled, *, existing=None):
    """Capture the actual incident monitor and exposure in acquisition order.

    :param existing: Existing scan group, if any. A result referencing an existing
        raw channel must reproduce the recorded values and known units. Scalar
        readings broadcast to every acquisition frame.
    """
    from .integration_corrections import _explicit_total_flux_contract

    selected = set()
    units = {"exposure_time": "s"}
    if normalization_enabled:
        if _explicit_total_flux_contract(state):
            if state.primary_monitor:
                selected.add(state.primary_monitor)
                if state.primary_monitor_unit:
                    units[state.primary_monitor] = state.primary_monitor_unit
            if state.primary_monitor_kind != "integrated":
                selected.add("exposure_time")
        else:
            selected.update(state.monitor_corrections or ())
            if state.normalize_exposure:
                selected.add("exposure_time")

    raw_group = existing.get("auxillary", {}) if existing is not None else {}
    result = {"@NX_class": "NXcollection"}
    for name in sorted(selected.union(scan.auxillary_counters)):
        value = getattr(scan, name, None)
        if value is None:
            continue
        if name in selected:
            shape = (len(scan),)
            reading = np.asarray(value)
            if reading.size == 1:
                reading = np.broadcast_to(reading.reshape(()), shape)
            if reading.shape != shape:
                raise ValueError(
                    f"Expected {shape} readings for {name}, got {reading.shape}"
                )
            if name in raw_group:
                saved = raw_group[name]
                if not isinstance(saved, h5py.Dataset):
                    raise ValueError(f"Expected a raw counter dataset at {saved.name}")
                old = saved[()]
                if np.size(old) == 1:
                    old = np.broadcast_to(np.asarray(old).reshape(()), shape)
                if np.shape(old) != shape or not np.array_equal(old, reading):
                    raise ValueError(
                        f"Conflicting source-frame readings at {saved.name}"
                    )
                old_unit = saved.attrs.get("units", saved.attrs.get("unit"))
                if isinstance(old_unit, bytes):
                    old_unit = old_unit.decode()
                if name in units and old_unit and old_unit != units[name]:
                    raise ValueError(f"Conflicting units on {saved.name}: {old_unit!r}")
            value = reading
        result[name] = value
        if name in units and (name in selected or name not in raw_group):
            result[name + "@units"] = units[name]
    return result


def _roi_estimator_attributes(metadata, present, options, owner):
    """Describe the acquired estimators and the statistics of their pixel factors."""
    for region in ("croi", "bgroi"):
        for name in (region, "bgimg_" + region):
            if name in present:
                metadata[name + "@units"] = "counts"
                metadata[name + "@output_quantity"] = "roi_count_estimate"
                metadata[name + "@applied_corrections"] = _strings(())
        summed = "Cfactors_" + region
        denominator = summed + "_pix"
        for name in (region + "_pix", "bgimg_" + region + "_pix", denominator):
            if name in present:
                metadata[name + "@units"] = "pixel"
                metadata[name + "@statistic"] = "contributing_pixel_count"
        if summed in present:
            metadata[summed + "@units"] = "1"
            metadata[summed + "@statistic"] = "sum"
        combined = "Cfactor_" + region
        if combined in present:
            # The reduction multiplies the mean reference-map value by the
            # arm polarization factor. The saved sum alone is not the factor.
            metadata[combined + "@units"] = "1"
            metadata[combined + "@statistic"] = "mean_with_arm_factor"
            if options["polarization"] and not options["solid_angle"]:
                metadata[combined + "@source"] = owner + "/Pfactor_" + region
            elif denominator in present:
                metadata[combined + "@mean_denominator"] = owner + "/" + denominator
        polarization = "Pfactor_" + region
        if polarization in present:
            statistic = "unity"
            if options["polarization"]:
                statistic = (
                    "center_pixel"
                    if options.get("polarization_mode") == "center"
                    else "mean_with_arm_factor"
                )
            metadata[polarization + "@units"] = "1"
            metadata[polarization + "@statistic"] = statistic
            if options["polarization"]:
                metadata[polarization + "@pixel_selection"] = (
                    "center_pixel"
                    if statistic == "center_pixel"
                    else "calibrated_roi_mask"
                )
                metadata[polarization + "@arm_correction_region"] = "center_roi"
    for name in ("croi_variance", "bgroi_variance", "raw_croibg_variance",
                 "croi_bgroi_covariance"):
        if name in present:
            metadata[name + "@units"] = "counts^2"
            metadata[name + "@statistic"] = (
                "covariance" if name.endswith("covariance") else "variance"
            )
