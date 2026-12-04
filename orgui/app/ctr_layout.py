"""Public CTR extraction paths and correction names for measurement schema 4."""

import json
from collections.abc import Mapping

import h5py
import numpy as np
from silx.io.dictdump import dicttonx

from .config_data import (
    CORRECTION_STATUSES,
    CurveCorrectionRecord,
    _as_text,
    _read_string_array,
)

SCHEMA_VERSION = 4

# Entries describe the immutable settings actually used by this extraction.
PROFILE_PATHS = {
    "sample_incidence_rad": "sample_interception/incidence",
    "sample_azimuth_rad": "sample_interception/azimuth",
    "interception_method": "sample_interception/@method",
    "density_reference": "sample_interception/@density_reference",
    "wavelength_angstrom": "absolute_scale/wavelength",
    "unitcell_area_angstrom2": "absolute_scale/surface_unit_cell_area",
    "detector_efficiency_assumed": "absolute_scale/assumed_detector_efficiency",
    "external_transmission_assumed": "absolute_scale/assumed_external_transmission",
}
for _field in (
    "analytical",
    "shape",
    "shape_values",
    "profile_file",
    "profile_content",
    "profile_unit",
    "profile_center",
    "profile_offset_um",
    "profile_positions_m",
    "profile_density_per_m",
):
    PROFILE_PATHS[_field] = "illumination/beam_profile/" + {
        "profile_offset_um": "profile_offset",
        "profile_positions_m": "profile_positions",
        "profile_density_per_m": "profile_density",
    }.get(_field, _field)

COUNTER_FIELDS = {
    "base_croi": "croi",
    "base_bgroi": "bgroi",
    "base_croi_variance": "croi_variance",
    "base_bgroi_variance": "bgroi_variance",
    "base_croi_bgroi_covariance": "croi_bgroi_covariance",
    "combined_croi_factor": "Cfactor_croi",
    "combined_bgroi_factor": "Cfactor_bgroi",
    "polarization_croi_factor": "Pfactor_croi",
    "polarization_bgroi_factor": "Pfactor_bgroi",
    "vertical_intercepted_fraction": "vertical_intercepted_fraction",
    "horizontal_intercepted_fraction": "horizontal_intercepted_fraction",
    "intercepted_fraction": "intercepted_fraction",
}
INTERCEPTION_COUNTERS = (
    "interception_valid",
    "interception_required",
    "interception_error_H",
)

# Correction labels stored in ``applied_corrections``. These strings are
# stored data read back by post-processing scripts: never rename them.
FOOTPRINT_LABEL = "footprint"
ACCEPTANCE_LABEL = "out_of_plane_acceptance"
#: Labels the rocking F2_hkl reduction appends after the photon labels and
#: the normalization label, in stored order.
ROCKING_F2_LABELS = (
    FOOTPRINT_LABEL,
    "lorentz",
    "rod_interception",
    ACCEPTANCE_LABEL,
)


def counter_recipe(
    stem="croibg",
    *,
    polarization=False,
    solid_angle=False,
    normalization=None,
    calibrated=False,
    footprint=False,
    acceptance=False,
):
    """Return the stored counter name and its ordered UTF-8 correction labels.

    Normalization is the applied source operation, either monitor or exposure.
    Calibrated sources divide by incident photon count Q rather than relative fluence.
    """
    if normalization not in (None, "monitor", "exposure"):
        raise ValueError(f"Unknown normalization source {normalization!r}")
    if calibrated and normalization is None:
        raise ValueError("A calibrated counter requires an applied fluence divisor")
    tokens = []
    labels = []
    for applied, token, label in (
        (polarization, "p", "polarization"),
        (solid_angle, "s", "solid_angle"),
        (
            normalization,
            "q" if calibrated else "m" if normalization == "monitor" else "e",
            normalization,
        ),
        (footprint, "f", FOOTPRINT_LABEL),
        (acceptance, "a", ACCEPTANCE_LABEL),
    ):
        if applied:
            tokens.append(token)
            labels.append(label)
    return stem + ("_" + "".join(tokens) if tokens else ""), labels


class _ConvertedField:
    """Apply a unit or uncertainty conversion only after HDF5 selection."""

    def __init__(self, dataset, operation):
        self.dataset = dataset
        self.operation = operation
        self.shape = dataset.shape
        self.ndim = dataset.ndim
        self.dtype = np.dtype(float)

    def __getitem__(self, index):
        return self.operation(self.dataset[index])

    def __array__(self, dtype=None, copy=None):
        result = np.asarray(self[()], dtype=dtype)
        return result.copy() if copy else result


def declared_version(group):
    """Return the declared measurement version or None for historical files."""
    value = (
        group.attrs.get("orgui_schema_version")
        if hasattr(group, "attrs")
        else group.get("@orgui_schema_version")
    )
    if value is None:
        return None
    if value != SCHEMA_VERSION:
        raise ValueError(f"Unsupported CTR measurement schema version {value!r}")
    return SCHEMA_VERSION


def _stored_value(dataset):
    if isinstance(dataset, h5py.Dataset):
        if dataset.ndim:
            return dataset
        dataset = dataset[()]
    if isinstance(dataset, bytes):
        return dataset.decode()
    return dataset


def _settings_dict(group):
    values = {}
    for key, node in group.items():
        if isinstance(node, h5py.Group):
            values[key] = _settings_dict(node)
        else:
            data = node.asstr() if h5py.check_string_dtype(node.dtype) else node
            value = data[()]
            values[key] = value.tolist() if hasattr(value, "tolist") else value
    return values


def read_extraction(group):
    """Read immutable v4 extraction metadata, keeping sampled counters lazy."""
    if declared_version(group) != SCHEMA_VERSION:
        raise ValueError("Expected a declared CTR measurement schema")
    try:
        return _read_extraction(group)
    except (KeyError, TypeError, AttributeError) as error:
        raise ValueError(
            f"Incomplete v4 CTR extraction at {group.name}: {error}"
        ) from error


def _read_extraction(group):
    rocking = "rois" in group
    owner = "rois" if rocking else "counters"
    counters = group[owner]
    path = _as_text(group.attrs["structure_factor_input"])
    if path not in (owner + "/croibg", owner + "/croibg_p"):
        raise ValueError(f"Invalid v4 structure_factor_input {path!r}")
    base = group[path]
    error = group[path + "_errors"]
    if rocking:
        diagnostic = _as_text(counters.attrs["default"])
        if "/" in diagnostic or diagnostic not in counters:
            raise ValueError(f"Missing v4 rocking diagnostic {diagnostic!r}")
        if any(
            counters[diagnostic + suffix].shape != base.shape
            for suffix in ("", "_errors")
        ):
            raise ValueError(
                f"Inconsistent v4 rocking diagnostic shape for {diagnostic}"
            )
    if error.shape != base.shape:
        raise ValueError(f"Counting error shape differs from {path}")
    for attr in ("scale_convention", "units"):
        if _as_text(base.attrs[attr]) != _as_text(error.attrs[attr]):
            raise ValueError(f"Mismatched {attr} on {path} and its error")
    normalization = group["normalization"]
    illumination = group["illumination"]
    fields = dict(
        algorithm=_as_text(group.attrs["curve_algorithm"]),
        output_quantity=_as_text(base.attrs["output_quantity"]),
        scale_convention=_as_text(normalization.attrs["scale_convention"]),
        base_croibg=base,
        base_croibg_variance=_ConvertedField(error, np.square),
        pixel_correction_status=_as_text(counters.attrs["pixel_correction_status"]),
        illumination_status=_as_text(illumination.attrs["status"]),
        normalization_status=_as_text(normalization.attrs["status"]),
    )
    if fields["algorithm"] not in {
        "framewise_ctr_total_flux_v1",
        "shape_interception_total_flux_v1",
        "shape_interception_legacy_v1",
        "legacy_rocking_roi_v2",
        "legacy_stationary_roi_v2",
    }:
        raise ValueError(f"Unsupported v4 CTR curve algorithm {fields['algorithm']!r}")
    if base.ndim != (2 if rocking else 1):
        raise ValueError(f"Invalid dimensions for v4 {path}")
    corrections = tuple(
        _as_text(v) for v in np.atleast_1d(base.attrs["applied_corrections"])
    )
    expected = ("polarization",) if path.endswith("_p") else ()
    error_corrections = tuple(
        _as_text(v) for v in np.atleast_1d(error.attrs["applied_corrections"])
    )
    if corrections != expected or error_corrections != expected:
        raise ValueError(f"Inconsistent applied_corrections on {path} or its error")
    if fields["scale_convention"].startswith("total_flux_calibrated") and (
        fields["normalization_status"] == "applied"
    ):
        c = group.get("absolute_scale/relative_to_photons")
        if c is None or c.shape != () or not np.isfinite(c[()]) or c[()] <= 0:
            raise ValueError(
                "Calibrated v4 fluence requires positive relative_to_photons"
            )
    for key in (
        "pixel_correction_status",
        "illumination_status",
        "normalization_status",
    ):
        if fields[key] not in CORRECTION_STATUSES:
            raise ValueError(f"Invalid v4 {key}: {fields[key]!r}")
    for name, key in COUNTER_FIELDS.items():
        if key in counters:
            fields[name] = counters[key]
    if "vertical_intercepted_fraction" in illumination.attrs:
        target = _as_text(illumination.attrs["vertical_intercepted_fraction"])
        if target != owner + "/C_flux_on_sample":
            raise ValueError(f"Invalid v4 vertical intercepted fraction {target!r}")
        fields["vertical_intercepted_fraction"] = group[target]
    if "uncertainty_model" in counters.attrs:
        fields["roi_uncertainty_model"] = _as_text(counters.attrs["uncertainty_model"])
        if fields["roi_uncertainty_model"] == "poisson":
            for region in ("croi", "bgroi"):
                if region in counters:
                    fields.setdefault(f"base_{region}_variance", counters[region])
    if "components" in normalization:
        values = normalization["components"][()]
        fields["normalization_components"] = tuple(
            _read_string_array(values)
            if values.dtype == np.uint8
            else [_as_text(value) for value in np.atleast_1d(values)]
        )
    if "divisor_kind" in normalization.attrs:
        fields["normalization_unit"] = _as_text(normalization.attrs["divisor_kind"])
    if fields["normalization_status"] == "applied":
        unit = fields.get("normalization_unit")
        if unit not in {"relative_fluence", "photons", "legacy_counter_product"}:
            raise ValueError(f"Invalid applied v4 normalization kind {unit!r}")
        if not fields.get("normalization_components"):
            raise ValueError("Missing applied v4 normalization components")
        if (unit == "photons") != fields["scale_convention"].startswith(
            "total_flux_calibrated"
        ):
            raise ValueError(
                "Inconsistent v4 calibration scale and fluence divisor kind"
            )
    if "C_norm" in counters:
        fields["normalization_divisor"] = counters["C_norm"]
    if "convention" in illumination.attrs:
        convention = _as_text(illumination.attrs["convention"])
        if convention not in {"total_flux_H", "legacy_C_illum_area"}:
            raise ValueError(f"Unknown v4 illumination convention {convention!r}")
        fields["illumination_convention"] = convention
        key = "C_illumination" if convention == "total_flux_H" else "C_illum_area"
        fields["illumination_divisor"] = counters.get(key)
    for correction in ("normalization", "illumination"):
        if (
            fields[correction + "_status"] == "applied"
            and fields.get(correction + "_divisor") is None
        ):
            raise ValueError(f"Missing applied {correction} divisor in v4 extraction")
        divisor = fields.get(correction + "_divisor")
        if (
            divisor is not None
            and np.broadcast_shapes(base.shape, divisor.shape) != base.shape
        ):
            raise ValueError(f"Invalid {correction} divisor shape for {path}")
    coords = counters if rocking else group.get("pixelcoord", {})
    for name, key in (
        ("roi_x", "x"),
        ("roi_y", "y"),
        ("roi_width", "hsize" if rocking else "hsize_corr"),
        ("roi_height", "vsize" if rocking else "vsize_corr"),
    ):
        fields[name] = coords.get(key)
    for axis in ("x", "y"):
        for edge in ("start", "stop"):
            key = f"{axis}_{edge}"
            fields["roi_" + key] = coords.get(key)
    arms = counters if rocking else group.get("detector_arm", {})
    for name in ("gamma_arm", "delta_arm"):
        fields[name] = arms.get(name)
    angles = counters if rocking else group.get("sixc_angles", {})
    if "alpha" in angles:
        fields["alpha"] = _ConvertedField(angles["alpha"], np.deg2rad)
    if "lorentz_mode" in group.attrs:
        fields["lorentz_mode"] = _as_text(group.attrs["lorentz_mode"])
    profile = {}
    for name, target in PROFILE_PATHS.items():
        if "/@" in target:
            parent, attr = target.split("/@")
            if parent in group and attr in group[parent].attrs:
                profile[name] = _as_text(group[parent].attrs[attr])
        elif target in group:
            profile[name] = _stored_value(group[target])
    if "sample_interception/settings" in group:
        profile["sample_interception_json"] = json.dumps(
            _settings_dict(group["sample_interception/settings"])
        )
    for name in INTERCEPTION_COUNTERS:
        if name in counters:
            profile[name] = counters[name]
    return CurveCorrectionRecord(profile_provenance=profile, **fields)


def write_measurement(group, mapping, compression):
    """Write a staged NeXus measurement with compression on numeric arrays.

    silx converts string arrays to variable-length HDF5 data. Some HDF5
    versions skip filter setup for those types, leaving Blosc without a
    valid element size when the dataset is flushed.
    """
    if compression is None:
        dicttonx(mapping, group)
        return
    filters = (dict(compression) if isinstance(compression, Mapping)
               else {"compression": compression})
    numeric = {}

    def _separate_arrays(node, prefix):
        metadata = {}
        for key, value in node.items():
            if "@" in key or key.startswith(">"):
                metadata[key] = value
                continue
            path = prefix + key
            if isinstance(value, Mapping):
                value = _separate_arrays(value, path + "/")
            elif isinstance(value, (np.ndarray, list, tuple, h5py.Dataset)):
                array = np.asarray(value) if isinstance(value, (list, tuple)) else value
                if array.ndim and array.dtype.kind in "biufc":
                    numeric[path] = array
                    continue
            metadata[key] = value
        return metadata

    metadata = _separate_arrays(mapping, "")
    # Write the targets first. silx can then attach their attributes and
    # resolve NeXus links using the original group hierarchy.
    if numeric:
        dicttonx(numeric, group, add_nx_class=False, create_dataset_args=filters)
    dicttonx(metadata, group)


def finalize_ctr_links(group):
    """Pin the displayed v4 signal, errors and axes to their local HDF5 objects.

    silx encodes links in its NeXus dictionary as soft links. Resolve them
    before a staged result is moved so later result renames are also safe.
    """
    if declared_version(group) != SCHEMA_VERSION:
        return
    if "rois" in group and "configuration/instrument/detector_SXRD" in group:
        # Configuration saves replace the editable configuration group. Keep
        # the exact detector used for extraction reachable after those saves.
        arm = group.require_group("detector_arm")
        arm.attrs["NX_class"] = "NXcollection"
        if "detector_calibration" not in arm:
            arm["detector_calibration"] = group[
                "configuration/instrument/detector_SXRD"
            ]
    applied = group.get("illumination/beam_profile")
    configured = group.get("configuration/orgui/integration_corrections/beam_shape")
    if applied is not None and configured is not None:
        # The applied profile survives a configuration save, which unlinks the
        # previous snapshot. Only join the embedded data if both copies agree.
        for key in (
            "profile_positions",
            "profile_density",
            "profile_content",
            "shape_values",
        ):
            if key not in applied or key not in configured:
                continue
            target, snapshot = applied[key], configured[key]
            if (
                target.id == snapshot.id
                or target.shape != snapshot.shape
                or target.dtype != snapshot.dtype
                or len(snapshot.attrs)
            ):
                continue
            if np.array_equal(target[()], snapshot[()]):
                del configured[key]
                configured[key] = target
    nodes = [group]
    if "rois" in group:
        nodes.append(group["rois"])
    for node in nodes:
        if node.attrs.get("NX_class") != "NXdata":
            continue
        for key in list(node):
            link = node.get(key, getlink=True)
            if isinstance(link, h5py.SoftLink):
                target = node[key]
                del node[key]
                node[key] = target


def finalize_measurements(parent, mapping, path=""):
    """Resolve links for measurement results included in a NeXus write."""
    if mapping.get("@orgui_schema_version") == SCHEMA_VERSION and (
        "counters" in mapping or "rois" in mapping
    ):
        finalize_ctr_links(parent[path] if path else parent)
    for key, value in mapping.items():
        if isinstance(value, dict):
            finalize_measurements(parent, value, f"{path}/{key}" if path else key)
