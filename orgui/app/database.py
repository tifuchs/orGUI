# /*##########################################################################
#
# Copyright (c) 2020-2025 Timo Fuchs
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
__author__ = "Timo Fuchs"
__copyright__ = "Copyright 2020-2025 Timo Fuchs"
__license__ = "MIT License"
__version__ = "1.3.0"
__maintainer__ = "Timo Fuchs"
__email__ = "tfuchs@cornell.edu"

import silx.gui.hdf5
from silx.gui import icons
from silx.gui.data import DataViewerFrame
from silx.gui.hdf5.Hdf5TreeModel import Hdf5TreeModel
from silx.gui import qt
import tempfile
import silx.io.h5py_utils
from silx.io import nxdata
import silx.io.utils
import h5py

import datetime
import json
import os
import traceback
import time
import uuid
from collections.abc import Mapping
from contextlib import ExitStack, closing

import numpy as np

from .. import resources
from ..datautils.xrayutils.corrections import detector, measurement
from .ctr_extraction import _external_exit
from .ctr_layout import declared_version, finalize_measurements
from .config_data import CURVE_CORRECTIONS_GROUP, ConfigData, ConfigHandler
from .rocking_virtual_angles import _delete_angle_node, _rename_angle_node

import logging
from silx.io.dictdump import dicttonx

logger = logging.getLogger(__name__)


def _absolute_f2_source(roi):
    """Find the extraction that supplied an absolutely scaled, reduced F2."""
    if declared_version(roi):
        has_pair = "counters/R_hkl" in roi and "counters/R_hkl_errors" in roi
        return roi if has_pair else None
    if "counters/F2_hkl" not in roi:
        return None
    reduction = roi.get("reduction")
    if reduction is None:
        scale = roi.get(f"{CURVE_CORRECTIONS_GROUP}/identity/scale_convention")
        if scale is not None and scale.asstr()[()] == "total_flux_calibrated":
            return roi
    else:
        # A missing H at extraction can be supplied during rocking reduction.
        # The reduction records whether H and detector acceptance were applied.
        attrs = reduction.attrs
        valid = reduction.get("detector_acceptance_valid")
        has_acceptance = (
            attrs.get("acceptance_applied") if valid is None
            else valid.shape == roi["counters/F2_hkl"].shape and np.any(valid[()])
        )
        if (
            attrs.get("scale_convention") in (
                "total_flux_calibrated", "total_flux_calibrated_incomplete"
            )
            and has_acceptance
            and attrs.get("illumination_convention") == "total_flux_H"
            and attrs.get("active_area_applied")
        ):
            return roi.parent.parent
    return None


def _reflectivity_curve(roi, source):
    """Convert the saved F2 and its counting error to dimensionless reflectivity."""
    if declared_version(roi):
        return roi["counters/R_hkl"][()], roi["counters/R_hkl_errors"][()]
    profile = source[CURVE_CORRECTIONS_GROUP]["profile"]
    angles = roi["sixc_angles"]
    if angles.attrs["unit"] != "deg":
        raise ValueError("Expected saved six-circle angles in degrees")
    alpha = np.deg2rad(angles["alpha"][()])
    gamma = np.deg2rad(angles["gamma"][()])
    # The legacy stationary writer saved the crystal exit circle. Use the
    # external ray to check the physical horizon, including on tilted samples.
    external_gamma = gamma
    if source == roi:
        index = source.get("configuration/orgui/refraction_index")
        if index is not None and index[()] != 1.0:
            external_gamma = _external_exit(gamma, index[()])

    def motor(name):
        return np.deg2rad(angles[name][()]) if name in angles else 0.0

    incidence, exit_angle = measurement.surface_glancing_angles(
        alpha, external_gamma, motor("delta"), motor("omega"),
        motor("chi"), motor("phi"),
    )
    physical = (incidence > 0) & (exit_angle > 0)
    if source == roi:
        # Historical F² already contains sin(footprint incidence) and
        # abs(sin(crystal exit)). Undo precisely those factors to recover the
        # yield per intercepted photon, including when a tilted sample was used.
        incidence = (profile["sample_incidence_rad"][()]
                     if "sample_incidence_rad" in profile else alpha)
        exit_angle = np.abs(gamma)
        physical &= (incidence > 0) & (exit_angle > 0)
        switch = roi.get(
            "configuration/orgui/integration_corrections/switches/use_polarization"
        )
        if switch is not None and not bool(switch[()]):
            # Polarization was not divided out of the saved F². Its stored
            # inverse factor is then not a polarization (0 when none was
            # accumulated), so the conversion must use no polarization.
            polarization = 1.0
        else:
            inverse = roi["counters/Pfactor_croi"][()]
            with np.errstate(divide="ignore", invalid="ignore"):
                polarization = np.where(
                    np.isfinite(inverse) & (inverse > 0), 1.0 / inverse, np.nan
                )
    else:
        config = source["configuration"]
        switches = config["orgui/integration_corrections/switches"]
        polarization = 1.0
        if switches["use_polarization"][()]:
            calibration = config["instrument/detector_SXRD"]
            polarization = detector.polarization_from_surface_angles(
                alpha, gamma, np.deg2rad(angles["delta"][()]),
                calibration["polarization_axis"][()], calibration["polarization"][()],
            )
    if source != roi and "reduction/detector_acceptance_valid" in roi:
        physical = physical & roi["reduction/detector_acceptance_valid"][()]
    factor = measurement.reflectivity_from_structure_factor(
        1.0, profile["wavelength_angstrom"][()], profile["unitcell_area_angstrom2"][()],
        np.where(physical, incidence, np.nan), np.where(physical, exit_angle, np.nan),
        polarization=polarization,
    )
    counters = roi["counters"]
    return counters["F2_hkl"][()] * factor, counters["F2_hkl_errors"][()] * factor


def config_data_to_json(config):
    """Convert :class:`ConfigData` to the central JSON representation."""
    if not isinstance(config, ConfigData):
        raise TypeError("config must be a ConfigData instance")
    return config.to_json_dict()


def config_data_from_json(values):
    """Create :class:`ConfigData` from the central JSON representation."""
    return ConfigData.from_json_dict(values)


class DBCloseError(IOError):
    pass


class DBUnavailableError(IOError):
    """Raised if an operation requires a database file, but none is open."""


def _set_public_attr(obj, key, value, rollback):
    attrs = obj.attrs
    if key in attrs:
        old = attrs[key]
        if np.array_equal(old, value):
            return
        rollback.callback(attrs.__setitem__, key, old)
        attrs[key] = value
    else:
        attrs[key] = value
        rollback.callback(attrs.__delitem__, key)


def _merge_scan_tree(staged, public, rollback, path=""):
    """Add staged scan objects; restore original links and defaults on failure."""
    for key in staged:
        child = staged[key]
        if key not in public:
            public[key] = child
            rollback.callback(public.__delitem__, key)
            continue
        if path == "measurement":
            raise ValueError(f"Result path already exists: {public.name}/{key}")
        old = public[key]
        if isinstance(child, h5py.Group):
            _merge_scan_tree(child, old, rollback, (path + "/" + key).lstrip("/"))
            continue
        # Historical acquisition channels can hold one scalar for all frames.
        # A shared channel can be expanded only when every reading agrees.
        if (path == "auxillary" and old.size == 1 and child.ndim == 1
                and old.shape != child.shape
                and np.all(child[()] == np.asarray(old[()]).reshape(()))):
            for attr in old.attrs:
                if attr not in child.attrs:
                    child.attrs[attr] = old.attrs[attr]
            del public[key]
            rollback.callback(public.__setitem__, key, old)
            public[key] = child
            rollback.callback(public.__delitem__, key)
        else:
            for attr in child.attrs:
                if attr not in old.attrs:
                    _set_public_attr(old, attr, child.attrs[attr], rollback)
    for key in staged.attrs:
        update_default = key == "default" and path in ("", "measurement")
        if key not in public.attrs or update_default:
            _set_public_attr(public, key, staged.attrs[key], rollback)


def _publish_stationary(file, mapping, compression):
    """Expose all results of a stationary integration only after link validation."""
    work = file.require_group(RockingBatchWriter.WORK_ROOT)
    job = uuid.uuid4().hex
    staged = work.create_group(job)
    try:
        dicttonx(mapping, file, h5path=staged.name, update_mode="add",
                 create_dataset_args={"compression": compression})
        finalize_measurements(staged, mapping)
        file.flush()
        with ExitStack() as rollback:
            for name in mapping:
                measurement = staged[name]["measurement"]
                if ("default" in measurement.attrs
                        and measurement.attrs["default"] not in measurement):
                    del measurement.attrs["default"]
                    if len(measurement):
                        measurement.attrs["default"] = next(iter(measurement))
                if name in file:
                    _merge_scan_tree(staged[name], file[name], rollback)
                else:
                    file[name] = staged[name]
                    rollback.callback(file.__delitem__, name)
            del work[job]
            if not len(work):
                del file[RockingBatchWriter.WORK_ROOT]
            file.flush()
            rollback.pop_all()
    finally:
        if file.id.valid:
            if job in work:
                del work[job]
            if work.name and not len(work):
                del file[RockingBatchWriter.WORK_ROOT]


def _capture_external_virtual_data(source, output):
    """Snapshot externally backed virtual data while the original paths resolve."""
    replacements = {}
    def snapshot(path, copied):
        if (isinstance(copied, h5py.Dataset) and copied.is_virtual
                and any(m.file_name != "." for m in copied.virtual_sources())):
            original = source[path]
            local = output.create_dataset(
                None, shape=original.shape, dtype=original.dtype,
                chunks=True if original.shape else None,
            )
            if original.shape == ():
                local[()] = original[()]
            elif original.size:
                for selection in local.iter_chunks():
                    local[selection] = original[selection]
            local.attrs.update(copied.attrs)
            replacements[copied.id] = local

    output.visititems(snapshot)
    if not replacements:
        return
    # A saved signal may have several hard links, including display aliases in
    # other groups. Retain the original IDs until all links are replaced.
    # Collect the groups before changing the links being visited by HDF5.
    groups = [output]
    # Expanded external links may expose an object's original path under a
    # different prefix. Resolve references by identity in their source file.
    targets = {}

    def identity(obj):
        return obj.file.filename, h5py.h5o.get_info(obj.id).addr

    def collect_groups(path, obj):
        if isinstance(obj, h5py.Group):
            groups.append(obj)
        original = source.get(path)
        if original is not None:
            targets[identity(original)] = path

    targets[identity(source)] = "/"
    output.visititems(collect_groups)
    for group in groups:
        for key in list(group):
            if isinstance(group.get(key, getlink=True), h5py.HardLink):
                local = replacements.get(group[key].id)
                if local is not None:
                    del group[key]
                    group[key] = local

    dimensions = []

    def visit_refs(path, obj):
        original = source.get(path)
        if original is None:
            return
        # HDF5 keeps dimension-scale attachments as a pair of compound and
        # variable-length references. Recreate both sides with its native API.
        if isinstance(obj, h5py.Dataset):
            if "DIMENSION_LIST" in original.attrs:
                for idx, dimension in enumerate(original.dims):
                    for scale in dimension.values():
                        dimensions.append((obj, idx, output[targets[identity(scale)]]))
            for key in ("DIMENSION_LIST", "REFERENCE_LIST"):
                if key in obj.attrs:
                    del obj.attrs[key]
        for key in obj.attrs:
            dtype = obj.attrs.get_id(key).dtype
            if _contains_refs(dtype):
                data = np.asarray(obj.attrs[key], dtype=dtype)
                prior = np.asarray(original.attrs[key], dtype=dtype)
                if _remap_refs(prior, data, dtype, original.file, resolve):
                    obj.attrs.modify(key, data)
        if isinstance(obj, h5py.Dataset) and _contains_refs(obj.dtype):
            # Reference vectors (e.g. dimension scales) are usually very small.
            # Keep the first dimension bounded for large external acquisitions.
            selections = (
                (slice(i, i + 256) for i in range(0, obj.shape[0], 256))
                if obj.shape else [()]
            )
            for selection in selections:
                data = np.asarray(obj[selection], dtype=obj.dtype)
                prior = np.asarray(original[selection], dtype=obj.dtype)
                if _remap_refs(prior, data, obj.dtype, original.file, resolve):
                    obj[selection] = data

    def resolve(obj):
        path = targets.get(identity(obj))
        return output[path] if path is not None else None

    visit_refs("/", output)
    output.visititems(visit_refs)
    for dataset, axis, scale in dimensions:
        dataset.dims[axis].attach_scale(scale)


def _contains_refs(dtype):
    if h5py.check_ref_dtype(dtype):
        return True
    if dtype.names:
        return any(_contains_refs(dtype[name]) for name in dtype.names)
    if dtype.subdtype:
        return _contains_refs(dtype.subdtype[0])
    element = h5py.check_vlen_dtype(dtype)
    return isinstance(element, np.dtype) and _contains_refs(element)


def _remap_refs(prior, data, dtype, source, resolve):
    """Retarget object and region references to their final named objects."""
    changed = False
    if dtype.names:
        for field in dtype.names:
            if _contains_refs(dtype[field]):
                changed |= _remap_refs(
                    prior[field], data[field], dtype[field], source, resolve
                )
    elif dtype.subdtype:
        return _remap_refs(prior, data, dtype.subdtype[0], source, resolve)
    elif h5py.check_ref_dtype(dtype):
        for idx in np.ndindex(data.shape):
            ref = prior[idx]
            if not ref:
                continue
            local = resolve(source[ref])
            if local is not None:
                if isinstance(ref, h5py.RegionReference):
                    with closing(h5py.h5r.get_region(ref, source.id)) as space:
                        ref = h5py.h5r.create(
                            local.id, b".", h5py.h5r.DATASET_REGION, space
                        )
                else:
                    ref = local.ref
                data[idx] = ref
                changed = True
    else:
        for idx in np.ndindex(data.shape):
            changed |= _remap_refs(
                prior[idx], data[idx], h5py.check_vlen_dtype(dtype), source, resolve
            )
    return changed


class RockingBatchWriter:
    """Stage bounded counters and publish complete ordinary rocking groups.

    All methods run on the collecting thread. Removing temporary datasets
    does not guarantee that HDF5 releases their space to the filesystem.
    """

    WORK_ROOT = "_orgui_integration_work"
    _allow_empty_rois = False

    def __init__(self, database, frames, rois, *, background=False):
        if frames < 1 or rois < 0 or (rois == 0 and not self._allow_empty_rois):
            raise ValueError("Rocking staging requires frames and ROIs")
        self.database = database
        self.file = database._requireOpenFile()
        self.job_id = uuid.uuid4().hex
        self.path = f"/{self.WORK_ROOT}/{self.job_id}"
        self.group = self.file.require_group(self.path)
        self.frames = frames
        self.rois = rois
        self.published = []
        compression = getattr(database, "compression", None)
        self.filters = (
            dict(compression)
            if isinstance(compression, Mapping)
            else {"compression": compression}
        )
        try:
            self.group.attrs["state"] = "extracting"
            self.group.attrs["frames"] = frames
            self.group.attrs["rois"] = rois
            self._allocate(background)
            self.group.create_dataset("committed_frames", shape=(frames,), dtype=bool)
        except Exception:
            try:
                del self.file[self.path]
                if not len(self.file[self.WORK_ROOT]):
                    del self.file[self.WORK_ROOT]
                self._flush()
            except Exception:
                logger.warning("Cannot clean failed integration setup", exc_info=True)
            raise
        self._rows = {}

    def _allocate(self, background):
        self.counts = [
            self.group.create_dataset(
                f"counters/{i}", shape=(self.rois, self.frames),
                dtype=np.float64,
                chunks=(min(self.rois, 32), min(self.frames, 64)),
                **self.filters,
            )
            for i in range(12 if background else 8)
        ]

    def _write_metadata(self, parent, mapping):
        dicttonx(mapping, parent, update_mode="add",
                 create_dataset_args=self.filters)

    def _flush(self):
        try:
            self.database._requireOpenFile()
            self.file.flush()
            self.database._requireOpenFile()
        except Exception:
            if (not getattr(self, "_publishing", False)
                    and hasattr(self.database, "closeSafe")):
                self.database.closeSafe()
            raise

    def write_frames(self, start, buffer):
        """Write a ``(counter-group, frame, ROI, 4)`` batch and commit it."""
        stop = start + buffer.shape[1]
        for field, dataset in enumerate(self.counts):
            for row in range(0, self.rois, 32):
                tile = buffer[field // 4, :, row : row + 32, field % 4]
                dataset[row : row + 32, start:stop] = np.ascontiguousarray(tile.T)
        self._flush()
        self.group["committed_frames"][start:stop] = True
        self._flush()

    def read_curves(self, start, stop):
        """Read bounded counters as twelve ``(frame, ROI)`` arrays."""
        arrays = [np.asarray(d[start:stop]).T for d in self.counts]
        arrays.extend(np.zeros_like(arrays[0]) for _ in range(12 - len(arrays)))
        return arrays

    @staticmethod
    def _is_row_field(path, value):
        if path.startswith("rois/"):
            # One-dimensional factors describe the acquisition frame axis.
            if path.split("/")[-1] in {
                "C_norm", "C_illumination", "C_illum_area",
                "vertical_intercepted_fraction", "horizontal_intercepted_fraction",
                "intercepted_fraction",
                "interception_valid", "interception_required", "interception_error_H",
            }:
                return np.ndim(value) == 2
            return True
        return (path in {"sample_interception/incidence", "sample_interception/azimuth"}
                and np.ndim(value) == 2)

    @staticmethod
    def _tile_size(data):
        signal = data["rois"].get("@default", "croibg")
        return np.shape(data["rois"][signal])[0]

    @staticmethod
    def _write_field_attributes(group, mapping):
        for key, value in mapping.items():
            if value is None or key.startswith("@") or "@" not in key:
                continue
            field, attr = key.split("@", 1)
            attrs = group[field].attrs
            # Each result has one recipe. Later curve tiles may introduce an
            # optional field, but rewriting existing variable-length attributes
            # on every tile repeatedly allocates HDF5 heap storage.
            if attr not in attrs:
                attrs[attr] = value

    def append_tile(self, name, data):
        """Append curve rows while preserving existing NeXus metadata."""
        group = self.group.require_group(f"results/{name}")
        offset = self._rows.get(name, 0)
        size = self._tile_size(data)

        def write(parent, mapping, prefix=""):
            for key, value in mapping.items():
                path = prefix + key
                if value is None:
                    continue
                if key.startswith("@"):
                    if key[1:] not in parent.attrs:
                        parent.attrs[key[1:]] = value
                elif "@" in key:
                    continue
                elif isinstance(value, dict):
                    write(parent.require_group(key), value, path + "/")
                elif self._is_row_field(path, value) and not isinstance(value, str):
                    value = np.atleast_1d(value)
                    if value.shape[0] != size:
                        raise ValueError(f"Curve row mismatch in {path}")
                    if key not in parent:
                        parent.create_dataset(
                            key,
                            shape=(0,) + value.shape[1:],
                            maxshape=(None,) + value.shape[1:],
                            dtype=value.dtype,
                            chunks=True,
                            **self.filters,
                        )
                    dataset = parent[key]
                    dataset.resize(offset + size, axis=0)
                    dataset[offset : offset + size] = value
                elif key not in parent:
                    dicttonx({key: value}, parent, update_mode="add")

            self._write_field_attributes(parent, mapping)

        write(group, data)
        self._rows[name] = offset + size
        self._flush()

    def _frames_complete(self):
        return np.all(self.group["committed_frames"][()])

    def _rocking_axis(self, scan_name, scan_metadata):
        """Resolve the acquisition motor before reusing an existing scan group."""
        path = f"{scan_name}/instrument/positioners"
        stored = self.file.get(path)
        current = (scan_metadata or {}).get(scan_name, {}).get("instrument", {})
        positioners = current.get("positioners", stored)
        names = [key for key in positioners or () if "@" not in key]
        if len(names) != 1:
            raise ValueError("Expected one rocking motor reading per frame")
        name = names[0]
        values = positioners[name]
        if np.shape(values) != (self.frames,):
            raise ValueError("Expected one rocking motor reading per frame")
        if stored is not None and len(stored):
            if set(stored) != {name}:
                raise ValueError("Rocking motor differs from the stored scan")
            if positioners is not stored:
                dataset = stored[name]
                if dataset.shape != np.shape(values) or not np.array_equal(
                    dataset[()], values, equal_nan=True,
                ):
                    raise ValueError(
                        f"Rocking motor {name!r} differs from the stored scan"
                    )
        return name

    def publish(self, scan_name, name, *, line_id=None, scan_metadata=None):
        """Publish a finished line and its metadata at the measurement path.

        Optional ``scan_metadata`` is a NeXus mapping keyed by scan name.
        Keep new scan metadata private until a complete line is available.
        """
        self._publishing = True
        try:
            with ExitStack() as rollback:
                target = self._publish(
                    scan_name, name, line_id, scan_metadata, rollback
                )
                rollback.pop_all()
        except Exception:
            # Give a usable file a chance to persist the rollback before detaching.
            self._publishing = False
            self._flush()
            raise
        finally:
            self._publishing = False
        if target:
            self.published.append(target)
        return target

    def _publish(self, scan_name, name, line_id, scan_metadata, rollback):
        if not self._frames_complete():
            raise ValueError("Cannot publish incomplete frame extraction")
        if not self._rows.get(name):
            return None
        source = f"{self.path}/results/{name}"
        target = f"/{scan_name}/measurement/{name}"
        if target in self.file:
            raise ValueError(f"Result path already exists: {target}")
        group = self.file[source]
        motor_name = (self._rocking_axis(scan_name, scan_metadata)
                      if declared_version(group) else None)
        if scan_metadata is not None and not self.published:
            metadata = self.group.require_group("scan_metadata")
            self._write_metadata(metadata, scan_metadata)
            self._flush()
            if scan_name not in self.file:
                self.file.move(f"{metadata.name}/{scan_name}", f"/{scan_name}")
                rollback.callback(
                    self.file.move, f"/{scan_name}", f"{metadata.name}/{scan_name}"
                )
            else:
                _merge_scan_tree(metadata[scan_name], self.file[scan_name], rollback)
        if motor_name is not None:
            from .ctr_layout import finalize_ctr_links

            # Include every acquisition frame, including those outside the
            # extraction windows of a particular sparse ROI.
            motor = self.file[f"{scan_name}/instrument/positioners/{motor_name}"]
            if motor_name in ("th", "mu") and "units" not in motor.attrs:
                _set_public_attr(motor, "units", "deg", rollback)
            if "rois/frame_angle" not in group:
                group["rois/frame_angle"] = motor
            finalize_ctr_links(group)
        group.attrs["orgui_batch_job"] = self.job_id
        for key in ("frame_batch", "curve_batch", "memory_mib", "workers"):
            if key in self.group.attrs:
                group.attrs[f"orgui_{key}"] = self.group.attrs[key]
        if line_id is not None:
            group.attrs["orgui_line_id"] = line_id
        self._flush()
        self.file.move(source, target)
        rollback.callback(self.file.move, target, source)
        _set_public_attr(self.file[scan_name], "default", "measurement", rollback)
        _set_public_attr(
            self.file[f"/{scan_name}/measurement"], "default", name, rollback
        )
        self._flush()
        return target

    def close(self, state="complete"):
        """Clean only this job's unpublished datasets and refresh results."""
        if not self.file.id.valid:
            return
        try:
            self.group.attrs["state"] = state
            self._flush()
        finally:
            # A transient metadata or flush failure can leave the file usable.
            # Remove this job's private links while preserving committed results.
            if self.file.id.valid:
                del self.file[self.path]
                root = self.file[self.WORK_ROOT]
                if not len(root):
                    del self.file[self.WORK_ROOT]
                self._flush()
                # The tree may have seen staging while processing Qt events.
                if hasattr(self.database, "sync_integration_results"):
                    self.database.sync_integration_results()


class _RockingFrameWriter(RockingBatchWriter):
    """Fill preallocated final datasets; publication moves links, not arrays.

    The private job group contains the actual output datasets. Raw counters
    are never copied to a second store. Only the collector accesses HDF5.
    Fully masked rows are compacted during finalization and trimmed once.
    """

    _COUNTERS = (
        "croi", "croi_pix", "bgroi", "bgroi_pix",
        "Cfactors_croi", "Cfactors_croi_pix",
        "Cfactors_bgroi", "Cfactors_bgroi_pix",
        "bgimg_croi", "bgimg_croi_pix", "bgimg_bgroi", "bgimg_bgroi_pix",
        "croi_variance", "bgroi_variance", "croi_bgroi_covariance",
        "raw_croibg_variance",
    )
    _FRAME_FIELDS = (
        "alpha", "theta", "delta", "gamma", "omega", "h", "k", "l",
        "Cfactor_croi", "Cfactor_bgroi", "Pfactor_croi", "Pfactor_bgroi",
        "axis", "gamma_arm", "delta_arm", "bgimg_croi", "bgimg_bgroi",
    )

    def __init__(self, database, frames, lines, *, frame_batch, curve_batch,
                 background=False, moments=False):
        self._lines = [(entry["result_name"], len(entry["xy"])) for entry in lines]
        self._frame_batch = frame_batch
        self._curve_batch = curve_batch
        self._datasets = {}
        self._capacities = dict(self._lines)
        self._raw_fields = self._COUNTERS[:16 if moments else 12 if background else 8]
        super().__init__(database, frames, sum(self._capacities.values()),
                         background=background)

    def _create_row_dataset(self, name, path, shape, dtype=np.float64):
        group = self.group.require_group(f"results/{name}")
        rows = self._capacities[name]
        shape = (rows,) + tuple(shape)
        # Raw counters are written by frame and later read by curve. Match
        # both batch boundaries so compressed chunks are neither rewritten
        # nor repeatedly decompressed for adjacent curve tiles. Derived
        # fields are written by complete curve and can use longer chunks.
        # Neither chunk shape dictates the size of an HDF5 write operation.
        if len(shape) == 2 and shape[1] == self.frames:
            chunk_rows = min(rows, self._curve_batch)
            if path in {f"rois/{key}" for key in self._raw_fields}:
                columns = min(self._frame_batch, self.frames)
            else:
                columns = min(self.frames, max(1, 256 * 1024 // (8 * chunk_rows)))
            chunks = (chunk_rows, columns)
        else:
            chunks = True
        dataset = group.create_dataset(
            path, shape=shape, maxshape=shape, dtype=dtype, chunks=chunks,
            fillvalue=np.nan if path.startswith("rois/croibg_bgimg") else None,
            rdcc_nbytes=0, **self.filters,
        )
        self._datasets[name][path] = dataset
        return dataset

    def _allocate(self, background):
        for name, _ in self._lines:
            self._datasets[name] = {}
            fields = set(self._raw_fields) | set(self._FRAME_FIELDS)
            for field in sorted(fields):
                self._create_row_dataset(name, f"rois/{field}", (self.frames,))
            for field in ("chi", "phi"):
                self._create_row_dataset(name, f"rois/{field}", (1,))
            for field in ("x", "y", "vsize", "hsize"):
                dtype = np.int64 if field in ("vsize", "hsize") else np.float64
                self._create_row_dataset(name, f"rois/{field}", (), dtype)

    def write_frames(self, start, buffer):
        """Write each line's frame block directly into its final counters."""
        stop = start + buffer.shape[1]
        offset = 0
        for name, size in self._lines:
            datasets = self._datasets[name]
            for field, key in enumerate(self._raw_fields):
                tile = buffer[field // 4, :, offset:offset + size, field % 4]
                datasets[f"rois/{key}"][:, start:stop] = np.ascontiguousarray(tile.T)
            offset += size
        # These markers certify in-process extraction, not crash recovery.
        # Publication flushes completed data; no per-batch fsync barrier.
        self.group["committed_frames"][start:stop] = True

    def read_line_curves(self, name, start, stop):
        """Read correction inputs from the final raw datasets for one line."""
        arrays = [
            self._datasets[name][f"rois/{key}"][start:stop].T
            for key in self._raw_fields
        ]
        arrays.extend(np.zeros_like(arrays[0]) for _ in range(12 - len(arrays)))
        return arrays

    def _write_metadata(self, parent, mapping):
        for key, value in mapping.items():
            if value is None:
                continue
            if key.startswith("@"):
                parent.attrs[key[1:]] = value
            elif "@" in key:
                continue
            elif isinstance(value, Mapping):
                self._write_metadata(parent.require_group(key), value)
            elif key not in parent:
                array = np.asarray(value)
                if array.dtype.kind == "U":
                    array = array.astype(h5py.string_dtype("utf-8"))
                parent.create_dataset(key, data=array)
        self._write_field_attributes(parent, mapping)

    def append_tile(self, name, data, *, source_rows=None):
        """Fill derived fields without extending or rewriting raw datasets."""
        offset = self._rows.get(name, 0)
        size = self._tile_size(data)
        compact = source_rows is not None and not np.array_equal(
            source_rows, np.arange(offset, offset + size)
        )
        if compact:
            # Output rows are always <= source rows, so forward compaction
            # cannot overwrite an unread later tile. Include denominator
            # counters which are intentionally absent from the legacy tile.
            for key in self._raw_fields:
                dataset = self._datasets[name][f"rois/{key}"]
                dataset[offset:offset + size] = dataset[source_rows]

        def write(parent, mapping, prefix=""):
            """Write one schema mapping directly into existing datasets."""
            for key, value in mapping.items():
                path = prefix + key
                if value is None:
                    continue
                if key.startswith("@"):
                    if key[1:] not in parent.attrs:
                        parent.attrs[key[1:]] = value
                elif "@" in key:
                    continue
                elif isinstance(value, Mapping):
                    write(parent.require_group(key), value, path + "/")
                elif self._is_row_field(path, value) and not isinstance(value, str):
                    if path in {f"rois/{k}" for k in self._raw_fields}:
                        continue
                    value = np.atleast_1d(value)
                    if value.shape[0] != size:
                        raise ValueError(f"Curve row mismatch in {path}")
                    dataset = self._datasets[name].get(path)
                    if dataset is None:
                        dataset = self._create_row_dataset(
                            name, path, value.shape[1:], value.dtype
                        )
                    dataset[offset:offset + size] = value
                elif key not in parent:
                    self._write_metadata(parent, {key: value})

            self._write_field_attributes(parent, mapping)

        write(self.group[f"results/{name}"], data)
        self._rows[name] = offset + size

    def publish(self, scan_name, name, *, line_id=None, scan_metadata=None):
        """Trim masked rows once, then publish the already-filled datasets."""
        size = self._rows.get(name, 0)
        if size:
            for dataset in self._datasets[name].values():
                if dataset.shape[0] != size:
                    dataset.resize(size, axis=0)
        return super().publish(scan_name, name, line_id=line_id,
                               scan_metadata=scan_metadata)


DEFAULT_FILTERS = {  # Filters available with h5py/libhdf5
    "Raw": None,
    "GZip": "gzip",
    "LZF": "lzf",
}

FILTERS = {**DEFAULT_FILTERS}

try:
    import hdf5plugin

    LOSSLESS_FILTERS = {
        "BZip2": hdf5plugin.BZip2(),
        "LZ4": hdf5plugin.LZ4(),
        "ZStd": hdf5plugin.Zstd(),
    }
    FILTERS.update(**LOSSLESS_FILTERS)

    BITSHUFFLE_FILTERS = {
        "Bitshuffle-lz4": hdf5plugin.Bitshuffle(cname="lz4"),
        "Bitshuffle-zstd": hdf5plugin.Bitshuffle(cname="zstd"),
    }
    FILTERS.update(**BITSHUFFLE_FILTERS)

    BLOSC_FILTERS = {}
    for cname in ("lz4", "blosclz", "lz4", "lz4hc", "snappy", "zlib", "zstd"):
        for shuffle_name, shuffle in [
            ("NoShuffle", hdf5plugin.Blosc.NOSHUFFLE),
            ("Shuffle", hdf5plugin.Blosc.SHUFFLE),
            ("BitShuffle", hdf5plugin.Blosc.BITSHUFFLE),
        ]:
            for clevel in [5]:  # (1, 3, 5, 9):
                BLOSC_FILTERS[f"Blosc-{cname}-{shuffle_name}-{clevel}"] = (
                    hdf5plugin.Blosc(cname=cname, clevel=clevel, shuffle=shuffle)
                )
    FILTERS.update(**BLOSC_FILTERS)

    BLOSC2_FILTERS = {}
    for cname in ("lz4", "blosclz", "lz4", "lz4hc", "zlib", "zstd"):
        for filters_name, filters in [
            ("NoFilter", hdf5plugin.Blosc2.NOFILTER),
            ("Shuffle", hdf5plugin.Blosc2.SHUFFLE),
            ("BitShuffle", hdf5plugin.Blosc2.BITSHUFFLE),
        ]:
            for clevel in [5]:  # (1, 3, 5, 9):
                BLOSC2_FILTERS[f"Blosc2-{cname}-{filters_name}-{clevel}"] = (
                    hdf5plugin.Blosc2(cname=cname, clevel=clevel, filters=filters)
                )
    FILTERS.update(**BLOSC2_FILTERS)


except Exception:
    logger.warning(
        "Unable to load hdf5plugin compression filters",
        exc_info=True,
        extra={"show_dialog": False},
    )


class DataBase(qt.QMainWindow):
    compression = FILTERS["Raw"]

    sigChangeRockingScan = qt.Signal(object)

    def __init__(self, plot, parent=None):
        qt.QMainWindow.__init__(self, parent)
        self.nxfile = None
        self._io_failed = False
        self._failed_filepaths = set()
        self._closing = False
        self.filedialogdir = os.getcwd()
        self.plot = plot
        self.config_target = parent
        self.config_handler = ConfigHandler(
            parent, create_dataset_args={"compression": self.compression}
        )

        self.view = silx.gui.hdf5.Hdf5TreeView()
        self.view.setSortingEnabled(True)

        # self.view.addContextMenuCallback(self.nexus_treeview_callback)
        # self.hdf5model = self.view.findHdf5TreeModel()

        customModel = Hdf5TreeModel
        customModel.NAME_COLUMN = 0
        customModel.DESCRIPTION_COLUMN = 1
        customModel.VALUE_COLUMN = 2
        customModel.SHAPE_COLUMN = 3
        customModel.TYPE_COLUMN = 4
        customModel.NODE_COLUMN = 5
        customModel.LINK_COLUMN = 6

        self.hdf5model = customModel(self.view, ownFiles=False)
        self.view.setModel(self.hdf5model)

        self.dataviewer = DataViewerFrame.DataViewerFrame()
        self.dataviewerDialog = qt.QDialog(self)
        dvlayout = qt.QVBoxLayout()
        dvlayout.addWidget(self.dataviewer)
        self.dataviewerDialog.setLayout(dvlayout)
        self.dataviewerDialog.setModal(False)

        self.view.setExpandsOnDoubleClick(False)
        self.hdf5model.setFileMoveEnabled(True)
        # self.__treeModelSorted = silx.gui.hdf5.NexusSortFilterProxyModel(self.view)
        # self.__treeModelSorted.setSourceModel(self.hdf5model)
        # self.__treeModelSorted.sort(0, qt.Qt.AscendingOrder)
        # self.__treeModelSorted.setSortCaseSensitivity(qt.Qt.CaseInsensitive)

        # self.hdfTreeView.setModel(self.__treeModelSorted)

        self.view.doubleClicked.connect(self._onNEXUSDoubleClicked)
        self.view.addContextMenuCallback(self.nexus_treeview_callback)

        try:
            self.openTemporaryDatabase()
        except Exception:
            # orGUI must start up even without a writable location for the
            # scratch database, e.g. if the drive with the working directory
            # is disconnected or read only.
            logger.error(
                "Cannot create the initial temporary database.",
                exc_info=True,
                extra={
                    "title": "Cannot create database",
                    "description": "Cannot create the initial temporary database. "
                    "Create a new database before saving any data.",
                    "show_dialog": True,
                    "parent": self,
                },
            )
        # self.add_nxdict(gauss)
        # self.add_nxdict(gauss)
        self.setCentralWidget(self.view)

        toolbar = qt.QToolBar("Database toolbar", self)

        newDatabaseAct = toolbar.addAction(
            resources.getQicon("document-nx-new"), "Create new orgui database"
        )
        newDatabaseAct.triggered.connect(self.onNewDatabase)

        loadDatabaseAct = toolbar.addAction(
            icons.getQIcon("document-open"), "Open orgui database"
        )
        loadDatabaseAct.triggered.connect(self.onOpenDatabase)

        savenewact = toolbar.addAction(
            icons.getQIcon("layer-nx"), "Select orgui database location"
        )
        savenewact.triggered.connect(self.onSaveNewDBFile)

        saveact = toolbar.addAction(
            icons.getQIcon("document-save"), "Save orgui database"
        )
        saveact.triggered.connect(self.onSaveDBFile)

        self.addToolBar(toolbar)

    def _onNEXUSDoubleClicked(self, index):
        try:
            nodes = list(self.view.selectedH5Nodes())
            if len(nodes) > 0:
                obj = nodes[0]
                if obj.ntype is h5py.Dataset:
                    roi_node = self.get_roinode(obj.h5py_object)
                    if roi_node is not None:
                        self.plot_signal_callback(roi_node, obj)
                        return
                self.plot_default(obj.h5py_object)
        except Exception as e:
            # reading the database can fail at any time, e.g. if the drive
            # with the database was disconnected.
            logger.error(
                "Cannot read the selected database entry.",
                exc_info=True,
                extra={
                    "title": "Cannot read database",
                    "description": f"Cannot read the selected database entry:\n{e}",
                    "show_dialog": True,
                    "dialog_level": logging.WARNING,
                    "parent": self,
                },
            )

    def plot_default(self, h5py_object):
        try:
            nxdat = nxdata.get_default(h5py_object)
            # print(nxdat.axes, nxdat.signal, nxdat.title)
            # print(nxdat.signal_name, nxdat.errors, nxdat.axes_names)
            if nxdat is not None and len(nxdat.axes) == 1:
                self.plot.addCurve(
                    nxdat.axes[0],
                    nxdat.signal,
                    legend=nxdat.title,
                    xlabel=nxdat.axes_names[0],
                    ylabel=nxdat.signal_name,
                    yerror=nxdat.errors,
                )
        except Exception as e:
            traceback.print_exc()
            print(f"Cannot plot data: {e}")

    def get_roinode(self, obj):
        if silx.io.utils.get_h5_class(obj) is None:
            return None
        if obj.name.startswith("/_orgui_integration_work/"):
            return None

        while obj.name != "/":
            meta = obj.attrs.get("orgui_meta", False)
            if meta and meta == "roi":
                return obj
            obj = obj.parent

    def get_scannode(self, obj):
        if silx.io.utils.get_h5_class(obj) is None:
            return None
        if obj.name.startswith("/_orgui_integration_work/"):
            return None

        while obj.name != "/":
            meta = obj.attrs.get("orgui_meta", False)
            if meta and meta == "scan":
                return obj
            obj = obj.parent

    def nexus_treeview_callback(self, event):
        """Fill the context menu of the database tree view.

        Building the menu reads attributes from the database file, which can
        fail at any time, e.g. if the drive with the database was
        disconnected. Such errors must not escape into the Qt event loop.
        """
        try:
            self._fillNexusTreeviewMenu(event)
        except Exception as e:
            logger.error(
                "Cannot create the context menu of the database entry.",
                exc_info=True,
                extra={
                    "title": "Cannot read database",
                    "description": f"Cannot read the selected database entry:\n{e}",
                    "show_dialog": True,
                    "dialog_level": logging.WARNING,
                    "parent": self,
                },
            )

    def _fillNexusTreeviewMenu(self, event):
        objects = list(event.source().selectedH5Nodes())
        if not objects:
            return
        obj = objects[0]  # for single selection
        if obj.h5py_object.name.startswith("/_orgui_integration_work"):
            return
        menu = event.menu()
        action = qt.QAction("Refresh", menu)
        action.triggered.connect(lambda: self.onRefreshNode(obj))
        menu.addAction(action)
        action = qt.QAction("details", menu)
        action.triggered.connect(lambda: self.view_data_callback(obj))
        menu.addAction(action)

        roi = obj.h5py_object
        if obj.ntype is h5py.Dataset and roi.name.rsplit("/", 1)[-1] in (
            "F2_hkl", "R_hkl",
        ):
            roi = roi.parent
            if roi.name.endswith("/counters"):
                roi = roi.parent
        if isinstance(roi, h5py.Group) and roi.attrs.get("orgui_meta") == "roi":
            source = _absolute_f2_source(roi)
            if source is not None:
                action = qt.QAction("Plot absolute reflectivity", menu)
                action.triggered.connect(lambda: self._plot_reflectivity(roi, source))
                menu.addAction(action)

        if obj.ntype is h5py.Dataset:
            roi_node = self.get_roinode(obj.h5py_object)
            if roi_node is not None:
                action = qt.QAction(f"plot {obj.name}", menu)
                action.triggered.connect(
                    lambda: self.plot_signal_callback(roi_node, obj)
                )
                menu.addAction(action)

        if obj.ntype is h5py.Group:
            meta = obj.h5py_object.attrs.get("orgui_meta", False)
            if ConfigHandler.is_config_group(obj.h5py_object):
                action = qt.QAction("Load configuration", menu)
                action.triggered.connect(lambda: self.onLoadConfig(obj.h5py_object))
                menu.addAction(action)

            elif meta and "roi" in meta:
                if "rocking" in meta:
                    action = qt.QAction("Show in rocking integration", menu)
                    action.triggered.connect(lambda: self.onShowRoIntegrate(obj))
                    menu.addAction(action)
                menu.addSeparator()
                action = qt.QAction("delete", menu)
                action.triggered.connect(lambda: self.onDeleteNode(obj.h5py_object))
                menu.addAction(action)

            elif meta and "rocking" in meta:
                action = qt.QAction("Show in rocking integration", menu)
                action.triggered.connect(lambda: self.onShowRoIntegrate(obj))
                menu.addAction(action)
                action = qt.QAction("rename", menu)
                action.triggered.connect(lambda: self.onRenameNode(obj.h5py_object))
                menu.addAction(action)
                menu.addSeparator()
                action = qt.QAction("delete", menu)
                action.triggered.connect(lambda: self.onDeleteNode(obj.h5py_object))
                menu.addAction(action)

            if meta and "scan" in meta:
                menu.addSeparator()
                action = qt.QAction("delete", menu)
                action.triggered.connect(lambda: self.onDeleteScan(obj.h5py_object))
                menu.addAction(action)

    def onLoadConfig(self, obj):
        """Apply a selected stored configuration to the configured GUI target."""
        try:
            self.config_handler.apply_config_group(obj, self.config_target)
        except Exception:
            logger.exception(
                "Cannot load configuration from database.",
                extra={
                    "title": "Cannot load configuration",
                    "description": f"Cannot load configuration group {obj.name}",
                    "show_dialog": True,
                    "dialog_level": logging.WARNING,
                    "parent": self,
                },
            )

    def _plot_reflectivity(self, roi, source):
        try:
            values, errors = _reflectivity_curve(roi, source)
            axis = roi.attrs["axes"]
            self.plot.addCurve(
                roi[axis][()], values, yerror=errors,
                legend=f"{roi.name} reflectivity", xlabel=axis,
                ylabel="Reflectivity (reflected / incident photons)",
            )
        except Exception:
            logger.exception(
                "Cannot plot absolute reflectivity from the saved integration.",
                extra={
                    "show_dialog": True, "title": "Plot reflectivity", "parent": self
                },
            )

    def plot_signal_callback(self, roi_node, dataset):
        try:
            nxdat = nxdata.get_default(roi_node)
            field = dataset.h5py_object
            data = field[()]
            error = field.file.get(field.name + "_errors")
            if nxdat is not None and len(nxdat.axes) == 1:
                self.plot.addCurve(
                    nxdat.axes[0],
                    data,
                    yerror=(error[()] if error is not None
                            and error.shape == field.shape else None),
                    legend=f"{nxdat.title or roi_node.name}_{dataset.name}",
                    xlabel=nxdat.axes_names[0],
                    ylabel=dataset.name,
                )
        except Exception as e:
            traceback.print_exc()
            print(f"Cannot plot data: {e}")

    def view_data_callback(self, obj):
        self.dataviewer.setData(obj)
        self.dataviewerDialog.open()

    def onSaveNewDBFile(self):
        fileTypeDict = {"NEXUS Files (*.h5)": ".h5", "All files (*)": ""}
        fileTypeFilter = ""
        for f in fileTypeDict:
            fileTypeFilter += f + ";;"

        filename, filetype = qt.QFileDialog.getSaveFileName(
            self, "Select database location", self.filedialogdir, fileTypeFilter[:-2]
        )
        if filename == "":
            return

        self.filedialogdir = os.path.splitext(filename)[0]
        # filename += fileTypeDict[filetype]

        try:
            self.saveNewDBFile(filename)
        except DBCloseError:
            logger.exception(
                "Cannot close old db file. The database might be corrupted!",
                extra={
                    "title": "The database might be corrupted",
                    "description": "Will proceed with new data base.",
                    "show_dialog": True,
                    "parent": self,
                },
            )
            try:
                self.saveNewDBFile(filename)
            except Exception:
                logger.exception(
                    "Cannot create db file.",
                    extra={
                        "title": "Cannot create new db file",
                        "show_dialog": True,
                        "parent": self,
                    },
                )
        except Exception:
            logger.exception(
                "Cannot create db file.",
                extra={
                    "title": "Cannot create new db file",
                    "show_dialog": True,
                    "parent": self,
                },
            )
        finally:
            self._ensureDatabaseAvailable()

    def onNewDatabase(self):
        fileTypeDict = {"NEXUS Files (*.h5)": ".h5", "All files (*)": ""}
        fileTypeFilter = ""
        for f in fileTypeDict:
            fileTypeFilter += f + ";;"

        filename, filetype = qt.QFileDialog.getSaveFileName(
            self, "Select database location", self.filedialogdir, fileTypeFilter[:-2]
        )
        if filename == "":
            return
        self.filedialogdir = os.path.splitext(filename)[0]
        try:
            self.createNewDBFile(filename)
        except DBCloseError:
            logger.exception(
                "Cannot close old db file. The database might be corrupted!",
                extra={
                    "title": "The database might be corrupted",
                    "description": "Will proceed with new data base.",
                    "show_dialog": True,
                    "parent": self,
                },
            )
            try:
                self.createNewDBFile(filename)
            except Exception:
                logger.exception(
                    "Cannot create db file.",
                    extra={
                        "title": "Cannot create new db file",
                        "description": f"Filename: {filename}",
                        "show_dialog": True,
                        "parent": self,
                    },
                )
        except Exception:
            logger.exception(
                "Cannot create db file.",
                extra={
                    "title": "Cannot create new db file",
                    "description": f"Filename: {filename}",
                    "show_dialog": True,
                    "parent": self,
                },
            )
        finally:
            self._ensureDatabaseAvailable()

    def onSaveDBFile(self):
        fileTypeDict = {"NEXUS Files (*.h5)": ".h5", "All files (*)": ""}
        fileTypeFilter = ""
        for f in fileTypeDict:
            fileTypeFilter += f + ";;"

        filename, filetype = qt.QFileDialog.getSaveFileName(
            self, "Save database", self.filedialogdir, fileTypeFilter[:-2]
        )
        if filename == "":
            return

        self.filedialogdir = os.path.splitext(filename)[0]
        # filename += fileTypeDict[filetype]
        try:
            self.saveDBFile(filename)

        except Exception:
            logger.exception(
                "Cannot save db file.",
                extra={
                    "title": "Cannot save data base file",
                    "show_dialog": True,
                    "description": f"Filename: {filename}",
                    "parent": self,
                },
            )

    def onOpenDatabase(self):
        fileTypeDict = {"NEXUS Files (*.h5)": ".h5", "All files (*)": ""}
        fileTypeFilter = ""
        for f in fileTypeDict:
            fileTypeFilter += f + ";;"

        filename, filetype = qt.QFileDialog.getOpenFileName(
            self, "Save database", self.filedialogdir, fileTypeFilter[:-2]
        )
        if filename == "":
            return

        self.filedialogdir = os.path.splitext(filename)[0]
        # filename += fileTypeDict[filetype]
        try:
            self.openDBFile(filename)
        except Exception:
            logger.exception(
                "Cannot open data base file.",
                extra={
                    "title": "Cannot open data base file",
                    "show_dialog": True,
                    "description": f"Filename: {filename}",
                    "parent": self,
                },
            )
        finally:
            self._ensureDatabaseAvailable()

    def saveNewDBFile(self, filename):
        self.saveDBFile(filename)
        if os.path.samefile(self._requireOpenFile().filename, filename):
            return
        self.openDBFile(filename)

    def saveDBFile(self, filename):
        """Save a complete database, preserving hard links and sparse virtual fields."""
        source = self._requireOpenFile()
        source.flush()
        if os.path.exists(filename) and os.path.samefile(source.filename, filename):
            return
        # HDF5 copies hard-linked objects once when traversing a single group.
        # Copying root children separately would duplicate links between them.
        directory = os.path.dirname(os.path.abspath(filename))
        with tempfile.TemporaryDirectory(dir=directory) as staging:
            path = os.path.join(staging, "database.h5")
            with h5py.File(path, "w") as output:
                name = uuid.uuid4().hex
                while name in source:
                    name = uuid.uuid4().hex
                source.copy(
                    "/", output, name=name, expand_refs=True, expand_external=True,
                )
                copied = output[name]
                output.attrs.update(copied.attrs)
                for key in list(copied):
                    output.move(f"{name}/{key}", key)
                del output[name]
                _capture_external_virtual_data(source, output)
                output.attrs["file_name"] = os.path.basename(filename)
            os.replace(path, filename)

    def createNewDBFile(self, filename, datadict=None):
        self._closePreviousDBFile()

        fileattrs = {
            "@NX_class": "NXroot",
            "@creator": f"orGUI version {__version__}",
            "@file_name": str(os.path.basename(filename)),
            "@file_time": datetime.datetime.utcnow().isoformat(),
        }
        if datadict is None:
            datadict = fileattrs
        else:
            datadict.update(fileattrs)

        dicttonx(
            datadict, filename, create_dataset_args={"compression": self.compression}
        )
        self.openDBFile(filename)

    def openDBFile(self, filename):
        self._closePreviousDBFile()
        self.nxfile = silx.io.h5py_utils.File(filename, "a")
        self._filepath = filename
        self._io_failed = False
        while self.hdf5model.hasPendingOperations():
            qt.QApplication.processEvents()
            time.sleep(0.01)
        self.hdf5model.insertH5pyObject(self.nxfile)
        self.view.expandToDepth(0)

    def _closePreviousDBFile(self):
        """Close the currently open database file, if there is any.

        :raises DBCloseError:
            If the database file cannot be closed properly. The database is
            detached from orGUI in any case, so that a new database file can
            be created or opened afterwards.
        """
        if self.nxfile is None:
            return
        try:
            self.close()
        except Exception as e:
            raise DBCloseError(
                "Cannot close previous database file.\nThe database might be corrupted."  # noqa: E501
            ) from e  # convert to common IOError since can also be RuntimeError

    def isOpen(self):
        """Whether a usable database file is currently open.

        Returns False if the database was never opened, or if the file handle
        was closed, e.g. after a failed write to a disconnected drive.

        :rtype: bool
        """
        return not self._io_failed and bool(self.nxfile)

    def _markUnavailable(self):
        """Reject further access before deferred GUI cleanup can run.

        This only changes Python state: HDF5 can invoke the exception hook
        from inside object destruction, where closing the file is unsafe.
        """
        self._io_failed = True
        if getattr(self, "_filepath", None):
            self._failed_filepaths.add(os.fspath(self._filepath))

    def _requireOpenFile(self):
        """Return the open database file.

        :raises DBUnavailableError: If no database file is open.
        """
        if not self.isOpen():
            raise DBUnavailableError(
                "No usable database file open. Create or open a database first."
            )
        return self.nxfile

    def openTemporaryDatabase(self):
        """Create and open a scratch database in a temporary directory.

        Used at startup and as a fallback if the database on disk became
        unavailable, so that orGUI stays operational.
        """
        # close first: this discards the previous temporary directory
        self._closePreviousDBFile()
        self.temp_directory = self._createTempDirectory()
        self.createNewDBFile(
            os.path.join(self.temp_directory.name, "orgui_database.h5")
        )

    @staticmethod
    def _createTempDirectory():
        """Create the temporary directory of the scratch database.

        The working directory is preferred, since it is usually located on the
        same drive as the measured data. If it is not writable, e.g. because
        the drive was disconnected, the system temporary directory is used.
        """
        try:
            return tempfile.TemporaryDirectory(
                dir=os.getcwd(), ignore_cleanup_errors=True
            )
        except OSError:
            logger.warning(
                "Cannot create a temporary database directory in %s. "
                "Using the system temporary directory instead.",
                os.getcwd(),
                exc_info=True,
            )
            return tempfile.TemporaryDirectory(ignore_cleanup_errors=True)

    def _ensureDatabaseAvailable(self):
        """Fall back to a temporary database if no database file is open.

        Called after a failed attempt to create or open a database file, so
        that data can still be saved somewhere and orGUI keeps operating.
        """
        if self.isOpen():
            return
        try:
            self.openTemporaryDatabase()
        except Exception:
            logger.error(
                "Cannot create a temporary database.",
                exc_info=True,
                extra={
                    "title": "No database available",
                    "description": "Cannot create a temporary database. "
                    "No data can be saved until a new database is created.",
                    "show_dialog": True,
                    "parent": self,
                },
            )
            return
        logger.warning(
            "No database file available, created the temporary database %s.",
            self._filepath,
            extra={
                "title": "Temporary database created",
                "description": "No database file is available. Created the "
                f"temporary database\n{self._filepath}\n"
                "Save the database to a permanent location to keep the data.",
                "show_dialog": True,
                "dialog_level": logging.WARNING,
                "parent": self,
            },
        )

    def add_nxdict(self, nxentry, update_mode="add", h5path="/"):
        nxfile = self._requireOpenFile()
        self._waitForPendingOperations()
        stationary = h5path == "/" and bool(nxentry) and all(
            isinstance(scan, Mapping) and scan.get("@orgui_meta") == "scan"
            and "measurement" in scan for scan in nxentry.values()
        )
        try:
            if stationary:
                _publish_stationary(nxfile, nxentry, self.compression)
            else:
                dicttonx(
                    nxentry,
                    nxfile,
                    h5path=h5path,
                    update_mode="add",
                    create_dataset_args={"compression": self.compression},
                )
                finalize_measurements(nxfile[h5path], nxentry)
        except Exception:
            # A failed HDF5 write can leave the file handle unusable. Check
            # pending writes even when dicttonx raised before the flush.
            try:
                nxfile.flush()
            except Exception:
                self.closeSafe()
            raise
        try:
            # HDF5 can defer writes until flush or close. Report a failed
            # integration now, while its caller can still handle the error.
            if not stationary:
                nxfile.flush()
            self._requireOpenFile()
        except Exception:
            self.closeSafe()
            raise
        while self.hdf5model.hasPendingOperations():
            qt.QApplication.processEvents()
            time.sleep(0.01)
        self.hdf5model.synchronizeH5pyObject(nxfile)
        self._waitForPendingOperations()
        self.view.expandToDepth(0)

    def sync_integration_results(self):
        """Flush completed batch results and refresh the database tree."""
        nxfile = self._requireOpenFile()
        try:
            nxfile.flush()
            self._requireOpenFile()
        except Exception:
            self.closeSafe()
            raise
        self._waitForPendingOperations()
        self.hdf5model.synchronizeH5pyObject(nxfile)

    def register_external_result(
        self, path, checksum, grids, status, job_digest
    ):
        """Register a standalone reconstruction without copying its datasets."""
        self.add_nxdict(
            {
                "external_reconstructions": {
                    job_digest[:16]: {
                        "@NX_class": "NXnote",
                        "@orgui_meta": "external_reconstruction",
                        "path": os.path.abspath(path),
                        "sha256": checksum,
                        "status": status,
                        "grids_json": json.dumps(grids, sort_keys=True),
                        "job_sha256": job_digest,
                    }
                }
            }
        )

    def write_scan_config(self, scan_name, config=None):
        """Write the default config group for a scan."""
        if config is None:
            config = ConfigData.from_gui(self.config_target)
        group = self._requireOpenFile()[scan_name]
        self.config_handler.create_dataset_args = {"compression": self.compression}
        return self.config_handler.write_scan_config(group, config)

    def write_integration_config(self, integration_path, config=None):
        """Write the config group used for an integration result."""
        if config is None:
            config = ConfigData.from_gui(self.config_target)
        group = self._requireOpenFile()[integration_path]
        self.config_handler.create_dataset_args = {"compression": self.compression}
        return self.config_handler.write_integration_config(group, config)

    def onDeleteScan(self, obj):
        btn = qt.QMessageBox.question(
            self,
            "Delete scan?",
            "Are you sure that you want to delete {} from the orgui database?".format(
                obj.name.split("/")[-1]
            ),  # noqa: E501
        )
        if btn == qt.QMessageBox.Yes:
            self.onDeleteNode(obj)

    def onDeleteNode(self, obj):
        """Delete a node from the database and report errors to the user."""
        try:
            self.delete_node(obj)
        except Exception as e:
            logger.error(
                "Cannot delete entry from the database.",
                exc_info=True,
                extra={
                    "title": "Cannot delete database entry",
                    "description": f"Cannot delete entry from the database:\n{e}",
                    "show_dialog": True,
                    "dialog_level": logging.WARNING,
                    "parent": self,
                },
            )

    def onRefreshNode(self, obj):
        """Reload a database entry in the tree view, reporting errors."""
        try:
            self.hdf5model.synchronizeH5pyObject(obj)
        except Exception as e:
            logger.error(
                "Cannot refresh the database entry.",
                exc_info=True,
                extra={
                    "title": "Cannot refresh database entry",
                    "description": f"Cannot refresh the database entry:\n{e}",
                    "show_dialog": True,
                    "dialog_level": logging.WARNING,
                    "parent": self,
                },
            )

    def onShowRoIntegrate(self, obj):
        try:
            h5_obj = self._findRockingScanGroup(obj)
        except Exception as e:
            logger.error(
                "Cannot read the rocking scan from the database.",
                exc_info=True,
                extra={
                    "title": "Cannot read database",
                    "description": f"Cannot read the rocking scan:\n{e}",
                    "show_dialog": True,
                    "dialog_level": logging.WARNING,
                    "parent": self,
                },
            )
            return
        if h5_obj is None:
            return  # invalid dataset
        self.sigChangeRockingScan.emit(h5_obj.name)

    def _findRockingScanGroup(self, obj):
        """Return the rocking scan group of a database entry, or None."""
        if obj.h5py_object.name.startswith("/_orgui_integration_work/"):
            return None
        meta = obj.h5py_object.attrs.get("orgui_meta", False)
        h5_obj = obj.h5py_object
        while h5_obj.name != "/":  # search for rocking scan group
            meta = h5_obj.attrs.get("orgui_meta", False)
            if meta and meta == "rocking":
                break
            h5_obj = h5_obj.parent
        else:
            dir_name = h5_obj.name
            msgbox = qt.QMessageBox(
                qt.QMessageBox.Critical,
                "Invalid rocking scan",
                f"Not a rocking scan: {dir_name}.",
                qt.QMessageBox.Ok,
                self,
            )
            msgbox.exec()
            return None  # invalid dataset

        return h5_obj

    def delete_node(self, obj):
        """Delete a result and release any shared angle snapshot it solely owns."""
        nxfile = self._requireOpenFile()
        self._waitForPendingOperations()
        parent = obj.parent
        was_default = parent.attrs.get("default") == obj.name.rsplit("/", 1)[-1]
        _delete_angle_node(obj)
        if was_default:
            del parent.attrs["default"]
            for key, sibling in parent.items():
                if (isinstance(sibling, h5py.Group)
                        and nxdata.get_default(sibling) is not None):
                    parent.attrs["default"] = key
                    break
        while self.hdf5model.hasPendingOperations():
            qt.QApplication.processEvents()
            time.sleep(0.01)
        self.hdf5model.synchronizeH5pyObject(nxfile)
        self.view.expandToDepth(0)

    def onRenameNode(self, obj):
        basename = obj.name.split("/")[-1]
        newname, success = qt.QInputDialog.getText(
            self,
            "Rename NEXUS node",
            "New name:",
            qt.QLineEdit.EchoMode.Normal,
            basename,
        )
        if success and newname != "":
            try:
                self.rename_node(obj, newname)
            except Exception as e:
                logger.error(
                    "Cannot rename entry in the database.",
                    exc_info=True,
                    extra={
                        "title": "Cannot rename database entry",
                        "description": f"Cannot rename entry {basename}:\n{e}",
                        "show_dialog": True,
                        "dialog_level": logging.WARNING,
                        "parent": self,
                    },
                )

    def rename_node(self, obj, newname):
        """Rename a node and retarget this scan's shared acquisition angles."""
        nxfile = self._requireOpenFile()
        parent = obj.parent
        old_name = obj.name.rsplit("/", 1)[-1]
        was_default = parent.attrs.get("default") == old_name
        _rename_angle_node(obj, newname)
        if was_default:
            target = obj.name
            if target.rsplit("/", 1)[0] == parent.name.rstrip("/"):
                parent.attrs["default"] = target.rsplit("/", 1)[-1]
        while self.hdf5model.hasPendingOperations():
            qt.QApplication.processEvents()
            time.sleep(0.01)
        self.hdf5model.synchronizeH5pyObject(nxfile)
        self.view.expandToDepth(0)

    def close(self):
        """Close the database file and detach it from the tree view.

        orGUI always detaches from the database file, even if it cannot be
        closed properly, e.g. if the drive with the database was disconnected.
        A new database can therefore be created or opened afterwards, also
        after this method raised an error.

        :raises DBCloseError:
            If pending database operations do not finish in time. The database
            file is not closed in this case, since closing it while the tree
            model reads it can crash the application.
        :raises Exception:
            The error raised by h5py if the file cannot be closed properly,
            usually a RuntimeError or an OSError. The database file might be
            corrupted in this case.
        """
        if self.nxfile is None:
            return
        if self._closing:
            raise DBCloseError("A database close is already in progress.")
        self._closing = True
        try:
            # Keep the file open on timeout; the tree model might still read it.
            self._waitForPendingOperations()

            nxfile = self.nxfile
            self.nxfile = None  # the file handle must not be used any longer
            try:
                # Release the viewer's dataset before closing its backing file.
                # Changing the viewer must not touch stale HDF5 IDs later.
                try:
                    self.dataviewer.setData(None)
                except Exception:
                    logger.warning("Cannot clear the database viewer.", exc_info=True)
                self._detachFromTreeView(nxfile)
                self._waitForPendingOperations()
                try:
                    nxfile.close()
                except Exception:
                    self._markUnavailable()
                    logger.warning(
                        "Closing of database file failed. The database file might be corrupted!",  # noqa: E501
                        exc_info=True,
                    )
                    raise
            finally:
                self._discardTempDirectory()
        finally:
            self._closing = False

    def closeSafe(self, show_dialog=False):
        """Close the database file, without raising on error.

        Used on shutdown paths, where a failed close must not escape into the
        Qt event loop or the exception hook.

        :param bool show_dialog:
            Notify the user with a message box if the database file could not
            be closed properly.
        :returns: True if the database file was closed properly.
        :rtype: bool
        """
        try:
            self.close()
        except Exception:
            # logged as a warning on purpose: in cli context, error records
            # re-raise the exception, see orgui.logger_utils.
            logger.warning(
                "Cannot close the database file. The database might be corrupted!",
                exc_info=True,
                extra={
                    "title": "The database might be corrupted",
                    "description": "Cannot close the database file properly. "
                    "The data written since the last save might be lost.",
                    "show_dialog": show_dialog,
                    "dialog_level": logging.ERROR,
                    "parent": self,
                },
            )
            return False
        return True

    def _waitForPendingOperations(self, timeout=60.0):
        """Wait until the tree model finished its asynchronous operations.

        :param float timeout: Maximum waiting time in seconds.
        :raises DBCloseError: If the operations did not finish in time.
        """
        deadline = time.monotonic() + timeout
        while self.hdf5model.hasPendingOperations():
            if time.monotonic() > deadline:
                raise DBCloseError(
                    "Timeout on hdf5 model operation. This is probably a bug, or a "
                    "very long writing operation occurs. Please report this if no "
                    "long writing operation is running."
                )
            # the pending operations of the tree model only finish if Qt can
            # process events, see also add_nxdict.
            qt.QApplication.processEvents()
            time.sleep(0.01)

    def _detachFromTreeView(self, nxfile):
        """Remove a database file from the tree view. Does not raise.

        Removing the item reads from the file, which can fail if the file
        became unavailable. orGUI has to detach from it in any case.
        """
        # logged as warnings on purpose: in cli context, error records re-raise
        # the exception, see orgui.logger_utils.
        try:
            self.hdf5model.removeH5pyObject(nxfile)
        except Exception:
            logger.warning(
                "Cannot remove the database from the tree view. "
                "Clearing the tree view instead.",
                exc_info=True,
            )
            try:
                self.hdf5model.clear()
            except Exception:
                logger.warning("Cannot clear the database tree view.", exc_info=True)

    def _discardTempDirectory(self):
        """Delete the temporary directory of the scratch database, if any."""
        temp_directory = getattr(self, "temp_directory", None)
        if temp_directory is None:
            return
        del self.temp_directory
        try:
            temp_directory.cleanup()
        except Exception:
            logger.warning(
                "Cannot remove the temporary database directory %s.",
                temp_directory.name,
                exc_info=True,
            )
