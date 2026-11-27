"""Same-file VDS mappings for immutable acquisition angles in rocking scans."""

from contextlib import ExitStack, closing
import posixpath

import h5py
import numpy as np


_BROADCAST_ROWS = 32
_SNAPSHOTS = "instrument/rocking_angle_snapshots"
_ANGLE_PATHS = ("rois/alpha", "rois/omega", "rois/theta")
# Combining many irregular hyperslabs can take quadratic time inside HDF5.
# Split highly fragmented coverage into independent, disjoint mappings.
_RUNS_PER_MAP = 128


def _angle_mapping_bytes(nrows, nruns, nfields):
    """Bound mapping workspace including both HDF5 dataspaces and native copies."""
    maps = (nrows + _BROADCAST_ROWS - 1) // _BROADCAST_ROWS + nruns // _RUNS_PER_MAP
    return nfields * (32768 * (_BROADCAST_ROWS + maps) + 1024 * nruns)


def _source_name(path):
    # HDF5 treats percent in VDS source names as printf syntax.
    return path.replace("%", "%%").encode("utf-8")


def _shared_sources(snapshot, source_root, vectors, nrows, filters):
    """Store each degree vector once and virtually repeat it for one block."""
    repeated = snapshot.create_group("rows")
    for path, vector in vectors.items():
        field = path.split("/")[1]
        source = snapshot.create_dataset(field, data=vector, **filters)
        source.attrs["units"] = "deg"
        shape = (nrows, len(vector))
        layout = h5py.VirtualLayout(shape=shape, dtype=vector.dtype)
        source_name = _source_name(f"{source_root}/{field}")
        with (
            closing(h5py.h5s.create_simple(shape)) as dest,
            closing(source.id.get_space()) as src,
        ):
            for row in range(nrows):
                dest.select_hyperslab((row, 0), (1, len(vector)))
                layout.dcpl.set_virtual(dest, b".", source_name, src)
        repeated.create_virtual_dataset(field, layout, fillvalue=np.nan)


def _covered_angle_layouts(coverage, frames, nrows, source_root, fields):
    """Map saved intervals onto ROI rows; gaps retain the public NaN fill."""
    offsets = coverage["row_offsets"][:]
    starts = coverage["frame_start"][:]
    stops = coverage["frame_stop"][:]
    rows = np.repeat(np.arange(len(offsets) - 1), np.diff(offsets))
    shape = (len(offsets) - 1, frames)
    layouts = {path: h5py.VirtualLayout(shape=shape, dtype=np.float64)
               for path in fields}
    names = {path: _source_name(f"{source_root}/rows/{path.split('/')[1]}")
             for path in fields}
    with (
        closing(h5py.h5s.create_simple(shape)) as dest,
        closing(h5py.h5s.create_simple((nrows, frames))) as src,
    ):
        for first_row in range(0, shape[0], nrows):
            end = offsets[min(first_row + nrows, shape[0])]
            for first in range(offsets[first_row], end, _RUNS_PER_MAP):
                for idx in range(first, min(first + _RUNS_PER_MAP, end)):
                    row, start = int(rows[idx]), int(starts[idx])
                    size = (1, int(stops[idx]) - start)
                    op = h5py.h5s.SELECT_SET if idx == first else h5py.h5s.SELECT_OR
                    dest.select_hyperslab((row, start), size, op=op)
                    src.select_hyperslab((row - first_row, start), size, op=op)
                for path, layout in layouts.items():
                    layout.dcpl.set_virtual(dest, b".", names[path], src)
    return layouts


def _angle_scan(obj):
    """Find the enclosing scan with managed same-file angle sources."""
    node = obj if isinstance(obj, h5py.Group) else obj.parent
    while node.name != "/":
        if _SNAPSHOTS in node:
            return node
        node = node.parent
    return None


def _is_source_path(scan, path):
    source = f"{scan.name}/{_SNAPSHOTS}"
    return (path == source or path.startswith(source + "/")
            or source.startswith(path + "/"))


def _angle_lines(scan):
    """Yield the job ID and its public virtual angles for each referencing line."""
    for line in scan.get("measurement", {}).values():
        if isinstance(line, h5py.Group):
            job = line.attrs.get("orgui_batch_job")
            if job is not None and job in scan[_SNAPSHOTS]:
                angles = [line[path] for path in _ANGLE_PATHS
                          if path in line and line[path].is_virtual]
                if angles:
                    yield job, angles


def _unlink(group, name, rollback):
    old = group[name]
    del group[name]
    rollback.callback(group.__setitem__, name, old)


def _delete_angle_node(obj):
    """Remove the node and release snapshots after their last published line."""
    scan = _angle_scan(obj)
    name = posixpath.basename(obj.name)
    if scan is None or obj.name == scan.name:
        del obj.parent[name]
        return
    if _is_source_path(scan, obj.name):
        raise ValueError("Delete the rocking results that own this angle snapshot.")
    measurement = scan.name + "/measurement"
    if obj.name != measurement and not obj.name.startswith(measurement + "/"):
        del obj.parent[name]
        return
    with ExitStack() as rollback:
        _unlink(obj.parent, name, rollback)
        snapshots = scan[_SNAPSHOTS]
        used = {job for job, angles in _angle_lines(scan)}
        for job in set(snapshots) - used:
            _unlink(snapshots, job, rollback)
        if not len(snapshots):
            _unlink(scan, _SNAPSHOTS, rollback)
        rollback.pop_all()


def _relocated_angle(dataset, old_root, new_root):
    """Duplicate a virtual dataset's selections with the new absolute source path."""
    layout = h5py.VirtualLayout(dataset.shape, dataset.dtype)
    for mapping in dataset.virtual_sources():
        old = mapping.dset_name.replace("%%", "%")
        if mapping.file_name != "." or not old.startswith(old_root + "/"):
            raise ValueError(f"Unexpected rocking angle source at {dataset.name}")
        name = _source_name(new_root + old[len(old_root):])
        src = mapping.src_space
        if src.get_select_type() == h5py.h5s.SEL_ALL:
            # On reopen, HDF5 represents an all-selected source by a scalar
            # sentinel. Restore its actual extent for H5Pset_virtual.
            src = dataset.file[old].id.get_space()
        layout.dcpl.set_virtual(mapping.vspace, b".", name, src)
    result = dataset.parent.create_virtual_dataset(
        None, layout, fillvalue=dataset.fillvalue
    )
    result.attrs.update(dataset.attrs)
    return result


def _rename_angle_node(obj, newname):
    """Rebase absolute VDS source paths when the enclosing scan is renamed."""
    parent, name = obj.parent, posixpath.basename(obj.name)
    scan = _angle_scan(obj)
    if scan is None:
        if isinstance(obj, h5py.Group) and obj.visit(
            lambda path: True if path.endswith("/" + _SNAPSHOTS) else None
        ):
            raise ValueError("Move each scan separately to update its angle sources.")
        parent.move(name, newname)
        return
    if isinstance(newname, bytes):
        newname = newname.decode("utf-8")
    if ".." in newname.split("/"):
        raise ValueError("Use an absolute HDF5 destination path.")
    dest = posixpath.normpath(posixpath.join(parent.name, newname))
    if obj.name != scan.name:
        if _is_source_path(scan, obj.name):
            raise ValueError("Rename the enclosing scan to relocate its angle sources.")
        measurement = scan.name + "/measurement"
        if (obj.name == measurement or obj.name.startswith(measurement + "/")) and any(
            d.name == obj.name or d.name.startswith(obj.name + "/")
            for _, fields in _angle_lines(scan) for d in fields
        ):
            if parent.name != measurement or posixpath.dirname(dest) != measurement:
                raise ValueError("Rename the owning result within its measurement.")
        parent.move(name, newname)
        return
    if dest.startswith(scan.name + "/"):
        raise ValueError("Cannot move a scan into its own descendant.")
    # Each original public dataset and broadcast template has one link in
    # this schema. Retain its handle until the HDF5 group move succeeds.
    snapshots = scan[_SNAPSHOTS]
    angles = [d for snapshot in snapshots.values() for d in snapshot["rows"].values()]
    angles.extend(d for _, fields in _angle_lines(scan) for d in fields)
    if any(h5py.h5o.get_info(d.id).rc != 1 for d in angles):
        raise ValueError("Scan has additional hard links to shared virtual angles.")
    with ExitStack() as rollback:
        for old in angles:
            group, field = old.parent, posixpath.basename(old.name)
            new = _relocated_angle(old, scan.name, dest)
            _unlink(group, field, rollback)
            group[field] = new
            rollback.callback(group.__delitem__, field)
        parent.move(name, newname)
        rollback.pop_all()
