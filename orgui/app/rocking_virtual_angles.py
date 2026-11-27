"""Same-file VDS mappings for immutable acquisition angles in rocking scans."""

from contextlib import closing

import h5py
import numpy as np


_BROADCAST_ROWS = 32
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
