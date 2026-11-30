"""Compatibility wrapper for compiled ROI summing kernels."""

from __future__ import annotations

import importlib
import importlib.util
from operator import index
from pathlib import Path

from ..datautils._accel_backend import (
    ACCEL_BACKEND_ENV_VAR as _ACCEL_BACKEND_ENV_VAR,
    requested_accel_backend as _requested_accel_backend,
)

_CPP_BACKEND = None
_NUMBA_BACKEND = None
_NUMBA_IMPORT_ATTEMPTED = False
_NUMBA_IMPORT_ERROR = None


class _NoAccelerationBackend:
    @staticmethod
    def _unavailable(*args, **kwargs):
        raise RuntimeError("ROI acceleration is disabled")

    calcBgSub = _unavailable
    calcMaxSum = _unavailable
    calcMaxSum_bg = _unavailable
    processImage_repair_Carr = _unavailable
    processImage_repair_bg_Carr = _unavailable
    repair_masked_pixels_inplace = _unavailable
    processImage_Carr = _unavailable
    processImage_bg_Carr = _unavailable


def _import_cpp_backend():
    """Import the packaged extension or an in-tree Meson build artifact."""
    try:
        return importlib.import_module("orgui.app._roi_sum_cpp")
    except ModuleNotFoundError as package_error:
        repo_root = Path(__file__).resolve().parents[2]
        candidates = sorted(
            (
                *(repo_root / "build").glob("cp*/_roi_sum_cpp*.so"),
                *(repo_root / "build").glob("cp*/_roi_sum_cpp*.pyd"),
            )
        )
        if not candidates:
            raise package_error
        extension_path = candidates[-1]
        spec = importlib.util.spec_from_file_location(
            "_roi_sum_cpp",
            extension_path,
        )
        if spec is None or spec.loader is None:
            raise package_error
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        return module


def _load_cpp_backend():
    global _CPP_BACKEND

    if _CPP_BACKEND is None:
        _CPP_BACKEND = _import_cpp_backend()
    return _CPP_BACKEND


def _load_numba_backend():
    global _NUMBA_BACKEND
    global _NUMBA_IMPORT_ATTEMPTED
    global _NUMBA_IMPORT_ERROR

    if not _NUMBA_IMPORT_ATTEMPTED:
        _NUMBA_IMPORT_ATTEMPTED = True
        try:
            _NUMBA_BACKEND = importlib.import_module("orgui.app._roi_sum_numba")
            _NUMBA_IMPORT_ERROR = None
        except Exception as exc:
            _NUMBA_BACKEND = None
            _NUMBA_IMPORT_ERROR = exc
    return _NUMBA_BACKEND


def _default_backend():
    try:
        _load_cpp_backend()
    except Exception:
        return "numpy", _NoAccelerationBackend
    return "cpp", _CPP_BACKEND


def _select_counter_backend():
    backend = _requested_accel_backend()
    if backend is None:
        return _default_backend()
    if backend == "cpp":
        return "cpp", _load_cpp_backend()
    if backend == "numpy":
        return "numpy", _NoAccelerationBackend
    # requested_accel_backend admits only cpp, numpy and numba.
    if backend == "numba":
        numba_backend = _load_numba_backend()
        if numba_backend is None:
            message = (
                f"ROI Numba acceleration backend is not available. Set "
                f"{_ACCEL_BACKEND_ENV_VAR}=cpp or install numba."
            )
            if _NUMBA_IMPORT_ERROR is not None:
                message += f" Import failed: {_NUMBA_IMPORT_ERROR}"
            raise RuntimeError(message)
        return "numba", numba_backend
    raise AssertionError(f"unhandled acceleration backend {backend!r}")


def _bind_backend(name, backend):
    global ROI_ACCEL_BACKEND
    global HAS_NUMBA_BACKEND
    global HAS_ACCEL_BACKEND
    global calcBgSub
    global calcMaxSum
    global calcMaxSum_bg
    global processImage_repair_Carr
    global processImage_repair_bg_Carr
    global repair_masked_pixels_inplace
    global processImage_Carr
    global processImage_bg_Carr

    ROI_ACCEL_BACKEND = name
    HAS_NUMBA_BACKEND = name == "numba"
    HAS_ACCEL_BACKEND = name != "numpy"
    calcBgSub = backend.calcBgSub
    calcMaxSum = backend.calcMaxSum
    calcMaxSum_bg = backend.calcMaxSum_bg
    processImage_Carr = backend.processImage_Carr
    processImage_bg_Carr = backend.processImage_bg_Carr
    processImage_repair_Carr = getattr(
        backend, "processImage_repair_Carr", _NoAccelerationBackend._unavailable
    )
    processImage_repair_bg_Carr = getattr(
        backend, "processImage_repair_bg_Carr", _NoAccelerationBackend._unavailable
    )
    repair_masked_pixels_inplace = getattr(
        backend, "repair_masked_pixels_inplace", _NoAccelerationBackend._unavailable
    )


def set_accel_backend(backend):
    """Select the process-global ROI acceleration backend."""
    backend = backend.strip().lower()
    if backend == "cpp":
        selected = _load_cpp_backend()
    elif backend == "numba":
        selected = _load_numba_backend()
        if selected is None:
            message = "ROI Numba acceleration backend is not available."
            if _NUMBA_IMPORT_ERROR is not None:
                message += f" Import failed: {_NUMBA_IMPORT_ERROR}"
            raise RuntimeError(message)
    elif backend == "numpy":
        selected = _NoAccelerationBackend
    else:
        raise ValueError("ROI acceleration backend must be 'cpp', 'numba', or 'numpy'")
    _bind_backend(backend, selected)


ROI_ACCEL_BACKEND, _counter_backend = _select_counter_backend()

try:
    _cpp_backend = _load_cpp_backend()
except Exception:
    _cpp_backend = None

HAS_CPP_BACKEND = _cpp_backend is not None
PixelRepairPlan = (
    None if _cpp_backend is None else getattr(_cpp_backend, "PixelRepairPlan", None)
)
PolynomialBackgroundPlan = (
    None if _cpp_backend is None
    else getattr(_cpp_backend, "PolynomialBackgroundPlan", None)
)
HAS_NUMBA_BACKEND = False
HAS_ACCEL_BACKEND = ROI_ACCEL_BACKEND != "numpy"
_bind_backend(ROI_ACCEL_BACKEND, _counter_backend)

if _cpp_backend is not None:
    interpolate_polybg_croi = _cpp_backend.interpolate_polybg_croi
    processImage_polybg_Carr = _cpp_backend.processImage_polybg_Carr


def _repair_axis_eligible(length, gaps):
    import numpy as np

    edges = np.zeros(length + 1, dtype=np.int64)
    if gaps is not None:
        intervals = np.asarray(gaps)
        if intervals.ndim != 2 or intervals.shape[1] != 2:
            raise ValueError("gap intervals must have shape (N, 2)")
        if not np.issubdtype(intervals.dtype, np.integer):
            raise TypeError("gap intervals must use integer pixel indices")
        # PixelRepairPlan rejects components touching a half-open module gap,
        # including its two adjacent pixels. Match its inclusive bounds.
        starts = np.clip(intervals[:, 0].astype(np.int64) - 1, 0, length)
        stops = np.clip(intervals[:, 1].astype(np.int64) + 1, 0, length)
        valid = starts < stops
        np.add.at(edges, starts[valid], 1)
        np.add.at(edges, stops[valid], -1)
    return np.cumsum(edges[:-1], out=edges[:-1]) == 0


def packed_roi_prepare_bytes(mask, roi_count, *, fitted=False, background=False,
                             repair_radius=None, row_gaps=None, col_gaps=None,
                             center_rectangles=None):
    """Bound native memory for constructing both packed ROI and repair plans.

    :param mask: Two-dimensional boolean detector mask, including module gaps.
    :param roi_count: Total number of ROI rows, before angular selection.
    :param repair_radius: Optional native donor search radius in detector pixels.
    :param row_gaps: Optional half-open detector row gap intervals in pixels.
    :param col_gaps: Optional half-open detector column gap intervals in pixels.
    :param center_rectangles: Optional center rectangles in detector pixels for
        a tighter bound on stored ROI-to-repair-component indices.
    :returns: Estimated peak bytes for native plans and construction workspace.
        The caller budgets its inputs, worker scratch and decoded images separately.
        After construction use the plans' reported storage for execution planning.
    """
    import numpy as np

    mask = np.asarray(mask)
    if mask.ndim != 2 or mask.dtype != np.bool_:
        raise ValueError("expected a two-dimensional boolean detector mask")
    roi_count = index(roi_count)
    if roi_count < 0:
        raise ValueError("roi_count must be nonnegative")
    pixels = mask.size
    # PackedRoiPlan copies a boolean mask, float64 correction, and five
    # four-index rectangles per ROI. The fitted row is <= 512 bytes on the
    # supported 64-bit builds. Allow for a converted external background.
    base = (16 * 1024 + (9 + 8 * bool(background)) * pixels
            + (160 + 512 * bool(fitted) + 32 * bool(background)) * roi_count)
    if repair_radius is None:
        return base
    radius = index(repair_radius)
    if radius < 1:
        raise ValueError("repair_radius must be a positive number of pixels")
    height, width = mask.shape
    masked = int(np.count_nonzero(mask))
    valid_rows = _repair_axis_eligible(height, row_gaps)
    valid_cols = _repair_axis_eligible(width, col_gaps)
    # A scalar reduction with one-dimensional selectors avoids allocating
    # another detector mask. Large connected module gaps still cost BFS space.
    targets = int(np.einsum("ij,i,j->", mask, valid_rows, valid_cols,
                            dtype=np.int64, optimize=False))
    # Bound the union of donor disks by summing their cardinalities, including
    # multi-target components. Common radii use exact integer disk sizes.
    box = min(height, 2 * radius + 1) * min(width, 2 * radius + 1)
    neighbors = min(max(box - 1, 0), {1: 4, 2: 12, 3: 28}.get(radius, box),
                    pixels - masked)
    donors = targets * neighbors
    # Only single-target medians own pair tables. Two medians sharing a donor
    # must have centers within twice the donor radius in both directions.
    overlap_box = min(height, 4 * radius + 1) * min(width, 4 * radius + 1)
    pairs = targets * max(0, min(targets, overlap_box) - 1) // 2
    # roi_repair_records.h keys tables by donor counts and overlap size.
    # For 1 <= n <= m <= d there are n possible positive overlap counts.
    d = min(32, neighbors)  # median_poisson_max_donors
    single_types = min(targets, d)
    pair_types = min(pairs, d * (d + 1) * (d + 2) // 6)
    # roi_median_poisson.h uses fewer than 8192 rates. Each single holds
    # three doubles per rate, each pair one. Allow for table-bank map nodes,
    # shared grid, and the temporary Poisson distributions for table creation.
    table_bytes = (8192 * 8 + single_types * (8192 * 24 + 256)
                   + pair_types * (8192 * 8 + 256)
                   + (2**20 if single_types else 0))
    # Allow overlapping lifetimes across PixelRepairPlan, PackedRepairGeometry,
    # and their temporary covariance graphs, including vector capacity growth
    # and 64-bit node-based maps. Each overlap occurs once in the pair map.
    # Each component selected by a center has at least one target inside it.
    # Include spare vector capacity as well as each ROI's vector header.
    links = roi_count * targets
    if center_rectangles is not None:
        rect = np.asarray(center_rectangles, dtype=np.int64)
        x = np.clip(rect[:, 0, :], 0, width)
        y = np.clip(rect[:, 1, :], 0, height)
        areas = np.maximum(x[:, 1] - x[:, 0], 0) * np.maximum(y[:, 1] - y[:, 0], 0)
        links = min(links, int(np.minimum(areas, targets).sum(dtype=np.int64)))
    return (base + 32 * roi_count + 16 * links
            + 8 * pixels + 64 * masked + 1024 * targets
            + 320 * donors + 160 * pairs + table_bytes)


def make_packed_roi_plan(mask, correction, center, left, right, top, bottom, *,
                         background=None, fit_order=None, repair_plan=None,
                         backend=None):
    """Prepare immutable geometry and correction fields for active ROI ranges.

    Rectangles have shape (ROI, x/y, start/stop) in detector pixels with
    exclusive stops. Call ``make_scratch()`` once for each concurrent worker.
    ``sum_into(image, first, stop, out, scratch)`` fills a disjoint, contiguous
    float64 view of shape (stop-first, field_count). For a range that wraps
    across the angular seam, use ``sum_cyclic_into`` with the same arguments
    and an exclusive stop beyond the number of ROIs. With ``N`` ROIs the
    output begins with rows ``[first, N)`` and ends with ``[0, stop-N)``.

    Measured counts, correction and optional detector background each use
    four fields (center sum, center pixels, background sum, background pixels).
    Repair and fitted backgrounds add a fourth group holding center variance,
    background variance, their covariance, and background-subtracted variance.
    In this layout an absent detector background has four zero placeholders.
    ``storage_bytes`` and ``scratch_bytes`` report plan-owned storage and
    additional storage for each worker. Count the supplied
    ``repair_plan.configuration()["storage_bytes"]`` and decoded images
    separately in the caller's RAM budget.
    """
    import numpy as np

    selected = ROI_ACCEL_BACKEND if backend is None else backend
    if selected not in {"cpp", "numba", "numpy"}:
        raise ValueError("backend must be cpp, numba or numpy")
    if fit_order is not None and background is not None:
        raise ValueError("choose a fitted or detector background")
    if selected != "cpp" and (fit_order is not None or repair_plan is not None):
        raise ValueError("polynomial background and masked-pixel repair require C++")
    rectangles = []
    for region in (center, left, right, top, bottom):
        region = np.asarray(region)
        if not np.issubdtype(region.dtype, np.integer):
            raise TypeError("ROI pixel bounds must be integers")
        rectangles.append(np.ascontiguousarray(region, dtype=np.int64))
    mask = np.ascontiguousarray(mask, dtype=bool)
    correction = np.ascontiguousarray(correction, dtype=np.float64)
    if background is not None:
        background = np.ascontiguousarray(background, dtype=np.float64)
    if selected == "cpp":
        return _load_cpp_backend()._PackedRoiPlan(
            mask, correction, *rectangles, background, fit_order, repair_plan
        )
    from ._roi_sum_packed_numpy import _NumpyPackedRoiPlan

    return _NumpyPackedRoiPlan(mask, correction, *rectangles, background)
