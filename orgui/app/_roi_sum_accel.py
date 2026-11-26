"""Compatibility wrapper for compiled ROI summing kernels."""

from __future__ import annotations

import importlib
import importlib.util
import os
from pathlib import Path

_CPP_BACKEND = None
_NUMBA_BACKEND = None
_NUMBA_IMPORT_ATTEMPTED = False
_NUMBA_IMPORT_ERROR = None
_ACCEL_BACKEND_ENV_VAR = "ORGUI_ACCEL_BACKEND"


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
    requested = os.environ.get(_ACCEL_BACKEND_ENV_VAR)
    if requested is None:
        return _default_backend()
    backend = requested.strip().lower()
    if backend == "cpp":
        return "cpp", _load_cpp_backend()
    if backend == "numpy":
        return "numpy", _NoAccelerationBackend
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
    raise ValueError(
        f"{_ACCEL_BACKEND_ENV_VAR} must be 'cpp', 'numba', or 'numpy', "
        f"got {backend!r}"
    )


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
