"""Packed native writes match the dense raw-counter and variance contracts."""

from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pytest

from orgui.app import _roi_sum_accel as roi

pytestmark = pytest.mark.skipif(
    not roi.HAS_CPP_BACKEND, reason="requires ROI extension"
)


def _geometry():
    centers = np.array(
        [[[4, 11], [4, 8]], [[10, 15], [5, 8]], [[6, 8], [7, 10]], [[0, 0], [0, 0]]]
    )
    rois = [centers.astype(np.int64)]
    for xx, yy in (
        ((1, 7), (2, 9)),
        ((10, 16), (2, 9)),
        ((5, 13), (0, 5)),
        ((6, 14), (7, 12)),
    ):
        rois.append(np.tile(np.array([[xx, yy]], dtype=np.int64), (4, 1, 1)))
    return rois


def _dense(image, mask, correction, rois, background, fit, repair):
    shape = (len(rois[0]), 4)
    counts, corr, bg, moments = (np.zeros(shape) for _ in range(4))
    gaps = np.empty((0, 2), dtype=np.int32)
    image = image.copy()
    if fit is not None:
        plan = roi.PolynomialBackgroundPlan(mask, *rois, fit, repair_plan=repair)
        plan.process(image, correction, counts, corr, moments)
    elif repair is not None:
        args = (mask, correction, *rois, gaps, gaps, counts, corr)
        if background is None:
            roi.processImage_repair_Carr(
                image, *args, 4, 3, 2, 3, moments=moments, plan=repair
            )
        else:
            roi.processImage_repair_bg_Carr(
                image, background, *args, bg, 4, 3, 2, 3, moments=moments, plan=repair
            )
    elif background is not None:
        roi.processImage_bg_Carr(
            image, background, mask, correction, *rois, counts, corr, bg
        )
    else:
        roi.processImage_Carr(image, mask, correction, *rois, counts, corr)
    groups = [counts, corr]
    if background is not None or repair is not None or fit is not None:
        groups.append(bg)
    if repair is not None or fit is not None:
        groups.append(moments)
    return np.column_stack(groups)


@pytest.mark.parametrize(
    "fit, use_background", [(None, False), (None, True), (2, False)]
)
@pytest.mark.parametrize("use_repair", [True, False])
def test_packed_active_ranges_match_dense_across_workers(
    fit, use_background, use_repair
):
    """Exercise reuse, empty centers, finite-donor changes and excluded rows."""
    shape = (13, 17)
    mask = np.zeros(shape, dtype=bool)
    mask[5, [5, 7, 10, 11]] = True
    gaps = np.empty((0, 2), dtype=np.int32)
    repair = (
        roi.PixelRepairPlan(mask, gaps, gaps, 4, 3, 2, 3, roi_covariance=True)
        if use_repair
        else None
    )
    correction = np.arange(np.prod(shape)).reshape(shape) / 30.0
    background = (correction + 0.5) if use_background else None
    dense_correction = correction.copy()
    if repair is None:
        dense_correction[mask] = np.nan
    dense_background = (
        None if background is None else np.where(mask, np.nan, background)
    )
    rois = _geometry()
    plan = roi.make_packed_roi_plan(
        mask,
        correction,
        *rois,
        background=background,
        fit_order=fit,
        repair_plan=repair,
        backend="cpp",
    )
    count = len(rois[0])
    out = np.full((2, 4, count + 2, plan.field_count), -1234.0)
    scratches = [plan.make_scratch() for _ in range(2)]
    assert plan.storage_bytes >= mask.nbytes
    if repair is not None:
        assert plan.scratch_bytes >= mask.nbytes

    def integrate(worker):
        rng = np.random.default_rng(931 + worker)
        for k in range(4):
            image = rng.poisson(18.0, size=shape).astype(float)
            image[mask] = -1.0  # The detector's masked sentinel must never be counted.
            if k % 2:
                image[3:7, 5] = np.nan
                image[5, 6] = np.nan
            if k == 3:
                image[3:8, 8:14] = np.nan  # A failed repair after a successful frame.
            image.flags.writeable = False
            before = image.copy()
            packed = out[worker, k, 1:-1]
            scratch = scratches[worker]
            for first, stop in ((2, count), (0, 0), (0, 2)):
                plan.sum_into(image, first, stop, packed[first:stop], scratch)
            expected = _dense(
                image, mask, dense_correction, rois, dense_background, fit, repair
            )
            np.testing.assert_allclose(packed, expected, atol=1e-8, rtol=1e-10)
            plan.sum_cyclic_into(image, 2, 2 + count, packed, scratch)
            np.testing.assert_allclose(
                packed, np.roll(expected, -2, axis=0), atol=1e-8, rtol=1e-10
            )
            plan.sum_cyclic_into(image, count, count + 2, packed[:2], scratch)
            np.testing.assert_allclose(packed[:2], expected[:2], atol=1e-8, rtol=1e-10)
            np.testing.assert_array_equal(image, before)

    with ThreadPoolExecutor(2) as executor:
        list(executor.map(integrate, range(2)))
    np.testing.assert_array_equal(out[:, :, [0, -1], :], -1234.0)


def test_packed_validates_output_views_and_ownership():
    """Reject silent output conversions, overlapping arrays, or invalid slices."""
    rois = _geometry()
    image = np.ones((13, 17))
    mask = np.zeros_like(image, dtype=bool)
    plan = roi.make_packed_roi_plan(mask, image, *rois, backend="cpp")
    other = roi.make_packed_roi_plan(mask, image, *rois, backend="cpp")
    scratch = plan.make_scratch()
    out = np.empty((4, 8))
    with pytest.raises(ValueError):
        plan.sum_into(image, -1, 3, out, scratch)
    with pytest.raises(ValueError):
        plan.sum_into(image, 0, 4, out, other.make_scratch())
    for invalid in (
        out.astype("f4"),
        out[:, ::-1],
        np.zeros((3, 8)),
        image.ravel()[:32].reshape(4, 8),
    ):
        with pytest.raises((TypeError, ValueError)):
            plan.sum_into(image, 0, 4, invalid, scratch)
    out.flags.writeable = False
    with pytest.raises(ValueError):
        plan.sum_into(image, 0, 4, out, scratch)
