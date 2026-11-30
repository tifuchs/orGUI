"""Check the NumPy packed counter path without requiring a native extension."""

from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pytest

from orgui.app._roi_sum_accel import make_packed_roi_plan
from orgui.app._roi_sum_packed_numpy import numpy_packed_roi_memory_costs
from orgui.app.rocking_schedule import prepare_rocking_schedule


def _rectangles():
    # Overlapping strips are independent samples in the legacy background.
    center = np.array([[[1, 5], [0, 3]], [[5, 5], [4, 4]], [[0, 2], [1, 3]]])
    side = np.array([[[0, 3], [1, 3]], [[0, 0], [0, 0]], [[1, 3], [2, 4]]])
    return (center, side, side.copy(), center.copy(), np.roll(side, 1, axis=0))


def _expected(mask, fields, rois):
    rows = []
    for rectangles in zip(*rois):
        row = []
        for index, field in enumerate(fields):
            sums = []
            counts = []
            for (x0, x1), (y0, y1) in rectangles:
                coverage = fields[0] if index == 1 else field
                valid = ~mask[y0:y1, x0:x1] & np.isfinite(coverage[y0:y1, x0:x1])
                values = field[y0:y1, x0:x1]
                sums.append(np.sum(values, where=valid & np.isfinite(values)))
                counts.append(valid.sum())
            row.extend((sums[0], counts[0], sum(sums[1:]), sum(counts[1:])))
        rows.append(row)
    return np.array(rows)


@pytest.mark.parametrize("with_background", [True, False])
def test_overlapping_rectangles_and_wrapped_ranges_match_pixel_sums(with_background):
    """Keep masked-pixel counts, NaNs, infinities and empty rectangle conventions."""
    rois = _rectangles()
    mask = np.zeros((4, 5), dtype=bool)
    mask[1, 2] = True
    image = np.arange(20.0).reshape(mask.shape)
    image[0, 4] = np.inf
    image[1, 1] = np.nan
    correction = image + 1
    correction[3, 2] = np.nan
    background = image - 1 if with_background else None
    fields = [image, correction] + ([background] if with_background else [])
    expected = _expected(mask, fields, rois)
    plan = make_packed_roi_plan(
        mask, correction, *rois, background=background, backend="numpy"
    )
    costs = numpy_packed_roi_memory_costs(*rois, has_background=with_background)
    assert costs.shared_bytes == plan.storage_bytes
    assert costs.worker_bytes == plan.scratch_bytes
    assert costs.prepare_bytes >= plan.scratch_bytes
    # Changing inputs after prepare must leave worker results stable.
    mask[:] = True
    rois[0][:] = 0
    correction[:] = 1000.0
    if with_background:
        background[:] = -999.0

    output = np.full((4, 5, plan.field_count), -234.0)
    scratches = [plan.make_scratch() for _ in range(4)]

    def _worker(i):
        scratch = scratches[i]
        view = output[i, 1:4]
        if i % 2:
            plan.sum_cyclic_into(image, 2, 5, view, scratch)
            np.testing.assert_equal(view, expected[[2, 0, 1]])
        else:
            plan.sum_into(image, 1, 3, view[1:], scratch)
            plan.sum_into(image, 0, 1, view[:1], scratch)
            np.testing.assert_equal(view, expected)

    with ThreadPoolExecutor(4) as pool:
        list(pool.map(_worker, range(4)))
    np.testing.assert_equal(output[:, [0, 4]], -234.0)
    assert plan.scratch_bytes == sum(
        a.nbytes for a in vars(scratches[0]).values() if isinstance(a, np.ndarray)
    )


def test_validate_ranges_worker_outputs_and_empty_geometry():
    """Reject mismatched inputs and preserve the zero-ROI case."""
    mask = np.zeros((4, 5), dtype=bool)
    image = np.zeros(mask.shape)
    regions = _rectangles()
    plan = make_packed_roi_plan(mask, image, *regions, backend="numpy")
    scratch = plan.make_scratch()
    out = np.empty((1, 8))
    for bad_out in (out.astype("f4"), out[:, ::-1], image.ravel()[:8].reshape(1, 8)):
        with pytest.raises(ValueError):
            plan.sum_into(image, 0, 1, bad_out, scratch)
    for first, stop in ((-1, 0), (4, 5), (2, 6)):
        with pytest.raises(ValueError):
            plan.sum_cyclic_into(image, first, stop, out, scratch)
    with pytest.raises(ValueError):
        plan.sum_into(image, 0, 1, out, None)
    empty = np.empty((0, 2, 2), dtype=int)
    plan = make_packed_roi_plan(mask, image, *(empty,) * 5, backend="numpy")
    plan.sum_into(image, 0, 0, out[:0], plan.make_scratch())
    regions[0][0, 0, 1] = 6
    with pytest.raises(ValueError):
        make_packed_roi_plan(mask, image, *regions, backend="numpy")


def test_empty_first_slice_on_theta_seam():
    """A scheduled cycle can start exactly one past the last sorted peak."""
    schedule = prepare_rocking_schedule([179.0], [-179.0, -178.0], 5.0)
    mask = np.zeros((4, 5), dtype=bool)
    image = np.arange(20.0).reshape(mask.shape)
    regions = [r[schedule.roi_order] for r in _rectangles()]
    plan = make_packed_roi_plan(mask, image, *regions, backend="numpy")
    out = np.empty((2, plan.field_count))
    plan.sum_cyclic_into(
        image, schedule.first[0], schedule.stop[0], out, plan.make_scratch()
    )
    np.testing.assert_equal(out, _expected(mask, [image, image], regions))
