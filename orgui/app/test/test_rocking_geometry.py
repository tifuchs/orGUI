import numpy as np
import pytest

from orgui.app.rocking_geometry import (
    prepare_rocking_rectangles,
    rocking_geometry_prepare_bytes,
    rocking_repair_region,
)


@pytest.mark.parametrize("auto", [(True, False), (False, True), (True, True)])
def test_segmented_auto_sizes_preserve_projection_and_clip_strips(auto):
    # Nonconsecutive ordinals, two median positions, a singleton and a line
    # with zero vertical spacing. The acquisition may visit the same pixel.
    xy = np.array([[0, 1], [3, 5], [5, 6], [9, 6], [1, 2], [1, 2]])
    line_index = [2, 2, 2, 5, 17, 17]
    projected = np.array([[3, 5], [4, 6], [5, 7], [7, 3], [5, 5], [3, 3]])
    rectangles = prepare_rocking_rectangles(
        xy,
        line_index,
        (8, 10),
        (1, 1),
        (2, 3, 1, 2),
        size_exact=projected,
        auto_size_xy=auto,
    )
    assert rectangles.dtype == np.int64 and rectangles.flags.c_contiguous
    assert rectangles.shape == (5, 6, 2, 2)
    # Original projected sizes survive on the singleton and on non-auto axes.
    expected_size = projected.copy()
    for axis, enabled in enumerate(auto):
        if enabled:
            expected_size[:3, axis] = 3
            expected_size[4:, axis] = 0
    for i, ((x, y), (w, h)) in enumerate(zip(xy, expected_size, strict=True)):
        x0, x1 = max(0, x - w // 2), min(10, x + (w + 1) // 2)
        y0, y1 = max(0, y - h // 2), min(8, y + (h + 1) // 2)
        np.testing.assert_array_equal(
            rectangles[:, i],
            [
                [[x0, x1], [y0, y1]],
                [[max(0, x0 - 2), x0], [y0, y1]],
                [[x1, min(10, x1 + 3)], [y0, y1]],
                [[x0, x1], [max(0, y0 - 1), y0]],
                [[x0, x1], [y1, min(8, y1 + 2)]],
            ],
        )


def test_single_pixels_use_nearest_index_and_keep_detector_edge_ties():
    """Round ties to even on both axes, staying on the detector at its edge."""
    rectangles = prepare_rocking_rectangles(
        [[2.3, 2.7], [2.7, 2.3], [2.5, 3.5], [5.5, 4.5]],
        [0, 0, 0, 0], (5, 6), (1, 1), (0, 0, 0, 0),
    )
    np.testing.assert_array_equal(
        rectangles[0, :, :, 0], [[2, 3], [3, 2], [2, 4], [5, 4]],
    )
    np.testing.assert_array_equal(rectangles[0, :, :, 1] - rectangles[0, :, :, 0], 1)


def test_dense_half_pixel_rounding_and_empty_geometry():
    result = prepare_rocking_rectangles(
        [[2.5, 1.5], [3.51, 2.49]], [0, 0], (5, 7), (3, 2), (0, 0, 0, 0)
    )
    # Round both edges to even before assigning the odd-size remainder.
    np.testing.assert_array_equal(result[0], [[[1, 4], [0, 2]], [[2, 5], [1, 3]]])
    empty = prepare_rocking_rectangles(
        np.empty((0, 2)),
        [],
        (5, 7),
        (1, 1),
        (0, 0, 0, 0),
        auto_size_xy=(True, True),
    )
    assert empty.shape == (5, 0, 2, 2)


def test_repair_union_matches_overlapping_clipped_slices():
    bounds = np.array(
        [
            [[0, 4], [1, 3]],
            [[2, 6], [0, 2]],
            [[0, 4], [1, 3]],
            [[6, 6], [0, 3]],
            [[1, 5], [2, 2]],
        ]
    )
    expected = np.zeros((3, 6), dtype=bool)
    expected[1:3, :4] = expected[:2, 2:6] = True
    np.testing.assert_array_equal(rocking_repair_region(bounds, (3, 6)), expected)
    assert not rocking_repair_region(bounds[:0], (3, 6)).any()


def test_geometry_preflight_includes_detector_and_sorted_copy_when_repairing():
    rows, shape = 21, (93, 117)
    rectangles_bytes = rows * 5 * 4 * 8
    plain = rocking_geometry_prepare_bytes(rows, shape)
    repair = rocking_geometry_prepare_bytes(rows, shape, repair=True)
    assert plain >= 2 * rectangles_bytes
    assert repair >= 2 * rectangles_bytes + (94 * 118 * 4) + 93 * 117
    assert repair > plain
