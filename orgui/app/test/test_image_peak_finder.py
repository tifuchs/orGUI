import numpy as np
import pytest

from orgui.app import imagePeakFinder
from orgui.backend.scans import SimulationScan


@pytest.mark.parametrize("use_background", [False, True])
def test_shared_curve_matches_existing_centroid_curve_at_clipped_roi(use_background):
    """Both uses share odd-width ROI rounding, clipping, mask and excluded frames."""
    scan = SimulationScan((8, 8), 0., 6., 7)
    scan.images[:] = np.arange(64).reshape(8, 8) + 10
    scan.images[3, 2, 0] += 500
    scan.images[4, 1, 0] += .5  # Non-count data can locate a COM but cannot be tested.
    mask = np.zeros((8, 8), bool)
    mask[2, 1] = True
    bg = np.arange(64).reshape(8, 8) / 4 if use_background else None
    options = dict(mask=mask, excluded_images=[1], background_image=bg,
                   return_rocking_curve=True)
    args = ([.5, 2.5], 5, 3, scan, [0., 6.])
    original = imagePeakFinder.find_COM_Image(*args, **options)
    shared = imagePeakFinder.find_COM_Image(
        *args, return_rocking_counts=True, **options,
    )
    np.testing.assert_allclose(shared["rocking_curve"], original["rocking_curve"])
    np.testing.assert_allclose(shared["xy"], original["xy"])
    assert shared["axis_com"] == original["axis_com"]
    # roiCoords clips the x extent to [0,3) and rounds the y extent to [1,4).
    usable = ~mask[1:4, :3]
    expected = scan.images[:, 1:4, :3][:, usable].sum(axis=1)
    expected[[1, 4]] = np.nan
    np.testing.assert_allclose(shared["raw_counts"], expected)


def test_calc_image_range_subtracts_background_for_max_sum_and_rocking_curve():
    scan = SimulationScan((4, 4), 0.0, 2.0, 3)
    scan.images[:] = 10.0
    scan.images[1, 2, 2] = 50.0
    background = np.ones((4, 4), dtype=float) * 2.0
    background[2, 2] = 5.0

    images = imagePeakFinder.calc_image_range(
        scan,
        [0.0, 2.0],
        background_image=background,
        rocking_curve={"xy_start": [2.0, 2.0], "xsize": 2, "ysize": 2},
    )

    expected0 = scan.images[0] - background
    expected1 = scan.images[1] - background
    expected2 = scan.images[2] - background
    np.testing.assert_allclose(images["sum"], expected0 + expected1 + expected2)
    np.testing.assert_allclose(
        images["max"],
        np.maximum(np.maximum(expected0, expected1), expected2),
    )
    np.testing.assert_allclose(
        images["rocking_curve"],
        [
            np.nansum(expected0[1:3, 1:3]),
            np.nansum(expected1[1:3, 1:3]),
            np.nansum(expected2[1:3, 1:3]),
        ],
    )
