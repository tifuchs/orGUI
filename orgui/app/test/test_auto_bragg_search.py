import numpy as np
import pytest

from orgui.app import autoBraggSearch
from orgui.backend.scans import SimulationScan
from orgui.datautils.xrayutils import CTRcalc, HKLVlieg


def test_rocking_count_test_sparse_sidebands_and_search_correction():
    """One photon in three signal frames against nine empty frames is ordinary."""
    offsets = np.arange(-6, 8)
    counts = (offsets == 0).astype(int)
    counts[np.abs(offsets) == 2] = 1000  # Guard frames are unused.
    result = autoBraggSearch.rocking_count_test(counts, offsets, 1., trials=3)
    assert (result.on, result.off, result.excess) == (1, 0, 1)
    assert result.local_p == pytest.approx(.25)
    assert result.scan_p == pytest.approx(.75)
    exposure = np.where(np.abs(offsets) <= 1, 3., 1.)
    result = autoBraggSearch.rocking_count_test(counts, offsets, exposure)
    assert result.local_p == pytest.approx(.5)
    assert autoBraggSearch.rocking_count_test(counts * 0, offsets, 1.).scan_p == 1.


@pytest.mark.parametrize("width,strength", [(0, 25), (1, 10), (4, 6), (4, 2000)])
def test_automatic_rocking_window_tracks_peak_and_corrects_for_widths(width, strength):
    """Recover narrow and broad excesses against the same Poisson background."""
    offsets = np.arange(-12, 13)
    counts = 5 + strength * (np.abs(offsets) <= width)
    test = autoBraggSearch.rocking_count_test
    result = test(counts, offsets, 1., trials=3, half_width=None)
    assert result.half_width == width
    local_p = min(test(counts, offsets, 1., half_width=w).local_p
                  for w in [0, 1, 2, 4, 8])
    assert result.local_p == local_p
    assert result.scan_p == pytest.approx(min(1., 3 * 5 * local_p))


def test_automatic_window_keeps_sparse_noise_and_truncated_scans_unassigned():
    """Searching widths still requires two sidebands and a significant excess."""
    offsets = np.arange(-8, 9)
    counts = (offsets == 0).astype(int)
    test = autoBraggSearch.rocking_count_test
    result = test(counts, offsets, 1., half_width=None)
    assert result.half_width == 0
    assert result.scan_p == pytest.approx(4 / 15)
    assert test(counts[7:], offsets[7:], 1., half_width=None) is None


@pytest.mark.parametrize("bad", [np.nan, -1., .5])
def test_rocking_test_requires_true_counts_exposure_and_both_sidebands(bad):
    """Missing counts and incomplete sidebands cannot substantiate a peak."""
    offsets = np.arange(-4, 5)
    counts = np.ones(9)
    exposure = np.ones(9)
    exposure[-1] = 0.
    assert autoBraggSearch.rocking_count_test(counts, offsets, exposure) is None
    assert autoBraggSearch.rocking_count_test(counts[3:], offsets[3:], 1.) is None
    counts[-1] = bad
    assert autoBraggSearch.rocking_count_test(counts, offsets, 1.) is None


def test_refinement_tests_same_fine_curve_after_recentering():
    """The fine ROI follows the peak and supplies both the COM and raw evidence."""
    scan = SimulationScan((12, 12), 6., -6., 13)
    scan.images[:] = 10.
    scan.images[6, 5, 5] += 50
    scan.images[6, 5, 8] += 2000  # Outside the fine ROI at the original prediction.
    scan.images[:, 5, 6] = 777.
    scan.images[1, 5, 5] += 500
    mask = np.zeros((12, 12), bool)
    mask[5, 6] = True
    scan.exposure_time = np.ones(13)
    scan.exposure_time[5:8] = 2.
    options = dict(
        axis_half_width=6., fine_axis_half_width=3., roi_size=(10, 10),
        fine_roi_size=(3, 3), mask=mask, excluded_images=[1, 4], peak_half_width=1,
        background_image=np.full(mask.shape, 9.),
    )
    peak = autoBraggSearch.refine_peak_3d(
        scan, autoBraggSearch.ImageMaximum(6, np.array([5, 5]), 60.),
        **options,
    )
    assert peak.xy[0] > 6
    np.testing.assert_array_equal(peak.rocking_axis, scan.axis[3:10])
    # Eight unmasked pixels contribute 10 raw or 1 corrected count per frame.
    np.testing.assert_allclose(peak.rocking_curve, [8, np.nan, 8, 2008, 8, 8, 8])
    result = peak.evidence
    assert (result.on, result.off) == (3 * 80 + 2000, 2 * 80)
    assert result.excess == pytest.approx(result.on - 6 / 2 * result.off)
    assert result.scan_p < .01

    # A narrower fine curve cannot borrow sidebands from the coarse search.
    options["fine_axis_half_width"] = 2.
    peak = autoBraggSearch.refine_peak_3d(
        scan, autoBraggSearch.ImageMaximum(6, np.array([5, 5]), 60.), **options,
    )
    assert peak.evidence is None


def test_reported_counts_distinguish_diffuse_excess_from_localized_spot():
    """Identical rocking sums at image 4432 can have opposite spatial evidence."""
    offsets = np.arange(-30, 31)
    on = np.abs(offsets) <= 16
    off = np.abs(offsets) > 17
    counts = np.zeros(61, dtype=int)
    counts[on] = np.diff(np.linspace(0, 46469, 34).astype(int))
    counts[off] = np.diff(np.linspace(0, 32627, 27).astype(int))
    core = counts // 4
    test = autoBraggSearch.rocking_count_test
    opts = dict(trials=6_800_000_000, half_width=16, core_trials=9, refined_offset=-8)
    diffuse = test(counts, offsets, 1., core_counts=core, **opts)
    assert diffuse.local_p == pytest.approx(6.4e-58, rel=.01, abs=0.)
    assert diffuse.scan_p == 1.
    core[on] += 115  # Redistribute the same counts towards the measured position.
    spot = test(counts, offsets, 1., core_counts=core, **opts)
    assert (spot.on, spot.off) == (diffuse.on, diffuse.off)
    assert spot.local_p == diffuse.local_p
    assert spot.scan_p < .01


class CountingScan(SimulationScan):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.read_images = []

    def get_raw_img(self, i):
        self.read_images.append(i)
        return super().get_raw_img(i)


def test_iter_sharp_peak_candidates_yields_before_scan_end():
    scan = CountingScan((8, 8), 0.0, 19.0, 20)
    scan.images[:] = 10.0
    scan.images[7, 3, 4] = 500.0

    candidates = autoBraggSearch.iter_sharp_peak_candidates(
        scan,
        burn_in=3,
        history=4,
        min_history=4,
        level_z=6.0,
        derivative_z=6.0,
        lookahead=1,
    )

    candidate = next(candidates)

    assert candidate.imageno == 7
    np.testing.assert_allclose(candidate.xy, [4.0, 3.0])
    assert max(scan.read_images) == 8
    assert 9 not in scan.read_images


def test_iter_sharp_peak_candidates_threaded_matches_single_thread():
    scan = SimulationScan((8, 8), 0.0, 19.0, 20)
    scan.images[:] = 10.0
    scan.images[7, 3, 4] = 500.0
    scan.images[12, 5, 6] = 700.0

    kwargs = {
        "burn_in": 3,
        "history": 4,
        "min_history": 4,
        "level_z": 6.0,
        "derivative_z": 6.0,
        "lookahead": 1,
        "refractory": 1,
    }

    single = list(autoBraggSearch.iter_sharp_peak_candidates(scan, **kwargs))
    threaded = list(
        autoBraggSearch.iter_sharp_peak_candidates(scan, max_workers=4, **kwargs)
    )

    assert [candidate.imageno for candidate in threaded] == [
        candidate.imageno for candidate in single
    ]
    for threaded_candidate, single_candidate in zip(threaded, single):
        np.testing.assert_allclose(threaded_candidate.xy, single_candidate.xy)
        assert threaded_candidate.value == single_candidate.value


def test_iter_sharp_peak_candidates_subtracts_background_image():
    scan = SimulationScan((8, 8), 0.0, 19.0, 20)
    scan.images[:] = 10.0
    scan.images[7, 3, 4] = 500.0
    scan.images[12, 5, 6] = 450.0
    background = np.zeros((8, 8), dtype=float)
    background[3, 4] = 495.0

    candidates = autoBraggSearch.iter_sharp_peak_candidates(
        scan,
        background_image=background,
        burn_in=3,
        history=4,
        min_history=4,
        level_z=6.0,
        derivative_z=6.0,
        lookahead=1,
        refractory=1,
    )

    candidate = next(candidates)

    assert candidate.imageno == 12
    np.testing.assert_allclose(candidate.xy, [6.0, 5.0])
    assert candidate.value == 450.0


def test_iter_sharp_peak_candidates_rejects_image_when_maximum_near_mask():
    scan = SimulationScan((8, 8), 0.0, 19.0, 20)
    scan.images[:] = 10.0
    scan.images[7, 3, 4] = 500.0
    scan.images[7, 6, 6] = 450.0
    scan.images[12, 5, 6] = 700.0
    mask = np.zeros((8, 8), dtype=bool)
    mask[3, 5] = True

    candidates = autoBraggSearch.iter_sharp_peak_candidates(
        scan,
        mask=mask,
        burn_in=3,
        history=4,
        min_history=4,
        level_z=6.0,
        derivative_z=6.0,
        lookahead=1,
        refractory=1,
        mask_distance=1,
    )

    candidate = next(candidates)

    assert candidate.imageno == 12
    np.testing.assert_allclose(candidate.xy, [6.0, 5.0])


def test_iter_sharp_peak_candidates_can_continue_after_rejected_candidate():
    scan = CountingScan((8, 8), 0.0, 19.0, 20)
    scan.images[:] = 10.0
    scan.images[7, 3, 4] = 500.0
    scan.images[12, 5, 6] = 700.0

    candidates = autoBraggSearch.iter_sharp_peak_candidates(
        scan,
        burn_in=3,
        history=4,
        min_history=4,
        level_z=6.0,
        derivative_z=6.0,
        lookahead=1,
        refractory=1,
    )

    first = next(candidates)
    second = next(candidates)

    assert first.imageno == 7
    assert second.imageno == 12
    assert max(scan.read_images) == 13


def test_seed_u_from_single_reflection_uses_existing_zmode_solver():
    lattice = HKLVlieg.Lattice([3.0, 4.0, 5.0], [90.0, 90.0, 90.0])
    ub = HKLVlieg.UBCalculator(lattice, 70.0)
    ub.defaultU()
    hkl = np.array([1.0, 1.0, 0.0])
    pos = np.array(
        [
            np.deg2rad(0.2),
            np.deg2rad(8.0),
            np.deg2rad(4.0),
            np.deg2rad(-12.0),
            0.0,
            0.0,
        ]
    )

    expected = HKLVlieg.UBCalculator(lattice, 70.0)
    expected.defaultU()
    expected.zmodeUSingleRefl(pos, hkl)

    seeded_u = autoBraggSearch.seed_u_from_single_reflection(ub, pos, hkl)

    np.testing.assert_allclose(seeded_u, expected.getU(), atol=1e-12)


def test_rank_ub_seeds_prefers_reflection_with_matching_q_norm():
    xtal = CTRcalc.UnitCell([4.0, 4.0, 4.0], [90.0, 90.0, 90.0])
    xtal.addAtom("Pt", [0.0, 0.0, 0.0], 0.1, 0.1, 1.0)
    xtal.setEnergy(70000.0)
    ub = HKLVlieg.UBCalculator(xtal, 70.0)
    ub.defaultU()
    hkl = np.array([1.0, 0.0, 0.0])
    q_norm = np.linalg.norm(xtal.B_mat @ hkl)
    delta = 2.0 * np.arcsin(q_norm / (2.0 * ub.getK()))

    class FakeDetector:
        def surfaceAnglesPoint(self, y, x, mu):
            return np.array([0.0]), np.array([delta])

    peak = autoBraggSearch.RefinedPeak(
        candidate=autoBraggSearch.ImageMaximum(
            imageno=0, xy=np.array([2.0, 3.0]), value=100.0
        ),
        xy=np.array([2.0, 3.0]),
        imageno=0,
        axis_value=0.0,
        value=100.0,
    )

    seeds = autoBraggSearch.rank_ub_seeds(
        [peak],
        FakeDetector(),
        lambda _imageno: (0.0, 0.0),
        ub,
        xtal,
        0.0,
        0.0,
        qnorm_tolerance=1e-6,
        max_q=3.0,
    )

    assert seeds
    np.testing.assert_allclose(
        np.linalg.norm(xtal.B_mat @ seeds[0].hkl),
        q_norm,
    )


def test_allowed_bragg_in_q_region_sorts_by_intensity_and_deduplicates():
    xtal = CTRcalc.UnitCell([4.0, 4.0, 4.0], [90.0, 90.0, 90.0])
    xtal.addAtom("Pt", [0.0, 0.0, 0.0], 0.1, 0.1, 1.0)
    xtal.setEnergy(70000.0)
    qnorm = np.linalg.norm(xtal.B_mat @ np.array([1.0, 0.0, 0.0]))

    hkls, intensity, norms = autoBraggSearch.allowed_bragg_in_q_region(
        xtal, qnorm, 1e-6, max_q=3.0
    )

    assert len(hkls) == 3
    assert intensity[0] > 0.0
    np.testing.assert_allclose(norms, qnorm)


def test_allowed_bragg_same_q_returns_full_same_norm_group():
    xtal = CTRcalc.UnitCell([4.0, 4.0, 4.0], [90.0, 90.0, 90.0])
    xtal.addAtom("Pt", [0.0, 0.0, 0.0], 0.1, 0.1, 1.0)
    xtal.setEnergy(70000.0)
    qnorm = np.linalg.norm(xtal.B_mat @ np.array([1.0, 0.0, 0.0]))

    hkls, intensity, norms = autoBraggSearch.allowed_bragg_same_q(
        xtal, qnorm, tolerance=1e-6, max_q=3.0
    )

    assert len(hkls) == 3
    assert intensity[0] > 0.0
    np.testing.assert_allclose(norms, qnorm)
    # One representative per Friedel pair. Which one is kept follows the
    # stable |Q| sort in ReciprocalNavigation.allowedReflections, so it is
    # reproducible across numpy versions rather than left to the sort kernel.
    assert {tuple(hkl) for hkl in hkls} == {
        (1, 0, 0),
        (0, 1, 0),
        (0, 0, 1),
    }


def test_deduplicate_only_merges_sign_inverted_equal_f_and_q():
    hkls = np.array(
        [
            [-1.0, 1.0, 1.0],
            [1.0, 1.0, 1.0],
            [1.0, -1.0, 1.0],
            [1.0, 2.0, 0.0],
            [2.0, 1.0, 0.0],
            [1.0, 1.0, 1.0],
        ]
    )
    structure_factor = np.array(
        [
            2.0 + 0.0j,
            2.0 + 0.0j,
            3.0 + 0.0j,
            2.0 + 0.0j,
            2.0 + 0.0j,
            2.0 + 0.0j,
        ]
    )
    norms = np.array([1.5, 1.5, 1.5, 2.0, 2.0, 1.6])

    deduped_hkls, _structure_factor, deduped_norms = (
        autoBraggSearch._deduplicate_structure_equivalent(hkls, structure_factor, norms)
    )

    assert len(deduped_hkls) == 5
    assert any(np.allclose(hkl, [-1.0, 1.0, 1.0]) for hkl in deduped_hkls)
    assert any(np.allclose(hkl, [1.0, -1.0, 1.0]) for hkl in deduped_hkls)
    assert any(np.allclose(hkl, [1.0, 2.0, 0.0]) for hkl in deduped_hkls)
    assert any(np.allclose(hkl, [2.0, 1.0, 0.0]) for hkl in deduped_hkls)
    kept_shifted_q = [
        norm
        for hkl, norm in zip(deduped_hkls, deduped_norms)
        if np.allclose(hkl, [1.0, 1.0, 1.0])
    ]
    np.testing.assert_allclose(kept_shifted_q, [1.6])


def test_allowed_bragg_in_q_region_accepts_reciprocal_scale():
    xtal = CTRcalc.UnitCell([4.0, 4.0, 4.0], [90.0, 90.0, 90.0])
    xtal.addAtom("Pt", [0.0, 0.0, 0.0], 0.1, 0.1, 1.0)
    xtal.setEnergy(70000.0)
    configured_qnorm = np.linalg.norm(xtal.B_mat @ np.array([1.0, 0.0, 0.0]))
    measured_qnorm = 1.08 * configured_qnorm

    hkls_without_scale, _intensity, _norms = autoBraggSearch.allowed_bragg_in_q_region(
        xtal, measured_qnorm, 1e-6, max_q=3.0
    )
    hkls_with_scale, _intensity, norms = autoBraggSearch.allowed_bragg_in_q_region(
        xtal,
        measured_qnorm,
        1e-6,
        max_q=3.0,
        qnorm_scale=1.08,
    )

    assert len(hkls_without_scale) == 0
    assert len(hkls_with_scale) == 3
    np.testing.assert_allclose(norms, configured_qnorm)


def test_estimate_qnorm_scale_reports_direct_lattice_scale():
    xtal = CTRcalc.UnitCell([4.0, 4.0, 4.0], [90.0, 90.0, 90.0])
    xtal.addAtom("Pt", [0.0, 0.0, 0.0], 0.1, 0.1, 1.0)
    xtal.setEnergy(70000.0)
    ub = HKLVlieg.UBCalculator(xtal, 70.0)
    ub.defaultU()
    configured_qnorm = np.linalg.norm(xtal.B_mat @ np.array([1.0, 0.0, 0.0]))
    reciprocal_scale = 1.08
    delta = 2.0 * np.arcsin(reciprocal_scale * configured_qnorm / (2.0 * ub.getK()))

    class FakeDetector:
        def surfaceAnglesPoint(self, y, x, mu):
            return np.array([0.0]), np.array([delta])

    peaks = [
        autoBraggSearch.RefinedPeak(
            candidate=autoBraggSearch.ImageMaximum(
                imageno=i, xy=np.array([2.0, 3.0]), value=100.0
            ),
            xy=np.array([2.0, 3.0]),
            imageno=i,
            axis_value=0.0,
            value=100.0,
        )
        for i in range(3)
    ]

    estimate = autoBraggSearch.estimate_qnorm_scale(
        peaks,
        FakeDetector(),
        lambda _imageno: (0.0, 0.0),
        ub,
        xtal,
        0.0,
        0.0,
        tolerance=0.2,
        max_q=3.0,
    )

    assert estimate is not None
    np.testing.assert_allclose(estimate["qnorm_scale"], reciprocal_scale, rtol=1e-12)
    np.testing.assert_allclose(estimate["direct_lattice_scale"], 1.0 / reciprocal_scale)


def test_estimate_rocking_intensity_reports_prominence_z():
    peak = autoBraggSearch.RefinedPeak(
        candidate=autoBraggSearch.ImageMaximum(
            imageno=0, xy=np.array([2.0, 3.0]), value=100.0
        ),
        xy=np.array([2.0, 3.0]),
        imageno=0,
        axis_value=0.0,
        value=100.0,
        rocking_curve=np.array([10.0, 11.0, 10.0, 60.0, 11.0, 10.0, 11.0]),
        rocking_axis=np.arange(7.0),
    )

    estimate = autoBraggSearch.estimate_rocking_intensity(peak)

    assert estimate is not None
    assert estimate["intensity"] > 0.0
    assert estimate["prominence_z"] > 6.0
