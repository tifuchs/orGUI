"""Thread-policy and amplitude parity for native kinematic CTR calculations."""

from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pytest

from .. import CTRuc, ctr_threads
from .._CTRnative import HAS_CPP_ACCEL, _CTRcalc_cpp
from .test_CTRdomain_integration import _wrapper


pytestmark = pytest.mark.skipif(
    not HAS_CPP_ACCEL, reason="Native CTR extension required"
)


def _kernel_args(name, count):
    rng = np.random.default_rng(9241)
    hkl = tuple(rng.uniform(-1.2, 1.5, (3, count)))
    basis = rng.uniform(0.1, 0.9, (24, 7))
    species = rng.uniform(0.2, 1.0, (3, 13))
    form_factors = species[np.arange(len(basis)) % len(species)]
    reference = np.array([[1., 0.1, 0.], [0., 1., 0.], [0., -0.2, 1.]])
    bulk_axes = np.diag([1.1, 0.97, 1.04])
    domains = np.array([
        np.column_stack((np.eye(3), np.zeros(3))),
        np.column_stack((np.diag([-1., -1., 1.]), [0.1, 0.04, 0.3])),
    ])
    attenuation = () if name == "unitcell_F_uc" else (0.03,)
    return (*hkl, *attenuation, basis, form_factors, reference, bulk_axes,
            np.eye(3), np.eye(3), domains, np.array([0.3, 0.7]), 1.)


@pytest.mark.parametrize("name", [
    "unitcell_F_uc", "unitcell_F_bulk", "unitcell_F_uc_bulk",
    "unitcell_F_uc_bulk_direct",
])
@pytest.mark.parametrize("count", [0, 1, 32, 517, 4097])
def test_point_partition_preserves_kinematic_amplitude(name, count):
    kernel = getattr(_CTRcalc_cpp, name)
    args = _kernel_args(name, count)

    def calculate(limit):
        with ctr_threads(limit):
            return kernel(*args)

    serial = calculate(1)
    with ctr_threads(8, force=True):
        np.testing.assert_array_equal(kernel(*args), serial)
    with ThreadPoolExecutor(max_workers=2) as callers:
        for result in callers.map(calculate, (0, 3, 24)):
            np.testing.assert_array_equal(result, serial)


@pytest.mark.parametrize("budget", [0, 2**24])
def test_finite_cell_batch_matches_independent_sums(budget):
    """Mix grids, factor rows, signed placements and unequal lateral areas."""
    args = _kernel_args("unitcell_F_uc", 517)
    hkl = args[:3]
    basis, factors, ref, b, r, inv, domains, weights = args[3:-1]
    cells = [
        (basis, factors, ref, b, r, inv, domains, weights, .83, 8., 9.),
        (basis, factors, ref * 1.03, b, r, inv, domains, -weights, .7, 8., 10.),
        (basis, factors, ref, b * 1.04, r, inv, domains, weights, 1., 1., 1.),
        (basis, factors[::-1].copy(), ref, b, r, inv, domains,
         np.array([0., -1.e-9]), .45, 8., 9.),
        (basis, factors, ref, b, r, inv, domains, np.zeros(2), 1., 1., 1.),
    ]
    expected = sum(
        area * (order * _CTRcalc_cpp.unitcell_F_uc(*hkl, *term, cell_area)) / cell_area
        for *term, order, area, cell_area in cells
    )
    old = CTRuc.form_factor_cache_stats()["budget_bytes"]
    try:
        CTRuc.clear_form_factor_cache()
        CTRuc.set_form_factor_cache_budget(budget)
        for threads in (4, 1):
            with ctr_threads(threads, force=True):
                result = _CTRcalc_cpp.finite_cell_sum(*hkl, cells)
            np.testing.assert_allclose(result, expected, atol=2e-12, rtol=2e-12)
        zeros = _CTRcalc_cpp.finite_cell_sum(*hkl, cells[-1:])
        np.testing.assert_array_equal(zeros, 0.)
        with pytest.raises(ValueError, match="length"):
            invalid = (*cells[-1][:-4], weights[:1], 1., 1., 1.)
            _CTRcalc_cpp.finite_cell_sum(*hkl, [cells[0], invalid])
    finally:
        CTRuc.set_form_factor_cache_budget(old)


@pytest.mark.parametrize("mode", ["signed", "periodic", "irregular", "rotated"])
def test_translated_finite_domains_match_individual_atom_sums(mode):
    """Check complex phases in a skew frame, including signed film corrections."""
    kernel = _CTRcalc_cpp.unitcell_F_uc
    args = list(_kernel_args("unitcell_F_uc", 517))
    axes = np.array([[3., .5, -.25], [0., 4., .125], [0., 0., 6.]])
    args[7:9] = axes, np.linalg.inv(axes)
    count = 19
    domains = np.repeat(args[-3][1:2], count, axis=0)
    domains[:, 2, 2] = .975
    domains[:, :, 3] = (
        [.125, -.5, 1.25] + np.arange(count)[:, None] * [.25, -.125, 1.5]
    )
    weights = np.full(count, -.75)
    if mode == "signed":
        weights[::2] = .25
    if mode == "irregular":
        domains[-1, 2, 3] += .001
    if mode == "rotated":
        domains[-1, 0, 0] = 1.
    expected = sum(
        kernel(*args[:-3], domains[d:d+1], weights[d:d+1], 1.) for d in range(count)
    )
    with ctr_threads(1):
        result = kernel(*args[:-3], domains, weights, 1.)
    np.testing.assert_allclose(result, expected, rtol=2e-12, atol=1e-10)
    with ctr_threads(4, force=True):
        threaded = kernel(*args[:-3], domains, weights, 1.)
    np.testing.assert_array_equal(threaded, result)


def test_periodic_single_atom_at_and_near_bragg_and_extinction():
    """Check the finite sum and its limit with positive and negative local L."""
    count = 128
    ell = np.array([0., -2., 1., 1. + 1e-12, -1. - 1e-11, .5, 1. / count])
    args = list(_kernel_args("unitcell_F_uc", len(ell)))
    args[:3] = np.zeros_like(ell), np.zeros_like(ell), ell
    args[3:5] = args[3][:1], args[4][:1]
    domains = np.repeat(args[-3][:1], count, axis=0)
    domains[:, 2, 3] = np.arange(count) + .25
    kernel = _CTRcalc_cpp.unitcell_F_uc
    first = kernel(*args[:-3], domains[:1], np.ones(1), 1.)
    expected = first * np.exp(2j * np.pi * np.outer(ell, np.arange(count))).sum(axis=1)
    actual = kernel(*args[:-3], domains, np.ones(count), 1.)
    np.testing.assert_allclose(actual, expected, rtol=2e-12, atol=1e-11)
    np.testing.assert_allclose(actual[:3], count * first[:3], rtol=1e-14)
    np.testing.assert_allclose(actual[-2:], 0., atol=1e-12)


def test_kinematic_schedule_limits_small_scans_and_tiles_long_scans():
    schedule = _CTRcalc_cpp._kinematic_point_schedule
    with ctr_threads(24):
        available, _ = schedule(4097, 48, 8)
        assert schedule(32, 48, 1) == (1, 1)
        # The film has enough work for five ranges, even with a limit of 24.
        workers, tiles = schedule(32, 48, 8)
        assert workers == min(available, 5)
        assert workers <= tiles <= 5
    if available >= 4:
        with ctr_threads(4):
            # Prefer four equally sized ranges to an uneven fifth tile.
            assert schedule(32, 48, 8) == (4, 4)
    with ctr_threads(3):
        workers, tiles = schedule(4097, 48, 8)
        assert workers == min(available, 3)
        assert tiles == (8 * workers if workers > 1 else 1)
    with ctr_threads(1):
        assert schedule(4097, 48, 8) == (1, 1)


def test_forced_threads_assign_balanced_ranges_and_restore_adaptive_policy():
    schedule = _CTRcalc_cpp._kinematic_point_schedule
    with ctr_threads(8):
        available, _ = schedule(4097, 48, 8)
        assert schedule(2000, 2, 1) == (1, 1)
        with ctr_threads(8, force=True):
            assert schedule(2000, 2, 1) == (available, available)
            capped = min(available, 2)
            assert schedule(2, 1, 1) == (capped, capped)
            assert schedule(0, 1, 1) == (1, 1)
            with ctr_threads(8):
                assert schedule(2000, 2, 1) == (1, 1)
            assert schedule(2000, 2, 1) == (available, available)
        assert schedule(2000, 2, 1) == (1, 1)
    with pytest.raises(ValueError, match="positive"):
        with ctr_threads(0, force=True):
            pass


@pytest.mark.parametrize("points", [0, 1, 4097])
def test_motif_placements_match_direct_affine_phases(points):
    """Factoring out translations preserves the phase of each placed atom."""
    rng = np.random.default_rng(112)
    hkl = rng.normal(size=(3, points))
    atoms = rng.uniform(-1., 1., size=(3, 4))
    factors = rng.normal(size=4) + 1j * rng.normal(size=4)
    linear = np.array([[1., .25, 0.], [0., .9, -.1], [.2, 0., -.85]])
    positions = linear @ atoms
    expected = np.zeros(points, dtype=complex)
    placements = []
    for weight, shift in [(1., [0., 0., 0.]), (-.4, [0., 0., 2.5]),
                          (.8, [-.37, .42, -.19])]:
        local = rng.normal(size=(3, 3)) @ hkl
        motif = factors @ np.exp(2j * np.pi * (positions.T @ local))
        shift = np.asarray(shift)
        placements.append((weight, motif, shift, local))
        placed = positions + shift[:, None]
        expected += weight * (factors @ np.exp(2j * np.pi * (placed.T @ local)))
    with ctr_threads(1):
        serial = _CTRcalc_cpp._sum_motif_placements(placements)
    with ctr_threads(8, force=True):
        parallel = _CTRcalc_cpp._sum_motif_placements(placements)
    np.testing.assert_allclose(serial, expected, atol=2e-12, rtol=2e-12)
    np.testing.assert_array_equal(parallel, serial)


def test_motif_placements_reject_mismatched_coordinates():
    placement = (1., np.ones(4, dtype=complex), [0., 0., 1.], np.ones((3, 2)))
    with pytest.raises(ValueError, match="local HKL"):
        _CTRcalc_cpp._sum_motif_placements([placement])


@pytest.mark.parametrize("name", ["unitcell_F_uc", "unitcell_F_bulk",
                                  "unitcell_F_uc_bulk", "unitcell_F_uc_bulk_direct"])
def test_prepared_factors_exact_match_and_fallback(name):
    args = _kernel_args(name, 517)
    offset = int(name != "unitcell_F_uc")
    transform = np.eye(3) if name.endswith("_direct") else args[5 + offset]
    table = _CTRcalc_cpp._prepare_kinematic_factors(
        *args[:3], transform, args[6 + offset], args[4 + offset]
    )
    kernel = getattr(_CTRcalc_cpp, name)
    expected = kernel(*args)
    moved = (args[0] + 0.03, *args[1:])
    changed = list(args)
    changed[4 + offset] = args[4 + offset].copy()
    changed[4 + offset][:, 0] += 0.1
    moved_expected, changed_expected = kernel(*moved), kernel(*changed)
    CTRuc.clear_form_factor_cache()
    before = CTRuc.form_factor_cache_stats()

    def evaluate(limit):
        with ctr_threads(limit), CTRuc.use_prepared_form_factors(table):
            return kernel(*args)

    with ThreadPoolExecutor(2) as callers:
        for value in callers.map(evaluate, (1, 8)):
            np.testing.assert_array_equal(value, expected)
    after = CTRuc.form_factor_cache_stats()
    assert (after["hits"], after["misses"]) == (before["hits"], before["misses"])
    with CTRuc.use_prepared_form_factors(table):
        np.testing.assert_array_equal(kernel(*moved), moved_expected)
        np.testing.assert_array_equal(kernel(*changed), changed_expected)
    assert CTRuc.form_factor_cache_stats()["misses"] > after["misses"]


def test_kinematic_threads_reuse_full_grid_form_factors():
    args = _kernel_args("unitcell_F_uc", 513)
    with ctr_threads(1):
        _CTRcalc_cpp.unitcell_F_uc(*args)
    before = CTRuc.form_factor_cache_stats()
    with ctr_threads(3):
        _CTRcalc_cpp.unitcell_F_uc(*args)
    after = CTRuc.form_factor_cache_stats()
    assert after["hits"] - before["hits"] == 3
    assert after["misses"] == before["misses"]


def test_public_preparation_snapshots_scan_and_survives_cache_clear(monkeypatch):
    monkeypatch.setattr(CTRuc, "CTR_ACCEL_BACKEND", "cpp")
    cell = CTRuc.UnitCell([3.8, 3.8, 5.6], [90., 90., 90.])
    cell.addAtom("Si", [0.2, 0.3, 0.4], 0.15, 0.22, 1.)
    cell.setEnergy(12000.)
    h = np.linspace(0.1, 0.8, 259)
    k = np.zeros_like(h)
    ell = np.ones_like(h)
    table = cell.prepare_form_factors(h, 0., 1.)
    with ctr_threads(1):
        expected = cell.F_uc(h, k, ell)
    CTRuc.clear_form_factor_cache()
    with ctr_threads(8), CTRuc.use_prepared_form_factors(table):
        before = CTRuc.form_factor_cache_stats()
        np.testing.assert_array_equal(cell.F_uc(h, k, ell), expected)
        assert CTRuc.form_factor_cache_stats() == before
        h += 0.1
        moved = cell.F_uc(h, k, ell)
    with ctr_threads(1):
        np.testing.assert_array_equal(moved, cell.F_uc(h, k, ell))
    assert not np.array_equal(moved, expected)


def test_incoherent_kinematic_fit_resolves_thread_policy(monkeypatch):
    from .._CTRsurface_states import _numpy_motif_placements

    monkeypatch.setattr(CTRuc, "CTR_ACCEL_BACKEND", "cpp")
    model = _wrapper(0.37)
    ell = np.linspace(0.11, 2.79, 67)
    hkl = np.resize([1., -2.], len(ell)), np.resize([-1., 1., 0.], len(ell)), ell
    with ctr_threads(1):
        expected = model.F2(*hkl)
        with monkeypatch.context() as fallback:
            fallback.setattr(
                _CTRcalc_cpp, "_sum_motif_placements", _numpy_motif_placements)
            np.testing.assert_allclose(model.F2(*hkl), expected, rtol=2e-12, atol=1e-9)
    # A valid context must take precedence even for nested bulk and film calls.
    monkeypatch.setenv("ORGUI_CTR_THREADS", "invalid")
    with ctr_threads(3):
        np.testing.assert_array_equal(model.F2(*hkl), expected)
    monkeypatch.setattr("orgui.datautils.xrayutils._CTRthreads._default_threads", None)
    with pytest.raises(ValueError, match="ORGUI_CTR_THREADS"):
        model.F2(*hkl)
