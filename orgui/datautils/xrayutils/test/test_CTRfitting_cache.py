"""Fit-scoped reuse and invalidation of complex kinematic amplitudes."""

from unittest.mock import patch

import numpy as np
import pytest

from .. import (
    CTRfilm,
    CTRuc,
    ctr_fitting,
    ctr_fitting_info,
    ctr_threads,
    get_ctr_threads,
)
from ..CTRdistributions import RecenteredSkellamProfile
from ..CTRfilm import SkellamSurface
from .._CTRnative import _CTRcalc_cpp
from .test_CTRdissolution import _crystal, _hkl
from .test_CTRsurface_overlayers import _cap, _capped


def test_fit_key_only_digests_large_inputs_and_tracks_live_views(monkeypatch):
    """A shared grid signature expires when the component sum finishes."""
    from .. import _CTRfit_cache as cache

    calls = []
    digest = cache._digest

    def _count(buffer):
        calls.append(buffer.nbytes)
        return digest(buffer)

    monkeypatch.setattr(cache, "_digest", _count)
    small = np.eye(3)
    key = cache._fingerprint(small)
    small[0, 1] = .1
    assert key != cache._fingerprint(small)
    assert calls == []
    grid = np.arange(300., dtype=float).reshape(100, 3)
    h, k, ell = grid.T
    with cache._native_material_grid(h, k, ell) as signature:
        assert cache._grid_fingerprint(h, k, ell) is signature
        assert calls == [h.nbytes] * 3
    assert signature == cache._fingerprint(h.copy(), k.copy(), ell.copy())
    assert signature != cache._fingerprint(h, k, ell.reshape(10, 10))
    assert signature != cache._fingerprint(h, k, ell.view(np.int64))
    grid[50, 2] += .001
    assert signature != cache._grid_fingerprint(h, k, ell)


@pytest.mark.parametrize("custom", [False, True])
def test_fit_stacks_legacy_surface_once_per_trial(monkeypatch, custom):
    """Reuse a stack across rods only for built-in component evaluators."""
    from ..CTRopt import CTROptimizer
    from ..CTRplotutil import CTR, CTRCollection

    crystal = _crystal(width=40, interface=True)
    crystal["surface"].basis[:] = crystal["surface"].basis_0[:] = [1., .3, .2, .1]
    crystal["surface"].addFitParameter("k_up", name="growth", limits=(0., 4.))
    ell = np.linspace(.21, 1.43, 11)
    rods = [CTR((h, 0), ell, np.ones(11), np.ones(11)) for h in (1, 2, 3)]
    fit = CTROptimizer(crystal, CTRCollection(rods), scale_policy={"F": "fixed"})
    fit.prepareFit()
    crystal = fit.model
    if custom:
        film = crystal["film"]
        monkeypatch.setattr(film, "F_uc", film.F_uc)
    trials = [1., 1.3]
    expected = [fit.flat_prediction([x]).copy() for x in trials]
    assert not np.allclose(*expected)
    calls = []
    stack = type(crystal).apply_stacking

    def _count(model, **kwargs):
        calls.append(model)
        return stack(model, **kwargs)

    monkeypatch.setattr(type(crystal), "apply_stacking", _count)
    with ctr_fitting(1):
        for x, reference in zip(trials, expected):
            calls.clear()
            np.testing.assert_allclose(fit.flat_prediction([x]), reference,
                                       rtol=2e-12, atol=1e-10)
            assert calls == [crystal] * (len(rods) if custom else 1)
        # Direct calls outside the optimizer's batch always see live edits.
        calls.clear()
        crystal.F(*_hkl())
        crystal.F(*_hkl())
        assert calls == [crystal, crystal]


@pytest.mark.parametrize("domains", [1, 2])
def test_fit_prepares_finite_material_once_per_domain_and_trial(monkeypatch, domains):
    from ..CTRfilm import FiniteFilmBoundary
    from ..CTRopt import CTROptimizer
    from ..CTRplotutil import CTR, CTRCollection
    from .._CTRsurface_states import _SurfaceStatePlan

    crystal = _crystal(width=40, interface=True)
    surface = crystal["surface"]
    surface.boundary = FiniteFilmBoundary()
    surface.basis[:] = surface.basis_0[:] = [1., 2., 1., -.5]
    surface.addFitParameter("k_up", name="growth", limits=(0., 4.))
    if domains == 2:
        placements = [np.column_stack((np.eye(3), [dx, 0., 0.])) for dx in (0., .17)]
        crystal.set_component_inc_domains(
            ["interface", "film", "surface"], placements, [.65, .35], names=["a", "b"])
    ell = np.linspace(.21, 1.43, 5)
    rods = [CTR(hk, ell, np.ones(5), np.ones(5)) for hk in [(1, 0), (.5, .5), (0, 1)]]
    fit = CTROptimizer(crystal, CTRCollection(rods), scale_policy={"F": "fixed"})
    fit.prepareFit()
    trials = [1., 1.3]
    references = [fit.flat_prediction([rate]).copy() for rate in trials]
    assert not np.allclose(*references)
    preparations = []
    original = _SurfaceStatePlan.averaged_crystal

    def _count(plan, *args, **kwargs):
        preparations.append(plan.source._inc_selection)
        return original(plan, *args, **kwargs)

    monkeypatch.setattr(_SurfaceStatePlan, "averaged_crystal", _count)
    with ctr_fitting(1):
        for rate, expected in zip(trials, references):
            preparations.clear()
            np.testing.assert_allclose(fit.flat_prediction([rate]), expected,
                                       rtol=2e-12, atol=1e-10)
            assert len(preparations) == len(set(preparations)) == domains


def test_survival_weights_match_expanded_complex_amplitudes(monkeypatch):
    from ..CTRfilm import FiniteFilmBoundary

    crystal = _crystal(width=40, interface=True)
    crystal["surface"].boundary = FiniteFilmBoundary()
    plan = crystal._surface_state_plan()
    heights = [4, -2, 1, 1, 3, -1]
    masses = [1e-15, .25, .14, .21, 0., .4 - 1e-15]
    grid = (.75, -.25, np.array([.17, .76, 1.31]))
    expected = plan.averaged_crystal(heights, masses).evaluate_kinematic(*grid)
    with patch.object(plan, "_growth_record", wraps=plan._growth_record) as growth:
        average = plan.averaged_crystal(heights, masses, combine_placements=True)
        assert [call.args[0] for call in growth.call_args_list] == list(range(4))
    result = average.evaluate_kinematic(*grid)
    for got, want in zip(result.components, expected.components, strict=True):
        assert got.name == want.name
        np.testing.assert_allclose(got.amplitude, want.amplitude,
                                   rtol=2e-12, atol=1e-10)


def test_fit_respects_structure_changes_inside_custom_rod_evaluator(monkeypatch):
    from ..CTRfilm import FiniteFilmBoundary
    from ..CTRopt import CTROptimizer
    from ..CTRplotutil import CTR, CTRCollection

    crystal = _crystal()
    crystal["surface"].boundary = FiniteFilmBoundary()
    crystal["surface"].basis[:] = [1., 1., .4, 0.]
    original = crystal.F2

    def _per_rod(h, k, ell):
        crystal["surface"].basis[1] = 1. + h[0]
        return original(h, k, ell)

    monkeypatch.setattr(crystal, "F2", _per_rod)
    ell = np.array([.21, .53, .76])
    rods = [CTR((h, 0), ell, np.ones(3), np.ones(3)) for h in (0., 1.)]
    fit = CTROptimizer(crystal, CTRCollection(rods), scale_policy={"F": "fixed"})
    fit.prepareFit()
    expected = fit.flat_prediction().copy()
    with ctr_fitting(1):
        np.testing.assert_allclose(fit.flat_prediction(), expected,
                                   rtol=2e-12, atol=1e-10)


def test_reuses_only_unchanged_components_across_rods(monkeypatch):
    crystal = _crystal(width=40, interface=True)
    rods = [_hkl(), (.5, -.5, np.linspace(.31, 1.37, 6))]
    before = [crystal.evaluate_kinematic(*rod) for rod in rods]
    trial = (1., .3, .2, .1)
    crystal["surface"].basis[:] = trial
    expected = [crystal.evaluate_kinematic(*rod) for rod in rods]
    assert not np.allclose(before[0].total, expected[0].total)
    crystal["surface"].basis[:] = 0.
    seen = []
    original = CTRfilm._layer_sum
    interface_sum = CTRfilm.EpitaxyInterface._sum_interface

    def _count(owner, *args):
        seen.append(owner.name)
        return original(owner, *args)

    def _count_interface(owner, *args):
        seen.append(owner.name)
        return interface_sum(owner, *args)

    monkeypatch.setattr(CTRfilm, "_layer_sum", _count)
    monkeypatch.setattr(CTRfilm.EpitaxyInterface, "_sum_interface", _count_interface)
    with ctr_fitting():
        for rod in rods:
            crystal.evaluate_kinematic(*rod)
        assert seen.count("film") == len(rods)
        assert seen.count("interface") == len(rods)
        seen.clear()
        crystal["surface"].basis[:] = trial
        for rod, reference in zip(rods, expected):
            result = crystal.evaluate_kinematic(*rod)
            np.testing.assert_array_equal(result.total, reference.total)
            for a, b in zip(result.components, reference.components):
                np.testing.assert_array_equal(a.amplitude, b.amplitude)
        assert seen == ["surface"] * len(rods)
        seen.clear()
        for rod in rods:
            crystal.F2(*rod)
        assert not seen


@pytest.mark.skipif(_CTRcalc_cpp is None, reason="counts native component sums")
def test_fit_batches_cells_on_component_cache_misses(monkeypatch):
    """Changing the surface alone leaves the cached film and interface intact."""
    from .. import CTRuc

    monkeypatch.setattr(CTRuc, "CTR_ACCEL_BACKEND", "cpp")
    crystal = _crystal(width=40, interface=True)
    surface = crystal["surface"]
    surface.basis[:] = [1., .3, .2, .1]
    coords = _hkl()
    expected = crystal.F(*coords)
    batch = _CTRcalc_cpp.finite_cell_sum
    with ctr_fitting(1), patch.object(_CTRcalc_cpp, "finite_cell_sum",
                                      wraps=batch) as calls:
        np.testing.assert_array_equal(crystal.F(*coords), expected)
        assert calls.call_count == 3
        np.testing.assert_array_equal(crystal.F(*coords), expected)
        assert calls.call_count == 3
        surface.basis[1] += .1
        changed = crystal.F(*coords)
        assert calls.call_count == 4
    assert not np.allclose(changed, expected)
    np.testing.assert_array_equal(changed, crystal.F(*coords))


@pytest.mark.skipif(_CTRcalc_cpp is None, reason="counts native atom sums")
def test_fit_keeps_unchanged_cell_when_only_one_layer_moves(monkeypatch):
    """The second partial update should reuse the other layer on both rods."""
    from .. import CTRuc

    monkeypatch.setattr(CTRuc, "CTR_ACCEL_BACKEND", "cpp")
    film = _crystal(width=40)["film"]
    cell = film.layer_ucs[0]
    h, k, ell = _hkl()
    rods = [(h, k, ell), (h + 1., k, ell)]
    with ctr_fitting(1):
        for rod in rods:
            film.F_uc(*rod)
        cell.basis[0, 3] += .01
        for rod in rods:
            film.F_uc(*rod)
        cell.basis[0, 3] += .01
        with patch.object(_CTRcalc_cpp, "unitcell_F_uc",
                          wraps=_CTRcalc_cpp.unitcell_F_uc) as calls:
            actual = [film.F_uc(*rod) for rod in rods]
            assert calls.call_count == len(rods)
    for result, rod in zip(actual, rods):
        np.testing.assert_array_equal(result, film.F_uc(*rod))


@pytest.mark.skipif(_CTRcalc_cpp is None, reason="counts native atom sums")
def test_fit_reweights_translated_motifs_without_new_atom_sums(monkeypatch):
    from .. import CTRuc
    from ..CTRfilm import FiniteFilmBoundary

    monkeypatch.setattr(CTRuc, "CTR_ACCEL_BACKEND", "cpp")
    crystal = _crystal(width=40, interface=True)
    crystal["surface"].boundary = FiniteFilmBoundary()
    crystal["surface"].basis[:] = [1., 2., 1., -.5]
    reference = crystal.F(*_hkl())
    crystal["surface"].basis[1] -= .001
    with ctr_fitting(1):
        crystal.F(*_hkl())
        crystal["surface"].basis[1] += .001
        with patch.object(_CTRcalc_cpp, "unitcell_F_uc",
                          side_effect=AssertionError("unexpected motif sum")), \
             patch.object(_CTRcalc_cpp, "unitcell_F_bulk",
                          side_effect=AssertionError("unexpected bulk sum")):
            np.testing.assert_allclose(crystal.F(*_hkl()), reference,
                                       rtol=2e-12, atol=1e-10)


@pytest.mark.parametrize("field", ["basis", "grid", "factors", "placement",
                                   "reference", "attenuation", "crystallinity"])
def test_cell_cache_tracks_live_inputs_and_protects_return_values(field):
    cell = _crystal().uc_bulk
    h, k, ell = _hkl()
    with ctr_fitting():
        last = cell.F_bulk(h, k, ell, .01)
        first = last.copy()
        last[:] = np.nan
        np.testing.assert_array_equal(cell.F_bulk(h, k, ell, .01), first)
        atten = .01
        if field == "basis":
            cell.basis[0, 1] += .23
        elif field == "grid":
            ell[:] += .017
        elif field == "factors":
            cell.f[0, 11] += 1.3
        elif field == "placement":
            cell.coherentDomainMatrix[0][0, 3] += .05
        elif field == "reference":
            cell.refHKLTransform[2, 2] *= 1.01
        elif field == "attenuation":
            atten = .02
        else:
            cell.crystallinity = .83
        second = cell.F_bulk(h, k, ell, atten)
    np.testing.assert_array_equal(second, cell.F_bulk(h, k, ell, atten))
    assert not np.allclose(first, second)


def test_water_cache_tracks_density_and_terrace_placements(monkeypatch):
    water = _cap("water")
    water.setEnergy(10000)
    coords = (0., 0., np.array([.23, .51]))
    with ctr_fitting():
        first = water.F_uc(*coords)
        with monkeypatch.context() as guard:
            guard.setattr(water, "_water_amplitude", lambda *args: pytest.fail("miss"))
            np.testing.assert_array_equal(water.F_uc(*coords), first)
        water.pw *= .9
        water._placements = (np.array([0., 3.]), np.array([.2, .8]))
        second = water.F_uc(*coords)
        water._placements[1][:] = [.4, .6]
        third = water.F_uc(*coords)
    np.testing.assert_array_equal(third, water.F_uc(*coords))
    assert not np.allclose(first, second)
    assert not np.allclose(second, third)


def test_cache_follows_mean_height_of_unchanged_water_cap():
    crystal = _capped(SkellamSurface, RecenteredSkellamProfile(offset=-1.2), "water")
    coords = (0., 0., np.array([.2, .47]))
    with ctr_fitting():
        before = crystal.evaluate_kinematic(*coords)
        crystal["surface"].basis[-1] -= .7
        after = crystal.evaluate_kinematic(*coords)
    ref = crystal.evaluate_kinematic(*coords)
    water = after.components[-1].amplitude
    assert not np.allclose(before.components[-1].amplitude, water)
    np.testing.assert_allclose(water, ref.components[-1].amplitude)
    np.testing.assert_allclose(after.total, ref.total)


def test_instance_callback_in_a_film_stays_live(monkeypatch):
    film = _crystal()["film"]
    cell = film.layer_ucs[0]
    original = cell.F_uc
    weight = 1.
    monkeypatch.setattr(cell, "F_uc", lambda *coords: weight * original(*coords))
    with ctr_fitting():
        first = film.F_uc(*_hkl())
        weight = .6
        second = film.F_uc(*_hkl())
    np.testing.assert_array_equal(second, film.F_uc(*_hkl()))
    assert not np.allclose(first, second)


def test_combined_context_selects_matching_kinematic_grids(monkeypatch):
    """Equal lengths still require exact grids, even after a mismatched table."""
    monkeypatch.setattr(CTRuc, "CTR_ACCEL_BACKEND", "cpp")
    cell = _crystal().uc_bulk
    h, k, ell = _hkl()
    expected = cell.F_uc(h, k, ell)
    tables = [cell.prepare_form_factors(h, k, ell + offset) for offset in (.3, 0.)]
    with ctr_fitting(1, form_factors=tables):
        before = CTRuc.form_factor_cache_stats()
        for _ in range(2):
            np.testing.assert_array_equal(cell.F_uc(h, k, ell), expected)
        assert CTRuc.form_factor_cache_stats() == before
        stats = ctr_fitting_info()["kinematic"]
        assert stats["hits"] == stats["misses"] == 1
        assert stats["resident_bytes"] == expected.nbytes


def test_nested_context_budget_and_exception_restore():
    from .._CTRfit_cache import _fit_cache

    cell = _crystal().uc_bulk
    size = _hkl()[0].size * np.dtype(complex).itemsize
    with ctr_threads(3), ctr_fitting(max_cache_bytes=size):
        parent = _fit_cache.get()
        assert get_ctr_threads() == 3
        cell.F_uc(*_hkl())
        cell.F_uc(*_hkl()[:2], _hkl()[2] + .01)
        assert parent.size == size and len(parent.entries) == 1
        with pytest.raises(RuntimeError):
            with ctr_fitting(1, max_cache_bytes=None):
                assert get_ctr_threads() == 1 and _fit_cache.get() is not parent
                raise RuntimeError
        assert get_ctr_threads() == 3 and _fit_cache.get() is parent
        with ctr_fitting(max_cache_bytes=0):
            assert _fit_cache.get() is None
    assert _fit_cache.get() is None
