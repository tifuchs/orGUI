"""Cache owners and their arrays must become collectible at the right boundary."""

from contextlib import nullcontext
import gc
from weakref import ref

import numpy as np
import pytest

from .. import CTRuc, ctr_fitting, ctr_fitting_info, estimate_ctr_cache_bytes
from .._CTRfit_cache import _dwba_factors, _fit_cache
from ..CTRopt import CTROptimizer
from ..CTRplotutil import CTRCollection
from ..CTRresolution import GaussianResolution
from .test_CTRopt_dwba import _crystal, _ctr
from .test_CTRopt_dwba_angles import _optimizer as _dwba_optimizer
from .test_CTRoptical_fit_performance import _orientation_domains


def test_cache_sizing_counts_evaluated_points_and_component_arrays():
    """Budget for two sets of complex amplitudes and layered factor tables."""
    mib = 1024**2
    small = estimate_ctr_cache_bytes(4096, 14, rods=2)
    assert small == dict(max_cache_bytes=mib, dwba_cache_bytes=8 * mib)
    many = estimate_ctr_cache_bytes(4096, 64, rods=2)
    assert many["max_cache_bytes"] == small["max_cache_bytes"]
    assert many["dwba_cache_bytes"] == 33 * mib
    wide = estimate_ctr_cache_bytes(4096, 14, amplitudes=16)
    assert wide["max_cache_bytes"] == 2 * mib
    for args in ((0, 1, 1, 1), (2, 0, 1, 1), (2, 1, 3, 1), (2, 1, 1, -1)):
        with pytest.raises(ValueError):
            estimate_ctr_cache_bytes(*args[:2], rods=args[2], amplitudes=args[3])


def test_automatic_dwba_budget_and_fallback(monkeypatch):
    """The default enables native tables without requiring C++ for Python fits."""
    from .. import _CTRnative

    with ctr_fitting():
        info = ctr_fitting_info()
        assert info["dwba"]["budget_bytes"] == 32 * 1024**2
        assert info["dwba"]["resident_bytes"] == 0
        assert info["kinematic"]["budget_bytes"] == 256 * 1024**2
    with ctr_fitting(dwba_cache_bytes=0):
        assert ctr_fitting_info()["dwba"] is None
    monkeypatch.setattr(_CTRnative, "_CTRcalc_cpp", None)
    with ctr_fitting():
        assert ctr_fitting_info()["dwba"] is None
        assert ctr_fitting_info()["kinematic"] is not None
    with pytest.raises(RuntimeError, match="native CTR extension"):
        with ctr_fitting(dwba_cache_bytes=1):
            pass


def test_cache_flags_separate_new_grids_and_insufficient_budgets():
    """Warm lookups clear the interval flags without resetting totals."""
    crystal = _crystal()
    ell = np.linspace(.11, .33, 141)

    def _both(grid):
        return (crystal.F(0, 0, grid), crystal.dwba.evaluate(0, 0, grid).F_h)

    with ctr_fitting(**estimate_ctr_cache_bytes(len(ell), 2)):
        expected = _both(ell)
        cold = ctr_fitting_info()
        _both(ell)
        warm = ctr_fitting_info(since=cold)
        _both(ell + .001)
        changed = ctr_fitting_info(since=warm)
        for key in ("kinematic", "dwba"):
            assert cold[key]["cache_miss"]
            assert warm[key]["misses"] == cold[key]["misses"] > 0
            assert warm[key]["hits"] > cold[key]["hits"]
            assert not warm[key]["cache_miss"]
            assert changed[key]["cache_miss"]
            assert not changed[key]["capacity_limited"]
    with ctr_fitting(max_cache_bytes=1, dwba_cache_bytes=1):
        _both(ell)
        before = ctr_fitting_info()
        np.testing.assert_array_equal(_both(ell), expected)
        repeated = ctr_fitting_info(since=before)
        for key in ("kinematic", "dwba"):
            assert repeated[key]["cache_miss"] and repeated[key]["capacity_limited"]
            assert repeated[key]["oversized"] > before[key]["oversized"]


def test_field_capacity_is_scoped_and_reports_repeat_misses():
    """Fields use an entry limit even when native form-factor tables are off."""
    state = _crystal().dwba
    state.set_field_cache_capacity(3)
    angles = np.linspace(.03, .08, 8)

    def _prediction():
        prepared = state.prepare_from_glancing(0, 0, angles, angles, cache=False)
        return state.evaluate_prepared(prepared).F_effective

    assert ctr_fitting_info()["dwba_fields"] is None
    with ctr_fitting(dwba_field_cache_capacity=np.int64(8), dwba_cache_bytes=0):
        assert state.cache_info()["field_capacity"] == 8
        expected = _prediction()
        first = ctr_fitting_info()
        assert first["dwba"] is None
        assert first["dwba_fields"]["entries"] == 8
        assert first["dwba_fields"]["misses"] == 8
        np.testing.assert_array_equal(_prediction(), expected)
        repeat = ctr_fitting_info(since=first)["dwba_fields"]
        assert repeat["hits"] > first["dwba_fields"]["hits"]
        assert not repeat["cache_miss"] and not repeat["capacity_limited"]
        with pytest.raises(RuntimeError, match="abort"):
            with ctr_fitting(dwba_field_cache_capacity=2):
                np.testing.assert_array_equal(_prediction(), expected)
                small = ctr_fitting_info()
                np.testing.assert_array_equal(_prediction(), expected)
                stats = ctr_fitting_info(since=small)["dwba_fields"]
                assert stats["capacity"] == stats["entries"] == 2
                assert stats["cache_miss"] and stats["capacity_limited"]
                raise RuntimeError("abort")
        assert state.cache_info()["field_capacity"] == 8
        assert ctr_fitting_info()["dwba_fields"]["evictions"] == 0
        np.testing.assert_array_equal(_prediction(), expected)
    assert state.cache_info()["field_size"] == state.cache_info()["field_capacity"] == 3
    assert ctr_fitting_info()["dwba_fields"] is None


def test_field_capacity_on_optimizer_copy_restores_after_aborted_outer_fit():
    """First use inside a nested fit must still restore the persistent limit."""
    opt = _dwba_optimizer()
    opt.xtal.dwba.set_field_cache_capacity(1)
    with pytest.raises(RuntimeError, match="abort"):
        with ctr_fitting(dwba_field_cache_capacity=32_768):
            with ctr_fitting():
                opt.prepareFit()
                fields = ctr_fitting_info()["dwba_fields"]
                assert fields["capacity"] == 32_768
                assert fields["entries"] > 1
            assert opt.xtal.dwba.cache_info()["field_size"] > 1
            raise RuntimeError("abort")
    assert opt.xtal.dwba.cache_info()["field_capacity"] == 1
    assert opt.xtal.dwba.cache_info()["field_size"] == 1
    with ctr_fitting():
        assert opt.xtal.dwba.cache_info()["field_capacity"] == 1
        handle = ref(opt.xtal.dwba)
        opt.flat_prediction()
        del opt
        gc.collect()
        assert handle() is None


@pytest.mark.parametrize("value", [0, -1, True, np.bool_(False), 2.5, "12"])
def test_invalid_fit_field_capacity(value):
    """Use the same positive integer contract as the persistent setter."""
    with pytest.raises(ValueError, match="positive integer"):
        with ctr_fitting(dwba_field_cache_capacity=value):
            pytest.fail("accepted invalid field capacity")


def test_fit_exit_releases_native_tables_and_cached_amplitudes():
    """Keep the crystal alive while normal and aborted fits release their caches."""
    crystal = _crystal()
    ell = np.linspace(.11, .33, 141)
    for abort in (False, True, False):
        table = crystal.uc_bulk.prepare_form_factors(0, 0, ell)
        handles = [ref(table)]
        expected = (
            pytest.raises(RuntimeError, match="abort") if abort else nullcontext()
        )
        with expected, ctr_fitting(form_factors=(table,), dwba_cache_bytes=1024**2):
            del table  # Only the active context should pin the prepared table.
            crystal.F(0, 0, ell)
            crystal.dwba.evaluate(0, 0, ell)
            info = ctr_fitting_info()
            assert info["dwba"]["resident_bytes"] > 0
            assert info["kinematic"]["resident_bytes"] > 0
            handles.extend((ref(_fit_cache.get()), ref(_dwba_factors.get())))
            handles.extend(ref(a) for a in _fit_cache.get().entries.values())
            assert all(handle() is not None for handle in handles)
            if abort:
                raise RuntimeError("abort")
        gc.collect()
        assert all(handle() is None for handle in handles)


def test_grid_churn_releases_evicted_arrays_within_a_fit():
    """Size both caches for one rod, then cycle through distinct equal-size grids."""
    crystal = _crystal()
    ell = np.linspace(.11, .33, 141)
    with ctr_fitting(dwba_cache_bytes=1024**2):
        crystal.dwba.evaluate(0, 0, ell)
        dwba_bytes = ctr_fitting_info()["dwba"]["resident_bytes"]
    amplitude_bytes = ell.size * np.dtype(np.complex128).itemsize
    with ctr_fitting(max_cache_bytes=amplitude_bytes, dwba_cache_bytes=dwba_bytes):
        evicted = []
        for i in range(8):
            grid = ell + i * .001
            crystal.F(0, 0, grid)
            crystal.dwba.evaluate(0, 0, grid)
            info = ctr_fitting_info()
            for cache in (info["kinematic"], info["dwba"]):
                assert 0 < cache["resident_bytes"] <= cache["budget_bytes"]
                assert cache["entries"] == 1
                assert cache["evictions"] == i
                assert cache["capacity_limited"] == (i > 0)
            evicted.append(ref(next(iter(_fit_cache.get().entries.values()))))
        gc.collect()
        assert all(handle() is None for handle in evicted[:-1])
        assert evicted[-1]() is not None


def test_process_cache_evicts_empty_grids_and_releases_all_species(monkeypatch):
    """Keep only two C/O grids as successive scans change momentum transfer."""
    monkeypatch.setattr(CTRuc, "CTR_ACCEL_BACKEND", "cpp")
    crystal = _crystal()
    ell = np.linspace(.11, .33, 141)
    grid_bytes = CTRuc.form_factor_cache_expected_bytes(ell.size, 2)
    original = CTRuc.form_factor_cache_stats()["budget_bytes"]
    try:
        CTRuc.clear_form_factor_cache()
        CTRuc.set_form_factor_cache_budget(2 * grid_bytes)
        start = CTRuc.form_factor_cache_stats()["evictions"]
        for i in range(12):
            crystal.F(0, 0, ell + i * .001)
            info = CTRuc.form_factor_cache_stats()
            grids = min(i + 1, 2)
            assert info["q_grids"] == grids
            assert info["species_entries"] == 2 * grids
            assert info["resident_bytes"] == grid_bytes * grids
            assert info["evictions"] - start == 2 * (i + 1 - grids)
        CTRuc.clear_form_factor_cache()
        info = CTRuc.form_factor_cache_stats()
        assert info["resident_bytes"] == info["q_grids"] == info["species_entries"] == 0
    finally:
        CTRuc.clear_form_factor_cache()
        CTRuc.set_form_factor_cache_budget(original)


def _xrr_optimizer():
    crystal = _orientation_domains(1)
    growth = crystal.dwba.profile.augment_film("film", density_gain=.05)
    growth.addFitParameter("density_gain", limits=(0., .3))
    rods = CTRCollection([_ctr(crystal, records=False)])
    return CTROptimizer(crystal, rods, calculation="xrr")


@pytest.mark.parametrize("factory", [_dwba_optimizer, _xrr_optimizer])
def test_discarded_optimizers_release_grids_weights_and_amplitudes(factory):
    """Long-lived fit contexts must not retain old optimizer or model buffers."""
    handles = []
    with ctr_fitting(dwba_cache_bytes=1024**2):
        for _ in range(3):
            opt = factory()
            opt.set_resolution(GaussianResolution(.1), calculation="convolve")
            opt.prepareFit()
            before = opt.cache_info()
            assert before["resolution_weights"] > 0
            assert before["dwba_angle_grids"] + before["xrr_angle_grids"] == 1
            for x in (.12, .17, .24):
                opt.flat_prediction([x])
                assert opt.cache_info() == before
            handles.extend((ref(opt), ref(opt.model)))
            handles.extend(ref(plan[2].data) for plan in opt._measured_kernels.values())
            handles.extend(ref(a) for a in opt._dwba_angle_cache.values())
            handles.extend(ref(a) for a in opt._optical_grids)
            if opt._optical_model is not None:
                assert before["xrr_amplitude_bytes"] > 0
                handles.extend(ref(a) for a in opt._optical_model._amplitudes.values())
            del opt
        gc.collect()
        assert all(handle() is None for handle in handles)
