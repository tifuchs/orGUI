"""Configuration precedence and native entry points for CTR thread limits."""

from concurrent.futures import ThreadPoolExecutor
from contextvars import Context, copy_context
import multiprocessing
from threading import Barrier
import weakref

import numpy as np
import pytest

from .. import CTRoptics, _CTRthreads, ctr_threads, get_ctr_threads
from .. import set_default_ctr_threads
from .. import unitcells


@pytest.fixture(autouse=True)
def _isolated_defaults(monkeypatch):
    monkeypatch.setattr(_CTRthreads, "_default_threads", None)
    monkeypatch.delenv("ORGUI_CTR_THREADS", raising=False)


def test_precedence_and_reset(monkeypatch):
    assert get_ctr_threads() == 1
    monkeypatch.setenv("ORGUI_CTR_THREADS", "6")
    assert get_ctr_threads() == 6
    set_default_ctr_threads(3)
    assert get_ctr_threads() == 3
    with ctr_threads(0):
        set_default_ctr_threads(2)
        assert get_ctr_threads() == 0
        with pytest.raises(RuntimeError), ctr_threads(1):
            assert get_ctr_threads() == 1
            raise RuntimeError
        assert get_ctr_threads() == 0
    assert get_ctr_threads() == 2
    set_default_ctr_threads(None)
    assert get_ctr_threads() == 6


def test_process_default_visible_across_contexts():
    set_default_ctr_threads(5)
    with ctr_threads(2), ThreadPoolExecutor(max_workers=1) as pool:
        # Start an independent context, regardless of thread inheritance mode.
        assert pool.submit(Context().run, get_ctr_threads).result() == 5
        pool.submit(set_default_ctr_threads, 4).result()
        assert get_ctr_threads() == 2
    assert get_ctr_threads() == 4


@pytest.mark.parametrize("bad", [-1, 1 << 64, 0.5])
def test_invalid_setting_preserves_previous_limit(bad):
    set_default_ctr_threads(3)
    with pytest.raises((TypeError, ValueError)):
        set_default_ctr_threads(bad)
    with pytest.raises((TypeError, ValueError)), ctr_threads(bad):
        pytest.fail("Invalid thread limit accepted")
    assert get_ctr_threads() == 3


@pytest.mark.parametrize(
    "name", ["solve_layered_reflection", "solve_layered_electric_field"]
)
def test_direct_native_calls_resolve_context(monkeypatch, name):
    solve = getattr(CTRoptics._CTRcalc_cpp, name)
    args = (np.array([1.0, 0.99999], dtype=complex), np.array([0.0]),
            5.0, np.array([0.01, 0.03]), "s")
    monkeypatch.setenv("ORGUI_CTR_THREADS", "invalid")
    with pytest.raises(ValueError, match="ORGUI_CTR_THREADS"):
        solve(*args)
    # Explicit native overrides bypass policy lookup, including explicit auto.
    solve(*args, threads=0)
    limits = []

    def record():
        limits.append(get_ctr_threads())
        return limits[-1]

    monkeypatch.setattr(_CTRthreads, "get_ctr_threads", record)
    monkeypatch.delenv("ORGUI_CTR_THREADS")
    solve(*args)
    with ctr_threads(2):
        solve(*args)
        solve(*args, threads=1)
    assert limits == [1, 2]


def test_shared_team_is_lazy_grows_and_expires_on_exception():
    native = CTRoptics._CTRcalc_cpp
    n = np.array([1.0, 0.99999], dtype=complex)
    edges = np.array([0.0])
    angles = np.linspace(.001, .02, 32)
    args = (n, edges, 5., angles, "s")
    with ctr_threads(1):
        expected = native.solve_layered_reflection(*args)
    with pytest.raises(RuntimeError, match="end fit"), ctr_threads(4, force=True):
        ref = weakref.ref(_CTRthreads._thread_settings()[2])
        assert ref().helper_count == 0
        with ctr_threads(2, force=True):
            assert _CTRthreads._thread_settings()[2] is ref()
            native.solve_layered_electric_field(*args)
            two, _ = native._kinematic_point_schedule(32, 1, 1)
            assert ref().helper_count == two - 1
        for _ in range(4):
            result = native.solve_layered_reflection(*args)
            np.testing.assert_array_equal(result, expected)
        four, _ = native._kinematic_point_schedule(32, 1, 1)
        assert ref().helper_count == four - 1
        raise RuntimeError("end fit")
    assert ref() is None


def test_copied_fit_contexts_have_independent_worker_teams():
    barrier = Barrier(2)
    native = CTRoptics._CTRcalc_cpp
    args = (np.array([1., .99999], complex), np.array([0.]), 4.,
            np.linspace(.001, .03, 32), "s")
    with ctr_threads(1):
        expected = native.solve_layered_reflection(*args)

    def calculate():
        team = _CTRthreads._thread_settings()[2]
        barrier.wait(timeout=10)
        for _ in range(8):
            result = native.solve_layered_reflection(*args)
            np.testing.assert_array_equal(result, expected)
        return team

    with ctr_threads(4, force=True), ThreadPoolExecutor(max_workers=2) as pool:
        tasks = [pool.submit(copy_context().run, calculate) for _ in range(2)]
        assert tasks[0].result(timeout=10) is not tasks[1].result(timeout=10)


@pytest.mark.skipif(
    "fork" not in multiprocessing.get_all_start_methods(), reason="POSIX fork"
)
def test_forked_child_replaces_inherited_team():
    native = CTRoptics._CTRcalc_cpp
    args = (np.array([1., .99999], complex), np.array([0.]), 4.,
            np.linspace(.001, .03, 32), "s")
    with ctr_threads(2, force=True):
        expected = native.solve_layered_reflection(*args)
        parent = _CTRthreads._thread_settings()[2]

        def check_child():
            assert not parent.in_current_process
            value = native.solve_layered_reflection(*args)
            assert _CTRthreads._thread_settings()[2].in_current_process
            np.testing.assert_array_equal(value, expected)

        child = multiprocessing.get_context("fork").Process(target=check_child)
        child.start()
        try:
            child.join(10)
            assert child.exitcode == 0
        finally:
            if child.is_alive():
                child.terminate()
                child.join()


@pytest.mark.parametrize("depths,angles", [(1, 97), (13, 7), (5, 0), (0, 3)])
def test_sampled_field_preserves_depth_indices_and_uneven_angle_ranges(depths, angles):
    native = CTRoptics._CTRcalc_cpp
    kz = np.arange(2 * angles).reshape(2, angles).astype(complex) / 13
    z = np.linspace(-2., 2., depths)
    args = (kz, np.ones_like(kz), .3 * np.ones_like(kz),
            np.array([0., 0.]), np.array([0.]), z, "p")
    with ctr_threads(1):
        expected, indices = native.sample_layered_electric_field(*args)
    with ctr_threads(4, force=True):
        field, media = native.sample_layered_electric_field(*args)
    np.testing.assert_array_equal(media, (z < 0).astype(int))
    np.testing.assert_array_equal(media, indices)
    np.testing.assert_array_equal(field, expected)


def test_structural_profile_and_density_match_across_worker_counts(monkeypatch):
    cell = unitcells.crystal("TiO2(100)").uc_bulk
    cell.setEnergy(10000.)
    matrices = [np.eye(3, 4) for _ in range(4)]
    for i, matrix in enumerate(matrices):
        matrix[2, 2] += .03 * i
        matrix[2, 3] = .2 * i
    cell.coherentDomainMatrix = matrices
    cell.coherentDomainOccupancy = [.1, .2, .3, .4]
    z = np.linspace(-1., 12., 2049)
    with monkeypatch.context() as patch:
        patch.setattr(CTRoptics, "HAS_CPP_ACCEL", False)
        reference = CTRoptics._optical_profile(cell, thickness=True)
    with ctr_threads(1):
        serial = CTRoptics._optical_profile(cell, thickness=True)
        density = cell.zDensity_G(z, .2, .3)
    with ctr_threads(4, force=True):
        profile = CTRoptics._optical_profile(cell, thickness=True)
        np.testing.assert_array_equal(profile, serial)
        np.testing.assert_allclose(profile, reference, rtol=2e-14, atol=1e-16)
        np.testing.assert_array_equal(cell.zDensity_G(z, .2, .3), density)
