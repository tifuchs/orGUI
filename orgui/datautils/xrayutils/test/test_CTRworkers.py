"""Configuration precedence and native entry points for CTR worker limits."""

from concurrent.futures import ThreadPoolExecutor
from contextvars import Context

import numpy as np
import pytest

from .. import CTRoptics, _CTRworkers, ctr_workers, get_ctr_workers
from .. import set_default_ctr_workers


@pytest.fixture(autouse=True)
def _isolated_defaults(monkeypatch):
    monkeypatch.setattr(_CTRworkers, "_default_workers", None)
    monkeypatch.delenv("ORGUI_CTR_WORKERS", raising=False)


def test_precedence_and_reset(monkeypatch):
    assert get_ctr_workers() == 0
    monkeypatch.setenv("ORGUI_CTR_WORKERS", "6")
    assert get_ctr_workers() == 6
    set_default_ctr_workers(3)
    assert get_ctr_workers() == 3
    assert CTRoptics.optical_solver_workers is ctr_workers
    with ctr_workers(0):
        set_default_ctr_workers(2)
        assert get_ctr_workers() == 0
        with pytest.raises(RuntimeError), CTRoptics.optical_solver_workers(1):
            assert get_ctr_workers() == 1
            raise RuntimeError
        assert get_ctr_workers() == 0
    assert get_ctr_workers() == 2
    set_default_ctr_workers(None)
    assert get_ctr_workers() == 6


def test_process_default_visible_across_contexts():
    set_default_ctr_workers(5)
    with ctr_workers(2), ThreadPoolExecutor(max_workers=1) as pool:
        # Start an independent context, regardless of thread inheritance mode.
        assert pool.submit(Context().run, get_ctr_workers).result() == 5
        pool.submit(set_default_ctr_workers, 4).result()
        assert get_ctr_workers() == 2
    assert get_ctr_workers() == 4


@pytest.mark.parametrize("bad", [-1, 1 << 64, 0.5])
def test_invalid_setting_preserves_previous_limit(bad):
    set_default_ctr_workers(3)
    with pytest.raises((TypeError, ValueError)):
        set_default_ctr_workers(bad)
    with pytest.raises((TypeError, ValueError)), ctr_workers(bad):
        pytest.fail("Invalid worker limit accepted")
    assert get_ctr_workers() == 3


@pytest.mark.parametrize(
    "name", ["solve_layered_reflection", "solve_layered_electric_field"]
)
def test_direct_native_calls_resolve_context(monkeypatch, name):
    solve = getattr(CTRoptics._CTRcalc_cpp, name)
    args = (np.array([1.0, 0.99999], dtype=complex), np.array([0.0]),
            5.0, np.array([0.01, 0.03]), "s")
    monkeypatch.setenv("ORGUI_CTR_WORKERS", "invalid")
    with pytest.raises(ValueError, match="ORGUI_CTR_WORKERS"):
        solve(*args)
    # Explicit native overrides bypass policy lookup, including explicit auto.
    solve(*args, workers=0)
    limits = []

    def record():
        limits.append(get_ctr_workers())
        return limits[-1]

    monkeypatch.setattr(_CTRworkers, "get_ctr_workers", record)
    set_default_ctr_workers(1)
    solve(*args)
    with ctr_workers(2):
        solve(*args)
        solve(*args, workers=1)
    assert limits == [1, 2]
