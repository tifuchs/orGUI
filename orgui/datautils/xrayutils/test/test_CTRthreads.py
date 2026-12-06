"""Configuration precedence and native entry points for CTR thread limits."""

from concurrent.futures import ThreadPoolExecutor
from contextvars import Context

import numpy as np
import pytest

from .. import CTRoptics, _CTRthreads, ctr_threads, get_ctr_threads
from .. import set_default_ctr_threads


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
