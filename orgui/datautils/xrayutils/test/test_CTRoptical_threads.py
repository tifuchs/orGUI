"""Serial/parallel parity and worker selection for both layered optics solvers."""

from concurrent.futures import ThreadPoolExecutor
from dataclasses import fields

import numpy as np
import pytest

from .. import CTRoptics as optics


@pytest.mark.parametrize("polarization", ["s", "p"])
def test_threaded_solvers_match_serial(polarization):
    # An absorbing incident medium, nonuniform slabs, and unsorted incidence
    # make misplaced columns, sign errors, or shared scratch visible.
    rng = np.random.default_rng(906)
    media = 137
    z = np.cumsum(rng.uniform(0.2, 1.3, media))
    profile = np.column_stack(
        (z, rng.uniform(2e-6, 9e-6, media), rng.uniform(3e-8, 3e-7, media))
    )
    angles = rng.uniform(0.001, 0.025, (13, 11))

    def calculate(workers):
        with optics.optical_solver_workers(workers):
            field = optics.solve_electric_field(profile, 12000.0, angles, polarization)
            reflection = optics._specular_reflection(
                profile, 12000.0, angles, polarization
            )
        return field, reflection

    serial, expected = calculate(1)
    np.testing.assert_array_equal(expected, serial.r_S)
    with ThreadPoolExecutor(max_workers=3) as callers:
        for field, reflection in callers.map(calculate, [0, 2, 3]):
            for item in fields(serial):
                np.testing.assert_array_equal(
                    getattr(field, item.name), getattr(serial, item.name)
                )
            np.testing.assert_array_equal(reflection, expected)


def test_worker_limit_is_nested_and_restored(monkeypatch):
    monkeypatch.delenv("ORGUI_CTR_WORKERS", raising=False)
    calls = []
    solve = optics._CTRcalc_cpp.solve_layered_reflection

    def record(*args):
        calls.append(args[-1])
        return solve(*args)

    monkeypatch.setattr(optics._CTRcalc_cpp, "solve_layered_reflection", record)
    args = ([[-1, 1e-5, 1e-7], [1, 0, 0]], 10000.0, 0.01, "s")
    with optics.optical_solver_workers(1):
        with pytest.raises(RuntimeError), optics.optical_solver_workers(8):
            optics._specular_reflection(*args)
            raise RuntimeError
        optics._specular_reflection(*args)
    optics._specular_reflection(*args)
    assert calls == [8, 1, 0]
    with pytest.raises(ValueError), optics.optical_solver_workers(-1):
        pytest.fail("Invalid worker count accepted")
