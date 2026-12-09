"""Serial/parallel parity and thread selection for both layered optics solvers."""

from concurrent.futures import ThreadPoolExecutor
from dataclasses import fields

import numpy as np
import pytest

from .. import CTRoptics as optics
from .. import ctr_threads, slab_skipping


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

    def calculate(threads, force=False):
        with ctr_threads(threads, force=force):
            field = optics.solve_electric_field(profile, 12000.0, angles, polarization)
            reflection = optics._specular_reflection(
                profile, 12000.0, angles, polarization
            )
        return field, reflection

    serial, expected = calculate(1)
    np.testing.assert_array_equal(expected, serial.r_S)
    forced_field, forced_reflection = calculate(8, force=True)
    np.testing.assert_array_equal(forced_reflection, expected)
    for item in fields(serial):
        np.testing.assert_array_equal(getattr(forced_field, item.name), getattr(serial, item.name))
    with ThreadPoolExecutor(max_workers=3) as callers:
        for field, reflection in callers.map(calculate, [0, 2, 3]):
            for item in fields(serial):
                np.testing.assert_array_equal(
                    getattr(field, item.name), getattr(serial, item.name)
                )
            np.testing.assert_array_equal(reflection, expected)


def test_thread_limit_is_nested_and_restored(monkeypatch):
    monkeypatch.delenv("ORGUI_CTR_THREADS", raising=False)
    calls = []
    solve = optics._CTRcalc_cpp.solve_layered_reflection

    def record(*args):
        calls.append(args[5])
        return solve(*args)

    monkeypatch.setattr(optics._CTRcalc_cpp, "solve_layered_reflection", record)
    args = ([[-1, 1e-5, 1e-7], [1, 0, 0]], 10000.0, 0.01, "s")
    with ctr_threads(3):
        with pytest.raises(RuntimeError), ctr_threads(8):
            optics._specular_reflection(*args)
            raise RuntimeError
        optics._specular_reflection(*args)
    optics._specular_reflection(*args)
    assert calls == [8, 3, 1]
    with pytest.raises(ValueError), ctr_threads(-1):
        pytest.fail("Invalid thread count accepted")


@pytest.mark.parametrize("pol", ["s", "p"])
@pytest.mark.parametrize(
    "rtol,keep",
    [
        (0.0, [0, 1, 3, 4, 5, 6, 8]),
        (1e-3, [0, 1, 4, 5, 6, 8]),
    ],
)
def test_slab_skipping_respects_contrast_and_boundary_phase(pol, rtol, keep):
    # Substrate first. The smooth ramp exceeds tolerance after two small
    # increments. Row 5 changes only absorption, row 6 has a sharp interface.
    delta = 1e-5 * np.array([1.8, 1, 1, 1.0006, 1.0012, 1.0012, 0, 0, 0])
    beta = 1e-7 * np.array([1, 1, 1, 1, 1, 2, 0, 0, 0])
    edges = np.array([-2.0, 1.0, 4.0, 8.0, 16.0, 31.0, 56.0, 74.0])
    z = np.r_[edges[0] - 1, 0.5 * (edges[1:] + edges[:-1]), edges[-1] + 1]
    profile = optics.StratifiedProfile(np.column_stack([z, delta, beta]), edges)
    angles = np.array([0.012, 0.002, 0.0045])
    actual = profile.reflection_amplitude(10000.0, angles, pol, slab_skip_rtol=rtol)
    # Independent full-field solver on the stack obtained by hand. Keep the
    # phase across both vacuum slabs, even though they match the ambient.
    compact = optics.solve_electric_field(
        profile.values[keep],
        10000.0,
        angles,
        pol,
        boundaries=edges[np.array(keep[1:]) - 1],
    )
    with slab_skipping(rtol):
        field = optics.solve_electric_field(
            profile.values, 10000.0, angles, pol, boundaries=edges
        )
    assert len(field.n) == len(profile.values)
    np.testing.assert_array_equal(field.z_interfaces, edges[::-1])
    depths = np.sort(np.r_[z, edges, edges - 1e-7])
    np.testing.assert_allclose(
        optics.sample_electric_field(field, depths),
        optics.sample_electric_field(compact, depths),
        atol=2e-12,
        rtol=2e-12,
    )
    np.testing.assert_allclose(field.t_S, compact.t_S, atol=2e-12, rtol=2e-12)
    np.testing.assert_allclose(field.r_S, actual, atol=1e-13, rtol=1e-12)
    np.testing.assert_allclose(actual, compact.r_S, atol=1e-13, rtol=1e-12)
    full = optics.solve_electric_field(
        profile.values, 10000.0, angles, pol, boundaries=edges
    )
    if rtol == 0:
        np.testing.assert_allclose(actual, full.r_S, atol=1e-13, rtol=1e-12)
    else:
        assert np.max(abs(actual - full.r_S)) > 1e-7


def test_slab_skipping_keeps_both_sides_of_a_smooth_tanh_interface():
    from .._CTRwater_analytic import _interface_fields

    edges = np.array([-5.0, 0.0, 8.0, 19.0, 27.0, 36.0])
    widths = np.array([0.0, 0.0, 0.0, 1.3, 0.0, 0.0])
    z = np.r_[edges[0] - 1.0, (edges[1:] + edges[:-1]) / 2, edges[-1] + 1.0]
    values = np.column_stack(
        (
            z,
            1e-5 * np.array([1.8, 1, 1.0006, 1.0012, 1.00125, 1.0013, 0]),
            1e-8 * np.array([4, 1, 1, 1, 1, 1, 0]),
        )
    )
    angles = np.array([0.003, 0.007, 0.018])
    rows = [0, 1, 3, 4, 5, 6]
    faces = np.array(rows[1:]) - 1
    expected = _interface_fields(
        values[rows], edges[faces], widths[faces], 10000.0, angles, "s"
    )
    with slab_skipping(1e-3):
        actual = _interface_fields(values, edges, widths, 10000.0, angles, "s")
    np.testing.assert_allclose(actual.r_S, expected.r_S, rtol=1e-11, atol=1e-13)
    depths = np.r_[edges, z]
    np.testing.assert_allclose(
        optics.sample_electric_field(actual, depths),
        optics.sample_electric_field(expected, depths),
        rtol=1e-11,
        atol=1e-13,
    )


@pytest.mark.parametrize("rtol", [-1.0, np.nan, np.inf])
def test_invalid_slab_skipping(rtol):
    with pytest.raises(ValueError, match="finite and nonnegative"), slab_skipping(rtol):
        pytest.fail("Invalid tolerance accepted")
