"""Regression tests for the semi-infinite periodic substrate boundary."""

import numpy as np
import pytest

from .. import CTRcalc, CTRdwba
from ..CTRoptics import (
    HC_KEV_ANGSTROM, StratifiedProfile, sample_electric_field, solve_electric_field,
)
from .test_CTRdwba import _kinematics, _layered_cell
from .test_CTRwater import _water


@pytest.mark.parametrize("pol", ["s", "p"])
def test_finite_layer_transfer_across_thin_phase_limits(pol):
    """Compare small and large complex phases with the one-film Fresnel sum."""
    energy = 10000.
    angles = np.array([.001, .007, .08])
    k0 = 2 * np.pi / (HC_KEV_ANGSTROM / (energy * 1e-3))
    n = np.array([1., 1 - 4e-6 - 1e-8j, 1 - 9e-6 - 3e-7j])
    q = k0 * np.sqrt(n[:, None]**2 - np.cos(angles)**2)
    q[0] = k0 * np.sin(angles)
    admittance = q if pol == "s" else n[:, None]**2 / q
    r01, r12 = -np.diff(admittance, axis=0) / (admittance[:-1] + admittance[1:])
    for phase in (1e-4, .05, 1.):
        for side in (.99999, 1.00001):
            width = side * phase / abs(q[1, -1])
            reflected = r12 * np.exp(-2j * q[1] * width)
            expected = (r01 + reflected) / (1 + r01 * reflected)
            if pol == "p":
                expected = -expected
            values = np.column_stack(([-1., width / 2, width + 1.],
                                      1 - n[::-1].real, -n[::-1].imag))
            edges = np.array([0., width])
            grid = StratifiedProfile(values, edges)
            actual = grid.reflection_amplitude(energy, angles, pol)
            field = solve_electric_field(values, energy, angles, pol, edges)
            np.testing.assert_allclose(actual, expected, rtol=2e-10, atol=1e-13)
            np.testing.assert_array_equal(field.r_S, actual)


@pytest.mark.parametrize("pol", ["s", "p"])
def test_periodic_reflection_against_finite_parratt_stack(pol):
    """A long absorbing bilayer approaches the infinite-stack amplitude."""
    # Bottom to top: ghost B, A (6 A), B (11 A), vacuum.
    profile = StratifiedProfile(np.array([
        [-1., .003, .0002], [3., .001, .0004],
        [11.5, .003, .0002], [18., 0., 0.],
    ]), np.array([0., 6., 17.]), periodic_layers=2)
    angles = np.linspace(.012, .26, 81)
    energy = 10000.
    k0 = 2 * np.pi / (HC_KEV_ANGSTROM / (energy * 1e-3))
    ns = 1 - profile.delta[1:] - 1j * profile.beta[1:]
    q = k0 * np.sqrt(ns[:, None]**2 - np.cos(angles)**2)
    admittance = q if pol == "s" else ns[:, None]**2 / q
    def fresnel(above, below):
        return ((admittance[above] - admittance[below])
                / (admittance[above] + admittance[below]))
    # Independent bottom-up Parratt recursion, terminated in homogeneous B.
    r = np.zeros_like(angles, dtype=complex)
    for _ in range(600):
        for above, below, width in ((0, 1, 11.), (1, 0, 6.)):
            translated = r * np.exp(-2j * q[below] * width)
            step = fresnel(above, below)
            r = (step + translated) / (1 + step * translated)
    translated = r * np.exp(-2j * q[1] * 11.)
    top = fresnel(2, 1)
    expected = (top + translated) / (1 + top * translated)
    if pol == "p":
        expected = -expected
    actual = profile.reflection_amplitude(energy, angles, pol)
    np.testing.assert_allclose(actual, expected, atol=1e-12, rtol=2e-11)
    field = solve_electric_field(profile.values, energy, angles, pol,
                                 profile.boundaries, periodic_layers=2)
    np.testing.assert_allclose(field.r_S, expected, atol=1e-12)
    z = np.array([1.5, 8.])
    first = sample_electric_field(field, z)
    for repeat in (1, 9):
        np.testing.assert_allclose(sample_electric_field(field, z - 17 * repeat),
                                   first * field.bloch_multiplier**repeat, atol=1e-12)


@pytest.mark.parametrize("off_specular", [False, True])
@pytest.mark.parametrize("pol", ["s", "p"])
@pytest.mark.parametrize("water", [False, True], ids=["dry", "erf-water"])
def test_dwba_independent_of_explicit_bulk_depth(monkeypatch, off_specular, pol, water):
    """Moving complete cells across the matching plane preserves both DWBA terms."""
    def evaluate():
        cell = _layered_cell()
        if off_specular:
            cell.stacking_translation = (.23, -.17, 1.)
        crystal = CTRcalc.SXRDCrystal(cell, *([_water("step_erf")] if water else []))
        if water:
            crystal.dwba.profile.water_solver = "native"
        alpha_i = np.array([.003, .018, .066, .14])
        alpha_f = 1.2 * alpha_i if off_specular else alpha_i
        h = _kinematics(cell, alpha_i, alpha_f, .13)[0] if off_specular else 0.
        profile = crystal.stratified_optical_profile(delta_tolerance=None)
        assert profile.periodic_layers == 2
        return (profile.boundaries[0], crystal.dwba.evaluate_from_glancing(
            h, 0., alpha_i, alpha_f, polarization_i=pol, polarization_f=pol,
            bulk_attenuation=.013))

    z, short = evaluate()
    original = CTRdwba._periodic_bulk_rows
    def deeper(values, shares, period, components, intervals):
        # A zero-density marker changes only the explicit depth kept by the builder.
        marker = np.array([[max(values[:, 0]) - 24 * period, 0., 0.]])
        return original(values, shares, period, [*components, marker], intervals)
    monkeypatch.setattr(CTRdwba, "_periodic_bulk_rows", deeper)
    deeper_z, long = evaluate()
    assert deeper_z < z - 5 * 4.
    # The continuous Maxwell solver accumulates integration error over the
    # extra 24 periods. The native slab check uses the tighter tolerance.
    rtol = 5e-9 if water else 2e-10
    for key in ("unperturbed_amplitude", "F_atomic", "F_reference", "F_h"):
        np.testing.assert_allclose(getattr(short, key), getattr(long, key),
                                   rtol=rtol, atol=2e-10)


@pytest.mark.parametrize(("onset", "solver"), [
    ("sharp", "native"), ("tanh", "native"), ("erf", "slab"), ("erf", "native"),
])
def test_layered_substrate_under_water(onset, solver):
    """Live XRR and the DWBA preparation share the periodic water/solid field."""
    crystal = CTRcalc.SXRDCrystal(_layered_cell(), _water("step_" + onset))
    crystal.dwba.profile.water_solver = solver
    angles = np.array([.005, .02, .08])
    prepared = crystal.dwba.prepare_from_glancing(0., 0., angles, angles)
    assert prepared.reference.profile.periodic_layers == 2
    assert prepared.field_i.bloch_multiplier is not None
    r = crystal.stratified_optical_profile().reflection_amplitude(10000., angles)
    np.testing.assert_allclose(r, prepared.field_i.r_S, atol=1e-11)
    result = crystal.dwba.evaluate_prepared(prepared)
    assert np.all(np.isfinite(result.reflectivity))
