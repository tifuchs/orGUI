"""Outgoing propagation for real local grazing angles in an absorbing medium."""

import numpy as np
import pytest
from numpy.testing import assert_allclose

from ..CTRcontinuous import solve_continuous_field, solve_tanh_field
from ..CTRoptics import HC_KEV_ANGSTROM, _specular_reflection, solve_electric_field
from .test_CTRwet_orientation_dwba import _wet_flat


def _fresnel_by_continuation(ambient, substrate, angles, pol):
    # Start with real tangential momentum and passive substrate. Turn on
    # its imaginary part gradually, following the continuous outgoing mode.
    # This independent oracle never classifies the finished complex root.
    tangential = ambient * np.cos(angles)
    depth = np.sqrt(substrate**2 - tangential.real**2)
    for fraction in np.linspace(0.0, 1.0, 65)[1:]:
        p = tangential.real + 1j * fraction * tangential.imag
        trial = np.sqrt(substrate**2 - p**2)
        depth = np.where(abs(trial - depth) < abs(-trial - depth), trial, -trial)
    incidence = ambient * np.sin(angles)
    upper = incidence if pol == "s" else incidence / ambient**2
    lower = depth if pol == "s" else depth / substrate**2
    return depth, (upper - lower) / (upper + lower)


@pytest.mark.parametrize("pol", ["s", "p"])
@pytest.mark.parametrize("beta", [2.0e-9, 3.0e-7])
def test_outgoing_root_across_total_reflection_in_absorbing_ambient(pol, beta):
    # Both media are absorptive. Either may have the larger beta. The first
    # angle is evanescent and the last propagates in the lossless limit.
    ambient = 1 - 2.0e-6 - 5.0e-8j
    substrate = 1 - 9.0e-6 - 1j * beta
    angles = np.deg2rad([0.05, 0.1, 0.35, 1.0])
    k0 = 2 * np.pi * 10.0 / HC_KEV_ANGSTROM
    depth, r = _fresnel_by_continuation(ambient, substrate, angles, pol)
    values = np.array(
        [
            [-1.0, 1 - substrate.real, -substrate.imag],
            [1.0, 1 - ambient.real, -ambient.imag],
        ]
    )
    field = solve_electric_field(values, 10000.0, angles, pol, boundaries=[0.0])
    assert_allclose(-field.kz[-1] / k0, depth, rtol=2e-9)
    assert_allclose(field.r_S, r, rtol=3e-8, atol=1e-12)
    reflected = _specular_reflection(
        values, 10000.0, angles.reshape(2, 2), pol, boundaries=[0.0]
    )
    assert_allclose(reflected, r.reshape(2, 2), rtol=3e-8, atol=1e-12)
    assert_allclose(
        _specular_reflection(values, 10000.0, angles[0], pol, boundaries=[0.0]),
        r[0], rtol=3e-8, atol=1e-12,
    )
    assert depth[0].imag < 0  # decays with depth when evanescent
    assert (depth[-1] / (substrate**2 if pol == "p" else 1)).real > 0
    assert_allclose(field.A_minus[-1], 0.0, atol=1e-13)

    # Use the continuous Maxwell solver's independent matching path.
    def epsilon(z):
        return np.where(np.asarray(z) < 0.0, substrate**2, ambient**2)

    ode = solve_continuous_field(
        epsilon,
        (-2.0, 2.0),
        substrate,
        ambient,
        10000.0,
        angles,
        pol,
        interfaces=[0.0],
        constant_permittivity=lambda a, b: epsilon((a + b) / 2),
    )
    assert_allclose(ode.r_S, r, rtol=3e-8, atol=1e-12)


def test_sharp_wet_film_reproduces_independent_abeles_matrix_reference():
    # Refl1D 1.0.1 Abeles amplitude with complex incident normal momentum,
    # using signed real and imaginary contrasts relative to the incident water.
    crystal = _wet_flat(0, 2)
    angles = np.deg2rad(np.arange(1, 9) * 0.04)
    result = crystal.dwba.evaluate_from_glancing(0, 0, angles, angles)
    assert_allclose(
        abs(result.unperturbed_amplitude) ** 2,
        [
            0.07109106564579538,
            0.005902882741692425,
            0.0016447761812925985,
            0.0015399830046797102,
            0.0011682021687457376,
            0.0006178715558882963,
            0.00022044959448519136,
            0.00007419042919586345,
        ],
        rtol=1e-7,
        atol=1e-12,
    )


def test_tanh_matching_with_lossier_ambient_agrees_with_maxwell_integration():
    """The analytic Epstein solution and direct ODE use the same outgoing wave."""
    angles = np.deg2rad([0.06, 0.3, 0.7])
    args = (1 - 8.0e-6 - 1.0e-9j, 1 - 2.0e-6 - 4.0e-8j, 0.0, 2.0, 10000.0, angles)
    analytic = solve_tanh_field(*args, method="analytic")
    numerical = solve_tanh_field(*args, method="numerical")
    assert_allclose(analytic.r_S, numerical.r_S, rtol=2e-7, atol=2e-9)
    assert_allclose(analytic.t_S, numerical.t_S, rtol=2e-7, atol=2e-9)
