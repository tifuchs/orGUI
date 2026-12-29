"""Shared-field DWBA oracle from directional derivatives of finite-slab optics."""

import numpy as np
import pytest
from numpy.testing import assert_allclose

from ..CTRdistributions import PoissonProfile, RecenteredSkellamProfile
from ..CTRincoherent import SurfaceHeightDomains
from ..CTRopticalfit import OpticalProfileModel
from ..CTRoptics import solve_electric_field
from ..CTRplotutil import CTRCollection
from ._finite_optical_models import _stack
from ._surface_boundary_helpers import _bounded_model
from .test_CTRdissolution import _crystal, _flat
from .test_CTRopt_dwba import _ctr
from .test_CTRoptical_attachment import _water


def _stepped_film():
    crystal = _stack(PoissonProfile(0, offset=0.25), 16, "four-plane")
    # Moving the outer atom of one termination separates the parent's
    # film edge from the lower terrace edge by 0.03 Å.
    cell = crystal["surface"].termination_cells[0.0]
    cell.basis[np.argmax(cell.basis[:, 3]), 3] += 0.005
    cell.basis_0[:] = cell.basis
    crystal.apply_stacking()
    return crystal


def test_shared_maxwell_cap_uses_complete_terrace_profiles():
    """A displaced termination must not add Maxwell fill on top of parent film."""
    crystal = _stepped_film()
    profile = crystal.dwba.profile
    bare = crystal.stratified_optical_profile()
    cap = profile.add_layer(
        "cap", anchor=("film", "top"), material="film", interface="maxwell",
        interface_width=1.1, offset=2.0, roughness=0.5, thickness=10.0,
        electron_density=0.1,
    )
    frozen = profile.freeze()
    group, common, states = frozen._rendered_groups()[0]
    assert group.optical_reference == "shared"
    assert_allclose([s.probability for s in states], [0.75, 0.25])
    assert np.all(common.boundaries[:-1] < common.z[1:-1])
    assert np.all(common.z[1:-1] < common.boundaries[1:])

    # Sample each interval of the union independently, including any
    # interface the common stack might have omitted.
    edges = np.unique(np.concatenate(
        [common.boundaries, *(s.total.boundaries for s in states)]
    ))
    z = edges[:-1] + np.diff(edges) / 2
    totals = np.array([s.total.values[s.total._rows_at(z), 1:] for s in states])
    actual = common.values[common._rows_at(z), 1:]
    assert_allclose(actual, 0.75 * totals[0] + 0.25 * totals[1], rtol=1e-13)
    assert np.all(actual[:, 0] <= totals[:, :, 0].max(axis=0) + 1e-20)

    # At low L the optical term agrees exactly. Full DWBA also includes
    # the small crystalline correction.
    alpha = np.array([0.0004, 0.0008, 0.0012, 0.0016])  # radians
    xrr = crystal.specular_reflectivity(alpha, polarization="s")
    dwba = crystal.dwba.evaluate_from_glancing(
        0, 0, alpha, alpha, polarization_i="s", polarization_f="s"
    )
    assert_allclose(abs(dwba.unperturbed_amplitude) ** 2, xrr, rtol=1e-11)
    assert_allclose(dwba.reflectivity, xrr, rtol=1e-6)

    cap.basis[cap.parameterLookup["electron_density"]] = 0.0
    disabled = frozen.stratified_optical_profile()
    expected = sum(s.probability * s.baseline.values[s.baseline._rows_at(z), 1:]
                   for s in states)
    for grid in (bare, disabled):
        assert_allclose(grid.values[grid._rows_at(z), 1:], expected, atol=1e-19)


def test_shared_dwba_zero_gain_preserves_incoherent_terrace_contrast():
    """Registering a gain cannot turn a shifted parent slab into scattering."""
    crystal = _stepped_film()
    ensemble = SurfaceHeightDomains(
        crystal, surface="surface", optical_reference="shared",
        incoherent_fraction=0.7,
    )
    angles = np.linspace(0.003, 0.035, 16)
    before = ensemble.dwba.evaluate_from_glancing(0, 0, angles, angles)
    crystal.dwba.profile.augment_film("film", density_gain=0.0)
    after = ensemble.dwba.evaluate_from_glancing(0, 0, angles, angles)
    assert_allclose(after.coherent_intensity, before.coherent_intensity, rtol=1e-10)
    assert_allclose(after.incoherent_intensity, before.incoherent_intensity, rtol=1e-10)


@pytest.mark.parametrize("water", ["sharp", "tanh", "erf"])
@pytest.mark.parametrize("native", [False, True])
def test_terrace_water_before_and_after_registering_film_gain(water, native):
    """Direct XRR, frozen XRR and DWBA share the same wet zero-gain limit."""
    crystal = _stepped_film()
    crystal["surface"].attach_water(_water(water))
    if native:
        crystal.dwba.profile.water_solver = "native"
    angles = np.linspace(0.003, 0.035, 16)
    bare = crystal.specular_reflectivity(angles)
    dwba = crystal.dwba.evaluate_from_glancing(0, 0, angles, angles)
    assert_allclose(abs(dwba.unperturbed_amplitude)**2, bare, rtol=1e-10)
    frozen = crystal.dwba.profile.freeze()
    assert_allclose(frozen.reflectivity(angles), bare, rtol=1e-10)
    gain = crystal.dwba.profile.augment_film("film", density_gain=0.0)
    assert_allclose(crystal.specular_reflectivity(angles), bare, rtol=1e-10)
    gain.basis[0] = 1e-10
    assert_allclose(crystal.specular_reflectivity(angles), bare, rtol=1e-7)


@pytest.mark.parametrize("water", [None, "tanh", "erf"])
def test_zero_erf_density_retains_shared_terraces_and_water_contact(water):
    """A vanishing solid must not change the liquid mesh or the reference."""
    crystal = _stepped_film()
    profile = crystal.dwba.profile
    cap = profile.add_layer(
        "cap", anchor=("film", "top"), material="film", interface="erf",
        thickness=8.0, interface_width=0.0, roughness=0.5, electron_density=0.0,
    )
    if water:
        profile.attach_water(_water(water), anchor=("cap", "top"))
    angles = np.linspace(0.005, 0.04, 25)
    zero = crystal.specular_reflectivity(angles)
    states = profile.state_profiles()
    cap.basis[cap.parameterLookup["electron_density"]] = 1e-10
    assert_allclose(crystal.specular_reflectivity(angles), zero, rtol=1e-7)
    if water:
        for before, after in zip(states, profile.state_profiles(), strict=True):
            assert_allclose(before.total.boundaries, after.total.boundaries)
            assert_allclose(before.water_delta_rho, after.water_delta_rho, atol=1e-14)


@pytest.mark.parametrize("water", ["erf", "tanh"])
def test_native_independent_water_uses_terrace_liquid_baselines(water):
    """Only physical edits to the water enter the native propagation overlay."""
    crystal = _stepped_film()
    profile = crystal.dwba.profile
    profile.water_solver = "native"
    profile.add_layer(
        "cap", anchor=("film", "top"), material="film", thickness=8.0,
        interface_width=0.0, roughness=0.5, electron_density=0.1,
    )
    profile.attach_water(_water(water), anchor=("cap", "top"), share_interface=False)
    common = profile.stratified_optical_profile()
    states = profile.state_profiles()
    z = np.linspace(45.01, 64.01, 1000)

    def decrement(grid):
        # Compare the continuous erf at identical heights and the step
        # media feeding the analytic tanh interfaces, including absorption.
        if water == "erf":
            return 1 - np.sqrt(grid.continuous.epsilon(z))
        return (grid.delta + 1j * grid.beta)[grid._rows_at(z)]

    expected = sum(s.probability * decrement(s.propagation) for s in states)
    assert_allclose(decrement(common), expected, rtol=0, atol=5e-16)
    angles = np.array([0.004, 0.013])
    dwba = crystal.dwba.evaluate_from_glancing(0, 0, angles, angles)
    assert_allclose(abs(dwba.unperturbed_amplitude)**2,
                    crystal.specular_reflectivity(angles), rtol=1e-9)


@pytest.mark.parametrize("pol", ["s", "p"])
def test_terrace_local_cap_matches_common_field_derivative(pol):
    """Only the occupied terrace receives the cap; it changes the diffuse endpoint."""
    crystal = _crystal(width=1)
    crystal.uc_bulk.crystallinity = 0.0
    crystal["film"].unitcell.crystallinity = 0.0
    surface = crystal["surface"]
    for termination in surface.termination_cells.values():
        termination.crystallinity = 0.0
    source = _bounded_model(
        crystal,
        films=["film"],
        surface="surface",
        profile=RecenteredSkellamProfile(offset=-0.65),
        incoherent_fraction=0.8,
        optical_reference="shared",
    )
    # The two independently constructed native stacks are bare substrate
    # (65%) and a 3 Å film (35%). Add an absorbing 7 Å cap to the latter.
    physical = [_flat(i).dwba._atomic_model_snapshot()[2] for i in (0, 1)]
    probabilities = np.array([0.65, 0.35])
    mean = (
        crystal._surface_state_plan("surface")
        .averaged_crystal([-1, 0], probabilities)
        .dwba._atomic_model_snapshot()[2]
    )
    cap = np.array([8e-6, 8e-7])
    optical = OpticalProfileModel.from_model(source)
    optical.add_layer(
        "cap",
        anchor=("film", "top"),
        thickness=7.0,
        electron_density=1.0,
        roughness=0.0,
        material=cap,
    )
    rod = _ctr(
        crystal,
        l_values=[0.019, 0.032, 0.052],
        records=False,
        outgoing=pol,
        s_fraction=float(pol == "s"),
    )
    (check,) = optical.validate_dwba(source, CTRCollection([rod])).rods

    # Match the origin for *all* slab solves. A central difference about
    # the shared stack computes each state's linear DWBA reflection response
    # using only independent exact slab solves, with no planar DWBA kernel.
    qz = rod.l * np.linalg.norm(crystal.uc_bulk.B_mat[:, 2])
    k0 = 2 * np.pi * 10.0 / 12.398419843320026
    angles = np.arcsin(qz / (2 * k0))
    # The single film plane is centered at z=0 and spans 3 Å. Other
    # substrate contributions on this fixture's grid extend above it.
    cap_bottom = physical[1].boundaries[np.argmin(abs(physical[1].z))]
    cap_top = cap_bottom + 7.0
    edges = np.unique(
        np.concatenate(
            [mean.boundaries, *[p.boundaries for p in physical], [cap_bottom, cap_top]]
        )
    )
    z = np.r_[edges[0] - 1, (edges[1:] + edges[:-1]) / 2, edges[-1] + 1]

    def values(profile):
        return profile.values[profile._rows_at(z), 1:]

    def amplitude(optics):
        return solve_electric_field(
            np.column_stack((z, optics)), 10000.0, angles, pol, boundaries=edges,
            periodic_layers=mean.periodic_layers
        ).r_S

    def response(direction):
        step = 1.0e-4
        return (
            amplitude(common + step * direction) - amplitude(common - step * direction)
        ) / (2 * step)

    film_cap = ((z > cap_bottom) & (z < cap_top))[:, None] * cap
    common = values(mean) + probabilities[1] * film_cap
    r0 = amplitude(common)
    coherent = abs(r0) ** 2
    incoherent = np.zeros_like(coherent)
    omitted = np.zeros_like(coherent)
    for i, (profile, probability) in enumerate(zip(physical, probabilities)):
        basal_contrast = values(profile) - values(mean)
        cap_contrast = (i - probabilities[1]) * film_cap
        incoherent += (
            probability * abs(r0 + response(basal_contrast + cap_contrast)) ** 2
        )
        omitted += probability * abs(r0 + response(basal_contrast)) ** 2
    expected = 0.2 * coherent + 0.8 * incoherent
    without_cap_contrast = 0.2 * coherent + 0.8 * omitted
    # The analytic kernel is first order in the refractive-index decrement.
    # Exact optical derivatives additionally retain terms of order delta.
    assert_allclose(check.dwba, expected, rtol=5e-5, atol=1e-13)
    assert np.max(abs(expected - without_cap_contrast) / expected) > 0.05
