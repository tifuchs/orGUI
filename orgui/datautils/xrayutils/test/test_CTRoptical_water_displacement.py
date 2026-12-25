"""Independent column and finite-film references for wet optical modifications."""

from dataclasses import replace

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal

from .. import CTRoptics
from ..CTRopticalfit import OpticalProfileModel
from .._CTRoptical_water import FrozenWater
from .._CTRoptical_liquid import _Column
from .._CTRoptical_modifiers import _Growth
from .test_CTRoptical_fit import _snapshot
from .test_CTRwet_orientation_dwba import _wet_flat, _wet_wrapper


def _wet(attached=True, coverage=1.0, offset=2.0, kind="sharp"):
    snap = _snapshot(coverage)
    (g,) = snap.groups
    (s,) = g.states
    film = s.films["film"]
    bulk = np.array([3.0e-6, 0.0, 0.33])
    # Solid extends to 7 Å. Liquid starts at 7 + offset.
    edges = np.unique(np.array([0.0, 7.0, 7.0 + offset]))
    z = np.r_[edges[0] - 1.0, 0.5 * (edges[1:] + edges[:-1]), edges[-1] + 1.0]
    row = np.searchsorted(s.profile.boundaries, z)
    water = (z[:, None] > 7.0 + offset) * bulk
    optics = np.where(z < 0, 1.5e-5, np.where(z < 7, 2.0e-5, 0.0))
    profile = CTRoptics.StratifiedProfile(
        np.column_stack([z, optics + water[:, 0], np.zeros_like(z)]), edges
    )
    film = replace(
        film,
        rho=film.rho[row],
        material_optics=np.array([2.0e-5, 0.0]),
        delta_beta=film.rho[row, None] * np.array([2.0e-5, 0.0]),
    )
    liquid = FrozenWater(
        kind,
        "film" if attached else None,
        water[:, :2],
        water[:, 2],
        bulk[:2],
        bulk[2],
        np.array([7.0]),
        np.ones(1),
        np.array([offset]),
        np.vstack([np.zeros(3), bulk]),
    )
    state = replace(s, profile=profile, films={"film": film}, water=liquid)
    return OpticalProfileModel(
        replace(
            snap, groups=(replace(g, common=profile, states=(state,)),), has_water=True
        )
    )


def _parratt(energy, angles, deltas, thickness):
    """Analytic s-polarized recursion, top medium first, all waves propagating."""
    n = 1.0 - np.array(deltas)
    k0 = 2 * np.pi * energy / (1000.0 * CTRoptics.HC_KEV_ANGSTROM)
    k = k0 * np.sqrt(n[:, None] ** 2 - (n[0] * np.cos(angles)) ** 2)
    r = 0j
    for j in range(len(k) - 2, -1, -1):
        fresnel = (k[j] - k[j + 1]) / (k[j] + k[j + 1])
        buried = r * np.exp(2j * k[j + 1] * thickness[j + 1])
        r = (fresnel + buried) / (1.0 + fresnel * buried)
    return abs(r) ** 2


@pytest.mark.parametrize("attached", [True, False])
def test_compact_growth_into_sharp_water(attached):
    model = _wet(attached)
    model.augment_film("film", extension=4.0)
    (s,) = model.state_profiles()
    z = np.array([8.0, 10.0, 12.0, 14.0])
    optical = s.total.delta[np.searchsorted(s.total.boundaries, z)]
    assert_allclose(
        optical, [2.0e-5, 2.0e-5, 0.0 if attached else 3.0e-6, 3.0e-6], atol=1e-18
    )
    assert_allclose(model.added_areal_density(), 4.0)
    loss = s.water_delta_rho[1:-1] @ np.diff(s.total.boundaries)
    assert_allclose(loss, -0.33 * (4.0 if attached else 2.0))
    angles = np.linspace(0.009, 0.055, 25)
    # Attached liquid preserves the original 2 Å gap beyond the grown solid.
    deltas = [3.0e-6, 0.0, 2.0e-5, 1.5e-5] if attached else [3.0e-6, 2.0e-5, 1.5e-5]
    thickness = [0.0, 2.0, 11.0, 0.0] if attached else [0.0, 11.0, 0.0]
    assert_allclose(
        model.reflectivity(angles),
        _parratt(model.energy_eV, angles, deltas, thickness),
        rtol=1e-8,
        atol=1e-14,
    )


def test_rough_growth_moves_captured_water_inventory_once():
    model = _wet(True, coverage=0.4)
    model.augment_film("film", extension=2.0, extension_roughness=3.0)
    (s,) = model.state_profiles()
    assert_allclose(
        s.water_delta_rho[1:-1] @ np.diff(s.total.boundaries),
        -0.4 * 2.0 * 0.33,
        atol=1e-10,
    )
    assert_allclose(model.added_areal_density(), 0.4 * 2.0)
    [(top, area, shifts, probabilities)] = model._attached_water_growth(
        model.snapshot.groups[0].states[0]
    )
    assert top == 7.0 and area == 0.4
    assert_allclose(probabilities @ shifts, 2.0)
    assert_allclose(probabilities.sum(), 1.0)
    assert shifts[0] == 0.0 and probabilities[0] > 0.0


@pytest.mark.parametrize("kind", ["step_sharp", "step_tanh", "step_erf"])
def test_vanishing_rough_growth_preserves_incident_water_reference_plane(kind):
    model = OpticalProfileModel.from_model(_wet_flat(0, 2, kind))
    angles = np.array([0.003, 0.02])
    baseline = model.reflectivity(angles)
    datum = model.stratified_optical_profile().boundaries[-1]
    model.augment_film("film", extension=1e-10, extension_roughness=1.0)
    (state,) = model.state_profiles()
    assert state.total.boundaries[-1] > 1.0e8  # genuine rare-growth inventory
    assert state.phase_origin == datum
    assert_array_equal(
        state.propagation.boundaries, model.stratified_optical_profile().boundaries
    )
    assert model.added_areal_density() > 0.0
    assert_allclose(model.reflectivity(angles), baseline, rtol=1e-8, atol=1e-12)


def test_densification_has_no_liquid_displacement():
    model = _wet(True, offset=0.0)
    model.augment_film("film", density_gain=0.5)
    (s,) = model.state_profiles()
    assert_array_equal(s.water_delta_rho, 0.0)
    assert_allclose(model.added_areal_density(), 7.0 * 0.5)


@pytest.mark.parametrize("kind", ["step_sharp", "step_tanh", "step_erf"])
def test_populated_and_exhausted_terraces_displace_only_their_own_liquid(kind):
    model = OpticalProfileModel.from_model(_wet_wrapper(0.37, kind))
    model.augment_film("film", extension=2.5, extension_roughness=0.4)
    for group, _, rendered in model._rendered_groups():
        for state, result in zip(group.states, rendered, strict=True):
            film = state.films["film"]
            area = film.growth_weights.sum()
            moved = result.water_delta_rho[1:-1] @ np.diff(result.total.boundaries)
            assert_allclose(moved, -area * 2.5 * state.water.bulk_rho, atol=2e-9)
            if area == 0.0:
                assert_array_equal(result.total.values, state.profile.values)


def test_cap_occupancy_and_growth_do_not_remove_same_water_twice():
    model = _wet(True, offset=0.0)
    model.augment_film("film", extension=2.0)
    model.add_layer(
        "cap",
        anchor=("film", "top"),
        thickness=4.0,
        electron_density=0.25,
        material="film",
    )
    (state,) = model.state_profiles()
    indices = np.searchsorted(state.total.boundaries, [8.0, 10.0, 12.0])
    assert_allclose(state.water_delta_rho[indices], [-0.33, -0.25 * 0.33, 0.0])
    assert_allclose(state.extra_rho[indices], [1.25, 0.25, 0.0])
    assert_allclose(model.added_areal_density(), 3.0)


@pytest.mark.parametrize("attached", [False, True])
@pytest.mark.parametrize("interface", ["erf", "maxwell"])
def test_wet_layer_excludes_water_by_resolved_local_amount(attached, interface):
    model = _wet(attached, offset=0.0, coverage=0.4)
    model.add_layer(
        "cap", anchor=("film", "top"), material="film",
        electron_density=0.25, areal_density=3.0, interface=interface,
        interface_width=0.0 if interface == "erf" else 1.0, roughness=0.5,
    )
    (state,) = model.state_profiles()
    # Neither profile penetrates the film. The named bulk density is 1 e/Å³.
    loss = state.water_delta_rho[1:-1] @ np.diff(state.total.boundaries)
    assert_allclose(loss, -0.33 * 0.4 * 3.0, atol=1e-10)
    assert_allclose(model.added_areal_density(), 0.4 * 3.0)


def test_zero_span_wet_erf_layer_can_still_displace_water():
    model = _wet(offset=0.0)
    model.add_layer(
        "cap", anchor=("film", "top"), material="film", electron_density=0.5,
        thickness=0.0, interface_width=0.0, roughness=2.0,
    )
    (state,) = model.state_profiles()
    loss = state.water_delta_rho[1:-1] @ np.diff(state.total.boundaries)
    assert_allclose(loss, -0.33 * 0.5 * 2.0 / np.sqrt(2 * np.pi))


def test_wet_maxwell_contact_packing_and_zero_displacement():
    model = _wet(offset=0.0)
    options = dict(
        anchor=("film", "top"), material="film", electron_density=0.25,
        interface="maxwell", thickness=6.0, interface_width=1.0,
    )
    with pytest.raises(ValueError, match="volume_fraction"):
        model.add_layer("overfilled", volume_fraction=1.0, **options)
    with pytest.raises(ValueError, match="electron_density"):
        model.add_layer(
            "undefined", volume_fraction=0.1, **{**options, "electron_density": 0.0}
        )
    model.add_layer("excess", volume_fraction=0.0, **options)
    (state,) = model.state_profiles()
    assert_array_equal(state.water_delta_rho, 0.0)
    assert model.added_areal_density() > 0.0


def test_zero_density_linked_box_retains_explicit_liquid_occupation():
    model = _wet(offset=0.0)
    model.add_layer(
        "cap", anchor=("film", "top"), material="film", electron_density=0.0,
        thickness=4.0, volume_fraction=0.5,
    )
    (state,) = model.state_profiles()
    loss = state.water_delta_rho[1:-1] @ np.diff(state.total.boundaries)
    assert_allclose(loss, -0.33 * 0.5 * 4.0)
    assert model.added_areal_density() == 0.0


def test_wet_cap_with_only_optical_coefficients_requires_occupancy():
    model = _wet(False, offset=0.0)
    options = dict(
        anchor="surface",
        thickness=3.0,
        electron_density=0.25,
        material=(1.0e-5, 2.0e-7),
    )
    with pytest.raises(ValueError, match="volume_fraction"):
        model.add_layer("unresolved", **options)
    model.add_layer("explicit", volume_fraction=0.5, **options)
    model.add_layer("dilute", volume_fraction=0.0, **options)
    (s,) = model.state_profiles()
    j = np.searchsorted(s.total.boundaries, 8.0)
    assert_allclose(s.water_delta_rho[j], -0.5 * 0.33)
    assert_allclose(s.extra_rho[j], 0.5)
    assert_allclose(
        s.extra_optics[j],
        0.5 * np.array(options["material"]) - 0.5 * np.array([3.0e-6, 0.0]),
    )


def test_smooth_column_translation_batches_water_jumps(monkeypatch):
    """Catch a full Gaussian integration on every output slab for every input edge."""
    edges = np.linspace(-10.0, 10.0, 161)
    centers = (edges[1:] + edges[:-1]) / 2
    # The interior values also include a nonmonotonic adsorbed component.
    values = np.r_[
        0.0,
        0.5 + 0.5 * np.tanh(centers / 2.0) + 0.4 * np.exp(-((centers - 1.0) ** 2)),
        1.0,
    ]
    values = values[:, None] * np.array([4.0e-6, 3.0e-8, 0.34])
    column = _Column(1.0, edges, values, growth=(2.0, 1.0))
    output = np.unique(np.r_[edges, np.linspace(-23.0, 44.0, 307)])
    z = np.r_[output[0] - 1.0, 0.5 * (output[:-1] + output[1:]), output[-1] + 1.0]
    slow = np.zeros((len(z) - 2, 3))
    for edge, jump in zip(edges, np.diff(values, axis=0)):
        slow -= _Growth(edge, 2.0, 1.0).averages(output)[:, None] * jump
    calls = 0
    original = _Growth.averages

    def count(shape, grid):
        nonlocal calls
        calls += 1
        return original(shape, grid)

    monkeypatch.setattr(_Growth, "averages", count)
    actual = column.difference(output, z)
    assert_allclose(actual[1:-1], slow, rtol=2e-9, atol=2e-12)
    assert calls <= 2
