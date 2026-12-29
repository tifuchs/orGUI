"""Add-only fit model invariants, including height and lateral-domain reductions."""

import copy
from dataclasses import replace

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal
from scipy.special import ndtr

from .. import CTRoptics
from ..CTRdistributions import PoissonProfile
from ..CTRopticalfit import OpticalProfileModel
from .._CTRoptical_modifiers import _Growth, _growth_shape
from .._CTRoptical_snapshot import (
    FrozenFilm,
    OpticalGroup,
    OpticalSnapshot,
    OpticalState,
)
from .test_CTRdissolution import _flat
from ._poisson_oracle import flat_height_crystal, height_states
from ._finite_optical_models import _stack


def _snapshot(coverage=0.6, shift=0.0):
    edges = np.array([0.0, 7.0 + shift])
    z = [-1.0, edges[1] / 2.0, edges[1] + 1.0]
    optical = np.array([[1.5e-5, 1e-7], [1.8e-5, 3e-7], [0.0, 0.0]])
    profile = CTRoptics.StratifiedProfile(np.column_stack([z, optical]), edges)
    material = np.array([2.0e-5, 2.0e-7])
    rho = np.array([0.0, coverage, 0.0])
    film = FrozenFilm(
        rho[:, None] * material,
        rho,
        material,
        1.0,
        0.0,
        edges[-1],
        np.array([edges[-1]]),
        np.array([coverage]),
    )
    state = OpticalState(None, 1.0, profile, {"film": film}, edges[-1], edges[-1])
    group = OpticalGroup((), 1.0, "single", 0.0, profile, (state,))
    return OpticalSnapshot(
        10000.0, (group,), np.array([0.0, 0.0, 1.0]), False, b"fixture"
    )


def test_frozen_no_edits_matches_crystal_and_is_independent():
    xtal = _flat(4)
    model = OpticalProfileModel.from_model(xtal)
    angles = np.linspace(0.001, 0.03, 45)
    for pol in ("s", "p", "unpolarized"):
        assert_allclose(
            model.reflectivity(angles, pol),
            xtal.specular_reflectivity(angles, pol),
            rtol=1e-12,
            atol=1e-20,
        )
    original = model.reflectivity(angles)
    xtal.setEnergy(9000.0)
    assert_array_equal(model.reflectivity(angles), original)
    assert model.added_areal_density() == 0.0


@pytest.mark.parametrize(
    "edit", ["extension", "rough extension", "film cap", "surface cap"])
def test_added_material_touches_last_occupied_slab(edit):
    crystal = _flat(3)
    model = OpticalProfileModel.from_model(crystal)
    # Independent solid/ambient interface from the unedited optical solver.
    edge = crystal.stratified_optical_profile().boundaries[-1]
    if edit.endswith("cap"):
        anchor = "surface" if edit == "surface cap" else ("flat", "top")
        model.add_layer("cap", anchor=anchor, material="flat", thickness=4.,
                        electron_density=.1, roughness=0.)
    else:
        model.augment_film("flat", extension=4.,
                           extension_roughness=1. if edit == "rough extension" else 0.)
    below, above = model.added_electron_density([edge - 1e-5, edge + 1e-5])[1]
    assert below == 0.
    assert above > 0.


def test_rough_film_grows_from_each_terraces_own_optical_edge():
    profile = PoissonProfile(0, offset=0.25)
    crystal = _stack(profile, 4, "primitive")
    model = OpticalProfileModel.from_model(crystal)
    heights, probabilities = height_states(profile)
    edges = []
    for h in heights:
        flat = flat_height_crystal(h)
        flat.setEnergy(10000.)
        edges.append(flat.stratified_optical_profile().boundaries[-1])
    assert len(edges) == 2
    states = model.snapshot.groups[0].states
    assert_allclose([s.films["film"].growth_heights.item() for s in states], edges)
    assert_allclose([s.probability for s in states], probabilities)
    density = states[0].films["film"].material_density
    model.augment_film("film", extension=0.5)
    for edge, probability in zip(edges, probabilities):
        rho = model.added_electron_density([edge - 0.01, edge + 0.01])[1]
        assert_allclose(rho, [0., density * probability])


@pytest.mark.parametrize("t,sigma", [(8.0, 0.0), (8.0, 2.0), (0.02, 3.0), (10.0, 0.01)])
def test_cap_inventory_monotonicity_and_film_footprint(t, sigma):
    model = OpticalProfileModel(_snapshot())
    model.add_layer(
        "cap",
        anchor=("film", "top"),
        thickness=t,
        electron_density=0.3,
        roughness=sigma,
        material="film",
    )
    (state,) = model.state_profiles()
    assert_allclose(model.added_areal_density(), 0.6 * 0.3 * t, rtol=2e-11)
    assert (state.extra_rho >= 0.0).all()
    assert state.extra_rho[0] == state.extra_rho[-1] == 0.0
    assert (state.extra_rho <= 0.6 * 0.3 * (1.0 + 1e-12)).all()
    for edge in state.baseline.boundaries:
        assert edge in state.total.boundaries
    if not sigma:
        z = np.array([6.0, 7.001, 7.0 + t + 0.1])
        assert_allclose(model.added_electron_density(z)[1], [0.0, 0.18, 0.0])
    assert_allclose(state.extra_optics, state.extra_rho[:, None] * [2.0e-5, 2.0e-7])


@pytest.mark.parametrize(
    "mean,width", [(0.0, 2.0), (3.0, 0.0), (3.0, 1.0), (0.1, 2.0), (0.02, 1.0)]
)
def test_gain_and_extension_inventory_and_lower_interface(mean, width):
    model = OpticalProfileModel(_snapshot())
    model.augment_film(
        "film", density_gain=0.15, extension=mean, extension_roughness=width
    )
    # .6 of the beam sees the film. The film is densified first.
    assert_allclose(
        model.added_areal_density(), 0.15 * 0.6 * 7.0 + 0.6 * 1.15 * mean, rtol=1e-10
    )
    assert_allclose(model.added_electron_density([-2.0, 2.0])[1], [0.0, 0.15 * 0.6])
    assert_allclose(model.added_electron_density(1.0)[1], 0.15 * 0.6)
    assert np.all(model.state_profiles()[0].extra_rho >= 0.0)
    if mean and width:
        k, tau = _growth_shape(mean, width)
        phi = np.exp(-0.5 * k * k) / np.sqrt(2 * np.pi)
        m1 = tau * (phi + k * ndtr(k))
        m2 = tau**2 * ((1.0 + k * k) * ndtr(k) + k * phi)
        assert_allclose([m1, np.sqrt(m2 - m1 * m1)], [mean, width], rtol=1e-10)
        rectified = _Growth(7.0, mean, width)
        assert rectified.averages(np.array([6.0, 7.0]))[0] == 0.0


def test_exhausted_film_and_blanket_cap():
    model = OpticalProfileModel(_snapshot(coverage=0.0))
    model.augment_film("film", density_gain=0.1, extension=2.0, extension_roughness=3.0)
    model.add_layer(
        "local_cap",
        anchor=("film", "top"),
        material="film",
        thickness=1.0,
        electron_density=0.5,
    )
    assert model.added_areal_density() == 0.0
    model.add_layer(
        "blanket",
        anchor="surface",
        material="film",
        thickness=1.0,
        electron_density=0.5,
    )
    assert model.added_areal_density() == 0.5


def test_near_zero_growth_at_finite_width_keeps_inventory_and_optical_limit():
    """Interiorized optimizer starts must approach the zero-growth solution."""
    model = OpticalProfileModel(_snapshot())
    angles = np.linspace(0.001, 0.04, 31)
    reference = model.reflectivity(angles)
    model.augment_film("film", extension=1e-10, extension_roughness=1.0)
    assert_allclose(model.added_areal_density(), 0.6e-10, rtol=1e-8)
    assert len(model.state_profiles()[0].total.z) < 100
    assert_allclose(model.reflectivity(angles), reference, rtol=1e-8, atol=1e-12)


def test_cap_jacobian_is_stable_across_a_change_in_slice_count():
    model = OpticalProfileModel(_snapshot(), slice_width=0.5)
    cap = model.add_layer(
        "cap",
        anchor="surface",
        material="film",
        thickness=3.5,
        electron_density=0.5,
        roughness=2.0,
    )
    cap.addFitParameter("roughness", limits=(0.0, 10.0))
    angles = np.linspace(0.003, 0.05, 30)
    zero = model.reflectivity(angles)
    gradients = []
    for step in (1e-4, 1e-6):
        model.setParameters([2.0 + step])
        gradients.append((model.reflectivity(angles) - zero) / step)
    assert np.linalg.norm(gradients[0] - gradients[1]) < 0.02 * np.linalg.norm(
        gradients[0]
    )


def test_fit_parameters_retry_bounds_and_copied_modifier_ownership():
    model = OpticalProfileModel(_snapshot())
    film = model.augment_film(
        "film", density_gain=0.1, extension=2.0, extension_roughness=0.5
    )
    cap = model.add_layer(
        "cap",
        anchor=("film", "top"),
        material="film",
        thickness=3.0,
        electron_density=0.4,
    )
    film.addFitParameter("extension", limits=(0.0, 10.0))
    cap.addFitParameter("electron_density", limits=(0.0, 1.0))
    assert model.fitparnames == ["film extension", "cap electron_density"]
    copy_model = copy.deepcopy(model)
    x0 = model.getInitialParameters()
    angles = np.linspace(0.002, 0.05, 57)
    first = model.reflectivity(angles)
    model.setParameters([4.0, 0.2])
    second = model.reflectivity(angles)
    assert np.max(abs(first - second)) > 1e-7
    with pytest.raises(ValueError, match="outside"):
        model.setParameters([1.0, -1.0])
    assert_array_equal(model.reflectivity(angles), second)
    model.setParameters(x0)
    assert_array_equal(model.reflectivity(angles), first)
    assert_array_equal(copy_model.getInitialParameters(), x0)
    model.setFitErrors([0.1, 0.02])
    assert_array_equal(model.getFitErrors(), [0.1, 0.02])


def test_outer_domains_sum_intensities_and_share_identical_solver_calls(monkeypatch):
    one = _snapshot()
    g1 = replace(one.groups[0], domain_id=("a",), probability=0.2)
    g2 = replace(_snapshot(shift=20.0).groups[0], domain_id=("b",), probability=0.3)
    g3 = replace(g2, domain_id=("c",), probability=0.5)
    model = OpticalProfileModel(replace(one, groups=(g1, g2, g3)))
    angles = np.linspace(0.001, 0.06, 47)
    expected = []
    for g in (g1, g2):
        expected.append(
            CTRoptics.solve_electric_field(
                g.common.values,
                one.energy_eV,
                angles,
                "s",
                boundaries=g.common.boundaries,
            ).r_S
        )
    solver = CTRoptics._CTRcalc_cpp.solve_layered_reflection
    calls = []

    def counted(*args, **kwargs):
        calls.append(1)
        return solver(*args, **kwargs)

    def forbidden(*args, **kwargs):
        pytest.fail("An XRR proposal requested internal electric fields")

    monkeypatch.setattr(CTRoptics._CTRcalc_cpp, "solve_layered_reflection", counted)
    monkeypatch.setattr(
        CTRoptics._CTRcalc_cpp, "solve_layered_electric_field", forbidden
    )
    r = model.reflectivity(angles)
    assert_allclose(r, 0.2 * abs(expected[0]) ** 2 + 0.8 * abs(expected[1]) ** 2)
    assert np.max(abs(r - abs(0.2 * expected[0] + 0.8 * expected[1]) ** 2)) > 1e-5
    assert_array_equal(r, model.reflectivity(angles.copy()))
    assert len(calls) == 2
    with pytest.raises(ValueError, match="Multiple optical stacks"):
        model.stratified_optical_profile()


def test_shared_grid_merges_roundoff_splits_and_retains_unedited_terraces():
    """A parent-only split one float wide cannot have an interior center."""
    snapshot = _snapshot()
    group = snapshot.groups[0]
    parent = group.common
    split = np.nextafter(parent.boundaries[-1], np.inf)
    values = np.insert(parent.values, 2, parent.values[1], axis=0)
    values[2, 0] = split
    parent = replace(parent, boundaries=np.r_[parent.boundaries, split], values=values)
    lower = replace(group.states[0], probability=0.25)
    upper = replace(_snapshot(coverage=0.0, shift=2.0).groups[0].states[0],
                    probability=0.75)
    group = replace(group, common=parent, optical_reference="shared",
                    states=(lower, upper))
    model = OpticalProfileModel(replace(snapshot, groups=(group,)))
    unedited = model.stratified_optical_profile()
    assert_array_equal(unedited.boundaries, [0.0, 7.0, 9.0])
    assert_allclose(unedited.values[2, 1:], 0.75 * upper.profile.values[1, 1:])
    model.augment_film("film", density_gain=0.2)
    _, common, (edited, unchanged) = model._rendered_groups()[0]
    assert unchanged.total is unchanged.baseline
    assert_array_equal(common.boundaries, [0.0, 7.0, 9.0])
    assert_allclose(common.values[1, 1:], 0.25 * edited.total.values[1, 1:]
                    + 0.75 * unchanged.total.values[1, 1:])
    assert_allclose(common.values[2, 1:], 0.75 * unchanged.total.values[1, 1:])


def test_shared_average_reuse_respects_conditional_probabilities():
    """Only equal terrace populations share the same propagation grid."""
    snapshot = _snapshot()
    group = snapshot.groups[0]
    low = replace(group.states[0], state_id=0, probability=0.25)
    high = replace(_snapshot(shift=2.).groups[0].states[0],
                   state_id=1, probability=0.75)
    group = replace(group, optical_reference="shared", states=(low, high))
    other = replace(group, states=(replace(low, probability=0.75),
                                   replace(high, probability=0.25)))
    groups = tuple(replace(g, domain_id=(i,), probability=1/3)
                   for i, g in enumerate((group, group, other)))
    model = OpticalProfileModel(replace(snapshot, groups=groups))
    first, same, different = (g[1] for g in model._rendered_groups())
    assert first is same
    assert_allclose(first.delta[-2], 3 * different.delta[-2])
    gain = model.augment_film("film", density_gain=0.1)
    assert model._rendered_groups()[0][1] is not first
    gain.basis[0] = 0.
    assert model._rendered_groups()[0][1] is first


@pytest.mark.parametrize("mode", ["shared", "state_specific"])
@pytest.mark.parametrize("kappa", [0.0, 0.37, 1.0])
def test_terrace_reduction_and_phase_origin(mode, kappa):
    snapshot = _snapshot()
    g = snapshot.groups[0]
    h1 = replace(g.states[0], state_id=-1, probability=0.7)
    h2 = replace(_snapshot(shift=18.0).groups[0].states[0], state_id=1, probability=0.3)
    g = replace(g, optical_reference=mode, incoherent_fraction=kappa, states=(h1, h2))
    model = OpticalProfileModel(replace(snapshot, groups=(g,)))
    model.add_layer(
        "cap",
        anchor=("film", "top"),
        thickness=1.0,
        roughness=0.3,
        electron_density=0.5,
        material="film",
    )
    a = np.linspace(0.001, 0.06, 32)
    _, common, states = model._rendered_groups()[0]

    def r(profile):
        return CTRoptics.solve_electric_field(
            profile.values, snapshot.energy_eV, a, boundaries=profile.boundaries
        ).r_S

    if mode == "shared":
        assert_allclose(model.reflectivity(a), abs(r(common)) ** 2)
    else:
        k0 = 2.0 * np.pi * snapshot.energy_eV / (1000.0 * CTRoptics.HC_KEV_ANGSTROM)
        aligned = [
            r(s.total)
            * np.exp(
                2j * k0 * np.sin(a) * (s.total.boundaries[-1] - common.boundaries[-1])
            )
            for s in states
        ]
        expected = (1.0 - kappa) * abs(
            0.7 * aligned[0] + 0.3 * aligned[1]
        ) ** 2 + kappa * (0.7 * abs(aligned[0]) ** 2 + 0.3 * abs(aligned[1]) ** 2)
        assert_allclose(model.reflectivity(a), expected)
    assert_allclose(model.added_areal_density(), 0.6 * 0.5)
