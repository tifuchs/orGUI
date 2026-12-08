"""Regression oracles for attaching added solid to rough, terminated films."""

import numpy as np
import pytest
from numpy.testing import assert_allclose
from scipy.special import ndtr

from ..CTRdistributions import PoissonProfile
from ..CTRopticalfit import OpticalProfileModel
from ..CTRutil import generate_surface_termination_cells
from ._poisson_oracle import layered_cell, poisson_crystal
from .test_CTRwater import _water


def _stack(profile, width, termination, wet=False):
    # Alternating C and O planes, 3 Å apart. For the four-plane terminations,
    # edit only the outer plane of the C-ending variant.
    bank = None
    if termination != "primitive":
        cell = layered_cell(2, "film")
        bank = generate_surface_termination_cells(
            cell.supercell((1, 1, 2)), cell.layer_cycle
        )
        occupancy = {"four-plane": 1.0, "half-top": 0.5, "vacant-top": 0.0}[termination]
        end = bank[0.0]
        outer = end.basis[:, 3] == end.basis[:, 3].max()
        assert outer.sum() == 1
        end.basis[outer, 6] = end.basis_0[outer, 6] = occupancy
    crystal, surface = poisson_crystal(profile, w_base=width, termination_cells=bank)
    if wet:
        surface.attach_water(_water("step_sharp"))
    crystal.setEnergy(10000.0)
    return crystal


@pytest.fixture(
    scope="module", params=["primitive", "four-plane", "half-top", "vacant-top"]
)
def termination(request):
    return request.param


@pytest.fixture(
    scope="module",
    params=[
        pytest.param((0.0, 0.0), id="flat"),
        pytest.param((0.0, 0.35), id="two-terrace"),
        pytest.param((1.5, 0.0), id="rough-growth"),
        pytest.param((-1.0, 0.0), id="rough-etch"),
    ],
)
def surface_law(request):
    return PoissonProfile(
        request.param[0], offset=request.param[1], tail_probability=1e-6
    )


@pytest.fixture(scope="module")
def reference_fronts(surface_law, termination):
    lower, upper = surface_law.support()
    changes = np.arange(lower + 1, upper + 2)
    probabilities = surface_law.probability(changes)
    changes, probabilities = (
        changes[probabilities > 0],
        probabilities[probabilities > 0],
    )
    # Independently assemble a sharp dry crystal for each possible termination.
    # A vacant top plane can leave explicit zero-density rows above the solid.
    tops = []
    for change in changes:
        flat = _stack(PoissonProfile(0, offset=int(change)), 16, termination)
        profile = flat.stratified_optical_profile()
        tolerance = 32 * np.finfo(float).eps * np.max(np.abs(profile.delta))
        last = np.flatnonzero(profile.delta[:-1] > tolerance)[-1]
        tops.append(profile.boundaries[last])
    return np.asarray(tops), probabilities / probabilities.sum()


@pytest.fixture(scope="module", params=[False, True], ids=["dry", "attached-water"])
def frozen(surface_law, termination, request):
    crystal = _stack(surface_law, 16, termination, wet=request.param)
    return OpticalProfileModel.from_model(crystal).snapshot


def _positive_mean(mu, sigma):
    """Mean positive part of a Gaussian, in Å; mu may be an array."""
    if not sigma:
        return np.maximum(mu, 0.0)
    x = mu / sigma
    return mu * ndtr(x) + sigma * np.exp(-0.5 * x**2) / np.sqrt(2 * np.pi)


@pytest.mark.parametrize(
    "kind,mu,sigma",
    [
        pytest.param("growth", 2.0, 0.0, id="sharp-growth"),
        pytest.param("growth", 2.0, 0.8, id="smooth-growth"),
        pytest.param("growth", 0.0, 3.0, id="broad-growth"),
        pytest.param("cap", 0.0, 0.0, id="contact-cap"),
        pytest.param("cap", 0.75, 1.5, id="offset-erf-cap"),
    ],
)
def test_added_profile_matches_independent_terraces(
    frozen, reference_fronts, kind, mu, sigma
):
    model = OpticalProfileModel(frozen)
    (state,) = frozen.groups[0].states
    film = state.films["film"]
    tops, weights = reference_fronts
    assert_allclose(film.growth_heights, tops, rtol=0, atol=1e-10)
    assert_allclose(film.growth_weights, weights, rtol=0, atol=1e-12)
    if kind == "growth":
        # Choose the underlying normal, then pass the physical mean and rms
        # of its nonnegative thickness to the public fitting API.
        mean = _positive_mean(mu, sigma)
        second = mu * mean + sigma**2 * ndtr(mu / sigma) if sigma else mean**2
        rms = np.sqrt(max(0.0, second - mean**2))
        model.augment_film("film", extension=mean, extension_roughness=rms)
        density = film.material_density
    else:
        mean, density = 2.5, 0.15
        model.add_layer(
            "cap",
            anchor=("film", "top"),
            material="film",
            thickness=mean,
            offset=mu,
            roughness=sigma,
            electron_density=density,
            volume_fraction=0.4,
        )

    (rendered,) = model.state_profiles()
    edges = rendered.total.boundaries
    dz = edges[:, None] - tops
    if kind == "growth":
        # Integral from the edge to z of P(thickness > z-edge).
        lengths = mean - _positive_mean(mu - np.maximum(dz, 0.0), sigma)
    else:
        # Expected overlap with a box whose two edges have a common Gaussian shift.
        lengths = _positive_mean(dz - mu, sigma) - _positive_mean(dz - mu - mean, sigma)
    expected = density * (lengths @ weights)
    actual = np.r_[0.0, np.cumsum(rendered.extra_rho[1:-1] * np.diff(edges))]
    assert_allclose(actual, expected - expected[0], rtol=1e-8, atol=1e-10)
    assert model.added_areal_density() == pytest.approx(density * mean, rel=1e-8)
    if state.water is not None:
        water = state.water
        onset = water.placement_heights + water.local_edges[0]
        if kind == "growth":
            above_water = np.maximum(edges[:, None] - onset, 0.0)
            excluded = mean - _positive_mean(mu - above_water, sigma)
        else:
            # A cap excludes 40% of its volume only where water is present.
            wet_start = onset - tops - mu
            below = _positive_mean(wet_start, sigma) - _positive_mean(
                wet_start - mean, sigma
            )
            excluded = 0.4 * np.maximum(lengths - below, 0.0)
        expected_water = -water.bulk_rho * (excluded @ weights)
        actual_water = np.r_[
            0.0, np.cumsum(rendered.water_delta_rho[1:-1] * np.diff(edges))
        ]
        assert_allclose(
            actual_water, expected_water - expected_water[0], rtol=1e-8, atol=1e-10
        )
