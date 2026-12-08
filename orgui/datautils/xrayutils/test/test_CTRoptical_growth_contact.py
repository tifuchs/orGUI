"""Regression oracles for attaching added solid to rough, terminated films."""

from functools import cache

import numpy as np
import pytest
from numpy.testing import assert_allclose
from scipy.special import ndtr

from ..CTRdistributions import PoissonProfile
from ..CTRopticalfit import OpticalProfileModel
from ._finite_optical_models import _stack

FILM_LAYERS = 16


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
def reference_fronts(termination):
    """Solve each deterministic dry termination independently of the rough model."""

    @cache
    def front(change):
        flat = _stack(PoissonProfile(0, offset=change), FILM_LAYERS, termination)
        # Isolate the film. The last surviving plane can overlap the substrate.
        flat.uc_bulk.basis[:, 6] = flat.uc_bulk.basis_0[:, 6] = 0
        profile = flat.stratified_optical_profile()
        last = np.flatnonzero(profile.delta[:-1] > 1e-16)[-1]
        return profile.boundaries[last]

    return front


@pytest.fixture(scope="module", params=[False, True], ids=["dry", "attached-water"])
def frozen(surface_law, termination, request):
    crystal = _stack(surface_law, FILM_LAYERS, termination, wet=request.param)
    snapshot = OpticalProfileModel.from_model(crystal).snapshot
    states = snapshot.groups[0].states
    heights = np.array([s.state_id for s in states])
    weights = np.array([s.probability for s in states])
    # These fixtures use a signed Poisson change and a fractional offset in [0, 1).
    mean = surface_law.mean_change + surface_law.offset
    variance = abs(surface_law.mean_change) + surface_law.offset * (
        1 - surface_law.offset
    )
    assert_allclose(weights.sum(), 1.0, atol=1e-12, rtol=0)
    assert_allclose(weights @ heights, mean, atol=1e-8, rtol=0)
    assert_allclose(weights @ (heights - mean) ** 2, variance, atol=1e-7, rtol=0)
    return snapshot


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
    states = frozen.groups[0].states
    material_density = states[0].films["film"].material_density
    if kind == "growth":
        # Choose the underlying normal, then pass the physical mean and rms
        # of its nonnegative thickness to the public fitting API.
        mean = _positive_mean(mu, sigma)
        second = mu * mean + sigma**2 * ndtr(mu / sigma) if sigma else mean**2
        rms = np.sqrt(max(0.0, second - mean**2))
        model.augment_film("film", extension=mean, extension_roughness=rms)
        density = material_density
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

    for state, rendered in zip(states, model.state_profiles(), strict=True):
        if state.state_id == -FILM_LAYERS:
            # The film is exhausted at this height. An edit anchored to it adds nothing.
            assert_allclose(rendered.extra_rho, 0.0)
            assert_allclose(rendered.water_delta_rho, 0.0)
            continue
        top = reference_fronts(state.state_id)
        assert_allclose(state.films["film"].growth_heights, [top], atol=1e-10, rtol=0)
        assert_allclose(state.films["film"].growth_weights, [1.0])
        edges = rendered.total.boundaries
        dz = edges - top
        if kind == "growth":
            lengths = mean - _positive_mean(mu - np.maximum(dz, 0.0), sigma)
        else:
            lengths = _positive_mean(dz - mu, sigma) - _positive_mean(
                dz - mu - mean, sigma
            )
        actual = np.r_[0.0, np.cumsum(rendered.extra_rho[1:-1] * np.diff(edges))]
        assert_allclose(actual, density * (lengths - lengths[0]), rtol=1e-8, atol=1e-10)
        if state.water is not None:
            water = state.water
            (onset,) = water.placement_heights + water.local_edges[0]
            if kind == "growth":
                excluded = mean - _positive_mean(
                    mu - np.maximum(edges - onset, 0.0), sigma
                )
            else:
                start = onset - top - mu
                below = _positive_mean(start, sigma) - _positive_mean(
                    start - mean, sigma
                )
                excluded = 0.4 * np.maximum(lengths - below, 0.0)
            actual_water = np.r_[
                0.0, np.cumsum(rendered.water_delta_rho[1:-1] * np.diff(edges))
            ]
            assert_allclose(
                actual_water,
                -water.bulk_rho * (excluded - excluded[0]),
                rtol=1e-8,
                atol=1e-10,
            )
    surviving = sum(
        state.probability for state in states if state.state_id > -FILM_LAYERS
    )
    assert model.added_areal_density() == pytest.approx(
        density * mean * surviving, rel=1e-8
    )
