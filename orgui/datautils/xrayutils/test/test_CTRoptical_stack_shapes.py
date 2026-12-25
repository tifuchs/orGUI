"""Local shared layer profiles, independent of terrace and domain weights."""

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal
from scipy.special import ndtr

from .._CTRoptical_layer_shapes import _resolve_layer
from .._CTRoptical_stack_shapes import _resolve_stack, _stack_ambient


def _layer(interface="erf", thickness=10.0, roughness=1.0, **changes):
    row = dict(
        interface=interface,
        offset=0.0,
        interface_width=0.0,
        roughness=roughness,
        thickness=thickness,
        electron_density=1.0,
    )
    return row | changes


def _child(*args, **kwargs):
    row = _layer(*args, **kwargs)
    row.pop("interface_width")
    return dict(row, share_interface=True)


@pytest.mark.parametrize("kind", ["tanh", "erf"])
def test_same_transition_for_both_sides(kind):
    """Local contacts use the same parent RMS width, even on a translated grid."""
    lower, upper = _resolve_stack(
        [_layer(roughness=1.65), _child(kind, roughness=0.0)], 1.0
    )
    x = np.arange(-8.0, 8.0, 0.125)
    grid = x + 23.45
    a = lower.shape(13.45).averages(grid)
    b = upper.shape(23.45).averages(grid)
    assert_allclose(a + b, 1.0, atol=1e-13, rtol=0.0)
    if kind == "tanh":
        t = 1.65 * np.sqrt(3) / np.pi
        primitive = t * np.logaddexp(x / t, 0.0)
    else:
        primitive = x * ndtr(x / 1.65)
        primitive += 1.65 * np.exp(-0.5 * (x / 1.65) ** 2) / np.sqrt(2 * np.pi)
    assert_allclose(b, np.diff(primitive) / np.diff(x), atol=1e-13, rtol=0.0)


@pytest.mark.parametrize("root", ["erf", "maxwell"])
@pytest.mark.parametrize("law", ["erf", "tanh"])
def test_overlapping_layers_and_water_are_a_partition(root, law):
    """Crossing adjacent CDFs must not cause negative fill or buried liquid."""
    specs = [
        _layer(root, 5.0, 4.0, interface_width=0 if root == "erf" else 0.8),
        _child(law, 0.5, 0.1),
        _child("tanh", 0.2, 2.5),
    ]
    layers = _resolve_stack(specs, 1.0, outer_interface=law)
    anchors = [25.0, 30.0, 30.5]
    shapes = [r.shape(z) for r, z in zip(layers, anchors, strict=True)]
    shapes.append(_stack_ambient(layers[-1], anchors[-1]))
    edges = np.union1d(np.linspace(0.0, 250, 400), [25.0])
    means = np.array([s.averages(edges) for s in shapes])
    assert means.min() >= 0.0
    assert_allclose(means.sum(axis=0), edges[:-1] >= 25.0, rtol=0, atol=1e-12)
    assert_allclose(
        means[:-1] @ np.diff(edges),
        [r.areal_density for r in layers],
        atol=1e-12,
        rtol=0,
    )


@pytest.mark.parametrize("root", ["maxwell", "erf", "tanh"])
@pytest.mark.parametrize("law", ["erf", "tanh"])
def test_amount_round_trip_with_two_shared_contacts(root, law):
    """The inverse must include all inherited fractions below a shared gate."""
    specs = [
        _layer(root, 3.0, 2.0, electron_density=0.4, interface_width=1.0),
        _child(law, 1.2, 0.8, electron_density=0.7),
        _child("tanh", 4.0, 1.0, electron_density=0.95),
    ]
    expected = _resolve_stack(specs, 1.8)
    for spec, result in zip(specs, expected, strict=True):
        del spec["thickness"]
        spec["areal_density"] = result.areal_density
    inverse = _resolve_stack(specs, 1.8)
    for a, b in zip(inverse, expected, strict=True):
        assert_allclose(a.outer_position, b.outer_position, atol=1e-11, rtol=0)
        assert_allclose(a.below_areal_density, b.below_areal_density, atol=1e-12)


@pytest.mark.parametrize("sigma", [0.0, 0.1, 2.3])
def test_reflected_maxwell_tanh_minimum(sigma):
    """At L=0 the normalized survival reduces to sech²(x/2t)."""
    t = sigma * np.sqrt(3) / np.pi
    height = 2 * t * np.arcsinh(1.0)
    root = _layer("maxwell", height, sigma, interface_width=0.5)
    if not sigma:
        root["thickness"] = 1.25
    (result,) = _resolve_stack([root], 1.0, outer_interface="tanh")
    assert_allclose(result.minimum_areal_density, 2 * t, atol=1e-13)
    assert_allclose(result.equivalent_thickness, 2 * t if sigma else 1.25, atol=1e-13)
    if sigma:
        del root["thickness"]
        with pytest.raises(ValueError, match="minimum"):
            _resolve_stack([root | {"areal_density": t}], 1.0, outer_interface="tanh")


def test_small_positive_amount_below_ordered_center_minimum():
    """Diffuse coincident gates have positive overlap even for zero span."""
    lower = _layer()
    upper = _child("tanh", 0.0, 1.0)
    _, result = _resolve_stack([lower, upper], 1.0)
    assert result.areal_density == result.minimum_areal_density > 0.0
    del upper["thickness"]
    upper["equivalent_thickness"] = 0.1 * result.equivalent_thickness
    with pytest.raises(ValueError, match="minimum"):
        _resolve_stack([lower, upper], 1.0)


def test_disabled_child_restores_original_box():
    """A zero amount removes the shared gate and restores the linked box."""
    lower = _layer(interface_width=None)
    upper = _child("tanh", None, areal_density=0.0)
    a, b = _resolve_stack([lower, upper], 1.0)
    assert b.empty
    original = _resolve_layer(film_density=1.0, **lower)
    edges = original.shape(5.0).edges(0.2)
    assert_array_equal(
        a.shape(5.0).averages(edges), original.shape(5.0).averages(edges)
    )


def test_independent_tanh_uses_its_own_offset_and_width():
    """Analytic logistic integral from minus infinity to a sharp outer edge."""
    layer = _layer(
        "tanh", 0.4, 0.0, offset=-0.1, interface_width=1.6, share_interface=False
    )
    (result,) = _resolve_stack([layer], None)
    t = 1.6 * np.sqrt(3) / np.pi
    assert_allclose(result.outer_position, 0.3)
    assert_allclose(result.equivalent_thickness, t * np.logaddexp(0.0, 0.4 / t))
    assert_allclose(result.below_areal_density, t * np.logaddexp(0.0, 0.1 / t))


def test_reflected_erf_never_sends_water_below_the_crystal():
    """Avoid a roundoff-sized residual at the origin just above the limit."""
    height = np.sqrt(2 * np.log(2)) + 1e-6
    root = _layer("maxwell", height, 1.0, interface_width=0.5)
    (result,) = _resolve_stack([root], 1.0, outer_interface="erf")
    water = _stack_ambient(result, 0.0)
    edges = np.array([-4.0, -0.5, 0.0, 1.0e-10, 1.0e-8])
    values = water.averages(edges)
    assert_array_equal(values[:2], 0.0)
    assert np.all(values >= 0)
