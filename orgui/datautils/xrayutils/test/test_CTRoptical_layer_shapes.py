"""Local shape checks in Å before any coverage or propagation weighting."""

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal
from scipy.integrate import quad
from scipy.special import erf, ndtr

from .._CTRoptical_layer_shapes import _resolve_layer
from .._CTRoptical_modifiers import _Box


_FILM = 1.8968534314656043
_CAP = 0.61


def _resolve(**options):
    defaults = dict(
        interface="maxwell",
        offset=0.25,
        interface_width=1.0,
        roughness=2.05,
        electron_density=_CAP,
        film_density=_FILM,
    )
    return _resolve_layer(**{**defaults, **options})


@pytest.mark.parametrize("s, thickness", [(0.0, 4.0), (2.0, 4.0), (3.0, 0.02)])
def test_linked_erf_uses_original_box(s, thickness):
    """The existing shape and grid remain unchanged for omitted inner widths."""
    result = _resolve(
        interface="erf", interface_width=None, roughness=s, thickness=thickness
    )
    old = _Box(7.5, thickness, s)
    new = result.shape(7.25)
    edges = old.edges(0.35)
    assert_array_equal(new.edges(0.35), edges)
    assert_array_equal(new.averages(edges), old.averages(edges))
    assert result.areal_density == _CAP * thickness
    assert result.outer_position == 0.25 + thickness


def test_independent_erf_edges_differ_at_equal_widths():
    """Sharing a displacement and assigning equal independent widths differ."""
    result = _resolve(
        interface="erf", offset=0.0, interface_width=2.0, roughness=2.0, thickness=4.0
    )
    assert_allclose(result.equivalent_thickness, 4.100509083320024, rtol=1.0e-13)
    # This single coarse slab spans both edges.
    assert_allclose(
        result.shape(2.0).averages(np.array([-50.0, 50.0]))[0],
        result.equivalent_thickness / 100.0,
        rtol=1.0e-12,
    )


@pytest.mark.parametrize("w,s", [(0.0, 3.0), (3.0, 0.0), (0.02, 2.0), (2.0, 2.0)])
def test_thin_independent_erf_tail(w, s):
    """An amount constraint can drive the nominal outer midpoint below d."""
    result = _resolve(
        interface="erf", interface_width=w, roughness=s, equivalent_thickness=1.0e-10
    )
    assert result.outer_position < 0.25
    local = result.shape(20.3)
    edges = local.edges(0.5)
    assert_allclose(local.averages(edges) @ np.diff(edges), 1.0e-10, rtol=1.0e-8)


@pytest.mark.parametrize(
    "name,width",
    [
        ("erf", None),
        ("erf", 1.0),
        ("erf", 0.0),
        ("maxwell", 1.0),
        ("maxwell", 0.0),
        ("maxwell", None),
    ],
)
@pytest.mark.parametrize("offset", [-0.5, 0.25])
def test_amount_and_geometry_round_trips(name, width, offset):
    """Changing the independent coordinate preserves the resolved slab density."""
    kw = dict(interface=name, interface_width=width, offset=offset)
    base = _resolve(**kw, thickness=10.4)
    shape = base.shape(17.0)
    edges = np.union1d(shape.edges(0.35), [17.0])
    avg = shape.averages(edges)
    counts = _CAP * avg * np.diff(edges)
    assert avg.min() >= 0.0
    assert avg.max() <= base.maximum_fraction + 1.0e-12
    assert_allclose(counts.sum(), base.areal_density, rtol=1.0e-11)
    assert_allclose(
        counts[edges[1:] <= 17.0].sum(),
        base.below_areal_density,
        rtol=1.0e-10,
        atol=1.0e-14,
    )
    if offset >= 0 and (name == "maxwell" or width == 0):
        assert base.below_areal_density == 0.0
    for size in (
        dict(outer_position=offset + 10.4),
        dict(equivalent_thickness=base.equivalent_thickness),
        dict(areal_density=base.areal_density),
    ):
        result = _resolve(**kw, **size)
        assert_allclose(result.outer_position, offset + 10.4, atol=1.0e-11, rtol=0.0)
        assert_allclose(result.shape(17.0).averages(edges), avg, atol=2.0e-11)


def test_maxwell_independent_quadrature():
    """Check the worked example directly with erf and adaptive quadrature."""
    amount = _resolve(areal_density=6.344)
    assert_allclose(amount.outer_position, 5.746720356866941, rtol=1.0e-11)
    assert_allclose(amount.outer_parameter, 5.7334602200685065, rtol=1.0e-11)
    assert_allclose(
        _resolve(thickness=10.4).areal_density, 9.393193355623769, rtol=1.0e-11
    )
    location = amount.outer_parameter
    s = 2.05
    a = 1.0 / np.sqrt(3.0 - 8.0 / np.pi)

    def _f(x):
        u = max(0.0, x) / a
        return erf(u / np.sqrt(2.0)) - np.sqrt(2.0 / np.pi) * u * np.exp(-0.5 * u * u)

    def _density(x):
        b = (ndtr((location - x) / s) - ndtr((-location - x) / s)) / (
            2.0 * ndtr(location / s) - 1.0
        )
        return (_FILM * (1.0 - _f(x)) + _CAP * _f(x - 0.25)) * b

    edges = np.array([0.0, 0.25, 2.0, 4.0, 7.0, 35.0])
    exact = [
        quad(_density, x, y, epsabs=1.0e-13)[0] for x, y in zip(edges[:-1], edges[1:])
    ]
    assert_allclose(
        _CAP * amount.shape(0.0).averages(edges) * np.diff(edges), exact, rtol=1.0e-11
    )


def test_maxwell_contact_and_feasibility_boundary():
    """At matched contact the limiting envelope is a half-Gaussian."""
    kw = dict(electron_density=_FILM, offset=0.0, roughness=2.0)
    minimum = np.sqrt(2.0 * np.pi)
    height = 2.0 * np.sqrt(2.0 * np.log(2.0))
    for size in (dict(outer_position=height), dict(equivalent_thickness=minimum)):
        result = _resolve(**kw, **size)
        assert_allclose(result.minimum_areal_density, minimum * _FILM, rtol=1.0e-13)
        assert_allclose(result.outer_position, height, rtol=1.0e-12)
        assert_allclose(result.outer_parameter, 0.0, atol=1.0e-6)
        assert_allclose(
            result.shape(0.0).averages(np.array([-1.0, 0.0, 1.0e-6])),
            [0.0, 1.0],
            atol=1.0e-12,
        )
    with pytest.raises(ValueError, match="minimum"):
        _resolve(**kw, outer_position=height - 0.1)
    with pytest.raises(ValueError, match="minimum"):
        _resolve(**kw, equivalent_thickness=minimum - 0.1)


@pytest.mark.parametrize("offset", [-0.5, 0.0, 0.25])
def test_maxwell_total_density_and_slope_match_at_film_boundary(offset):
    """The added step exactly cancels the uniform film step for diffuse widths."""
    layer = _resolve(offset=offset, thickness=10.4).shape(0.0)

    def total(x):
        x = np.asarray(x)
        return _FILM * (x < 0.0) + _CAP * layer._values(x)

    # One-sided differences check both the jump and the derivative. The
    # shifted rise has a nonzero contact slope for negative offsets.
    h = 1.0e-5
    samples = total(np.arange(-2, 3) * h)
    left, right = samples[:3], samples[2:]
    a = 1.0 / np.sqrt(3.0 - 8.0 / np.pi)
    u = max(-offset, 0.0) / a
    slope = _CAP * np.sqrt(2.0 / np.pi) * u**2 * np.exp(-0.5 * u**2) / a
    assert_allclose((left @ [1, -4, 3]) / (2 * h), slope, atol=1e-9)
    assert_allclose((right @ [-3, 4, -1]) / (2 * h), slope, atol=1e-9)


def test_zero_span_and_empty_layers():
    """A zero nominal span differs from zero material for diffuse edges."""
    assert _resolve(interface="erf", thickness=0.0).areal_density > 0.0
    assert _resolve(areal_density=0.0).empty
    assert _resolve(equivalent_thickness=0.0).empty
    assert _resolve(thickness=10.0, electron_density=0.0).empty
    # Linked wet boxes may displace water even at zero electron count.
    mask = _resolve(
        interface="erf",
        interface_width=None,
        thickness=1.0,
        electron_density=0.0,
    )
    assert mask.areal_density == 0.0
    assert not mask.empty
    with pytest.raises(ValueError, match="electron_density"):
        _resolve(areal_density=0.1, electron_density=0.0)


def test_maxwell_sharp_edges_with_negative_offset():
    """The material below the local anchor contributes to the minimum."""
    kw = dict(interface_width=0.0, offset=-2.0, roughness=0.0)
    result = _resolve(**kw, equivalent_thickness=3.0)
    assert_allclose(result.outer_position, 1.0)
    assert_allclose(result.minimum_areal_density, 2.0 * _CAP)
    assert_allclose(result.shape(0.0).averages(np.array([-4.0, 0.0, 4.0])), [0.5, 0.25])
    with pytest.raises(ValueError, match="minimum"):
        _resolve(**kw, equivalent_thickness=1.0)


def test_sharp_maxwell_at_positive_offset():
    """A positive decimal offset can lose precision when recovering the span."""
    layer = _resolve(interface_width=0.0, roughness=0.0, equivalent_thickness=0.1)
    assert_allclose(layer.outer_position, 0.35)
    assert_allclose(layer.equivalent_thickness, 0.1)


def test_absolute_grid_preserves_near_coincident_substrate_edges():
    """Distinct substrate boundaries can coincide in the local layer frame."""
    layer = _resolve(equivalent_thickness=10.4).shape(100.0)
    edges = np.array([1.0, np.nextafter(1.0, 2.0), 100.0, 160.0])
    with np.errstate(divide="raise", invalid="raise"):
        values = layer.averages(edges)
    assert_array_equal(values[:2], [0.0, 0.0])
    assert_allclose(values @ np.diff(edges), 10.4, rtol=1.0e-12)
