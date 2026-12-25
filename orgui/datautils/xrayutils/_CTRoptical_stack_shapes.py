"""Local, complementary optical contacts on a single terrace.

All heights and RMS widths are in Å. A shared transition with probability P
splits the incoming fraction R into R(1-P) for the current layer and RP for
everything above it. This remains a partition even when adjacent CDFs cross.
An independent contact starts a fresh chain on its parent's resolved edge.
"""

from dataclasses import dataclass, replace
from functools import lru_cache

import numpy as np
from scipy.optimize import brentq
from scipy.special import expit, ndtr

from ._CTRoptical_layer_shapes import (
    _HALF_HEIGHT,
    _MAXWELL_STD,
    _ResolvedLayer,
    _SlabAverages,
    _envelope,
    _maxwell_contact,
    _outer_location,
    _resolve_layer,
)


_LOGISTIC_SCALE = np.sqrt(3.0) / np.pi
_TANH_HALF_HEIGHT = 2 * _LOGISTIC_SCALE * np.arcsinh(1.0)


@dataclass(frozen=True)
class _Gate:
    """Interface midpoint parameter L, RMS width and optional reflecting plane."""

    center: float
    sigma: float
    law: str
    mirror: float | None = None

    def _band(self):
        radius = (23.0 if self.law == "tanh" else 9.0) * self.sigma
        return self.center - radius, self.center + radius, self.sigma

    def _relative_to(self, height):
        plane = None if self.mirror is None else self.mirror - height
        return replace(self, center=self.center - height, mirror=plane)

    def _fraction(self, x, upper):
        if not self.sigma:
            return x >= self.center if upper else x < self.center
        if self.mirror is None:
            u = (x - self.center if upper else self.center - x) / self.sigma
            return expit(u / _LOGISTIC_SCALE) if self.law == "tanh" else ndtr(u)

        # A Maxwell contact requires unit survival and zero slope at the
        # original film top. The reflected gate applies to both partners.
        height = np.maximum(0.0, x - self.mirror)
        loc = self.center - self.mirror
        if self.law == "erf":
            below = _envelope(height, loc, self.sigma)
            # Near L=0 the normalized CDF difference can exceed its value
            # at the reflecting plane by roundoff. Enforce that single
            # gate's boundary condition before taking either fraction.
            below = np.where(height == 0.0, 1.0, np.minimum(below, 1.0))
            return 1.0 - below if upper else below
        # Reflected tanh survival is cosh²(L/2t) / [cosh²(L/2t)+sinh²(x/2t)].
        # Rescale numerator and denominator together to avoid overflow.
        t = self.sigma * _LOGISTIC_SCALE
        m = np.maximum(loc, height)
        b = np.exp((loc - m) / t) * (1.0 + np.exp(-loc / t)) ** 2
        a = np.exp((height - m) / t) * np.expm1(-height / t) ** 2
        return (a if upper else b) / (a + b)


@dataclass(frozen=True)
class _StackShape(_SlabAverages):
    """Occupancy in coordinates relative to this layer's own anchor."""

    passed: tuple[_Gate, ...]
    outer: _Gate | None
    contact: tuple | None = None  # Maxwell offset, scale and f/c
    anchor: float = 0.0

    def _transitions(self):
        if self.contact is not None:
            d, a, _ = self.contact
            yield 0.0, 9.0 * a, a
            yield d, d + 9.0 * a, a
        for gate in self.passed:
            if gate.mirror is not None:
                yield gate.mirror, gate.mirror, 0.0
            yield gate._band()
        if self.outer is not None:
            yield self.outer._band()

    def _values(self, x):
        if self.contact is None:
            fraction = np.ones_like(x)
            for gate in self.passed:
                fraction *= gate._fraction(x, True)
        else:
            fraction = _maxwell_contact(x, *self.contact)
        if self.outer is None:
            return fraction
        return fraction * self.outer._fraction(x, False)


def _stack_ambient(solution, anchor_z):
    """Return the water continuation at the last layer's absolute anchor (Å)."""
    local = solution._local
    return _StackShape(local.passed + (local.outer,), None, anchor=anchor_z)


def _resolve_stack(layers, film_density, *, outer_interface=None):
    """Resolve local shapes from bottom to top, before any footprint weighting.

    Each input is a layer parameter mapping in Å, e/Å³ and e/Å². Supplied
    film density is the crystalline bulk density in e/Å³. The optional
    outer interface gives the shared water transition.
    """
    key = tuple(tuple(sorted(layer.items())) for layer in layers)
    return _cached_stack(key, film_density, outer_interface)


@lru_cache(maxsize=256)
def _cached_stack(key, film_density, outer_interface):
    layers = [dict(items) for items in key]
    last = layers[-1]
    if (
        len(key) > 1
        and not outer_interface
        and (last.get("areal_density") == 0 or last.get("equivalent_thickness") == 0)
    ):
        # A disabled last layer no longer changes its parent's free surface.
        return (*_cached_stack(key[:-1], film_density, None), _ResolvedLayer())
    result = []
    passed = ()
    for i, layer in enumerate(layers):
        if layer.pop("share_interface", i > 0) is False:
            passed = ()
        layer.setdefault("interface_width", None)
        law = outer_interface
        if i + 1 < len(layers):
            child = layers[i + 1]
            law = child["interface"] if child.get("share_interface", True) else None
        if law not in (None, "erf", "tanh"):
            raise ValueError("Shared contacts require 'erf' or 'tanh'")
        if not passed and law is None and layer["interface"] != "tanh":
            # Keep the original displaced Gaussian box and Maxwell solutions
            # exactly when an independent upper layer leaves this edge alone.
            solution = _resolve_layer(film_density=film_density, **layer)
        else:
            solution = _resolve_member(layer, film_density, passed, law or "erf")
        result.append(solution)
        if solution.empty:
            if i + 1 < len(layers) or outer_interface is not None:
                raise ValueError("Cannot anchor a layer or water to an empty layer")
        elif law is not None:
            shape = solution._local
            passed = tuple(
                gate._relative_to(solution.outer_position)
                for gate in (*shape.passed, shape.outer)
            )
    return tuple(result)


def _resolve_member(layer, film_density, passed, law):
    """Invert only the current outer gate, leaving earlier inventories fixed."""
    d, s = layer["offset"], layer["roughness"]
    c, inner = layer["electron_density"], layer["interface"]
    w = layer["interface_width"]
    w = s if w is None else w
    target = layer.get("equivalent_thickness")
    amount = layer.get("areal_density")
    if amount is not None:
        if amount and not c:
            raise ValueError(
                "Positive areal_density requires positive electron_density"
            )
        target = amount / c if amount else 0.0
    if target == 0:
        return _ResolvedLayer()
    contact = minimum_height = mirror = None
    peak = 1.0
    if inner == "maxwell":
        if passed or film_density is None or film_density < 0:
            raise ValueError("Maxwell requires a named film top")
        if not c:
            return _ResolvedLayer()
        ratio = film_density / c
        contact = (d, w / _MAXWELL_STD, ratio)
        mirror = 0.0
        minimum_height = s * (_HALF_HEIGHT if law == "erf" else _TANH_HALF_HEIGHT)
        if w:
            peak = max(1.0, ratio) if d >= 0.0 else 1.0 + ratio
    elif passed:
        # Adjacent physical interfaces may coincide but cannot swap order.
        # For diffuse contacts H=0 can still carry nonzero material.
        minimum_height = 0.0
    else:
        passed = (_Gate(d, w, inner),)

    def shape(height):
        loc = height
        if minimum_height is not None and height < minimum_height:
            raise ValueError(
                f"{inner} outer_position {height:g} Å is below the minimum "
                f"{minimum_height:g} Å"
            )
        if contact is not None:
            if height == minimum_height:
                loc = 0.0
            elif law == "erf":
                loc = _outer_location(height, s)
            elif height < 23 * s:
                scale = 2 * _LOGISTIC_SCALE * s
                # Set sinh(H/2t) = cosh(L/2t) at half-height.
                loc = scale * np.arccosh(max(1.0, np.sinh(height / scale)))
        return _StackShape(passed, _Gate(loc, s, law, mirror), contact)

    minimum = 0.0
    if minimum_height is not None:
        minimum = shape(minimum_height)._integrals()[0]
    if target is None:
        height = layer.get("outer_position")
        if height is None:
            height = d + layer["thickness"]
        if minimum_height is not None and np.isclose(
            height, minimum_height, atol=0, rtol=4 * np.finfo(float).eps
        ):
            # Equivalent expressions for the limiting height can differ
            # by a few ulps. Use the actual L=0 limit on that boundary.
            height = minimum_height
    elif target < minimum * (1.0 - 1e-13):
        raise ValueError(
            f"{inner} equivalent_thickness {target:g} Å ({target * c:g} e/Å²) "
            f"is below the minimum {minimum:g} Å ({minimum * c:g} e/Å²)"
        )
    elif target <= minimum:
        height = minimum_height
    else:
        # Bracket beyond the whole incoming transition and the moving gate.
        # Crossed nominal midpoints are allowed for very small deposits.
        bands = list(_StackShape(passed, None, contact)._transitions())
        low = minimum_height
        if low is None:
            low = min(lo for lo, _, _ in bands) - 23 * s - 1.0
        high = max(0.0, *(hi for _, hi, _ in bands)) + 23 * s + target + 1.0
        height = brentq(
            lambda h: shape(h)._integrals()[0] - target, low, high, xtol=1.0e-14
        )
    local = shape(height)
    total, below = local._integrals()
    return _ResolvedLayer(
        outer_position=height,
        outer_parameter=local.outer.center,
        areal_density=c * total,
        equivalent_thickness=total,
        below_areal_density=c * below,
        minimum_areal_density=c * minimum,
        minimum_outer_position=minimum_height,
        maximum_fraction=peak if total else 0.0,
        _local=local if total else None,
    )
