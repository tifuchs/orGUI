"""Local optical layer shapes. Lengths are in Å, density in e/Å³, amount in e/Å².

The calculations here precede any weighting by area. The positive coordinate
points out of the film, with the selected anchor at zero. Only rendering
shifts the resulting solution to a particular terrace.
"""

from dataclasses import dataclass, replace
from functools import lru_cache

import numpy as np
from scipy.optimize import brentq
from scipy.special import gammainc, gammaincc, ndtr

from ._CTRslabs import _slab_quadrature


_MAXWELL_STD = np.sqrt(3.0 - 8.0 / np.pi)
_HALF_HEIGHT = np.sqrt(2.0 * np.log(2.0))


def _envelope(x, location, sigma):
    """Reflected Gaussian outer gate on x >= 0, including its L -> 0 limit."""
    if not sigma:
        return x < location
    u = location / sigma
    if u < 1.0e-3:
        # Expand the ratio before subtracting near-equal CDFs.
        v = (np.minimum(x / sigma, 40.0)) ** 2
        return np.exp(-0.5 * v) * (
            1.0 + u**2 * v * (1.0 / 6.0 + u**2 * (v / 120.0 - 1.0 / 45.0))
        )
    return (ndtr((location - x) / sigma) - ndtr((-location - x) / sigma)) / (
        2.0 * ndtr(u) - 1.0
    )


def _outer_location(height, sigma):
    """Invert the outer half-height H for the Maxwell gate parameter L."""
    lower = _HALF_HEIGHT * sigma
    if height < lower:
        raise ValueError(
            f"Maxwell outer_position {height:g} Å is below the minimum {lower:g} Å"
        )
    if height == lower:
        return 0.0
    if height >= 9 * sigma:
        return height
    return brentq(lambda loc: _envelope(height, loc, sigma) - 0.5, 0.0, height)


def _outer_height(location, sigma):
    if location >= 9 * sigma:
        return location
    if not location:
        return _HALF_HEIGHT * sigma
    return brentq(
        lambda x: _envelope(x, location, sigma) - 0.5,
        location,
        location + 2.0 * sigma,
    )


class _SlabAverages:
    """Conservative quadrature for shapes with known local transition bands."""

    def edges(self, step):
        """Return absolute interfaces in Å, preserving sharp local jumps."""
        from ._CTRoptical_modifiers import _mesh

        parts = []
        for lo, hi, scale in self._transitions():
            if scale:
                parts.append(
                    _mesh(self.anchor + lo, self.anchor + hi, min(step, scale / 3.0))
                )
            else:
                parts.append([self.anchor + lo])
        return np.unique(np.concatenate(parts))

    def _knots(self):
        # Split at all discontinuities and integrate at most one scale per
        # Gauss panel in each transition. Long uniform intervals cost one panel.
        parts = []
        for lo, hi, scale in self._transitions():
            n = int(np.ceil((hi - lo) / scale)) if scale else 0
            parts.append(np.linspace(lo, hi, n + 1))
        return np.unique(np.concatenate(parts))

    def _means(self, local_edges):
        x, weights = _slab_quadrature(local_edges)
        return self._values(x) @ weights

    def averages(self, edges):
        """Return added density divided by nominal density, averaged per slab."""
        edges = np.asarray(edges)
        # The renderer supplies a resolved union mesh. Also support arbitrary
        # user slabs which may straddle a sharp edge or an entire transition.
        # Subtracting a distant anchor before differencing can collapse
        # distinct, near-coincident film boundaries onto one coordinate.
        cuts = self.anchor + self._knots()
        cuts = cuts[(cuts > edges[0]) & (cuts < edges[-1])]
        grid = np.union1d(edges, cuts)
        area = self._means(grid - self.anchor) * np.diff(grid)
        indices = np.searchsorted(grid, edges[:-1])
        return np.add.reduceat(area, indices) / np.diff(edges)

    def _integrals(self):
        """Total and below-anchor equivalent thickness in Å."""
        edges = np.union1d(self._knots(), [0.0])
        area = self._means(edges) * np.diff(edges)
        return float(area.sum()), float(area[edges[1:] <= 0.0].sum())


@dataclass(frozen=True)
class _LayerShape(_SlabAverages):
    """Unit-density independent erf or Maxwell layer on a local terrace."""

    offset: float
    width: float  # Gaussian sigma or Maxwell scale a (Å)
    location: float  # H for erf, L for Maxwell (Å)
    roughness: float
    film_ratio: float | None = None  # f/c, only used for Maxwell
    anchor: float = 0.0

    def _values(self, x):
        d, w, loc, s = self.offset, self.width, self.location, self.roughness
        if self.film_ratio is None:
            rise = ndtr((x - d) / w) if w else (x >= d)
            fall = ndtr((loc - x) / s) if s else (x < loc)
            return rise * fall
        contact = _maxwell_contact(x, d, w, self.film_ratio)
        outer = _envelope(np.maximum(x, 0.0), loc, s)
        return np.where(x < 0, contact, contact * outer)

    def _transitions(self):
        """Return (minimum x, maximum x, scale) for each nonuniform region."""
        d, w, loc, s = self.offset, self.width, self.location, self.roughness
        if self.film_ratio is None:
            # A tiny fixed amount can require crossed Gaussian midpoints.
            # Extend both tail windows to cover their remaining overlap.
            extent = 9 + max(d - loc, 0.0) / np.hypot(w, s)
            yield d - extent * w, d + extent * w, w
        else:
            extent = 9
            yield 0.0, extent * w, w
            yield d, d + extent * w, w
        yield loc - extent * s, loc + extent * s, s


def _maxwell_contact(x, d, w, film_ratio):
    """Local addition per nominal cap density before the outer envelope."""
    if not w:
        return x >= d
    # F(x) and 1-F(x) are gamma tails. Evaluating each directly avoids
    # cancellation near onset or at very low cap density.
    rise = gammainc(1.5, 0.5 * (np.maximum(x - d, 0.0) / w) ** 2)
    fill = gammaincc(1.5, 0.5 * (np.maximum(x, 0.0) / w) ** 2)
    return np.where(x < 0, rise, film_ratio * fill + rise)


@dataclass(frozen=True)
class _ResolvedLayer:
    """Local shape and derived amounts before the coverage weight is applied."""

    outer_position: float | None = None
    outer_parameter: float | None = None
    areal_density: float = 0.0
    equivalent_thickness: float | None = 0.0
    below_areal_density: float = 0.0
    minimum_areal_density: float = 0.0
    minimum_outer_position: float | None = None
    maximum_fraction: float = 0.0
    _local: object = None

    @property
    def empty(self):
        """Whether the layer has no footprint, including for wet fits."""
        return self._local is None

    def shape(self, anchor_z):
        """Place this shape at an absolute anchor height in Å."""
        from ._CTRoptical_modifiers import _Box

        if self.empty:
            raise ValueError("An empty layer has no shape")
        if isinstance(self._local, _Box):
            return _Box(anchor_z + self._local.a, self._local.t, self._local.sigma)
        return replace(self._local, anchor=anchor_z)


def _erf(d, w, s, c, height, span, target):
    """Resolve the equivalent thickness or outer position of an erf layer."""
    from ._CTRoptical_modifiers import _Box, _log_loss

    if w is None or (not w and not s):
        # Linked edges retain the exact original profile and basis. Keep the
        # supplied span even when offset + span would lose significant digits.
        if target is not None:
            span = target
            height = d + span
        if span < 0.0 and w is None:
            raise ValueError(f"outer_position {height:g} Å is below offset {d:g} Å")
        if span <= 0.0:
            return _ResolvedLayer(outer_position=height, minimum_outer_position=d)
        shape = _Box(d, span, s)
        lower = min(0.0, d - 9 * s)
        below = -lower * shape.averages(np.array([lower, 0.0]))[0] if lower else 0.0
        return _ResolvedLayer(
            height,
            height,
            c * span,
            span,
            c * below,
            minimum_outer_position=d,
            maximum_fraction=1.0,
            _local=shape,
        )

    # The product of two independent CDFs integrates to E[(D+U Z)_+].
    u = np.hypot(w, s)
    if target is None:
        # Beyond forty widths the integrated overlap is below double
        # precision. Do not construct an unbounded mesh for crossed edges.
        if span <= -40 * u:
            return _ResolvedLayer(outer_position=height)
        target = float(u * np.exp(_log_loss(span / u))) if span < 9 * u else span
    else:
        span = target
        if target < 9 * u:
            log_target = np.log(target) - np.log(u)
            span = u * brentq(lambda k: _log_loss(k) - log_target, -64.0, 10.0)
        height = d + span
    shape = _LayerShape(d, w, height, s)
    _, below = shape._integrals()
    return _ResolvedLayer(
        height,
        height,
        c * target,
        target,
        c * below,
        maximum_fraction=1.0,
        _local=shape,
    )


def _maxwell(d, w, s, c, film_density, height, target):
    """Solve the one-sided transition for a local film of density f."""
    if film_density is None or not np.isfinite(film_density) or film_density < 0:
        raise ValueError("Maxwell interface requires a nonnegative film density")
    if not c:
        return _ResolvedLayer()
    a = (s if w is None else w) / _MAXWELL_STD
    ratio = film_density / c
    base = _LayerShape(d, a, 0.0, s, ratio)
    minimum, below = base._integrals()
    if target is None:
        location = _outer_location(height, s)
    else:
        if target < minimum and not np.isclose(target, minimum, rtol=1.0e-13, atol=0.0):
            raise ValueError(
                f"Maxwell equivalent_thickness {target:g} Å ({target * c:g} e/Å²) "
                f"is below the minimum {minimum:g} Å ({minimum * c:g} e/Å²)"
            )
        if target <= minimum:
            location = 0.0
        elif not a and not s:
            # Exact sharp box. Avoid a bracketing failure when adding
            # offset and subtracting it again rounds the area down.
            location = d + target
        else:

            def residual(loc):
                return replace(base, location=loc)._integrals()[0] - target

            upper = target + max(d, 0.0) + 2.0 * a + 9.0 * s
            location = brentq(residual, 0.0, upper, xtol=1.0e-14)
        height = _outer_height(location, s)
    shape = replace(base, location=location)
    amount, _ = shape._integrals()
    # F(x-d) <= F(x) for d >= 0. For a negative offset use a conservative
    # upper bound on the overlapping contributions for wet layer masks.
    peak = 1.0 if not a else (max(1.0, ratio) if d >= 0.0 else 1.0 + ratio)
    return _ResolvedLayer(
        height,
        location,
        c * amount,
        amount,
        c * below,
        c * minimum,
        _HALF_HEIGHT * s,
        peak if amount else 0.0,
        shape if amount else None,
    )


@lru_cache(maxsize=256)
def _resolve_layer(
    *,
    interface,
    offset,
    interface_width,
    roughness,
    electron_density,
    film_density,
    thickness=None,
    equivalent_thickness=None,
    areal_density=None,
    outer_position=None,
):
    """Resolve one *local* layer in Å and e/Å², independent of terrace height.

    Geometry fixes the half-height of the outer envelope. Amount fixes the
    integral of the added density. Only one of the four size inputs is active.
    """
    if interface not in ("erf", "maxwell"):
        raise ValueError("interface must be 'erf' or 'maxwell'")
    sizes = (thickness, equivalent_thickness, areal_density, outer_position)
    if sum(value is not None for value in sizes) != 1:
        raise ValueError(
            "Supply exactly one of thickness, outer_position, equivalent_thickness "
            "or areal_density"
        )
    for name, value in (
        ("offset", offset),
        ("roughness", roughness),
        ("interface_width", interface_width),
        ("electron_density", electron_density),
        ("thickness", thickness),
        ("equivalent_thickness", equivalent_thickness),
        ("areal_density", areal_density),
        ("outer_position", outer_position),
    ):
        if value is not None and (
            not np.isfinite(value)
            or (value < 0 and name not in ("offset", "outer_position"))
        ):
            raise ValueError(f"{name} outside its physical range")

    target = equivalent_thickness
    if areal_density is not None:
        if areal_density and not electron_density:
            raise ValueError(
                "Positive areal_density requires positive electron_density"
            )
        target = areal_density / electron_density if areal_density else 0.0
    if target == 0:
        return _ResolvedLayer()
    if thickness is not None:
        outer_position = offset + thickness
    elif outer_position is not None:
        thickness = outer_position - offset

    if interface == "erf":
        return _erf(
            offset,
            interface_width,
            roughness,
            electron_density,
            outer_position,
            thickness,
            target,
        )
    return _maxwell(
        offset,
        interface_width,
        roughness,
        electron_density,
        film_density,
        outer_position,
        target,
    )
