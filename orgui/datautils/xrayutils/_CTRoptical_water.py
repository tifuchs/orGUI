"""Frozen one-dimensional liquid reference for optical-profile fitting.

The tanh reference smooths the water density while preserving each crystalline
density jump. At coincident solid and liquid interfaces the native analytic
DWBA interface factor smooths the combined contrast and can predict a
different baseline reflectivity.
"""

import copy
from dataclasses import dataclass

import numpy as np
from scipy.special import expit, ndtr

from .CTRoptics import StratifiedProfile
from ._CTRincoherent_dwba import _regrid_model
from ._CTRwater import _excess, _integration_breaks, _parameters, _step_density_function
from ._CTRwater_analytic import _AnalyticWaterReference
from ._CTRwater_dwba import _scale


def _readonly(a):
    a = np.ascontiguousarray(a, dtype=float)
    a.setflags(write=False)
    return a


@dataclass(frozen=True)
class FrozenWater:
    """Water reference on the solver grid and in an unweighted local liquid column.

    Lengths are Å. The two optical columns are delta and beta. Number-density
    times ten gives the actual electrons in liquid or adsorbed water in e/Å³.
    Bulk quantities and local columns describe a fully occupied liquid column.
    """

    reference_kind: str
    attached_film: str | None
    delta_beta: np.ndarray
    rho: np.ndarray
    bulk_delta_beta: np.ndarray
    bulk_rho: float
    placement_heights: np.ndarray
    probabilities: np.ndarray
    local_edges: np.ndarray
    local_values: np.ndarray
    growth_placements: tuple = ()

    def placement_index(self, height):
        """Return the native water placement index for a solid top at height (Å)."""
        if len(self.placement_heights) == 1:
            return 0
        indices = {
            index for top, index in self.growth_placements
            if np.isclose(height, top, rtol=1e-10, atol=1e-8)
        }
        if len(indices) > 1:
            raise ValueError(f"No unique water placement for film height {height:g} Å")
        if indices:
            return indices.pop()
        matches = np.flatnonzero(
            np.isclose(height, self.placement_heights, rtol=1e-10, atol=1e-8)
        )
        if len(matches) != 1:
            raise ValueError(f"No unique water placement for film height {height:g} Å")
        return int(matches[0])

    def column(self, height):
        """Return absolute interfaces (Å), delta/beta, and true e/Å³ for one terrace."""
        return self.column_at(self.placement_index(height))

    def column_at(self, placement):
        """Return the liquid interfaces and material for a native placement index."""
        return (
            self.local_edges + self.placement_heights[placement],
            self.local_values[:, :2],
            self.local_values[:, 2],
        )


def _merge_edges(original, extra):
    """Keep original solid interfaces exactly and eliminate roundoff doublets."""
    extra = np.asarray(extra)
    index = np.searchsorted(original, extra)
    lower = original[np.maximum(index - 1, 0)]
    upper = original[np.minimum(index, len(original) - 1)]
    tol = 16 * np.spacing(np.maximum(1.0, np.abs(extra)))
    extra = extra[(np.abs(extra - lower) > tol) & (np.abs(extra - upper) > tol)]
    extra = np.unique(extra)
    if len(extra):
        extra = extra[
            np.r_[
                True,
                np.diff(extra) > 16 * np.spacing(np.maximum(1.0, np.abs(extra[1:]))),
            ]
        ]
    return np.union1d(original, extra)


def _column(water, kind, bulk, step):
    """Compute local cell means once; outer media retain their exact asymptotes."""
    local = copy.copy(water)
    local.pos_absolute = 0.0
    local._placements = None
    onset = local.reference_position
    if kind == "sharp":
        return _readonly([onset]), _readonly([np.zeros(3), bulk])
    z0, _, sigma, _, adsorption = _parameters(local)
    if kind == "tanh":
        radius = 18 * np.sqrt(12) * sigma / np.pi
        lo, hi = onset - radius, onset + radius
        features = [onset]
    else:
        lo, hi = local.transition_extent()
        features = _integration_breaks(local, lo, hi)
    # Resolve narrow onsets even when smaller than the requested maximum step.
    edges = _merge_edges(
        np.array([lo, hi]),
        np.r_[
            np.linspace(lo, hi, max(2, int(np.ceil((hi - lo) / step)) + 1)), features
        ],
    )
    nodes, quadrature = np.polynomial.legendre.leggauss(8)
    mids, half = (edges[:-1] + edges[1:]) / 2, np.diff(edges) / 2
    z = mids[:, None] + half[:, None] * nodes
    if kind == "tanh":
        fill = expit(np.pi * (z - onset) / (np.sqrt(3) * sigma))
        values = (fill @ (quadrature / 2))[:, None] * bulk
    else:
        density = _step_density_function(local)(z)
        optical = _scale(local._E) * (density @ (quadrature / 2))
        fraction = ndtr((z - z0) / sigma) if sigma else (z > z0)
        gamma, offset = _excess(local, sigma, adsorption)
        rho = bulk[2] * fraction
        if gamma and sigma:
            rho += (
                10
                * gamma
                / (sigma * np.sqrt(2 * np.pi))
                * np.exp(-0.5 * ((z - z0 - offset) / sigma) ** 2)
            )
        mean_rho = rho @ (quadrature / 2)
        if gamma and not sigma:
            # Integrated zero-width adsorption sheet in its containing slab.
            i = np.searchsorted(edges, z0 + offset, side="right") - 1
            mean_rho[i] += 10 * gamma / (edges[i + 1] - edges[i])
        values = np.column_stack([optical.real, optical.imag, mean_rho])
    return _readonly(edges), _readonly(np.vstack([np.zeros(3), values, bulk]))


def freeze_water(records, model, profile, step):
    """Return a matched slab grid, regridded signed atom shares, and frozen liquid."""
    analytic = profile.continuous
    if analytic is None:
        return model, profile, None
    i = analytic.water_index
    water = records[i].cell
    weight = records[i].component_weight
    if isinstance(analytic, _AnalyticWaterReference):
        kind = "tanh" if np.any(analytic.widths) else "sharp"
    else:
        kind = "erf"
    coefficient = _scale(water._E) * water.bulk_density
    bulk = np.array([coefficient.real, coefficient.imag, 10 * water.pw])
    local_edges, local_values = _column(water, kind, bulk, step)
    heights, probabilities = getattr(water, "_placements", None) or ([0.0], [1.0])
    heights = _readonly(water.pos_absolute + np.asarray(heights))
    probabilities = _readonly(probabilities)
    if kind == "sharp":
        native_water = model.reference_shares[i, ::-1]
        f = native_water[:, 0] / coefficient.real
        total = np.column_stack([native_water, bulk[2] * f])
    else:
        # Apply a fixed sampling mesh only where the reference water varies.
        # Preserve native solid jumps and use a common fine grid for terraces.
        lo = local_edges[0] + heights.min()
        hi = local_edges[-1] + heights.max()
        candidates = np.linspace(lo, hi, max(2, int(np.ceil((hi - lo) / step)) + 1))
        # Include local narrow features. Multiple translated copies of a regular
        # fine grid would create tiny artificial cells on overlapping terraces.
        features = [heights + water.reference_position - water.pos_absolute]
        if kind == "erf":
            features.append(_integration_breaks(water, lo, hi))
        edges = _merge_edges(
            profile.boundaries, np.concatenate([candidates, *features])
        )
        z = np.r_[edges[0] - 1.0, (edges[:-1] + edges[1:]) / 2, edges[-1] + 1.0]
        model = _regrid_model(model, profile, z)
        # Conservatively average each frozen local column over the final grid.
        primitive = np.r_[
            np.zeros((1, 3)),
            np.cumsum(np.diff(local_edges)[:, None] * local_values[1:-1], axis=0),
        ]
        total = np.zeros((len(z), 3))
        for height, probability in zip(heights, probabilities):
            relative = edges - height
            slot = np.searchsorted(local_edges, relative, side="right")
            prior = np.maximum(0, slot - 1)
            area = (
                primitive[prior]
                + (relative - local_edges[prior])[:, None] * local_values[slot]
            )
            total[1:-1] += (
                (weight * probability) * np.diff(area, axis=0) / np.diff(edges)[:, None]
            )
        total[-1] = weight * bulk
        # Native atom shares keep their original sharp solid interfaces.
        # The frozen liquid replaces its own tagged contribution exactly once.
        solid = np.delete(model.reference_shares[:, ::-1], i, axis=0).sum(axis=0)
        profile = StratifiedProfile(np.column_stack([z, solid + total[:, :2]]), edges)
    frozen = FrozenWater(
        kind,
        None,
        _readonly(total[:, :2]),
        _readonly(total[:, 2]),
        _readonly(bulk[:2]),
        bulk[2],
        heights,
        probabilities,
        local_edges,
        local_values,
    )
    return model, profile, frozen
