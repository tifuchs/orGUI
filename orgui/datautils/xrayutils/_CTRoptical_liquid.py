"""Displacement of the frozen liquid by fitted material in the same columns."""

from dataclasses import dataclass, field

import numpy as np
from scipy.special import ndtr

from ._CTRoptical_modifiers import FilmGain, _Growth, _log_loss
from ._CTRoptical_stack import _stack_groups


def _rough_translation(column, edges, mean, width):
    """Integrate a translated stack from its material jumps, in local bands."""
    growth = _Growth(0.0, mean, width)
    k, tau = growth.k, growth.tau
    # Beyond this band the remaining inventory is < 2e-18 of the mean
    # growth. Favor an explicit threshold for selecting the active jumps.
    reach = (
        (max(k, 0.0) + 10.0) * tau
        if k >= -1.0
        else tau * (100.0 / (np.hypot(-k, 10.0) - k))
    )
    bounds = column.boundaries
    jumps = np.diff(column.values, axis=0)
    # For a water step at b, the missing inventory up to z is
    # I(z-b)=E[min(H,max(z-b,0))]. Steps below z-reach contribute their
    # full inventory, and those above z contribute zero. Only evaluate
    # active pairs; many frozen liquid columns have thousands of tiny steps.
    left = np.searchsorted(bounds, edges - reach)
    right = np.searchsorted(bounds, edges, side="left")
    count = right - left
    # Extremely sparse, tall growth can put the entire water profile in one
    # band. Bound scratch memory independently of mesh size.
    if count.sum() > 400_000 and len(edges) > 2:
        mid = len(edges) // 2
        return np.concatenate(
            [
                _rough_translation(column, part, mean, width)
                for part in (edges[: mid + 1], edges[mid:])
            ]
        )
    rows = np.repeat(np.arange(len(edges)), count)
    if not len(rows):
        return -np.diff(mean * column.values[left], axis=0) / np.diff(edges)[:, None]
    first = np.cumsum(count) - count
    columns = left[rows] + np.arange(len(rows)) - first[rows]
    x = edges[rows] - bounds[columns]
    y = k - x / tau
    if k >= -1.0:
        # Direct first partial moment is well conditioned at the level of
        # double precision for appreciably populated Gaussian growth.
        partial = np.exp(-0.5 * y * y) / np.sqrt(2 * np.pi) + y * ndtr(y)
        integrated = np.clip(mean - tau * partial, 0.0, mean)
    else:
        integrated = -mean * np.expm1(np.minimum(_log_loss(y) - _log_loss(k), 0.0))
    totals = mean * (column.values[left] - column.values[0])
    for channel in range(3):
        totals[:, channel] += np.bincount(
            rows, weights=integrated * jumps[columns, channel], minlength=len(edges)
        )
    widths = np.diff(edges)
    change = -np.diff(totals, axis=0) / widths[:, None]
    # Nearly coincident interfaces can be many orders shorter than a water
    # transition. At such slabs use the pointwise survival at the center;
    # differencing two nearly identical partial integrals loses precision.
    close = widths < 1e-6 * min(tau, reach)
    if np.any(close):
        middle = edges[:-1][close] + 0.5 * widths[close]
        for i, center in zip(np.flatnonzero(close), middle):
            lo = np.searchsorted(bounds, center - reach)
            hi = np.searchsorted(bounds, center)
            change[i] = -ndtr(k - (center - bounds[lo:hi]) / tau) @ jumps[lo:hi]
    return change


@dataclass
class _Column:
    weight: float
    boundaries: np.ndarray
    values: np.ndarray
    masks: list = field(default_factory=list)
    growth: object = None

    def edges(self, step):
        yield self.boundaries
        if self.growth is None or not len(self.boundaries):
            return
        mean, width = self.growth
        if not width:
            yield self.boundaries + mean
        else:
            # Both end transitions and all original water-interface midpoints
            # translated by the mean participate in the optical mesh.
            yield self.boundaries + mean
            for z in (self.boundaries[0], self.boundaries[-1]):
                yield _Growth(z, mean, width).edges(step)

    def difference(self, edges, z):
        original = self.values[np.searchsorted(self.boundaries, z)]
        change = np.zeros_like(original)
        if self.growth and len(self.boundaries):
            mean, width = self.growth
            if width == 0.0:
                # Both sets of sharp edges have been inserted into the mesh.
                change = (
                    self.values[np.searchsorted(self.boundaries + mean, z)] - original
                )
            else:
                change[1:-1] = _rough_translation(self, edges, mean, width)
        available = _remaining(self.masks, edges)
        return change + (available - 1.0)[:, None] * (original + change)


def _remaining(mask_groups, edges):
    """Fraction of currently available water left by successive occupancy masks."""
    available = np.ones(len(edges) + 1)
    for pieces in mask_groups:
        occupied = sum(weight * shape.averages(edges) for shape, weight in pieces)
        available[1:-1] *= 1.0 - np.clip(occupied, 0.0, 1.0)
    return available


def _baseline_column(edges, values, base):
    """Put a local water column on the exact same finite slabs as the baseline."""
    origin = np.r_[
        np.zeros((1, 3)), np.cumsum(np.diff(edges)[:, None] * values[1:-1], axis=0)
    ]
    slot = np.searchsorted(edges, base, side="right")
    start = np.maximum(0, slot - 1)
    integral = origin[start] + (base - edges[start])[:, None] * values[slot]
    averaged = np.vstack(
        (values[0], np.diff(integral, axis=0) / np.diff(base)[:, None], values[-1])
    )
    # Returning the exact local value inside its original constant medium
    # avoids fictitious ~ulp-sized water jumps on unrelated solid boundaries.
    same = slot[1:] == slot[:-1]
    averaged[1:-1][same] = values[slot[:-1][same]]
    jumps = np.any(np.diff(averaged, axis=0) != 0.0, axis=1)
    return base[jumps], averaged[np.r_[True, jumps]]


class LiquidDisplacement:
    """Local terrace registration plus geometric exclusion of independent liquid."""

    def __init__(self, state, modifiers, *, attachment=None, stacks=None):
        water = state.water
        self.old = np.column_stack([water.delta_beta, water.rho])
        self.columns = {}
        self.masks = []
        self.contact = None

        def column(top, index, weight):
            key = (top, index)
            if key not in self.columns:
                edges, optics, rho = water.column_at(index)
                area = _wet_area(water, index, weight)
                values = np.column_stack([optics, rho])
                if water.reference_kind != "sharp":
                    edges, values = _baseline_column(
                        edges, values, state.profile.boundaries
                    )
                self.columns[key] = _Column(area, edges, values)
            return self.columns[key]

        for mod in modifiers:
            if isinstance(mod, FilmGain):
                _, mean, width = mod.basis
                if not mean:
                    continue
                film = state.films[mod.name]
                mask = []
                if mod.name == water.attached_film:
                    for top, index, weight in _attached_terraces(water, film):
                        column(top, index, weight).growth = mean, width
                else:
                    for top, weight in zip(film.growth_heights, film.growth_weights):
                        mask.append((_Growth(top, mean, width), weight))
                if mask:
                    self.masks.append(mask)

        if stacks is None:
            stacks = _stack_groups(state, modifiers, attachment)
        for stack in stacks:
            if (attachment and attachment["share_interface"]
                    and stack[-1].layer.name == attachment["layer"]):
                # The liquid onset is already the upper side of this contact.
                # A second exclusion would turn P into P² at a full interface.
                self.contact = stack[-1]
                continue
            anchor = stack[0].root.anchor
            local = anchor != "surface" and anchor[0] == water.attached_film
            # Sum complementary occupations *before* excluding liquid. Only
            # independent groups multiply the fractions of water remaining.
            mask = []
            by_column = {}
            for placed in stack:
                if placed.result.empty:
                    continue
                fraction = placed.fraction()
                if not fraction:
                    continue
                if local:
                    terraces = _attached_terraces(water, state.films[anchor[0]])
                    for (shape, _, _), key in zip(
                        placed.occupied(), terraces, strict=True
                    ):
                        by_column.setdefault(key, []).append((shape, fraction))
                else:
                    mask.extend(
                        (shape, fraction * area) for shape, area, _ in placed.occupied()
                    )
            for key, pieces in by_column.items():
                column(*key).masks.append(pieces)
            if mask:
                self.masks.append(mask)

    def edges(self, step):
        # A zero-density layer can still locate a shared liquid contact.
        # Its solid contributes no grid in _render_state in that limit.
        if self.contact is not None:
            index = self.contact.layer.parameterLookup["electron_density"]
            if not self.contact.basis[index]:
                for shape, _, _ in self.contact.occupied():
                    yield shape.edges(step)
        for column in self.columns.values():
            yield from column.edges(step)
            for mask in column.masks:
                for shape, _ in mask:
                    yield shape.edges(step)
        for mask in self.masks:
            for shape, _ in mask:
                yield shape.edges(step)

    def difference(self, edges, centers, row):
        """Return signed liquid-only changes (delta, beta, e/Å³) on the slab grid."""
        original = self.old[row]
        change = np.zeros_like(original)
        if self.contact is not None:
            change[1:-1] = self._shared_change(edges, original[1:-1])
        for column in self.columns.values():
            change += column.weight * column.difference(edges, centers)
        if self.masks:
            available = _remaining(self.masks, edges)
            change += (available - 1.0)[:, None] * (original + change)
        return change

    def _shared_change(self, edges, original):
        """Pass only the volume surviving all earlier contacts to the liquid."""
        from ._CTRoptical_stack_shapes import _stack_ambient

        water = self.contact.state.water
        scale = water.rho[-1] / water.bulk_rho if water.bulk_rho else 0.0
        anchors = list(self.contact.anchors())
        if not anchors or not scale:
            return np.zeros_like(original)
        bulk = np.r_[water.bulk_delta_beta, water.bulk_rho]
        ambient = sum(
            weight * _stack_ambient(self.contact.result, z).averages(edges)
            for z, weight, _ in anchors
        )
        # Placements on uncovered terraces follow the original water plane.
        # The binding lists the occupied terraces first, in film order.
        for i in range(len(anchors), len(water.probabilities)):
            cuts, optics, rho = water.column_at(i)
            values = np.column_stack([optics, rho])
            # Use the original local column average, including split slabs.
            bounds, column = _baseline_column(cuts, values, edges)
            centers = edges[:-1] + np.diff(edges) / 2
            ambient += water.probabilities[i] * (
                column[np.searchsorted(bounds, centers), 2] / water.bulk_rho
            )
        change = (scale * ambient)[:, None] * bulk - original
        if water.reference_kind == "erf":
            # Preserve the numerical reference's molecular form factors and
            # adsorption. Correct only overlap of the continuum step.
            from ._CTRoptical_stack_shapes import _Gate, _StackShape

            height = self.contact.result.outer_position
            layer = self.contact.layer
            width = self.contact.basis[layer.parameterLookup["roughness"]]
            free = _StackShape((_Gate(height, width, "erf"),), None)
            correction = sum(
                weight * (
                    _stack_ambient(self.contact.result, z).averages(edges)
                    - free.averages(edges - z)
                ) for z, weight, _ in anchors
            )
            native = self.contact.state.native_profile.continuous.water
            count = 3 if native.adsorption and native.basis[4] else 2
            change[:, :count] = (scale * correction)[:, None] * bulk[:count]
        return change


def _attached_terraces(water, film):
    """Keep the native liquid placement of each terrace, even at equal solid tops."""
    terraces = zip(film.growth_heights, film.growth_weights, strict=True)
    for slot, (height, weight) in enumerate(terraces):
        if weight:
            index = (
                film.terrace_indices[slot]
                if film.terrace_indices
                else water.placement_index(height)
            )
            yield height, index, weight


def _wet_area(water, index, solid_area):
    """Only the joint footprint of attached water and this terrace moves."""
    if not water.bulk_rho:
        return 0.0
    liquid_area = water.probabilities[index] * (water.rho[-1] / water.bulk_rho)
    return min(solid_area, liquid_area)


def attached_water_growth(state, modifiers, bins=64):
    """Return moving film tops, area weights and conditional growth distributions."""
    if state.water is None:
        return ()
    for mod in modifiers:
        if isinstance(mod, FilmGain) and mod.name == state.water.attached_film:
            _, mean, width = mod.basis
            if mean:
                heights, masses = _Growth(0.0, mean, width).quadrature(bins)
                terraces = _attached_terraces(state.water, state.films[mod.name])
                return tuple(
                    (z, _wet_area(state.water, i, w), heights, masses)
                    for z, i, w in terraces
                )
    return ()
