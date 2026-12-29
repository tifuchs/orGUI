"""Prepare DWBA fields and molecular contrast on the crystal-owned optical profile.

Profile edits use the same sampled water density for s and p propagation.
A wet SurfaceHeightDomains ensemble requires state-specific optical fields.
For a passive crystal the native reference retains its own conventions,
including the s-polarization restriction for finite-width analytic tanh water.
"""

import copy
from dataclasses import replace

import numpy as np

from .CTRoptics import solve_electric_field
from ._CTRincoherent_dwba import _regrid_model
from ._CTRoptical_liquid import LiquidDisplacement, _remaining
from ._CTRwater import _excess, _factors, _integration_breaks, _parameters
from ._CTRwater_analytic import (
    _AnalyticWaterReference,
    _local_water_amplitude,
    _water_contrast,
)
from ._CTRwater_continuous import _WaterReference


class _SlabErfReference(_WaterReference):
    """Retain erf material metadata while propagating on the shared XRR slabs."""

    uses_slab_solver = True

    def solve(self, angles, polarization):
        """Return the waves on the rendered density profile at angles in radians."""
        return solve_electric_field(
            self.values,
            self.water._E,
            angles,
            polarization,
            boundaries=self.boundaries,
            periodic_layers=self.periodic_layers,
        )


def _profile_water_key(record):
    """Track live water inputs underlying a retained fitted profile's frozen edit."""
    water = record.cell
    placements = getattr(water, "_placements", None)
    return (
        water.type,
        tuple(water._settings().items()),
        water.basis.tobytes(),
        water.pw,
        water.volume,
        water.uc_area,
        water.pos_absolute,
        water.f.tobytes(),
        record.component_weight,
        None
        if placements is None
        else tuple(np.asarray(p).tobytes() for p in placements),
    )


def _owned_profile_reference(atomic, base, grid):
    """Use exactly the rendered optical media, retaining tagged atomic subtractions."""
    atomic = _regrid_model(atomic, base, grid.z)
    if grid.continuous is not None:
        # The frozen profile already carries its selected native water solver.
        return atomic, grid
    spec = base.continuous
    if spec is None:
        return atomic, grid
    # Smooth water is already integrated on this grid. Its native onset and
    # roughness still define the molecular contrast; applying interface widths
    # during the wave solve as well would smooth the liquid twice.
    options = dict(
        values=grid.values,
        boundaries=grid.boundaries,
        shares=atomic.reference_shares[:, ::-1],
        periodic_layers=grid.periodic_layers,
        fingerprint=b"shared-profile" + spec.fingerprint,
    )
    if isinstance(spec, _AnalyticWaterReference):
        spec = replace(spec, **options, widths=np.zeros_like(grid.boundaries))
    elif isinstance(spec, _WaterReference):
        spec = _SlabErfReference(spec.water, spec.weight, spec.water_index, **options)
    else:
        raise TypeError("Unknown continuous optical reference")
    return atomic, replace(grid, continuous=spec)


def _frozen_water_edit(prepared, native, model, group, states):
    """Freeze the fitted displacement/exclusion on the same waves as the solid."""
    if (
        not model.modifiers
        or prepared.polarization_i != prepared.polarization_f
        or not np.any(prepared.is_specular)
        or not isinstance(prepared.reference.continuous, _AnalyticWaterReference)
    ):
        return prepared
    if group.optical_reference == "single":
        correction = _molecular_edit(
            model, group.states[0], native, prepared, states[0].total.boundaries
        )
    else:
        from ._CTRoptical_snapshot import _fit_atomic_snapshot, _source_groups

        (source,) = _source_groups(native._crystal)
        correction = 0.0
        for original, state, edited in zip(
            source.states, group.states, states, strict=True
        ):
            owner = original.crystal.dwba
            _, atomic, base = _fit_atomic_snapshot(original.crystal)
            atomic, grid = _owned_profile_reference(
                atomic, base, prepared.reference.profile
            )
            local = replace(
                prepared,
                _atomic_model=atomic,
                reference=replace(prepared.reference, continuous=grid.continuous),
            )
            correction += original.probability * _molecular_edit(
                model, state, owner, local, edited.total.boundaries
            )
    return replace(prepared, _water_edit=correction)


def _planar_contrast(native, prepared, optical_difference):
    """Use the native planar-reference integral on a signed delta/beta profile."""
    # The kernel uses this same per-point mask. Mixed scans still need the
    # integral on their specular points, including those within roundoff.
    if not np.any(prepared.is_specular) or not np.any(optical_difference):
        return 0.0
    atomic = prepared._atomic_model
    shares = np.zeros_like(atomic.reference_shares)
    shares[0] = optical_difference[::-1]
    # Evaluate only the planar term from the paired atomic/reference kernel.
    # Its input shares are absolute optical constants in ambient-first order.
    trial = replace(prepared, _atomic_model=replace(atomic, reference_shares=shares))
    records = native._live_records()
    packed = native._pack_atomic_records(trial, records)
    _, planar = native._evaluate_raw(trial, records, packed, "semi_infinite", 0.0)
    return planar.sum(axis=0).reshape(prepared.shape)


class _MaskedWater:
    """Quadrature of localized water on its own coordinate, including delta sheets."""

    def __init__(self, water, sigma, max_q):
        self.local = copy.copy(water)
        self.local._placements = None
        self.onset = self.local.reference_position
        self.sigma = sigma
        self.bulk = water.bulk_density
        self.low, self.high = self.local.transition_extent()
        self.low = min(self.low, self.onset - 20 * sigma)
        self.high = max(self.high, self.onset + 20 * sigma)
        self.max_panel = 8.0 / max(8.0, max_q)
        z, d, s, b, a = _parameters(water)
        terms = _factors(water)
        if water.type == "layered":
            # Broad later layers may reach below the first molecular center.
            largest_width = np.sqrt(s * s + 2 * max(v for _, v in terms))
            self.low = min(self.low, z - 12 * largest_width - 36 * b * b / d)
        self.breaks = np.r_[
            self.onset, _integration_breaks(self.local, self.low, self.high)
        ]
        self.nodes, self.weights = np.polynomial.legendre.leggauss(12)
        self.sheet = 0j
        self.sheet_z = z
        self.gaussians = []
        if s == 0:
            # Distributions cannot be point sampled. Remove the first/adsorbed
            # layer from the sampled model and restore its form-factor terms.
            if water.type == "layered":
                amount = water.pw * d * a
                self.local.basis = self.local.basis.copy()
                self.local.basis[4] = 0.0
            else:
                amount, _ = _excess(water, s, a)
                self.local.adsorption = False
            for c, v in terms:
                if v == 0:
                    self.sheet += amount * c
                elif amount:
                    self.gaussians.append((amount * c / np.sqrt(4 * np.pi * v), v))

    def quadrature(self, edges, blocked):
        """Return relative positions and complex integrated excluded electrons/Å²."""
        from scipy.special import expit

        # The cap is piecewise occupied on the edited frame. Clip first so a
        # long slab or a distant cap does not generate unneeded integration panels.
        occupied = np.flatnonzero(blocked)
        lo = max(self.low, edges[occupied[0]])
        hi = min(self.high, edges[occupied[-1] + 1])
        cuts = np.r_[self.breaks, edges[1:-1]]
        positions = np.empty(0)
        masses = np.empty(0, complex)
        if hi > lo:
            panels = int(np.ceil((hi - lo) / self.max_panel))
            cuts = np.unique(
                np.r_[np.linspace(lo, hi, panels + 1), cuts[(lo < cuts) & (cuts < hi)]]
            )
            centers = (cuts[:-1] + cuts[1:]) / 2
            coverage = blocked[np.searchsorted(edges, centers) - 1]
            take = coverage > 0
            radii = np.diff(cuts)[take, None] / 2
            zz = centers[take, None] + radii * self.nodes
            residual = self.local.zDensity_G(zz, 0, 0)
            for coef, v in self.gaussians:
                residual += coef * np.exp(-((zz - self.sheet_z) ** 2) / (4 * v))
            fraction = (
                expit(np.pi * (zz - self.onset) / (np.sqrt(3) * self.sigma))
                if self.sigma
                else zz > self.onset
            )
            residual -= self.bulk * fraction
            positions = zz.ravel() - self.onset
            masses = (residual * coverage[take, None] * radii * self.weights).ravel()
        if self.sheet:
            # A sharp boundary through a zero-width sheet takes the symmetric
            # Gaussian limit, with half the sheet in either neighboring slab.
            padded = np.r_[0.0, blocked, 0.0]
            left, right = (
                np.searchsorted(edges, self.sheet_z, side=side)
                for side in ("left", "right")
            )
            positions = np.r_[positions, self.sheet_z - self.onset]
            masses = np.r_[masses, self.sheet * (padded[left] + padded[right]) / 2]
        return positions, masses

    @staticmethod
    def transform(q, quadratures):
        result = np.zeros_like(q)
        for j, (positions, masses) in enumerate(quadratures):
            # Limit temporary Fourier arrays for long high-resolution scans.
            for start in range(0, len(positions), 256):
                section = slice(start, start + 256)
                phase = np.exp(1j * positions[section, None] * q[j])
                result[j] += np.sum(masses[section, None] * phase, axis=0)
        return result


def _molecular_edit(model, state, native, prepared, mask_edges=None):
    """Translate the localized water contrast, then remove its excluded part."""
    spec = prepared.reference.continuous
    if model is None or not isinstance(spec, _AnalyticWaterReference):
        return 0.0
    growth = tuple(model._attached_water_growth(state))
    liquid = LiquidDisplacement(
        state, model.modifiers.values(), attachment=model._water_attachment
    )
    if (
        not growth
        and not liquid.masks
        and not any(c.masks for c in liquid.columns.values())
    ):
        return 0.0
    record = native._live_records()[spec.water_index]
    if record.component_weight == 0:
        return 0.0
    residual = spec.probabilities.copy()
    moved_heights, moved_weights = [], []
    distributions = {
        top: (shifts, probabilities) for top, _, shifts, probabilities in growth
    }
    # An exactly contrast-matched cap can reuse the original optical fields;
    # its geometric edges still delimit excluded molecular water.
    edges = prepared.reference.profile.boundaries if mask_edges is None else mask_edges
    global_remaining = _remaining(liquid.masks, edges)[1:-1]
    masked = None
    excluded_heights, excluded_weights, quadratures = [], [], []

    def remove_excluded(height, weight, remaining):
        nonlocal masked
        if np.all(remaining == 1) or weight == 0:
            return
        if masked is None:
            max_q = np.max(abs(prepared.field_i.kz)) + np.max(abs(prepared.field_f.kz))
            masked = _MaskedWater(record.cell, spec.sigma, max_q)
        excluded_heights.append(height)
        excluded_weights.append(weight)
        quadratures.append(masked.quadrature(edges - height, 1 - remaining))

    for (top, i), column in liquid.columns.items():
        fraction = column.weight / record.component_weight
        residual[i] -= fraction
        shifts, probabilities = distributions.get(
            top, (np.array([0.0]), np.array([1.0]))
        )
        available = global_remaining * _remaining(column.masks, edges)[1:-1]
        for height, p in zip(spec.heights[i] + shifts, fraction * probabilities):
            moved_heights.append(height)
            moved_weights.append(p)
            remove_excluded(height, p, available)
    if np.any(residual < -1e-10):
        raise ValueError("Growing area exceeds its attached water terrace")
    retained = residual > 0
    heights = np.r_[spec.heights[retained], moved_heights]
    probabilities = np.r_[residual[retained], moved_weights]
    for height, p in zip(spec.heights[retained], residual[retained]):
        remove_excluded(height, p, global_remaining)
    correction = 0.0
    if masked is not None:
        excluded = replace(
            spec,
            centers=masked.onset + np.asarray(excluded_heights),
            probabilities=np.asarray(excluded_weights),
        )
        correction = (
            -prepared.reference_area
            * record.component_weight
            * _local_water_amplitude(
                prepared,
                excluded,
                np.flatnonzero(prepared.is_specular),
                lambda q: masked.transform(q, quadratures),
            )
        )
    if not growth:
        return correction
    water = copy.copy(record.cell)
    water._placements = heights, probabilities
    shifted_reference = replace(
        spec,
        heights=heights,
        centers=water.reference_position + heights,
        probabilities=probabilities,
    )
    shifted = replace(
        prepared, reference=replace(prepared.reference, continuous=shifted_reference)
    )
    return (
        correction
        + _water_contrast(shifted, replace(record, cell=water), spec.water_index)
        - _water_contrast(prepared, record, spec.water_index)
    )
