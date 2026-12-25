"""Use Epstein amplitudes only for isolated tanh contacts in a slab stack."""

from dataclasses import dataclass, replace
import hashlib

import numpy as np
from scipy.special import expit

from ._CTRslabs import _slab_quadrature
from ._CTRwater_analytic import _AnalyticWaterReference, _interface_fields


@dataclass(frozen=True)
class _DryContacts:
    """Constant media and their RMS transition widths in Å."""

    energy: float
    values: np.ndarray
    boundaries: np.ndarray
    widths: np.ndarray
    periodic_layers: int
    fingerprint: bytes
    shares: object = None
    uses_slab_solver = True

    def solve(self, angles, polarization):
        """Return the fields at glancing angles in radians."""
        return _interface_fields(
            self.values, self.boundaries, self.widths, self.energy, angles,
            polarization, self.periodic_layers,
        )


def _contacts(stacks, attachment):
    """Yield candidate shared boundaries (Å), including the incident step."""
    for stack in stacks:
        for i, lower in enumerate(stack):
            if lower.result.empty:
                continue
            if i + 1 < len(stack):
                upper = stack[i + 1]
                if upper.layer.interface != "tanh" or upper.result.empty:
                    continue
            elif (attachment and attachment["share_interface"]
                  and attachment["layer"] == lower.layer.name
                  and attachment["interface"] == "tanh"):
                upper = None
            else:
                continue
            sigma = lower.basis[lower.layer.parameterLookup["roughness"]]
            anchors = list(lower.anchors())
            if sigma and len(anchors) == 1 and anchors[0][1] == 1.0:
                yield anchors[0][0] + lower.result.outer_position, sigma, lower, upper


def _plateau(placed):
    material = placed.layer.material
    if isinstance(material, str):
        material = placed.state.films[material].material_optics
    density = placed.basis[placed.layer.parameterLookup["electron_density"]]
    return np.asarray(material) * density


def _analytical_profile(grid, contacts, state, energy):
    """Replace well separated tanh bands by a single S matrix per boundary.

    The analytical result assumes constant media on either side. Require the
    rendered delta AND beta to agree with the isolated tanh profile over the
    entire band, including other films, terrace weights and any water edits.
    Preserve the original mesh for atom assignment and phase origins.
    """
    if not contacts or grid.continuous is not None:
        return grid
    native = state.native_profile
    spec = native.continuous if native is not None else None
    if state.water is not None and not isinstance(spec, _AnalyticWaterReference):
        return grid
    edges = grid.boundaries
    values = grid.values.copy()
    widths = np.zeros_like(edges)
    for center, sigma, lower, upper in contacts:
        mid = np.searchsorted(edges, center)
        if mid >= len(edges) or edges[mid] != center:
            continue
        # The omitted logistic tail is below 4e-10 at twelve RMS widths.
        lo = np.searchsorted(edges, center - 12 * sigma, side="right") - 1
        hi = np.searchsorted(edges, center + 12 * sigma)
        if lo < grid.periodic_layers or hi >= len(edges) or widths[lo:hi].any():
            continue
        left = _plateau(lower)
        right = grid.values[-1, 1:] if upper is None else _plateau(upper)
        x, weights = _slab_quadrature(edges[lo:hi + 1] - center)
        rise = expit(x * np.pi / (np.sqrt(3) * sigma)) @ weights
        expected = left + rise[:, None] * (right - left)
        if not np.allclose(values[lo + 1:hi + 1, 1:], expected, rtol=0, atol=1e-14):
            continue
        values[lo + 1:mid + 1, 1:] = left
        values[mid + 1:hi + 1, 1:] = right
        widths[mid] = sigma
    if not np.any(widths):
        return grid
    values.setflags(write=False)
    widths.setflags(write=False)
    fingerprint = b"tanh-stack" + hashlib.blake2b(
        values.tobytes() + widths.tobytes(), digest_size=20
    ).digest()
    if spec is None:
        solver = _DryContacts(
            energy, values, edges, widths, grid.periodic_layers, fingerprint
        )
    else:
        solver = replace(
            spec, values=values, boundaries=edges, widths=widths,
            shares=spec.shares[:, native._rows_at(grid.z)],
            periodic_layers=grid.periodic_layers,
            fingerprint=spec.fingerprint + fingerprint,
        )
    return replace(grid, analytic_s=replace(grid, values=values, continuous=solver))
