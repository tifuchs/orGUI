"""Finite dissolution removes material by height through relaxed interfaces.

A weakly strain-coupled interface between mismatched lattices places the two
sides of one structural index at different heights; far from the registry
they can sit a layer or more apart. The dissolution front is a height, so a
state must never retain an atomic plane above a removed one.
"""

import copy

import numpy as np
import pytest
from numpy.testing import assert_allclose

from ..CTRdistributions import HeightSupport
from ..CTRfilm import FiniteFilmBoundary
from ._surface_boundary_helpers import _path
from .test_CTRinterface_anchors import _stack


def _plan(coupling, mismatch):
    crystal = _stack(width=64.25, registry=2, coupling=coupling, mismatch=mismatch,
                     offset=.2, interface_width=.5)
    crystal.setParameters([0.])
    return crystal, _path(crystal, films=["registry", "film"], surface="surface")


def _largest_side_separation(path):
    """Largest height difference (in lower-side layers) of one index's two sides."""
    sides = {}
    for r in path._removable:
        if r.role in ("top", "bottom") and r.interval[0] == "interface":
            sides.setdefault(r.interval, {})[r.role] = r
    return max(abs(s["top"].lower_A - s["bottom"].lower_A)
               / (s["bottom"].upper_A - s["bottom"].lower_A)
               for s in sides.values() if len(s) == 2)


def _assert_states_are_height_fronts(path):
    heights = []
    for index in range(path.minimum, 1):
        _, retained, _, _ = path._selected_material(index)
        kept = {id(r) for r in retained}
        removed = [r for r in path._removable if id(r) not in kept]
        if retained and removed:
            # Planes are structural boundaries in Angstrom.
            assert (max(r.lower_A for r in retained)
                    <= min(r.lower_A for r in removed) + 1e-9), index
        heights.append(path._front_height(index))
    assert np.all(np.diff(heights) >= -1e-12)


@pytest.mark.parametrize("mismatch", [.85, 1.15])
def test_relaxed_interface_dissolves_by_height(mismatch):
    """Separated interface sides no longer reject or overhang the front.

    With the top lattice compressed (0.85) the index order used to be
    rejected as unordered; expanded (1.15) it was accepted but kept planes
    above removed material.
    """
    _, path = _plan(0., mismatch)
    assert _largest_side_separation(path) >= 1.
    _assert_states_are_height_fronts(path)
    # Retained inventories shrink monotonically as the front descends.
    previous = None
    for index in range(0, path.minimum - 1, -1):
        inventory = path._selected_material(index)[3]
        total = sum(v for owner in path.films for v in inventory[owner].values())
        if previous is not None:
            assert total <= previous + 1e-9
        previous = total
    assert previous == pytest.approx(0., abs=1e-9)


@pytest.mark.parametrize("mismatch", [.85, 1., 1.15])
def test_coupled_interface_keeps_index_order(mismatch):
    """With coincident sides the height order is exactly the index order."""
    _, path = _plan(1., mismatch)
    assert _largest_side_separation(path) < 1e-9
    lowest = {}
    for r in path._removable:
        lowest[r.interval] = min(lowest.get(r.interval, np.inf), r.lower_A)
    order = sorted(lowest, key=lowest.get)
    index_rank = {key: i for i, key in enumerate(order)}
    for index in range(path.minimum, 1):
        keep = len(order) + index
        retained = {id(r) for r in path._selected_material(index)[1]}
        assert retained == {id(r) for r in path._removable
                            if index_rank[r.interval] < keep}, index
    _assert_states_are_height_fronts(path)


def test_relaxed_interface_evaluates_through_inferred_selection():
    """The formerly rejected stack evaluates like its explicit film selection."""
    crystal, _ = _plan(0., .85)
    inferred = copy.deepcopy(crystal)
    inferred["surface"].boundary = FiniteFilmBoundary()
    inferred["surface"].height_support = HeightSupport()
    explicit = copy.deepcopy(crystal)
    explicit["surface"].boundary = FiniteFilmBoundary(("registry", "film"))
    explicit["surface"].height_support = HeightSupport()
    ell = np.linspace(.2, 2.8, 9)
    h, k = np.ones_like(ell), np.zeros_like(ell)
    value = inferred.F(h, k, ell)
    assert np.all(np.isfinite(value))
    assert_allclose(value, explicit.F(h, k, ell), rtol=1e-12, atol=1e-10)
