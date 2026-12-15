"""Validate absolute material lattice lengths against freshly built stacks."""

import copy

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal

from .. import CTRfilm
from ..CTRcalc import SXRDCrystal
from ..CTRfilm import EpitaxyInterface, Film, LegacySurfaceBoundary, SkellamSurface
from ..CTRutil import generate_surface_termination_cells
from ._poisson_oracle import layered_cell


def _crystal(c, explicit):
    bulk = layered_cell(2, "substrate")
    cell = layered_cell(2, "source", c=c)
    cell.basis[:, 1] = [0.31, 0.12]
    cell.basis_0 = cell.basis.copy()
    interface = EpitaxyInterface(
        copy.deepcopy(cell), copy.deepcopy(bulk), name="junction"
    )
    film = Film(copy.deepcopy(cell), width_layers=8, name="film")
    surface = SkellamSurface(cell, boundary=LegacySurfaceBoundary(), name="cap")
    if explicit:
        cells = {}
        for layer, termination in generate_surface_termination_cells(
            cell, cell.layers
        ).items():
            cells[layer] = copy.deepcopy(termination)
            cells[layer].name = f"termination_{layer:g}"
        surface = SkellamSurface(cells, boundary=LegacySurfaceBoundary(), name="cap")
    crystal = SXRDCrystal(bulk, interface, film, surface, stacking=np.array([1, 2, 3]))
    crystal.setEnergy(10000)
    crystal.apply_stacking()
    return crystal


@pytest.mark.parametrize("explicit", [False, True])
def test_linked_length_rebuilds_stack(explicit, monkeypatch):
    """Fit all material lengths together at a fixed Q reference."""
    crystal = _crystal(6.0, explicit)
    target = {
        "junction": {"cell": "top", "lattice": "c"},
        "film": {"cell": "unitcell", "lattice": "c"},
        "cap": {"cell": "terminations", "lattice": "c"},
    }
    hkl = ([1, -1, 0], [1, 0, 0], [0.67, 0.93, 1.17])
    crystal.addFitParameter(target, (5.0, 7.0), name="film_c")
    assert list(crystal.fitparnames) == ["film_c"]
    calls = []

    def _count(cell, layers):
        calls.append(cell.a[2])
        return generate_surface_termination_cells(cell, layers)

    monkeypatch.setattr(CTRfilm, "generate_surface_termination_cells", _count)
    for length in (6.23, 5.81, 6.0):
        calls.clear()
        crystal.setParameters([length])
        # One film bank, one tagged row map and, for a legacy surface, one source.
        assert_allclose(calls, [length] * (2 if explicit else 3))
        expected = _crystal(length, explicit)
        assert_array_equal(crystal.reference_uc.a, [3, 3, 6])
        assert_allclose(crystal.getInitialParameters(), [length])
        assert_allclose(crystal.F(*hkl), expected.F(*hkl), atol=1e-9, rtol=2e-10)
        assert_allclose(
            crystal["film"].height_absolute, expected["film"].height_absolute
        )
    crystal.setFitErrors([0.023])
    assert_allclose(crystal.getFitErrors(), [0.023])
    with pytest.raises(ValueError, match="positive"):
        crystal.setParameters([-1.0])
    assert_allclose(crystal.getInitialParameters(), [6.0])


def test_mixed_termination_thickness_uses_separate_film_references():
    """A termination's c length selects its own reference and atom mapping."""
    cell = layered_cell(3, "film")
    bank = generate_surface_termination_cells(cell, cell.layers)
    layer = next(iter(bank))
    double = cell.supercell((1, 1, 2))
    bank[layer] = generate_surface_termination_cells(double, cell.layers)[layer]
    surface = SkellamSurface(bank, boundary=LegacySurfaceBoundary(), name="cap")
    film = Film(cell, width_layers=10, name="film")
    film.createLayers()
    surface.stack_on(0., film.height_absolute, film.end_layer_number,
                     below_state=film.layer_state, below_component=film)
    cell.basis[:, 6] = [.4, .7, .9]
    surface.createLayers()
    for key, ref in surface._film_termination_ucs.items():
        slab = cell.supercell((1, 1, 2 if key == layer else 1))
        fresh = generate_surface_termination_cells(slab, cell.layers)[key]
        assert_allclose(ref.basis, fresh.basis, atol=1e-12)


def test_invalid_link_is_atomic_and_initial_unifies_lengths():
    """Diagnose mismatched material lengths before registering any local targets."""
    crystal = _crystal(6.2, False)
    targets = {
        "film": {"cell": "unitcell", "lattice": "c"},
        "junction": {"cell": "bottom", "lattice": "c"},
    }
    with pytest.raises(ValueError, match="initial"):
        crystal.addFitParameter(targets, (5.0, 7.0), name="shared_c")
    assert list(crystal.fitparnames) == []
    crystal.addFitParameter(targets, (5.0, 7.0), name="shared_c", initial=6.12)
    assert_allclose(crystal.getInitialParameters(), [6.12])
    assert_allclose(crystal["junction"].uc_bottom.a[2], 6.12)


def test_cell_length_preserves_fractional_sites_and_fit_restart():
    """Restore a fitted length and its error using the parameter dictionary."""
    cell = layered_cell(2, "material")
    before = cell.basis.copy()
    cell.addFitParameter({"lattice": "a"}, (2.8, 3.5), name="inplane")
    cell.setFitParameters([3.107])
    cell.setFitErrors([0.01])
    assert_array_equal(before, cell.basis)
    fresh = layered_cell(2, "material")
    fresh.parametersFromDict(cell.parametersToDict())
    assert_allclose(fresh.a, [3.107, 3.0, 6.0])
    assert_allclose(fresh.getInitialParameters(), [3.107])
    assert_allclose(fresh.getFitErrors(), [0.01])
