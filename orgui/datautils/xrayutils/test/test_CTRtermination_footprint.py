"""Finite rough surfaces may replace only a complete native reference slab."""

import copy

import numpy as np
import pytest
from numpy.testing import assert_allclose

from ..CTRcalc import SXRDCrystal
from ..CTRdistributions import PoissonProfile, RecenteredSkellamProfile
from ..CTRfilm import Film, PoissonSurface, SkellamSurface
from ..CTRstacking import LayerTransition
from ..CTRuc import UnitCell
from ..CTRutil import generate_surface_termination_cells
from .._CTRoptical_snapshot import freeze_model


def _crystal(repeats=1, remaining=1, metadata=False, kind=SkellamSurface):
    cell = UnitCell([3., 3., 8.], [90., 90., 90.], name='film_material')
    for i, element in enumerate(['La', 'Ni', 'O', 'C']):
        cell.addAtom(element, [.13*i, .07*i, i/4], .3, .4, 1., layer=i+1)
        cell.layerpos[float(i+1)] = i/4
    bulk = copy.deepcopy(cell)
    bulk.name = 'bulk'
    film = Film(copy.deepcopy(cell), width_layers=12, name='film')
    slab = cell.supercell((1, 1, repeats))
    bank = generate_surface_termination_cells(slab, cell.layers)
    for termination in bank.values():
        # A reconstructed atom position prevents legacy exact-match recovery.
        # The structural reference being replaced still spans whole cells.
        termination.basis[0, 3] += .017
        termination.basis_0 = termination.basis.copy()
        if not metadata:
            termination.__dict__.pop('_crystallinity_atom_layers', None)
            termination.__dict__.pop('_optical_plane_geometry', None)
    profile = (RecenteredSkellamProfile(offset=remaining-12)
               if kind is SkellamSurface else PoissonProfile(0., offset=remaining-12))
    surface = kind(bank, name='surface', profile=profile)
    actual = SXRDCrystal(bulk, film, surface, stacking=np.array([1, 2]))
    actual.setEnergy(10000.)
    expected = SXRDCrystal(copy.deepcopy(bulk),
                          Film(copy.deepcopy(cell), width_layers=remaining,
                               name='flat'), stacking=np.array([1]))
    expected.setEnergy(10000.)
    return actual, expected


@pytest.mark.parametrize('repeats', [1, 2])
@pytest.mark.parametrize('remaining', [1, 2, 3])
@pytest.mark.parametrize('kind', [PoissonSurface, SkellamSurface])
def test_collapsed_termination_cannot_subtract_an_incomplete_reference(
        repeats, remaining, kind):
    """Selector/order labels cannot authorize removal of absent parent layers."""
    actual, expected = _crystal(repeats, remaining, kind=kind)
    hkl = np.array([0., .7, 1.]), np.array([0., -.2, 0.]), np.array([.31, .87, 1.21])
    assert_allclose(actual.F(*hkl), expected.F(*hkl), rtol=2e-12, atol=2e-11)
    z = np.linspace(-12., 32., 151)
    assert_allclose(actual.zDensity_G(z, 0., 0.), expected.zDensity_G(z, 0., 0.),
                    rtol=2e-12, atol=2e-12)
    snapshot = freeze_model(actual)
    film = snapshot.groups[0].states[0].films['film']
    assert np.all(film.rho >= 0.)


@pytest.mark.parametrize('remaining', [1, 2, 3])
def test_metadata_cannot_change_a_termination_replacement_footprint(remaining):
    """Identical atoms consume the same native slab with or without plane labels."""
    collapsed, _ = _crystal(remaining=remaining)
    labelled, _ = _crystal(remaining=remaining, metadata=True)
    hkl = np.zeros(3), np.zeros(3), np.array([.27, .73, 1.17])
    assert_allclose(collapsed.F(*hkl), labelled.F(*hkl), rtol=2e-12, atol=2e-11)


@pytest.mark.parametrize('repeats', [1, 2])
def test_complete_reference_still_applies_the_reconstructed_atoms(repeats):
    """The eligibility fix must not discard a valid reconstructed termination."""
    remaining = repeats * 4
    actual, flat = _crystal(repeats=repeats, remaining=remaining)
    slab = flat['flat'].unitcell.supercell((1, 1, repeats))
    slab.basis[0, 3] += .017
    slab.basis_0 = slab.basis.copy()
    expected = SXRDCrystal(copy.deepcopy(flat.uc_bulk),
                          Film(slab, width_layers=remaining, name='reconstructed',
                               layer_transition=LayerTransition({4.: 1.})),
                          stacking=np.array([1]))
    expected.setEnergy(10000.)
    hkl = np.zeros(3), np.zeros(3), np.array([.31, .87, 1.21])
    assert_allclose(actual.F(*hkl), expected.F(*hkl), rtol=2e-12, atol=2e-11)
    assert np.max(abs(actual.F(*hkl) - flat.F(*hkl))) > .01


def test_selected_reference_controls_depth_in_a_mixed_termination_bank():
    """An unrelated thick termination cannot suppress a valid shallow one."""
    actual, _ = _crystal(remaining=4)
    expected, _ = _crystal(remaining=4)
    slab = actual['film'].unitcell.supercell((1, 1, 2))
    deep = generate_surface_termination_cells(slab, actual['film'].unitcell.layers)[1.]
    surface = actual['surface']
    bank = dict(surface.termination_cells)
    bank[1.] = deep  # Selected top is layer 4, whose reference remains one cell.
    surface.set_ucs(bank)
    hkl = np.zeros(3), np.zeros(3), np.array([.31, .87, 1.21])
    assert_allclose(actual.F(*hkl), expected.F(*hkl), rtol=2e-12, atol=2e-11)


@pytest.mark.filterwarnings('ignore:Legacy termination .*:UserWarning')
def test_collapsed_legacy_metadata_can_be_reloaded_without_negative_film():
    """A saved reconstruction with no optical labels retains the finite boundary."""
    actual, expected = _crystal(remaining=1)
    with pytest.warns(UserWarning, match='no internal plane metadata'):
        restored = SXRDCrystal.fromStr(actual.toStr())
    hkl = np.zeros(3), np.zeros(3), np.array([.31, .87, 1.21])
    assert_allclose(restored.F(*hkl), expected.F(*hkl), rtol=2e-12, atol=2e-11)
    snapshot = freeze_model(restored)
    assert np.all(snapshot.groups[0].states[0].films['film'].rho >= 0.)
