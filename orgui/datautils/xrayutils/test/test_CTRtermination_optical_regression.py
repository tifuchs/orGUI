"""Direct optical regression for a collapsed reconstructed termination slab.

No external measurement files are used. Lengths are Angstrom, front offsets
count parent structural planes, and electron density is electrons/Angstrom^3.
"""

import copy

import numpy as np
from numpy.testing import assert_allclose

from ..CTRcalc import SXRDCrystal
from ..CTRdistributions import RecenteredSkellamProfile
from ..CTRfilm import EpitaxyInterface, Film, SkellamSurface
from ..CTRuc import UnitCell
from ..CTRutil import generate_surface_termination_cells
from .._CTRoptical_snapshot import freeze_model


def _porous_interface_crystal(metadata=False):
    """Place an incomplete four-plane reconstruction at the first Film planes."""
    parent = UnitCell([3., 3., 8.], [90., 90., 90.], name='material')
    for i, element in enumerate(('La', 'Ni', 'O', 'C')):
        parent.addAtom(element, [.13*i, .07*i, i/4], .3, .4, 1., layer=i+1)
        parent.layerpos[float(i+1)] = i/4
    bulk = copy.deepcopy(parent)
    bulk.name = 'bulk'
    interface = EpitaxyInterface(parent, bulk, name='interface')
    interface.basis[:] = [.3, -.4, 1., .05]
    film = Film(parent, width_layers=24, name='film')
    bank = generate_surface_termination_cells(parent, parent.layers)
    for cell in bank.values():
        # A legacy reconstructed bank can retain a complete four-plane slab
        # while encoding all atoms with a single termination selector label.
        # Its shifted atom prevents exact native-motif metadata recovery.
        cell.basis[0, 3] += .017
        cell.basis_0 = cell.basis.copy()
        if not metadata:
            cell.__dict__.pop('_crystallinity_atom_layers', None)
            cell.__dict__.pop('_optical_plane_geometry', None)
    surface = SkellamSurface(bank, name='surface',
                             profile=RecenteredSkellamProfile(offset=-13.))
    crystal = SXRDCrystal(bulk, interface, film, surface,
                          stacking=np.array([1, 2, 3]))
    crystal.setEnergy(10000.)
    return crystal


def test_optical_snapshot_does_not_subtract_an_absent_reconstruction_slab():
    """Optical freezing itself must not create negative near-interface matter."""
    crystal = _porous_interface_crystal()
    # Keep this as the first calculation: the historical failure was raised
    # here directly, before any CTR comparison, by negative physical Film rho.
    snapshot = freeze_model(crystal)
    assert len(snapshot.groups) == 1
    state = snapshot.groups[0].states[0]
    assert np.isfinite(state.films['film'].rho).all()
    assert np.all(state.films['film'].rho >= 0.)
    # Full internal-plane labels would have made the historical depth check
    # require all four planes. Metadata alone cannot change surviving matter.
    expected = freeze_model(_porous_interface_crystal(metadata=True))
    expected_state = expected.groups[0].states[0]
    assert_allclose(state.profile.boundaries, expected_state.profile.boundaries)
    assert_allclose(state.profile.values, expected_state.profile.values,
                    rtol=2e-12, atol=2e-14)
    assert_allclose(state.films['film'].rho, expected_state.films['film'].rho,
                    rtol=2e-12, atol=2e-14)
    population = state.films['film'].rho[1:-1] @ np.diff(state.profile.boundaries)
    assert population > 0.  # Erasing the finite film is not an acceptable fix.

    angles = np.array([.003, .01, .03])
    bare = crystal.specular_reflectivity(angles)
    assert np.isfinite(bare).all() and np.all(bare >= 0.)
    crystal.dwba.profile.add_layer(
        'cap', anchor=('film', 'top'), material='film', thickness=2.,
        electron_density=.1, roughness=.3)
    capped = crystal.specular_reflectivity(angles)
    assert np.isfinite(capped).all() and np.all(capped >= 0.)
