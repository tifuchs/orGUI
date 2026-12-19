"""Canonical atomic selections and geometry edits across calculation APIs."""

import copy
import pickle

import numpy as np
import pytest
from numpy.testing import assert_allclose

from ..CTRcalc import SXRDCrystal
from ..CTRdistributions import PoissonProfile
from ..CTRfilm import EpitaxyInterface, Film, PoissonSurface, SublatticeFilm
from .test_CTRsublattice import _cell, _group, _hkl


def test_selected_cell_calculations_match_zero_population_parent():
    """Every exposed selection calculator operates on its selected atoms."""
    parent = _cell(positions=(0., .2, .7))
    parts = parent.define_sublattices({'a': [0, 2], 'b': [1]})
    parent.setEnergy(10000.)
    z = np.linspace(-24., 18., 71)
    for name, part in parts.items():
        expected = copy.deepcopy(parent)
        expected.basis[:, 6] = 0.
        expected.basis[part.indices, 6] = parent.basis[part.indices, 6]
        for method in ('F_uc', 'F_bulk', 'F_uc_bulk'):
            assert_allclose(getattr(part, method)(*_hkl()),
                            getattr(expected, method)(*_hkl()), atol=2e-10)
        assert_allclose(part.zDensity_G(z, 0., 0.),
                        expected.zDensity_G(z, 0., 0.), atol=2e-12)
        assert_allclose(part.zDensity_G_asbulk(z, 0., 0., noUC=4),
                        expected.zDensity_G_asbulk(z, 0., 0., noUC=4), atol=2e-12)
        assert_allclose(part.optical_profile(), expected.optical_profile(), atol=1e-15)
        assert_allclose(part.optical_profile_asbulk(noUC=4),
                        expected.optical_profile_asbulk(noUC=4), atol=1e-15)
        assert part.name == name


def test_selected_film_density_and_optics_preserve_parent_planes():
    """A branch Film's own physical helpers do not include sibling atoms."""
    parent = _cell()
    parts = parent.define_sublattices({'a': [0], 'b': [1]})
    actual = Film(parts['a'], width_layers=8)
    masked = copy.deepcopy(parent)
    masked.basis[1, 6] = 0.
    expected = Film(masked, width_layers=8)
    for film in (actual, expected):
        film.setEnergy(10000.)
    z = np.linspace(-3., 30., 51)
    assert_allclose(actual.F_uc(*_hkl()), expected.F_uc(*_hkl()), atol=2e-10)
    assert_allclose(actual.zDensity_G(z, 0., 0.), expected.zDensity_G(z, 0., 0.))
    assert_allclose(actual.optical_profile(), expected.optical_profile(), atol=1e-15)


def test_defining_partition_after_interface_construction_keeps_provenance():
    """Interface generation refreshes live site tags rather than stale split views."""
    cell, bulk = _cell(), _cell(name='bulk')
    interface = EpitaxyInterface(cell, bulk, name='interface')
    parts = cell.define_sublattices({'a': [0], 'b': [1]})
    film = SublatticeFilm({name: (
        Film(part, width_layers=24),
        PoissonSurface(part, profile=PoissonProfile(.25, 0.)))
        for name, part in parts.items()}, name='film')
    actual = SXRDCrystal(bulk, interface, film, stacking=np.array([1, 2]))
    actual.setEnergy(10000.)
    expected = _group([PoissonProfile(.25, 0.)]*2)
    assert_allclose(actual.F(*_hkl()), expected.F(*_hkl()), atol=2e-9)


def test_replacing_partition_invalidates_old_branches():
    """Previously constructed branches cannot keep stale memberships silently."""
    actual = _group([None, None])
    parent = actual['film'].unitcell
    parent.define_sublattices({'site0': [1], 'site1': [0]})
    with pytest.raises(ValueError, match='partition was replaced'):
        actual.F(*_hkl())


@pytest.mark.parametrize('convert', [copy.deepcopy,
                                    lambda x: pickle.loads(pickle.dumps(x))])
def test_membership_stays_read_only_after_copy_or_pickle(convert):
    """Copying cannot turn fixed atom ownership into a mutable public array."""
    actual = convert(_group([None, None]))
    part = actual['film']['site0']['unitcell']
    assert not part.indices.flags.writeable
    with pytest.raises(ValueError):
        part.indices[0] = 1
    with pytest.raises(AttributeError):
        part.indices = np.array([1])


def test_shared_lattice_fit_refreshes_branch_templates():
    """Changing common c rebuilds native layers and retains a fixed Q reference."""
    actual = _group([PoissonProfile(.25, 0.), PoissonProfile(-.35, 0.)])
    actual.addFitParameter({'film': {'lattice': 'c'}}, limits=(5., 8.), name='film_c')
    actual.getInitialParameters()
    for length in (6.8, 5.6, 6.):
        actual.setParameters([length])
        expected = _group([PoissonProfile(.25, 0.), PoissonProfile(-.35, 0.)],
                          film_c=length)
        assert_allclose(actual.F(*_hkl()), expected.F(*_hkl()), atol=2e-9)
        assert_allclose(actual.zDensity_G(np.linspace(-9., 90., 60), 0., 0.),
                        expected.zDensity_G(np.linspace(-9., 90., 60), 0., 0.))


def test_geometry_reuse_keeps_each_declared_exposure_policy():
    """Sharing a structural inventory cannot transfer a sibling's boundary rule."""
    from dataclasses import replace

    actual = _group([PoissonProfile(.25, 0.)]*2)
    surface = actual['film']['site1']['surface']
    surface.boundary = replace(surface.boundary, exposure_policy='preserve')
    plans = actual._surface_state_plan().plans
    assert plans['site0'].exposure_policy == 'native_or_unreconstructed'
    assert plans['site1'].exposure_policy == 'preserve'


def test_relative_parameters_on_branch_use_local_atom_indices():
    """Branch-level relative fit dispatch changes only its canonical atom site."""
    actual = _group([None, None])
    actual['film']['site1'].addRelParameter(
        ([0], ['z']), [1.], limits=(-.2, .2), name='oxygen_shift')
    assert_allclose(actual.getInitialParameters(), [0.])
    actual.setParameters([.03])
    expected = _group([None, None])
    expected['film']['site1']['unitcell'].set_atom_values([0], ['z'], [.53])
    assert_allclose(actual.F(*_hkl()), expected.F(*_hkl()), atol=2e-9)


def test_arbitrary_evaluator_cannot_be_silently_replaced_by_atom_assembly():
    """The new descriptor cannot represent an unknown nonlinear cell callback."""
    actual = _group([None, None])
    actual['film'].unitcell.F_uc = lambda h, k, ell: np.ones_like(ell)
    with pytest.raises(TypeError, match='Custom evaluators'):
        actual.F(*_hkl())


def test_rod_export_rejects_parallel_topology_explicitly():
    """Unsupported export must not drop sublattices or choose a sibling front."""
    with pytest.raises(NotImplementedError, match='parallel sublattice'):
        _group([None, None]).toRODStr()
