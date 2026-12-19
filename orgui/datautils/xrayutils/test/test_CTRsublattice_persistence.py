"""Native sublattice ownership and fit companion round trips."""

import copy
import json

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal

from ..CTRcalc import SXRDCrystal
from ..CTRdistributions import PoissonProfile, RecenteredSkellamProfile
from ..CTRfilm import (
    EpitaxyInterface, Film, PoissonSurface, SkellamSurface, SublatticeFilm,
)
from ._poisson_oracle import layered_cell


def _crystal(*, fixed=False, fit=False):
    bulk = layered_cell(name='substrate')
    material = layered_cell(name='material')
    parts = material.define_sublattices({'cation': [0], 'anion': [1]})
    branches = {}
    for name, part in parts.items():
        width = {'endpoint_layers': 20} if fixed else {'width_layers': 20}
        film = Film(part, **width)
        surface = (SkellamSurface(part, profile=RecenteredSkellamProfile(1, .3, .2))
                   if name == 'cation' else
                   PoissonSurface(part, profile=PoissonProfile(-.8, .2)))
        branches[name] = film, surface
    group = SublatticeFilm(branches, name='film')
    interface = EpitaxyInterface(material, bulk, name='interface')
    interface.basis[:] = [.2, .1, .7, .03]
    interface.basis_0 = interface.basis.copy()
    crystal = SXRDCrystal(bulk, interface, group, stacking=np.array([1, 2]))
    crystal.setEnergy(10000.)
    if fit:
        group['cation']['surface'].addFitParameter('k_up', (0, 2), name='up')
        group['anion']['unitcell'].addFitParameter(([0], ['oDW']), (0, 2), name='dw')
    return crystal


@pytest.mark.parametrize('fixed', [False, True])
@pytest.mark.parametrize('errors', [False, True])
def test_text_roundtrip_retains_shared_parent_and_atomic_predictions(fixed, errors):
    """Canonical material is stored once even with two different surface models."""
    source = _crystal(fixed=fixed)
    if errors:
        source['film']['cation']['surface'].errors = np.full(4, .01)
    text = source.toStr(showErrors=errors)
    assert '"version": 3' in text
    assert text.count('ParentUnitCell material') == 1
    assert 'TopUnitCellRef ["film", "unitcell"]' in text
    restored = SXRDCrystal.fromStr(text)
    parent = restored['film']['unitcell']
    assert restored['interface'].uc_top is parent
    assert restored['interface'].uc_bottom is restored['bulk']
    assert restored['film']['anion']['unitcell'] is parent['anion']
    assert_array_equal(parent['anion'].indices, [1])
    hkl = ([.3, .7], [.2, -.4], [.7, 1.31])
    assert_allclose(restored.F(*hkl), source.F(*hkl), rtol=1e-12, atol=1e-12)
    if errors:
        assert_allclose(restored['film']['cation']['surface'].errors, .01)


@pytest.mark.parametrize('extension', ['xtal', 'xpr'])
def test_file_and_fit_companion_roundtrip(tmp_path, extension):
    """Canonical atomic and local surface fit parameters resume together."""
    source = _crystal(fit=True)
    values = source.getInitialParameters()
    source.setParameters(values)
    path = tmp_path / f'film.{extension}'
    source.toFile(path, fit_settings=True)
    restored = SXRDCrystal.fromFile(path, fit_settings=True)
    assert restored.fitparnames == source.fitparnames
    assert_allclose(restored.getInitialParameters(), values)
    assert restored['interface'].uc_top is restored['film'].unitcell
    assert_allclose(restored.F([.3], [.2], [.7]), source.F([.3], [.2], [.7]))
    changed = restored.getInitialParameters() + .02
    restored.setParameters(changed)
    assert_allclose(restored.getInitialParameters(), changed)


@pytest.mark.parametrize('replacement', ['["missing"]', '["film"]'])
def test_unresolved_or_noncell_reference_is_rejected(replacement):
    """References cannot silently load as disconnected material copies."""
    text = _crystal().toStr().replace('["film", "unitcell"]', replacement)
    with pytest.raises(ValueError, match='reference'):
        SXRDCrystal.fromStr(text)


def test_v3_component_cannot_be_loaded_under_legacy_header():
    """A comment-skipping old reader also meets an unknown component class."""
    text = _crystal().toStr().replace('"version": 3', '"version": 1')
    with pytest.raises(ValueError, match='v3'):
        SXRDCrystal.fromStr(text)


def test_named_bulk_selections_roundtrip_without_splitting_the_bulk():
    """Atomic selection names are general and preserve ordinary calculations."""
    bulk = layered_cell(name='bulk')
    bulk.define_sublattices({'A': [0], 'B': [1]})
    source = SXRDCrystal(bulk)
    source.setEnergy(10000)
    restored = SXRDCrystal.fromStr(source.toStr())
    assert_array_equal(restored['bulk']['A'].indices, [0])
    assert_allclose(restored.F([.3], [.2], [.7]), source.F([.3], [.2], [.7]))


def test_companion_digest_rejects_changed_text(tmp_path):
    """A stale fit definition cannot attach to edited branch definitions."""
    source = _crystal(fit=True)
    path = tmp_path / 'film.xtal'
    source.toFile(path, fit_settings=True)
    text = path.read_text().replace('nominal 20', 'nominal 21', 1)
    path.write_text(text)
    with pytest.raises(ValueError, match='Stale'):
        SXRDCrystal.fromFile(path, fit_settings=True)


def test_companion_membership_validation():
    """Fit targets cannot be rebound to another atomic partition."""
    source = _crystal(fit=True)
    values = copy.deepcopy(source['film'].parametersToDict())
    values['branches']['cation']['atoms'] = np.array([1])
    with pytest.raises(ValueError, match='memberships'):
        source['film'].parametersFromDict(values)


def test_duplicate_parent_metadata_is_rejected():
    """Duplicated parent partition declarations are not silently ignored."""
    source = _crystal()
    text = source.toStr()
    marker = '// Sublattices ' + json.dumps({'cation': [0], 'anion': [1]})
    text = text.replace(marker, marker + '\n' + marker, 1)
    with pytest.raises(ValueError, match='Duplicate sublattice'):
        SXRDCrystal.fromStr(text)


def test_reference_to_underlying_film_keeps_one_shared_cell():
    """The common incoming interface can attach to a finite ordinary film."""
    seed = _crystal()
    bulk, group = seed['bulk'], seed['film']
    middle = layered_cell(name='middle_material')
    lower = EpitaxyInterface(middle, bulk, name='lower_interface')
    middle_film = Film(middle, name='middle', width_layers=30)
    upper = EpitaxyInterface(group.unitcell, middle, name='upper_interface')
    source = SXRDCrystal(bulk, lower, middle_film, upper, group,
                         stacking=np.arange(1, 5))
    source.setEnergy(10000)
    text = source.toStr()
    assert 'BottomUnitCellRef ["middle", "unitcell"]' in text
    restored = SXRDCrystal.fromStr(text)
    assert restored['upper_interface'].uc_bottom is restored['middle'].unitcell
    assert restored['upper_interface'].uc_top is restored['film'].unitcell
    assert_allclose(restored.F([.3], [.2], [.7]), source.F([.3], [.2], [.7]),
                    rtol=1e-12, atol=1e-12)


def test_sharp_branch_roundtrip():
    """An absent surface is a supported sharp branch, not a missing definition."""
    source = _crystal()
    source['film']['anion'].surface = None
    restored = SXRDCrystal.fromStr(source.toStr())
    assert restored['film']['anion']['surface'] is None
    assert_allclose(restored.F([.3], [.2], [.7]), source.F([.3], [.2], [.7]),
                    rtol=1e-12, atol=1e-12)
