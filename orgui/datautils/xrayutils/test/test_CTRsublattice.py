"""Scientific contracts for shared-geometry terminal sublattice material.

Lengths are Angstrom; input HKL is reference r.l.u.; amplitudes are electrons.
The explicit flat-film oracle uses ordinary zero-occupancy atom tables and never
calls the sublattice assembler or its finite-state material planner.
"""

import copy
import pickle
from contextlib import ExitStack

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal

from ..CTRcalc import SXRDCrystal
from ..CTRdistributions import PoissonProfile, RecenteredSkellamProfile
from ..CTRfilm import EpitaxyInterface, Film, PoissonSurface, SkellamSurface
from ..CTRfilm import SublatticeFilm
from ..CTRuc import HAS_CPP_ACCEL, UnitCell


def _cell(positions=(0., .5), name='material', c=6.):
    cell = UnitCell([3., 3., c], [90., 90., 90.], name=name)
    elements = ('C', 'O', 'Ni')
    for i, z in enumerate(positions):
        cell.addAtom(elements[i], [.13 + .11*i, .07*i, z], .2, .3, 1., layer=i)
        cell.layerpos[float(i)] = z
    cell.basis_0[:] = cell.basis
    return cell


def _hkl():
    return np.array([0., 0., .7, 1.]), np.array([0., 0., -.3, 0.]), np.array([
        .31, .87, 1.13, 2.19])


def _surface(cell, profile):
    cls = PoissonSurface if isinstance(profile, PoissonProfile) else SkellamSurface
    return cls(cell, profile=copy.deepcopy(profile), name='surface')


def _group(profiles, *, positions=(0., .5), width=24, interface_width=0.,
           strain=1., offset=0., translation=(0., 0., 1.), film_c=6., bulk_c=6.):
    cell = _cell(positions, c=film_c)
    bulk = _cell(positions, name='bulk', c=bulk_c)
    cell.stacking_translation = translation
    bulk.stacking_translation = translation
    parts = cell.define_sublattices({f'site{i}': [i] for i in range(len(positions))})
    branches = {
        name: (Film(selection, width_layers=width),
               None if profile is None else _surface(selection, profile))
        for (name, selection), profile in zip(parts.items(), profiles, strict=True)
    }
    group = SublatticeFilm(branches, name='film')
    interface = EpitaxyInterface(cell, bulk, name='interface')
    interface.basis[:] = [interface_width, .13, strain, offset]
    xtal = SXRDCrystal(bulk, interface, group, stacking=np.array([1, 2]))
    xtal.setEnergy(10000.)
    return xtal


def _unsplit(profile, *, positions=(0., .5), width=24, interface_width=0.,
             strain=1., offset=0., translation=(0., 0., 1.), film_c=6., bulk_c=6.):
    cell = _cell(positions, c=film_c)
    bulk = _cell(positions, name='bulk', c=bulk_c)
    cell.stacking_translation = translation
    bulk.stacking_translation = translation
    interface = EpitaxyInterface(cell, bulk, name='interface')
    interface.basis[:] = [interface_width, .13, strain, offset]
    film = Film(cell, width_layers=width, name='film')
    components = [interface, film]
    if profile is not None:
        components.append(_surface(cell, profile))
    result = SXRDCrystal(bulk, *components, stacking=np.arange(1, len(components)+1))
    result.setEnergy(10000.)
    return result


def _flat_masked(width, occupied, positions=(0., .5), *, interface_width=0.,
                 strain=1., offset=0., film_c=6., bulk_c=6.,
                 translation=(0., 0., 1.)):
    cell = _cell(positions, c=film_c)
    bulk = _cell(positions, name='bulk', c=bulk_c)
    cell.stacking_translation = translation
    bulk.stacking_translation = translation
    cell.basis[:, 6] = 0.
    cell.basis[list(occupied), 6] = 1.
    cell.basis_0[:] = cell.basis
    interface = EpitaxyInterface(cell, bulk, name='interface')
    interface.basis[:] = [interface_width, .13, strain, offset]
    film = Film(cell, width_layers=width, name='film')
    result = SXRDCrystal(bulk, interface, film, stacking=np.array([1, 2]))
    result.setEnergy(10000.)
    return result


def _assert_same_optical_material(actual, expected):
    ap = actual.dwba._atomic_model_snapshot()[2]
    ep = expected.dwba._atomic_model_snapshot()[2]
    # Samples can be refined differently. Compare the piecewise-constant
    # physical material on the union of conservative interfaces, including
    # the substrate and vacuum half-spaces.
    edges = np.unique(np.r_[ap.boundaries, ep.boundaries])
    points = np.r_[edges[0]-1., (edges[:-1]+edges[1:])/2., edges[-1]+1.]
    ai = np.searchsorted(ap.boundaries, points, side='right')
    ei = np.searchsorted(ep.boundaries, points, side='right')
    assert_allclose(ap.values[ai, 1:], ep.values[ei, 1:],
                    rtol=2e-10, atol=2e-14)


@pytest.mark.parametrize('profile', [None, PoissonProfile(-.7, .3),
                                    RecenteredSkellamProfile(1., .3, .2)])
@pytest.mark.parametrize('geometry', [
    {}, {'positions': (.1, .37, .8), 'interface_width': .2, 'strain': .4,
         'offset': .07, 'translation': (.25, -.125, 1.)},
    {'positions': (.1, .37, .8), 'interface_width': .3, 'strain': .3,
     'offset': -.11, 'film_c': 7.1, 'bulk_c': 6.2},
])
def test_equal_profiles_recover_unsplit_material(profile, geometry):
    """A partition changes neither the lattice nor any full-material observable."""
    count = len(geometry.get('positions', (0., .5)))
    actual = _group([profile]*count, **geometry)
    expected = _unsplit(profile, **geometry)
    assert_allclose(actual.F(*_hkl()), expected.F(*_hkl()), rtol=2e-10, atol=2e-9)
    z = np.linspace(-12., 90., 141)
    assert_allclose(actual.zDensity_G(z, 0, 0), expected.zDensity_G(z, 0, 0),
                    rtol=2e-10, atol=2e-10)
    _assert_same_optical_material(actual, expected)


def test_nearly_equal_branches_preserve_shared_optical_profile():
    """Splitting a common distribution during a fit preserves its XRR limit."""
    geometry = dict(positions=(.1, .37, .8), interface_width=.3, strain=.3,
                    offset=-.11, film_c=7.1, bulk_c=6.2)
    profile = PoissonProfile(-.7, .3)
    actual = _group([profile, profile, PoissonProfile(-.7 + 1e-10, .3)], **geometry)
    angles = np.linspace(.005, .04, 21)
    expected = _unsplit(profile, **geometry).specular_reflectivity(angles)
    assert_allclose(actual.specular_reflectivity(angles), expected, rtol=1e-8)
    assert_allclose(actual.dwba.profile.freeze().reflectivity(angles), expected,
                    rtol=1e-8)


def test_sublattice_height_cache_reweights_and_tracks_site_changes(monkeypatch):
    """Reusing height profiles must preserve rate and atomic parameter updates."""
    from .._CTRsublattice import _SublatticeStatePlan

    original = _SublatticeStatePlan._branch_profiles
    builds = []

    def counted(*args):
        builds.append(1)
        return original(*args)

    monkeypatch.setattr(_SublatticeStatePlan, '_branch_profiles', counted)
    sample = _group([PoissonProfile(.25, 0.)] * 2)
    initial = sample.dwba._atomic_model_snapshot()[2].values.copy()
    for branch in ('site0', 'site1'):
        sample['film'][branch]['surface'].basis[0] = .4
    changed = sample.dwba._atomic_model_snapshot()[2]
    assert len(builds) == 1
    assert not np.array_equal(initial, changed.values)
    _assert_same_optical_material(sample, _unsplit(PoissonProfile(.4, 0.)))
    sample['film'].unitcell.basis[1, 6] = .5
    edited = sample.dwba._atomic_model_snapshot()[2]
    assert len(builds) == 2
    assert not np.array_equal(edited.values, changed.values)
    sample.dwba.clear_cache()
    fresh = sample.dwba._atomic_model_snapshot()[2]
    assert len(builds) == 3
    assert_array_equal(edited.values, fresh.values)
    assert_array_equal(edited.boundaries, fresh.boundaries)


def test_different_profiles_against_explicit_flat_films():
    """Independent growth and etching match ordinary atom sums at each height."""
    actual = _group([PoissonProfile(.25, 0.), PoissonProfile(-.35, 0.)])
    common = _flat_masked(24, []).F(*_hkl())
    a = (.75*_flat_masked(24, [0]).F(*_hkl())
         + .25*_flat_masked(25, [0]).F(*_hkl()))
    b = (.65*_flat_masked(24, [1]).F(*_hkl())
         + .35*_flat_masked(23, [1]).F(*_hkl()))
    assert_allclose(actual.F(*_hkl()), a+b-common, rtol=2e-10, atol=2e-9)


def test_three_sharp_branches_with_distinct_widths():
    """Different fronts preserve the full nonuniform cycle through empty planes."""
    positions = (.1, .35, .8)
    actual = _group([None]*3, positions=positions)
    widths = (24, 25, 26)
    for i, width in enumerate(widths):
        actual['film'][f'site{i}']['film'].basis[0] = width
    common = _flat_masked(24, [], positions).F(*_hkl())
    expected = sum(_flat_masked(w, [i], positions).F(*_hkl())
                   for i, w in enumerate(widths)) - 2*common
    assert_allclose(actual.F(*_hkl()), expected, rtol=2e-10, atol=2e-9)


def test_exhaustion_removes_only_selected_branch():
    """A deeply etched branch cannot remove sibling atoms or bulk material."""
    actual = _group([PoissonProfile(-100., 0.), None])
    expected = _flat_masked(24, [1])
    assert_allclose(actual.F(*_hkl()), expected.F(*_hkl()), rtol=2e-10, atol=2e-9)
    stats = actual.surface_height_statistics(surface='film')
    assert not stats['site0']['remaining_inventory']
    assert stats['site1']['remaining_inventory']['O'] > 0.


def _over_lower_film(*, exhausted, ordinary=False):
    bulk = _cell(name='bulk')
    lower = _cell(name='lower_material')
    upper = _cell(name='upper_material')
    interface0 = EpitaxyInterface(lower, bulk, name='bottom_interface')
    lower_film = Film(lower, width_layers=16, name='lower')
    if ordinary:
        upper.basis[:, 6] = 0.
        upper.basis_0[:] = upper.basis
        top = Film(upper, width_layers=24, name='film')
    else:
        parts = upper.define_sublattices({'site0': [0], 'site1': [1]})
        top = SublatticeFilm({
            name: (Film(part, width_layers=24),
                   _surface(part, PoissonProfile(-100., 0.)) if exhausted else None)
            for name, part in parts.items()
        }, name='film')
    interface1 = EpitaxyInterface(upper, lower, name='top_interface')
    result = SXRDCrystal(bulk, interface0, lower_film, interface1, top,
                          stacking=np.array([1, 2, 3, 4]))
    result.setEnergy(10000.)
    return result


def test_exhaustion_protects_underlying_finite_film():
    """Upper branch exhaustion leaves the lower Film and reference closure intact."""
    actual = _over_lower_film(exhausted=True)
    expected = _over_lower_film(exhausted=False, ordinary=True)
    assert_allclose(actual.F(*_hkl()), expected.F(*_hkl()), rtol=2e-10, atol=2e-9)
    z = np.linspace(-10., 110., 101)
    assert_allclose(actual.zDensity_G(z, 0, 0), expected.zDensity_G(z, 0, 0),
                    rtol=2e-10, atol=2e-10)


def test_explicit_branch_state_against_distinct_flat_heights():
    """State indices count parent planes including each branch's empty planes."""
    original = _group([None, None])
    actual = original.sublattice_height_state(
        component='film', indices={'site0': 1, 'site1': -2})
    common = _flat_masked(24, []).F(*_hkl())
    expected = (_flat_masked(25, [0]).F(*_hkl())
                + _flat_masked(22, [1]).F(*_hkl()) - common)
    assert_allclose(actual.F(*_hkl()), expected, rtol=2e-10, atol=2e-9)


@pytest.mark.skipif(not HAS_CPP_ACCEL, reason='DWBA requires native extension')
@pytest.mark.parametrize('profile', [None, RecenteredSkellamProfile(1., .2, .3)])
@pytest.mark.parametrize('geometry', [{}, {
    'positions': (.1, .37, .8), 'interface_width': .3, 'strain': .3,
    'offset': -.11, 'film_c': 7.1, 'bulk_c': 6.2,
    'translation': (.25, -.125, 1.),
}])
def test_shared_optical_stack_reproduces_unsplit_dwba(profile, geometry):
    """Sublattice records scatter in one shared, fully occupied wavefield."""
    count = len(geometry.get('positions', (0., .5)))
    actual = _group([profile]*count, **geometry)
    expected = _unsplit(profile, **geometry)
    for crystal in (actual, expected):
        crystal.dwba.set_ctr_geometry(alpha_i=.03)
    assert_allclose(actual.dwba.evaluate(*_hkl()).F_effective,
                    expected.dwba.evaluate(*_hkl()).F_effective,
                    rtol=3e-9, atol=3e-8)


def _mean_flat_atoms(states, geometry):
    """Average independent ordinary-film atoms under one complete optical stack."""
    from ..CTRfilm import _FrozenMaterial

    common = _flat_masked(24, [], **geometry)
    common.apply_stacking()
    interface = common['interface']
    protected = [*interface.bottom_layers, *interface._reference_layers]
    upper = []
    for atom, heights in enumerate(states):
        for width, probability in heights:
            flat = _flat_masked(width, [atom], **geometry)
            flat.apply_stacking()
            for original in [*flat['interface'].top_layers, *flat['film'].layer_ucs]:
                cell = copy.copy(original)
                cell.coherentDomainOccupancy = (
                    np.asarray(original.coherentDomainOccupancy)*probability)
                upper.append(cell)
    area = common.uc_bulk.uc_area
    result = SXRDCrystal(common.uc_bulk,
                          _FrozenMaterial(protected, 'interface', area),
                          _FrozenMaterial(upper, 'film', area))
    result.weights[:] = 1.
    result.weights_0[:] = 1.
    result.setEnergy(10000.)
    return result


@pytest.mark.parametrize('geometry', [{}, {
    'interface_width': .3, 'strain': .3, 'offset': -.11,
    'film_c': 7.1, 'bulk_c': 6.2,
}])
@pytest.mark.parametrize('batch', [False, True])
def test_distinct_supports_share_mean_native_optical_material(geometry, batch):
    """Different marginal supports form the same physical mean atom inventory."""
    actual = _group([PoissonProfile(.25, 0.), PoissonProfile(-1.35, 0.)], **geometry)
    expected = _mean_flat_atoms([[(24, .75), (25, .25)],
                                 [(23, .65), (22, .35)]], geometry)
    assert_allclose(actual.F(*_hkl()), expected.F(*_hkl()), rtol=2e-10, atol=2e-9)
    _assert_same_optical_material(actual, expected)
    if HAS_CPP_ACCEL:
        for crystal in (actual, expected):
            crystal.dwba.set_ctr_geometry(alpha_i=.03)
        with ExitStack() as stack:
            if batch:
                stack.enter_context(actual.dwba.batch())
                stack.enter_context(expected.dwba.batch())
            assert_allclose(actual.dwba.evaluate(*_hkl()).F_effective,
                            expected.dwba.evaluate(*_hkl()).F_effective,
                            rtol=3e-9, atol=3e-8)


@pytest.mark.parametrize('conversion', [copy.deepcopy, lambda x: pickle.loads(
    pickle.dumps(x))])
def test_copy_retains_canonical_site_writes(conversion):
    """Detached copies retain one parent, and selected edits update live atoms."""
    original = _group([None, None])
    actual = conversion(original)
    selected = actual['film']['site1']['unitcell']
    assert selected.parent is actual['interface'].uc_top
    before = actual.F(*_hkl())
    selected.set_atom_values([0], ['oDW'], [.9])
    assert selected.parent.basis[1, 5] == .9
    assert original['film'].unitcell.basis[1, 5] == .3
    assert np.max(abs(actual.F(*_hkl())-before)) > 1e-6
    with pytest.raises(ValueError):
        selected.basis[0, 3] = .2


def test_local_atomic_fit_has_one_canonical_coordinate():
    """Interface and branch references must not duplicate one fitted atom field."""
    actual = _group([None, None])
    selected = actual['film']['site1']['unitcell']
    selected.addFitParameter(([0], ['oDW']), limits=(0., 2.), name='oxygen_dw')
    assert actual.fitparnames == ['oxygen_dw']
    actual.setParameters([.7])
    assert selected.parent.basis[1, 5] == .7
    fresh = _group([None, None])
    fresh['film']['site1']['unitcell'].set_atom_values([0], ['oDW'], [.7])
    assert_allclose(actual.F(*_hkl()), fresh.F(*_hkl()), rtol=2e-12, atol=2e-11)


@pytest.mark.parametrize('partition', [
    {'a': [0], 'b': [0, 1]}, {'a': [0]}, {'a': [-1], 'b': [0, 1]},
    {'a': [0.], 'b': [1]}, {'a': [], 'b': [0, 1]},
])
def test_rejects_nonpartitioned_atom_ownership(partition):
    """No omitted or duplicated atomic population is silently introduced."""
    with pytest.raises(ValueError):
        _cell().define_sublattices(partition)


def test_named_selections_preserve_parent_geometry_and_remap():
    """Selection metadata survives supported atom reordering and supercells."""
    cell = _cell()
    parts = cell.define_sublattices({'a': [0], 'b': [1]})
    assert cell['a'] is parts['a']
    assert_array_equal(parts['a'].layers, [0., 1.])
    assert parts['a'].layer_cycle == cell.layer_cycle
    cell._reorder_atoms(np.array([1, 0]))
    assert cell['a'].names == ['C']
    expanded = cell.supercell((1, 1, 2))
    assert expanded['a'].names == ['C', 'C']


def test_parallel_front_has_no_implicit_joint_height_state():
    """Every explicit state must specify each branch's structural height."""
    actual = _group([None, None])
    with pytest.raises(ValueError, match='every sublattice'):
        actual.sublattice_height_state(component='film', indices={'site0': 0})
    explicit = actual.sublattice_height_state(
        component='film', indices={'site0': 0, 'site1': 0})
    assert_allclose(explicit.F(*_hkl()), actual.F(*_hkl()), atol=2e-10)


def test_native_and_python_selected_material_agree(monkeypatch):
    """Sparse material assembly does not depend on the selected atomic kernel."""
    from .. import CTRuc

    actual = _group([PoissonProfile(.25, 0.),
                     RecenteredSkellamProfile(1., .1, .2)])
    native = actual.F(*_hkl())
    monkeypatch.setattr(CTRuc, 'CTR_ACCEL_BACKEND', 'numpy')
    assert_allclose(actual.F(*_hkl()), native, rtol=2e-10, atol=2e-9)


def test_repeated_parameter_history_and_shared_atom_fit():
    """A fitted branch changes live source atoms after several parameter visits."""
    actual = _group([PoissonProfile(.25, 0.), PoissonProfile(-.35, 0.)])
    actual['film']['site1']['unitcell'].addFitParameter(
        ([0], ['oDW']), limits=(0., 2.), name='oxygen_dw')
    actual['film']['site0']['surface'].addFitParameter(
        'W', limits=(-1., 1.), name='carbon_growth')
    actual.getInitialParameters()
    for dw, growth in ((.9, -.1), (.5, .7), (.3, .25)):
        mapping = {'oxygen_dw': dw, 'carbon_growth': growth}
        actual.setParameters([mapping[name] for name in actual.fitparnames])
        fresh = _group([PoissonProfile(growth, 0.), PoissonProfile(-.35, 0.)])
        fresh['film']['site1']['unitcell'].set_atom_values([0], ['oDW'], [dw])
        assert_allclose(actual.F(*_hkl()), fresh.F(*_hkl()), atol=2e-9, rtol=2e-10)


def test_root_tuple_targets_share_surface_parameters_and_map_local_atoms():
    """Tuple targets compile to one shared rate and one canonical local-site DW."""
    profile = RecenteredSkellamProfile(1., .2, .3)
    actual = _group([profile, profile])
    rate_prior = ('normal', .2, .1)
    dw_prior = ('normal', .3, .2)
    actual.addFitParameter({
        ('film', 'site0', 'surface'): {'par': 'k_up'},
        ('film', 'site1', 'surface'): {'par': 'k_up'},
    }, limits=(0., 2.), name='shared_rate', prior=rate_prior)
    actual.addFitParameter({
        ('film', 'site1', 'unitcell'): {'atoms': [0], 'par': ['oDW']},
    }, limits=(0., 2.), name='selected_dw', prior=dw_prior)
    assert actual.fitparnames == ['shared_rate', 'selected_dw']
    assert_array_equal(actual.priors, [rate_prior, dw_prior])
    assert_allclose(actual.getInitialParameters(), [.2, .3])
    actual.setParameters([.55, .8])
    for name in ('site0', 'site1'):
        surface = actual['film', name, 'surface']
        assert surface.basis[surface.parameterLookup['k_up']] == .55
    assert actual['interface'].uc_top.basis[1, 5] == .8
    actual.setFitErrors([.04, .07])
    assert_allclose(actual.getFitErrors(), [.04, .07])
    actual.setLimits([(0., 1.), (.1, 1.5)])
    _, low, high = actual.getStartParamAndLimits()
    assert_allclose(low, [0., .1])
    assert_allclose(high, [1., 1.5])
    expected = _group([RecenteredSkellamProfile(1., .55, .3)]*2)
    expected['film']['site1']['unitcell'].set_atom_values([0], ['oDW'], [.8])
    assert_allclose(actual.F(*_hkl()), expected.F(*_hkl()), rtol=2e-10, atol=2e-9)


@pytest.mark.parametrize('profile', [None, RecenteredSkellamProfile(1., .2, .3)])
def test_common_outer_domains_preserve_offspecular_rotation(profile):
    """An asymmetric rod sees the same coherent rotated material in every path."""
    actual = _group([profile]*2)
    expected = _unsplit(profile)
    rotation = np.array([[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]])
    domains = [(np.eye(3), .65), (rotation, .35)]
    for crystal in (actual, expected):
        for index in range(len(crystal.uc_surface_list)):
            crystal.setDomain(index, domains)
    assert_allclose(actual.F(*_hkl()), expected.F(*_hkl()), rtol=2e-10, atol=2e-9)
    if HAS_CPP_ACCEL:
        for crystal in (actual, expected):
            crystal.dwba.set_ctr_geometry(alpha_i=.03)
        assert_allclose(actual.dwba.evaluate(*_hkl()).F_effective,
                        expected.dwba.evaluate(*_hkl()).F_effective,
                        rtol=3e-9, atol=3e-8)


def test_branch_cannot_supply_an_outgoing_epitaxial_state():
    """A cap cannot choose the terminating geometry of the last sibling."""
    actual = _group([None, None])
    cap = Film(_cell(), width_layers=4, name='cap')
    capped = SXRDCrystal(actual.uc_bulk, *actual.uc_surface_list, cap,
                         stacking=np.array([1, 2, 3]))
    capped.setEnergy(10000.)
    with pytest.raises(ValueError, match='terminal'):
        capped.F(*_hkl())


@pytest.mark.parametrize('rates', [(.2, .2), (.2, .4)])
def test_branch_mutation_is_validated_before_plan_coalescing(rates):
    """A cached geometry/profile key cannot hide unsupported new branch order."""
    actual = _group([RecenteredSkellamProfile(1., rate, .3) for rate in rates])
    actual.F(*_hkl())
    actual['film']['site1']['surface'].setCrystallinityProfile(PoissonProfile(1., .5))
    with pytest.raises(ValueError, match='order'):
        actual.F(*_hkl())
