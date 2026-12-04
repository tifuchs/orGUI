"""Physical oracles for selected native scattering in Films and height states."""

import numpy as np
import pytest
from numpy.testing import assert_allclose

from ..CTRdistributions import PoissonProfile, RecenteredSkellamProfile
from ..CTRfilm import Film, LegacySurfaceBoundary, SkellamSurface
from ..CTRincoherent import PoissonHeightDomains, SurfaceHeightDomains
from . import _poisson_oracle
from ._surface_boundary_helpers import _bounded_model
from .test_CTRdissolution import _crystal, _hkl
from .test_CTRdomain_integration import _HKL, _QUARTER_TURN, _material, _stack, _wrapper
from .test_CTRwater import _water


def test_selected_motif_after_coherent_rows_inside_film():
    """Position atoms explicitly for each row, then coherently add the plain Films."""
    cell = _material(0)
    a = np.column_stack((np.eye(3), [.12, -.14, 0.]))
    b = np.column_stack((_QUARTER_TURN, [-.13, .07, 0.]))
    selected = np.column_stack((np.diag([-1., 1., 1.]), [.23, -.27, 0.]))
    weights = [.31, .69]
    cell.coherentDomainMatrix = [a, b]
    cell.coherentDomainOccupancy = weights.copy()
    cell.set_inc_domains([selected], [1.], names=["mirror"])
    crystal = _stack([Film(cell, width_layers=5, name="film")])

    expected = 0.
    for matrix, weight in zip((a, b), weights):
        plain = _material(0)
        xyz = plain.basis[:, 1:4] @ matrix[:, :3].T + matrix[:, 3]
        plain.basis[:, 1:4] = xyz @ selected[:, :3].T + selected[:, 3]
        plain.basis_0 = plain.basis.copy()
        expected += weight * _stack([Film(plain, width_layers=5, name="film")]).F(*_HKL)
    assert_allclose(crystal.F(*_HKL, domain_id="mirror"), expected, atol=1e-10)
    assert len(cell.coherentDomainMatrix) == 2


def test_signed_finite_interface_records_keep_their_placement():
    """When only the interface moves laterally its signed subtraction moves too."""
    crystal = _crystal(width=40, interface=True)
    hkl = np.vstack(_hkl())
    before = crystal.evaluate_kinematic(*hkl)
    delta = np.array([.27, 0., 0.])
    translated = np.exp(2j * np.pi * (delta @ hkl))
    interface = before.component("interface").amplitude
    expected = before.total + (translated - 1.) * interface
    crystal.set_component_inc_domains(
        "interface", [np.column_stack((np.eye(3), delta))], [1.], names=["shift"])
    model = _bounded_model(crystal, films=["film"], surface="surface",
                           profile=RecenteredSkellamProfile(offset=0),
                           exposure_policy="preserve", incoherent_fraction=.37)
    for cached in (True, False):
        states = list(model.iter_height_amplitudes(
            *hkl, domain_id="shift", cache_domains=cached))
        assert len(states) == 1
        assert states[0].index == 0
        assert_allclose(states[0].amplitude, expected, atol=2e-10)
    assert_allclose(model.F2(*hkl), abs(expected)**2, atol=1e-9)


@pytest.mark.parametrize("owner", ["film", "surface"])
@pytest.mark.parametrize("finite", [False, True])
def test_local_tilt_precedes_cyclic_rebasing_of_termination(owner, finite):
    """Construct each reference from a cell whose original atoms were tilted."""
    c, s = np.cos(.12), np.sin(.12)
    tilt = np.array([[1., 0., 0.], [0., c, -s], [0., s, c]])

    def model(explicit):
        film_cell, surface_cell = _material(0), _material(0)
        cell = film_cell if owner == "film" else surface_cell
        if explicit:
            fractional = cell.R_mat_inv @ tilt @ cell.R_mat
            cell.basis[:, 1:4] = cell.basis[:, 1:4] @ fractional.T
            cell.basis_0 = cell.basis.copy()
        else:
            cell.set_inc_domains(
                [np.column_stack((tilt, np.zeros(3)))], [1.], names=["tilt"])
        film = Film(film_cell, width_layers=5, name="film")
        surface = SkellamSurface(surface_cell, name="surface",
                                 boundary=LegacySurfaceBoundary(),
                                 profile=RecenteredSkellamProfile(offset=-1.25))
        crystal = _stack([film, surface])
        if finite:
            return _bounded_model(crystal, surface="surface", films=["film"],
                                  incoherent_fraction=.37)
        return SurfaceHeightDomains(crystal, surface="surface", incoherent_fraction=.37)

    selected, plain = model(False), model(True)
    for state in selected.iter_height_amplitudes(*_HKL, domain_id="tilt"):
        expected = plain.materialize_height_state(state.index).F(*_HKL)
        assert_allclose(state.amplitude, expected, atol=1e-10)
    assert_allclose(selected.F2(*_HKL), plain.F2(*_HKL), atol=1e-9)


def test_legacy_uncached_signed_heights_and_live_endpoint(monkeypatch):
    """The diagnostic builds plain Films despite an unavailable flat-state stream."""
    profile = PoissonProfile(-1.5, alpha=.6)
    width = _poisson_oracle.minimum_base_width(profile)
    crystal, surface = _poisson_oracle.poisson_crystal(profile, w_base=width)
    model = PoissonHeightDomains(crystal, surface="surface", incoherent_fraction=.37)
    hkl = _hkl()
    live = crystal.F2(*hkl)
    heights = model.height_distribution()
    assert min(p.layer_number for p in heights) < 0
    assert_allclose(sum(p.probability for p in heights), 1.)

    def unused(*args, **kwargs):
        raise AssertionError("The diagnostic used the optimized flat-state stream")

    monkeypatch.setattr(type(surface), "flat_domain_corrections", unused)
    events = []
    incoherent = 0.
    states = model.iter_height_amplitudes(
        *hkl, cache_domains=False, trace=events.append)
    for state in states:
        plain = _poisson_oracle.flat_height_crystal(state.index, w_base=width)
        expected = plain.F(*hkl)
        assert_allclose(state.amplitude, expected, atol=1e-10)
        incoherent += state.probability * abs(expected)**2
    support = {p.layer_number for p in heights if p.probability}
    assert {e.height for e in events} == support
    assert all(e.termination and e.coverage is not None for e in events)
    assert_allclose(model.F2(*hkl, cache_domains=False), .63*live + .37*incoherent)


@pytest.mark.parametrize("finite", [False, True])
def test_height_dwba_retained_facade_and_tilted_support(finite):
    """A retained facade picks up new placements while preserving support rules."""
    crystal = _crystal()
    if finite:
        model = _bounded_model(crystal, films=["film"], surface="surface")
    else:
        model = SurfaceHeightDomains(crystal, surface="surface")
    previous = model.dwba
    expected = previous.evaluate(*_hkl()).field_intensity
    tilt = np.column_stack((np.array([[1, 0, 0], [0, 0, 1], [0, -1, 0]]), np.zeros(3)))
    with pytest.raises(ValueError, match="surface normal"):
        crystal.set_component_inc_domains("film", [tilt], [1.], names=["tilted"])
    crystal.set_component_inc_domains(
        "film", [np.column_stack((np.eye(3), np.zeros(3)))], [1.], names=["straight"])
    model.validate(forward_model="dwba")
    assert previous is model.dwba
    assert_allclose(previous.evaluate(*_hkl()).field_intensity, expected)
    assert_allclose(previous.evaluate(*_hkl(), domain_id="straight").field_intensity,
                    expected)


def test_dwba_conditional_heights_linked_and_independent_domains(monkeypatch):
    """Two linked occurrences and a separate substrate give eight orientations."""
    from ..CTRcalc import SXRDCrystal

    model = _wrapper(.37)
    crystal = model.coherent_model
    crystal.dwba.set_ctr_geometry(alpha_i=.03)
    shifts = [(0., 0., 0.), (.21, .17, 0.)]
    crystal.uc_bulk.set_inc_domains(
        [np.column_stack((np.eye(3), delta)) for delta in shifts], [.2, .8],
        names=["left", "right"])
    touched = []
    materialize = SXRDCrystal._materialize_inc

    def track(parent, ids):
        if parent is crystal:
            touched.append(ids)
        return materialize(parent, ids)

    monkeypatch.setattr(SXRDCrystal, "_materialize_inc", track)
    states = dict(crystal.iter_inc_domains())
    assert len(states) == 8
    rays = _hkl()
    with model.dwba.batch():
        conditional = {ids: model.dwba.evaluate(*rays, domain_id=ids).field_intensity
                       for ids in states}
        assert_allclose(model.dwba.evaluate(*rays).field_intensity,
                        sum(states[ids]*value for ids, value in conditional.items()))
        assert_allclose(model.dwba.evaluate(*rays, domain_id="quarter").field_intensity,
                        .2 * conditional[("left", "quarter")]
                        + .8 * conditional[("quarter", "right")])
    assert len(touched) == len(states)
    assert not np.array_equal(conditional[("left", "quarter")],
                              conditional[("quarter", "right")])

    # One fresh selected parent for the conditional mean and another for
    # each of the two finite heights. A retained batch cannot satisfy them.
    touched.clear()
    events = []
    with model.dwba.batch():
        fresh = model.dwba.evaluate(*rays, domain_id=("left", "quarter"),
                                    cache_domains=False, trace=events.append)
    assert [(event.height, event.action) for event in events] == [
        (-2, "complete"), (-1, "complete")]
    assert touched == [("left", "quarter")] * 3
    assert_allclose(fresh.field_intensity, conditional[("left", "quarter")],
                    rtol=2e-10, atol=1e-18)


def test_wet_vertical_domain_shifts_mix_selected_intensities_in_either_order():
    """A second inter-orientation phase factor would change liquid attenuation."""
    from .test_CTRwet_orientation_dwba import _rays, _wet_wrapper

    model = _wet_wrapper(.37)
    crystal = model.coherent_model
    shifts = [np.column_stack((np.eye(3), [0., 0., dz])) for dz in (0., .5)]
    crystal.set_component_inc_domains(["film", "surface"], shifts, [.3, .7],
                                      names=["unchanged", "lifted"])
    rays = _rays(3)
    first = model.dwba.evaluate(*rays, domain_id="unchanged").field_intensity
    second = model.dwba.evaluate(*rays, domain_id="lifted").field_intensity
    expected = .3*first + .7*second
    for table in [{"unchanged": .3, "lifted": .7}, {"lifted": .7, "unchanged": .3}]:
        crystal.set_inc_domain_occupancies(table)
        for cached in (True, False):
            result = model.dwba.evaluate(*rays, cache_domains=cached)
            assert_allclose(result.field_intensity, expected, rtol=2e-10, atol=1e-18)


def test_optimizer_predicts_wet_conditional_reflectivity():
    """The fit shares native field intensities at the measured beam geometry."""
    from ..CTRopt import CTROptimizer
    from ..CTRplotutil import CTRCollection, CTRScanGeometry
    from .test_CTRopt_dwba import _ctr, _generated_angles
    from .test_CTRwet_orientation_dwba import _wet_wrapper

    model = _wet_wrapper(.37)
    crystal = model.coherent_model
    # Generated angles refer to the incident medium, including continuous water.
    rod = _ctr(crystal, hk=(1., 0.), geometry=CTRScanGeometry("in", .03),
               l_values=[.32, .55, .86], records=False)
    angles = _generated_angles(crystal, rod)
    expected = model.dwba.evaluate_from_vlieg(
        *(angles[name] for name in angles.dtype.names), angles_in_ambient=True
    ).reflectivity
    opt = CTROptimizer(model, CTRCollection([rod]))
    opt.set_dwba()
    opt.set_scale_policy(rod.ctr_id, "fixed")
    opt.prepareFit()
    assert_allclose(opt.flat_prediction(), expected, rtol=2e-10, atol=1e-18)


def test_tilted_water_retains_the_parent_terrace_height():
    """Probe the tilted specular direction at two translated terrace heights."""
    water = _water()
    intrinsic = water.F_uc(0., 0., .4)
    c, s = np.cos(.31), np.sin(.31)
    tilt = np.array([[1., 0., 0.], [0., c, -s], [0., s, c]])
    shift = np.array([.07, -.13, .04])
    water.set_inc_domains([np.column_stack((tilt, shift))], [1.],
                          names=["tilt"], amplitude_scales=[.8])
    water.apply_domain_state("tilt")
    water.pos_absolute = 11.
    water._placements = ([-3., 2.], [.25, .75])
    q = tilt @ water.B_mat @ np.array([0., 0., .4])
    hkl = np.linalg.solve(water.B_mat, q)
    expected = .8 * intrinsic * np.exp(1j*q @ water.R_mat @ shift)
    expected *= .25 * np.exp(1j*q[2]*8.) + .75 * np.exp(1j*q[2]*13.)
    assert_allclose(water.F_uc(*hkl), expected, atol=1e-10)


def test_finite_growth_preserves_source_coherent_population():
    """A grown layer has the same physical population as the underlying Film."""
    def material():
        cell = _material(0)
        cell.coherentDomainOccupancy = [.63]
        return cell

    film = Film(material(), width_layers=6, name="film")
    surface = SkellamSurface(material(), name="surface",
                             boundary=LegacySurfaceBoundary())
    wrapper = _bounded_model(_stack([film, surface]), films=["film"], surface="surface",
                             profile=RecenteredSkellamProfile(offset=.25))
    for state in wrapper.iter_height_amplitudes(*_HKL):
        plain = _stack([Film(material(), width_layers=6 + state.index, name="film")])
        assert_allclose(state.amplitude, plain.F(*_HKL), atol=1e-10)


def test_common_placements_build_one_finite_inventory_per_request(monkeypatch):
    """Four tilts share material once; the next fitted height starts a fresh plan."""
    from .._CTRsurface_states import _SurfaceStatePlan

    wrapper = _wrapper(.37)
    constructions = []
    initialize = _SurfaceStatePlan.__init__

    def count(plan, crystal, **kwargs):
        constructions.append(crystal._inc_selection)
        return initialize(plan, crystal, **kwargs)

    monkeypatch.setattr(_SurfaceStatePlan, "__init__", count)
    initial = wrapper.F2(*_HKL)
    assert len(constructions) == 1
    wrapper.target_surface().basis[-1] = -.25
    changed = wrapper.F2(*_HKL)
    assert len(constructions) == 2
    assert not np.allclose(initial, changed)
    expected = wrapper.F2(*_HKL, cache_domains=False)
    assert len(constructions) > 3
    assert_allclose(changed, expected, atol=1e-8)
