"""Kinematic finite-terrace water against explicit films and liquid half-spaces."""

import numpy as np
import pytest
from numpy.testing import assert_allclose

from ..CTRcalc import SXRDCrystal
from ..CTRdistributions import RecenteredSkellamProfile
from ..CTRuc import WaterModel
from ._surface_boundary_helpers import _bounded_model
from .test_CTRdissolution import _crystal, _flat
from .test_CTRwater import _water


def _wet_model():
    crystal = _crystal(width=1)
    crystal["surface"].attach_water(_water("step_sharp"))
    return _bounded_model(crystal, films=["film"], surface="surface",
                          profile=RecenteredSkellamProfile(offset=-.65),
                          incoherent_fraction=.37)


def _standalone(width, hkl):
    solid = _flat(width)
    water = _water("step_sharp")
    water.setReferenceUnitCell(solid.reference_uc)
    water.pos_absolute = width * 3.
    return solid.F(*hkl) + water.F_uc(*hkl)*solid.reference_area/water.uc_area


def test_finite_water_on_film_and_exhausted_substrate():
    """A flat water half-space follows the exposed front at 0, 3 and 6 Angstrom."""
    wrapper = _wet_model()
    crystal = wrapper.coherent_model
    path = crystal._surface_state_plan("surface")
    hkl = (np.array([0., 1., 0.]), np.zeros(3), np.array([.21, .47, 1.31]))
    for width in (0, 1, 2):
        state = path.state(width-1)
        water = state.crystal["water"]
        assert isinstance(water, WaterModel)
        assert water.pos_absolute == pytest.approx(3.*width)
        assert water._placements is None
        assert state.inventory["film"] == pytest.approx(
            _dry_state_inventory(width-1))
        assert_allclose(state.crystal.F(*hkl), _standalone(width, hkl), atol=1e-10)
    plain = np.array([_standalone(i, hkl) for i in (0, 1)])
    probabilities = np.array([.65, .35])
    mean = probabilities @ plain
    expected = .63*abs(mean)**2 + .37*(probabilities @ abs(plain)**2)
    for cached in (False, True):
        assert_allclose(wrapper.F2(*hkl, cache_domains=cached), expected, atol=1e-10)
    breakdown = crystal.evaluate_kinematic(*hkl)
    assert [part.name for part in breakdown.components] == ["film", "surface"]
    assert_allclose(breakdown.bulk + sum(c.amplitude for c in breakdown.components),
                    mean, atol=1e-10)
    assert_allclose(crystal.F(*hkl), mean, atol=1e-10)
    averaged_water = path._average()["water"]
    heights, weights = averaged_water._placements
    assert_allclose(heights[weights > 0], [0., 3.])
    assert_allclose(weights[weights > 0], probabilities)
    assert averaged_water.pos_absolute == 0.
    z = np.linspace(-12., 22., 341)
    intrinsic = _water("step_sharp")
    density = .65*intrinsic.zDensity_G(z, 0, 0) + .35*intrinsic.zDensity_G(z-3., 0, 0)
    assert_allclose(averaged_water.zDensity_G(z, 0, 0), density, atol=1e-13)


def _dry_state_inventory(index):
    dry = _crystal(width=1)
    _bounded_model(dry, films=["film"], surface="surface")
    return dry.surface_height_state(surface="surface", index=index).inventory["film"]


def test_surface_pose_carries_water_without_moving_substrate():
    """A shared placed translation multiplies the combined solid and water amplitude."""
    wrapper = _wet_model()
    crystal = wrapper.coherent_model
    shift = np.array([.07, -.12, .18])
    crystal.set_component_inc_domains(
        ["film", "surface"], [np.column_stack((np.eye(3), shift))],
        [1.], names=["shift"])
    hkl = np.array([[0., 1.], [0., 0.], [.69, 1.25]])
    phase = np.exp(2j*np.pi*(shift @ hkl))
    bulk = _flat(0).F(*hkl)
    states = np.array([bulk + phase*(_standalone(i, hkl)-bulk) for i in (0, 1)])
    p = np.array([.65, .35])
    expected = .63*abs(p @ states)**2 + .37*(p @ abs(states)**2)
    for cached in (False, True):
        assert_allclose(wrapper.F2(*hkl, cache_domains=cached), expected, atol=1e-10)


def test_wet_reload_and_live_water_profile(tmp_path):
    """A fit change propagates to the next request and through text persistence."""
    wrapper = _wet_model()
    water = wrapper.target_surface().water
    hkl = (0., 0., [.29, .71])
    original = wrapper.F2(*hkl)
    water.addFitParameter("z", limits=(.05, .5), name="water_onset")
    values, _, _ = wrapper.getStartParamAndLimits()
    values[-1] = .335
    wrapper.setParameters(values)
    changed = wrapper.F2(*hkl)
    assert not np.allclose(changed, original)
    file = tmp_path / "wet.xtal"
    wrapper.toFile(file, fit_settings=True)
    restored = SXRDCrystal.fromFile(file, forward_model=True, fit_settings=True)
    assert "water_onset" in restored.fitparnames
    assert_allclose(restored.F2(*hkl), changed, atol=1e-10)


def test_rebound_wet_plan_keeps_material_and_changes_the_scattering_frame():
    """A batch reuses the inventory while each water and solid get their own pose."""
    crystal = _wet_model().coherent_model
    identity = np.column_stack((np.eye(3), np.zeros(3)))
    moved = np.column_stack((np.eye(3), [.12, 0., .22]))
    crystal.set_component_inc_domains(
        ["film", "surface"], [identity, moved], [.3, .7], names=["a", "b"])
    first = crystal.materialize_domain_state("a")._surface_state_plan("surface")
    second = crystal.materialize_domain_state("b")
    rebound = first._with_placement(second)
    rebuilt = second._surface_state_plan("surface")
    assert rebound.records is first.records
    hkl = (0., 0., [.31, .77])
    for n in (-1, 0):
        actual = rebound.state(n).crystal.F(*hkl)
        assert_allclose(actual, rebuilt.state(n).crystal.F(*hkl), atol=1e-11)
        assert not np.allclose(actual, first.state(n).crystal.F(*hkl))
