"""Incoherent crystal domain assignment, selection and portable fit state."""

import copy
import pickle

import numpy as np
import pytest

from .. import CTRcalc
from .test_CTRcrystallinity import _cell, _hkl


@pytest.mark.parametrize(
    "restore", [copy.deepcopy, lambda m: pickle.loads(pickle.dumps(m))]
)
def test_legacy_objects_acquire_empty_domain_state(restore):
    """Old saved cells, water and crystals can scatter and acquire new alternatives."""
    water = CTRcalc.WaterModel([3, 3, 4], [90] * 3, name="water")
    crystal = CTRcalc.SXRDCrystal(_cell("bulk"), _cell("patch"), water)
    crystal.setEnergy(10000.0)
    expected = crystal.F2(*_hkl())
    for obj in [crystal, crystal.uc_bulk, *crystal.uc_surface_list]:
        for field in list(vars(obj)):
            if field.startswith(("_inc_", "incoherentDomain", "_selected_placements")):
                delattr(obj, field)
    restored = restore(crystal)
    np.testing.assert_allclose(restored.F2(*_hkl()), expected)
    name = restored.newIncoherentDomainId()
    for cell in (restored["patch"], restored["water"]):
        cell.set_inc_domains([_matrix()], [1.0], names=[name])
    assert list(restore(restored).iter_inc_domains()) == [((name,), 1.0)]


@pytest.mark.parametrize(
    "field", ["incoherentDomainOccupancy", "incoherentDomainAmplitudeScale"]
)
def test_misaligned_passive_domain_lists_fail_on_evaluation_and_save(field):
    """Editing a single parallel list is visible even on an otherwise passive owner."""
    crystal = CTRcalc.SXRDCrystal(_cell("bulk"), _cell("patch"))
    getattr(crystal["patch"], field).append(0.5)
    with pytest.raises(ValueError, match="patch"):
        crystal.F2(*_hkl())
    with pytest.raises(ValueError, match="patch"):
        crystal.toStr()


def _matrix(rotation=None, shift=(0.0, 0.0, 0.0)):
    return np.column_stack((np.eye(3) if rotation is None else rotation, shift))


def test_local_patch_and_joint_override():
    """Occupancy probabilities and scattering multipliers enter separately."""
    cell = _cell("patch")
    crystal = CTRcalc.SXRDCrystal(_cell("substrate"), cell)
    base = crystal.evaluate_kinematic(*_hkl())
    cell.set_inc_domains(
        [_matrix()] * 2, [0.5, 0.5], names=["full", "empty"], amplitude_scales=[1, 0]
    )
    assert not crystal.has_coherent_amplitude
    for cached in (False, True):
        np.testing.assert_allclose(
            crystal.F2(*_hkl(), cache_domains=cached),
            0.5 * abs(base.total) ** 2 + 0.5 * abs(base.bulk) ** 2,
        )
    crystal.set_inc_domain_occupancies({"empty": 1.0, "full": 0.0})
    assert crystal.has_coherent_amplitude
    np.testing.assert_allclose(crystal.F(*_hkl()), base.bulk)
    np.testing.assert_allclose(crystal.F(*_hkl(), domain_id="full"), base.total)
    assert cell.incoherentDomainOccupancy == [0.5, 0.5]


def test_joint_selection_partial_links_and_forbidden_states():
    """Explicit local IDs can link owners without assigning the substrate."""
    x, y = _cell("left"), _cell("right")
    crystal = CTRcalc.SXRDCrystal(_cell("substrate"), x, y)
    x.set_inc_domains([_matrix()] * 2, [0.3, 0.7], names=["A", "B"])
    y.set_inc_domains([_matrix()] * 2, [0.3, 0.7], names=["A", "C"])
    assert dict(crystal.iter_inc_domains()) == pytest.approx(
        {("A",): 0.3, ("B", "C"): 0.7}
    )
    y.incoherentDomainId[:] = ["X", "Y"]
    assert len(list(crystal.iter_inc_domains())) == 4
    crystal.set_inc_domain_occupancies({("A", "X"): 0.6, ("B", "Y"): 0.4})
    np.testing.assert_allclose(
        crystal.F2(*_hkl(), domain_id="A"),
        abs(crystal.F(*_hkl(), domain_id=("X", "A"))) ** 2,
    )
    with pytest.raises(ValueError):
        crystal.materialize_domain_state(("A", "Y"))


def test_placed_rotation_and_pivot_on_two_occurrences():
    """A Cartesian placement reproduces the rotated-HKL query and pivot phase."""
    x, y = _cell("left"), _cell("right")
    crystal = CTRcalc.SXRDCrystal(_cell("substrate"), x, y)
    hkl = np.vstack(_hkl())
    R = np.array([[0.0, -1, 0], [1, 0, 0], [0, 0, 1]])
    B = crystal.reference_uc.B_mat
    U = (B @ R @ np.linalg.inv(B)).T
    pivot = np.array([0.13, 0.24, 0])
    displacement = pivot - np.linalg.solve(
        crystal.reference_uc.R_mat, U @ crystal.reference_uc.R_mat @ pivot
    )
    before = crystal.evaluate_kinematic(*hkl)
    rotated = crystal.evaluate_kinematic(*(R @ hkl))
    crystal.set_component_inc_domains(
        ["left", "right"], [_matrix(), _matrix(U)], [0.2, 0.8], pivot_ref_frac=pivot
    )
    ((a,), _), ((b,), _) = crystal.iter_inc_domains()
    expected = before.bulk + np.exp(2j * np.pi * displacement @ hkl) * (
        rotated.total - rotated.bulk
    )
    np.testing.assert_allclose(crystal.F(*hkl, domain_id=b), expected)
    np.testing.assert_allclose(crystal.F(*hkl, domain_id=a), before.total)
    np.testing.assert_allclose(
        crystal.F2(*hkl), 0.2 * abs(before.total) ** 2 + 0.8 * abs(expected) ** 2
    )


@pytest.mark.parametrize("suffix", [".xtal", ".xpr"])
def test_portable_local_placement_and_reference(tmp_path, suffix):
    """Local and occurrence-level records retain independent names and frames."""
    cell = _cell("patch")
    crystal = CTRcalc.SXRDCrystal(_cell("substrate"), cell, atten=0.045)
    name = 'A # // BottomUnitCell "rot"'
    cell.set_inc_domains(
        [_matrix(), _matrix(shift=(0.1, 0.25, 0.4))],
        [0.4, 0.6],
        names=[name, "01"],
        amplitude_scales=[1, 0.3],
    )
    crystal.set_component_inc_domains(
        "patch", [_matrix(), _matrix(shift=(0.2, 0, 0))], [0.4, 0.6], names=[name, "01"]
    )
    crystal.set_inc_domain_occupancies({name: 0.22, "01": 0.78})
    path = tmp_path / ("model" + suffix)
    crystal.toFile(path)
    restored = CTRcalc.SXRDCrystal.fromFile(path)
    assert restored.atten == 0.045
    assert restored["patch"].incoherentDomainId == [name, "01"]
    assert restored.incoherentDomainOccupancy == {(name,): 0.22, ("01",): 0.78}
    np.testing.assert_allclose(restored.F2(*_hkl()), crystal.F2(*_hkl()), rtol=1e-8)


def test_automatic_id_ignores_later_reserved_name():
    """File-wide allocation skips later explicit names before parsing nested cells."""
    x, y = _cell("first"), _cell("second")
    x.set_inc_domains([_matrix()], [1.0], names=["replace_me"])
    y.set_inc_domains([_matrix()], [1.0], names=["xtal_domain_0"])
    source = (
        CTRcalc.SXRDCrystal(_cell("bulk"), x, y).toStr().replace(" id=replace_me", "")
    )
    restored = CTRcalc.SXRDCrystal.fromStr(source)
    assert restored["first"].incoherentDomainId == ["xtal_domain_1"]
    assert restored["second"].incoherentDomainId == ["xtal_domain_0"]


def test_round_trip_retains_fitted_cell_values():
    """Portable text reproduces fractional coordinates and coherent copies."""
    patch = _cell("patch")
    patch.basis[0, 1:4] = [0.12345678901234567, 0.1321648765432, 0.193000000002]
    patch.coherentDomainMatrix = [_matrix(shift=(0.12345678901234, 0, 0))]
    patch.coherentDomainOccupancy = [0.6789123456789]
    crystal = CTRcalc.SXRDCrystal(_cell("substrate"), patch)
    crystal.weights[0] = 0.718112348912
    restored = CTRcalc.SXRDCrystal.fromStr(crystal.toStr())
    assert list(restored["patch"].names) == list(patch.names)
    np.testing.assert_array_equal(restored["patch"].basis[:, 1:], patch.basis[:, 1:])
    np.testing.assert_array_equal(restored.weights, crystal.weights)
    np.testing.assert_array_equal(
        restored["patch"].coherentDomainMatrix, patch.coherentDomainMatrix
    )
    np.testing.assert_allclose(restored.F2(*_hkl()), crystal.F2(*_hkl()), rtol=1e-13)


def test_domain_fit_coordinates_restart_and_limits(tmp_path):
    """Conditional fractions survive zero residual mass and numeric key ordering."""
    patch = _cell("patch")
    names = [f"state-{i}" for i in range(13)]
    patch.set_inc_domains([_matrix()] * len(names), [1 / 13] * 13, names=names)
    crystal = CTRcalc.SXRDCrystal(_cell("substrate"), patch)
    crystal.set_inc_domain_occupancies(dict.fromkeys(names, 1 / 13))
    for i, name in enumerate(names[:-1]):
        crystal.addFitParameter(incoherent_domain=name, name=f"pop-{i}")
    with pytest.raises(ValueError, match="already"):
        crystal.addFitParameter(incoherent_domain=names[0])
    with pytest.raises(ValueError, match="last"):
        crystal.addFitParameter(incoherent_domain=names[-1])
    x, lo, hi = crystal.getStartParamAndLimits()
    x[0], x[1] = 1.0, 0.61
    crystal.setParameters(x)
    crystal.setLimits(list(zip(lo, hi)))
    errors = np.arange(len(x)) * 0.001
    crystal.setFitErrors(errors)
    assert list(crystal.incoherentDomainOccupancy.values()) == [1.0] + [0.0] * 12
    path = tmp_path / "populations.xpr"
    crystal.toFile(path, fit_settings=True)
    restored = CTRcalc.SXRDCrystal.fromFile(path, fit_settings=True)
    assert list(restored.fitparnames) == list(crystal.fitparnames)
    np.testing.assert_array_equal(restored.getStartParamAndLimits()[0], x)
    np.testing.assert_array_equal(restored.getFitErrors(), errors)
    x[0] = 0.3
    restored.setParameters(x)
    assert restored.incoherentDomainOccupancy[(names[1],)] == pytest.approx(0.7 * 0.61)


def test_changing_legacy_stack_policy_revalidates_placement():
    """A rotation allowed on an isolated component may invalidate the later stack."""
    crystal = CTRcalc.SXRDCrystal(_cell("substrate"), _cell("patch"))
    tilt = np.array([[1, 0, 0], [0, 0, -1], [0, 1, 0]])
    crystal.set_component_inc_domains("patch", [_matrix(tilt)], [1.0], names=["tilted"])
    crystal.enable_uc_stacking = True
    with pytest.raises(ValueError, match="surface normal"):
        crystal.materialize_domain_state("tilted")
