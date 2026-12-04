"""Incoherent crystal domain assignment, selection and portable fit state."""

import numpy as np
import pytest

from .. import CTRcalc
from .test_CTRcrystallinity import _cell, _hkl


def _matrix(rotation=None, shift=(0., 0., 0.)):
    return np.column_stack((np.eye(3) if rotation is None else rotation, shift))


def test_local_patch_and_joint_override():
    """Occupancy probabilities and scattering multipliers enter separately."""
    cell = _cell("patch")
    crystal = CTRcalc.SXRDCrystal(_cell("substrate"), cell)
    base = crystal.evaluate_kinematic(*_hkl())
    cell.set_inc_domains([_matrix()] * 2, [.5, .5], names=["full", "empty"],
                         amplitude_scales=[1, 0])
    assert not crystal.has_coherent_amplitude
    for cached in (False, True):
        np.testing.assert_allclose(crystal.F2(*_hkl(), cache_domains=cached),
                                   .5 * abs(base.total)**2 + .5 * abs(base.bulk)**2)
    crystal.set_inc_domain_occupancies({"empty": 1., "full": 0.})
    assert crystal.has_coherent_amplitude
    np.testing.assert_allclose(crystal.F(*_hkl()), base.bulk)
    np.testing.assert_allclose(crystal.F(*_hkl(), domain_id="full"), base.total)
    assert cell.incoherentDomainOccupancy == [.5, .5]


def test_joint_selection_partial_links_and_forbidden_states():
    """Explicit local IDs can link owners without assigning the substrate."""
    x, y = _cell("left"), _cell("right")
    crystal = CTRcalc.SXRDCrystal(_cell("substrate"), x, y)
    x.set_inc_domains([_matrix()] * 2, [.3, .7], names=["A", "B"])
    y.set_inc_domains([_matrix()] * 2, [.3, .7], names=["A", "C"])
    assert dict(crystal.iter_inc_domains()) == pytest.approx({("A",): .3, ("B", "C"): .7})
    y.incoherentDomainId[:] = ["X", "Y"]
    assert len(list(crystal.iter_inc_domains())) == 4
    crystal.set_inc_domain_occupancies({("A", "X"): .6, ("B", "Y"): .4})
    np.testing.assert_allclose(crystal.F2(*_hkl(), domain_id="A"),
                               abs(crystal.F(*_hkl(), domain_id=("X", "A")))**2)
    with pytest.raises(ValueError):
        crystal.materialize_domain_state(("A", "Y"))


def test_placed_rotation_and_pivot_on_two_occurrences():
    """A Cartesian placement reproduces the rotated-HKL query and pivot phase."""
    x, y = _cell("left"), _cell("right")
    crystal = CTRcalc.SXRDCrystal(_cell("substrate"), x, y)
    hkl = np.vstack(_hkl())
    R = np.array([[0., -1, 0], [1, 0, 0], [0, 0, 1]])
    B = crystal.reference_uc.B_mat
    U = (B @ R @ np.linalg.inv(B)).T
    pivot = np.array([.13, .24, 0])
    displacement = pivot - np.linalg.solve(crystal.reference_uc.R_mat,
                                           U @ crystal.reference_uc.R_mat @ pivot)
    before = crystal.evaluate_kinematic(*hkl)
    rotated = crystal.evaluate_kinematic(*(R @ hkl))
    crystal.set_component_inc_domains(["left", "right"], [_matrix(), _matrix(U)],
                                      [.2, .8], pivot_ref_frac=pivot)
    ((a,), _), ((b,), _) = crystal.iter_inc_domains()
    expected = before.bulk + np.exp(2j*np.pi*displacement@hkl) * (rotated.total - rotated.bulk)
    np.testing.assert_allclose(crystal.F(*hkl, domain_id=b), expected)
    np.testing.assert_allclose(crystal.F(*hkl, domain_id=a), before.total)
    np.testing.assert_allclose(crystal.F2(*hkl), .2*abs(before.total)**2 + .8*abs(expected)**2)


@pytest.mark.parametrize("suffix", [".xtal", ".xpr"])
def test_portable_local_placement_and_reference(tmp_path, suffix):
    """Local and occurrence-level records retain independent names and frames."""
    cell = _cell("patch")
    crystal = CTRcalc.SXRDCrystal(_cell("substrate"), cell, atten=.045)
    name = 'A # // BottomUnitCell "rot"'
    cell.set_inc_domains([_matrix(), _matrix(shift=(.1, .25, .4))], [.4, .6],
                         names=[name, "01"], amplitude_scales=[1, .3])
    crystal.set_component_inc_domains("patch", [_matrix(), _matrix(shift=(.2, 0, 0))],
                                      [.4, .6], names=[name, "01"])
    crystal.set_inc_domain_occupancies({name: .22, "01": .78})
    path = tmp_path / ("model" + suffix)
    crystal.toFile(path)
    restored = CTRcalc.SXRDCrystal.fromFile(path)
    assert restored.atten == .045
    assert restored["patch"].incoherentDomainId == [name, "01"]
    assert restored.incoherentDomainOccupancy == {(name,): .22, ("01",): .78}
    np.testing.assert_allclose(restored.F2(*_hkl()), crystal.F2(*_hkl()), rtol=1e-8)


def test_automatic_id_ignores_later_reserved_name():
    """File-wide allocation skips later explicit names before parsing nested cells."""
    x, y = _cell("first"), _cell("second")
    x.set_inc_domains([_matrix()], [1.], names=["replace_me"])
    y.set_inc_domains([_matrix()], [1.], names=["xtal_domain_0"])
    source = CTRcalc.SXRDCrystal(_cell("bulk"), x, y).toStr().replace(' id="replace_me"', '')
    restored = CTRcalc.SXRDCrystal.fromStr(source)
    assert restored["first"].incoherentDomainId == ["xtal_domain_1"]
    assert restored["second"].incoherentDomainId == ["xtal_domain_0"]
