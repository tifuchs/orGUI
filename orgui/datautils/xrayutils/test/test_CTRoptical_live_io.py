"""Crystal-owned optical edits round-trip with the ordinary model and fit files."""

import copy
import json

import numpy as np
import pytest
from numpy.testing import assert_allclose

from ..CTRcalc import SXRDCrystal
from .test_CTRdissolution import _flat
from ._finite_optical_models import finite_ruo2


def _edited():
    crystal = _flat(3)
    profile = crystal.dwba.profile
    profile.slice_width = 0.4
    profile.water_slice_width = 0.2
    growth = profile.augment_film("flat", density_gain=0.04, extension=3.0)
    cap = profile.add_layer(
        "cap",
        anchor=("flat", "top"),
        offset=0.8,
        thickness=2.0,
        electron_density=0.15,
        roughness=0.4,
        material=(2.5e-5, 1e-7),
        volume_fraction=0.45,
    )
    growth.addFitParameter("extension", limits=(0.0, 10.0))
    growth.setFitParameters([4.0])
    growth.setFitErrors([0.1])
    cap.addRelParameter("roughness", factors=1.0, limits=(-0.2, 0.4))
    cap.setFitParameters([0.15])
    cap.setFitErrors([0.02])
    return crystal


def _same_profiles(original, restored):
    angles = np.array([0.004, 0.016, 0.05])
    assert_allclose(
        restored.specular_reflectivity(angles),
        original.specular_reflectivity(angles),
        rtol=2e-10,
    )
    profile = restored.dwba.profile
    assert profile.slice_width == 0.4 and profile.water_slice_width == 0.2
    mods = profile.modifiers
    assert list(mods) == ["flat", "cap"]
    assert tuple(mods["cap"].anchor) == ("flat", "top")
    assert tuple(mods["cap"].material) == (2.5e-5, 1e-7)
    assert mods["cap"].volume_fraction == 0.45
    for name, modifier in mods.items():
        assert_allclose(modifier.basis, original.dwba.profile.modifiers[name].basis)


@pytest.mark.parametrize("ext", [".xtal", ".xpr"])
def test_model_and_fit_companion_round_trip(tmp_path, ext):
    crystal = _edited()
    path = tmp_path / ("edited" + ext)
    crystal.toFile(path, fit_settings=True)
    plain = SXRDCrystal.fromFile(path)
    _same_profiles(crystal, plain)
    assert not plain.dwba.profile.modifiers["cap"].parameter_list()
    fitted = SXRDCrystal.fromFile(path, fit_settings=True)
    _same_profiles(crystal, fitted)
    for name, restored in fitted.dwba.profile.modifiers.items():
        original = crystal.dwba.profile.modifiers[name]
        assert restored.fitparnames == original.fitparnames
        assert_allclose(restored.basis_0, original.basis_0)
        assert_allclose(
            restored.getStartParamAndLimits(), original.getStartParamAndLimits()
        )
        assert_allclose(restored.getFitErrors(), original.getFitErrors())


def test_deepcopy_independent_after_render():
    original = _edited()
    angles = np.array([0.013, 0.08])
    before = original.specular_reflectivity(angles)
    cloned = copy.deepcopy(original)
    _same_profiles(original, cloned)
    cloned.dwba.profile.modifiers["flat"].setFitParameters([8.0])
    assert_allclose(original.specular_reflectivity(angles), before)
    assert not np.allclose(
        cloned.specular_reflectivity(angles), before, rtol=1e-5, atol=0
    )


@pytest.mark.parametrize(
    "field,value",
    [("enabled", "false"), ("anchor", "top"), ("material", [1.0, -0.2])],
)
def test_reject_malformed_optical_record(field, value):
    lines = _edited().toStr().splitlines()
    prefix = "// CTRModel "
    idx = next(i for i, line in enumerate(lines) if line.startswith(prefix))
    metadata = json.loads(lines[idx][len(prefix) :])
    optical = metadata["optical_profile"]
    target = optical if field == "enabled" else optical["modifiers"][1]
    target[field] = value
    lines[idx] = prefix + json.dumps(metadata)
    with pytest.raises(
        ValueError, match="(Optical profile activation|Invalid persisted)"
    ):
        SXRDCrystal.fromStr("\n".join(lines))


@pytest.mark.parametrize("setting", ["slice_width", "water_slice_width"])
def test_inspection_is_passive_and_explicit_default_width_round_trips(setting):
    crystal = finite_ruo2("tanh")
    angles = np.array([0.005, 0.013, 0.08])
    before = crystal.specular_reflectivity(angles)
    original = crystal.toStr()
    assert '"optical_profile"' not in original
    restored = SXRDCrystal.fromStr(original)
    assert not getattr(restored, "_optical_profile_enabled", False)
    profile = crystal.dwba.profile
    width = getattr(profile, setting)
    assert crystal.toStr() == original
    assert_allclose(crystal.specular_reflectivity(angles), before, atol=0, rtol=0)
    setattr(profile, setting, width)
    activated = SXRDCrystal.fromStr(crystal.toStr())
    assert activated._optical_profile_enabled
    assert not activated._optical_modifiers
    assert_allclose(
        activated.specular_reflectivity(angles),
        crystal.specular_reflectivity(angles),
        rtol=1e-10,
    )


@pytest.mark.parametrize("edit", ["extend", "cap"])
def test_modifier_alone_activates_profile(edit):
    crystal = _flat(3)
    profile = crystal.dwba.profile
    angles = np.array([0.011, 0.03, 0.08])
    before = crystal.specular_reflectivity(angles)
    if edit == "extend":
        profile.augment_film("flat", extension=2.0)
    else:
        profile.add_layer(
            "cap",
            anchor=("flat", "top"),
            thickness=2.0,
            electron_density=0.15,
            material="flat",
        )
    edited = crystal.specular_reflectivity(angles)
    assert not np.allclose(before, edited, rtol=1e-5, atol=0)
    restored = SXRDCrystal.fromStr(crystal.toStr())
    assert_allclose(restored.specular_reflectivity(angles), edited, rtol=1e-10)
