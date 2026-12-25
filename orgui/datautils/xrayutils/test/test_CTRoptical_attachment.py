"""Layer-attached incident water on the live crystal and in optical snapshots."""

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal

from ..CTRcalc import SXRDCrystal
from ..CTRopticalfit import OpticalProfileModel
from ..CTRuc import WaterModel
from ._finite_optical_models import height_model
from .test_CTRdissolution import _flat
from .test_CTRwet_orientation_dwba import _wet_flat


_ANGLES = np.array([0.002, 0.006, 0.013, 0.043])


def _water(reference="tanh"):
    model = WaterModel(
        [3.0, 3.0, 4.0], [90.0] * 3, name="water", optical_reference=reference
    )
    model.setWaterParameters(0.25, 0.7, 0.2, 0.25, 0.0)
    return model


def _cap(profile, **kwargs):
    return profile.add_layer(
        "cap",
        anchor=("flat", "top"),
        material="flat",
        electron_density=0.1,
        roughness=1.0,
        **kwargs,
    )


def _onset(model):
    (state,) = model.snapshot.groups[0].states
    heights = state.water.placement_heights
    assert heights.size == 1
    return heights[0] + np.interp(
        0.5,
        state.water.local_values[1:-1, 2] / state.water.bulk_rho,
        0.5 * (state.water.local_edges[1:] + state.water.local_edges[:-1]),
    )


@pytest.mark.parametrize("reference", ["tanh", "erf"])
def test_shared_water_tracks_fitted_layer_and_dwba(reference):
    """A top layer and its incident medium share one position and width."""
    crystal = _flat(4)
    profile = crystal.dwba.profile
    profile.slab_size = 0.05
    layer = _cap(profile, thickness=10.0)
    layer.addFitParameter("thickness")
    profile.add_layer(
        "oxide",
        anchor=("cap", "top"),
        thickness=5.0,
        roughness=0.6,
        electron_density=0.15,
        material="flat",
    )
    water = _water(reference)
    profile.attach_water(water, anchor=("oxide", "top"))
    frozen = OpticalProfileModel.from_model(crystal)
    original = frozen.reflectivity(_ANGLES)
    top = profile.layer_summary("cap").terraces[0].anchor_height
    assert_allclose(_onset(frozen), top + 15.0, atol=1e-4)
    crystal.setParameters([12.0])
    assert_allclose(_onset(profile.freeze()), top + 17.0, atol=1e-4)
    placed = crystal.dwba._water_components()[0][1]
    assert_allclose(placed.basis[2] * placed.volume / placed.uc_area, 0.6)
    assert_array_equal(water.basis, [0.25, 0.7, 0.2, 0.25, 0.0])
    actual = crystal.specular_reflectivity(_ANGLES)
    assert not np.allclose(original, actual, atol=1e-12)
    assert_array_equal(frozen.reflectivity(_ANGLES), original)
    frozen.setParameters([12.0])
    assert_allclose(frozen.reflectivity(_ANGLES), actual, rtol=1e-9)
    assert_allclose(_onset(frozen), top + 17.0, atol=1e-4)
    result = crystal.dwba.evaluate_from_glancing(0, 0, _ANGLES, _ANGLES)
    assert_allclose(abs(result.unperturbed_amplitude) ** 2, actual, rtol=1e-9)
    assert np.isfinite(result.reflectivity).all()


def test_independent_water_offset_and_roundtrip(tmp_path):
    """Water lengths remain fractional when the layer's position changes."""
    crystal = _flat(4)
    profile = crystal.dwba.profile
    layer = _cap(profile, areal_density=1.0, interface="maxwell", interface_width=0.5)
    layer.addFitParameter("interface_width")
    profile.attach_water(_water(), anchor=("cap", "top"), share_interface=False)
    path = tmp_path / "wet-cap.xtal"
    crystal.toFile(path, fit_settings=True)
    loaded = SXRDCrystal.fromFile(path, fit_settings=True)
    for candidate in (crystal, loaded):
        bound = candidate.dwba.profile
        heights = []
        for width in (0.5, 0.75):
            candidate.setParameters([width])
            (row,) = bound.layer_summary("cap").terraces
            heights.append(_onset(bound.freeze()))
            assert_allclose(
                heights[-1], row.anchor_height + row.outer_position + 1.0, atol=1e-4
            )
        assert abs(heights[0] - heights[1]) > 0.1
    assert_allclose(
        loaded.specular_reflectivity(_ANGLES), crystal.specular_reflectivity(_ANGLES)
    )
    loaded.dwba.profile.attach_water(None)
    assert not loaded.dwba.profile.freeze().has_water


def test_sharp_water_rejects_nonzero_width_before_mutating_fit():
    """A rejected fit must leave the live crystal and snapshot usable."""
    crystal = _flat(4)
    profile = crystal.dwba.profile
    layer = profile.add_layer(
        "cap", anchor=("flat", "top"), material="flat", thickness=5.0,
        electron_density=0.1, roughness=0.0,
    )
    layer.addFitParameter("roughness")
    profile.attach_water(_water("sharp"), anchor=("cap", "top"))
    for model in (crystal, OpticalProfileModel.from_model(crystal)):
        with pytest.raises(ValueError, match="Sharp water"):
            model.setParameters([0.75])
        assert_array_equal(model.getInitialParameters(), [0.0])


def test_reuse_and_detach_existing_water():
    """Unbinding pre-existing water restores the unmodified water reference."""
    crystal = _wet_flat(0, 4, "step_tanh")
    profile = crystal.dwba.profile
    profile.add_layer(
        "cap",
        anchor=("film", "top"),
        thickness=5.0,
        roughness=0.5,
        electron_density=0.1,
        material="film",
    )
    original = crystal.specular_reflectivity(_ANGLES)
    with pytest.raises(ValueError, match="existing water"):
        profile.attach_water(_water(), anchor=("cap", "top"))
    profile.attach_water(crystal["water"], anchor=("cap", "top"))
    assert not np.allclose(crystal.specular_reflectivity(_ANGLES), original)
    profile.attach_water(None)
    assert_allclose(crystal.specular_reflectivity(_ANGLES), original)


def test_attachment_rejection_preserves_live_components():
    """Invalid attachments cannot leave a partial incident medium."""
    crystal = _flat(4)
    profile = crystal.dwba.profile
    _cap(profile, thickness=5.0)
    dry = crystal.specular_reflectivity(_ANGLES)
    for ref, anchor in (("tanh", "missing"), ("sharp", "cap")):
        with pytest.raises(ValueError):
            profile.attach_water(_water(ref), anchor=(anchor, "top"))
        assert not profile.freeze().has_water
        assert_array_equal(crystal.specular_reflectivity(_ANGLES), dry)
    profile.attach_water(_water(), anchor=("cap", "top"))
    profile.attach_water(None)
    assert_array_equal(crystal.specular_reflectivity(_ANGLES), dry)


@pytest.mark.parametrize("wrapper", [False, True])
def test_rough_cap_water_follows_each_optical_terrace(wrapper):
    """Finite-height states retain the distribution of *optical* film tops."""
    ensemble = height_model("state_specific")
    crystal = ensemble.coherent_model
    model = ensemble if wrapper else crystal
    profile = model.dwba.profile
    profile.add_layer(
        "cap",
        anchor=("film", "top"),
        thickness=7.0,
        roughness=0.5,
        electron_density=0.1,
        material="film",
    )
    profile.attach_water(_water(), anchor=("cap", "top"))
    # 40 and 41 structural planes at 3 Å spacing, top half a plane below
    # the nominal stacking height, plus the 7 Å cap.
    expected = [125.5, 128.5]
    states = profile.freeze().snapshot.groups[0].states
    assert_allclose([s.water.placement_heights[0] for s in states], expected)
    assert_allclose([s.probability for s in states], [0.65, 0.35])
    common = crystal.dwba._water_components()[0][1]
    assert_allclose(common._placements[0], expected)
    assert_allclose(common._placements[1], [0.65, 0.35])
    assert np.isfinite(model.specular_reflectivity(_ANGLES)).all()
    result = model.dwba.evaluate_from_glancing(0, 0, _ANGLES, _ANGLES)
    assert np.isfinite(result.reflectivity).all()


@pytest.mark.parametrize("reference", ["tanh", "erf"])
def test_thin_oxide_passes_only_the_remaining_volume_to_water(reference):
    """Keep the original cap in the partition when both contacts overlap."""
    profile = _flat(4).dwba.profile
    profile.slab_size = 0.13
    profile.water_slice_width = 0.21
    _cap(profile, thickness=10.0, interface_width=0.0)
    profile.add_layer(
        "oxide", anchor=("cap", "top"), thickness=0.2, roughness=1.5,
        material="flat", electron_density=0.1,
    )
    profile.attach_water(_water(reference), anchor=("oxide", "top"))
    model = profile.freeze()
    (state,) = model.state_profiles()
    water = model.snapshot.groups[0].states[0].water
    (row,) = model.layer_summary("oxide").terraces
    z = state.total.z
    near = np.abs(z - row.anchor_height) < 6.0
    liquid = water.rho[np.searchsorted(state.baseline.boundaries, z)]
    liquid = (liquid + state.water_delta_rho) / water.bulk_rho
    assert_allclose(state.extra_rho[near] / 0.1 + liquid[near], 1.0, atol=1e-10)


@pytest.mark.parametrize("reference", ["tanh", "erf"])
def test_occupied_cap_and_water_complement_one_another_at_contact(reference):
    """A fully occupied step is divided once between solid and water."""
    crystal = _flat(4)
    profile = crystal.dwba.profile
    _cap(profile, thickness=12.0, interface_width=0.0, volume_fraction=1.0)
    profile.attach_water(_water(reference), anchor=("cap", "top"))
    model = profile.freeze()
    (state,) = model.state_profiles()
    water = model.snapshot.groups[0].states[0].water
    (row,) = model.layer_summary("cap").terraces
    z = state.total.z
    local = z - (row.anchor_height + row.outer_position)
    near = np.abs(local) < 3.0
    liquid = water.rho[np.searchsorted(state.baseline.boundaries, z)]
    liquid = (liquid + state.water_delta_rho) / water.bulk_rho
    assert_allclose(state.extra_rho[near] / 0.1 + liquid[near], 1.0, atol=1e-10)
