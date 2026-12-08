"""Native and edited XRR/DWBA references viewed through a mutable crystal."""

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal

from .test_CTRwet_orientation_dwba import _wet_flat


@pytest.mark.parametrize("kind", ["step_sharp", "step_tanh", "step_erf"])
def test_native_reference_is_shared_without_activating_edits(kind):
    crystal = _wet_flat(0, 3, kind)
    crystal.dwba.profile.water_solver = "native"
    alpha = np.array([0.009, 0.023])
    native = crystal.dwba.evaluate_from_glancing(0, 0, alpha, alpha)
    expected = np.abs(native.unperturbed_amplitude) ** 2
    assert_allclose(crystal.specular_reflectivity(alpha), expected, rtol=1e-10)
    view = crystal.dwba.profile
    frozen = view.freeze()
    assert_allclose(frozen.reflectivity(alpha), expected, rtol=1e-10)
    assert_array_equal(
        view.stratified_optical_profile().boundaries,
        native.prepared.reference.profile.boundaries,
    )
    for angles in (alpha[0], alpha.reshape(1, 2)):
        actual = crystal.wavefield(angles)
        assert np.shape(actual.r_S) == np.shape(angles)
        assert_allclose(np.abs(actual.r_S) ** 2, crystal.specular_reflectivity(angles))
        if kind == "step_erf":
            sampled, _ = actual.sample(np.array([3., 4.]))
            assert sampled.shape == (2,) + np.shape(angles)
    assert not crystal._uses_optical_profile()


def test_live_cache_sees_in_place_structural_edits_and_keeps_frozen_reference():
    crystal = _wet_flat(0, 3, "step_sharp")
    view = crystal.dwba.profile
    gain = view.augment_film("film", extension=1.0)
    alpha = np.array([0.012, 0.038])
    old = view.freeze()
    expected = old.reflectivity(alpha).copy()
    assert_allclose(crystal.specular_reflectivity(alpha), expected)
    # The film thickness is a customary direct in-place edit in existing models.
    crystal["film"].basis[0] += 3
    fresh = view.freeze()
    assert not np.allclose(expected, fresh.reflectivity(alpha), rtol=1e-6, atol=1e-14)
    assert_allclose(crystal.specular_reflectivity(alpha), fresh.reflectivity(alpha))
    assert_array_equal(old.reflectivity(alpha), expected)
    gain.basis[1] += 2
    assert not np.array_equal(old.reflectivity(alpha), expected)
    assert_allclose(crystal.specular_reflectivity(alpha), fresh.reflectivity(alpha))


def test_new_angle_grid_reuses_unedited_native_reference():
    crystal = _wet_flat(0, 3, "step_sharp")
    native = crystal.dwba
    crystal.specular_reflectivity([0.012, 0.038])
    builds = native.cache_info()["snapshot_builds"]
    assert builds > 0
    crystal.specular_reflectivity([0.018, 0.056])
    assert native.cache_info()["snapshot_builds"] == builds
    crystal["film"].basis[0] += 1
    crystal.specular_reflectivity([0.018, 0.056])
    assert native.cache_info()["snapshot_builds"] > builds

@pytest.mark.parametrize("edit", ["none", "density", "cap"])
def test_erf_water_solver_switch_and_slab_convergence(edit):
    from ..CTRoptics import LayeredElectricField

    crystal = _wet_flat(0, 3, "step_erf")
    profile = crystal.dwba.profile
    alpha = np.array([0.006, 0.013, 0.027])
    if edit == "density":
        profile.augment_film("film", density_gain=0.15)
    elif edit == "cap":
        profile.add_layer("cap", anchor=("film", "top"), material="film",
                          thickness=2.5, electron_density=0.12, roughness=0.4)
    assert profile.water_solver == "slab"
    for solver in ("slab", "native", "slab"):
        profile.water_solver = solver
        field = crystal.wavefield(alpha)
        assert isinstance(field, LayeredElectricField) == (solver == "slab")
        prepared = crystal.dwba.prepare_from_glancing(0, 0, alpha, alpha)
        assert isinstance(prepared.field_i, LayeredElectricField) == (solver == "slab")
        expected = abs(prepared.field_i.r_S) ** 2
        assert_allclose(crystal.specular_reflectivity(alpha), expected, rtol=1e-10)
        assert_allclose(profile.freeze().reflectivity(alpha), expected, rtol=1e-10)
        full = crystal.dwba.evaluate_prepared(prepared)
        assert_allclose(abs(full.unperturbed_amplitude) ** 2, expected, rtol=1e-10)
        if solver == "native":
            native = expected
    errors = []
    for width in (0.5, 0.125):
        profile.slab_size = width
        errors.append(max(abs(crystal.specular_reflectivity(alpha) / native - 1)))
    assert errors[-1] < errors[0]
    assert errors[-1] < 2e-3


def test_global_slab_size_reaches_live_frozen_and_saved_profiles():
    from .. import get_default_slab_size, set_default_slab_size
    from ..CTRcalc import SXRDCrystal
    from ..CTRopticalfit import OpticalProfileModel

    previous = get_default_slab_size()
    crystal = _wet_flat(0, 3, "step_erf")
    profile = crystal.dwba.profile
    try:
        set_default_slab_size(0.64)
        coarse = profile.freeze()
        assert coarse.slice_width == coarse.water_slice_width == 0.64
        first = profile.stratified_optical_profile()
        set_default_slab_size(0.13)
        assert len(profile.stratified_optical_profile().z) > len(first.z)
        assert coarse.water_slice_width == 0.64
        profile.slice_width = 0.8
        profile.water_slice_width = 0.32
        profile.slab_size = 0.18
        set_default_slab_size(0.93)
        detached = OpticalProfileModel.from_model(crystal)
        assert detached.slice_width == detached.water_slice_width == 0.18
        profile.water_solver = "native"
        restored = SXRDCrystal.fromStr(crystal.toStr()).dwba.profile
        assert restored.water_solver == "native"
        assert (
            restored.slab_size
            == restored.slice_width
            == restored.water_slice_width
            == 0.18
        )
        profile.slab_size = None
        inherited = SXRDCrystal.fromStr(crystal.toStr()).dwba.profile
        set_default_slab_size(0.37)
        assert profile.water_slice_width == inherited.slab_size == 0.37
        for bad in (0, -1, np.nan, np.inf):
            with pytest.raises(ValueError):
                profile.slab_size = bad
            with pytest.raises(ValueError):
                set_default_slab_size(bad)
        with pytest.raises(ValueError, match="water_solver"):
            profile.water_solver = "unknown"
    finally:
        set_default_slab_size(previous)

def test_default_wet_scans_do_not_prepare_film_fit_inventories(monkeypatch):
    from .. import _CTRoptical_snapshot

    def forbidden(*args, **kwargs):
        raise AssertionError("Unedited slab propagation requested film-fit inventories")
    monkeypatch.setattr(_CTRoptical_snapshot, "_film", forbidden)
    crystal = _wet_flat(0, 3, "step_erf")
    alpha = [0.007, 0.013]
    expected = crystal.specular_reflectivity(alpha)
    prepared = crystal.dwba.prepare_from_glancing(0., 0., alpha, alpha)
    assert_allclose(abs(prepared.field_i.r_S)**2, expected)
    assert_array_equal(crystal.dwba.profile.stratified_optical_profile().boundaries,
                       prepared.reference.profile.boundaries)
