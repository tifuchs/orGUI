"""Native DWBA propagation on the crystal's edited optical reference."""

import numpy as np
import pytest
from numpy.testing import assert_allclose

from ..CTRdistributions import PoissonProfile
from ._finite_optical_models import _stack
from .test_CTRoptical_validation import _measurement
from .test_CTRwet_orientation_dwba import _wet_flat, _wet_wrapper


@pytest.mark.parametrize(
    "water", [None, "step_sharp", "step_tanh", "step_erf", "layered"]
)
@pytest.mark.parametrize("pol", ["s", "p"])
def test_native_optical_term_matches_xrr_before_and_after_edit(water, pol):
    crystal = (
        _wet_flat(0, 3, water) if water else _stack(PoissonProfile(0), 4, "primitive")
    )
    profile = crystal.dwba.profile
    profile.water_slice_width = 0.25
    alpha = np.array([0.003, 0.015, 0.042])

    def reflection():
        result = crystal.dwba.evaluate_from_glancing(
            0, 0, alpha, alpha, polarization_i=pol, polarization_f=pol
        )
        r0 = abs(result.unperturbed_amplitude) ** 2
        assert_allclose(
            r0,
            crystal.specular_reflectivity(alpha, polarization=pol),
            rtol=1e-10,
            atol=1e-14,
        )
        grid = profile.stratified_optical_profile()
        assert_allclose(result.prepared.reference.profile.values, grid.values)
        return r0

    baseline = reflection()
    profile.augment_film("film", extension=2.5, extension_roughness=0.5)
    profile.add_layer(
        "cap",
        anchor=("film", "top"),
        material="film",
        electron_density=0.25,
        thickness=3.0,
        volume_fraction=0.3,
    )
    assert not np.allclose(reflection(), baseline, rtol=1e-7, atol=1e-12)


def test_off_specular_edit_changes_wavefields_without_changing_atomic_geometry():
    crystal = _stack(PoissonProfile(0), 4, "primitive")
    native = crystal.dwba
    before = native.evaluate_from_glancing(1, 0, 0.055, 0.062)
    native.profile.augment_film("film", extension=10.0, density_gain=0.3)
    after = native.evaluate_from_glancing(1, 0, 0.055, 0.062)
    assert after.unperturbed_amplitude == before.unperturbed_amplitude == 0.0
    assert before.F_reference == after.F_reference == 0.0
    assert abs(after.F_atomic - before.F_atomic) > 1e-6
    assert (
        before.prepared._atomic_model.geometry_fingerprint
        == after.prepared._atomic_model.geometry_fingerprint
    )


def test_conditional_wet_terraces_use_edits_of_parent_crystal():
    wrapper = _wet_wrapper(0.4, "step_erf")
    crystal = wrapper.coherent_model
    # The erf reference includes the full step-water density. Suppress
    # crystalline order to leave only r0 in every conditional DWBA state.
    crystal.uc_bulk.crystallinity = 0.0
    crystal["film"].unitcell.crystallinity = 0.0
    for termination in crystal["surface"].termination_cells.values():
        termination.crystallinity = 0.0
    crystal.dwba.profile.augment_film("film", extension=2.0)
    model = crystal.dwba.profile.freeze(wrapper)
    alpha = np.array([0.018, 0.043])
    full = wrapper.dwba.evaluate_from_glancing(0, 0, alpha, alpha)
    assert_allclose(full.reflectivity, model.reflectivity(alpha), rtol=3e-9)
    # The common phase plane carries the same average optical reference as XRR.
    selected = crystal.dwba.profile.freeze(wrapper, domain_id="zero")
    ((_, common, _),) = selected._rendered_groups()
    first = wrapper.dwba.evaluate_from_glancing(0, 0, alpha, alpha, domain_id="zero")
    assert_allclose(first.prepared.reference.profile.values, common.values)


def test_wrapper_profile_owns_edits_on_its_crystal_and_preserves_ensemble():
    import copy

    wrapper = _wet_wrapper(0.6, "step_tanh")
    crystal = wrapper.coherent_model
    profile = wrapper.dwba.profile
    growth = profile.augment_film("film", extension=3.5)
    assert crystal.dwba.profile.modifiers["film"] is growth
    assert wrapper.dwba.profile is profile
    alpha = np.array([0.008, 0.025, 0.05])
    frozen = profile.freeze()
    assert all(g.optical_reference == "state_specific" for g in frozen.snapshot.groups)
    expected = crystal.dwba.profile.freeze(wrapper).reflectivity(alpha)
    assert_allclose(wrapper.specular_reflectivity(alpha), expected)
    assert_allclose(frozen.reflectivity(alpha), expected)
    rods = _measurement(crystal)
    (check,) = profile.validate_dwba(rods).rods
    full = wrapper.dwba.evaluate(0, 0, rods[0].l)
    assert_allclose(check.dwba, full.reflectivity, rtol=1e-8)
    wrapper.incoherent_fraction = 0.1
    expected = crystal.dwba.profile.freeze(wrapper).reflectivity(alpha)
    assert_allclose(wrapper.specular_reflectivity(alpha), expected)
    assert np.any(abs(frozen.reflectivity(alpha) - expected) > 1e-9)
    copied = copy.deepcopy(wrapper)
    copied_view = copied.dwba.profile
    assert copied_view is not profile
    assert (
        copied_view.modifiers["film"]
        is copied.coherent_model.dwba.profile.modifiers["film"]
    )
    assert copied_view.modifiers["film"] is not growth


@pytest.mark.parametrize("policy", ["shared", "state_specific"])
def test_detached_terrace_validation_preserves_source_and_matches_owned_dwba(policy):
    from ..CTRopticalfit import OpticalProfileModel
    from .test_CTRdomain_integration import _wrapper

    wrapper = _wrapper(0.57)
    wrapper.optical_reference = policy
    crystal = wrapper.coherent_model
    rods = _measurement(crystal)
    detached = OpticalProfileModel.from_model(wrapper)
    detached.augment_film("film", extension=4.5, density_gain=0.2)
    (check,) = detached.validate_dwba(wrapper, rods).rods
    assert not crystal.dwba.profile.modifiers
    crystal.dwba.profile.augment_film("film", extension=4.5, density_gain=0.2)
    result = wrapper.dwba.evaluate(0, 0, rods[0].l)
    assert_allclose(result.reflectivity, check.dwba, rtol=2e-8, atol=1e-13)


def test_live_validation_calls_native_dwba_on_same_rendered_water_profile():
    crystal = _wet_flat(0, 3, "step_tanh")
    profile = crystal.dwba.profile
    profile.augment_film("film", extension=2.0, extension_roughness=0.6)
    rods = _measurement(crystal)
    (check,) = profile.validate_dwba(rods).rods
    native = crystal.dwba.evaluate(0, 0, rods[0].l)
    assert_allclose(check.dwba, native.reflectivity, rtol=1e-8)
    assert_allclose(check.optical, abs(native.unperturbed_amplitude) ** 2, rtol=1e-8)


def test_retained_edited_fields_detect_changed_erf_liquid():
    crystal = _wet_flat(0, 3, "step_erf")
    crystal.dwba.profile.augment_film("film", density_gain=0.3)
    prepared = crystal.dwba.prepare_from_glancing(0, 0, 0.03, 0.03)
    water = crystal["water"]
    water.setWaterParameters(0.25, 0.7, 0.21, 0.25, 0.8)
    with pytest.raises(ValueError, match="water changed"):
        crystal.dwba.evaluate_prepared(prepared)
    result = crystal.dwba.evaluate_from_glancing(0, 0, 0.03, 0.03)
    assert_allclose(
        abs(result.unperturbed_amplitude) ** 2,
        crystal.specular_reflectivity(0.03),
        rtol=1e-9,
    )


def test_owned_frozen_validation_checks_source_and_optical_edits():
    import copy

    crystal = _wet_flat(0, 3, "step_tanh")
    crystal.dwba.profile.augment_film("film", extension=2.0)
    frozen = crystal.dwba.profile.freeze()
    rods = _measurement(crystal)
    (check,) = frozen.validate_dwba(crystal, rods).rods
    native = crystal.dwba.evaluate(0, 0, rods[0].l)
    assert_allclose(check.dwba, native.reflectivity, rtol=1e-8)
    detached = copy.deepcopy(frozen)
    detached.modifiers["film"].basis[1] += 1.0
    with pytest.raises(ValueError, match="frozen optical edits"):
        detached.validate_dwba(crystal, rods)
    crystal.setEnergy(10200.0)
    with pytest.raises(ValueError, match="original fitted CTR model"):
        frozen.validate_dwba(crystal, rods)


def test_frozen_validation_detects_changed_smooth_water_convention():
    crystal = _wet_flat(0, 3, "step_tanh")
    profile = crystal.dwba.profile
    frozen = profile.freeze()
    rods = _measurement(crystal)
    (check,) = frozen.validate_dwba(crystal, rods).rods
    native = crystal.dwba.evaluate(0, 0, rods[0].l)
    assert_allclose(check.dwba, native.reflectivity, rtol=1e-8)
    profile.water_solver = "native"
    with pytest.raises(ValueError, match="frozen optical edits"):
        frozen.validate_dwba(crystal, rods)


@pytest.mark.parametrize("solver", ["slab", "native"])
def test_wet_terrace_states_inherit_water_solver_and_slab_size(solver):
    from ..CTRoptics import LayeredElectricField

    wrapper = _wet_wrapper(0.4, "step_erf")
    wrapper.dwba.profile.slab_size = 0.31
    wrapper.dwba.profile.water_solver = solver
    selected = wrapper.coherent_model.materialize_domain_state("zero")
    path = selected._surface_state_plan("surface")
    _, indices, masses, _ = path._snapshot()
    for i in indices[masses > 0]:
        flat = path.state(int(i)).crystal
        assert flat.dwba.profile.water_solver == solver
        assert flat.dwba.profile.slab_size == 0.31
        assert isinstance(flat.wavefield(0.019), LayeredElectricField) == (
            solver == "slab"
        )


@pytest.mark.parametrize("pol", ["s", "p"])
def test_skip_context_changes_dwba_fields_and_restores_cached_predictions(pol):
    from .. import slab_skipping

    crystal = _wet_flat(0, 3, "step_erf")
    owner = crystal.dwba.profile
    owner.augment_film("film", extension=7, extension_roughness=2)
    alpha = np.array([0.003, 0.007, 0.014])
    fit = owner.freeze()

    def solve(h):
        return crystal.dwba.evaluate_from_glancing(
            h, 0, alpha, alpha, polarization_i=pol, polarization_f=pol
        )

    exact = solve(0)
    exact_off = solve(1)
    with slab_skipping(1e-3):
        merged = solve(0)
        merged_off = solve(1)
        assert (
            merged.prepared.reference.fingerprint
            != exact.prepared.reference.fingerprint
        )
        assert_allclose(
            abs(merged.unperturbed_amplitude) ** 2,
            fit.reflectivity(alpha, pol),
            rtol=1e-10,
            atol=2e-13,
        )
        assert_allclose(merged_off.reflectivity, exact_off.reflectivity, rtol=0.01)
        with slab_skipping(0):
            assert_allclose(
                fit.reflectivity(alpha, pol),
                abs(exact.unperturbed_amplitude) ** 2,
                rtol=1e-10,
                atol=2e-13,
            )
    assert_allclose(solve(0).reflectivity, exact.reflectivity, atol=0, rtol=0)
