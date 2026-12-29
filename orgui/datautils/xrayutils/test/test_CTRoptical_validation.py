"""Independent zero-edit and fully disordered controls for optical-window checks."""

from unittest.mock import patch

import numpy as np
import pytest
from numpy.testing import assert_allclose

from .. import CTRoptics
from ..CTRdwba import _PreparedGeometry, _amplitude_prefactor
from ..CTRfilm import Film
from ..CTRopticalfit import OpticalProfileModel
from ..CTRplotutil import CTRCollection
from .._CTRoptical_dwba import _owned_profile_reference, _planar_contrast
from .test_CTRdomain_integration import _material, _stack, _wrapper
from .test_CTRopt_dwba import _ctr


def _prepare(crystal, grid, alpha, pol):
    """Prepare independent reference fields without applying fitted molecular edits."""
    native = crystal.dwba
    ell = native._l_from_glancing(0, 0, alpha, alpha)
    zeros = np.zeros(alpha.size)
    geometry = _PreparedGeometry(
        alpha.shape,
        alpha.ndim == 0,
        np.vstack((zeros, zeros, ell.ravel())),
        alpha.ravel(),
        alpha.ravel(),
        None,
    )
    _, atomic, base = native._atomic_model_snapshot()
    atomic, grid = _owned_profile_reference(atomic, base, grid)
    return native._prepare_explicit(
        geometry, native._reference(grid), atomic, pol, pol, 1e-7, 1e-8
    )


def _measurement(crystal):
    rod = _ctr(crystal, l_values=[0.065, 0.01, 0.032], records=False)
    return CTRCollection([rod])


@pytest.mark.parametrize("policy", ["single", "shared", "state_specific"])
def test_zero_edits_agree_with_native_full_model(policy):
    source = (
        _stack([Film(_material(0), width_layers=4, name="film")])
        if policy == "single"
        else _wrapper(0.37)
    )
    crystal = source
    if policy != "single":
        source.optical_reference = policy
        crystal = source.coherent_model
    rods = _measurement(crystal)
    model = OpticalProfileModel.from_model(source)
    result = model.validate_dwba(source, rods, sigma_limit=1e6)
    (check,) = result.rods
    expected = source.dwba.evaluate(0, 0, rods[0].l).reflectivity
    assert_allclose(check.dwba, expected, rtol=1e-8, atol=1e-14)
    assert_allclose(result.selected_measurements()[0].l, rods[0].l)


def test_edited_disordered_crystal_contains_only_total_optical_reflection():
    crystal = _stack([Film(_material(0), width_layers=4, name="film")])
    crystal.uc_bulk.crystallinity = 0.0
    crystal["film"].unitcell.crystallinity = 0.0
    model = OpticalProfileModel.from_model(crystal)
    rods = _measurement(crystal)
    (base,) = model.validate_dwba(crystal, rods).rods
    model.add_layer(
        "cap",
        anchor="surface",
        material="film",
        thickness=7.0,
        electron_density=0.2,
        roughness=0.7,
    )
    (edited,) = model.validate_dwba(crystal, rods).rods
    assert_allclose(edited.dwba, edited.optical, rtol=2e-10, atol=1e-14)
    assert np.any(abs(edited.optical - base.optical) > 1e-6)
    crystal["film"].unitcell.crystallinity = 1.0
    with pytest.raises(ValueError, match="original fitted"):
        model.validate_dwba(crystal, rods)


@pytest.mark.parametrize("pol", ["s", "p"])
def test_signed_planar_response_matches_perturbed_slab_amplitude(pol):
    """The shared state-minus-mean term has the correct sign and scale."""
    crystal = _stack([Film(_material(0), width_layers=4, name="film")])
    profile = crystal.dwba._atomic_model_snapshot()[2]
    angles = np.array([0.003, 0.007, 0.013])
    prep = _prepare(crystal, profile, angles, pol)
    difference = np.zeros_like(profile.values[:, 1:])
    difference[-2] = -1e-4 * profile.values[-2, 1:]
    edited = profile.values.copy()
    edited[:, 1:] += difference

    def reflection(values):
        return CTRoptics.solve_electric_field(
            values, 10000.0, angles, pol, boundaries=profile.boundaries,
            periodic_layers=profile.periodic_layers
        ).r_S

    direct = reflection(edited) - reflection(profile.values)
    linear = _amplitude_prefactor(prep) * _planar_contrast(
        crystal.dwba, prep, difference
    )
    assert_allclose(linear, direct, rtol=1e-5, atol=1e-14)


def test_planar_contrast_skips_only_fully_off_specular_scans():
    """Keep the native specular mask for mixed and nearly specular rays."""
    native = _stack([Film(_material(0), width_layers=4, name="film")]).dwba
    h = np.array([0.0, 1e-15, 1e-9, 1.0])  # r.l.u., straddling the Q_parallel cutoff
    mixed = native.prepare_from_glancing(h, 0, 0.007, 0.007)
    off = native.prepare_from_glancing(h[2:], 0, 0.007, 0.007)
    np.testing.assert_array_equal(mixed.is_specular, [1, 1, 0, 0])
    difference = np.zeros_like(mixed.reference.profile.values[:, 1:])
    difference[-2, 0] = 1e-8
    with patch.object(native, "_evaluate_raw", wraps=native._evaluate_raw) as raw:
        assert _planar_contrast(native, off, difference) == 0.0
        raw.assert_not_called()
        result = _planar_contrast(native, mixed, difference)
        raw.assert_called_once()
    assert result[0] != 0
    assert_allclose(result[1], result[0], rtol=1e-12)
    np.testing.assert_array_equal(result[2:], 0.0)


def test_window_stops_at_first_failed_l_even_for_out_of_order_measurements():
    crystal = _stack([Film(_material(0), width_layers=4, name="film")])
    model = OpticalProfileModel.from_model(crystal)
    rods = _measurement(crystal)
    # Supply relative experimental precision so that the first and last
    # points by L pass individually but the middle point fails.
    (initial,) = model.validate_dwba(crystal, rods).rods
    residual = abs(initial.optical - initial.dwba)
    rods[0].err = residual / np.array([0.1, 0.1, 2.0])
    check = model.validate_dwba(crystal, rods, sigma_limit=1.0)
    np.testing.assert_array_equal(check.rods[0].accepted, [False, True, False])
    assert_allclose(check.selected_measurements()[0].l, [rods[0].l[1]])


@pytest.mark.parametrize("policy", ["scaled", "global"])
def test_relative_validation_fits_full_dwba_and_scales_both_curves(policy):
    crystal = _stack([Film(_material(0), width_layers=4, name="film")])
    profile = crystal.dwba.profile
    rods = _measurement(crystal)
    (absolute,) = profile.validate_dwba(rods).rods
    rods.extend(_measurement(crystal))
    for i, rod in enumerate(rods, start=1):
        rod.sfI = i * absolute.dwba * np.array([8.0, 10.0, 13.0])
        rod.err = i * abs(absolute.optical - absolute.dwba) / [0.2, 0.01, 2.0]
        rod.weight = np.array([3.0, 0.5, 2.0])

    def normal_terms(rod):
        weights = rod.weight / rod.err**2
        overlap = np.sum(weights * absolute.dwba * rod.sfI)
        return overlap, np.sum(weights * absolute.dwba**2)

    totals = np.sum([normal_terms(rod) for rod in rods], axis=0)
    result = profile.validate_dwba(rods, scale_policy={"R": policy}, sigma_limit=1)
    for rod, check in zip(rods, result.rods, strict=True):
        num, den = totals if policy == "global" else normal_terms(rod)
        scale = num / den
        assert_allclose(check.scale, scale)
        assert_allclose(check.optical, scale * absolute.optical)
        assert_allclose(check.dwba, scale * absolute.dwba)
        difference_sigma = scale * (absolute.optical - absolute.dwba) / rod.err
        assert_allclose(check.difference_sigma, difference_sigma)
        np.testing.assert_array_equal(check.accepted, [False, True, False])
        i = 1  # The sole accepted point in the original measurement order.
        expected = rod.weight[i] * (
            (scale * absolute.optical[i] - rod.sfI[i])**2
            - (scale * absolute.dwba[i] - rod.sfI[i])**2
        ) / rod.err[i]**2
        assert_allclose(check.delta_chi2, expected)
    for rod, selected in zip(rods, result.selected_measurements(), strict=True):
        assert_allclose(selected.sfI, rod.sfI[1:2])
        assert_allclose(selected.err, rod.err[1:2])


@pytest.mark.parametrize("kind", ["step_tanh", "step_erf"])
def test_smooth_water_validation_uses_shared_slabs_with_density_gain(kind):
    from .test_CTRwet_orientation_dwba import _wet_flat

    source, oracle = (_wet_flat(0, 2, kind) for _ in range(2))
    for crystal in (source, oracle):
        film = crystal["film"]
        film.unitcell.crystallinity = 0.0
        film.createLayers()
    rods = _measurement(source)
    model = OpticalProfileModel.from_model(source)
    alpha = np.arcsin(
        rods[0].l * model.reference_001[2] / (2 * model.ambient_wave_number)
    )
    oracle.dwba.profile.water_slice_width = model.water_slice_width
    for gain in (0.0, 0.2):
        if gain:
            model.augment_film("film", density_gain=gain)
            oracle.weights[oracle.getUcIndex("film")] *= 1 + gain
        expected = oracle.dwba.evaluate_from_glancing(0, 0, alpha, alpha).reflectivity
        (check,) = model.validate_dwba(source, rods).rods
        assert_allclose(check.dwba, expected, rtol=1e-7, atol=1e-12)


def test_bounded_wet_crystal_validates_the_native_coherent_average():
    from .test_CTRfinite_terrace_water import _wet_model

    source = _wet_model().coherent_model
    model = OpticalProfileModel.from_model(source)
    rods = _measurement(source)
    alpha = np.arcsin(
        rods[0].l * model.reference_001[2] / (2 * model.ambient_wave_number)
    )
    expected = source.dwba.evaluate_from_glancing(0, 0, alpha, alpha).reflectivity
    (baseline,) = model.validate_dwba(source, rods).rods
    assert_allclose(baseline.dwba, expected, rtol=1e-8, atol=1e-12)
    model.augment_film("film", extension=2.0, extension_roughness=0.4)
    (grown,) = model.validate_dwba(source, rods).rods
    assert np.isfinite(grown.dwba).all() and np.any(grown.dwba != baseline.dwba)
