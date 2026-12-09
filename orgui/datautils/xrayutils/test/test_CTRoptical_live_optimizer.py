"""Crystal-owned XRR fit parameters and the crystalline snapshot work budget."""

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal

from .. import CTRcalc, CTRopt, CTRopticalfit, CTRplotutil, CTRuc
from ._finite_optical_models import height_model
from .test_CTRopt_dwba import _crystal, _ctr


def _fit(*, fit_width=False):
    substrate = _crystal().uc_bulk
    cell = CTRuc.UnitCell([3.0, 3.0, 4.0], [90.0] * 3)
    cell.addAtom("Ni", [0.0, 0.0, 0.0], 0.1, 0.1, 1.0)
    film = CTRcalc.Film(cell, width_layers=8, name="film")
    crystal = CTRcalc.SXRDCrystal(substrate, film)
    crystal.setEnergy(10000.0)
    if fit_width:
        film.addFitParameter("W", limits=(4.0, 12.0), name="crystal_width")
    growth = crystal.dwba.profile.augment_film("film", extension=1.0)
    growth.addFitParameter("extension", limits=(0.0, 8.0))
    rod = _ctr(crystal, records=False, l_values=[0.02, 0.07, 0.25])
    fit = CTRopt.CTROptimizer(
        crystal, CTRplotutil.CTRCollection([rod]), calculation="xrr"
    )
    fit.prepareFit()
    return crystal, fit


def test_optical_trials_use_the_fit_crystal_and_freeze_once(monkeypatch):
    source, fit = _fit()
    assert fit.model is fit.xtal and fit.model is not source
    assert fit.fitparnames == ["film extension"]
    angles = fit._optical_angles[0]["alpha"]

    def forbid(*args, **kwargs):
        pytest.fail("optical-only trial rebuilt the crystalline baseline")

    with monkeypatch.context() as guard:
        guard.setattr(type(source.dwba), "_atomic_model_snapshot", forbid)
        first = fit.flat_prediction([1.0])
        second = fit.flat_prediction([4.0])
        assert_array_equal(fit.flat_prediction([4.0]), second)
    assert np.max(abs(first - second)) > 1e-7
    assert_array_equal(fit.model.getInitialParameters(), [4.0])
    assert_array_equal(source.getInitialParameters(), [1.0])
    assert_allclose(second, fit.model.specular_reflectivity(angles), rtol=1e-12)
    fit.set_errors([0.25])
    assert_array_equal(fit.model.getFitErrors(), [0.25])
    fit.model.setLimits([[0.5, 6.0]])
    with pytest.raises(ValueError, match="after prepareFit"):
        fit.flat_prediction([2.0])


def test_xrr_refits_analytical_scale_at_each_trial():
    """A relative R measurement uses its own units for predictions and errors."""
    crystal, absolute = _fit()
    rod = absolute.CTRs[0]
    rod.sfI = 72.0 * absolute.flat_prediction([4.0])
    rod.err = rod.sfI * [0.03, 0.1, 0.05]
    rod.weight = np.array([1.0, 2.0, 0.5])
    fit = CTRopt.CTROptimizer(
        crystal, absolute.CTRs, calculation="xrr", scale_policy={"R": "scaled"}
    )
    fit.prepareFit()
    for extension in ([1.0], [4.0]):
        prediction = absolute.flat_prediction(extension)
        weights = rod.weight / rod.err**2
        scale = np.sum(weights * prediction * rod.sfI) / np.sum(weights * prediction**2)
        assert_allclose(fit.flat_prediction(extension), scale * prediction)
        residuals = np.sqrt(weights) * (rod.sfI - scale * prediction)
        assert_allclose(fit.weighted_residues(), residuals, atol=1e-11)
    assert_allclose(fit.calculated_CTRs[0].sfI, rod.sfI)


def test_structural_trial_rebuilds_only_after_structure_changes(monkeypatch):
    source, fit = _fit(fit_width=True)
    assert fit.fitparnames == ["crystal_width", "film extension"]
    profile_type = type(fit.model.dwba.profile)
    original = profile_type.freeze
    builds = []

    def count_freezes(self, *args, **kwargs):
        builds.append(1)
        return original(self, *args, **kwargs)

    monkeypatch.setattr(profile_type, "freeze", count_freezes)
    first = fit.flat_prediction([8.0, 2.0])
    assert not builds
    second = fit.flat_prediction([6.0, 2.0])
    assert len(builds) == 1
    assert_array_equal(fit.flat_prediction([6.0, 2.0]), second)
    assert len(builds) == 1
    assert np.max(abs(first - second)) > 1e-7
    assert_array_equal(source.getInitialParameters(), [8.0, 1.0])
    # Invalid optical proposals must not partially apply a structural change.
    with pytest.raises(ValueError, match="outside"):
        fit.model.setParameters([5.0, -1.0])
    assert_array_equal(fit.model.getInitialParameters(), [6.0, 2.0])
    fit.set_errors([0.2, 0.5])
    assert_array_equal(fit.model.getFitErrors(), [0.2, 0.5])
    fit.model.clearParameters()
    assert not fit.model.fitparnames
    assert fit.model.dwba.profile.modifiers["film"].basis[1] == 2.0


def test_failed_refreeze_recovers_previous_trial(monkeypatch):
    _, fit = _fit(fit_width=True)
    expected = fit.flat_prediction([8.0, 2.0])

    def failed(*args, **kwargs):
        raise ValueError("invalid trial reference")

    with monkeypatch.context() as guard:
        guard.setattr(type(fit.model.dwba.profile), "freeze", failed)
        with pytest.raises(ValueError, match="invalid trial reference"):
            fit.flat_prediction([6.0, 2.0])
    assert_array_equal(fit.flat_prediction([8.0, 2.0]), expected)
    assert_array_equal(fit.model.getInitialParameters(), [8.0, 2.0])


@pytest.mark.parametrize("policy", ["shared", "state_specific"])
def test_wrapped_fit_preserves_terrace_policy(policy):
    source = height_model(policy=policy)
    crystal = source.coherent_model
    gain = crystal.dwba.profile.augment_film("film", density_gain=0.1)
    gain.addFitParameter("density_gain", limits=(0.0, 0.4))
    rods = CTRplotutil.CTRCollection([_ctr(crystal, records=False)])
    fit = CTRopt.CTROptimizer(source, rods, calculation="xrr")
    fit.prepareFit()
    actual = fit.flat_prediction([0.2])
    assert_array_equal(source.getInitialParameters(), [0.1])
    expected = fit.xtal.dwba.profile.freeze(fit.model)
    assert expected.snapshot.groups[0].optical_reference == policy
    assert_allclose(actual, expected.reflectivity(fit._optical_angles[0]["alpha"]))


def test_frozen_and_live_modifier_ownership_after_render():
    source, _ = _fit()
    live = source.dwba.profile
    live.freeze().setParameters([2.0])
    assert_array_equal(source.getInitialParameters(), [2.0])
    optics = np.array([2.4e-5, 3e-7])
    layer_options = dict(thickness=3.0, electron_density=0.45, material=optics)
    cap = live.add_layer("cap", anchor=("film", "top"), **layer_options)
    angles = np.linspace(0.003, 0.06, 15)
    frozen = CTRopticalfit.OpticalProfileModel.from_model(source)
    attached = live.freeze()
    initial = attached.reflectivity(angles)
    assert_array_equal(frozen.reflectivity(angles), initial)
    assert cap.material == tuple(optics)
    optics[:] *= 2
    assert cap.material != tuple(optics)
    for field in ("anchor", "volume_fraction", "material"):
        with pytest.raises(AttributeError):
            setattr(cap, field, None)
    # Replace with a different cap having identical named fit parameters.
    # Frozen structural evaluators follow their own modifier mapping.
    del live.modifiers["cap"]
    live.add_layer("cap", anchor=("film", "bottom"), **layer_options)
    revised = attached.reflectivity(angles)
    assert_array_equal(frozen.reflectivity(angles), initial)
    assert np.max(abs(revised - initial)) > 1e-7
    assert_allclose(source.specular_reflectivity(angles), revised, rtol=1e-12)


def test_callback_edits_fixed_crystal_input_before_optical_trial():
    _, fit = _fit(fit_width=True)

    def change_occupancy(crystal, values):
        crystal.uc_bulk.basis[0, 6] = values[0]

    fit.register_fit_callback(change_occupancy, [0.1], [1.0], [1.0], name="occupancy")
    fit.prepareFit()
    first = fit.flat_prediction([1.0, 8.0, 1.5])
    for width in (8.0, 6.0):
        second = fit.flat_prediction([0.3, width, 1.5])
        assert fit.model.uc_bulk.basis[0, 6] == 0.3
        assert fit.model["film"].basis[0] == width
        assert np.max(abs(second - first)) > 1e-7
        angles = fit._optical_angles[0]["alpha"]
        assert_allclose(second, fit.model.specular_reflectivity(angles))
