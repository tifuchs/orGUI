"""Specular reflectivity fitting from frozen, finite-slab optical profiles."""

from unittest.mock import patch

import numpy as np
import pytest
from scipy.optimize import least_squares

from .. import CTRcalc, CTRopt, CTRplotutil, CTRresolution
from ..CTRopticalfit import OpticalProfileModel
from .test_CTRopt_dwba import _crystal, _ctr


def _fit(crystal, ctrs):
    model = OpticalProfileModel.from_model(crystal)
    return CTRopt.CTROptimizer(model, CTRplotutil.CTRCollection(ctrs))


@pytest.mark.parametrize("records", [True, False])
@pytest.mark.parametrize("outgoing", ["s", "p", "unanalysed"])
def test_zero_edit_matches_fresnel_in_measured_channels(records, outgoing):
    crystal = _crystal(fit_x=True)
    ctr = _ctr(crystal, records=records, s_fraction=0.3, outgoing=outgoing)
    fit = _fit(crystal, [ctr])
    fit.prepareFit()
    # Geometry for the oracle comes from the original crystal Vlieg solver.
    angles = _ctr(crystal).angles["alpha"]
    expected = np.zeros_like(angles)
    for pol, weight in (("s", 0.3), ("p", 0.7)):
        if outgoing in (pol, "unanalysed"):
            expected += weight * crystal.specular_reflectivity(angles, pol)
    np.testing.assert_allclose(fit.flat_prediction(), expected, rtol=1e-10)
    np.testing.assert_allclose(fit.weighted_residues(), (ctr.sfI - expected) / ctr.err)
    assert fit.n_parameters == 0
    assert fit.get_scale_policy(ctr.ctr_id) == "fixed"


def test_crossed_channel_is_zero_and_shared_grid_is_evaluated_once():
    crystal = _crystal()
    ctrs = [_ctr(crystal, outgoing=outgoing) for outgoing in ("s", "unanalysed", "p")]
    fit = _fit(crystal, ctrs)
    fit.prepareFit()
    with patch.object(
        fit.model, "reflectivity", wraps=fit.model.reflectivity
    ) as predict:
        predictions = fit._optical_predictions()
    assert predict.call_count == 1
    np.testing.assert_array_equal(predictions[0], predictions[1])
    np.testing.assert_array_equal(predictions[2], np.zeros(3))


@pytest.mark.parametrize("calculation", ["sample", "convolve"])
def test_resolution_averages_reflectivity(calculation):
    crystal = _crystal()
    ctr = _ctr(crystal, s_fraction=1.0, outgoing="s")
    fit = _fit(crystal, [ctr])
    resolution = CTRresolution.BoxResolution(0.02)
    fit.set_resolution(resolution, calculation)
    fit.prepareFit()
    if calculation == "convolve":
        expected = CTRresolution.fast_convolve_intensity(
            ctr.harr,
            ctr.karr,
            ctr.l,
            crystal.specular_reflectivity(ctr.angles["alpha"]),
            resolution,
            ctr.angles,
        )
    else:
        # Map sampled L to angle independently, using the measured 00L ratio.
        sine_per_l = np.sin(ctr.angles["alpha"][0]) / ctr.l[0]
        expected = CTRresolution.sample_intensity(
            ctr.harr,
            ctr.karr,
            ctr.l,
            lambda h, k, l_values: crystal.specular_reflectivity(
                np.arcsin(sine_per_l * l_values)
            ),
            resolution,
            ctr.angles,
        )
    np.testing.assert_allclose(fit.flat_prediction(), expected, rtol=1e-10)


@pytest.mark.parametrize(
    "case, message",
    [
        ("F", "reflectivity"),
        ("geometry", "equal-angle"),
        ("wrong_L", "specular 00L"),
        ("delta", "specular 00L"),
        ("chi", "chi=phi"),
        ("polarization", "polarization"),
        ("error", "uncertainties"),
        ("off_specular", "00L"),
    ],
)
def test_rejects_incompatible_measurements(case, message):
    crystal = _crystal()
    ctr = _ctr(crystal)
    if case == "F":
        ctr.reduction = CTRplotutil.MeasurementReduction("structure_factor")
    elif case == "geometry":
        ctr.angles = None
        ctr.scan_geometry = CTRplotutil.CTRScanGeometry("in", 0.01)
    elif case == "wrong_L":
        ctr.l[0] += 0.034
    elif case == "delta":
        ctr.angles["delta"][0] += 0.12
    elif case == "chi":
        ctr.angles["chi"][0] = 0.02
    elif case == "polarization":
        ctr.reduction = CTRplotutil.MeasurementReduction("reflectivity")
    elif case == "error":
        ctr.err[1] = 0.0
    elif case == "off_specular":
        ctr = _ctr(crystal, hk=(1.0, 1.0), records=False)
    with pytest.raises(ValueError, match=message):
        _fit(crystal, [ctr]).prepareFit()


def test_crystal_only_options_do_not_mutate_frozen_fit():
    crystal = _crystal()
    fit = _fit(crystal, [_ctr(crystal)])
    with pytest.raises(ValueError, match="Displacement"):
        fit.dw_zconstraints = True
    with pytest.raises(ValueError, match="Crystal callbacks"):
        fit.register_fit_callback(lambda model, x: None, [0], [1], [0.5])
    with pytest.raises(ValueError, match="slab reflectivity"):
        fit.set_dwba()
    with pytest.raises(ValueError, match="require kinematical"):
        fit.set_resolution({"a": CTRresolution.BoxResolution(0.02)})


def test_recovers_film_gain_and_preserves_caller_parameters():
    bulk = _crystal().uc_bulk
    film = CTRcalc.Film(bulk, width_layers=10, name="film")
    crystal = CTRcalc.SXRDCrystal(bulk, film)
    crystal.setEnergy(10000.0)
    model = OpticalProfileModel.from_model(crystal)
    gain = model.augment_film("film", density_gain=0.1)
    gain.addFitParameter("density_gain", limits=(0.0, 0.5))
    fit = CTRopt.CTROptimizer(model, CTRplotutil.CTRCollection([_ctr(crystal)]))
    fit.prepareFit()
    # Synthesize in native R units with one identifiable parameter.
    observation = fit.flat_prediction([0.24])
    fit.CTRs[0].sfI = observation.copy()
    fit.CTRs[0].err = observation * 0.01
    fit.prepareFit()
    result = least_squares(fit.weighted_residues, [0.1], bounds=fit.get_bounds())
    np.testing.assert_allclose(result.x, [0.24], atol=1e-7)
    np.testing.assert_allclose(fit.flat_prediction(result.x), observation, rtol=1e-8)
    assert fit.statistics(result.x)["covariance"].shape == (1, 1)
    np.testing.assert_allclose(model.getInitialParameters(), [0.1])
