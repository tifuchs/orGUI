"""Fit-scoped DWBA height mixing before resolution, reduction and scaling."""

from unittest.mock import patch

import numpy as np
import pytest

from .. import CTRopt, CTRplotutil, CTRresolution, ctr_fitting
from ..CTRdistributions import RecenteredSkellamProfile
from ..CTRincoherent import SurfaceHeightDomains
from ._finite_optical_models import height_model
from .test_CTRincoherent_dwba import _model
from .test_CTRopt_dwba import _ctr
from .test_CTRoptical_attachment import _water


def _optimizer(model):
    crystal = model.coherent_model
    model.addFitParameter("incoherent_fraction", (0., 1.), name="fraction")
    rods = CTRplotutil.CTRCollection([
        _ctr(crystal, quantity="reflectivity"),
        _ctr(crystal, hk=(1, 0), quantity="structure_factor", records=False,
             s_fraction=.6, outgoing="unanalysed", polarization_factor=np.full(3, .8),
             geometry=CTRplotutil.CTRScanGeometry("in", .003), l_values=[.4, .5, .6]),
    ])
    opt = CTRopt.CTROptimizer(model, rods)
    opt.set_dwba()
    return opt


@pytest.mark.parametrize("policy,resolution", [
    ("shared", "sample"), ("state_specific", "convolve"),
])
def test_fraction_step_reuses_endpoints_and_reduces_again(policy, resolution):
    """Keep per-pose mixing order and reapply polarization, resolution and F scale."""
    model = _model(policy=policy)
    poses = [np.column_stack((np.eye(3), [x, 0., 0.])) for x in (0., .17)]
    model.coherent_model.set_component_inc_domains(
        ["film", "surface"], poses, [.65, .35], names=["a", "b"]
    )
    opt = _optimizer(model)
    opt.set_resolution(CTRresolution.GaussianResolution(.015, 0, 0),
                       calculation=resolution)
    with ctr_fitting():
        opt.prepareFit()
        start = opt.weighted_residues([.205])
        with patch.object(opt.model.dwba, "batch", side_effect=AssertionError):
            results = [opt.weighted_residues([f]) for f in (0., .73, 1.)]
    assert not np.array_equal(start, results[1])
    for fraction, result in zip((0., .73, 1.), results, strict=True):
        np.testing.assert_array_equal(result, opt.weighted_residues([fraction]))


def test_shared_zero_fraction_cannot_supply_missing_endpoint():
    """The coherent shortcut omits flat states until a nonzero fraction needs them."""
    opt = _optimizer(_model(fraction=0.))
    with ctr_fitting():
        opt.prepareFit()
        start = opt.weighted_residues([0.])
        result = opt.weighted_residues([.7])
    assert not np.array_equal(start, result)
    np.testing.assert_array_equal(result, opt.weighted_residues([.7]))


def test_attached_water_fraction_step_and_cap_change():
    """Unchanged water contacts can reuse channels, a shifted cap cannot."""
    model = height_model("state_specific")
    profile = model.dwba.profile
    cap = profile.add_layer(
        "cap", anchor=("film", "top"), material="film", interface="maxwell",
        interface_width=1.1, offset=2., roughness=.5, thickness=10.,
        electron_density=.1,
    )
    profile.attach_water(_water(), anchor=("cap", "top"), share_interface=False)
    cap.addFitParameter("thickness", (0., 40.))
    opt = _optimizer(model)
    opt.CTRs[0].angles = None  # Generate Vlieg rays inside water for both rods.
    with ctr_fitting():
        opt.prepareFit()
        opt.weighted_residues([.205, 10.])
        with patch.object(opt.model.dwba, "batch", side_effect=AssertionError):
            mixed = opt.weighted_residues([.55, 10.])
        shifted = opt.weighted_residues([.55, 10.2])
    assert not np.array_equal(mixed, shifted)
    np.testing.assert_array_equal(mixed, opt.weighted_residues([.55, 10.]))
    np.testing.assert_array_equal(shifted, opt.weighted_residues([.55, 10.2]))


def test_fraction_cache_tracks_live_inputs_and_ray_grid():
    """Rebuild on in-place material edits, reference policy and generated rays."""
    opt = _optimizer(_model(RecenteredSkellamProfile(.1, .05, .02)))
    with ctr_fitting():
        opt.prepareFit()
        opt.weighted_residues([.2])
        previous = opt.weighted_residues([.2])
        for change in ("material", "policy", "grid"):
            if change == "material":
                opt.xtal.uc_bulk.basis_0[0, 6] *= .8
            elif change == "policy":
                opt.model.optical_reference = "state_specific"
            else:
                opt.CTRs[1].l[0] += .02
            result = opt.weighted_residues([.2])
            with ctr_fitting(dwba_work_bytes=0):
                expected = opt.weighted_residues([.2])
            assert not np.array_equal(previous, expected)
            np.testing.assert_array_equal(result, expected)
            previous = result


def test_custom_height_model_bypasses_endpoint_reuse():
    """Third-party models may depend on additional mutable state."""
    class CustomHeightModel(SurfaceHeightDomains):
        pass

    opt = _optimizer(CustomHeightModel(_model().coherent_model, surface="surface",
                                      incoherent_fraction=.3))
    with ctr_fitting():
        opt.prepareFit()
        opt.weighted_residues([.3])
        state = opt.model.dwba
        with patch.object(state, "evaluate_from_vlieg",
                          wraps=state.evaluate_from_vlieg) as evaluate:
            opt.weighted_residues([.5])
            assert evaluate.called
