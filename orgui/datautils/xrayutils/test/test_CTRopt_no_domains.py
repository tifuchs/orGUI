"""Fit-local optical reuse on native crystals without lateral domains."""

from unittest import mock

import numpy as np
import pytest
from numpy.testing import assert_array_equal

from .. import CTRopticalfit, ctr_fitting
from .._CTRsurface_states import _SurfaceStatePlan
from ..CTRdistributions import PoissonProfile
from ..CTRopt import CTROptimizer
from ..CTRplotutil import CTRCollection
from ._finite_optical_models import _domain_stack, _stack
from .test_CTRdissolution import _flat
from .test_CTRopt_dwba import _ctr
from .test_CTRoptical_layer_api import _layer, _local


def _optimizer(crystal, path):
    xrr = path == "xrr"
    rods = ([_ctr(crystal, records=False)] if xrr else [
        _ctr(crystal, records=False, quantity="structure_factor", hk=hk)
        for hk in [(1, 0), (1, 1)]
    ])
    opt = CTROptimizer(
        crystal, CTRCollection(rods), calculation="xrr" if xrr else None,
        scale_policy={"R": "fixed", "F": "fixed"},
    )
    if path == "dwba":
        opt.set_dwba()
    return opt


def _single():
    crystal = _domain_stack(.04)
    crystal.set_component_inc_domains(["film", "surface"], [], [])
    assert not crystal._has_inc_domains()
    return crystal


@pytest.mark.parametrize("path", ["dwba", "xrr", "kinematic"])
def test_single_domain_trials(path):
    """Compare joint, height, cap-only and repeated updates with full assembly."""
    reference = _optimizer(_single(), path)
    p = reference.get_parameters()
    trials = [p + delta for delta in (
        [0., -.1, 0., 0.], [0., -.1, .2, 0.], [0., -.1, .2, .5],
        [0., -.1, .2, .5], [.1, 0., 0., 0.], [0., 0., 0., 0.],
    )]
    with ctr_fitting(dwba_work_bytes=0):
        reference.prepareFit()
        expected = [reference.weighted_residues(x.copy()).copy() for x in trials]
    opt = _optimizer(_single(), path)
    with (
        ctr_fitting(),
        mock.patch.object(_SurfaceStatePlan, "state", side_effect=AssertionError),
        mock.patch.object(CTRopticalfit, "freeze_model",
                          wraps=CTRopticalfit.freeze_model) as freeze,
    ):
        opt.prepareFit()
        for x, result, changed in zip(trials, expected, [1, 1, 0, 0, 1, 1]):
            freeze.reset_mock()
            assert_array_equal(opt.weighted_residues(x.copy()), result)
            assert freeze.call_count == (0 if path == "kinematic" else changed)


def test_uncapped_dwba_uses_native_planes():
    """Unmodified films need the union grid without any per-film inventory."""
    crystal = _stack(PoissonProfile(.04), 8, "primitive")
    crystal["surface"].addFitParameter("W", (0., 1.), name="growth")
    reference = _optimizer(crystal, "dwba")
    reference.prepareFit()
    expected = reference.weighted_residues(np.array([.12])).copy()
    opt = _optimizer(crystal, "dwba")
    with (
        ctr_fitting(),
        mock.patch.object(_SurfaceStatePlan, "state", side_effect=AssertionError),
        mock.patch.object(CTRopticalfit, "freeze_model", side_effect=AssertionError),
    ):
        opt.prepareFit()
        assert_array_equal(opt.weighted_residues(np.array([.12])), expected)
        with mock.patch.object(_SurfaceStatePlan, "_optical_snapshot",
                               side_effect=AssertionError):
            assert_array_equal(opt.weighted_residues(np.array([.12])), expected)


def test_flat_dwba_reuses_validated_film_after_stacking():
    """Refreshing derived layer cells must not invalidate the next cap edit."""
    crystal = _flat(3)
    crystal["flat"].unitcell.addFitParameter(([0], "occ"), (.1, 1.), name="occ")
    layer = _layer(crystal.dwba.profile, "flat", interface="maxwell", thickness=5.)
    layer.addFitParameter("thickness", (0., 10.))
    opt = _optimizer(crystal, "dwba")
    with ctr_fitting(), mock.patch.object(
        CTRopticalfit, "freeze_model", wraps=CTRopticalfit.freeze_model
    ) as freeze:
        opt.prepareFit()
        freeze.reset_mock()
        opt.weighted_residues(np.array([.6, 5.]))
        assert freeze.call_count == 1
        opt.weighted_residues(np.array([.6, 6.]))
        assert freeze.call_count == 1
        # Carry the in-place edit through the setter's basis reset.
        opt.xtal.uc_bulk.basis[0, 6] *= .9
        opt.xtal.uc_bulk.basis_0[0, 6] *= .9
        opt.weighted_residues(np.array([.6, 6.]))
        assert freeze.call_count == 2


def test_kinematic_joint_maxwell_validation():
    """Check proposed film density and reject both blocks before any mutation."""
    crystal = _flat(3)
    crystal.addFitParameter(
        {"flat": {"cell": "unitcell", "lattice": "c"}}, (4.0, 8.0), name="c"
    )
    profile = crystal.dwba.profile
    layer = _layer(profile, "flat", interface="maxwell", areal_density=6.344)
    layer.addFitParameter("areal_density")
    minimum = _local(profile).minimum_areal_density
    opt = _optimizer(crystal, "kinematic")
    start = opt.get_parameters().copy()
    with ctr_fitting(), mock.patch.object(
        CTRopticalfit, "freeze_model", side_effect=AssertionError
    ):
        opt.prepareFit()
        with pytest.raises(ValueError, match="minimum"):
            opt.weighted_residues(np.array([start[0] * .9, minimum * 1.01]))
        assert_array_equal(opt.model.getInitialParameters(), start)
        valid = np.array([start[0] * 1.1, minimum * .99])
        opt.weighted_residues(valid.copy())
        with mock.patch.object(CTRopticalfit, "_film_material",
                               side_effect=AssertionError):
            # A cap-only proposal can reuse density but must still check dose.
            with pytest.raises(ValueError, match="minimum"):
                opt.weighted_residues(np.array([valid[0], minimum * .5]))
        assert_array_equal(opt.model.getInitialParameters(), valid)
    assert _local(opt.model.dwba.profile).areal_density == pytest.approx(valid[1])


def test_linked_layers_keep_full_kinematic_validation():
    """An attached layer needs the actual parent edge on the trial structure."""
    crystal = _flat(3)
    crystal["flat"].unitcell.addFitParameter(([0], "occ"), (.1, 1.), name="occ")
    profile = crystal.dwba.profile
    _layer(profile, "flat", interface="maxwell", thickness=5.)
    profile.add_layer(
        "oxide", anchor=("cap", "top"), thickness=3., roughness=.6,
        electron_density=.15, material="flat",
    )
    opt = _optimizer(crystal, "kinematic")
    with ctr_fitting(), mock.patch.object(
        CTRopticalfit, "freeze_model", wraps=CTRopticalfit.freeze_model
    ) as freeze:
        opt.prepareFit()
        freeze.reset_mock()
        opt.weighted_residues(np.array([.6]))
        assert freeze.call_count == 1
