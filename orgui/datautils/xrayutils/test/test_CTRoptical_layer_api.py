"""End-to-end tests for optical layers specified by geometry or inventory."""

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal

from .._CTRoptical_modifiers import _Box, _modifier_from_config, _modifier_to_config
from ..CTRcalc import SXRDCrystal
from ..CTRopt import CTROptimizer
from ..CTRopticalfit import OpticalProfileModel
from ..CTRplotutil import CTRCollection
from ._finite_optical_models import height_model
from .test_CTRdissolution import _flat
from .test_CTRopt_dwba import _ctr
from .test_CTRoptical_fit import _snapshot


_ANGLES = np.array([0.003, 0.015, 0.042])  # glancing angles in radians


def _layer(profile, film="film", **kwargs):
    options = dict(
        anchor=(film, "top"),
        material=film,
        offset=0.25,
        roughness=2.05,
        interface_width=1.0,
        electron_density=0.61,
    )
    return profile.add_layer("cap", **(options | kwargs))


def _local(profile):
    (terrace,) = profile.layer_summary("cap").terraces
    return terrace


def test_original_record_and_linked_box_survive_width_refinement():
    """The existing roughness fit moves both edges even after a text round trip."""
    record = dict(
        name="cap",
        kind="layer",
        anchor=("film", "top"),
        material="film",
        thickness=4.0,
        offset=-0.25,
        roughness=2.0,
        electron_density=0.61,
        volume_fraction=None,
    )
    layer = _modifier_from_config(record.copy())
    assert _modifier_to_config(layer) == record
    assert_array_equal(layer.basis, [-0.25, 4.0, 0.61, 2.0])
    model = OpticalProfileModel(_snapshot())
    model.modifiers["cap"] = layer
    layer.addFitParameter("roughness")
    for width in (2.0, 1.5):
        model.setParameters([width])
        (state,) = model.state_profiles()
        expected = _Box(7.0 - 0.25, 4.0, width).averages(state.total.boundaries)
        assert_allclose(state.extra_rho[1:-1], 0.6 * 0.61 * expected, atol=1e-14)
        assert _local(model).equivalent_thickness == pytest.approx(4.0)


@pytest.mark.parametrize("interface", ["erf", "maxwell"])
def test_outer_position_and_thickness_follow_distinct_offset_rules(interface):
    """Sharing an initial geometry leaves two distinct ways to fit the offset."""
    span = OpticalProfileModel(_snapshot())
    edge = OpticalProfileModel(_snapshot())
    for model, extent in (
        (span, {"thickness": 10.4}),
        (edge, {"outer_position": 10.65}),
    ):
        layer = _layer(model, interface=interface, **extent)
        layer.addFitParameter("offset")
        layer.addFitParameter("roughness")
        assert layer.parameterLookup[next(iter(extent))] == 1
        assert model.fitparnames == ["cap offset", "cap roughness"]
    assert_allclose(span.reflectivity(_ANGLES), edge.reflectivity(_ANGLES), rtol=1e-9)
    span.setParameters([0.5, 2.05])
    edge.setParameters([0.5, 2.05])
    assert _local(span).outer_position == pytest.approx(10.90)
    assert _local(edge).outer_position == pytest.approx(10.65)
    assert np.max(abs(span.reflectivity(_ANGLES) - edge.reflectivity(_ANGLES))) > 1e-10
    saved = _local(edge)
    edge.setParameters([0.5, 5.0])
    assert _local(edge).outer_position == pytest.approx(10.65)
    if interface == "maxwell":
        assert _local(edge).outer_parameter != pytest.approx(saved.outer_parameter)
        assert edge.layer_summary("cap").feasibility_margin == pytest.approx(
            10.65 - 5.0 * np.sqrt(2 * np.log(2.0))
        )
    else:
        assert edge.layer_summary("cap").feasibility_margin is None


@pytest.mark.parametrize("interface", ["erf", "maxwell"])
def test_covered_area_and_density_refinement_at_fixed_amount(interface):
    """Per-terrace targets are independent of coverage and unrelated additions."""
    dose = OpticalProfileModel(_snapshot())
    equiv = OpticalProfileModel(_snapshot())
    for model, extent in (
        (dose, {"areal_density": 6.344}),
        (equiv, {"equivalent_thickness": 10.4}),
    ):
        layer = _layer(model, interface=interface, **extent)
        layer.addFitParameter("electron_density")
        assert _local(model).weight == pytest.approx(0.6)
        assert _local(model).areal_density == pytest.approx(6.344)
        assert model.added_areal_density() == pytest.approx(0.6 * 6.344)
    assert_allclose(dose.reflectivity(_ANGLES), equiv.reflectivity(_ANGLES), rtol=1e-8)
    dose.setParameters([0.8])
    equiv.setParameters([0.8])
    assert _local(dose).equivalent_thickness == pytest.approx(6.344 / 0.8)
    assert _local(equiv).areal_density == pytest.approx(10.4 * 0.8)
    assert _local(dose).outer_position != pytest.approx(_local(equiv).outer_position)
    dose.augment_film("film", density_gain=0.1)
    assert dose.layer_summary("cap").areal_density == pytest.approx(0.6 * 6.344)
    assert dose.added_areal_density() == pytest.approx(0.6 * (6.344 + 7 * 0.1))


def test_independent_edges_at_zero_span_still_contain_material():
    """A zero-width box and two independent diffuse edges have different areas."""
    model = OpticalProfileModel(_snapshot())
    _layer(model, thickness=0.0, interface_width=2.0, roughness=2.0)
    assert model.added_areal_density() == pytest.approx(0.6 * 0.61 * 2 / np.sqrt(np.pi))
    for interface in ("erf", "maxwell"):
        empty = OpticalProfileModel(_snapshot())
        bare = empty.reflectivity(_ANGLES)
        _layer(empty, interface=interface, equivalent_thickness=0.0)
        assert empty.added_areal_density() == 0.0
        assert_array_equal(empty.reflectivity(_ANGLES), bare)


def test_erf_outer_position_can_refine_below_the_anchor():
    """An independent erf pair allows reversed midpoints at low inventory."""
    model = OpticalProfileModel(_snapshot())
    layer = _layer(model, outer_position=0.25)
    layer.addFitParameter("outer_position")
    _, lower, _ = layer.getStartParamAndLimits()
    assert lower[0] < -0.5
    model.setParameters([-0.5])
    local = _local(model)
    assert local.outer_position == pytest.approx(-0.5)
    assert 0 < local.below_areal_density < local.areal_density


@pytest.mark.parametrize(
    "options",
    [
        {},
        {"thickness": 10.4, "outer_position": 10.65},
        {"areal_density": 0, "equivalent_thickness": 0},
        {"thickness": 1.0, "interface": "unknown"},
        {"thickness": 2.0, "interface_width": -0.5},
        {"areal_density": 1.0, "electron_density": 0.0},
        {"thickness": 10.4, "interface": "maxwell", "anchor": "surface"},
        {"thickness": 10.4, "interface": "maxwell", "anchor": ("film", "bottom")},
        {"interface": "maxwell", "outer_position": 1.0},
        {"interface": "maxwell", "areal_density": 0.01},
    ],
)
def test_invalid_layer_is_never_registered(options):
    """Reject ambiguous, unsupported and infeasible requests at registration."""
    model = OpticalProfileModel(_snapshot())
    with pytest.raises(ValueError):
        _layer(model, **options)
    assert not model.modifiers


def test_rejected_maxwell_trial_does_not_change_frozen_profile():
    """Reject an infeasible amount, even when it satisfies the fit bounds."""
    model = OpticalProfileModel(_snapshot())
    layer = _layer(model, interface="maxwell", areal_density=6.344)
    layer.addFitParameter("offset")
    layer.addFitParameter("areal_density", limits=(0.0, 20.0))
    model.setParameters([0.5, 5.0])
    before = model.reflectivity(_ANGLES)
    with pytest.raises(ValueError, match="minimum"):
        model.setParameters([-0.5, 0.01])
    assert_array_equal(model.getInitialParameters(), [0.5, 5.0])
    assert_array_equal(model.reflectivity(_ANGLES), before)


@pytest.mark.parametrize("policy", ["shared", "state_specific"])
def test_maxwell_terraces_use_local_anchors_and_frozen_weights(policy):
    """Average two dry terraces once, after applying each local contact."""
    wrapper = height_model(policy)
    profile = wrapper.dwba.profile
    _layer(profile, interface="maxwell", areal_density=3.0)
    frozen = profile.freeze()
    summary = profile.layer_summary("cap")
    rows = sorted(summary.terraces, key=lambda row: row.anchor_height)
    assert_allclose([row.anchor_height for row in rows], [118.5, 121.5])
    assert_allclose([row.weight for row in rows], [0.65, 0.35])
    assert [row.below_areal_density for row in rows] == [0.0, 0.0]
    assert summary.areal_density == pytest.approx(3.0)
    assert frozen.added_areal_density() == pytest.approx(3.0)
    # Material on the lower terrace extends below the mean top of the film.
    assert profile.added_electron_density([119.0])[1][0] > 0
    assert_allclose(
        wrapper.specular_reflectivity(_ANGLES),
        frozen.reflectivity(_ANGLES),
        rtol=1e-10,
    )


def test_joint_maxwell_fit_checks_the_proposed_lattice_before_commit():
    """A shorter c-axis raises the minimum deposit at fixed film occupancy."""
    crystal = _flat(3)
    crystal.addFitParameter(
        {"flat": {"cell": "unitcell", "lattice": "c"}}, (4.0, 8.0), name="c"
    )
    profile = crystal.dwba.profile
    layer = _layer(profile, "flat", interface="maxwell", areal_density=6.344)
    layer.addFitParameter("areal_density")
    start = crystal.getInitialParameters()
    minimum = _local(profile).minimum_areal_density
    assert profile.layer_summary("cap").feasibility_margin == pytest.approx(
        6.344 - minimum
    )
    # Feasible for the old film, infeasible for the proposed denser film.
    with pytest.raises(ValueError, match="minimum"):
        crystal.setParameters([start[0] * 0.9, minimum * 1.01])
    assert_array_equal(crystal.getInitialParameters(), start)
    # Conversely a lower-density film permits a previously infeasible dose.
    crystal.setParameters([start[0] * 1.1, minimum * 0.99])
    assert _local(profile).areal_density == pytest.approx(minimum * 0.99)


def test_maxwell_contact_tracks_live_film_density():
    """Changing film occupancy resolves the outer position again at fixed N."""
    crystal, reference = _flat(3, occupancy=0.7), _flat(3, occupancy=0.35)
    profile, expected = crystal.dwba.profile, reference.dwba.profile
    for model in (profile, expected):
        _layer(model, "flat", interface="maxwell", areal_density=6.344)
    frozen = profile.freeze()
    original = crystal.specular_reflectivity(_ANGLES)
    cell = crystal["flat"].unitcell
    cell.basis[:, 6] *= 0.5
    cell.basis_0[:] = cell.basis
    assert _local(profile).outer_position != pytest.approx(
        _local(frozen).outer_position
    )
    assert _local(profile).outer_position == pytest.approx(
        _local(expected).outer_position
    )
    assert_allclose(frozen.reflectivity(_ANGLES), original, rtol=1e-10)
    assert_allclose(
        crystal.specular_reflectivity(_ANGLES),
        reference.specular_reflectivity(_ANGLES),
        rtol=1e-10,
    )


@pytest.mark.parametrize("interface", ["erf", "maxwell"])
def test_geometry_to_amount_preserves_propagation(interface):
    """Solving for H from the same N should reproduce the slabs and DWBA."""
    edge, dose = _flat(3), _flat(3)
    a, b = edge.dwba.profile, dose.dwba.profile
    _layer(a, "flat", interface=interface, outer_position=10.65)
    _layer(b, "flat", interface=interface, areal_density=_local(a).areal_density)
    assert _local(b).outer_position == pytest.approx(10.65)
    left, right = a.state_profiles()[0], b.state_profiles()[0]
    assert_allclose(left.total.boundaries, right.total.boundaries, atol=1e-10)
    assert_allclose(left.extra_rho, right.extra_rho, atol=1e-11)
    first, second = (
        crystal.dwba.evaluate_from_glancing(0, 0, _ANGLES, _ANGLES)
        for crystal in (edge, dose)
    )
    assert_allclose(first.F_atomic, second.F_atomic, rtol=1e-9, atol=1e-11)
    assert_allclose(first.reflectivity, second.reflectivity, rtol=1e-9)


@pytest.mark.parametrize("interface", ["erf", "maxwell"])
def test_optical_layer_changes_dwba_fields_but_preserves_atomic_geometry(interface):
    """The optical contribution in DWBA uses the same edited stack as XRR."""
    crystal = _flat(3)
    dwba = crystal.dwba
    before = dwba.evaluate_from_glancing(0, 0, _ANGLES, _ANGLES)
    original = crystal.F(0, 0, np.array([0.11, 0.32]))
    _layer(dwba.profile, "flat", interface=interface, outer_position=10.65)
    after = dwba.evaluate_from_glancing(0, 0, _ANGLES, _ANGLES)
    assert (
        before.prepared._atomic_model.geometry_fingerprint
        == after.prepared._atomic_model.geometry_fingerprint
    )
    assert_allclose(crystal.F(0, 0, np.array([0.11, 0.32])), original)
    xrr = crystal.specular_reflectivity(_ANGLES)
    assert_allclose(abs(after.unperturbed_amplitude) ** 2, xrr, rtol=1e-9, atol=1e-14)
    assert np.max(abs(before.reflectivity - after.reflectivity)) > 1e-8
    assert np.max(abs(before.F_atomic - after.F_atomic)) > 1e-8


@pytest.mark.parametrize(
    "interface,key,size,ext",
    [
        ("erf", "thickness", 4.0, ".xtal"),
        ("erf", "outer_position", 4.25, ".xpr"),
        ("maxwell", "equivalent_thickness", 10.4, ".xtal"),
        ("maxwell", "areal_density", 6.344, ".xpr"),
    ],
)
def test_layer_size_and_fit_companion_round_trip(tmp_path, interface, key, size, ext):
    """An explicit equal width stays independent through refinement and IO."""
    crystal = _flat(3)
    profile = crystal.dwba.profile
    layer = _layer(
        profile,
        "flat",
        interface=interface,
        roughness=2.0,
        interface_width=2.0,
        **{key: size},
    )
    layer.addFitParameter(key, limits=(2.0, 20.0))
    layer.addRelParameter("interface_width", factors=1.0, limits=(-1.0, 1.0))
    layer.setFitParameters([size, 0.0])
    layer.setFitErrors([0.15, 0.05])
    if interface == "erf":
        assert _local(profile).equivalent_thickness == pytest.approx(4.10050908332)
    path = tmp_path / ("layer" + ext)
    crystal.toFile(path, fit_settings=True)
    loaded = SXRDCrystal.fromFile(path, fit_settings=True)
    restored = loaded.dwba.profile.modifiers["cap"]
    assert restored.interface == interface
    assert restored.size_parameter == key
    assert list(restored.parameterLookup) == [
        "offset",
        key,
        "electron_density",
        "roughness",
        "interface_width",
    ]
    assert restored.fitparnames == layer.fitparnames
    assert_allclose(restored.getStartParamAndLimits(), layer.getStartParamAndLimits())
    assert_allclose(restored.getFitErrors(), layer.getFitErrors())
    for delta in (0.0, 0.4):
        for model in (crystal, loaded):
            model.setParameters([size, delta])
        assert_allclose(restored.basis, [0.25, size, 0.61, 2.0, 2.0 + delta])
        assert_allclose(
            loaded.specular_reflectivity(_ANGLES),
            crystal.specular_reflectivity(_ANGLES),
            rtol=1e-9,
        )


def test_fit_companion_rejects_different_size_parameter_with_same_length():
    """A stored thickness fit must not be interpreted as an outer-position fit."""
    a, b = _flat(3), _flat(3)
    cap = _layer(a.dwba.profile, "flat", thickness=10.4)
    cap.addFitParameter("thickness")
    _layer(b.dwba.profile, "flat", outer_position=10.4)
    with pytest.raises(ValueError, match="different fit layout"):
        b.parametersFromDict(a.parametersToDict())


def test_xrr_optimizer_uses_current_layer_parameters_on_its_copy(tmp_path):
    """Fitted Maxwell widths, named constraints and XRR survive optimizer IO."""
    crystal = _flat(3)
    layer = _layer(
        crystal.dwba.profile, "flat", interface="maxwell", areal_density=6.344
    )
    layer.addFitParameter("interface_width", limits=(0.1, 4.0))
    rods = CTRCollection([_ctr(crystal, records=False)])
    fit = CTROptimizer(crystal, rods, calculation="xrr")
    fit.add_linear_constraint("wide", {"cap interface_width": 1.0}, lower=0.25)
    fit.prepareFit()
    assert fit.fitparnames == ["cap interface_width"]
    before = fit.flat_prediction([1.0])
    expected = fit.flat_prediction([2.0])
    assert np.max(abs(before - expected)) > 1e-10
    assert_array_equal(crystal.getInitialParameters(), [1.0])
    assert _local(fit.model.dwba.profile).areal_density == pytest.approx(6.344)
    path = tmp_path / "maxwell.xpr"
    fit.toFile(path)
    restored = CTROptimizer.fromFile(path, rods)
    assert_allclose(restored.get_inequalconstraints(), fit.get_inequalconstraints())
    assert_allclose(restored.flat_prediction(), expected, rtol=1e-9)
