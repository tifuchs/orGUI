"""Attachment, fitting and propagation of layered optical additions in Å."""

from dataclasses import replace

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal
from scipy.special import ndtr

from ..CTRcalc import SXRDCrystal
from ..CTRopticalfit import OpticalProfileModel
from ._finite_optical_models import height_model
from .test_CTRdissolution import _flat
from .test_CTRoptical_fit import _snapshot
from .test_CTRoptical_attachment import _water
from .test_CTRoptical_water_displacement import _wet


_ANGLES = np.array([0.003, 0.015, 0.042])  # glancing angles in radians


def _cap(profile, film="film", **changes):
    options = dict(
        anchor=(film, "top"),
        thickness=30.0,
        material=film,
        electron_density=0.6,
        interface_width=0.0,
        roughness=1.0,
    )
    return profile.add_layer("cap", **(options | changes))


def _oxide(profile, film="film", **changes):
    options = dict(
        anchor=("cap", "top"),
        thickness=20.0,
        material=film,
        electron_density=0.3,
    )
    return profile.add_layer("oxide", **(options | changes))


def _row(profile, name):
    (terrace,) = profile.layer_summary(name).terraces
    return terrace


@pytest.mark.parametrize("wet", [False, True])
def test_isolated_tanh_interfaces_use_analytic_s_only(wet):
    """Compare the s solution with a fine grid and both DWBA references."""
    crystal = _flat(4)
    profile = crystal.dwba.profile
    profile.slab_size = 0.04
    _cap(profile, "flat")
    _oxide(profile, "flat", thickness=30.0, roughness=1.0)
    if wet:
        profile.attach_water(_water(), anchor=("oxide", "top"))
    grid = profile.stratified_optical_profile()
    widths = grid.analytic_s.continuous.widths
    assert_allclose(grid.boundaries[widths != 0], [40.5, 70.5] if wet else [40.5])
    assert_allclose(widths[widths != 0], 1.0)
    sampled = replace(grid, analytic_s=None)
    for pol in ("s", "p"):
        expected = abs(sampled.reflection_amplitude(10000.0, _ANGLES, pol)) ** 2
        xrr = crystal.specular_reflectivity(_ANGLES, polarization=pol)
        assert_allclose(xrr, expected, rtol=1e-4 if pol == "s" else 1e-10)
        result = crystal.dwba.evaluate_from_glancing(
            0, 0, _ANGLES, _ANGLES, polarization_i=pol, polarization_f=pol
        )
        assert_allclose(abs(result.unperturbed_amplitude) ** 2, xrr, rtol=1e-9)


@pytest.mark.parametrize("law, height", [("erf", 30.0), ("tanh", 1.0)])
def test_numerical_stack_for_erf_or_overlapping_interfaces(law, height):
    """Do not propagate overlapping transitions as isolated tanh steps."""
    profile = _flat(4).dwba.profile
    _cap(profile, "flat")
    _oxide(profile, "flat", thickness=height, roughness=1.0, interface=law)
    assert profile.stratified_optical_profile().analytic_s is None


@pytest.mark.parametrize("options", [{}, {"interface": "erf"}])
def test_shared_contact_uses_parent_width_once_for_both_optical_constants(options):
    """Average a single complementary transition on the rendered depth grid."""
    model = OpticalProfileModel(_snapshot(1.0), slice_width=0.11)
    parent = _cap(model, offset=0.25)
    child = _oxide(model, material=(1.0e-5, 5.0e-7), roughness=0.4, **options)
    assert child.share_interface
    assert child.interface == options.get("interface", "tanh")
    for field in ("interface_width", "offset"):
        assert field not in child.parameterLookup
        with pytest.raises(ValueError):
            child.addFitParameter(field)
    parent.addFitParameter("roughness")
    assert model.fitparnames == ["cap roughness"]
    for sigma in (1.0, 0.5):
        model.setParameters([sigma])
        (state,) = model.state_profiles()
        # The two distant edges contribute negligibly near this buried contact.
        edges = state.total.boundaries - (7.0 + 0.25 + 30.0)
        sel = (edges[:-1] > -3) & (edges[1:] < 3)
        assert np.count_nonzero(sel) > 10
        x, weights = np.polynomial.legendre.leggauss(16)
        lo, hi = edges[:-1][sel, None], edges[1:][sel, None]
        u = (lo + hi + (hi - lo) * x) / (2 * sigma)
        if child.interface == "erf":
            p = ndtr(u)
        else:
            p = 0.5 * (1 + np.tanh(np.pi * u / np.sqrt(12)))
        p = p @ weights / 2
        lower, upper = 0.6 * (1 - p), 0.3 * p
        assert_allclose(state.extra_rho[1:-1][sel], lower + upper, atol=1e-10)
        expected = lower[:, None] * [2.0e-5, 2.0e-7] + upper[:, None] * child.material
        assert_allclose(state.extra_optics[1:-1][sel], expected, atol=1e-15)


@pytest.mark.parametrize("attached", [False, True])
@pytest.mark.parametrize("coverage", [0.4, 1.0])
def test_shared_contact_displaces_one_whole_water_column(attached, coverage):
    """Two half occupations at a shared interface leave no buried quarter-water."""
    model = _wet(attached=attached, coverage=coverage, offset=0.0)
    _cap(model, electron_density=1.0)
    _oxide(model, electron_density=1.0)
    (state,) = model.state_profiles()
    j = np.searchsorted(state.total.boundaries, [8.0, 36.5, 37.0, 37.5, 56.0, 58.0])
    occupied = coverage * np.array([1, 1, 1, 1, 1, 0])
    assert_allclose(state.extra_rho[j], occupied, atol=1e-10)
    assert_allclose(state.water_delta_rho[j], -0.33 * occupied, atol=1e-10)
    assert_allclose(model.added_areal_density(), coverage * 50.0)
    loss = state.water_delta_rho[1:-1] @ np.diff(state.total.boundaries)
    assert_allclose(loss, -0.33 * coverage * 50.0)


def test_overlapping_shared_contacts_fill_the_stack_once():
    """Crossing a broad and a narrow transition must leave no buried water."""
    model = _wet(offset=0.0)
    _cap(model, electron_density=1.0, roughness=0.3)
    _oxide(model, electron_density=1.0, thickness=0.2, roughness=2.0)
    model.add_layer(
        "top",
        anchor=("oxide", "top"),
        material="film",
        thickness=20.0,
        electron_density=1.0,
        interface="erf",
    )
    (state,) = model.state_profiles()
    j = np.searchsorted(state.total.boundaries, np.linspace(27.0, 47.0, 201))
    assert_allclose(state.extra_rho[j], 1.0, atol=1e-10)
    assert_allclose(state.water_delta_rho[j], -0.33, atol=1e-10)
    assert_allclose(model.added_areal_density(), 50.2, atol=1e-9)


@pytest.mark.parametrize("attach", [False, True])
def test_independent_contacts_keep_separate_liquid_masks(attach):
    """Equal positions and widths alone cannot turn independent edges into a pair."""
    model = _wet(offset=0.0)
    model.slice_width = 0.005
    _cap(model, electron_density=1.0)
    options = (
        dict(share_interface=False)
        if attach
        else dict(anchor=("film", "top"), offset=30.0)
    )
    _oxide(model, electron_density=1.0, interface="erf", interface_width=1.0, **options)
    (state,) = model.state_profiles()
    j = np.searchsorted(state.total.boundaries, 37.0)
    assert_allclose(state.extra_rho[j], 1.0)
    assert_allclose(1 + state.water_delta_rho[j] / 0.33, 0.25, atol=2e-6)


def test_independent_child_matches_two_separately_placed_layers():
    """Keep the original outer envelope and follow its new position on refitting."""
    model = OpticalProfileModel(_snapshot())
    parent = _cap(model, roughness=1.5)
    options = dict(interface="erf", interface_width=0.5, roughness=0.75)
    _oxide(model, share_interface=False, offset=0.25, **options)
    parent.addFitParameter("thickness")
    for thickness in (30.0, 24.0):
        model.setParameters([thickness])
        reference = OpticalProfileModel(_snapshot())
        _cap(reference, thickness=thickness, roughness=1.5)
        _oxide(reference, anchor=("film", "top"), offset=thickness + 0.25, **options)
        assert_allclose(
            model.reflectivity(_ANGLES), reference.reflectivity(_ANGLES), rtol=1e-8
        )
        assert _row(model, "oxide").anchor_height == pytest.approx(7.0 + thickness)


@pytest.mark.parametrize("shared", [False, True])
def test_child_tracks_maxwell_inventory_fit_and_retains_own_amount(shared):
    """Each trial changes the absolute child anchor when the parent edge moves."""
    model = OpticalProfileModel(_snapshot(0.6))
    parent = _cap(
        model,
        thickness=None,
        areal_density=6.344,
        interface="maxwell",
        offset=0.25,
        interface_width=1.0,
        roughness=2.05,
    )
    options = (
        {} if shared else dict(share_interface=False, offset=0.5, interface_width=0.3)
    )
    _oxide(model, thickness=None, equivalent_thickness=8.0, **options)
    parent.addFitParameter("interface_width")
    anchors = []
    for width in (1.0, 0.6):
        model.setParameters([width])
        lower, upper = (_row(model, name) for name in ("cap", "oxide"))
        assert upper.anchor_height == pytest.approx(7.0 + lower.outer_position)
        anchors.append(upper.anchor_height)
        assert upper.areal_density == pytest.approx(8.0 * 0.3)
        assert upper.weight == pytest.approx(0.6)
        assert model.added_areal_density() == pytest.approx(0.6 * (6.344 + 2.4))
        if not shared:
            assert upper.outer_position == pytest.approx(8.5)
    assert abs(anchors[1] - anchors[0]) > 0.1


@pytest.mark.parametrize("shared", [False, True])
def test_parent_cannot_disappear_during_a_joint_fit(shared):
    """Keep both parameter blocks intact when the parent loses its anchor edge."""
    model = OpticalProfileModel(_snapshot())
    parent = _cap(model, thickness=None, areal_density=12.0)
    child = _oxide(model, share_interface=shared)
    parent.addFitParameter("areal_density")
    child.addFitParameter("thickness")
    model.setParameters([9.0, 12.0])
    before = model.reflectivity(_ANGLES)
    with pytest.raises(ValueError):
        model.setParameters([0.0, 16.0])
    assert_array_equal(model.getInitialParameters(), [9.0, 12.0])
    assert_array_equal(model.reflectivity(_ANGLES), before)


@pytest.mark.parametrize("policy", ["shared", "state_specific"])
def test_three_layers_follow_each_terrace_once(policy):
    """A grandchild inherits the terrace weight and both local layer heights."""
    wrapper = height_model(policy)
    profile = wrapper.dwba.profile
    _cap(profile, offset=0.25)
    _oxide(profile, roughness=0.8)
    profile.add_layer(
        "outer",
        anchor=("oxide", "top"),
        interface="erf",
        outer_position=6.0,
        material="film",
        electron_density=0.25,
    )
    rows = sorted(
        profile.layer_summary("outer").terraces, key=lambda r: r.anchor_height
    )
    assert_allclose([r.weight for r in rows], [0.65, 0.35])
    assert_allclose([r.anchor_height for r in rows], [168.75, 171.75])
    assert_allclose([r.outer_position for r in rows], [6.0, 6.0])
    frozen = profile.freeze()
    expected = sum(profile.layer_summary(k).areal_density for k in profile.modifiers)
    assert_allclose(frozen.added_areal_density(), expected, rtol=1e-7)
    assert_allclose(
        wrapper.specular_reflectivity(_ANGLES), frozen.reflectivity(_ANGLES)
    )


@pytest.mark.parametrize(
    "options",
    [
        {"offset": 1.0},
        {"interface_width": 0.0},
        {"anchor": ("cap", "bottom")},
        {"anchor": ("missing", "top")},
        {"anchor": ("oxide", "top")},
        {"interface": "maxwell"},
    ],
)
def test_invalid_attachment_preserves_existing_cap(options):
    """Invalid contacts must never leave a partially registered stack."""
    model = OpticalProfileModel(_snapshot())
    _cap(model)
    before = model.reflectivity(_ANGLES)
    with pytest.raises(ValueError):
        _oxide(model, **options)
    assert list(model.modifiers) == ["cap"]
    assert_array_equal(model.reflectivity(_ANGLES), before)


def test_duplicate_shared_child_is_rejected_without_changing_parent():
    """There is only one complement of a falling probability."""
    model = OpticalProfileModel(_snapshot())
    _cap(model)
    _oxide(model)
    before = model.reflectivity(_ANGLES)
    with pytest.raises(ValueError, match="shared"):
        model.add_layer(
            "duplicate",
            anchor=("cap", "top"),
            material="film",
            thickness=5.0,
            electron_density=0.2,
        )
    assert list(model.modifiers) == ["cap", "oxide"]
    assert_array_equal(model.reflectivity(_ANGLES), before)


@pytest.mark.parametrize("shared, extension", [(True, ".xtal"), (False, ".xpr")])
def test_live_fit_and_dwba_survive_stack_round_trip(tmp_path, shared, extension):
    """Keep the contact type, absolute fit layout and XRR/DWBA reference aligned."""
    crystal = _flat(3)
    original = crystal.dwba.evaluate_from_glancing(0, 0, _ANGLES, _ANGLES)
    profile = crystal.dwba.profile
    lower = _cap(profile, "flat")
    options = (
        {}
        if shared
        else dict(
            interface="erf",
            share_interface=False,
            offset=-0.5,
            interface_width=1.0,
        )
    )
    upper = _oxide(profile, "flat", **options)
    lower.addFitParameter("thickness")
    lower.addFitParameter("roughness")
    upper.addFitParameter("roughness" if shared else "interface_width")
    crystal.setParameters([30.0, 1.0, 1.0])
    frozen = OpticalProfileModel.from_model(crystal)
    path = tmp_path / ("stack" + extension)
    crystal.toFile(path, fit_settings=True)
    loaded = SXRDCrystal.fromFile(path, fit_settings=True)
    restored = loaded.dwba.profile.modifiers["oxide"]
    assert restored.share_interface == shared
    assert restored.anchor == ("cap", "top")
    assert restored.interface == upper.interface
    assert list(loaded.fitparnames) == list(crystal.fitparnames)
    for trial in ([30.0, 1.0, 1.0], [24.0, 1.2, 0.8]):
        crystal.setParameters(trial)
        loaded.setParameters(trial)
        xrr = loaded.specular_reflectivity(_ANGLES)
        assert_allclose(xrr, crystal.specular_reflectivity(_ANGLES), rtol=1e-9)
        result = loaded.dwba.evaluate_from_glancing(0, 0, _ANGLES, _ANGLES)
        assert_allclose(abs(result.unperturbed_amplitude) ** 2, xrr, rtol=1e-9)
        assert_allclose(
            _row(loaded.dwba.profile, "oxide").anchor_height,
            _row(profile, "cap").anchor_height + trial[0],
        )
    assert np.max(abs(result.F_atomic - original.F_atomic)) > 1e-8
    assert_allclose(_row(frozen, "cap").outer_position, 30.0)
    assert np.max(abs(frozen.reflectivity(_ANGLES) - xrr)) > 1e-8
