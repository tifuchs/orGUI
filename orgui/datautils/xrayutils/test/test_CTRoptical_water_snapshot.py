"""Fixed smooth optical references and conditional liquid registration."""

from pathlib import Path

import numpy as np
import pytest

from ..CTRcalc import SXRDCrystal
from ..CTRdistributions import PoissonProfile
from ..CTRfilm import Film, LegacySurfaceBoundary, PoissonSurface
from ..CTRcontinuous import solve_continuous_field
from ..CTRopticalfit import OpticalProfileModel
from ..CTRoptics import solve_electric_field
from ..CTRutil import generate_surface_termination_cells
from .._CTRoptical_snapshot import freeze_model
from .test_CTRfinite_terrace_water import _wet_model
from .test_CTRwet_orientation_dwba import _wet_flat, _wet_wrapper


def _example(kind):
    root = Path(__file__).resolve().parents[4]
    return SXRDCrystal.fromFile(root / f"examples/CTR/RuO2_TiO2_water_{kind}.xtal")


@pytest.mark.parametrize("wet", [False, True])
def test_ruo2_extension_contacts_the_reference_film(wet):
    source = _example("erf")
    cell = source["RuO2"].unitcell
    bank = generate_surface_termination_cells(
        cell.supercell((1, 1, 2)), cell.layer_cycle)
    surface = PoissonSurface(bank, name="surface", profile=PoissonProfile(0),
                             boundary=LegacySurfaceBoundary())
    crystal = SXRDCrystal(source.uc_bulk, Film(cell, width_layers=17, name="RuO2"),
                          surface, stacking=np.array([1, 2]))
    crystal.setEnergy(20000)
    edge = crystal.stratified_optical_profile().boundaries[-1]
    assert edge == pytest.approx(54.0012)
    if wet:
        water = source["RuO2surface"].water
        source["RuO2surface"].attach_water(None)
        surface.attach_water(water)
    model = OpticalProfileModel.from_model(crystal)
    state = model.snapshot.groups[0].states[0]
    film = state.films["RuO2"]
    model.augment_film("RuO2", extension=6.)
    z = np.array([edge - 0.001, edge + 0.001, edge + 5.999, edge + 6.001])
    np.testing.assert_allclose(model.added_electron_density(z)[1],
                               [0., film.material_density, film.material_density, 0.])
    assert model.added_areal_density() == pytest.approx(6 * film.material_density)
    if wet:
        assert state.water.placement_heights == pytest.approx([55.6376])


@pytest.mark.parametrize("kind", ["layered", "erf", "tanh"])
def test_attached_liquid_has_separate_solid_inventory_and_column_placements(kind):
    source = _example(kind)
    snapshot = freeze_model(source)
    state = snapshot.groups[0].states[0]
    liquid = state.water
    assert liquid.attached_film == "RuO2"
    assert liquid.reference_kind == ("sharp" if kind == "layered" else kind)
    film = state.films["RuO2"]
    assert np.all(film.rho >= 0)
    assert film.rho[-1] == 0
    assert liquid.rho[-1] == pytest.approx(10 * source["RuO2surface"].water.pw)
    np.testing.assert_allclose(liquid.delta_beta[-1], state.profile.values[-1, 1:])
    # Register the water that belongs to each surviving growth front. A
    # stopped terrace with no RuO2 may still carry water but cannot grow it.
    index = [liquid.placement_index(h) for h in film.growth_heights]
    # The native water origins sit half a RuO2 optical plane above the solid.
    np.testing.assert_array_equal(index, film.terrace_indices)
    np.testing.assert_allclose(liquid.placement_heights[index] - film.growth_heights,
                               3.2728 / 2)
    for height in film.growth_heights:
        edges, optical, density = liquid.column(height)
        assert np.all(np.diff(edges) > 0)
        np.testing.assert_array_equal(optical[-1], liquid.bulk_delta_beta)
        assert density[-1] == liquid.bulk_rho
        assert density[0] == 0
    assert not liquid.delta_beta.flags.writeable and not liquid.rho.flags.writeable


@pytest.mark.parametrize(
    "kind,channels", [("layered", "sp"), ("tanh", "s"), ("erf", "sp")]
)
def test_shipped_water_against_native_reference(kind, channels):
    crystal = _example(kind)
    analytic = crystal.dwba._atomic_model_snapshot()[2].continuous
    state = freeze_model(crystal).groups[0].states[0]
    angles = np.deg2rad([0.04, 0.12, 0.24])
    for channel in channels:
        expected = abs(analytic.solve(angles, channel).r_S) ** 2
        calculated = (
            abs(
                solve_electric_field(
                    state.profile.values,
                    crystal.uc_bulk._E,
                    angles,
                    channel,
                    boundaries=state.profile.boundaries,
                ).r_S
            )
            ** 2
        )
        if kind == "layered":
            np.testing.assert_array_equal(calculated, expected)
        else:
            # A fixed finite grid approximates the continuous interface.
            np.testing.assert_allclose(calculated, expected, rtol=2e-5, atol=2e-8)


def test_frozen_water_step_is_independent_of_fit_and_fingerprint():
    crystal = _wet_flat(0, 2, "step_erf")
    a = freeze_model(crystal, water_slice_width=0.25)
    b = freeze_model(crystal, water_slice_width=0.08)
    assert a.source_fingerprint == b.source_fingerprint
    assert len(a.groups[0].common.z) < len(b.groups[0].common.z)
    modeled = OpticalProfileModel.from_model(crystal)
    alpha = np.array([0.002, 0.005])
    original = modeled.reflectivity(alpha)
    crystal["water"].pw *= 0.8
    assert a.source_fingerprint != freeze_model(crystal).source_fingerprint
    np.testing.assert_array_equal(modeled.reflectivity(alpha), original)


@pytest.mark.parametrize("width", [0.0, -1.0, np.nan, np.inf])
def test_invalid_water_mesh_is_rejected(width):
    with pytest.raises(ValueError, match="water_slice_width"):
        freeze_model(_wet_flat(0, 2, "step_tanh"), water_slice_width=width)


def test_coincident_tanh_water_only_smooths_liquid_against_maxwell_equations():
    crystal = _wet_flat(0, 2, "step_tanh")
    water = crystal["water"]
    edge = crystal.dwba._atomic_model_snapshot()[2].boundaries[-1]
    water.adsorption = False
    water.basis[0] = (edge - water.pos_absolute) / (water.volume / water.uc_area)
    water.basis[2] = 0.7
    water.basis_0 = water.basis.copy()
    profile = crystal.dwba._atomic_model_snapshot()[2]
    native = profile.continuous
    assert native.centers[0] == pytest.approx(edge)
    state = freeze_model(crystal, water_slice_width=0.03).groups[0].states[0]
    angles = np.array([0.002, 0.005, 0.011, 0.02])
    for pol in ("s", "p"):
        # Integrate the original continuous water plus sharp solid permittivity.
        # The native tanh closed form instead smooths their combined jump here.
        expected = solve_continuous_field(
            native.epsilon,
            native.bounds(),
            1 - complex(*profile.values[0, 1:]),
            1 - complex(*profile.values[-1, 1:]),
            native.energy,
            angles,
            pol,
            z_reference=state.profile.boundaries[-1],
            interfaces=native.boundaries,
        )
        fitted = solve_electric_field(
            state.profile.values,
            native.energy,
            angles,
            pol,
            boundaries=state.profile.boundaries,
        )
        np.testing.assert_allclose(
            abs(fitted.r_S) ** 2, abs(expected.r_S) ** 2, atol=2e-8, rtol=2e-6
        )
        if pol == "s":
            original = abs(native.solve(angles, pol).r_S) ** 2
            assert np.max(abs(original - abs(expected.r_S) ** 2)) > 1e-5


def test_attached_water_is_registered_for_each_translated_height_and_orientation():
    model = _wet_wrapper(0.37, "step_tanh")
    model.optical_reference = "state_specific"
    crystal = model.coherent_model
    shifts = [np.column_stack((np.eye(3), [0.0, 0.0, dz])) for dz in (0.0, 0.5)]
    crystal.set_component_inc_domains(
        ["film", "surface"], shifts, [0.3, 0.7], names=["unchanged", "lifted"]
    )
    snapshot = freeze_model(model)
    assert sorted(g.probability for g in snapshot.groups) == pytest.approx([0.3, 0.7])
    for group in snapshot.groups:
        assert sum(s.probability for s in group.states) == pytest.approx(1)
        for state in group.states:
            film, water = state.films["film"], state.water
            assert water.attached_film == "film"
            assert water.rho[-1] == pytest.approx(water.bulk_rho)
            if state.state_id == -6:
                assert len(film.growth_weights) == 0
            else:
                assert film.growth_weights == pytest.approx([1])
                edges, _, _ = water.column(film.growth_heights[0])
                origin = water.placement_heights[0]
                assert origin - film.growth_heights[0] == pytest.approx(1.5)
                assert edges - water.local_edges == pytest.approx(origin)


@pytest.mark.parametrize("kind", ["step_sharp", "step_tanh", "step_erf"])
def test_partial_water_coverage_is_separate_from_conditional_column(kind):
    crystal = _wet_flat(0, 2, kind)
    crystal.weights[-1] = 0.43
    state = freeze_model(crystal).groups[0].states[0]
    water = state.water
    assert water.attached_film is None
    assert water.rho[-1] == pytest.approx(0.43 * water.bulk_rho)
    np.testing.assert_allclose(water.delta_beta[-1], 0.43 * water.bulk_delta_beta)
    _, local, rho = water.column(water.placement_heights[0])
    assert rho[-1] == water.bulk_rho
    np.testing.assert_array_equal(local[-1], water.bulk_delta_beta)


def test_separate_liquid_domain_translation_preserves_water_terrace_identity():
    crystal = _example("tanh")
    base = freeze_model(crystal).groups[0].states[0]
    local_shift = np.array([0.0, 0.0, 0.2])
    motif = np.column_stack((np.eye(3), local_shift))
    water = crystal["RuO2surface"].water
    water.set_inc_domains([motif], [1.0], names=["lifted"])
    moved = freeze_model(crystal).groups[0].states[0]
    dz = (
        crystal.dwba._live_position_transform(water, np.eye(3))
        @ water.R_mat
        @ local_shift
    )[2]
    for top in moved.films["RuO2"].growth_heights:
        old, new = base.water.placement_index(top), moved.water.placement_index(top)
        assert old == new
        assert moved.water.placement_heights[new] == pytest.approx(
            base.water.placement_heights[old] + dz)
        edges, _, _ = moved.water.column(top)
        assert edges - base.water.column(top)[0] == pytest.approx(dz)


def test_bare_finite_wet_crystal_retains_native_averaged_reference():
    crystal = _wet_model().coherent_model
    group = freeze_model(crystal).groups[0]
    assert group.optical_reference == "shared"
    assert all(s.water.attached_film == "film" for s in group.states)
    angles = np.array([0.002, 0.005])
    native = crystal.dwba._atomic_model_snapshot()[2].continuous
    for pol in ("s", "p"):
        result = OpticalProfileModel.from_model(crystal).reflectivity(angles, pol)
        np.testing.assert_allclose(
            result, abs(native.solve(angles, pol).r_S) ** 2, rtol=2e-12
        )


def test_erf_zero_intrinsic_width_retains_a_finite_true_density_step():
    crystal = _wet_flat(0, 2, "step_erf")
    water = crystal["water"]
    water.adsorption = False
    water.basis[2] = 0
    water.basis_0 = water.basis.copy()
    with np.errstate(divide="raise", invalid="raise"):
        frozen = freeze_model(crystal).groups[0].states[0].water
    _, _, rho = frozen.column(frozen.placement_heights[0])
    assert np.all(np.isfinite(rho))
    assert rho[0] == 0 and rho[-1] == frozen.bulk_rho
