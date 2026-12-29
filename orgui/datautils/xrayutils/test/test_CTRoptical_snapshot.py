"""Independent composition, coverage, placement and wet-optics checks."""

from dataclasses import replace

import numpy as np
import pytest
from numpy.testing import assert_allclose

from ..CTRdistributions import RecenteredSkellamProfile
from ..CTRoptics import solve_electric_field
from ..CTRutil import atomic_number
from .._CTRincoherent_dwba import _regrid_model
from .._CTRoptical_snapshot import _with_frozen_water, freeze_model
from ._surface_boundary_helpers import _bounded_model
from .test_CTRdissolution import _crystal, _flat
from .test_CTRwet_orientation_dwba import _wet_flat


@pytest.mark.parametrize("kind", ["poisson", "skellam"])
def test_direct_dry_terraces_match_individual_crystals(kind, monkeypatch):
    """Keep ordered planes and signed film inventories across structural edits."""
    from .. import ctr_fitting
    from .._CTRfit_cache import _dwba_work
    from .._CTRoptical_snapshot import _TerraceCache
    from .._CTRsurface_states import _SurfaceStatePlan
    from ._finite_optical_models import _domain_stack
    from .test_CTRsubstrate_preservation import _source

    if kind == "poisson":
        crystal = _domain_stack(.04)
    else:
        crystal = _source()
        crystal["surface"].basis[:] = [1., .015, .03, -.25]
        crystal.set_component_inc_domains(
            ["interface", "film", "surface"],
            [np.eye(3, 4), np.column_stack((np.eye(3), [0., 0., .02]))],
            [.7, .3], names=["a", "b"],
        )

    def _no_crystal(*args, **kwargs):
        pytest.fail("A flat terrace constructed a scattering crystal")

    previous = _TerraceCache()
    with ctr_fitting(2):
        for edit in ("initial", "substrate", "support", "energy"):
            if edit == "substrate":
                crystal.uc_bulk.basis[0, 6] *= .8
            elif edit == "support":
                crystal["surface"].basis[0 if kind == "poisson" else 2] += .5
            elif edit == "energy":
                crystal.setEnergy(11000.)
            current = _TerraceCache()
            work = _dwba_work.get()
            hits = work.hits
            with monkeypatch.context() as patch:
                patch.setattr(_SurfaceStatePlan, "state", _no_crystal)
                actual = freeze_model(crystal, terraces=(current, previous))
            if edit == "substrate":
                assert work.hits > hits
                assert not current.flats.keys() & previous.flats.keys()
            if edit == "support":
                assert current.flats.keys() & previous.flats.keys()
                assert current.flats.keys() - previous.flats.keys()
            previous = current
            expected = freeze_model(crystal)
            assert actual.source_fingerprint == expected.source_fingerprint
            for a, b in zip(actual.groups, expected.groups, strict=True):
                np.testing.assert_array_equal(a.common.values, b.common.values)
                for s, t in zip(a.states, b.states, strict=True):
                    np.testing.assert_array_equal(s.profile.values, t.profile.values)
                    np.testing.assert_array_equal(
                        s.profile.boundaries, t.profile.boundaries
                    )
                    for name, film in s.films.items():
                        other = t.films[name]
                        np.testing.assert_array_equal(film.rho, other.rho)
                        np.testing.assert_array_equal(film.delta_beta, other.delta_beta)


def test_freeze_bulk_and_asymmetric_film_on_physical_boundaries():
    for width in (0, 3):
        crystal = _flat(width)
        snap = freeze_model(crystal)
        (state,) = snap.groups[0].states
        for pol in ("s", "p"):
            angles = [0.0009, 0.002, 0.007, 0.022]
            r = solve_electric_field(
                state.profile.values,
                snap.energy_eV,
                angles,
                pol,
                boundaries=state.profile.boundaries,
                periodic_layers=state.profile.periodic_layers,
            ).r_S
            assert_allclose(
                abs(r) ** 2,
                crystal.specular_reflectivity(angles, pol),
                rtol=2e-12,
                atol=1e-16,
            )
        assert not state.profile.values.flags.writeable
        assert not state.profile.boundaries.flags.writeable
        if width:
            film = state.films["flat"]
            cell = crystal["flat"].unitcell
            expected = (
                np.array([atomic_number(n) for n in cell.names]) * cell.basis[:, 6]
            )
            assert film.material_density == pytest.approx(sum(expected) / cell.volume)
            thickness = np.diff(state.profile.boundaries)
            # A three-layer film contains the first structural layer twice.
            count = sum(expected) + sum(expected[cell.basis[:, 7] == cell.layers[0]])
            assert film.rho[1:-1] @ thickness == pytest.approx(count / cell.uc_area)
            assert_allclose([film.bottom, film.top], [0, 7.5])
            assert_allclose(film.growth_weights, [1.0])
            digest = snap.source_fingerprint
            crystal["flat"].unitcell.basis[:, 1] += 0.12
            crystal["flat"].createLayers()
            new = freeze_model(crystal)
            assert_allclose(new.groups[0].common.delta, snap.groups[0].common.delta)
            assert new.source_fingerprint != digest


def test_joint_placement_and_selection_keep_physical_height_and_mass():
    crystal = _flat(3)
    pose = np.column_stack((np.eye(3), [0.0, 0.0, 0.15]))
    identity = np.column_stack((np.eye(3), np.zeros(3)))
    crystal.set_component_inc_domains(
        ["flat"], [identity, pose], [0.3, 0.7], names=["a", "b"]
    )
    a, b = freeze_model(crystal).groups
    assert (a.domain_id, b.domain_id) == (("a",), ("b",))
    assert_allclose([a.probability, b.probability], [0.3, 0.7])
    films = [g.states[0].films["flat"] for g in (a, b)]
    assert films[1].top - films[0].top == pytest.approx(0.15 * crystal.uc_bulk.a[2])
    (conditional,) = freeze_model(crystal, domain_id="b").groups
    assert conditional.probability == 1 and conditional.domain_id == ("b",)
    assert_allclose(conditional.common.boundaries, b.common.boundaries)


@pytest.mark.parametrize("policy", ["shared", "state_specific"])
def test_freeze_height_distribution_preserves_film_exhaustion(policy):
    model = _bounded_model(
        _crystal(1),
        films=["film"],
        surface="surface",
        profile=RecenteredSkellamProfile(offset=-0.65),
        incoherent_fraction=0.37,
        optical_reference=policy,
    )
    (group,) = freeze_model(model).groups
    assert group.optical_reference == policy
    assert group.incoherent_fraction == 0.37
    empty, occupied = group.states
    assert_allclose([empty.probability, occupied.probability], [0.65, 0.35])
    assert np.all(empty.films["film"].rho == 0.0)
    assert empty.films["film"].growth_weights.size == 0
    assert_allclose(occupied.films["film"].growth_heights, [1.5])
    assert_allclose(occupied.films["film"].growth_weights, [1.0])


def test_frozen_sharp_water_preserves_onsets_and_edited_native_fields():
    crystal = _wet_flat(0, 2)
    (group,) = freeze_model(crystal).groups
    _, atomic, base = crystal.dwba._atomic_model_snapshot()
    grid = group.common
    atomic = _regrid_model(atomic, base, grid.z)
    before = _with_frozen_water(base, grid, atomic)
    values = grid.values.copy()
    values[1:-1, 1] += 2.3e-7
    after = _with_frozen_water(base, replace(grid, values=values), atomic)
    assert before.continuous.fingerprint != after.continuous.fingerprint
    assert_allclose(after.continuous.centers, base.continuous.centers)
    assert_allclose(after.continuous.shares, base.continuous.shares)
    angles = [0.004, 0.011, 0.025]
    for pol in ("p", "s"):
        assert_allclose(
            before.continuous.solve(angles, pol).r_S,
            base.continuous.solve(angles, pol).r_S,
        )
        expected = solve_electric_field(
            values, 10000.0, angles, pol, boundaries=grid.boundaries,
            periodic_layers=grid.periodic_layers
        )
        assert_allclose(after.continuous.solve(angles, pol).r_S, expected.r_S)
        assert not np.allclose(before.continuous.solve(angles, pol).r_S, expected.r_S)
    smooth = freeze_model(_wet_flat(0, 2, "step_tanh"))
    assert smooth.groups[0].states[0].water.reference_kind == "tanh"


@pytest.mark.parametrize("gain", [0.0, 0.30])
def test_full_edited_wet_dwba_matches_independently_densified_film(gain):
    """An optically present unordered film has zero direct atomic contrast."""
    source = _wet_flat(0, 2)
    oracle = _wet_flat(0, 2)
    for crystal in (source, oracle):
        crystal["film"].unitcell.crystallinity = 0.0
        crystal["film"].createLayers()
    oracle.weights[oracle.getUcIndex("film")] *= 1 + gain
    source.dwba.profile.augment_film("film", density_gain=gain)
    angles = np.array([0.002, 0.005, 0.011, 0.02])
    for pol in ("s", "p"):
        native = oracle.dwba.evaluate_from_glancing(
            0, 0, angles, angles, polarization_i=pol, polarization_f=pol
        )
        assert_allclose(
            source.dwba.evaluate_from_glancing(
                0, 0, angles, angles, polarization_i=pol, polarization_f=pol
            ).reflectivity,
            native.reflectivity,
            rtol=2e-11,
            atol=1e-15,
        )
