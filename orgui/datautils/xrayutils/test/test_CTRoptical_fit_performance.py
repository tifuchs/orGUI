"""Deterministic work budgets for the public frozen-profile fit path."""

from collections import Counter
from functools import wraps

import numpy as np
import pytest

from .. import CTRcalc, CTRdwba, CTRopt, CTRopticalfit, CTRoptics, CTRplotutil
from .. import _CTRsurface_states
from ..CTRincoherent import SurfaceHeightDomains
from ._finite_optical_models import height_model, finite_ruo2
from .test_CTRopt_dwba import _crystal, _ctr


def _orientation_domains(count):
    bulk = _crystal().uc_bulk
    film = CTRcalc.Film(bulk, width_layers=8, name="film")
    crystal = CTRcalc.SXRDCrystal(bulk, film)
    crystal.setEnergy(10000.0)
    if count > 1:
        angles = np.arange(count) * 2.0 * np.pi / count
        poses = [
            np.array(
                [
                    [np.cos(a), -np.sin(a), 0, 0],
                    [np.sin(a), np.cos(a), 0, 0],
                    [0, 0, 1, 0],
                ]
            )
            for a in angles
        ]
        weights = np.arange(1.0, count + 1)
        crystal.set_component_inc_domains(
            "film",
            poses,
            weights / weights.sum(),
            names=[f"azimuth_{i}" for i in range(count)],
        )
    return crystal


def _observe_work(monkeypatch):
    """Watch execution entry points, including the native batched slab kernel."""
    work = Counter()

    def reject_crystal_copy(self, memo):
        pytest.fail("A frozen-profile trial copied an atomistic crystal")

    monkeypatch.setattr(
        CTRcalc.SXRDCrystal, "__deepcopy__", reject_crystal_copy, raising=False
    )

    def instrument(owner, name, label):
        original = getattr(owner, name)

        @wraps(original)
        def wrapper(*args, **kwargs):
            work[label] += 1
            return original(*args, **kwargs)

        monkeypatch.setattr(owner, name, wrapper)

    for owner, name, label in (
        (CTRopticalfit, "_render_state", "render"),
        (CTRoptics._CTRcalc_cpp, "solve_layered_reflection", "solve"),
        (CTRoptics._CTRcalc_cpp, "solve_layered_electric_field", "internal fields"),
        (CTRcalc.SXRDCrystal, "_materialize_inc", "materialize domain"),
        (CTRcalc.SXRDCrystal, "stratified_optical_profile", "build crystal slabs"),
        (CTRcalc.SXRDCrystal, "optical_profile", "build crystal profile"),
        (CTRcalc.SXRDCrystal, "_surface_state_plan", "build terraces"),
        (_CTRsurface_states, "_inventory", "build finite inventory"),
        (SurfaceHeightDomains, "_materialize_height", "materialize height"),
        (CTRdwba.DWBAState, "_atomic_model_snapshot", "atomic snapshot"),
        (CTRdwba.DWBAState, "_pack_atomic_records", "pack atoms"),
        (CTRdwba.DWBAState, "_evaluate_raw", "evaluate DWBA"),
    ):
        instrument(owner, name, label)
    return work


def test_fixed_grids_use_one_immutable_buffer_and_skip_single_stack_keys(monkeypatch):
    """Optical-only proposals reuse grid bytes but still render changed material."""
    crystal = _orientation_domains(1)
    gain = crystal.dwba.profile.augment_film("film", density_gain=0.05)
    gain.addFitParameter("density_gain", limits=(0.0, 0.3))
    rods = CTRplotutil.CTRCollection([
        _ctr(crystal, records=False, outgoing="s"),
        _ctr(crystal, records=False, outgoing="p", s_fraction=0.0),
    ])
    fit = CTRopt.CTROptimizer(crystal, rods, calculation="xrr")
    fit.prepareFit()
    alpha, other = fit._optical_grids
    assert alpha is other
    assert not alpha.flags.writeable
    assert CTRopticalfit._angle_key(alpha)[1] is alpha.base

    def _reject_identity(profile):
        pytest.fail("Single-stack proposals should not serialize the profile")

    with monkeypatch.context() as guard:
        guard.setattr(CTRopticalfit, "_identity", _reject_identity)
        first = fit.flat_prediction([0.1])
        second = fit.flat_prediction([0.2])
        assert np.any(first != second)
        np.testing.assert_array_equal(fit.flat_prediction([0.1]), first)
        assert fit._optical_grids[0] is alpha
    # Re-preparing after a measured-grid edit replaces only the changed values.
    fit.CTRs[1].l[0] *= 0.9
    fit.prepareFit()
    updated = fit.flat_prediction([0.1])
    np.testing.assert_array_equal(updated[:3], first[:3])
    assert updated[3] != first[3]
    np.testing.assert_array_equal(updated[4:], first[4:])


def test_angle_cache_respects_mutable_owners_and_sliced_immutable_buffers():
    """Read-only views may still change through their owner."""
    model = _orientation_domains(1).dwba.profile.freeze()
    source = np.linspace(0.002, 0.04, 12)
    view = source.view()
    view.flags.writeable = False
    original = model.reflectivity(view)
    source[0] += 0.0002
    revised = model.reflectivity(view)
    assert revised[0] != original[0]
    frozen = np.frombuffer(source.tobytes(), dtype=float)
    for subgrid in (frozen[::-1], frozen[::2], frozen[3:]):
        assert CTRopticalfit._angle_key(subgrid) == (subgrid.shape, subgrid.tobytes())
    np.testing.assert_array_equal(model.reflectivity(frozen[::-1]), revised[::-1])


@pytest.mark.parametrize("reference", ["layered", "tanh", "erf"])
def test_attached_water_trials_reuse_frozen_optics(reference, monkeypatch):
    """Changing wet-film extension uses one batched slab solve per s-polarized rod."""
    source = finite_ruo2(reference)
    model = CTRopticalfit.OpticalProfileModel.from_model(source)
    growth = model.augment_film("RuO2", extension=1.0, extension_roughness=0.5)
    growth.addFitParameter("extension", limits=(0.0, 10.0))
    rod = _ctr(source, l_values=[0.015, 0.04, 0.12], records=False)
    work = _observe_work(monkeypatch)
    fit = CTRopt.CTROptimizer(model, CTRplotutil.CTRCollection([rod]))
    fit.prepareFit()
    before = fit.flat_prediction([1.0])
    after = fit.flat_prediction([2.0])
    np.testing.assert_array_equal(after, fit.flat_prediction([2.0]))
    assert np.any(before != after)
    assert work == Counter(render=2, solve=2)


@pytest.mark.parametrize(
    "state_count, policy, render_count, solve_stacks",
    [
        (1, "domains", 1, 1),
        (4, "domains", 1, 1),
        (8, "domains", 1, 1),
        (2, "shared", 2, 1),
        (2, "state_specific", 2, 2),
    ],
)
def test_no_atomistic_work_and_bounded_solves_per_proposal(
    monkeypatch, state_count, policy, render_count, solve_stacks
):
    """Azimuths share one solve; independently thick terraces retain both."""
    if policy == "domains":
        source = crystal = _orientation_domains(state_count)
    else:
        source = height_model(policy=policy)
        crystal = source.coherent_model
    model = CTRopticalfit.OpticalProfileModel.from_model(source)
    assert sum(len(g.states) for g in model.snapshot.groups) == state_count
    gain = model.augment_film("film", density_gain=0.05)
    gain.addFitParameter("density_gain", limits=(0.0, 0.3))
    frozen = [
        (s.profile, s.profile.values.copy(), s.profile.boundaries.copy())
        for group in model.snapshot.groups
        for s in group.states
    ]

    # The first two rods share one grid, with s and mixed incidence. The
    # third uses a different grid and needs only the p channel.
    rods = CTRplotutil.CTRCollection(
        [
            _ctr(crystal, outgoing="s", s_fraction=1.0),
            _ctr(crystal, outgoing="unanalysed", s_fraction=0.4),
            _ctr(crystal, outgoing="p", s_fraction=0.0, l_values=[0.13, 0.25, 0.37]),
        ]
    )
    work = _observe_work(monkeypatch)
    fit = CTRopt.CTROptimizer(model, rods)
    fit.prepareFit()
    expected = Counter(render=render_count, solve=3 * solve_stacks)
    assert work == expected
    initial = fit.flat_prediction()
    np.testing.assert_array_equal(initial, fit.flat_prediction([0.05]))
    assert work == expected

    a = fit.weighted_residues([0.10])
    b = fit.weighted_residues([0.22])
    assert np.any(a != b)
    np.testing.assert_array_equal(a, fit.weighted_residues([0.10]))
    final = fit.flat_prediction([0.10])
    assert final.shape == initial.shape
    assert np.any(final != initial)
    # Three changing proposals after prepare. An implementation retaining
    # several parameter vectors could validly service the final A from cache.
    assert 0 < work["render"] <= 4 * render_count
    assert 0 < work["solve"] <= 12 * solve_stacks
    assert set(work) == {"render", "solve"}
    for profile, original, interfaces in frozen:
        np.testing.assert_array_equal(profile.values, original)
        np.testing.assert_array_equal(profile.boundaries, interfaces)
