"""Evaluation-scoped component reuse, provider coordinates and stack dependencies."""

from collections import Counter

import numpy as np
import pytest

from ..CTRcalc import DomainContext, SXRDCrystal
from ..CTRuc import UnitCell
from .test_CTRcrystallinity import _cell, _hkl
from .test_CTRdomain_states import _matrix


def test_occurrence_reuse_and_complete_reference(monkeypatch):
    """A passive and an independent active component keep their own cache keys."""
    cells = [_cell(name) for name in ("left", "passive", "right")]
    crystal = SXRDCrystal(_cell("substrate"), *cells)
    for cell, names in zip(cells[::2], [("A", "B"), ("X", "Y")]):
        cell.set_inc_domains([_matrix(), _matrix(shift=(.1, 0., .2))],
                             [.3, .7], names=names)
    calls = Counter()
    original = UnitCell.F_uc

    def count(self, *coords):
        calls[self.name] += 1
        return original(self, *coords)

    monkeypatch.setattr(UnitCell, "F_uc", count)
    events = []
    cached = crystal.F2(*_hkl(), trace=events.append)
    assert [calls[c.name] for c in cells] == [2, 1, 2]
    assert sum(e.owner == "passive" and e.action == "reuse" for e in events) == 3
    calls.clear()
    np.testing.assert_allclose(cached, crystal.F2(*_hkl(), cache_domains=False))
    assert [calls[c.name] for c in cells] == [4, 4, 4]
    cells[1].crystallinity = 0.
    assert not np.allclose(cached, crystal.F2(*_hkl()))


def test_provider_coordinates_modes_and_cache_scope(monkeypatch):
    """Check transformed HKL, pivot phase, finite/bulk mode and memo lifetime."""
    bulk, cell = _cell("substrate"), _cell("surface")
    rotation = np.array([[0., 1., 0.], [-1., 0., 0.], [0., 0., 1.]])
    crystal = SXRDCrystal(bulk, cell, reference_rotation=rotation, atten=0.)
    for owner in (bulk, cell):
        owner.set_inc_domains([_matrix()] * 2, [.4, .6], names=["A", "B"])
    crystal.set_component_inc_domains("surface", [_matrix(rotation), _matrix(rotation)],
                                      [.4, .6], names=["A", "B"],
                                      pivot_ref_frac=(.23, .19, .02))
    coords = _hkl()
    expected = crystal.F2(*coords, cache_domains=False)
    basis = crystal.reference_rotation @ crystal.reference_uc.B_mat
    transformed = np.linalg.solve(basis, rotation.T @ basis @ np.vstack(coords))
    calls = Counter()
    contexts = []

    def amplitude(self, context, domain_id, *, bulk_attenuation=None):
        assert isinstance(context, DomainContext)
        assert context.cache_domains and domain_id == context.domain_id
        assert bulk_attenuation == (0. if self.name == "substrate" else None)
        if self.name == "substrate":
            np.testing.assert_array_equal(context.coordinates, coords)
        else:
            # Solving before or after applying HKL rounds differently near zero.
            # These order-one coordinates need only a few float64 eps in r.l.u.
            np.testing.assert_allclose(context.coordinates, transformed,
                                       rtol=0, atol=1e-15)
        calls[(self.name, domain_id)] += 1
        contexts.append(context)

        def evaluate():
            calls[self.name] += 1
            if bulk_attenuation is None:
                return self.F_uc(*context.coordinates)
            return self.F_bulk(*context.coordinates, bulk_attenuation)

        return context.memoize("same unshifted motif", evaluate)

    monkeypatch.setattr(UnitCell, "amplitude_for_state", amplitude, raising=False)
    np.testing.assert_allclose(crystal.F2(*coords), expected)
    assert calls == {("substrate", "A"): 1, ("surface", "A"): 1,
                     ("substrate", "B"): 1, ("surface", "B"): 1,
                     "substrate": 1, "surface": 1}
    np.testing.assert_allclose(crystal.F2(*coords, cache_domains=False), expected)
    assert calls["surface"] == 1
    # A provider retaining its context cannot keep cached arrays alive.
    assert contexts[-1].memoize("same unshifted motif", lambda: 17) == 17
    uncached = DomainContext(coords, None)
    assert not uncached.cache_domains and uncached.domain_id is None
    assert [uncached.memoize(0, lambda: i) for i in (1, 2)] == [1, 2]
    cell.basis[0, 1] += .18
    updated = crystal.F2(*coords, cache_domains=False)
    assert not np.allclose(updated, expected)
    np.testing.assert_allclose(crystal.F2(*coords), updated)
    assert calls["surface"] == 2


@pytest.mark.parametrize("effect", ["stack", "unknown"])
def test_lower_material_effect_invalidates_equal_height_consumer(monkeypatch, effect):
    """Use a lower material token even if its outgoing geometry stays identical."""
    lower, upper = _cell("lower"), _cell("upper")
    lower.set_inc_domains([_matrix()] * 2, [.4, .6], names=("A", "B"),
                          amplitude_scales=(.5, 1.))
    crystal = SXRDCrystal(_cell("substrate"), upper, lower,
                          enable_stacking=True, stacking=np.array([1, 0]))
    monkeypatch.setattr(UnitCell, "domain_effect", lambda self, state: effect)
    events = []
    np.testing.assert_allclose(crystal.F2(*_hkl(), trace=events.append),
                               crystal.F2(*_hkl(), cache_domains=False))
    assert [e.action for e in events if e.owner == "upper"] == [
        "restack", "compute", "restack", "compute"]


def test_failed_provider_does_not_leak_memoized_values(monkeypatch):
    """A fresh evaluation after failure recomputes even an earlier successful key."""
    cell = _cell("surface")
    cell.set_inc_domains([_matrix()] * 2, [.5, .5], names=("a", "b"))
    crystal = SXRDCrystal(_cell("substrate"), cell)
    calls = []

    def provider(self, context, state, *, bulk_attenuation=None):
        context.memoize("test", lambda: calls.append(state))
        if state == "b":
            raise ValueError("provider failed")
        return self.F_uc(*context.coordinates)

    monkeypatch.setattr(UnitCell, "amplitude_for_state", provider, raising=False)
    for _ in range(2):
        with pytest.raises(ValueError, match="provider failed"):
            crystal.F2(*_hkl())
    assert calls == ["a", "a"]


def test_finite_carriers_reuse_passive_substrate(monkeypatch):
    """Generated finite material shares only its matching native bulk amplitude."""
    from .test_CTRdomain_integration import _wrapper

    wrapper = _wrapper(.37)
    coords = _hkl()
    expected = wrapper.F2(*coords, cache_domains=False)
    bulk_calls = []
    original = UnitCell.F_bulk

    def count(self, *args):
        bulk_calls.append(self.name)
        return original(self, *args)

    monkeypatch.setattr(UnitCell, "F_bulk", count)
    np.testing.assert_allclose(wrapper.F2(*coords), expected)
    assert bulk_calls == ["substrate"]


def test_custom_non_affine_participant_requires_only_ids_and_probabilities():
    """A material switch can provide its own pinning and optional amplitude hook."""
    class OrderedCell(UnitCell):
        def apply_domain_state(self, domain_id):
            self.crystallinity = {"ordered": 1., "diffuse": .2}[domain_id]
            self.incoherentDomainId.clear()
            self.incoherentDomainOccupancy.clear()

        def amplitude_for_state(self, context, domain_id, *, bulk_attenuation=None):
            assert context.domain_id == domain_id and bulk_attenuation is None
            return self.F_uc(*context.coordinates)

    cell = _cell("custom")
    cell.__class__ = OrderedCell
    del cell.incoherentDomainMatrix, cell.incoherentDomainAmplitudeScale
    cell.incoherentDomainId = ["ordered", "diffuse"]
    cell.incoherentDomainOccupancy = [.1, .9]
    crystal = SXRDCrystal(_cell("substrate"), cell)
    coords = _hkl()
    np.testing.assert_allclose(crystal.F2(*coords),
                               crystal.F2(*coords, cache_domains=False))
    cell.incoherentDomainOccupancy[1] = 0.
    with pytest.raises(ValueError, match=r"custom.*sum to one"):
        crystal.F2(*coords)
