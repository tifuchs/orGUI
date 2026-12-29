"""Fit-local reuse of conditional material and optical water heights."""

from unittest.mock import patch

import numpy as np
import pytest

from .. import _CTRoptical_attachment as attachment, _CTRoptical_snapshot, ctr_fitting
from ._finite_optical_models import height_model
from .test_CTRincoherent_dwba_performance import _work_counts
from .test_CTRoptical_attachment import _water


def _cap(profile):
    return profile.add_layer(
        "cap", anchor=("film", "top"), material="film", interface="maxwell",
        interface_width=1.1, offset=2., roughness=.5, thickness=10.,
        electron_density=.1,
    )


def _reflectivity(model, *, cache_domains=True):
    angles = np.array([.005, .014])  # glancing angles in radians
    return model.dwba.evaluate_from_glancing(
        0, 0, angles, angles, cache_domains=cache_domains
    ).reflectivity


@pytest.mark.parametrize("kind", ["dry", "cap", "attached"])
def test_fit_reuses_terraces_and_rechecks_live_inputs(monkeypatch, kind):
    """Keep the average and two heights, including bound water if present."""
    model = height_model("state_specific")
    if kind != "dry":
        cap = _cap(model.dwba.profile)
    wet = kind == "attached"
    if wet:
        model.dwba.profile.attach_water(
            _water(), anchor=("cap", "top"), share_interface=False
        )
    counts = _work_counts(monkeypatch)
    anchors = attachment._anchor_rows
    with patch.object(attachment, "_anchor_rows", wraps=anchors) as probe:
        with ctr_fitting(threads=1):
            first = _reflectivity(model)
            # The dry probe for a water anchor needs its own three snapshots.
            cold_builds = 6 if wet else 3
            assert counts["snapshot_builds"] == cold_builds
            assert probe.call_count == int(wet)

            counts.clear()
            probe.reset_mock()
            np.testing.assert_array_equal(_reflectivity(model), first)
            assert counts["snapshot_builds"] == probe.call_count == 0

            if kind == "dry":
                model.coherent_model.uc_bulk.basis[0, 6] *= .8
            else:
                # Moving the cap (Å) also moves any water attached to its top.
                cap.basis[cap.parameterLookup["thickness"]] += .15
            changed = _reflectivity(model)
            assert not np.allclose(changed, first)
            assert counts["snapshot_builds"] == (0 if kind == "cap" else 3)
            assert probe.call_count == int(wet)

            counts.clear()
            fresh = _reflectivity(model, cache_domains=False)
            assert counts["snapshot_builds"] >= cold_builds
            np.testing.assert_allclose(changed, fresh, rtol=2e-12, atol=1e-18)

        counts.clear()
        with ctr_fitting(threads=1):
            np.testing.assert_array_equal(_reflectivity(model), changed)
        assert counts["snapshot_builds"] == cold_builds


def test_wet_fit_validation_ignores_readbacks_and_tracks_water_height():
    """Revalidate real cap edits without freezing identical setter readbacks."""
    crystal = height_model("state_specific").coherent_model
    profile = crystal.dwba.profile
    _cap(profile).addFitParameter("thickness", (0., 40.))
    profile.attach_water(_water(), anchor=("cap", "top"), share_interface=False)
    start = crystal.getInitialParameters()
    capture = _CTRoptical_snapshot._capture
    with ctr_fitting(threads=1):
        crystal.setParameters(start)
        with patch.object(_CTRoptical_snapshot, "_capture", wraps=capture) as calls:
            crystal.setParameters(start)
            calls.assert_not_called()
            before = profile._evaluator().snapshot.groups[0].states[0].water
            crystal.setParameters(start + .25)
            after = profile._evaluator().snapshot.groups[0].states[0].water
            assert calls.called
            np.testing.assert_allclose(
                after.placement_heights, before.placement_heights + .25
            )
