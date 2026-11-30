"""Consolidated ROI-size and correction-label helpers keep their old results."""

from types import SimpleNamespace

import numpy as np
import pytest

from orgui.app import ROIutils
from orgui.app.ctr_layout import (
    ACCEPTANCE_LABEL,
    FOOTPRINT_LABEL,
    ROCKING_F2_LABELS,
    counter_recipe,
)


def _options(project=False, inclination=False, factor=1.5):
    return {
        "project_sample_size": project,
        "detector_inclination": inclination,
        "factor": factor,
        "sample_size_x": 1e-3,
        "sample_size_y": 2e-3,
        "sample_size_z": 3e-4,
    }


@pytest.fixture
def recorded(monkeypatch):
    calls = []

    def fake(xy, detector, roisize, samplesize, parallax, factor):
        calls.append((xy, detector, roisize, samplesize, parallax, factor))
        return np.full((len(xy), 2), 7.0)

    monkeypatch.setattr(ROIutils, "calc_corrections", fake)
    return calls


def test_corrected_roi_sizes_is_none_without_an_option(recorded):
    xy = np.zeros((3, 2))
    assert ROIutils.corrected_roi_sizes(xy, None, np.array([4, 5]), _options()) is None
    assert recorded == []


@pytest.mark.parametrize(
    "project, inclination", [(True, False), (False, True), (True, True)]
)
def test_corrected_roi_sizes_forwards_the_legacy_arguments(
    recorded, project, inclination
):
    xy, detector, sizes = np.ones((3, 2)), object(), np.array([4, 5])
    options = _options(project, inclination)

    got = ROIutils.corrected_roi_sizes(xy, detector, sizes, options)

    np.testing.assert_array_equal(got, np.full((3, 2), 7.0))
    ((cxy, cdet, csize, csample, cparallax, cfactor),) = recorded
    assert cxy is xy and cdet is detector and csize is sizes
    # The sample projection only receives the options when it is enabled.
    assert csample is (options if project else None)
    assert cparallax is inclination
    assert cfactor == 1.5


def test_corrected_roi_sizes_respects_the_caller_gate(recorded):
    got = ROIutils.corrected_roi_sizes(
        np.ones((3, 2)), None, np.array([4, 5]), _options(True, True), enabled=False
    )
    assert got is None
    assert recorded == []


def test_stationary_intkey_skips_the_correction_in_fixed_mode(recorded):
    from orgui.app.scan_integration import _intkey

    def context(mode):
        return SimpleNamespace(
            scanSelector=SimpleNamespace(
                vsize=SimpleNamespace(value=lambda: 6),
                hsize=SimpleNamespace(value=lambda: 4),
                roioptions=SimpleNamespace(
                    get_parameters=lambda: _options(False, True)
                ),
                scanstab=SimpleNamespace(currentIndex=lambda: mode),
            ),
            ubcalc=SimpleNamespace(
                detectorCal=SimpleNamespace(detector=SimpleNamespace(shape=(100, 80)))
            ),
        )

    fixed = _intkey(context(1), np.array([40.0, 50.0]))
    assert recorded == []
    assert (fixed[0].stop - fixed[0].start, fixed[1].stop - fixed[1].start) == (4, 6)
    corrected = _intkey(context(0), np.array([40.0, 50.0]))
    assert len(recorded) == 1
    assert (corrected[0].stop - corrected[0].start,
            corrected[1].stop - corrected[1].start) == (7, 7)


def test_rocking_f2_labels_are_the_stored_strings_in_stored_order():
    assert ROCKING_F2_LABELS == (
        "footprint",
        "lorentz",
        "rod_interception",
        "out_of_plane_acceptance",
    )
    assert (FOOTPRINT_LABEL, ACCEPTANCE_LABEL) == (
        "footprint", "out_of_plane_acceptance"
    )
    _, labels = counter_recipe(footprint=True, acceptance=True)
    assert labels == [FOOTPRINT_LABEL, ACCEPTANCE_LABEL]
