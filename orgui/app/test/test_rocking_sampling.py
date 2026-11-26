"""Adaptive multi-line grids agree with the existing single-line sampling contract."""

from collections import Counter
import sys
from types import SimpleNamespace

import numpy as np
import pytest

from orgui.app.orGUI import orGUI
from orgui.app.rocking_sampling import prepare_line_samples


def _projection(hkl):
    # Grid 0 resolves one pixel, grid 1 fails the upper bracket, and grid 2
    # misses the detector. Their line IDs are distinct from their pixel x.
    line = hkl[:, 0].astype(int)
    x = np.where(line == 2, 100.0, line + 1.0)
    slope = np.choose(line, [6.35, 0.07, 3.0])
    y = hkl[:, 2] * slope
    angles = np.column_stack((hkl, hkl * 2))
    return {
        "xy_1": np.column_stack((x, y)),
        "xy_2": np.column_stack((x, 1.2 * y + 0.1)),
        "angles_1": angles,
        "angles_2": -angles,
        "hkl": hkl,
    }


@pytest.mark.parametrize("intersection", [1, 2])
@pytest.mark.parametrize("fallback", [False, True])
def test_adaptive_samples_match_scalar_solver_and_mask_before_offsets(
    intersection,
    fallback,
    monkeypatch,
):
    if fallback:
        monkeypatch.setitem(sys.modules, "orgui.app._roi_sum_cpp", None)
    seed, maximum = 0.025, 5.0
    shape = (17, 4)
    offset = (3.0, -0.5)
    lines = [{"id": str(i), "H_0": [i, 0, 0], "H_1": [0, 0, 1]} for i in range(3)]
    calls = []

    def project(hkl):
        ids, counts = np.unique(hkl[:, 0], return_counts=True)
        calls.extend(zip(ids, counts, strict=True))
        return _projection(hkl)

    prepared = prepare_line_samples(
        project,
        lines,
        seed,
        maximum,
        intersection,
        shape,
        offset,
        64 << 20,
        adaptive=True,
    )
    gui = SimpleNamespace(
        ubcalc=SimpleNamespace(
            calcReflection=_projection,
            detectorCal=SimpleNamespace(detector=SimpleNamespace(shape=shape)),
        ),
        scanSelector=SimpleNamespace(
            roioptions=SimpleNamespace(get_offsets=lambda: offset),
            roscanDeltaS=SimpleNamespace(value=lambda: seed),
            roscanMaxS=SimpleNamespace(value=lambda: maximum),
        ),
    )
    gui.get_rocking_coordinates = lambda **kw: orGUI.get_rocking_coordinates(gui, **kw)
    for i, (line, actual) in enumerate(zip(lines, prepared, strict=True)):
        legacy = orGUI._prepare_rocking_line(
            gui, line["H_0"], line["H_1"], intersection
        )
        assert actual["effective_delta_s"] == legacy["effective_delta_s"]
        np.testing.assert_equal(actual["point_indices"], legacy["point_indices"])
        np.testing.assert_equal(actual["reflections"]["s_masked"], legacy["s_masked"])
        np.testing.assert_equal(actual["reflections"]["angles"], legacy["angles"])
        visible = legacy[f"mask_{intersection}"]
        np.testing.assert_equal(actual["xy"], legacy[f"xy_{intersection}"][visible])
        # Median evaluation projects a given line/grid at most once. The
        # final projection materializes the geometry for the selected grid.
        repeated = [n for (idx, n), f in Counter(calls).items() if idx == i and f > 1]
        if repeated:
            assert repeated == [round(maximum / actual["effective_delta_s"]) + 1]
    assert len(prepared[2]["xy"]) == 0
    assert prepared[1]["effective_delta_s"] == seed
    assert prepared[0]["effective_delta_s"] > seed


def test_empty_collection_single_sample_and_insufficient_budget():
    line = [{"id": "z", "H_0": [0, 0, 0], "H_1": [0, 0, 1]}]
    args = (1.0, 0.0, 1, (20, 20), (0, 0))
    assert prepare_line_samples(None, [], *args, 0, adaptive=True) == []
    (first,) = prepare_line_samples(_projection, line, *args, 65536, adaptive=True)
    np.testing.assert_equal(first["point_indices"], [0])
    assert first["effective_delta_s"] == 1.0
    with pytest.raises(MemoryError):
        prepare_line_samples(None, line, *args, 1, adaptive=True)


def test_many_omega_turns_are_budgeted_before_projecting_the_grid():
    line = [{"id": "z", "H_0": [0, 0, 0], "H_1": [0, 0, 1]}]
    args = (line, 1.0, 1.0, 1, (20, 20), (0, 0), 8192)
    prepare_line_samples(_projection, *args, adaptive=False, omega_readbacks_rad=[0.0])
    with pytest.raises(MemoryError, match="RAM limit"):
        prepare_line_samples(
            None,
            *args,
            adaptive=False,
            omega_readbacks_rad=np.arange(200) * 2 * np.pi,
        )
