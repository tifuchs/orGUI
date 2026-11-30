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


def _native_brent():
    native = pytest.importorskip("orgui.app._roi_sum_cpp")
    if not hasattr(native, "_brent_rocking_widths"):
        pytest.skip("installed _roi_sum_cpp predates _brent_rocking_widths")
    return native


def _smooth_spacing(slope, curvature):
    # Detector pixel spacing per step in r.l.u.: nearly linear, with the mild
    # curvature an oblique detector adds along a rod.
    def spacing(which, widths):
        return slope[which] * widths * (1.0 + curvature[which] * widths)

    return spacing


def _grid_spacing(slope, maximum=5.0):
    # The production function is piecewise constant: a width only matters
    # through the integer number of grid intervals it produces.
    def spacing(which, widths):
        intervals = np.rint(maximum / widths)
        return slope[which] * maximum / np.maximum(intervals, 1.0)

    return spacing


@pytest.mark.parametrize(
    "make_spacing",
    [
        lambda: _smooth_spacing(
            np.array([6.35, 40.0, 1.3, 250.0, 0.9]),
            np.array([0.0, 0.02, -0.05, 0.1, 0.01]),
        ),
        lambda: _grid_spacing(np.array([6.35, 40.0, 1.3, 250.0, 0.9])),
    ],
    ids=["smooth", "grid"],
)
def test_native_brent_widths_match_python_fallback(make_spacing, monkeypatch):
    from orgui.app.rocking_sampling import _adaptive_widths

    _native_brent()
    spacing = make_spacing()
    seed = 0.025
    lines = np.arange(5)
    initial = spacing(lines, np.full(5, seed))
    assert np.any(initial < 1)

    def solve():
        widths = np.full(5, seed)
        return _adaptive_widths(spacing, widths, initial.copy())

    native = solve()
    monkeypatch.setitem(sys.modules, "orgui.app._roi_sum_cpp", None)
    fallback = solve()
    # Both follow scipy.optimize.brentq's update order and tolerance
    # 2e-12 + 4 eps |x|; agreement is expected to that tolerance.
    np.testing.assert_allclose(native, fallback, rtol=4e-15, atol=2e-12)
    resolved = initial < 1
    assert np.all(native[resolved] > seed)
    np.testing.assert_equal(native[~resolved], seed)


def test_native_brent_widths_match_fallback_through_line_sampling(monkeypatch):
    _native_brent()
    lines = [{"id": str(i), "H_0": [i, 0, 0], "H_1": [0, 0, 1]} for i in range(3)]
    args = (lines, 0.025, 5.0, 1, (17, 4), (3.0, -0.5), 64 << 20)
    native = prepare_line_samples(_projection, *args, adaptive=True)
    monkeypatch.setitem(sys.modules, "orgui.app._roi_sum_cpp", None)
    fallback = prepare_line_samples(_projection, *args, adaptive=True)
    for a, b in zip(native, fallback, strict=True):
        assert a["effective_delta_s"] == b["effective_delta_s"]
        np.testing.assert_equal(a["xy"], b["xy"])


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
