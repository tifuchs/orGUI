"""Storage contracts for packed multi-line rocking results."""

from types import SimpleNamespace

import h5py
import numpy as np
import pytest

from orgui.app import rocking_sparse_writer as storage
from orgui.app.rocking_schedule import prepare_rocking_schedule


_THETA = np.array([175, 180, 188, 195, 530, 535, 540], dtype=float)
_PEAKS = np.array([175, 185, 295, 175, 185, 295, 185], dtype=float)
_LINES = [
    dict(result_name="a", point_indices=np.array([21, 23, 31])),
    dict(result_name="b", point_indices=np.array([5, 8])),
    dict(result_name="uncovered", point_indices=np.array([55])),
    dict(result_name="masked", point_indices=np.array([67])),
]
_KEPT = dict(
    a=np.array([1, 2]),
    b=np.array([0, 1]),
    uncovered=np.array([], dtype=int),
    masked=np.array([], dtype=int),
)


def _prepare(file, direct=False, fields=8, **options):
    schedule = prepare_rocking_schedule(_THETA, _PEAKS, 5.0, axis="th")
    db = SimpleNamespace(_requireOpenFile=lambda: file, compression=None)
    writer = storage._SparseRockingWriter(
        db,
        schedule,
        _LINES,
        chunk_frames=1,
        half_width_deg=5.0,
        background=fields == 12,
        moments=fields == 16,
        retained_rows=_KEPT if direct else None,
        **options,
    )
    return writer, schedule


def _values(roi, frame, fields):
    result = np.arange(fields, dtype=float) + (10000 * roi + 100 * frame)
    result[1] = 0 if roi in (0, 6) else 1
    return result


def _batch(schedule, frames, fields):
    pairs = [
        _values(schedule.roi_order[r % len(schedule.roi_order)], f, fields)
        for f in frames
        for r in range(schedule.first[f], schedule.stop[f])
    ]
    return np.array(pairs).reshape(-1, fields)


def _send(writer, schedule, frames, field_count):
    writer.write_packed(frames, _batch(schedule, frames, field_count))


@pytest.mark.parametrize("direct", (False, True))
@pytest.mark.parametrize("fields", (8, 12, 16))
def test_sparse_writer_round_trip(tmp_path, direct, fields):
    path = tmp_path / "detector.h5"
    with h5py.File(path, "w", rdcc_nbytes=8 << 20) as f:
        w, schedule = _prepare(
            f, direct, fields, max_points_per_write=1 if fields == 12 else None
        )
        for group in w._datasets.values():
            for dataset in group.values():
                assert dataset.id.get_storage_size() == 0
                assert dataset.id.get_access_plist().get_chunk_cache()[1] == 0
        ids = schedule.frame_ids[::-1]
        for frames in (ids[::2], ids[1::2]):
            _send(w, schedule, frames, fields)
        w.finish_extraction()
        np.testing.assert_array_equal(
            w.group["committed_frames"][:], schedule.stop > schedule.first
        )
        starts = {"a": 0, "b": 3}
        for name, keep in _KEPT.items():
            np.testing.assert_array_equal(w.finalize_rows(name), keep)
            if name not in starts:
                assert w.line_status(name) == (
                    "all_masked" if name == "masked" else "no_coverage"
                )
                assert w.publish("scan", name) is None
                continue
            assert w.line_status(name) == "success"
            for dest, src in enumerate(keep):
                roi = src + starts[name]
                cols = np.flatnonzero(
                    np.abs((_THETA - _PEAKS[roi] + 180) % 360 - 180) <= 5
                )
                expected = np.array([_values(roi, j, fields) for j in cols]).reshape(
                    -1, fields
                )
                frame_ids, counters = w.read_covered(name, dest)
                np.testing.assert_array_equal(frame_ids, cols)
                np.testing.assert_equal(counters, expected)
                w.write_derived(
                    name,
                    np.full(len(cols), dest),
                    cols,
                    {
                        "rois/croibg": expected[:, 0] - expected[:, 2],
                        "rois/axis": _THETA[cols],
                        "rois/omega": -_THETA[cols],
                    },
                )
            rows = np.arange(len(keep))
            w.write_row_fields(
                name,
                rows,
                {
                    "rois/x": 7.0 + rows,
                    "rois/y": 1.0 + rows,
                    "rois/theta_pk": _PEAKS[starts[name] + keep],
                },
            )
            assert w.publish(
                "scan",
                name,
                line_id="rod_" + name,
                scan_metadata={
                    "scan": {
                        "@NX_class": "NXentry",
                        "measurement": {"@NX_class": "NXcollection"},
                        "instrument": {"positioners": {"th": _THETA}},
                    }
                },
                metadata={
                    "@NX_class": "NXentry",
                    "@default": "rois",
                    "@orgui_meta": "rocking",
                    "rois": {"@NX_class": "NXcollection", "@orgui_meta": "roi rocking"},
                },
            )
        w.close()
    with h5py.File(path) as f:
        assert "_orgui_integration_work" not in f
        assert set(f["scan/measurement"]) == {"a", "b"}
        assert f["scan"].attrs["default"] == "measurement"
        assert f["scan/measurement"].attrs["default"] == "b"
        for line in _LINES[:2]:
            name = line["result_name"]
            g = f[f"scan/measurement/{name}"]
            rois = g["rois"]
            assert g.attrs["orgui_line_id"] == "rod_" + name
            c = g["coverage"]
            assert c.attrs["version"] == 1 and c.attrs["units"] == "deg"
            assert c.attrs["peak_window_half_width_deg"] == 5
            np.testing.assert_equal(
                rois["point_index"][:], line["point_indices"][_KEPT[name]]
            )
            assert rois["croi"].chunks == (1, 1)
            np.testing.assert_equal(rois["x"][:], [7, 8])
            assert "ctr_curve_v3" not in g
            assert ("croi_variance" in rois) == (fields == 16)
            assert "ctr_croibg" not in rois
            footprint = set()
            for dest, src in enumerate(_KEPT[name]):
                roi = src + starts[name]
                mask = np.abs((_THETA - _PEAKS[roi] + 180) % 360 - 180) <= 5
                ix = slice(*c["row_offsets"][dest : dest + 2])
                cover = np.zeros_like(mask)
                for a, b in zip(c["frame_start"][ix], c["frame_stop"][ix], strict=True):
                    cover[a:b] = True
                np.testing.assert_equal(cover, mask)
                for k in range(fields):
                    raw = rois[w._raw_fields[k]]
                    expected = [
                        _values(roi, j, fields)[k] if hit else np.nan
                        for j, hit in enumerate(mask)
                    ]
                    np.testing.assert_equal(raw[dest], expected)
                np.testing.assert_equal(
                    rois["croibg"][dest], np.where(mask, -2.0, np.nan)
                )
                footprint.update((dest, j) for j in np.flatnonzero(mask))
                if not direct:
                    former = starts[name] + dest
                    old = np.abs((_THETA - _PEAKS[former] + 180) % 360 - 180) <= 5
                    footprint.update((dest, j) for j in np.flatnonzero(old))
            allocated = set()
            rois["croi"].id.chunk_iter(lambda chunk: allocated.add(chunk.chunk_offset))
            assert allocated == footprint


def test_reject_missing_unscheduled_and_duplicate_completions(tmp_path):
    with h5py.File(tmp_path / "partial.h5", "w") as f:
        w, s = _prepare(f)
        _send(w, s, [2, 0], 8)
        for bad in ([2], [3], [4, 4]):
            with pytest.raises(ValueError, match="Duplicate or unscheduled"):
                _send(w, s, bad, 8)
        with pytest.raises(ValueError, match="Missing"):
            w.finish_extraction()
        with pytest.raises(ValueError, match="Finalize"):
            w.publish("scan", "a")
        w.close("cancelled")
        assert not list(f)


@pytest.mark.parametrize("failure", ("write", "flush"))
def test_sparse_writer_failed_publication_preserves_complete_lines(
    tmp_path, monkeypatch, failure
):
    with h5py.File(tmp_path / "failed.h5", "w") as f:
        w, s = _prepare(f)
        if failure == "write":
            called = storage._point_write

            def broken(datasets, coords, columns):
                called(datasets, coords, columns)
                raise OSError("injected write failure")

            monkeypatch.setattr(storage, "_point_write", broken)
            with pytest.raises(OSError, match="injected"):
                _send(w, s, s.frame_ids, 8)
            with pytest.raises(RuntimeError, match="failed"):
                w.finish_extraction()
            w.close("failed")
            assert not list(f)
            return
        _send(w, s, s.frame_ids, 8)
        w.finish_extraction()
        w.finalize_rows("a")
        w.publish("scan", "a", scan_metadata={"scan": {"measurement": {}}})
        w.finalize_rows("b")
        original_flush = w._flush

        def broken():
            if "/scan/measurement/b" in f:
                raise OSError("injected flush failure")
            original_flush()

        monkeypatch.setattr(w, "_flush", broken)
        with pytest.raises(OSError, match="injected"):
            w.publish("scan", "b")
        w.close("failed")
        assert set(f["scan/measurement"]) == {"a"}
        assert f["scan/measurement"].attrs["default"] == "a"
        assert "_orgui_integration_work" not in f


@pytest.mark.parametrize("direct", [True, False])
def test_fragmented_coverage_exceeding_buffer_with_compaction(
    tmp_path, monkeypatch, direct
):
    monkeypatch.setattr(storage, "_BUFFERED_RUNS", 701)
    monkeypatch.setattr(storage, "_COVERAGE_PROBES", 2400)
    angles = np.tile([0.0, 30.0], 600)
    peaks = np.array([30.0, 0.0, 0.0, 0.0])
    schedule = prepare_rocking_schedule(angles, peaks, 1, axis="th")
    with h5py.File(tmp_path / "fragmented.h5", "w") as file:
        writer = storage._SparseRockingWriter(
            SimpleNamespace(_requireOpenFile=lambda: file, compression=None),
            schedule,
            [dict(result_name="line", point_indices=np.arange(4))],
            half_width_deg=1,
            retained_rows={"line": [1, 2, 3]} if direct else None,
        )
        _send(writer, schedule, schedule.frame_ids, 8)
        writer.finish_extraction()
        np.testing.assert_equal(writer.finalize_rows("line"), [1, 2, 3])
        writer.publish("scan", "line")
        writer.close()
        group = file["scan/measurement/line"]
        np.testing.assert_equal(group["coverage/row_offsets"][:], [0, 600, 1200, 1800])
        np.testing.assert_equal(
            group["coverage/frame_start"][:], np.tile(np.arange(0, 1200, 2), 3)
        )
        for original in (1, 2, 3):
            result = group["rois/croi"][original - 1]
            np.testing.assert_equal(
                result[::2], 10000 * original + 100 * np.arange(0, 1200, 2)
            )
            assert np.isnan(result[1::2]).all()
        assert list(file) == ["scan"]


@pytest.mark.parametrize("point_count", [0, 3])
def test_empty_schedule_and_geometry(tmp_path, point_count):
    schedule = prepare_rocking_schedule([0, 10], np.full(point_count, 90), 1, axis="th")
    with h5py.File(tmp_path / "empty.h5", "w") as file:
        writer = storage._SparseRockingWriter(
            SimpleNamespace(_requireOpenFile=lambda: file, compression=None),
            schedule,
            [dict(result_name="line", point_indices=np.arange(point_count))],
            retained_rows={"line": []},
            half_width_deg=1,
        )
        writer.write_packed([], np.empty((0, 8)))
        writer.finish_extraction()
        assert writer.line_status("line") == "no_coverage"
        assert writer.finalize_rows("line").size == 0
        assert writer.publish("scan", "line") is None
        writer.close()
        assert not list(file)


def test_mismatched_ram_selection(tmp_path):
    with h5py.File(tmp_path / "selection.h5", "w") as file:
        writer, schedule = _prepare(file, direct=True)
        values = _batch(schedule, schedule.frame_ids, 8)
        values[:, 1] = 1.0
        writer.write_packed(schedule.frame_ids, values)
        with pytest.raises(ValueError, match="disagree"):
            writer.finish_extraction()
        writer.close("failed")
        assert not list(file)


@pytest.mark.parametrize(
    "path", ["rois/croi", "rois/omega", "rois/point_index"]
)
def test_row_metadata_cannot_overwrite_samples_or_point_ids(tmp_path, path):
    with h5py.File(tmp_path / "schema.h5", "w") as file:
        writer, schedule = _prepare(file)
        _send(writer, schedule, schedule.frame_ids, 8)
        writer.finish_extraction()
        writer.finalize_rows("a")
        with pytest.raises(ValueError, match="writable row"):
            writer.write_row_fields("a", [0], {path: np.array([1.0])})
        writer.close("failed")
        assert not list(file)


def test_first_publication_failure_removes_new_scan(tmp_path, monkeypatch):
    with h5py.File(tmp_path / "rollback.h5", "w") as file:
        writer, schedule = _prepare(file)
        _send(writer, schedule, schedule.frame_ids, 8)
        writer.finish_extraction()
        writer.finalize_rows("a")
        original_flush = writer._flush

        def broken():
            if "scan/measurement/a" in file:
                raise OSError("after link move")
            original_flush()

        monkeypatch.setattr(writer, "_flush", broken)
        with pytest.raises(OSError, match="after link move"):
            writer.publish("scan", "a")
        writer.close("failed")
        assert not list(file)


def test_reused_scan_requires_matching_frame_angles(tmp_path):
    with h5py.File(tmp_path / "axis.h5", "w") as file:
        saved = file.create_dataset("scan/instrument/positioners/th", data=_THETA)
        file.create_group("scan/measurement")
        writer, schedule = _prepare(file)
        _send(writer, schedule, schedule.frame_ids, 8)
        writer.finish_extraction()
        writer.finalize_rows("a")
        # Identical frame count and motor name alone cannot identify the angle axis.
        with pytest.raises(ValueError, match="motor 'th' differs"):
            writer.publish(
                "scan", "a", metadata={"@orgui_schema_version": 4},
                scan_metadata={
                    "scan": {"instrument": {"positioners": {"th": _THETA + 1}}}
                },
            )
        writer.close("failed")
        np.testing.assert_equal(saved[()], _THETA)
        assert not list(file["scan/measurement"])
