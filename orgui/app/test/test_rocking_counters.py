"""Public rocking integrals, shared-frame variances and calibrated flux."""

from types import SimpleNamespace

import h5py
import numpy as np
import pytest

from orgui import logger_utils
from orgui.app.config_data import ConfigData
from orgui.app.peak1Dintegr import _compute_rocking_integration
from orgui.app.test.test_peak1Dintegr import _roi_info
from orgui.app.test.test_sparse_rocking_reduction import _Reader, _line


@pytest.mark.parametrize(
    "regions,signal,background",
    [
        (
            {"sig_1": (0, 2), "bg_1": (3, 5)},
            [0.5, 1, 0.5, 0, 0, 0],
            [0, 0, 0, 0.5, 1, 0.5],
        ),
        (
            {"sig_1": (0, 2), "bg_1": (2, 4)},
            [0.5, 1, 0.5, 0, 0, 0],
            [0, 0, 0.5, 1, 0.5, 0],
        ),
        (
            {"sig_1": (0, 2), "bg_1": (0, 2)},
            [0.5, 1, 0.5, 0, 0, 0],
            [0.5, 1, 0.5, 0, 0, 0],
        ),
        (
            {"sig_1": (0, 2), "sig_2": (1, 3), "bg_1": (4, 5)},
            [0.5, 1.5, 1.5, 0.5, 0, 0],
            [0, 0, 0, 0, 2, 2],
        ),
    ],
)
def test_covariance_applies_actual_per_frame_divisors(regions, signal, background):
    """Shared frames contribute with their net signed trapezoid coefficient."""
    axis = np.arange(6.0)
    y = np.array([[3.0, 4.0, 5.0, 4.0, 10.0, 9.0]])
    sigma = np.sqrt(y)
    q = 2 + axis
    result = _compute_rocking_integration(
        np.array([0.0]),
        axis,
        y,
        sigma,
        _roi_info(0.0, regions),
        {},
        True,
        False,
        C_norm=q,
        C_Lor=q[None],
        C_rod=np.ones_like(y),
        detector_acceptance=np.array([0.2]),
    )
    signal, background = np.array(signal), np.array(background)
    net = signal - background
    for key, weights in (("croi", signal), ("bgroi", background), ("croibg", net)):
        np.testing.assert_allclose(result[key], np.sum(weights * y / q))
        np.testing.assert_allclose(
            result[key + "_errors"], np.linalg.norm(weights * sigma / q)
        )
        np.testing.assert_allclose(
            result["raw_" + key + "_errors"], np.linalg.norm(weights * sigma)
        )
    expected_error = np.deg2rad(np.linalg.norm(net * sigma / q**2)) / 0.2
    np.testing.assert_allclose(result["F2_hkl_errors"], expected_error)
    assert any(v["overlap"][0] for v in result["int_data"].values()) == (
        len(regions) > 2 or bool(np.any(signal * background))
    )


def _public_source(file, axis, calibrated, correct_polarization):
    source = _line(file, axis, False)
    rois = source["rois"]
    base = "croibg_p" if correct_polarization else "croibg"
    labels = ["polarization"] if correct_polarization else []
    if correct_polarization:
        for suffix in ("", "_errors"):
            rois.move("croibg" + suffix, base + suffix)
    for key in ("ctr_croibg", "ctr_croibg_errors"):
        del rois[key]
    for key in (base, base + "_errors"):
        rois[key].attrs["applied_corrections"] = np.array(
            labels, dtype=h5py.string_dtype()
        )
        rois[key].attrs.update(
            output_quantity="rocking_ctr_photon_curve",
            units="counts",
            scale_convention="detected_counts",
        )
    rois.attrs["default"] = base
    rois.attrs["pixel_correction_status"] = "applied" if labels else "not_applied"
    source.attrs.update(
        orgui_schema_version=4,
        structure_factor_input="rois/" + base,
        curve_algorithm="framewise_ctr_total_flux_v1",
    )
    n = source.create_group("normalization")
    n.attrs.update(
        status="applied",
        divisor_kind="photons" if calibrated else "relative_fluence",
        scale_convention="total_flux_calibrated"
        if calibrated
        else "total_flux_relative",
    )
    n["components"] = np.array(
        ["primary_monitor:monitor:integrated"], dtype=h5py.string_dtype()
    )
    c = 7.0
    rois["C_norm"] = source.parent.parent["auxillary/monitor"][:] * (
        c if calibrated else 1
    )
    rois["C_illumination"] = [0.65] * len(axis)
    source.create_group("illumination").attrs.update(
        status="applied", convention="total_flux_H"
    )
    if calibrated:
        scale = source.create_group("absolute_scale")
        for key, value in {
            "relative_to_photons": c,
            "horizontal_polarization_fraction": 0.85,
            "polarization_axis": 0.24,
            "assumed_external_transmission": 1.0,
            "assumed_detector_efficiency": 1.0,
            "assumed_in_plane_collection": 1.0,
        }.items():
            scale[key] = value
    for key, value in {
        "omega_pk": 4.0,
        "delta_pk": 10.0,
        "gamma_pk": 19.0,
        "chi_pk": 3.0,
        "phi_pk": 2.0,
    }.items():
        rois[key] = np.full(2, value)
    rois["HKL_pk"] = np.zeros((2, 3))
    return source


@pytest.mark.parametrize("axisname,polarized", [("th", True), ("mu", False)])
def test_public_rocking_reopened_quadrature_and_flux(
    tmp_path, monkeypatch, axisname, polarized
):
    axis = np.arange(10.0)
    monkeypatch.setattr(
        ConfigData, "from_gui", lambda _: SimpleNamespace(to_nxdict=lambda **_: {})
    )
    monkeypatch.setattr(logger_utils, "_LOGGING_CONTEXT", "cli")
    outputs = []
    for calibrated, valid, lorentz in (
        (False, True, True),
        (True, True, True),
        (True, False, True),
        (True, True, False),
    ):
        path = tmp_path / f"{calibrated}_{valid}_{lorentz}.h5"
        with h5py.File(path, "w") as file:
            source = _public_source(file, axis, calibrated, polarized)
            reader = _Reader(file, axis)
            reader._currentRoInfo["axisname"] = axisname
            reader._stored_detector = lambda _: object() if valid else None
            reader._rocking_acceptance = lambda det, *args, **kwargs: (
                (np.array([0.2, np.nan]), False) if det else (None, False)
            )
            reader.lorentzButton = SimpleNamespace(isChecked=lambda: lorentz)
            reader._refreshReductionCorrectionStatus = lambda: None
            reader.footprintAction = SimpleNamespace(currentData=lambda: "keep")
            reader.integrate()
            source_path = source.name
        with h5py.File(path) as file:
            source = file[source_path]
            result = source["measurement/static_rocking_scan"]
            prefix = ("p" if polarized else "") + ("q" if calibrated else "m") + "f"
            diagnostic = "croibg_" + prefix
            assert diagnostic in result["counters"]
            assert "raw_croibg" not in result["counters"]
            assert "cnts_" + prefix in result["counters/integrated/sig"]
            assert (
                result[result.attrs["signal"]].id
                == result["counters/" + result.attrs["signal"]].id
            )
            assert isinstance(
                result.get(result.attrs["signal"], getlink=True), h5py.HardLink
            )
            assert (
                result["illumination/C_illumination"].id
                == source["rois/C_illumination"].id
            )
            if not (valid and lorentz):
                assert (
                    "F2_hkl" not in result["counters"]
                    and "R_hkl" not in result["counters"]
                )
                if lorentz:
                    assert (
                        result["reduction"].attrs["structure_factor_unavailable"]
                        == "missing_detector_acceptance"
                    )
                continue
            f2, err = (
                result["counters/" + name][:] for name in ("F2_hkl", "F2_hkl_errors")
            )
            assert np.isfinite(f2[0]) and np.isnan(f2[1])
            outputs.append((f2, err))
            if calibrated:
                # Rotate the surface normal independently using scipy active rotations.
                from scipy.spatial.transform import Rotation

                a, g, d = np.deg2rad([1.0, 19.0, 10.0])
                normal = Rotation.from_euler(
                    "ZYX", [-4.0, 3.0, 2.0], degrees=True
                ).apply([0.0, 0.0, 1.0])
                sin_in = -normal @ [0.0, np.cos(a), -np.sin(a)]
                sin_out = normal @ [
                    np.sin(d) * np.cos(g),
                    np.cos(d) * np.cos(g),
                    np.sin(g),
                ]
                forward = result["absolute_scale/polarization_factor"][0]
                kf = Rotation.from_euler("x", a).apply(
                    [np.sin(d) * np.cos(g), np.cos(d) * np.cos(g), np.sin(g)]
                )
                pol = 0.24
                h = kf @ [np.sin(pol), 0.0, np.cos(pol)]
                v = kf @ [np.cos(pol), 0.0, -np.sin(pol)]
                np.testing.assert_allclose(
                    forward, 0.85 * (1 - h * h) + 0.15 * (1 - v * v)
                )
                attrs = result["counters/F2_hkl"].attrs
                assert result[attrs["fluence_calibration"]][()] == 7.0
                np.testing.assert_equal(
                    result[attrs["normalization_divisor"]][:],
                    7 * source.parent.parent["auxillary/monitor"][:],
                )
                factor = (forward if polarized else 1.0) / (7.0 * sin_in * sin_out)
                for key, expected in (
                    ("R_hkl", f2 * factor),
                    ("R_hkl_errors", err * abs(factor)),
                ):
                    np.testing.assert_allclose(result["counters/" + key][:], expected)
    np.testing.assert_allclose(outputs[0], outputs[1])


@pytest.mark.parametrize("sparse", [False, True])
def test_replaced_divisor_and_window_bounds_survive_source_edits(
    tmp_path, monkeypatch, sparse
):
    from orgui.app.integration_corrections import framewise_illumination_divisor
    from orgui.datautils.xrayutils.corrections.beamprofile import gaussian_profile

    axis = np.arange(10.0)
    profile = gaussian_profile(150e-6)
    incidence = np.tile(np.linspace(0.5, 1.7, len(axis)), (2, 1))
    expected = framewise_illumination_divisor(
        np.deg2rad(incidence),
        0.012,
        profile,
        horizontal_fraction=0.8,
    )[0]
    monkeypatch.setattr(
        ConfigData, "from_gui", lambda _: SimpleNamespace(to_nxdict=lambda **_: {})
    )
    monkeypatch.setattr(logger_utils, "_LOGGING_CONTEXT", "cli")
    path = tmp_path / "replace.h5"
    with h5py.File(path, "w") as file:
        source = _public_source(file, axis, False, False)
        source["rois/alpha"][:] = incidence
        if sparse:
            coverage = source.create_group("coverage")
            coverage.attrs["version"] = 1
            coverage["row_offsets"] = [0, 2, 3]
            coverage["frame_start"], coverage["frame_stop"] = [1, 7, 0], [4, 9, 9]
        reader = _Reader(file, axis)
        reader._stored_detector = lambda _: None
        reader._refreshReductionCorrectionStatus = lambda: None
        reader.footprintAction = SimpleNamespace(currentData=lambda: "apply")
        reader.integrationCorrection = SimpleNamespace(
            beamProfile=lambda: profile,
            sampleLength=lambda: 0.012,
            horizontalInterceptedFraction=lambda: 0.8,
            settings=lambda: {},
        )
        reader.integrate()
        source["integration/sig/from"][:] = 0.0
        del source["rois/C_illumination"]
        file.move("scan", "renamed")
    with h5py.File(path) as file:
        source = file["renamed/measurement/line"]
        result = source["measurement/static_rocking_scan"]
        effective = result["illumination/C_illumination"][:]
        if sparse:
            expected[:, [0, 4, 5, 6, 9]] = np.nan
        np.testing.assert_allclose(effective, expected)
        np.testing.assert_equal(result["counters/integrated/sig/from"][:], [1.0, 1.0])
        assert result["normalization/C_norm"].id == source["rois/C_norm"].id
        assert result["croibg_mf"].id == result["counters/croibg_mf"].id


@pytest.mark.parametrize(
    "case", ["remove_H", "reduction_Q", "no_signal", "missing_band"]
)
def test_incomplete_reductions_keep_only_defined_quantities(
    tmp_path, monkeypatch, case
):
    axis = np.arange(10.0)
    path = tmp_path / "partial.h5"
    monkeypatch.setattr(
        ConfigData, "from_gui", lambda _: SimpleNamespace(to_nxdict=lambda **_: {})
    )
    monkeypatch.setattr(logger_utils, "_LOGGING_CONTEXT", "cli")
    with h5py.File(path, "w") as file:
        source = _public_source(file, axis, False, False)
        if case == "no_signal":
            del source["integration/sig"]
        elif case == "missing_band":
            coverage = source.create_group("coverage")
            coverage.attrs["version"] = 1
            # Both rows cover the signal. Only the second covers the background.
            coverage["row_offsets"] = [0, 1, 2]
            coverage["frame_start"], coverage["frame_stop"] = [0, 0], [5, 10]
        elif case == "reduction_Q":
            source.attrs["curve_algorithm"] = "legacy_rocking_roi_v2"
            source["normalization"].attrs["status"] = "not_applied"
            source["illumination"].attrs["status"] = "not_applied"
            del source["rois/C_norm"], source["rois/C_illumination"]
        reader = _Reader(file, axis)
        reader._stored_detector = lambda _: object()
        reader._rocking_acceptance = lambda det, cols, x, *args, **kwargs: (
            np.ones_like(x),
            True,
        )
        reader._refreshReductionCorrectionStatus = lambda: None
        reader.footprintAction = SimpleNamespace(
            currentData=lambda: "remove" if case == "remove_H" else "keep"
        )
        reader.integrate()
        source_path = source.name
    with h5py.File(path) as file:
        source = file[source_path]
        result = source["measurement/static_rocking_scan"]
        if case == "missing_band":
            np.testing.assert_equal(
                result["reduction/windows_complete"][:], [False, True]
            )
            np.testing.assert_equal(np.isfinite(result["F2_hkl"][:]), [False, True])
            return
        assert "F2_hkl" not in result["counters"] and "R_hkl" not in result["counters"]
        if case == "no_signal":
            assert (
                result.attrs["structure_factor_unavailable_reason"]
                == "missing_signal_window"
            )
            return
        counter = result[result.attrs["signal"]]
        assert result.attrs["signal"] == "croibg_m"
        assert "illumination_metadata" not in counter.attrs
        divisor = result[counter.attrs["normalization_divisor"]]
        np.testing.assert_equal(
            divisor[:], source.parent.parent["auxillary/monitor"][:]
        )
        if case == "remove_H":
            assert "divisor_source" not in result["illumination"].attrs
            assert result["illumination"].attrs["action"] == "removed"
        else:
            assert "illumination" not in result
            assert (
                result["normalization"].attrs["divisor_kind"]
                == "legacy_counter_product"
            )


def test_failed_publication_restores_previous_reduction(tmp_path, monkeypatch):
    """A failure flushing the new public link leaves the previous default usable."""
    from orgui.app.rocking_counters import save_rocking_reduction

    with h5py.File(tmp_path / "failure.h5", "w") as file:
        source = file.create_group("scan/measurement/line")
        previous = source.create_group("measurement/previous")
        previous.parent.attrs["default"] = "previous"
        original_flush = h5py.File.flush

        def fail_on_publish(handle):
            if "measurement/new" in source:
                raise OSError("could not flush the public reduction")
            original_flush(handle)

        monkeypatch.setattr(h5py.File, "flush", fail_on_publish)
        with pytest.raises(OSError, match="public reduction"):
            save_rocking_reduction(None, source, "new", {"@orgui_schema_version": 4})
        assert list(previous.parent) == ["previous"]
        assert previous.parent.attrs["default"] == "previous"
        assert "_orgui_integration_work" not in file
