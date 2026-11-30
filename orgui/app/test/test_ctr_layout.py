"""Counter naming and dispatch against independently constructed HDF5 results."""

from types import SimpleNamespace

import h5py
import numpy as np
import pytest

from orgui.app.config_data import curve_record_kind
from orgui.app.ctr_layout import counter_recipe, finalize_ctr_links, read_extraction
from orgui.app.database import _absolute_f2_source, _reflectivity_curve
from orgui.app.peak1Dintegr import RockingPeakIntegrator
from orgui.app.rocking_tiles import _CoveredCurveTile


@pytest.fixture
def extraction(tmp_path):
    with h5py.File(tmp_path / "reader.h5", "w") as file:
        group = file.create_group("scan/measurement/line")
        group.attrs.update(
            orgui_schema_version=4,
            curve_algorithm="framewise_ctr_total_flux_v1",
            structure_factor_input="rois/croibg_p",
        )
        rois = group.create_group("rois")
        rois.attrs.update(
            NX_class="NXdata",
            pixel_correction_status="applied",
            default="croibg_p",
            signal="croibg_p",
        )
        rois["croibg_p"] = [[-2.0, 4.0, 6.0], [12.0, 16.0, 18.0]]
        rois["croibg_p_errors"] = [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]]
        for key in ("croibg_p", "croibg_p_errors"):
            rois[key].attrs.update(
                applied_corrections=["polarization"],
                units="counts",
                output_quantity="rocking_ctr_photon_curve",
                scale_convention="pre_division",
            )
        rois["C_norm"] = [2.0, 4.0, 3.0]
        rois["alpha"] = [[1.0, 2.0, 3.0], [2.0, 3.0, 4.0]]
        normalization = group.create_group("normalization")
        normalization.attrs.update(
            status="applied",
            divisor_kind="relative_fluence",
            scale_convention="total_flux_relative_incomplete",
        )
        normalization["components"] = ["exposure"]
        group.create_group("illumination").attrs["status"] = "not_applied"
        yield group


def test_preview_uses_version_and_source_path(extraction):
    driver = SimpleNamespace(
        database=SimpleNamespace(nxfile=extraction.file),
        _currentRoInfo={
            "name": extraction.name,
            "axis": np.arange(3),
            "axisname": "th",
        },
    )
    assert curve_record_kind(extraction) == "versioned"
    result = RockingPeakIntegrator.get_all_ro_curves(driver, 0)
    np.testing.assert_allclose(result["croibg"], [-1, 1, 2])
    np.testing.assert_allclose(result["croibg_errors"], [0.5, 0.5, 1])
    record = read_extraction(extraction)
    tile = _CoveredCurveTile(
        np.array([0, 1, 2]), np.array([1, 0]), np.array([3, 1]), range(2), 3
    )
    np.testing.assert_allclose(tile.read(record.base_croibg_variance), [4, 9, 16])
    np.testing.assert_allclose(tile.read(record.alpha), np.deg2rad([2, 3, 2]))


@pytest.mark.parametrize(
    "problem",
    [
        "unknown_version",
        "old_path",
        "no_error",
        "no_divisor",
        "wrong_algorithm",
        "wrong_metadata",
    ],
)
def test_declared_schema_never_falls_back(extraction, problem):
    extraction["rois/croibg"] = np.ones((2, 3))
    if problem == "unknown_version":
        extraction.attrs["orgui_schema_version"] = 65535
    elif problem == "old_path":
        extraction.attrs["structure_factor_input"] = "ctr_curve_v3/base/croibg"
    elif problem == "no_error":
        del extraction["rois/croibg_p_errors"]
    elif problem == "no_divisor":
        del extraction["rois/C_norm"]
    elif problem == "wrong_algorithm":
        extraction.attrs["curve_algorithm"] = "unknown"
    else:
        extraction["rois/croibg_p_errors"].attrs["applied_corrections"] = ["monitor"]
    with pytest.raises(ValueError):
        RockingPeakIntegrator._storedCurveCorrectionRecord(extraction)


def test_nxdata_links_survive_result_move_and_config_replacement(extraction):
    roi = extraction
    roi["rois/axis"] = h5py.SoftLink("alpha")
    beam = "configuration/orgui/integration_corrections/beam_shape"
    applied = "illumination/beam_profile/profile_positions"
    roi[applied] = [0.1, 0.2]
    roi[beam + "/profile_positions"] = [0.1, 0.2]
    finalize_ctr_links(roi)
    assert roi[applied].id == roi[beam + "/profile_positions"].id
    del roi["configuration"]
    np.testing.assert_array_equal(roi[applied][()], [0.1, 0.2])
    del roi["rois/alpha"]
    roi.file.move(roi.name, "/renamed")
    assert isinstance(roi.get("rois/axis", getlink=True), h5py.HardLink)
    np.testing.assert_array_equal(roi["rois/axis"][0], [1.0, 2.0, 3.0])


def test_relative_f2_alone_does_not_enable_absolute_plot(extraction):
    extraction["counters/F2_hkl"] = [10.0, 20.0]
    assert _absolute_f2_source(extraction) is None
    extraction["counters/R_hkl"] = [1e-5, -2e-5]
    extraction["counters/R_hkl_errors"] = [1e-6, 3e-6]
    source = _absolute_f2_source(extraction)
    assert source == extraction
    values, errors = _reflectivity_curve(extraction, source)
    np.testing.assert_array_equal(values, [1e-5, -2e-5])
    np.testing.assert_array_equal(errors, [1e-6, 3e-6])


@pytest.mark.parametrize(
    ("calibrated", "source", "suffix"),
    [
        (False, None, ""),
        (False, "monitor", "m"),
        (False, "exposure", "e"),
        (True, "monitor", "q"),
        (True, "exposure", "q"),
    ],
)
def test_counter_name_matches_operations(calibrated, source, suffix):
    name, labels = counter_recipe(
        polarization=True,
        solid_angle=True,
        normalization=source,
        calibrated=calibrated,
        footprint=True,
        acceptance=True,
    )
    assert name == "croibg_ps" + suffix + "fa"
    assert labels == [
        "polarization",
        "solid_angle",
        *([source] if source else []),
        "footprint",
        "out_of_plane_acceptance",
    ]


def test_historical_absolute_plot_uses_oriented_surface(tmp_path):
    """Check an electron-squared v3 result against independent surface projections."""
    from orgui.datautils.xrayutils.corrections.measurement import total_flux_prefactor

    with h5py.File(tmp_path / "legacy.h5", "w") as file:
        roi = file.create_group("scan/measurement/trajectory")
        roi["ctr_curve_v3/identity/scale_convention"] = "total_flux_calibrated"
        roi["ctr_curve_v3/profile/wavelength_angstrom"] = 1.4
        roi["ctr_curve_v3/profile/unitcell_area_angstrom2"] = 32.0
        angles = roi.create_group("sixc_angles")
        angles.attrs["unit"] = "deg"
        for key, angle in dict(alpha=15.0, gamma=20.0, delta=35.0, chi=10.0).items():
            angles[key] = [angle]
        roi["counters/Pfactor_croi"] = [1.25]
        roi["counters/F2_hkl"] = [2.5e4]
        roi["counters/F2_hkl_errors"] = [14.0]
        # At omega=phi=0, rotate the surface normal about instrument y.
        alpha, gamma, delta, chi = np.deg2rad([15.0, 20.0, 35.0, 10.0])
        normal = np.array([np.sin(chi), 0.0, np.cos(chi)])
        incident = np.array([0.0, np.cos(alpha), -np.sin(alpha)])
        outgoing = np.array(
            [
                np.sin(delta) * np.cos(gamma),
                np.cos(delta) * np.cos(gamma),
                np.sin(gamma),
            ]
        )
        scale = total_flux_prefactor(1.4, 32.0) / (
            1.25 * (-incident @ normal) * (outgoing @ normal)
        )
        actual = _reflectivity_curve(roi, _absolute_f2_source(roi))
        np.testing.assert_allclose(actual, [[2.5e4 * scale], [14.0 * scale]])
