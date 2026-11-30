"""Counter naming and dispatch against independently constructed HDF5 results."""

from types import SimpleNamespace

import h5py
import numpy as np
import pytest

from orgui.app.config_data import curve_record_kind
from orgui.app.ctr_layout import counter_recipe, finalize_ctr_links, read_extraction
from orgui.app.database import _absolute_f2_source, _reflectivity_curve
from orgui.app.peak1Dintegr import RockingPeakIntegrator
from orgui.app.rocking_tiles import _CoveredCurveTile, _FrameRuns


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


@pytest.mark.parametrize("divisor", [[[2., 4., 3.]], [[2.], [4.]], [[2.]]])
def test_broadcast_illumination_on_row_tile_and_selected_frames(extraction, divisor):
    """A singleton divisor axis remains shared when selecting a later curve."""
    extraction["illumination"].attrs.update(status="applied", convention="total_flux_H")
    extraction["rois/C_illumination"] = divisor
    driver = SimpleNamespace(
        database=SimpleNamespace(nxfile=extraction.file),
        _currentRoInfo=dict(name=extraction.name, axis=np.arange(3), axisname="th"),
    )
    def read(**kw):
        return RockingPeakIntegrator.get_all_ro_curves(driver, **kw)

    expected = np.array([[-1., 1., 2.], [6., 4., 6.]]) / divisor
    np.testing.assert_allclose(read(idx=1)["croibg"], expected[1])
    np.testing.assert_allclose(read(rows=slice(1, 2))["croibg"], expected[1:2])
    runs = _FrameRuns(np.array([0, 2]), np.array([1, 3]), 3)
    compact = read(idx=1, frame_runs=runs)["croibg"]
    np.testing.assert_allclose(compact, expected[1, [0, 2]])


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


@pytest.mark.parametrize("shape_incidence", [None, 18.0])
def test_historical_stationary_plot_recovers_intercepted_photon_yield(
    tmp_path, shape_incidence
):
    """Reproduce the v3 writer's scale and vary the geometry independently."""
    from orgui.datautils.xrayutils.corrections.measurement import total_flux_prefactor

    with h5py.File(tmp_path / "legacy.h5", "w") as file:
        roi = file.create_group("scan/measurement/trajectory")
        roi["ctr_curve_v3/identity/scale_convention"] = "total_flux_calibrated"
        roi["ctr_curve_v3/profile/wavelength_angstrom"] = 1.4
        roi["ctr_curve_v3/profile/unitcell_area_angstrom2"] = 32.0
        angles = roi.create_group("sixc_angles")
        angles.attrs["unit"] = "deg"
        angles["alpha"] = [10.0] * 3
        angles["gamma"] = [20.0, 0.2, 2.0]
        angles["phi"] = [5.0, 0.0, 5.0]
        roi["configuration/orgui/refraction_index"] = 0.999995
        footprint = np.deg2rad(10.0 if shape_incidence is None else shape_incidence)
        if shape_incidence is not None:
            roi["ctr_curve_v3/profile/sample_incidence_rad"] = [footprint] * 3
        inverse_p = 1.25
        intercepted = np.array([1.0, 0.8, 1.0])
        # Legacy H = intercepted/sin(footprint); L = 1/abs(sin(crystal gamma)).
        scale = (inverse_p * np.sin(footprint) * np.sin(np.deg2rad(angles["gamma"][:]))
                 / (intercepted * total_flux_prefactor(1.4, 32.0)))
        roi["counters/Pfactor_croi"] = [inverse_p] * 3
        roi["counters/F2_hkl"] = (380.0 / 1000.0) * scale
        roi["counters/F2_hkl_errors"] = (20.0 / 1000.0) * scale
        actual = _reflectivity_curve(roi, _absolute_f2_source(roi))
        # The third exit lies below the tilted surface. The first two carry
        # the incident-channel count ratio and the original counting error.
        np.testing.assert_allclose(
            actual, [[0.38, 0.475, np.nan], [0.02, 0.025, np.nan]]
        )
