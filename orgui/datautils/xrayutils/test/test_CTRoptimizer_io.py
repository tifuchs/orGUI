"""Crystal and optimizer fit companions for optical reflectivity."""

import hashlib
import os
import shutil
import json
import warnings

import h5py
import numpy as np
import pytest
from numpy.testing import assert_allclose

from .. import CTRplotutil, CTRresolution
from ..CTRcalc import SXRDCrystal
from ..CTRopt import CTROptimizer
from .test_CTRdissolution import _flat
from .test_CTRmixed_fit import _resolutions, _rod
from .test_CTRopt_dwba import _ctr


def _cap_model():
    crystal = _flat(3)
    cap = crystal.dwba.profile.add_layer(
        "cap", anchor=("flat", "top"), material="flat", offset=2.0,
        thickness=4.0, electron_density=0.15, roughness=0.4,
    )
    cap.addFitParameter("offset", limits=(0.0, 30.0))
    cap.addFitParameter("roughness", limits=(0.0, 2.0))
    return crystal, cap


def test_unset_and_fitted_parameters_together(tmp_path):
    """Preserve the current basis when the reference differs, including deltas."""
    crystal, cap = _cap_model()
    crystal.addWeightParameter(["flat"], [1.0], initial=-0.2)
    cell = crystal.uc_bulk
    cell.addFitParameter(([0], "x"), name="bulk x")
    cell.addRelParameter(([0], "y"), factors=[1.0], name="bulk y")
    cell.basis[0, 1:3] = [0.15, 0.21]
    cap.basis[cap.parameterLookup["offset"]] = 3.25
    cap.addRelParameter("thickness", factors=1.0)
    fitted = cap.parameters["absolute"][1]
    fitted.value, fitted.error = 0.7, 0.03
    crystal.toFile(tmp_path / "start.xtal", fit_settings=True)
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        loaded = SXRDCrystal.fromFile(tmp_path / "start")
    assert_allclose(loaded.weights, crystal.weights)
    assert np.isnan(loaded.werrors[0])
    assert_allclose(loaded.uc_bulk.basis, cell.basis)
    assert_allclose(loaded.uc_bulk.getInitialParameters(), cell.getInitialParameters())
    assert np.isnan(loaded.uc_bulk.errors[0, 1:3]).all()
    layer = loaded.dwba.profile.modifiers["cap"]
    assert_allclose(layer.getInitialParameters(), [3.25, 0.7, 0.0])
    assert layer.parameters["absolute"][0].value is None
    assert np.isnan(layer.errors[layer.parameterLookup["offset"]])
    assert layer.errors[layer.parameterLookup["roughness"]] == 0.03


def test_dwba_optimizer_round_trip(tmp_path):
    """A fresh file import gets a new rod ID but the same objective and bounds."""
    crystal, _ = _cap_model()
    rod = _ctr(crystal, records=False)
    data = tmp_path / "specular.dat"
    np.savetxt(data, np.column_stack((rod.harr, rod.karr, rod.l, rod.sfI, rod.err)),
               header="orgui_ctr_schema: 2\ncolumns: H K L R err\n"
                      "quantity: reflectivity\ns_fraction: 1\noutgoing: s")

    def _read():
        return CTRplotutil.CTRCollection.fromCTRFile(
            data, scan_geometry=rod.scan_geometry
        )

    opt = CTROptimizer(crystal, _read(), scale_policy={"R": "scaled"})
    opt.set_dwba(True, bulk_attenuation=0.03)
    opt.add_linear_constraint(
        "nonpenetration", {"cap offset": 1.0, "cap roughness": -2.5}, lower=0.0
    )
    opt.fit_resolution(
        CTRresolution.GaussianResolution(0.01), [0, 0, 0], [0.05, 0.01, 0.01],
        calculation="convolve", gaussian_cutoff=None, cache_entries=20,
    )
    opt.prepareFit()
    opt.set_parameters([0.015, 0, 0, 2.7, 0.6])
    opt.set_errors([0.001, 0.002, 0.003, 0.2, 0.04])
    expected = opt.flat_prediction()
    chi2 = opt.weighted_residues2().sum()
    folder = tmp_path / "fits"
    folder.mkdir()
    path = folder / "result.xpr"
    opt.toFile(path)
    with h5py.File(path.with_suffix(".h5")) as h5:
        record = json.loads(h5["ctr_optimizer/settings"].asstr()[()])["data"][0]
        assert record["path"] == "../specular.dat"
        assert record["sha256"] == hashlib.sha256(data.read_bytes()).hexdigest()
    loaded = CTROptimizer.fromFile(path.with_suffix(""), _read())
    assert loaded.get_dwba() == opt.get_dwba()
    assert loaded.get_scale_policy() == opt.get_scale_policy()
    assert loaded.fitparnames == opt.fitparnames
    assert loaded.resolution == opt.resolution
    assert loaded.resolution_calculation == "convolve"
    assert loaded._gaussian_cutoff is None
    assert_allclose(loaded.get_parameters(), opt.get_parameters())
    assert_allclose(loaded.get_bounds(), opt.get_bounds())
    assert_allclose(loaded.model.getFitErrors(), opt.model.getFitErrors())
    assert_allclose(loaded.resolution_errors, opt.resolution_errors)
    assert_allclose(loaded.get_inequalconstraints(), [2.5 * 0.6 - 2.7])
    assert_allclose(loaded.flat_prediction(), expected, rtol=1e-10)
    assert_allclose(loaded.weighted_residues2().sum(), chi2, rtol=1e-10)
    data.write_bytes(data.read_bytes() + b"\n")
    with pytest.raises(ValueError, match="hash mismatch"):
        CTROptimizer.fromFile(path, _read())


def test_xrr_callable_and_model_overwrite(tmp_path):
    """Only explicit optimizer loading needs a callable's implementation."""
    crystal, _ = _cap_model()
    rods = CTRplotutil.CTRCollection([_ctr(crystal, records=False)])
    opt = CTROptimizer(crystal, rods, calculation="xrr")
    opt.set_scale_policy(rods[0].ctr_id, "scaled")
    opt.set_resolution(CTRresolution.BoxResolution(0.002), quadrature_order=5)

    def _offset(values):
        return values["cap offset"]

    opt.add_constraint("positive", ["cap offset"], _offset, lower=0)
    opt.prepareFit()
    base = tmp_path / "optical"
    opt.toFile(base)
    plain = SXRDCrystal.fromFile(base)
    assert_allclose(plain.getInitialParameters(), opt.get_parameters())
    with pytest.raises(ValueError, match="Missing function.*positive"):
        CTROptimizer.fromFile(base, rods)
    fresh = CTRplotutil.CTRCollection([_ctr(crystal, records=False)])
    loaded = CTROptimizer.fromFile(base, fresh, functions={"positive": _offset})
    assert loaded.get_scale_policy(fresh[0].ctr_id) == "scaled"
    assert loaded._quadrature_order == 5
    assert_allclose(loaded.flat_prediction(), opt.flat_prediction(), rtol=1e-10)
    assert_allclose(loaded.get_inequalconstraints(), opt.get_inequalconstraints())
    with h5py.File(base.with_suffix(".h5"), "a") as h5:
        h5["unrelated"] = 42
    plain.toFile(base.with_suffix(".xtal"), fit_settings=True)
    with h5py.File(base.with_suffix(".h5")) as h5:
        assert h5["unrelated"][()] == 42
        assert "ctr_optimizer" not in h5
    with pytest.raises(ValueError, match="optimizer settings"):
        CTROptimizer.fromFile(base, rods)


def test_kinematic_resolution_grid_and_measurement_validation(tmp_path):
    """Rebind source nodes by measured rod and reject changed observations."""
    rod = _rod()
    rods = CTRplotutil.CTRCollection([rod])
    opt = CTROptimizer(_flat(3), rods)
    opt.set_resolution(_resolutions(), "convolve", grid={rod.ctr_id: [0.1, 0.6]})
    opt.prepareFit()
    path = tmp_path / "mapped.xtal"
    opt.toFile(path)
    fresh = CTRplotutil.CTRCollection([_rod()])
    loaded = CTROptimizer.fromFile(path, fresh)
    assert loaded.resolution == opt.resolution
    assert_allclose(loaded.flat_prediction(), opt.flat_prediction(), rtol=1e-10)
    fresh[0].sfI[1] += 1
    with pytest.raises(ValueError, match="measurements differ"):
        CTROptimizer.fromFile(path, fresh)


@pytest.mark.parametrize("from_file", [True, False])
def test_anarod_reference_survives_resave(tmp_path, from_file):
    """Keep the original file hash even when reloading with in-memory data."""
    data = tmp_path / "legacy.dat"
    table = np.array([[1, 0, 0.21, 1.3, 0.1], [1, 0, 0.52, 1.6, 0.2]])
    np.savetxt(data, table, header="h k l F err")
    digest = hashlib.sha256(data.read_bytes()).hexdigest()
    rods = CTRplotutil.CTRCollection.fromANAROD(data if from_file else table)
    if from_file:
        data.write_bytes(b"replaced after import")
    original = CTROptimizer(_flat(3), rods)
    original.toFile(tmp_path / "first", data_file=None if from_file else data)
    fresh = CTRplotutil.CTRCollection.fromANAROD(table)
    loaded = CTROptimizer.fromFile(tmp_path / "first", fresh)
    folder = tmp_path / "derived"
    folder.mkdir()
    loaded.toFile(folder / "second")
    with h5py.File(folder / "second.h5") as h5:
        record = json.loads(h5["ctr_optimizer/settings"].asstr()[()])["data"][0]
        assert record["path"] == "../legacy.dat"
        assert record["sha256"] == digest


def test_derived_companion_remembers_input_at_load(tmp_path):
    """Overwriting the parent later must not change its recorded hashes."""
    crystal, _ = _cap_model()
    path = tmp_path / "parent.xtal"
    crystal.toFile(path, fit_settings=True)
    expected = {
        "path": "parent.xtal",
        "name": "parent.xtal",
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "companion_sha256": hashlib.sha256(
            path.with_suffix(".h5").read_bytes()
        ).hexdigest(),
    }
    loaded = SXRDCrystal.fromFile(path.with_suffix(""))
    loaded.clearParameters()
    path.write_text("changed")
    path.with_suffix(".h5").write_bytes(b"changed")
    loaded.toFile(tmp_path / "derived.xtal", fit_settings=True)
    with h5py.File(tmp_path / "derived.h5") as h5:
        assert json.loads(h5["ctr_model_fit"].attrs["source"]) == expected


def _saved_fit(root):
    """A DWBA cap fit with its data in root/data and its companion in root/fits."""
    crystal, _ = _cap_model()
    rod = _ctr(crystal, records=False)
    (root / "data").mkdir(parents=True)
    data = root / "data" / "specular.dat"
    np.savetxt(data, np.column_stack((rod.harr, rod.karr, rod.l, rod.sfI, rod.err)),
               header="orgui_ctr_schema: 2\ncolumns: H K L R err\n"
                      "quantity: reflectivity\ns_fraction: 1\noutgoing: s")
    (root / "fits").mkdir()
    crystal.toFile(root / "fits" / "parent.xtal", fit_settings=True)
    parent = SXRDCrystal.fromFile(root / "fits" / "parent")   # records a source

    def read(base=root):
        return CTRplotutil.CTRCollection.fromCTRFile(
            base / "data" / "specular.dat", scan_geometry=rod.scan_geometry
        )

    opt = CTROptimizer(parent, read(), scale_policy={"R": "scaled"})
    opt.set_dwba(True)
    opt.add_linear_constraint(
        "nonpenetration", {"cap offset": 1.0, "cap roughness": -2.5}, lower=0.0
    )
    opt.prepareFit()
    opt.set_parameters([2.7, 0.6])
    opt.toFile(root / "fits" / "result.xpr")
    return opt, read


def _companion_text(h5file):
    """All attributes and string datasets of a companion, for path checks."""
    out = []
    with h5py.File(h5file) as h5:
        def visit(name, obj):
            out.extend(str(v) for v in obj.attrs.values())
            if isinstance(obj, h5py.Dataset) and obj.dtype.kind in "OS":
                out.append(obj.asstr()[()])
        h5.visititems(visit)
    return "\n".join(out)


def test_companion_paths_are_relative_and_survive_a_move(tmp_path):
    """Moving the project folder keeps data and source references valid."""
    old = tmp_path / "drive_a" / "project"
    opt, read = _saved_fit(old)
    chi2 = opt.weighted_residues2().sum()
    text = _companion_text(old / "fits" / "result.h5")
    assert str(tmp_path) not in text
    assert str(tmp_path).replace(os.sep, "/") not in text
    with h5py.File(old / "fits" / "result.h5") as h5:
        record = json.loads(h5["ctr_optimizer/settings"].asstr()[()])["data"][0]
        source = json.loads(h5["ctr_model_fit"].attrs["source"])
    assert record["path"] == "../data/specular.dat"
    assert record["name"] == "specular.dat"
    assert source["path"] == "parent.xtal" and source["name"] == "parent.xtal"

    new = tmp_path / "drive_b" / "moved"
    shutil.copytree(old, new)
    shutil.rmtree(old)
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        loaded = CTROptimizer.fromFile(new / "fits" / "result", read(new))
    assert_allclose(loaded.weighted_residues2().sum(), chi2, rtol=1e-12)
    assert loaded.get_inequalconstraints() is not None
    # In-memory data: provenance resolves relative to the moved companion.
    plain = CTRplotutil.CTRCollection.fromANAROD(
        np.column_stack([read(new)[0].harr, read(new)[0].karr, read(new)[0].l,
                         read(new)[0].sfI, read(new)[0].err]),
        reduction=read(new)[0].reduction, scan_geometry=read(new)[0].scan_geometry,
    )
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        again = CTROptimizer.fromFile(new / "fits" / "result", plain)
    again.toFile(new / "fits" / "second.xpr")
    with h5py.File(new / "fits" / "second.h5") as h5:
        record = json.loads(h5["ctr_optimizer/settings"].asstr()[()])["data"][0]
    assert record["path"] == "../data/specular.dat"
    assert str(tmp_path) not in _companion_text(new / "fits" / "second.h5")


def test_missing_or_legacy_absolute_data_path_does_not_fail(tmp_path):
    """Read legacy absolute records and warn, not fail, for a missing file."""
    root = tmp_path / "p"
    opt, read = _saved_fit(root)
    table = read()[0]
    plain = CTRplotutil.CTRCollection.fromANAROD(
        np.column_stack([table.harr, table.karr, table.l, table.sfI, table.err]),
        reduction=table.reduction, scan_geometry=table.scan_geometry,
    )
    companion = root / "fits" / "result.h5"
    with h5py.File(companion, "a") as h5:
        settings = json.loads(h5["ctr_optimizer/settings"].asstr()[()])
        settings["data"][0]["path"] = (root / "data" / "specular.dat").as_posix()
        del h5["ctr_optimizer/settings"]
        h5["ctr_optimizer"].create_dataset(
            "settings", data=json.dumps(settings), dtype=h5py.string_dtype("utf-8"))
    loaded = CTROptimizer.fromFile(root / "fits" / "result", plain)   # legacy: read
    loaded.toFile(root / "fits" / "resaved.xpr")                       # rewritten
    with h5py.File(root / "fits" / "resaved.h5") as h5:
        record = json.loads(h5["ctr_optimizer/settings"].asstr()[()])["data"][0]
    assert record["path"] == "../data/specular.dat"
    (root / "data" / "specular.dat").unlink()
    with pytest.warns(UserWarning, match="not found"):
        CTROptimizer.fromFile(root / "fits" / "resaved", plain)


def test_cross_drive_reference_keeps_name_and_hash_only(tmp_path, monkeypatch):
    """Without a relative path no absolute path is written; a warning is given."""
    root = tmp_path / "x"
    from .. import CTRutil

    def no_relpath(path, start=None):
        raise ValueError("path is on mount 'D:', start on mount 'C:'")

    with monkeypatch.context() as m:
        m.setattr(CTRutil.os.path, "relpath", no_relpath)
        with pytest.warns(UserWarning, match="drive"):
            opt, read = _saved_fit(root)
    companion = root / "fits" / "result.h5"
    with h5py.File(companion) as h5:
        record = json.loads(h5["ctr_optimizer/settings"].asstr()[()])["data"][0]
        source = json.loads(h5["ctr_model_fit"].attrs["source"])
    assert "path" not in record and record["name"] == "specular.dat"
    assert record["sha256"] == hashlib.sha256(
        (root / "data" / "specular.dat").read_bytes()).hexdigest()
    assert "path" not in source and source["name"] == "parent.xtal"
    assert str(tmp_path) not in _companion_text(companion)
    loaded = CTROptimizer.fromFile(root / "fits" / "result", read())
    assert_allclose(loaded.weighted_residues2().sum(),
                    opt.weighted_residues2().sum(), rtol=1e-12)
