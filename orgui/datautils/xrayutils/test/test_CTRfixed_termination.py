"""Structural film endpoints, legacy replay and native optical invariants."""

import copy
import json
import pickle

import numpy as np
import pytest

from ..CTRcalc import SXRDCrystal
from ..CTRfilm import Film, FiniteFilmBoundary, PoissonSurface, SkellamSurface
from .test_CTRmultilayer import _crystal, _hkl, _parts
from .test_CTRmultilayer_transitions import _models


def _single(endpoint=None):
    bulk, (interface, film) = _parts(widths=(40,))
    interface.basis[1:] = [-.5000001, 0., .03]
    interface.basis_0[:] = interface.basis
    if endpoint is not None:
        film = Film(film.unitcell, name=film.name, endpoint_layers=endpoint)
    model = SXRDCrystal.from_stack(bulk, [interface, film])
    model.setEnergy(18000.)
    return model


def test_threshold_and_replay():
    """Only the legacy policy changes termination at a half-layer threshold."""
    legacy = _single()
    old = legacy.F(*_hkl())
    count = legacy["film_0"]._layers_to_create
    legacy["interface_0"].basis[1] = -.4999999
    assert np.max(abs(legacy.F(*_hkl()) - old)) > 1
    assert legacy["film_0"]._layers_to_create == count + 1

    model = _single(39)
    np.testing.assert_array_equal(model.F(*_hkl()), old)
    model["interface_0"].addFitParameter(["S"], limits=(-1., 1.))
    for eps in (1e-5, 1e-7):
        results = []
        for sign in (1, -1):
            model.setParameters([-.5 + sign * eps])
            results.append(model.F(*_hkl()))
            assert model["film_0"]._layers_to_create == count
        delta = np.max(abs(results[0] - results[1]))
        if eps == 1e-5:
            coarse = delta
        else:
            assert 0 < delta <= .02 * coarse + 2e-8


def test_migration_and_support_changes():
    """Count zero-weight support slots and preserve renamed cyclic transitions."""
    _, model = _models(widths=(50, 51), positions=(.1, .3, .8),
                       shift=(.5, .25, 1.), skew=.8)
    rows = model.preview_fixed_terminations()
    assert [r["endpoint_layers"] for r in rows] == [52, 53]
    fixed = model.with_fixed_terminations()
    assert model["film_0"].endpoint_layers is None
    for trial in (fixed, pickle.loads(pickle.dumps(fixed)),
                  SXRDCrystal.fromStr(fixed.toStr())):
        np.testing.assert_allclose(trial.F(*_hkl()), model.F(*_hkl()), atol=1e-11)
        np.testing.assert_allclose(trial.optical_profile(), model.optical_profile())
        last = trial["film_0"].end_layer_number
        counts = set()
        for skew in (.8, -.8, .3, .8):
            trial["interface_0"].basis[1] = skew
            trial.apply_stacking()
            assert trial["film_0"].end_layer_number == last
            counts.add(trial["film_0"]._layers_to_create)
        assert len(counts) > 1


@pytest.mark.parametrize("bad", [-1, 1.5, np.inf, True, "40"])
def test_invalid_endpoint(bad):
    """Endpoints are nonnegative structural integers."""
    with pytest.raises(ValueError, match="endpoint"):
        _single(bad)


def test_support_and_parameter_guards():
    """An endpoint is separate from continuous width and requires its interface."""
    k = _single().preview_fixed_terminations()[0]["support_end"]
    model = _single(k)
    film = model["film_0"]
    assert film._layers_to_create == 0
    assert film.height_absolute == film.below_H
    with pytest.raises(ValueError, match="support"):
        _single(k - 1)
    with pytest.raises(ValueError, match="endpoint"):
        film.addFitParameter(["W"])
    with pytest.raises(ValueError, match="endpoint"):
        film.addRelParameter([0], [1.])
    with pytest.raises(ValueError, match="endpoint"):
        Film(film.unitcell, width_layers=40, endpoint_layers=40)
    with pytest.raises(ValueError, match="interface"):
        SXRDCrystal(model.uc_bulk, film).apply_stacking()


@pytest.mark.parametrize("ext", [".xtal", ".xpr"])
def test_versioned_companion_and_historical_replay(tmp_path, ext):
    """The live fit defines K. The starting vector can select a different K."""
    h5py = pytest.importorskip("h5py")
    legacy = _single()
    legacy["interface_0"].addRelParameter(["S"], [1.], limits=(-.1, .1))
    legacy["film_0"].addFitParameter(["W"], limits=(30., 50.))
    legacy.setParameters([.05, 40.25])
    legacy.setFitErrors([.01, .2])
    original = tmp_path / ("old" + ext)
    legacy.toFile(original, fit_settings=True)
    source = SXRDCrystal.fromFile(original, fit_settings=True)
    row, = source.preview_fixed_terminations()
    assert row["width_layers"] == 40.25
    assert row["endpoint_layers"] == 40
    assert row["width_parameters"] == ("film_0 W",)
    with pytest.raises(ValueError, match="width parameters"):
        source.with_fixed_terminations()
    fixed = source.with_fixed_terminations(drop_width_parameters=True)
    np.testing.assert_array_equal(source.F(*_hkl()), fixed.F(*_hkl()))
    assert fixed.fitparnames == ["interface_0 S_r"]
    with pytest.raises(ValueError, match="basename"):
        fixed.toFile(original, fit_settings=True)
    source.setParameters([0., 40.])
    assert source.preview_fixed_terminations()[0]["endpoint_layers"] == 39
    assert source["film_0"].endpoint_layers is None
    fixed.setFitErrors([.015])
    path = tmp_path / ("fixed" + ext)
    companion = path.with_suffix(".h5")
    with h5py.File(companion, "w") as h5:
        h5["unrelated"] = 123
    fixed.toFile(path, fit_settings=True)
    for name in (path.with_suffix(""), path):
        loaded = SXRDCrystal.fromFile(name, fit_settings=True)
        assert loaded.fitparnames == fixed.fitparnames
        np.testing.assert_allclose(loaded.getInitialParameters(), [.05])
        np.testing.assert_allclose(loaded.getFitErrors(), [.015])
        np.testing.assert_array_equal(loaded.F(*_hkl()), fixed.F(*_hkl()))
    assert SXRDCrystal.fromFile(path)["film_0"].endpoint_layers == 40
    with h5py.File(companion, "r+") as h5:
        assert h5["unrelated"][()] == 123
        group = h5["ctr_model_fit"]
        assert group.attrs["version"] == group.attrs["model_version"] == 2
        state = json.loads(group["parameters"].asstr()[()])
        assert state["film_terminations"] == {"film_0": 40}
        group.attrs["version"] = 1
    with pytest.raises(ValueError, match="unsupported"):
        SXRDCrystal.fromFile(path.with_suffix(""))
    with h5py.File(companion, "r+") as h5:
        h5["ctr_model_fit"].attrs["version"] = 2
    path.write_bytes(path.read_bytes() + b"\n")
    with pytest.raises(ValueError, match="Stale"):
        SXRDCrystal.fromFile(path, fit_settings=True)
    with h5py.File(companion, "r+") as h5:
        del h5["ctr_model_fit"]
    with pytest.raises(ValueError, match="Missing versioned"):
        SXRDCrystal.fromFile(path.with_suffix(""))


def test_interrupted_save_and_same_stem(tmp_path, monkeypatch):
    """Keep the last good model and unrelated HDF5 data on a failed replace."""
    import os

    pytest.importorskip("h5py")
    path = tmp_path / "pair.xtal"
    original = _single(39)
    original.toFile(path, fit_settings=True)
    with pytest.raises(ValueError, match="basenames"):
        original.toFile(path.with_suffix(".xpr"), fit_settings=True)
    replace = os.replace

    def _fail_text(src, dest):
        if dest == path:
            raise OSError("interrupted")
        replace(src, dest)

    monkeypatch.setattr(os, "replace", _fail_text)
    with pytest.raises(OSError, match="interrupted"):
        _single(40).toFile(path, fit_settings=True)
    assert SXRDCrystal.fromFile(path, fit_settings=True)["film_0"].endpoint_layers == 39


@pytest.mark.parametrize("version", [2, 3])
def test_mixed_policies_and_invalid_records(version):
    """Versions 2 and 3 preserve fixed and nominal film terminations."""
    bulk, parts = _parts(widths=(40, 36))
    if version == 3:
        bulk.define_sublattices({"all_sites": list(range(len(bulk.basis)))})
    parts[1] = Film(parts[1].unitcell, name="film_0", endpoint_layers=40)
    source = SXRDCrystal.from_stack(bulk, parts)
    source.setEnergy(18000.)
    text = source.toStr()
    assert f'"version": {version}' in text
    assert "fixed 40" in text
    assert "nominal 36" in text
    model = SXRDCrystal.fromStr(text)
    assert model["film_0"].endpoint_layers == 40
    assert model["film_1"].endpoint_layers is None
    assert model["film_1"].basis[0] == 36
    np.testing.assert_array_equal(model.F(*_hkl()), source.F(*_hkl()))
    for invalid in ("fixed 2.5", "fixed -1", "unknown 40", "fixed 40\nfixed 41",
                    "fixed 40\nWidth/layers\n37", "40", ""):
        with pytest.raises(ValueError):
            SXRDCrystal.fromStr(text.replace("fixed 40", invalid))
    state = model.parametersToDict()
    state["unitcells"]["film_0"]["endpoint_layers"] += 1
    with pytest.raises(ValueError, match="endpoint"):
        model.parametersFromDict(state)


@pytest.mark.parametrize("version", [1, 4])
def test_incompatible_versions_reject_fixed_films(version):
    """Reject fixed films under legacy or unsupported model versions."""
    text = _single(40).toStr()
    assert '"version": 2' in text
    with pytest.raises(ValueError, match="version"):
        SXRDCrystal.fromStr(text.replace('"version": 2', f'"version": {version}'))


@pytest.mark.parametrize("cls", [PoissonSurface, SkellamSurface])
def test_finite_dissolution_and_optics(cls):
    """Converted two-film stacks preserve inventory and coherent optical fields."""
    bulk, parts = _parts(widths=(40, 36))
    parts[0].basis[1] = parts[0].basis_0[1] = -.8
    parts[2].basis[1] = parts[2].basis_0[1] = .8
    surface = cls(copy.deepcopy(parts[-1].unitcell), name="surface",
                  boundary=FiniteFilmBoundary())
    surface.basis[:] = surface.basis_0[:] = (
        [-38.2, .35, .1] if cls is PoissonSurface else [1., .2, .7, -40.]
    )
    model = SXRDCrystal(bulk, *parts, surface, stacking=np.arange(5))
    model.setEnergy(18000.)
    converted = SXRDCrystal.fromStr(model.with_fixed_terminations().toStr())
    a, b = model._surface_state_plan(), converted._surface_state_plan()
    assert a.minimum == b.minimum
    for index in (0, -36, -40, a.minimum):
        left, right = a.state(index), b.state(index)
        assert left.inventory == right.inventory
        assert left.front_height_A == right.front_height_A
        np.testing.assert_array_equal(left.crystal.F(*_hkl()), right.crystal.F(*_hkl()))
    angles = np.array([.001, .006, .03])

    def _optics(crystal):
        with crystal.dwba.batch():
            xrr = crystal.specular_reflectivity(angles, polarization="s")
            result = crystal.dwba.evaluate_from_glancing(
                [0., 0., 1.], 0., angles, angles, polarization_i="s", polarization_f="s"
            )
            return xrr, result.F_h, result.total_amplitude, result.reflectivity

    for left, right in zip(_optics(model), _optics(converted)):
        np.testing.assert_array_equal(left, right)


def test_snapshot_tie_and_unpaired_film():
    """A width tie is evaluated before adding the odd support end."""
    crystal = _crystal(widths=(32.5,), positions=(.1, .3, .8))
    row, = crystal.preview_fixed_terminations()
    assert row["endpoint_layers"] == row["support_end"] + row["generated_layers"]
    assert row["endpoint_layers"] == 33
    unpaired = SXRDCrystal(crystal.uc_bulk, crystal["film_0"])
    assert unpaired.preview_fixed_terminations() == []


def test_domain_selections_and_ambiguous_stacking():
    """Migration checks all placement selections, including zero-population ones."""
    model = _crystal(widths=(40,))
    identity = np.column_stack((np.eye(3), np.zeros(3)))
    shifted = identity.copy()
    shifted[0, 3] = .125
    model.set_component_inc_domains(
        "film_0", [identity, shifted], [1., 0.], names=["native", "shifted"]
    )
    rows = model.preview_fixed_terminations()
    assert {tuple(r["domain"]) for r in rows} == {("native",), ("shifted",)}
    fixed = model.with_fixed_terminations()
    for name in ("native", "shifted"):
        np.testing.assert_array_equal(
            fixed.F(*_hkl(), domain_id=name), model.F(*_hkl(), domain_id=name)
        )
    ambiguous = SXRDCrystal(fixed.uc_bulk, *fixed.uc_surface_list,
                            stacking=np.array([1, 1]))
    with pytest.raises(ValueError, match="unambiguous"):
        ambiguous.apply_stacking()


def test_old_parameter_dict_cannot_reintroduce_nominal_width():
    """Reject a nominal parameter tree even when all component names match."""
    old = _single()
    fixed = old.with_fixed_terminations()
    with pytest.raises(ValueError, match="terminations"):
        fixed.parametersFromDict(old.parametersToDict())
    with pytest.raises(ValueError, match="terminations"):
        old.parametersFromDict(fixed.parametersToDict())
    old["film_0"].addFitParameter(["W"], name="linked")
    old.parameters["coupled"].append(old["film_0"].parameters["absolute"][0])
    with pytest.raises(ValueError, match="coupled"):
        old.with_fixed_terminations(drop_width_parameters=True)
