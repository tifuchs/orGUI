"""Cross-check a linked orientation and height mixture against eight plain Films."""

import copy

import numpy as np
import pytest
from numpy.testing import assert_allclose

from ..CTRcalc import SXRDCrystal
from ..CTRdistributions import RecenteredSkellamProfile
from ..CTRfilm import Film, LegacySurfaceBoundary, SkellamSurface
from ..CTRopt import CTROptAngleCorrection, CTROptimizer
from ..CTRplotutil import CTR, CTRCollection
from ..CTRresolution import GaussianResolution
from ._poisson_oracle import layered_cell
from ._surface_boundary_helpers import _bounded_model


_NAMES = ("zero", "quarter", "half", "three_quarters")
_WEIGHTS = (0.1, 0.2, 0.3, 0.4)
_HKL = np.array([[1.0, 2.0, -1.0, 1.0], [-1.0, 1.0, 0.0, 2.0], [0.41, 0.93, 1.7, 2.13]])
_QUARTER_TURN = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]])


def _material(turn):
    cell = layered_cell(2, "material")
    # The square basal lattice lets us rotate the actual fractional coordinates
    # for an independent oracle. The two chemically distinct sites break C4.
    sites = np.array([[0.12, 0.31, 0.0], [0.37, 0.09, 0.5]])
    cell.basis[:, 1:4] = sites @ np.linalg.matrix_power(_QUARTER_TURN, turn).T
    cell.basis_0 = cell.basis.copy()
    return cell


def _stack(parts):
    crystal = SXRDCrystal(
        layered_cell(2, "substrate"), *parts, stacking=np.arange(1, len(parts) + 1)
    )
    crystal.setEnergy(10000)
    crystal.apply_stacking()
    return crystal


def _plain_amplitudes(turn, hkl=_HKL):
    return np.array(
        [
            _stack([Film(_material(turn), width_layers=width, name="film")]).F(*hkl)
            for width in (4, 5)
        ]
    )


def _wrapper(kappa):
    cell = _material(0)
    film = Film(cell, width_layers=6, name="film")
    surface = SkellamSurface(
        copy.deepcopy(cell), boundary=LegacySurfaceBoundary(), name="surface"
    )
    crystal = _stack([film, surface])
    # Cartesian active rotations and zero translation in reference fractions.
    placements = [
        np.column_stack((np.linalg.matrix_power(_QUARTER_TURN, i), np.zeros(3)))
        for i in range(4)
    ]
    crystal.set_component_inc_domains(
        ["film", "surface"], placements, _WEIGHTS, names=_NAMES
    )
    return _bounded_model(
        crystal,
        films=["film"],
        surface="surface",
        profile=RecenteredSkellamProfile(offset=-1.25),
        incoherent_fraction=kappa,
    )


def test_native_dwba_rejects_affine_placements():
    """Both declared and materialized orientations require kinematic evaluation."""
    crystal = _wrapper(.37).coherent_model
    for model in (crystal, crystal.materialize_domain_state(_NAMES[1])):
        with pytest.raises(ValueError, match="kinematic"):
            model.dwba.evaluate(*_HKL)


@pytest.mark.parametrize("kappa", [0.0, 0.37, 1.0])
def test_four_orientations_two_signed_heights(kappa):
    """Rotate atom positions in each plain stack before mixing complex amplitudes."""
    wrapper = _wrapper(kappa)
    conditional = []
    for turn, name in enumerate(_NAMES):
        f4, f5 = _plain_amplitudes(turn)
        mean = 0.25 * f4 + 0.75 * f5
        intensity = (1 - kappa) * abs(mean) ** 2 + kappa * (
            0.25 * abs(f4) ** 2 + 0.75 * abs(f5) ** 2
        )
        conditional.append(intensity)
        assert_allclose(
            wrapper.F2(*_HKL, domain_id=name), intensity, rtol=2e-10, atol=1e-8
        )
        if kappa == 0.37:
            for cached in (False, True):
                states = {
                    state.index: state
                    for state in wrapper.iter_height_amplitudes(
                        *_HKL, domain_id=name, cache_domains=cached
                    )
                }
                assert set(states) == {-2, -1}
                for n, probability, amplitude in [(-2, 0.25, f4), (-1, 0.75, f5)]:
                    assert_allclose(states[n].probability, probability)
                    assert_allclose(
                        states[n].amplitude, amplitude, rtol=2e-10, atol=1e-9
                    )
    assert np.unique(np.round(conditional, 6), axis=0).shape[0] == 4
    expected = np.asarray(_WEIGHTS) @ conditional
    for cached in (False, True):
        assert_allclose(
            wrapper.F2(*_HKL, cache_domains=cached), expected, rtol=2e-10, atol=1e-8
        )


@pytest.mark.parametrize("extension", ["xtal", "xpr"])
def test_file_replays_combined_prediction(tmp_path, extension):
    """A complete forward model reloads its linked placements and finite boundary."""
    model = _wrapper(0.37)
    path = tmp_path / f"orientation_height.{extension}"
    model.toFile(path)
    restored = SXRDCrystal.fromFile(path, forward_model=True)
    assert_allclose(restored.F2(*_HKL), model.F2(*_HKL), rtol=2e-10, atol=1e-8)
    for name in _NAMES:
        assert_allclose(
            restored.F2(*_HKL, domain_id=name),
            model.F2(*_HKL, domain_id=name),
            rtol=2e-10,
            atol=1e-8,
        )


@pytest.mark.parametrize("optimizer", [CTROptimizer, CTROptAngleCorrection])
def test_optimizer_scales_one_mixed_mode_rod(optimizer):
    """Fit one rod scale after averaging orientations, heights and instrument widths."""
    kappa = 0.37
    # Sample a narrow substrate peak between the observations at two L values.
    source = np.array(
        [0.7, 0.87, 0.96, 0.988, 0.9998, 1.0003, 1.015, 1.035, 1.09, 1.12]
    )
    centers = np.array([0.9, 0.97, 1.03, 0.97])
    nodes = np.union1d(source, centers)
    hkl = (np.ones_like(nodes), np.zeros_like(nodes), nodes)
    mixed = np.zeros(nodes.shape)
    for turn, weight in enumerate(_WEIGHTS):
        f4, f5 = _plain_amplitudes(turn, hkl)
        mixed += weight * (
            (1 - kappa) * abs(0.25 * f4 + 0.75 * f5) ** 2
            + kappa * (0.25 * abs(f4) ** 2 + 0.75 * abs(f5) ** 2)
        )
    widths = np.array([0.055, 0.04, 0.055, 0.055])
    delta = np.diff(nodes)
    quadrature = 0.5 * np.r_[delta[0], delta[:-1] + delta[1:], delta[-1]]
    rows = quadrature * np.exp(
        -4 * np.log(2) * ((nodes - centers[:, None]) / widths[:, None]) ** 2
    )
    amplitudes = np.sqrt((rows @ mixed) / rows.sum(axis=1))
    observed = 1.7 * amplitudes + np.array([0.2, -0.5, 0.3, 0.04])
    errors = np.array([0.7, 0.3, 0.8, 0.11])
    scale = np.sum(amplitudes * observed / errors**2) / np.sum(
        (amplitudes / errors) ** 2
    )
    rod = CTR(
        (1, 0),
        centers,
        observed,
        errors,
        resolution_labels=("stationary", "rocking", "stationary", "stationary"),
    )
    opt = optimizer(_wrapper(kappa), CTRCollection([rod]))
    if isinstance(opt, CTROptAngleCorrection):
        opt.useAnglecorr = False
    opt.set_resolution(
        {"rocking": GaussianResolution(0.04), "stationary": GaussianResolution(0.055)},
        calculation="convolve",
        grid={rod.ctr_id: source},
    )
    opt.prepareFit()
    assert_allclose(opt.flat_prediction(), scale * amplitudes, rtol=2e-10, atol=1e-8)


def test_restart_domain_height_and_lattice_together(tmp_path):
    """Rebind a constraint after restoring the three fitted physical controls."""
    model = _wrapper(0.37)
    crystal = model.coherent_model
    crystal.set_inc_domain_occupancies(dict(zip(_NAMES, _WEIGHTS)))
    crystal.addFitParameter(incoherent_domain="zero", name="zero_split")
    crystal.addFitParameter(
        {
            "film": {"cell": "unitcell", "lattice": "c"},
            "surface": {"cell": "terminations", "lattice": "c"},
        },
        (5.0, 7.0),
        name="material_c",
    )
    model.addFitParameter("incoherent_fraction", limits=(0.0, 1.0), name="rough_kappa")
    names = list(model.fitparnames)
    assert set(names) == {"zero_split", "material_c", "rough_kappa"}
    values = {"zero_split": 0.23, "material_c": 6.21, "rough_kappa": 0.49}
    model.setParameters([values[name] for name in names])
    model.setFitErrors([0.013, 0.026, 0.039])
    rod = CTR((1, 0), [0.53, 0.89, 1.12], [4.3, 3.7, 2.5], [0.4, 0.2, 0.4])
    rods = CTRCollection([rod])
    opt = CTROptimizer(model, rods)

    def population_times_length(pars):
        return pars["zero_split"] * pars["material_c"]

    opt.add_constraint(
        "population thickness",
        ["zero_split", "material_c"],
        population_times_length,
        upper=2.0,
    )
    opt.prepareFit()
    path = tmp_path / "fit.xtal"
    opt.model.toFile(path, fit_settings=True)
    saved = SXRDCrystal.fromFile(path, forward_model=True, fit_settings=True)
    restored = CTROptimizer(saved, rods)
    restored.constraintsFromDict(
        opt.constraintsToDict(),
        functions={"population thickness": population_times_length},
    )
    restored.prepareFit()
    assert list(saved.fitparnames) == names
    assert_allclose(saved.getFitErrors(), opt.model.getFitErrors())
    assert_allclose(restored.get_parameters(), opt.get_parameters())
    assert_allclose(restored.get_bounds(), opt.get_bounds())
    assert_allclose(restored.get_inequalconstraints(), opt.get_inequalconstraints())
    assert_allclose(
        restored.flat_prediction(), opt.flat_prediction(), rtol=2e-10, atol=1e-8
    )
    assert_allclose(saved.F2(*_HKL), model.F2(*_HKL), rtol=2e-10, atol=1e-8)
