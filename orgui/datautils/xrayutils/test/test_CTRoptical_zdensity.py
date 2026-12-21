"""Compare the direct and frozen optical stacks with independently averaged atoms."""

from copy import deepcopy
from pathlib import Path

import numpy as np
import pytest
from scipy.signal import fftconvolve
from scipy.special import ndtr

from .. import CTRdwba, CTRoptics
from ..CTRcalc import SXRDCrystal
from ..CTRdistributions import SkellamProfile
from ..CTRdwba import _project_plane_intervals
from ..CTRfilm import EpitaxyInterface, Film
from ..CTRopticalfit import OpticalProfileModel
from ..CTRoptics import HC_KEV_ANGSTROM, stratify_profile
from ..CTRuc import UnitCell


FIXTURE = Path(__file__).parent / "testdata" / "RuO2_TiO2_Poisson_etching.xtal"
INTERVALS = 1024
RHO_TO_INDEX = 2.8179403262e-5 * (HC_KEV_ANGSTROM / 20.0) ** 2 / (2 * np.pi)


def _check_quadrature(fine, coarse):
    """Require the doubled grid to agree within 10 ppm of each channel's peak."""
    for a, b in ((fine.real, coarse.real), (fine.imag, coarse.imag)):
        np.testing.assert_allclose(a, b, rtol=0, atol=1e-5 * np.max(np.abs(a)))


def _bin_means(values, stride):
    """Composite trapezoid means in consecutive equal-width structural bins."""
    samples = values[::stride]
    midpoints = (samples[:-1] + samples[1:]) * 0.5
    return midpoints.reshape(-1, INTERVALS // stride).mean(axis=1)


def test_plane_overlap_conserves_signed_inventory():
    """Unequal and coincident source planes conserve both optical channels."""
    # A signed replacement on [0, 1] partly cancels a plane on [-1, 1].
    # The second material starts at 2 Å, leaving a physical vacuum gap.
    centers = np.array([3.0, 0.5, 0.0])
    widths = np.array([2.0, 1.0, 2.0])
    values = np.array([[2., 5.], [-1., -2.], [3., 4.]])
    edges = np.array([-2., -1., 0., 0.5, 1.5, 2., 3., 4., 5.])
    means = _project_plane_intervals(edges, centers, widths, values)
    np.testing.assert_allclose(means, [[0, 0], [3, 4], [2, 2], [1, 1],
                                      [0, 0], [2, 5], [2, 5], [0, 0]])
    np.testing.assert_allclose(np.diff(edges) @ means, widths @ values)


@pytest.mark.parametrize(
    "width,skew,coupling,film_layers,etch,rough_fraction,depleted_termination",
    [
        pytest.param(0.35, 0.0, 1.0, 17, -6, 0.15, None, id="original-etch"),
        pytest.param(0.0, 0.0, 0.0, 16, 0, 0.0, 2, id="sharp-even-flat"),
        pytest.param(0.22, 0.25, 0.5, 17, 0, 0.0, 1, id="graded-odd-flat"),
        pytest.param(0.45, -0.3, 1.0, 20, -3, 0.75, 2, id="asymmetric-rough"),
    ],
)
def test_optical_depth_bins_match_atomic_density(
    width, skew, coupling, film_layers, etch, rough_fraction,
    depleted_termination,
):
    """Check both optical constants from the substrate to the vacuum at 20 keV."""
    crystal = SXRDCrystal.fromFile(FIXTURE)
    film = crystal["RuO2"]
    crystal["TiO2toRuO2"].basis[:3] = width, skew, coupling
    film.basis[0] = film_layers
    surface = crystal["RuO2surface"]
    surface.basis[:2] = etch, rough_fraction
    if depleted_termination is not None:
        cell = surface.termination_cells[depleted_termination]
        # Alter the exposed Ru plane in termination 1 or 2. Both chemical
        # contrast and the even/odd stacking selector now matter to the profiles.
        top_ru = (np.asarray(cell.names) == "Ru") & np.isclose(cell.basis[:, 3], 0.75)
        assert top_ru.sum() == 2
        cell.basis[top_ru, 6] = 0.5

    # Use structural-layer bins defined from the atomic motif, independently
    # of either optical grid. Include both endpoints of each integration bin.
    spacing = film.unitcell.volume / film.unitcell.uc_area / len(film.unitcell.layers)
    centers = spacing * np.arange(-5, film_layers + 6)
    z = centers[0] - spacing / 2 + np.arange(centers.size * INTERVALS + 1) * (
        spacing / INTERVALS
    )
    density = crystal.zDensity_G(z, 0, 0) * RHO_TO_INDEX
    atomic = _bin_means(density, 1)
    _check_quadrature(atomic, _bin_means(density, 2))

    for name, model in (("direct", crystal),
                        ("frozen", OpticalProfileModel.from_model(crystal))):
        _check_binned_optics(name, model.stratified_optical_profile(), z, atomic)


def _check_binned_optics(path, profile, z, atomic):
    # Atomic clouds cross the nominal slab edges, especially at a sharp free
    # surface. Budget local absolute errors separately for dispersion and absorption.
    # Integrate the optical steps exactly by the length of each overlap (Å).
    edges = z[::INTERVALS]
    centers = 0.5 * (edges[1:] + edges[:-1])
    left = np.maximum(edges[:-1, None], np.r_[-np.inf, profile.boundaries])
    right = np.minimum(edges[1:, None], np.r_[profile.boundaries, np.inf])
    overlap = np.maximum(0, right - left)
    for values, reference, channel, fraction in (
        (profile.delta, atomic.real, "delta", 0.08),
        (profile.beta, atomic.imag, "beta", 0.01),
    ):
        averaged = (overlap @ values) / np.diff(edges)
        peak = np.max(np.abs(reference))
        np.testing.assert_allclose(
            averaged, reference, rtol=0, atol=fraction * peak,
            err_msg=f"{path} {channel}, bins {centers} Å",
        )
        # The original false gap lies inside the film, away from the sharp
        # outer boundary. Hold this interval to 1% of the atomic peak as well.
        interior = (centers >= 19) & (centers <= 27)
        np.testing.assert_allclose(averaged[interior], reference[interior],
                                   rtol=0, atol=0.01 * peak)


def _element_cell(symbol, spacing, origin=0.0):
    cell = UnitCell([3.0, 3.0, spacing], [90.0] * 3, name=symbol)
    cell.addAtom(symbol, [0.0, 0.0, origin], 0.4, 0.4, 1.0, layer=1)
    cell.layerpos[1.0] = origin
    return cell


def _strained_stack(films, mismatch, coupling, width):
    # One structural plane per repeat. The Si bulk ends one plane below zero.
    bulk = _element_cell("Si", 3.0, origin=-1.0)
    lower = bulk
    parts = []
    for element in ("Ge", "Ti")[:films]:
        upper = _element_cell(element, lower.a[2] * (1 + mismatch))
        interface = EpitaxyInterface(
            deepcopy(upper), deepcopy(lower), name=f"{lower.name}_{element}",
            profile=SkellamProfile(width, tail_probability=1e-9),
        )
        interface.basis[2] = interface.basis_0[2] = coupling
        parts.extend([interface, Film(deepcopy(upper), name=element, width_layers=22)])
        lower = upper
    crystal = SXRDCrystal.from_stack(bulk, parts)
    crystal.setEnergy(20000)
    return crystal


def _gaussian_mean(values, step, sigma):
    # Six standard deviations on either side. Evaluation points below exclude
    # the padded ends. FFT convolution keeps the fine grid under the time budget.
    radius = round(6 * sigma / step)
    weights = np.exp(-0.5 * (np.arange(-radius, radius + 1) * step / sigma) ** 2)
    return fftconvolve(values, weights / weights.sum(), mode="same")


def _perovskite(name, period, start, elements):
    """Two planes per period, with stacking origins at the lower boundaries."""
    cell = UnitCell([3.905, 3.905, period], [90.] * 3, name=name)
    for layer, species in enumerate(elements, 1):
        cell.layerpos[layer] = start
        for symbol in species:
            cell.addAtom(symbol, [0., 0., start + .25], .4, .4, 1., layer=layer)
        start += .5
    return cell


def test_finite_film_edges_match_atomic_planes():
    """Match both 3 Å half-height crossings across a strained, mixed interface."""
    bulk = _perovskite("bulk", 3.905, -1., [("Sr", "O"), ("Ti", "O", "O")])
    film = _perovskite("film", 3.77, 0., [("La", "O"), ("Ni", "O", "O")])
    interface = EpitaxyInterface(
        deepcopy(film), deepcopy(bulk), name="mix",
        profile=SkellamProfile(.5, tail_probability=1e-8),
    )
    interface.basis[2:4] = interface.basis_0[2:4] = 1., .08
    crystal = SXRDCrystal.from_stack(
        bulk, [interface, Film(film, name="film", width_layers=28)])
    crystal.setEnergy(20000)

    z = np.arange(-55., 105., .01)
    density = crystal.zDensity_G(z, 0, 0).real * RHO_TO_INDEX
    keep = (z > -35) & (z < 85)
    atomic = _gaussian_mean(density, .01, 3.)[keep]
    z = z[keep]
    film_level = atomic.max()
    interface_level = (atomic[z < -25].mean() + film_level) / 2

    def edges(values):
        lower = z[np.flatnonzero(values >= interface_level)[0]]
        upper = z[np.flatnonzero(values >= film_level / 2)[-1]]
        return lower, upper, upper - lower

    expected = edges(atomic)
    for profile in (crystal.stratified_optical_profile(),
                    crystal.dwba.profile.freeze().stratified_optical_profile(),
                    stratify_profile(crystal.optical_profile())):
        # Integrate the Gaussian against each step exactly. Both edges are
        # over six sigma above the bottom of the explicit substrate.
        cdf = ndtr((z[:, None] - profile.boundaries) / 3.)
        optical = profile.delta[0] + cdf @ np.diff(profile.delta)
        np.testing.assert_allclose(edges(optical), expected, atol=.1, rtol=0)


def test_unequal_midpoint_slabs_conserve_each_plane(monkeypatch):
    """Keep both optical integrals when neighboring plane spacings differ."""
    cell = UnitCell([3., 3., 6.], [90.] * 3, name="unequal")
    for layer, (symbol, start, z) in enumerate(
            [("Sr", -1., -.9), ("Ti", -.8, -.65), ("O", -.5, -.25)], 1):
        cell.addAtom(symbol, [0., 0., z], .4, .4, 1., layer=layer)
        cell.layerpos[layer] = start
    crystal = SXRDCrystal(cell)
    crystal.setEnergy(20000)
    profile = crystal.stratified_optical_profile(delta_tolerance=None)
    assert profile.periodic_layers == 3
    np.testing.assert_allclose(profile.boundaries[-4:], [-6.45, -4.65, -2.7, -.3])
    forward = (cell.f[:, :5].sum(axis=1) + cell.f[:, 10] + cell.f[:, 11]
               + 1j * cell.f[:, 12])
    actual = (profile.delta + 1j * profile.beta)[-4:-1]
    np.testing.assert_allclose(actual * np.diff(profile.boundaries[-4:]),
                               forward * RHO_TO_INDEX / cell.uc_area, rtol=1e-12)
    np.testing.assert_allclose(profile.values[0, 1:], profile.values[3, 1:])
    monkeypatch.setattr(CTRdwba, "HAS_CPP_ACCEL", False)
    monkeypatch.setattr(CTRoptics, "HAS_CPP_ACCEL", False)
    np.testing.assert_allclose(crystal.optical_profile()[-4:], profile.values[-4:])


def test_relaxed_plane_uses_forward_scattering_center(monkeypatch):
    """Keep the layer origin fixed while transforming the optical centroid."""
    cell = UnitCell([3., 3., 4.], [90.] * 3)
    cell.addAtom("La", [0., 0., .2], .4, .4, 1., layer=1)
    cell.addAtom("O", [0., 0., .3], .4, .4, .5, layer=1)
    cell.layerpos[1.] = 0.
    cell.setEnergy(20000)
    cell.coherentDomainMatrix[0][2, 2:] = [1.1, .25]
    weights = cell.basis[:, 6] * (
        cell.f[:, :5].sum(axis=1) + cell.f[:, 10] + cell.f[:, 11])
    center = np.average(cell.basis[:, 3], weights=weights)
    native = CTRoptics._optical_profile(cell, thickness=True, stacking=True)
    np.testing.assert_allclose(native[0, [0, 3, 4]],
                               [4. * (1.1 * center + .25), 4.4, 1.])
    monkeypatch.setattr(CTRoptics, "HAS_CPP_ACCEL", False)
    fallback = CTRoptics._optical_profile(cell, thickness=True, stacking=True)
    np.testing.assert_allclose(fallback, native, rtol=1e-13)


@pytest.mark.parametrize("coupling", [np.nextafter(1., 0.), 1. - 1e-8])
def test_registered_interface_limit_is_continuous(coupling):
    """Approaching full coupling preserves the registered reference and DWBA field."""
    angles = np.deg2rad(np.linspace(0.035, 0.65, 65))
    ell = np.linspace(0.17, 0.79, 17)

    def predictions(value):
        crystal = _strained_stack(2, 0.03, value, 0.65)
        crystal.dwba.set_ctr_geometry(alpha_i=0.004)
        return (OpticalProfileModel.from_model(crystal).reflectivity(angles),
                crystal.dwba.evaluate(1., 0., ell).total_amplitude)

    for actual, expected in zip(predictions(coupling), predictions(1.)):
        np.testing.assert_allclose(actual, expected, rtol=1e-7, atol=1e-12)


def test_displaced_interface_builds_direct_grid_only_once(monkeypatch):
    """A direct profile places the stack once and consumes its shared optical grid."""
    crystal = _strained_stack(2, 0.03, 0.5, 0.65)
    stacking_calls = []
    place = crystal.apply_stacking

    def counted(*args, **kwargs):
        stacking_calls.append(1)
        return place(*args, **kwargs)

    def discarded_profile(*args, **kwargs):
        pytest.fail("Built a second component grid during direct profile assembly")

    monkeypatch.setattr(crystal, "apply_stacking", counted)
    monkeypatch.setattr(Film, "optical_profile", discarded_profile)
    monkeypatch.setattr(EpitaxyInterface, "optical_profile", discarded_profile)
    assert len(crystal.stratified_optical_profile().delta) > 2
    assert len(stacking_calls) == 1


def test_legacy_generated_interface_rebuilds_optical_offsets():
    """Previously generated cell banks recover their optical depth offsets."""
    crystal = _strained_stack(1, -0.03, 0.0, 0.65)
    expected = crystal.optical_profile()
    interface = crystal["Si_Ge"]
    for cell in (*interface.top_layers, *interface.bottom_layers):
        del cell._optical_anchor_shift
    crystal.enable_uc_stacking = False
    crystal._stack_policy = None
    np.testing.assert_allclose(crystal.optical_profile(), expected, rtol=1e-12)


@pytest.mark.parametrize("films", [1, 2], ids=["one-film", "two-films"])
@pytest.mark.parametrize("width", [0.0, 0.3, 0.65], ids=["sharp", "medium", "broad"])
@pytest.mark.parametrize("coupling", [0.0, 0.5, 1.0])
@pytest.mark.parametrize("mismatch", [-0.03, 0.0, 0.03])
def test_strained_interfaces_match_zdensity(films, width, coupling, mismatch):
    """Cross repeat mismatch, coupling and interface width for both film counts."""
    crystal = _strained_stack(films, mismatch, coupling, width)
    crystal.apply_stacking()
    # A common 3 Å rms depth window removes atomic periodicity even when
    # neighboring lattice spacings differ. Compare every 1.5 Å from below
    # the substrate interface into vacuum, including the buried film interface.
    sigma = 3.0
    step = sigma / INTERVALS
    top = crystal.uc_surface_list[-1].height_absolute
    centers = np.arange(-10, int(np.ceil(top / sigma)) + 5, 0.5) * sigma
    indices = 6 * INTERVALS + np.arange(len(centers)) * (INTERVALS // 2)
    z = centers[0] + (np.arange(indices[-1] + 6 * INTERVALS + 1) - indices[0]) * step
    density = crystal.zDensity_G(z, 0, 0) * RHO_TO_INDEX
    atomic = _gaussian_mean(density, step, sigma)[indices]
    coarse = _gaussian_mean(density[::2], 2 * step, sigma)[indices // 2]
    _check_quadrature(atomic, coarse)

    # Report the worst depth separately for each path and channel, including
    # both paths in the failure report if the same stack construction is wrong.
    failures = []
    for path, model in (("direct", crystal),
                        ("frozen", OpticalProfileModel.from_model(crystal))):
        profile = model.stratified_optical_profile()
        # Exact integral of the same Gaussian against the optical steps.
        cdf = ndtr((centers[:, None] - profile.boundaries) / sigma)
        for channel, expected in (("delta", atomic.real), ("beta", atomic.imag)):
            values = getattr(profile, channel)
            actual = values[0] + cdf @ np.diff(values)
            error = abs(actual - expected) / np.max(abs(expected))
            i = np.argmax(error)
            if not np.isfinite(error[i]) or error[i] > 0.025:
                failures.append(f"{path} {channel}: {error[i]:.2%} of peak "
                                f"at z={centers[i]:.2f} Å (limit 2.5%)")
    assert not failures, "\n".join(failures)


def test_recovered_planes_follow_atoms_and_survive_a_save():
    """A reordered legacy bank retains its fitted atoms and its recovered depths."""
    crystal = SXRDCrystal.fromFile(FIXTURE)
    crystal.apply_stacking()
    surface = crystal["RuO2surface"]
    cell = surface.termination_cells[1.0]
    # Swap rows across internal planes, translate one site by a lateral period,
    # and change its occupancy. These edits preserve the plane assignment.
    order = np.arange(len(cell.basis))[::-1]
    cell._reorder_atoms(order)
    cell.basis[:, 0] = np.arange(len(order))
    cell.basis[0, 1] += 1.0
    cell.basis[0, 6] = 0.75
    legacy = "\n".join(
        line for line in crystal.toStr().splitlines()
        if not line.startswith(("optical_plane:", "crystallinity_layers:"))
    )
    recovered = SXRDCrystal.fromStr(legacy)
    recovered.apply_stacking()
    for model in (recovered, SXRDCrystal.fromStr(recovered.toStr())):
        actual = model["RuO2surface"].termination_cells[1.0]
        np.testing.assert_allclose(actual.basis, cell.basis, atol=1e-5, rtol=0)
        np.testing.assert_array_equal(
            actual._crystallinity_labels(), cell._crystallinity_labels()
        )
        assert len(actual._optical_plane_geometry) == 4
        assert actual._optical_plane_geometry == cell._optical_plane_geometry


def test_reconstructed_legacy_termination_reports_missing_planes():
    """One unmatched site prevents assigning film planes to a reconstructed cell."""
    original = FIXTURE.read_text()
    modified = original.replace("0.15285", "0.17285", 1)
    assert original != modified
    message = "RuO2_termination_1.*single termination plane"
    with pytest.warns(UserWarning, match=message):
        crystal = SXRDCrystal.fromStr(modified)
        crystal.apply_stacking()
    cells = crystal["RuO2surface"].termination_cells
    assert not hasattr(cells[1.0], "_optical_plane_geometry")
    assert len(cells[2.0]._optical_plane_geometry) == 4
