"""Independent flat-crystal reference for wet finite terraces in DWBA."""

import numpy as np
import pytest
from numpy.testing import assert_allclose

from ..CTRcalc import SXRDCrystal
from ..CTRfilm import Film
from ._poisson_oracle import layered_cell
from .test_CTRdomain_integration import _material, _WEIGHTS, _wrapper
from .test_CTRwater import _water


def _rays(count=9):
    # Specular and asymmetric rods at one fixed laboratory incidence.
    h = np.resize([0.0, 1.0, 0.0], count)
    k = np.resize([0.0, 0.0, 1.0], count)
    return h, k, np.linspace(0.12, 1.73, count)


def _wet_flat(turn, width, water_kind="step_sharp"):
    bulk = layered_cell(2, "substrate")
    components = []
    if width:
        components.append(Film(_material(turn), width_layers=width, name="film"))
    water = _water(water_kind)
    components.append(water)
    crystal = SXRDCrystal(bulk, *components, stacking=np.arange(1, len(components) + 1))
    crystal.setEnergy(10000.0)
    crystal.apply_stacking()
    # Two equally spaced structural layers per 6 Å repeat. Set the physical
    # interface independently of the ensemble's front and water placement.
    crystal.enable_uc_stacking = False
    water.pos_absolute = width * 3.0
    crystal.dwba.set_ctr_geometry(alpha_i=0.03)
    return crystal


def _wet_wrapper(kappa, water_kind="step_sharp"):
    wrapper = _wrapper(kappa)
    surface = wrapper.target_surface()
    surface.basis[-1] = -5.25  # width 0 with p=.25, width 1 with p=.75
    surface.basis_0 = surface.basis.copy()
    surface.attach_water(_water(water_kind))
    wrapper.coherent_model.dwba.set_ctr_geometry(alpha_i=0.03)
    return wrapper


def _manual_results(flats, rays, channel):
    return [
        [
            flat.dwba.evaluate(*rays, polarization_i=channel, polarization_f=channel)
            for flat in pair
        ]
        for pair in flats
    ]


def _manual_mix(results, kappa, common):
    # Reference both waves to the same physical origin in the liquid.
    zi = np.ravel(common.field_i.z_reference)[0]
    zf = np.ravel(common.field_f.z_reference)[0]
    wave = common.k0 * common.reference.n[0]
    conditional = []
    for pair in results:
        fields = []
        for state in pair:
            prepared = state.prepared
            dz_i = np.ravel(prepared.field_i.z_reference)[0] - zi
            dz_f = np.ravel(prepared.field_f.z_reference)[0] - zf
            phase = np.exp(
                1j
                * wave
                * (np.sin(common.alpha_i) * dz_i + np.sin(common.alpha_f) * dz_f)
            )
            fields.append(state.total_amplitude * phase.reshape(prepared.shape))
        a, b = fields
        coherent = abs(0.25 * a + 0.75 * b) ** 2
        independent = 0.25 * abs(a) ** 2 + 0.75 * abs(b) ** 2
        conditional.append((1 - kappa) * coherent + kappa * independent)
    return np.asarray(_WEIGHTS) @ conditional


@pytest.mark.parametrize(
    "kappa,channel,water_kind",
    [
        (0.0, "s", "step_sharp"),
        (0.37, "p", "step_sharp"),
        (1.0, "s", "step_sharp"),
        (0.37, "s", "step_tanh"),
        (0.37, "s", "layered"),
    ],
)
def test_wet_orientations_against_eight_plain_crystals(kappa, channel, water_kind):
    """Compare normalized flux and field intensity on specular and asymmetric rods."""
    rays = _rays()
    flats = [
        [_wet_flat(turn, width, water_kind) for width in (0, 1)] for turn in range(4)
    ]
    results = _manual_results(flats, rays, channel)
    result = _wet_wrapper(kappa, water_kind).dwba.evaluate(
        *rays, polarization_i=channel, polarization_f=channel
    )
    expected = _manual_mix(results, kappa, result.prepared)
    flux = results[0][0].flux_factor
    assert_allclose(result.field_intensity, expected, rtol=2e-10, atol=1e-18)
    assert_allclose(result.reflectivity, expected * flux, rtol=2e-10, atol=1e-18)
    # This geometry resolves orientation on an asymmetric rod.
    assert np.ptp([pair[1].reflectivity[1] for pair in results]) > 1e-15


def test_wet_domain_populations_after_restart(tmp_path):
    """Read a wet ensemble, vary its population and restore the first prediction."""
    wrapper = _wet_wrapper(0.37)
    rays = _rays()
    expected = wrapper.dwba.evaluate(*rays).reflectivity
    saved = tmp_path / "wet-domain.xtal"
    wrapper.toFile(saved)
    loaded = SXRDCrystal.fromFile(saved, forward_model=True)
    loaded.coherent_model.dwba.set_ctr_geometry(alpha_i=0.03)
    facade = loaded.dwba
    assert_allclose(
        facade.evaluate(*rays).reflectivity, expected, rtol=2e-10, atol=1e-18
    )
    names = ("zero", "quarter", "half", "three_quarters")
    loaded.coherent_model.set_inc_domain_occupancies(
        dict(zip(names, [0.0, 1.0, 0.0, 0.0]))
    )
    conditional = wrapper.dwba.evaluate(*rays, domain_id="quarter").reflectivity
    assert_allclose(
        facade.evaluate(*rays).reflectivity, conditional, rtol=2e-10, atol=1e-18
    )
    assert not np.allclose(expected, conditional)
    loaded.coherent_model.set_inc_domain_occupancies(dict(zip(names, _WEIGHTS)))
    assert_allclose(
        facade.evaluate(*rays).reflectivity, expected, rtol=2e-10, atol=1e-18
    )


def test_analytic_contrast_cache_tracks_water_with_frozen_fields():
    """The same optical fields can have different live water form factors."""
    from .._CTRwater_analytic import _water_contrast

    flat = _wet_flat(0, 1)
    prepared = flat.dwba.prepare(*_rays())
    records = flat.dwba._live_records()
    water_index = next(i for i, record in enumerate(records) if record.role == "water")
    record = records[water_index]
    cache = {}
    first = _water_contrast(prepared, record, water_index, cache=cache)
    assert _water_contrast(prepared, record, water_index, cache=cache) is first
    record.cell.basis[2] *= 1.3
    second = _water_contrast(prepared, record, water_index, cache=cache)
    assert len(cache) == 2
    assert np.any(abs(first - second) > 1e-12)
    assert_allclose(second, _water_contrast(prepared, record, water_index))
