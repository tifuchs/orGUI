"""Finite-interval Fourier oracles for the wet optical edit in specular DWBA."""

import numpy as np
import pytest
from numpy.testing import assert_allclose
from scipy.special import ndtr
from scipy.stats import norm

from ..CTRopticalfit import OpticalProfileModel
from .._CTRoptical_snapshot import _source_groups
from .._CTRoptical_dwba import (
    _MaskedWater,
    _molecular_edit,
)
from .test_CTRoptical_validation import _prepare
from .test_CTRwet_orientation_dwba import _wet_flat, _wet_wrapper


def _integral(water, q, left, right):
    """Independent finite-window integral of forward-scattering layered water.

    Coordinates are relative to the Gibbs plane. Integrate each molecular
    Gaussian in closed form at complex q, then subtract the sharp bulk step.
    """
    scale = water.volume / water.uc_area
    z, d, s, b = water.basis[:4] * scale
    a = water.basis[4]
    first = z + water.pos_absolute - water.reference_position
    order = np.arange(100)
    centers = first + order * d
    widths = np.sqrt(s * s + order * b * b)
    charge = water.bulk_density * d * np.where(order == 0, a, 1.0)
    sheet = widths == 0
    total = np.zeros_like(q, complex)
    if np.any(sheet):
        # A mask edge crossing a zero-width sheet is the symmetric limit.
        inside = np.heaviside(centers[sheet] - left, 0.5) * np.heaviside(
            right - centers[sheet], 0.5
        )
        total += np.sum(
            (charge[sheet] * inside)[:, None] * np.exp(1j * centers[sheet, None] * q),
            axis=0,
        )
    z = centers[~sheet, None]
    w = widths[~sheet, None]
    total += np.sum(
        charge[~sheet, None]
        * np.exp(1j * z * q - (w * q) ** 2 / 2)
        * (ndtr((right - z) / w - 1j * w * q) - ndtr((left - z) / w - 1j * w * q)),
        axis=0,
    )
    left = max(0.0, left)
    if right > left:
        nonzero = q != 0
        length = np.full(q.shape, right - left, complex)
        length[nonzero] = np.expm1(1j * q[nonzero] * (right - left)) / (1j * q[nonzero])
        total -= water.bulk_density * np.exp(1j * q * left) * length
    return total


def _amplitude(prep, water, shift, interval=(-18.0, 95.0)):
    """Locally extrapolated water-side vector field product, integrated analytically."""
    center = water.reference_position + shift
    field = prep.field_i
    host = (
        len(prep.reference.n)
        - 1
        - np.searchsorted(prep.reference.profile.boundaries, center, side="right")
    )
    row = prep.field_i_index
    kz = field.kz[host, row]
    phi = np.exp(1j * kz * (field.z_reference[host] - center))
    plus, minus = field.A_plus[host, row] * phi, field.A_minus[host, row] / phi
    parallel = antiparallel = 1.0
    if prep.polarization_i == "p":
        # The parallel electric component changes reciprocity sign; the
        # normal component follows from transversality in the water-side host.
        tangential = np.sin(prep.alpha_i)
        normal = tangential * prep.k0 * prep.reference.n[0] * np.cos(prep.alpha_i) / kz
        parallel, antiparallel = normal**2 - tangential**2, normal**2 + tangential**2
    value = (
        parallel * plus**2 * _integral(water, -2 * kz, *interval)
        + antiparallel * 2 * plus * minus * _integral(water, 0 * kz, *interval)
        + parallel * minus**2 * _integral(water, 2 * kz, *interval)
    )
    return prep.reference_area * value


@pytest.mark.parametrize("sigma,offset", [(0.15, 0.25), (0.0, 0.8)])
@pytest.mark.parametrize("pol", ["s", "p"])
def test_explicit_cap_removes_phase_resolved_layered_water(sigma, offset, pol):
    source = _wet_flat(0, 2, "layered")
    water = source["water"]
    water.form_factor = "forward"
    water.basis[2] = sigma
    model = OpticalProfileModel.from_model(source)
    thickness, coverage = 16.0, 0.83
    model.add_layer(
        "cap",
        anchor="surface",
        thickness=thickness,
        offset=offset,
        electron_density=0.24,
        volume_fraction=coverage,
        material="film",
    )
    groups = tuple(zip(_source_groups(source), model._rendered_groups(), strict=True))
    source_group, (group, _, states) = groups[0]
    crystal = source_group.states[0].crystal
    state, rendered = group.states[0], states[0]
    angles = np.array([0.018, 0.075, 0.145])
    prep = _prepare(crystal, rendered.total, angles, pol)
    native = crystal.dwba.evaluate_prepared(prep)
    left = state.surface_z + offset - water.reference_position
    loss = coverage * _amplitude(prep, water, 0.0, (left, left + thickness))
    correction = _molecular_edit(model, state, crystal.dwba, prep)
    assert np.max(abs(loss)) > 0.1
    assert_allclose(correction, -loss, atol=2e-9, rtol=2e-9)
    expected = abs(native.total_amplitude - native.amplitude_prefactor * loss) ** 2
    source.dwba.profile.modifiers.update(model.modifiers)
    actual = source.dwba.evaluate_from_glancing(
        0, 0, angles, angles, polarization_i=pol, polarization_f=pol
    )
    assert_allclose(actual.reflectivity, expected, rtol=1e-9)


def test_contrast_matched_cap_keeps_its_molecular_exclusion_window():
    source = _wet_flat(0, 2, "layered")
    water = source["water"]
    water.form_factor = "forward"
    model = OpticalProfileModel.from_model(source)
    state = model.snapshot.groups[0].states[0]
    offset, thickness = 3.0, 5.0
    model.add_layer(
        "matched",
        anchor="surface",
        offset=offset,
        thickness=thickness,
        electron_density=1.0,
        material=tuple(state.water.bulk_delta_beta),
        volume_fraction=1.0,
    )
    angles = np.array([0.018, 0.075, 0.145])
    old = source.dwba.evaluate_from_glancing(
        0.0, 0.0, angles, angles, polarization_i="s", polarization_f="s"
    )
    left = state.surface_z + offset - water.reference_position
    loss = _amplitude(old.prepared, water, 0.0, (left, left + thickness))
    expected = abs(old.total_amplitude - old.amplitude_prefactor * loss) ** 2
    source.dwba.profile.modifiers.update(model.modifiers)
    actual = source.dwba.evaluate_from_glancing(0, 0, angles, angles)
    assert_allclose(actual.reflectivity, expected, rtol=2e-9)
    assert np.max(abs(expected / old.reflectivity - 1.0)) > 0.01


def test_adsorption_delta_on_a_mask_boundary():
    water = _wet_flat(0, 2, "step_sharp")["water"]
    water.basis[2] = 0.0
    water.form_factor = "forward"
    # Gibbs plane lies below the physical water onset. The slab above onset
    # has just half the delta sheet and zero continuous residual.
    onset = water.pos_absolute + water.basis[0] * water.volume / water.uc_area
    mask = _MaskedWater(water, 0.0, max_q=3.0)
    points = mask.quadrature(np.array([onset, onset + 7.0]), np.ones(1))
    q = np.array([[0.0, 0.03 + 0.001j, 1.5]])
    charge = water.bulk_density / water.pw * water.basis[4] / water.uc_area
    assert_allclose(
        mask.transform(q, [points]),
        0.5 * charge * np.exp(1j * q * (onset - water.reference_position)),
        rtol=1e-12,
    )


@pytest.mark.parametrize("roughness", [0.0, 0.4])
def test_attached_motion_changes_the_local_molecular_contrast(roughness):
    wrapper = _wet_wrapper(1.0, "layered")
    wrapper.target_surface().water.form_factor = "forward"
    model = OpticalProfileModel.from_model(wrapper, domain_id="zero")
    extension = 5.0
    model.augment_film("film", extension=extension, extension_roughness=roughness)
    thickness, offset, coverage = 6.0, 2.0, 0.7
    model.add_layer(
        "cap",
        anchor=("film", "top"),
        thickness=thickness,
        offset=offset,
        volume_fraction=coverage,
        electron_density=0.23,
        material="film",
    )
    groups = tuple(
        zip(
            _source_groups(wrapper, domain_id="zero"),
            model._rendered_groups(),
            strict=True,
        )
    )
    source_group, (group, _, states) = groups[0]
    angles = np.array([0.026, 0.09, 0.17])
    for original, state, rendered in zip(
        source_group.states, group.states, states, strict=True
    ):
        crystal = original.crystal
        prep = _prepare(crystal, rendered.total, angles, "s")
        actual = _molecular_edit(model, state, crystal.dwba, prep)
        if not state.films["film"].growth_weights.size:
            assert_allclose(actual, 0.0, atol=1e-14)
            continue
        water = crystal.dwba._live_records()[-1].cell
        if roughness:
            # Here a negative thickness is more than 12 standard deviations
            # from the mean. Reconstruct the conditional means of 64 equal
            # probability intervals independently from the normal distribution.
            bounds = norm.ppf(np.linspace(0.0, 1.0, 65))
            shifts = extension + roughness * 64 * (
                norm.pdf(bounds[:-1]) - norm.pdf(bounds[1:])
            )
        else:
            shifts = [extension]
        moved = []
        for shift in shifts:
            # The single 3 Å film plane is centered at zero in this domain.
            # Its cap exclusion window moves relative to the water column.
            left = 1.5 + offset - water.reference_position - shift
            excluded = coverage * _amplitude(
                prep, water, shift, (left, left + thickness)
            )
            moved.append(_amplitude(prep, water, shift) - excluded)
        target = np.mean(moved, axis=0)
        target -= _amplitude(prep, water, 0.0)
        assert np.max(abs(target)) > 0.1
        assert_allclose(actual, target, atol=1e-8, rtol=2e-9)
