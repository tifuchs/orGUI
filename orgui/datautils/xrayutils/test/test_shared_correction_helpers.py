"""Consolidated helpers reproduce the formulas they replaced.

Each test pins a refactor that made a duplicate delegate to one
implementation: the deprecated z-axis polarization, the valid-incidence rule
of the two illumination models, and the parsing of ``ORGUI_ACCEL_BACKEND``.
"""

import numpy as np
import pytest

from orgui.datautils import _accel_backend
from orgui.datautils.xrayutils import HKLVlieg
from orgui.datautils.xrayutils.corrections import activearea, detector


def _legacy_zaxis_polarization(delta, gamma, alpha, fraction_horiz):
    # The formula HKLVlieg.GeometryCorrection.polarization carried itself.
    p_hor = 1.0 - (
        np.sin(alpha) * np.cos(delta) * np.cos(gamma) + np.cos(alpha) * np.sin(gamma)
    ) ** 2
    p_vert = 1.0 - (np.sin(delta) ** 2) * (np.cos(gamma) ** 2)
    return fraction_horiz * p_hor + (1.0 - fraction_horiz) * p_vert


@pytest.mark.parametrize("fraction", [1.0, 0.0, 0.93, 1.2])
def test_geometry_correction_polarization_matches_legacy_formula(fraction):
    rng = np.random.default_rng(7)
    delta, gamma, alpha = rng.uniform(-1.5, 1.5, (3, 2000))
    correction = HKLVlieg.GeometryCorrection(None)

    got = correction.polarization(delta, gamma, alpha, fraction)

    # (sin d cos g)**2 and sin(d)**2 cos(g)**2 round differently; nothing else.
    np.testing.assert_allclose(
        got, _legacy_zaxis_polarization(delta, gamma, alpha, fraction),
        rtol=0, atol=1e-15,
    )
    if 0.0 <= fraction <= 1.0:
        direct = detector.polarization_from_surface_angles(
            alpha, gamma, delta, 0.0, fraction
        )
        np.testing.assert_allclose(got, direct, rtol=0, atol=1e-15)


def test_geometry_correction_polarization_stays_unclipped():
    # An unphysical fraction is passed through, as before the refactor.
    correction = HKLVlieg.GeometryCorrection(None)
    got = correction.polarization(0.5, 0.0, 0.0, 2.0)
    assert got == pytest.approx(_legacy_zaxis_polarization(0.5, 0.0, 0.0, 2.0))
    assert got > 1.0


def test_physical_incidence_is_the_open_closed_interval():
    alpha = np.array([-0.1, 0.0, 1e-9, 0.3, np.pi / 2, np.nextafter(np.pi / 2, 4),
                      np.nan, np.inf])
    expected = np.isfinite(alpha) & (alpha > 0) & (alpha <= np.pi / 2)
    np.testing.assert_array_equal(activearea.physical_incidence(alpha), expected)
    assert activearea.physical_incidence(0.2).shape == ()


@pytest.mark.parametrize(
    "raw, parsed",
    [(None, None), ("cpp", "cpp"), (" NumPy ", "numpy"), ("Numba\n", "numba")],
)
def test_requested_accel_backend_parses_environment(raw, parsed):
    environ = {} if raw is None else {"ORGUI_ACCEL_BACKEND": raw}
    assert _accel_backend.requested_accel_backend(environ) == parsed


@pytest.mark.parametrize("raw", ["", "opencl", "c++"])
def test_requested_accel_backend_rejects_unknown_names(raw):
    with pytest.raises(ValueError, match="ORGUI_ACCEL_BACKEND must be 'cpp'"):
        _accel_backend.requested_accel_backend({"ORGUI_ACCEL_BACKEND": raw})


def test_both_accelerated_modules_read_the_same_variable():
    from orgui.app import _roi_sum_accel
    from orgui.datautils.xrayutils import CTRuc

    assert _roi_sum_accel._ACCEL_BACKEND_ENV_VAR == "ORGUI_ACCEL_BACKEND"
    assert CTRuc._ACCEL_BACKEND_ENV_VAR == "ORGUI_ACCEL_BACKEND"
    with pytest.raises(ValueError):
        CTRuc.set_accel_backend("opencl")
    with pytest.raises(ValueError):
        _roi_sum_accel.set_accel_backend("opencl")
