# /*##########################################################################
#
# Copyright (c) 2026 Timo Fuchs
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in
# all copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
# THE SOFTWARE.
#
# ###########################################################################*/
r"""How much of a diffraction rod a region of interest accepts.

A rocking scan does not measure a whole rod. It intercepts a slice of one,
and the slice is as long as the detector aperture is wide in the out-of-plane
direction: :math:`\Delta l = C_\mathrm{rod}\,(V_u / \lambda A_u)\,\Delta\gamma`
(E. Vlieg, *J. Appl. Cryst.* **30** (1997) 532, equation 20). Its integrated
intensity is therefore **proportional to** :math:`\Delta\gamma`, which is why
:func:`~.measurement.angular_factor` refuses to reduce a rocking scan without
one. A stationary measurement integrates across the whole rod cross-section
and has no such factor.

With a point detector :math:`\Delta\gamma` was a slit setting: fixed for a
whole experiment, and absorbed into the overall scale factor nobody had to
know. On an area detector it is a property of the *region of interest*, and
orGUI sizes regions of interest per detector position
(:func:`orgui.app.ROIutils.calc_corrections` scales them with the projected
sample size and a parallax correction). It is therefore not constant along a
scan, and leaving it out changes the shape of a rod, not only its scale.

This module computes the out-of-plane angular height of the ROI from the
calibrated detector geometry. The rocking reduction measures that height at
the surface-frame azimuth of the peak using the physical ROI edges. The ROI
must collect the full in-plane peak profile throughout the rocking window
(:math:`C_\mathrm{det} = 1`, Vlieg section 2.4). If the in-plane profile is
clipped, the ROI must be widened or repositioned.

.. note::

    Evaluate the acceptance at the actual detector-arm position whenever it
    is known. Arm invariance is not general: a rolled or oblique detector
    changes the projection of the pixel-edge rays onto :math:`\gamma`, and
    realistic counterexamples differ by several percent. Omitting the arm is
    retained only as an explicit compatibility fallback for measurements that
    predate stored arm metadata.
"""

import numpy as np

__all__ = [
    "gamma_range",
    "out_of_plane_acceptance",
    "rectangular_rod_acceptance",
    "pixel_acceptance",
]


def _surface_angles(detector, row, column, alpha, gamma_arm=None, delta_arm=None):
    """Paired surface-frame exit and azimuth angles at detector points, in radian.

    Isolates the one call into
    :meth:`~orgui.datautils.xrayutils.DetectorCalibration.Detector2D_SXRD.surfaceAnglesPoint`,
    whose first argument is pyFAI dimension 1 -- the detector **row**, not a
    horizontal coordinate -- so the ordering is stated once rather than at
    every call site.

    The two coordinates are broadcast against each other first. pyFAI asserts
    that they have the same size, so a scan of per-frame region heights at
    one fixed column -- which is what a rocking integration passes -- would
    otherwise fail inside the extension with ``pos2.size == size``.
    """
    if (gamma_arm is None) != (delta_arm is None):
        raise ValueError("both gamma_arm and delta_arm must be given together")
    row, column = np.broadcast_arrays(
        np.asarray(row, dtype=np.float64),
        np.asarray(column, dtype=np.float64),
    )
    if gamma_arm is None or (
        np.ndim(gamma_arm) == 0 and np.ndim(delta_arm) == 0
    ):
        gamma, delta = detector.surfaceAnglesPoint(
            np.ascontiguousarray(row),
            np.ascontiguousarray(column),
            alpha,
            gamma_arm,
            delta_arm,
        )
        return np.asarray(gamma, dtype=float), np.asarray(delta, dtype=float)

    # Batch one ROI and arm position per curve without forming every
    # arm-by-ROI combination. Custom detectors and configured parallax
    # retain the scalar geometry contract below.
    row, column, alpha, gamma_arm, delta_arm = np.broadcast_arrays(
        row,
        column,
        np.asarray(alpha, dtype=np.float64),
        np.asarray(gamma_arm, dtype=np.float64),
        np.asarray(delta_arm, dtype=np.float64),
    )
    paired = getattr(detector, "surfaceAnglesPointPairs", None)
    if paired is not None:
        try:
            gamma, delta = paired(row, column, alpha, gamma_arm, delta_arm)
            return np.asarray(gamma, dtype=float), np.asarray(delta, dtype=float)
        except NotImplementedError:
            pass
    result = np.empty((2, *row.shape))
    for index in np.ndindex(row.shape):
        gamma, delta = detector.surfaceAnglesPoint(
            np.array([row[index]]),
            np.array([column[index]]),
            float(alpha[index]),
            float(gamma_arm[index]),
            float(delta_arm[index]),
        )
        result[(slice(None), *index)] = np.asarray((gamma, delta)).reshape(2)
    return result


def _surface_gamma(detector, row, column, alpha, gamma_arm=None, delta_arm=None):
    return _surface_angles(detector, row, column, alpha, gamma_arm, delta_arm)[0]


def rectangular_rod_acceptance(
    detector, row, column, row_edges, column_edges, alpha,
    gamma_arm=None, delta_arm=None,
):
    """Angular width in radians of the z-axis vertical cut through a peak.

    Intersect the constant surface-frame azimuth through the peak with all
    four physical ROI edges. Detector roll or displacement can put either
    intersection on a side edge. The ROI is a locally continuous detector
    patch, with each edge crossing the azimuth plane at most once. Return NaN
    for a degenerate or unresolved intersection.

    This is the acceptance the production rocking reduction divides out
    (:mod:`orgui.app.peak1Dintegr`); its result is what the stored correction
    label ``out_of_plane_acceptance`` refers to.

    :param row: Peak detector row in pixels.
    :param column: Peak detector column in pixels.
    :param row_edges: Pair of lower and upper physical pixel coordinates.
    :param column_edges: Pair of left and right physical pixel coordinates.
    :param alpha: Detector incidence in radians, one value per ROI.
    :param gamma_arm: Primary-frame detector-arm elevation in radians.
    :param delta_arm: Primary-frame detector-arm azimuth in radians.
    """
    row, column, low, high, left, right, alpha = np.broadcast_arrays(
        row, column, *row_edges, *column_edges, alpha
    )
    _, azimuth = _surface_angles(detector, row, column, alpha, gamma_arm, delta_arm)
    rows = np.stack((low, low, high, high))
    cols = np.stack((left, right, right, left))
    gammas, deltas = _surface_angles(detector, rows, cols, alpha, gamma_arm, delta_arm)
    # A wrapped angle is continuous near the peak even when delta crosses ±π.
    offsets = np.angle(np.exp(1j * (deltas - azimuth)))
    ends = np.roll(offsets, -1, axis=0)
    zero = np.abs(offsets) < 1e-12
    edge_hits = np.where(zero, gammas, np.nan)
    crosses = ((offsets * ends < 0) & ~zero & ~np.roll(zero, -1, axis=0)
               & (np.abs(offsets - ends) < np.pi))
    if np.any(crosses):
        dy = (np.roll(rows, -1, axis=0) - rows)[crosses]
        dx = (np.roll(cols, -1, axis=0) - cols)[crosses]
        y0, x0 = rows[crosses], cols[crosses]

        def on_edges(values):
            return np.broadcast_to(values, rows.shape)[crosses]

        target, incidence = on_edges(azimuth), on_edges(alpha)
        arm = (None, None) if gamma_arm is None else (
            on_edges(gamma_arm), on_edges(delta_arm)
        )
        # Bracketed secant interpolation converges rapidly for a planar
        # detector. Periodic bisection bounds the error on distorted edges.
        lo, hi = np.zeros_like(y0), np.ones_like(y0)
        flo, fhi = offsets[crosses], ends[crosses]
        hits = np.full_like(flo, np.nan)
        for step in range(48):
            t = ((lo + hi) / 2 if step % 4 == 3 else
                 (lo * fhi - hi * flo) / (fhi - flo))
            gamma, delta = _surface_angles(
                detector, y0 + t * dy, x0 + t * dx, incidence, *arm
            )
            f = np.angle(np.exp(1j * (delta - target)))
            done = (np.abs(f) < 1e-12) | ((hi - lo) < 1e-10)
            hits = np.where(done & ~np.isfinite(hits), gamma, hits)
            if np.all(np.isfinite(hits)):
                break
            same = np.signbit(f) == np.signbit(flo)
            move_lo = same & ~np.isfinite(hits)
            move_hi = ~same & ~np.isfinite(hits)
            lo, flo = np.where(move_lo, t, lo), np.where(move_lo, f, flo)
            hi, fhi = np.where(move_hi, t, hi), np.where(move_hi, f, fhi)
        edge_hits[crosses] = hits
    finite = np.isfinite(edge_hits)
    span = (np.max(np.where(finite, edge_hits, -np.inf), axis=0)
            - np.min(np.where(finite, edge_hits, np.inf), axis=0))
    return np.where((finite.sum(axis=0) >= 2) & (span > 0), span, np.nan)


def out_of_plane_acceptance(
    detector,
    row,
    column,
    row_size,
    alpha,
    gamma_arm=None,
    delta_arm=None,
):
    r"""Out-of-plane angular acceptance :math:`\Delta\gamma`, in radian.

    The exit-angle span between the top and bottom **edges** of a region of
    interest, evaluated at its center column. Edges, not pixel centers: a
    region of ``row_size`` rows accepts photons from ``row - row_size/2`` to
    ``row + row_size/2``, and using the centers would understate the
    acceptance by one pixel.

    The center column is the right place to measure it because the region is
    centered on the rod, and it is the range of :math:`\gamma` over which
    *the rod* crosses the aperture that sets the intercepted rod length.
    Where the detector is rotated enough that the rod does not run along the
    region's columns, this underestimates the span; :func:`gamma_range`
    reports the span over the whole region so the two can be compared.

    :param detector: A
        :class:`~orgui.datautils.xrayutils.DetectorCalibration.Detector2D_SXRD`,
        or anything with the same ``surfaceAnglesPoint`` contract.
    :param row: Center row of the region, in pixels along pyFAI dimension 1.
        Scalar or one value per frame.
    :param column: Center column of the region, in pixels along pyFAI
        dimension 2. Scalar or one value per frame.
    :param row_size: Height of the region, in pixels. Scalar or one value per
        frame -- orGUI resizes regions along a scan, so this is normally an
        array.
    :param alpha: Incidence angle of the frame, in radian.
    :param gamma_arm: Detector arm position, in radian; ``None`` is the
        calibrated position. Give both arm angles or neither.
    :param delta_arm: Detector arm position, in radian; ``None`` is the
        calibrated position.
    :returns: :math:`\Delta\gamma` in radian, broadcast over the inputs and
        always positive.
    :rtype: numpy.ndarray
    :raises ValueError: If a region height is not positive, or exactly one
        arm angle is given.

    .. note::
       Not used by the production rocking reduction, which calls
       :func:`rectangular_rod_acceptance`. Kept as a public analysis and
       diagnostic helper.
    """
    row = np.asarray(row, dtype=np.float64)
    column = np.asarray(column, dtype=np.float64)
    row_size = np.asarray(row_size, dtype=np.float64)
    if np.any(row_size <= 0) or not np.all(np.isfinite(row_size)):
        raise ValueError(
            "the region of interest must have a positive height in pixels; "
            f"got {row_size!r}"
        )
    half = row_size / 2.0
    lower = _surface_gamma(
        detector, row - half, column, alpha, gamma_arm, delta_arm
    )
    upper = _surface_gamma(
        detector, row + half, column, alpha, gamma_arm, delta_arm
    )
    return np.abs(upper - lower)


def gamma_range(
    detector,
    row,
    column,
    row_size,
    column_size,
    alpha,
    gamma_arm=None,
    delta_arm=None,
):
    r"""Exit-angle span over a whole rectangular region, in radian.

    The corner-to-corner :math:`\gamma` extent, as opposed to the
    center-column extent :func:`out_of_plane_acceptance` returns. The two
    agree when lines of constant :math:`\gamma` run along the detector rows;
    they separate when the detector is rotated about the beam, and the ratio
    is a cheap diagnostic for whether the acceptance estimate can be trusted.

    Evaluated at the four corners: :math:`\gamma` is monotonic in both pixel
    directions over a region small enough to hold one reflection, so the
    extremes are corners.

    :param detector: A
        :class:`~orgui.datautils.xrayutils.DetectorCalibration.Detector2D_SXRD`.
    :param row: Center row of the region, in pixels.
    :param column: Center column of the region, in pixels.
    :param row_size: Height of the region, in pixels.
    :param column_size: Width of the region, in pixels.
    :param alpha: Incidence angle of the frame, in radian.
    :param gamma_arm: Detector arm position, in radian.
    :param delta_arm: Detector arm position, in radian.
    :returns: The full span, broadcast over the inputs and always positive.
    :rtype: numpy.ndarray
    :raises ValueError: If a region size is not positive.

    .. note::
       Not used by the production rocking reduction, which calls
       :func:`rectangular_rod_acceptance`. Kept as a public analysis and
       diagnostic helper.
    """
    row = np.asarray(row, dtype=np.float64)
    column = np.asarray(column, dtype=np.float64)
    row_size = np.asarray(row_size, dtype=np.float64)
    column_size = np.asarray(column_size, dtype=np.float64)
    for name, value in (("height", row_size), ("width", column_size)):
        if np.any(value <= 0) or not np.all(np.isfinite(value)):
            raise ValueError(
                f"the region of interest must have a positive {name} in "
                f"pixels; got {value!r}"
            )
    half_row = row_size / 2.0
    half_column = column_size / 2.0
    corners = [
        _surface_gamma(
            detector,
            row + dr * half_row,
            column + dc * half_column,
            alpha,
            gamma_arm,
            delta_arm,
        )
        for dr in (-1.0, 1.0)
        for dc in (-1.0, 1.0)
    ]
    stacked = np.stack(np.broadcast_arrays(*corners))
    return np.max(stacked, axis=0) - np.min(stacked, axis=0)


def pixel_acceptance(detector, row, column, alpha, gamma_arm=None, delta_arm=None):
    r"""Exit-angle height of a single pixel, in radian.

    The :math:`\gamma` subtended by one pixel row at the given position: the
    resolution limit of :func:`out_of_plane_acceptance`, and the natural unit
    to express a region's acceptance in. A region of ``n`` rows on a flat
    detector viewed near its normal accepts about ``n`` times this; the ratio
    departs from ``n`` exactly where the detector is oblique, which is the
    effect that makes the acceptance vary along a scan.

    :param detector: A
        :class:`~orgui.datautils.xrayutils.DetectorCalibration.Detector2D_SXRD`.
    :param row: Row of the pixel, in pixels.
    :param column: Column of the pixel, in pixels.
    :param alpha: Incidence angle of the frame, in radian.
    :param gamma_arm: Detector arm position, in radian.
    :param delta_arm: Detector arm position, in radian.
    :returns: The angular height of that pixel, broadcast over the inputs.
    :rtype: numpy.ndarray

    .. note::
       The special case ``row_size = 1`` of :func:`out_of_plane_acceptance`,
       to which it delegates. Not used by the production rocking reduction.
    """
    return out_of_plane_acceptance(
        detector, row, column, 1.0, alpha, gamma_arm, delta_arm
    )
