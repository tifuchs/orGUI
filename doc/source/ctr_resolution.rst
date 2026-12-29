CTR resolution modeling
=======================

``CTRresolution`` models the range of L values contributing to each
measurement at fixed H and K. The optimizer ``opt`` is a
:class:`~orgui.datautils.xrayutils.CTRopt.CTROptimizer`. Use
``opt.set_resolution()`` for a known instrument response or
``opt.fit_resolution()`` to refine its widths. Both leave direct calls
to ``SXRDCrystal.F`` unchanged. See :ref:`ctr-performance-resolution` for
choosing a method and controlling the cost of repeated evaluations.

Intensity and output convention
-------------------------------

For a kinematic rod, the resolution function :math:`R_i` averages
calculated intensity around each measured position :math:`L_i`.

.. math::

   I_{\mathrm{res}}(L_i) =
   \frac{\int R_i(L-L_i)\lvert F(H_i,K_i,L)\rvert^2\,\mathrm{d}L}
        {\int R_i(L-L_i)\,\mathrm{d}L}.

The standalone amplitude helpers return a ``CTRCollection`` whose
``sfI`` stores the effective amplitude

.. math::

   F_{\mathrm{eff}}(L_i) = \sqrt{I_{\mathrm{res}}(L_i)}.

These helpers omit phase and experimental errors from their output.
The optimizer keeps the original measured values and uncertainties for
the residual calculation.

Resolution functions
--------------------

The built-in functions are ``BoxResolution`` and ``GaussianResolution``. Their
effective width is in reciprocal lattice units:

.. math::

   \Delta L = \Delta L_0 + \Delta L_1\lvert\sin(\gamma)\rvert
   + \Delta L_2\lvert\sin(\delta)\rvert.

Here ``gamma`` and ``delta`` are Vlieg detector angles in radians. For a box,
``DeltaL`` is the complete support width. For a Gaussian it is the full width
at half maximum (FWHM). Setting both angle-dependent contributions to zero
creates a constant function; setting all contributions to zero disables
broadening.

For the standalone helpers, angle-dependent models require angle records
on their input collection. For non-specular rods measured at a common
fixed incidence angle, calculate them together:

.. code-block:: python

   ub = HKLVlieg.UBCalculator(crystal.reference_uc, energy=70.0)
   ub.defaultU_GID()
   angle_calculator = HKLVlieg.VliegAngles(ub)
   ctrs.calcAnglesZmode(
       angle_calculator,
       fixedangle=np.deg2rad(0.1),
       fixed="in",
   )

For a specular 00L scan, use ``ctrs.calcAnglesZmode(angle_calculator, fixed="eq")``
so the incidence and exit angles vary together.

Fast convolution on existing points
-----------------------------------

``fast_convolve`` uses only the L coordinates and amplitudes already present
in each rod. It does not interpolate and does not require an equidistant grid.
Local composite-trapezoidal weights account for unequal point spacing, so a
dense part of a scan is not overrepresented merely because it has more points.

At the first and last points the kernel is truncated to the available data and
renormalized. This preserves constant intensity without assuming either zero
intensity or an extrapolation outside the measured range. L coordinates must
be finite and unique within a rod, but they may be in any order.

.. code-block:: python

   from orgui.datautils.xrayutils import CTRresolution

   model = CTRresolution.GaussianResolution(
       delta_l_0=0.015,
       delta_l_1=0.08,
   )
   broadened = CTRresolution.fast_convolve(calculated_ctrs, model)

The fast method approximates the convolution represented by the existing
sampling. If the kernel is narrower than the local point spacing, it may only
contain the central point and consequently cannot reproduce unresolved detail.

Sampled structure factors
-------------------------

``sample_structure_factor`` reevaluates ``crystal.F`` around every requested
point and is slower but does not depend on the density of the input L samples.
It uses Gauss-Legendre quadrature for a box and Gauss-Hermite quadrature for an
unbounded Gaussian. The quadrature order must be a positive odd integer and
defaults to 25.

.. code-block:: python

   sampled = CTRresolution.sample_structure_factor(
       data_positions,
       crystal,
       model,
       quadrature_order=25,
   )

The central point's gamma determines the width of all quadrature samples for
that point; the same applies to delta when ``delta_l_2`` is nonzero. H and K
remain fixed. This implementation therefore models only out-of-plane L
resolution.

Controlling resolution cost during fitting
------------------------------------------

Both ``set_resolution`` and ``fit_resolution`` accept the following options.
For example, to convolve a fixed Gaussian with an FWHM of 0.015 L r.l.u.
and store up to two million weights, use

.. code-block:: python

   from orgui.datautils.xrayutils import CTRresolution

   opt.set_resolution(
       CTRresolution.GaussianResolution(0.015),
       calculation="convolve",
       gaussian_cutoff=5.0,
       cache_entries=2_000_000,
   )

* ``gaussian_cutoff`` sets the half-width in standard deviations for
  Gaussian convolution. The default is five on either side of each center,
  about 2.12 times the local FWHM. The optimizer normalizes each row after
  truncation. Near a very strong Bragg peak, check convergence against
  ``gaussian_cutoff=None``, which restores full-grid convolution. Boxes retain
  their exact support. The standalone ``fast_convolve`` functions still use
  the full grid.
* ``cache_entries`` defaults to 8,000,000 convolution weights across all rods
  (about 96 MB for values and 32-bit column indices). Each rod gets an equal
  share. A rod that exceeds its share computes one row at a time with the
  same cutoff. Use zero to stream all rows. On an explicit source grid the
  optimizer computes trapezoidal weights before dropping nodes outside every
  window, so gaps between windows do not change the integration weights.
* For ``calculation="sample"``, ``quadrature_order`` sets the number of samples
  per observation. It must be a positive odd integer and defaults to 25.
  Check convergence at higher orders when fitting sharp features. The
  convolution cutoff and weight budget have no effect in this mode.

DWBA resolution during fitting
------------------------------

DWBA fitting broadens a polarization-reduced intensity, not an effective
structure-factor amplitude: the flux reflectivity :math:`R` for R data and the
field intensity :math:`I=|r|^2` for F data, each evaluated at the sampled
geometry. For direct values or either supported resolution mode,
representation conversion happens afterwards:

.. math::

   \widehat R = R_{\mathrm{res}}, \qquad
   \widehat F = \frac{\sqrt{I_{\mathrm{res}}/P}}{|c|},

where P is the central conventional polarization factor for F data and
:math:`c` is the central DWBA amplitude prefactor. Observed F/R values and
their uncertainties are not broadened or converted.

``calculation="convolve"`` evaluates that intensity at the existing measured
points and applies the optimizer's convolution kernel. For dry samples,
point-aligned six-circle records in radians suffice. With water, use a
scan rule in the incident liquid as described in :ref:`dwba-water`. Like
``fast_convolve``, this mode cannot recover unresolved detail between measured
L points.

``calculation="sample"`` applies :func:`sample_intensity` to a live DWBA
callable. H and K remain fixed while the measurement's ``CTRScanGeometry``
generates physical angles for each displaced L sample. If central measured
records also exist, the scan rule must reproduce their physical geometry and
scattering branch. Fixed widths are supported. Fitted widths would regenerate
the quadrature grid on every iteration and are rejected; use
``fit_resolution(..., calculation="convolve")`` for fitted DWBA resolution.

XRR resolution during fitting
-----------------------------

For ``CTROptimizer(..., calculation="xrr")``, both modes average specular
reflectivity after combining the requested polarization channels.
The ``calculation`` argument of ``opt.set_resolution()`` selects how to
perform that average independently of the choice of XRR as the solver.

Convolution uses the measured 00L grid. Sampling requires an equal-angle
scan rule (``CTRScanGeometry("eq")``). The optimizer converts each displaced
L value to a glancing angle in the incident medium. Near the low-L end of
the scan, check that all quadrature nodes correspond to positive, physical
angles. A broad Gaussian can otherwise extend past zero.

When checking the :doc:`XRR approximation <surface_xray_scattering/xrr>`
against DWBA, pass the same ``resolution`` and ``calculation`` settings to
``profile.validate_dwba()`` and ``opt.set_resolution()``.

Fitting resolution widths
-------------------------

Use :meth:`~orgui.datautils.xrayutils.CTRopt.CTROptimizer.fit_resolution`
to include the three resolution widths in the parameter vector.
They are always the first
three parameters, in ``delta_l_0``, ``delta_l_1``, ``delta_l_2`` order, and use
r.l.u. bounds. Angle-dependent widths require cached Z-mode angle records;
calculate them once because they depend on the fixed CTR geometry and
experimental setup, not on the fitted widths.

.. code-block:: python

   from orgui.datautils.xrayutils import CTRopt, CTRresolution

   opt = CTRopt.CTROptAngleCorrection(crystal, measured_ctrs)
   opt.calc_resolution_angles_zmode(angle_calculator, fixedangle=0.1)  # rad
   opt.fit_resolution(
       CTRresolution.GaussianResolution(0.015, 0.08, 0.02),
       lower_bounds=(0.0, 0.0, 0.0),
       higher_bounds=(0.1, 0.2, 0.1),
   )
   opt.prepareFit()
   parameters = opt.get_parameters()

For ``CTROptAngleCorrection``, fit traces label these leading values as
``resolution_delta_l_0``, ``resolution_delta_l_1``, and
``resolution_delta_l_2``. Their estimated standard errors are stored in
``opt.resolution_errors`` after statistics are evaluated. If the local
covariance cannot be estimated, this attribute and all other parameter-error
attributes are cleared to ``None`` rather than retaining values from an older
fit.

``fit_resolution(..., calculation="sample")`` is the default and evaluates
the crystal at quadrature points. Use ``calculation="convolve"`` to convolve
calculated values on the existing L grid instead; this is typically faster for
fits but inherits the sampling limitations of :func:`fast_convolve`. In both
modes, resolution-broadened pre-scale arrays are private implementation state.
The public ``opt.calculated_CTRs`` collection always contains the final
analytically scaled predictions from the most recent successful evaluation,
whether resolution is enabled or not. Its rods retain identifiers, coordinates,
and measurement metadata, but do not copy experimental error bars. Inspect
``opt.resolution`` to determine whether broadening is enabled.

Changing fixed resolution settings invalidates the published prediction.
For XRR, call ``opt.prepareFit()`` again after changing the resolution.
For any calculation, repeat preparation when enabling or disabling fitted
widths because the parameter layout changes.

A complete runnable comparison using the bundled CTR reference data is in
``examples/CTR/ctr_resolution_example.ipynb``.

API reference
-------------

See :ref:`api-ctr-resolution` for the resolution functions, convolution
and sampling methods.
