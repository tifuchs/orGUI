.. _ctr-measurements:

Measured intensities and structure factors
==========================================

Measurement quantity, polarization, and scan metadata
-----------------------------------------------------

The :doc:`/ctr_data_workflow` tutorial demonstrates the preferred loading and
plotting API, NeXus persistence, and explicit migration of legacy ANAROD data.

For new text datasets, use the one-line loader
``CTRCollection.fromCTRFile(path)``. The ``.ctr`` format keeps the useful
ANAROD-style whitespace-separated H, K, L, value, and uncertainty columns but
omits the unused mode column. Leading ``# key: value`` lines declare schema 2,
the stored quantity, polarization state, and column names. An optional trailing
``polarization_factor`` column is retained point by point and split with each
rod. Legacy ANAROD files remain the responsibility of
``CTRCollection.fromANAROD``; the new loader rejects them rather than guessing
missing reduction metadata.

Each ``CTR`` owns a frozen ``MeasurementReduction``. Its ``quantity`` is the
sole definition of what ``CTR.sfI`` and ``CTR.err`` contain:

* ``"structure_factor"`` stores F and its uncertainty in the existing
  arbitrary structure-factor units;
* ``"reflectivity"`` stores the corrected dimensionless flux reflectivity R,
  the fraction of the incident photon flux scattered into the rod, and its
  absolute uncertainty. This is the conventional X-ray reflectivity on every
  rod, specular or not; it is not the squared field amplitude :math:`|r|^2`,
  which differs from it off specular by :math:`\sin\alpha/\sin\beta_\mathrm{out}`.

Legacy constructors and files without this metadata default to structure
factor with unknown polarization provenance. New measurements can record the
incident mixture and outgoing analysis explicitly:

.. code-block:: python

   import numpy as np
   from orgui.datautils.xrayutils.CTRplotutil import (
       CTR,
       CTRScanGeometry,
       MeasurementReduction,
       PolarizationReduction,
   )

   reduction = MeasurementReduction(
       quantity="structure_factor",
       polarization=PolarizationReduction(
           s_fraction=0.7,
           outgoing="unanalysed",
           polarization_factor=np.asarray([0.98, 0.97, 0.96]),
       ),
   )
   rod = CTR(
       (1, 0),
       l,
       F,
       sigma_F,
       reduction=reduction,
       scan_geometry=CTRScanGeometry(
           fixed="in", angle=np.deg2rad(0.3), mirrorx=False
       ),
   )

``s_fraction`` is the incoherent incident s fraction in the local Renaud
basis: one is pure s and zero is pure p. ``outgoing`` is ``"s"``, ``"p"``,
or ``"unanalysed"``. For structure-factor data,
``polarization_factor`` stores the conventional pointwise intensity factor P,
not its reciprocal. ``None`` records P=1. A supplied factor must be finite,
strictly positive, and aligned with the CTR points. Reflectivity cannot carry
this factor because stored R must already contain the selected experimental
correction.

``CTRScanGeometry`` records only the z-mode scan rule. Fixed incidence or exit
uses ``fixed="in"`` or ``"out"`` and an angle in radians in
``(0, pi/2]``. Equal-angle scans use ``fixed="eq", angle=None``. ``mirrorx``
selects the negative-delta scattering branch. Stored six-circle angle records
remain the measured central geometry; the scan rule does not replace them.

Schema-2 NeXus output preserves both metadata records and stores P as a
pointwise dataset. Existing schema-2 payloads that predate these fields still
load with the legacy defaults. ``CTR.fromArray`` and both ANAROD import paths
accept ``reduction=`` and ``scan_geometry=`` overrides.

Copying and point selection preserve the metadata, applying cuts to P and the
six-circle records together with the values and errors. Geometry- or
reduction-aware binning is not defined yet and raises instead of independently
averaging quantities that do not preserve the measurement equation. Existing
kinematical fitting and crystal scaling, difference calculations, collection
scaling, structure-factor resolution convolution, phase/complex-F operations,
ANAROD F export, and symmetry averaging reject reflectivity explicitly. Plot
panels select labels from the stored quantity and F/R datasets cannot share one
axis.

.. _ctr-reflectivity-conversion:

Reflectivity and structure-factor conversion
--------------------------------------------

Converting between the two quantities is a question of scale, not of data
handling: Vlieg (1997) equation (63) relates them by

.. math::

   R = \frac{r_e^2\lambda^2 P_r}
            {A_u^2\,\sin\alpha\,\sin\beta_\mathrm{out}}\,|F_{hkl}|^2 ,

with :math:`A_u` the surface unit-cell area and
:math:`\alpha`, :math:`\beta_\mathrm{out}` the physical incidence and exit
angles in radians at each point. Derive them from the measured angles or
the scan rule. ``CTRScanGeometry`` stores only the rule and any fixed angle.
:func:`orgui.datautils.xrayutils.corrections.measurement.structure_factor_from_reflectivity`
returns :math:`|F_{hkl}|^2` in electron units squared from absolute
reflectivity. Its inverse accepts the same squared quantity.
The relation is kinematical: it does not hold near a bulk Bragg peak, nor below
the critical angle, where the distorted-wave treatment of :doc:`/dwba` applies.

Total-incident-flux measurement contract
----------------------------------------

The correction core and both integration paths provide an explicit alternative
to the legacy peak-flux-density times effective-area convention. New sessions
default to a relative total-flux contract; calibrated output is opt-in and is
labeled separately. Legacy saved configurations retain their old numerical
meaning. This compatibility normalization is deprecated and scheduled for
removal, warns when used, and is no longer selectable in the GUI. Imported
settings remain unchanged until a total-flux mode is explicitly selected.

``corrections.normalization.frame_fluence`` calculates incident photons
:math:`Q_f` in a frame. A rate-like monitor is multiplied by that frame's
exposure; an integrated monitor is not, because its reading already contains
the exposure. The monitor kind and its calibration reference are mandatory
rather than inferred from a counter name. The uncalibrated
``relative_frame_fluence`` helper follows the same exposure rule while keeping
the output on a relative scale.

For a normalized vertical beam profile, incidence angle :math:`\alpha` in
radians and sample length :math:`L` in metres,
``corrections.activearea.illumination_divisor`` returns

.. math::

   H = \frac{f_z f_x}{\sin\alpha},

where :math:`f_z` is the vertical beam fraction on the sample and :math:`f_x`
is an explicitly supplied horizontal intercepted fraction. ``H`` is
dimensionless. It is not the fraction of photons that hit the sample; that
fraction is :math:`f_\mathrm{hit}=f_zf_x`. Built-in profiles evaluate the
finite grazing-incidence limit without clipping the angle.

Given a background-subtracted photon-normalized yield
:math:`Y=N_\mathrm{net}/(Q_f H)`, the pair
``measurement.structure_factor_squared_from_photon_yield`` and
``measurement.photon_yield_from_structure_factor`` applies the existing scan-
mode angular factor and the total-flux prefactor
:math:`K=r_e^2\lambda^2/A_u^2`. Wavelength is in Angstrom and surface
unit-cell area in square Angstrom. Existing ``scale_factor`` and
``structure_factor_squared`` calls keep their flux-density semantics.

The integration dialog stores the exact :math:`Q_f` and :math:`H` arrays used
for every extracted curve, together with applied/not-applied status, monitor
kind and units, beam-profile provenance, detector-arm/ROI geometry and the
scale convention. A rocking reduction always reconstructs from the immutable
polarization-only base curve before applying these divisors; keep, remove and
replace actions therefore cannot compound a correction. Unknown legacy
provenance is rejected rather than guessed.

For calibrated total flux, stationary and rocking results additionally divide
by :math:`K`. Detector efficiency and external transmission are currently
explicit unity assumptions. The numerical contract has an independent
finite-width Gaussian-rod forward test evaluated on calibrated detector rays.
It varies flux, exposure, rate-like/integrated monitors, beam width/offset,
detector arms and ROI clipping, and establishes rocking-grid convergence
before setting tolerances. A finite or clipped ROI is compared with its
resolution-weighted :math:`|F|^2` integral, not with an unrelated point value.

No distributable raw CTR scan with independently calibrated incident flux is
present in the repository. Consequently this validation establishes the
implemented numerical contract but not beamline-specific absolute accuracy.
That still requires a real standard measurement, detector efficiency and
external transmission, and characterization of the in-plane acceptance
:math:`C_\mathrm{det}` when the ROI does not contain the complete peak.

Signed intensity-to-amplitude conversion
----------------------------------------

``CTR.convertToF()`` converts an intensity in arbitrary F-squared units to a
signed amplitude in place:

.. math::

   g(I) = \operatorname{sign}(I)\sqrt{|I|}.

Negative and zero measurements are retained, and the original intensity is
recoverable as ``g(I) * abs(g(I))``. This signed representation is not a phase
or an unbiased physical amplitude estimate. The conversion adds no
normalization or reflectivity-to-structure-factor physics, and therefore
rejects reflectivity-tagged datasets. Make a deep copy first if the original
intensity arrays are also needed.

For a finite input uncertainty :math:`\sigma_I > 0`, the existing ``err``
array is replaced by the effective symmetric interval half-width

.. math::

   \sigma_{F,\mathrm{eff}}
   = \frac{g(I + \sigma_I) - g(I - \sigma_I)}{2}.

This convention is finite at zero,
:math:`\sigma_{F,\mathrm{eff}}(0)=\sqrt{\sigma_I}`, and approaches ordinary
first-order propagation at high signal-to-noise. It summarizes the transformed
interval around the unchanged central value ``g(I)``; it does not make the
near-zero distribution exactly Normal. The implementation avoids subtracting
nearly equal roots for strong measurements. Invalid uncertainties raise before
the CTR is modified.

By default, nonfinite central intensities are removed while all finite signed
points remain aligned with L, polarization factors, angles, and other
pointwise fields. Pass ``excludeInvalid=False`` to preserve the historical
choice of retaining nonfinite points. Auxiliary ``bgI`` and ``ctrI`` intensity
counters receive the same signed-square-root mapping. The collection method
forwards the option and converts each member in place.

CTR NeXus angle and index persistence
-------------------------------------

``CTR.toNXdict`` writes the independent H, K, and L arrays in reference-cell
r.l.u. and the six-circle angle arrays in radians. New payloads carry
``@orgui_ctr_schema=2`` and ``sixc_angles/@unit="rad"``. The loader preserves
each angle column for any number of scan points.

``CTR.fromNXdict(payload, angle_units=None)`` reads the declared angle unit
from versioned payloads. For unversioned payloads, the default preserves
numeric angles as radians, because historical orGUI writers incorrectly
labeled their radian data as degrees. To load genuine external degree-valued
data, use ``angle_units="deg"`` explicitly; ``angle_units="rad"`` also provides
an explicit override. ``CTRCollection.fromNXdict`` forwards this option to
every rod. Unit overrides take precedence over stored labels, and conversions
apply only to the six-circle angles, not the structure-factor phase.

Historical writers also copied H into the K array. The loader preserves the
stored K values: there is no generally reliable way to reconstruct the
original K without independent index information. Correct those files using
trustworthy source metadata before scientific analysis.

See :ref:`api-ctr-measurements` for the metadata classes and
:ref:`ctr-fitting` to fit the loaded rods.
