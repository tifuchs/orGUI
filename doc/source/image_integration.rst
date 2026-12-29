Image Integration
=================

orGUI integrates detector images by calculating detector coordinates for the
requested reciprocal-space feature, placing a region of interest (ROI) at that
position, and summing the detector intensity with optional background and
correction handling. Integration results are written to the active Nexus
database file.

.. toctree::
   :maxdepth: 1

   scan_mode_equivalence

The executed :doc:`scan_mode_equivalence` notebook compares stationary,
rocking and HKL-map integration on synthetic detector data generated from
smooth RuO2/TiO2 thin-film CTRs. It uses 17.7 keV for the geometry and
17,700 eV for atomic dispersion. Separate controls test normalization and
resolution. A three-frame illustration marks the stationary and rocking ROIs
and compares zero, uniform and oblique gradient Poisson backgrounds. The uniform
background example has a peak-pixel signal-to-noise ratio of one.
The noiseless control compares the original full-detector stationary aperture
with the smaller ROI, displaying the latter's peak-capture loss explicitly.

All three techniques use the same noisy detector counts. Stationary integration
uses the central frame of each scan. Rocking integration and HKL reconstruction
use all 161 frames.
The comparison below subtracts the known background mean and retains the
original observed photon counts as the variance. Stationary and rocking error
bars are read from the saved app integration results, using its ROI-mean
polarization convention. The map is produced through correction, mapping,
checkpointing and HDF5 finalization, then reduced by the structure-factor
scripting API. That API returns no integrated uncertainty, so map points have
no error bars. The notebook does not replace this missing production behavior
with a separate uncertainty calculation.
The gray curve shows the pointwise film CTR. Dotted lines join each
technique's noiseless results. The lower panels show deviations from those
results, separating photon noise from differences in L resolution.

.. figure:: _static/scan_mode_equivalence/noisy_ctrs.png
   :alt: Noisy CTRs with saved stationary and rocking error bars; map integral uncertainty is unavailable.
   :width: 100%

   Integrated RuO2/TiO2 (1,1,L) CTRs for zero, uniform and oblique gradient
   backgrounds. The stationary and map markers are shifted by −0.012 and
   +0.012 r.l.u. respectively for display. The intensity scale is linear
   below 100 electrons² to show the full one-standard-deviation error bars
   for stationary and rocking integration. Map uncertainties are unavailable.

Sample-shape interception
-------------------------

Open ``Beam and sample corrections ...`` for a single editor with ``Sample``,
``Vertical beam``, ``Horizontal beam`` and ``Diagnostics`` tabs. In ``Sample``,
enable the exact shape overlap. Select a rectangle, circle (diameter), or
simple polygon. Dimensions, polygon coordinates and sample-origin displacement
are in mm; orientation and reference angles are degrees. Polygon rows accept
``x y`` or ``x,y`` pairs, with optional ``#`` comments. The supplied polygon
origin is preserved. Self-intersections, repeated vertices, overlapping edges,
zero area and nonpositive dimensions are rejected.

Rectangle length and width are shared with the existing 1D footprint settings;
there is one size entry per dimension. An enabled shape's saved dimensions take
precedence over conflicting legacy size copies on load. With exact overlap
disabled, legacy dimensions and numerical conventions are retained. Circles
show one diameter; polygons use their vertices. OK validates and accepts all
tabs together; Cancel, Escape and window close restore the previous settings.

Configure the vertical and horizontal beam profiles on their respective tabs.
The explicit 1D horizontal-interception choice is shown only when exact shape
overlap is disabled. Both profiles support
Gaussian, top-hat, trapezoidal, smoothed top-hat, generalized-normal, skew-normal
and measured density profiles. Analytical width parameters and profile offsets
are micrometres; flatness and skew are dimensionless. Measured file coordinates
use the selected mm or micrometre unit. Each density is normalized independently;
the imported absolute count scale cancels. Measured data have zero density
outside their saved table support and negative density values are rejected.

The normal workflow is sample shape and dimensions, then azimuth, then angular
alignment. A centred rectangle has one alignment field: ``Omega reading when
the sample's long edge is parallel to the beam (deg)``. Parallel means a 0-degree
edge angle; perpendicular means 90 degrees. For polygons the field refers to
the supplied polygon x axis rather than a long edge. A centred circle needs
no orientation field. Alignment readings are degrees even if an override
counter supplies radians.

If the sample edge follows a known crystal direction, click
``Set from crystal direction…`` below the alignment field. Enter the
direct-lattice indices in the ``u``, ``v`` and ``w`` spin boxes, then click
``OK``. The initial direction is ``[1 0 0]``. Negative and fractional
indices are supported. For a square, use the direction of the L edge. For a
polygon, use the direction of its positive x axis. The current lattice
and U matrix, at the configured chi and phi, give the omega at which the
direction's in-plane projection points along the beam. A surface-normal
direction has no defined azimuth. Applying the result sets the parallel
reading in degrees and the Vlieg rotation sign to ``-1``.
This action is available for acquisition omega and fixed Vlieg omega.
For an off-centre sample the button is below the shape orientation in
``Off-centre sample`` and preserves the placement reference and offset.
Repeat the action to recalculate after changing the crystal orientation.

By default, incidence and azimuth use the acquisition
angles returned by ``getMuOm()``: mu/configured alpha and omega (minus theta),
in radians internally. A ``mu`` scan varies incidence at fixed azimuth; a
``th`` scan varies azimuth at configured incidence. This flat-surface overlap
model treats azimuth as rotation about the surface normal, without a separate
confirmation checkbox.

``Manual angle overrides`` names the default source for each angle:
``mu (scan axis)`` during a mu scan, otherwise ``mu (configuration)``, and
``omega = -th (scan axis)`` during a th scan, otherwise the th scan readback.
These labels refresh when the loaded scan changes. Counter and fixed choices
are available for either angle. A counter override uses its exact loaded name
and declared deg/rad unit; fixed angles are entered in degrees. Overrides affect
footprint overlap, while diffraction geometry retains its acquisition angles.
The controls also specify the sign mapping increasing azimuth readings to
right-handed geometric rotation about the surface normal (``+1`` or ``-1``).
Acquisition order is retained. A scalar readback broadcasts; an array must
contain one value per frame. Missing override counters fail with an explanatory
error. Existing saved counter sources, signs and numeric references are retained.

For centred samples the edge angle uses the single parallel reading
:math:`\omega_\parallel`:

.. math::

   \theta_{edge} = s\,(\omega-\omega_\parallel), \qquad s=\pm1.

Existing saved settings use ``reference_azimuth_deg`` and ``orientation_deg``.
The editor derives :math:`\omega_\parallel=\omega_{ref}-s\,\theta_{offset}`
without changing the saved pair on load or wrapping the angle. This conversion
also holds for negative signs and asymmetric polygons. Editing the single field
keeps the placement reference and sets
:math:`\theta_{offset}=s\,(\omega_{ref}-\omega_\parallel)`. Reversing the sign
for a centred sample keeps its parallel reading fixed. The saved representation
remains compatible with existing configurations.
For a rectangle whose width W exceeds its length L, the long edge follows the
local y direction: the conversion adds 90 degrees to the saved x-axis
orientation, and its inverse subtracts 90 degrees. Equal dimensions use the
L direction. Dimension changes update the displayed alignment direction
without changing the stored mounting orientation.

``Off-centre sample`` contains the origin displacement in reference beam x/y
coordinates (mm), placement reference azimuth, shape orientation at that
reference, and profile-alignment incidence. It is collapsed for centred samples
and opens automatically when loading nonzero offsets. Collapsing changes
visibility only: offsets, both angular controls and the calculation are retained.
With nonzero offsets, these separate placement controls replace the single
centred alignment field, even when the section is collapsed.

For an off-centre sample, :math:`\psi=s\,(\omega-\omega_{ref})` rotates its
origin displacement and :math:`\theta_{shape}=\theta_{offset}+\psi` rotates
its outline. Changing the placement reference changes the origin's orbit as
well as its orientation, so replacing this reference by the parallel reading
would change the geometry. Changing the sign retains the separate placement
parameters. These footprint references are independent of the diffractometer's
``azimuthal_reference`` setting.

At the reference incidence/readback, the profile centre/offset aligns the shape
origin. The displacement from the rotation axis is fixed to the sample and
rotates with it. The resulting axis alignment is fixed in laboratory beam
coordinates as incidence changes; no unrecorded translation is inferred.
Alignment incidence defaults to the first valid source-frame
incidence and is saved with the applied correction. An explicit reference
incidence is useful when an off-axis sample was aligned at a different incidence;
it only affects the vertical axis alignment for nonzero x displacement.

The ``Live diagnostics`` panel on the right shows the 2D beam density and sample
outline beside every settings tab. Incidence and azimuth each offer ``Scan
readout`` or ``Manual override`` in degrees. Scan readout follows the angle
sources configured on the Sample tab; choose a source frame or change the
selected scan/frame in the main window. Manual preview angles do not change
the applied correction settings. Edits to either beam profile, sample geometry
or alignment redraw the image after a short debounce. Automatic updates run
only while the dialog is visible and either it or the main orGUI window is
active. Image navigation in the main window therefore updates the preview
without an extra click in the dialog. Returning to either window refreshes
pending changes. Invalid inputs clear the image and show an inline explanation.

The diagnostics tab retains the explicitly calculated intercepted-fraction and
illumination curves. ``Calculate preview`` sweeps azimuth about the preview
angle. ``Preview loaded source frames`` instead uses the actual frame incidence
and resolved readback, including correction overrides. Live image updates do
not run this full-scan calculation. Calculation progress can be cancelled.
The diagnostics tab also contains the
overspill warning threshold. Overspill exceeding the selected
threshold produces an aggregated warning during correction. Frames with invalid
incidence or zero overlap receive NaN divisors and propagate as excluded data;
an entirely unusable scan fails. Very small positive incidence is evaluated
directly on the surface.

Normalization and scientific convention
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Let x follow beam propagation projected onto the flat sample, y be transverse,
and x cross y be the surface normal. Positive azimuth is right-handed about that
normal. Internal lengths are metres, angles radians, and beam densities have
units m\ :sup:`-1`. For normalized independent profiles :math:`p_z,p_h`,

.. math::

   H(\alpha,\psi) = \int_{S(\psi)}
       p_z(z_{axis} + x\sin\alpha)\,p_h(y_{axis}+y)\,dx\,dy,
   \qquad f_{hit}=\sin\alpha\,H.

The total-flux convention divides each frame by H and its incident fluence Q
before angular aggregation. Selecting a shape preserves the selected flux
normalization convention. Calibration still requires the explicit total-flux
reference. For the legacy density/area convention, the effective area is
:math:`A_{eff}=H/(p_{z,max}p_{h,max})` and the applied dimensionless divisor is
:math:`A_{eff}/A_{sample}`. ``activeArea(alpha, azimuth)`` exposes the effective
area in m\ :sup:`2`; moving samples require the actual readback azimuth in radians.
The legacy beam-flux input denotes peak density for this effective-area contract.

The overlap is evaluated over transformed polygon sections or exact circle
chords with controlled quadrature. Independent separable beam profiles still
require a joint clipped overlap over a rotated shape. A 10 mm square at 0.36 deg
incidence with a 160 micrometre FWHM vertical Gaussian and a normalized 20 mm
horizontal top hat intercepts 0.178090128539 at edge orientation and
0.178155252900 at 45 deg. With a narrow centred horizontal beam, the limiting
fractions are 0.356180257078 and 0.486812529405.

Rectangle and polygon sections use a local unit interval for each quadrature
piece, with edge heights interpolated directly in that interval. This resolves
thin corner sections near beam alignment without rounding the sample azimuth
or replacing the shape by an aligned rectangle.

Saved settings and curve replacement
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Configuration snapshots retain versioned shape settings and normalized measured
data, so relocated profile files remain usable. INI files can supply optional
``[SampleInterception] settings`` JSON; see the commented example in
``examples/config_minimal``. Its geometry fields use metres, profile width/offset
fields micrometres, and angle fields explicitly ending in ``_deg`` use degrees.
The vertical profile and correction enablement remain the shared controls.

Extraction saves the applied divisor, intercepted fraction, physical incidence,
raw readback in radians, validity, estimated numerical error, method, alignment,
and profile provenance alongside an immutable base curve and variance.
Stationary and rocking extraction evaluate sample interception only for source
frames with usable ROI data in at least one selected line or intersection, and
reuse those factors across lines and curve batches within the job. Zero or
negative background-subtracted intensity still counts as data; no peak-window
cut is applied to rocking curves. Alignment references are resolved from the
full scan before selecting frames. The saved ``interception_required`` mask
identifies the selected frames; unneeded factors remain NaN at their original
frame indices, with ``interception_valid`` false. Older records without that
mask retain their existing interpretation.

For all named beam profiles and measured profiles, the installed native kernel
evaluates batches of up to 256 distinct acquisition geometries with the Python
GIL released. Rectangle, circle and polygon samples use the same surface-chord
geometry and quadrature error checks as the Python calculation. Automatic
worker selection uses native threads for sufficiently large batches and avoids
their overhead for aligned rectangles with analytical interval probabilities.
Progress and cancellation are checked
between batches. Trapezoidal/triangular, smoothed top-hat, generalized-normal
and skew-normal profiles preserve the configured centering and offsets.
Native Gauss--Kronrod quadrature adaptively subdivides difficult panels, with
up to 200 subintervals per integral. Numerical profile interval probabilities
contribute their estimated error to the overlap error; tails are not cut off.
Arbitrary other SciPy distributions and custom profile subclasses retain the
Python path. Frames whose native calculation cannot meet the tolerance are
retried with the existing adaptive SciPy calculation. Builds
without the optional native module also retain the Python implementation.

The numerical ``overlap`` API accepts ``workers=1`` for serial native execution
or a positive worker limit; the default ``workers=0`` selects automatically.
Compare the reference and native implementations with
``python -m benchmarks.benchmark_sample_interception_native`` from the source
checkout. The benchmark checks agreement before reporting timings and counts
adaptive fallback frames.

``Keep stored``, ``Remove stored`` and ``Apply / replace with current settings``
rebuild from that base, preserving normalization and propagating errors by the
same divisor. Repeating replacement is idempotent. Changing a moving readback
source or its unit requires re-extraction; changing geometry, sign or reference
may reuse the recorded source. Replacing a 1D correction with a moving shape
also requires source angles that the earlier record may not contain.

The curve container retains schema 3 with distinct
``shape_interception_total_flux_v1`` / ``shape_interception_legacy_v1`` algorithms.
The previous rocking reducer rejects these algorithm names. Requested settings
use layout version 4 when shape settings exist. Existing settings and 1D curves
retain their previous conventions and layout. Reconstruction continues its
existing illumination policy.

This model assumes a flat sample, separable beam densities and representative
angles per frame. It does not integrate unmeasured motion within an exposure or
model exit absorption, scattering from sample sides or a nonseparable 2D beam.

Diagnostic notebook
~~~~~~~~~~~~~~~~~~~

The runnable notebook compares beam profiles for a 10 mm square in mu and th
scans, including the applied multiplier and the effect of transverse clipping.

.. toctree::
   :maxdepth: 1

   sample_interception_diagnostics

Stationary Reciprocal-Space Integration
---------------------------------------

The ``hklscan`` tab integrates a stationary scan along a reciprocal-space line:

.. math::

   \vec{H}(s) = \vec{H}_0 + s\vec{H}_1

The vectors :math:`\vec{H}_0` and :math:`\vec{H}_1` are entered in reciprocal
lattice units. For each image, orGUI calculates the intersections of this line
with the Ewald sphere and converts the valid intersections to detector
coordinates. The two possible intersections are handled as separate S1 and S2
trajectories.

This mode is the usual choice for crystal truncation rods in stationary
rotation scans. To preview the calculated ROI positions, enable
``View -> show ROI``.

Use ``Integration lines…`` to integrate several lines in the same scan. Each
row has a unique ID and its own :math:`\vec{H}_0` and :math:`\vec{H}_1` in
r.l.u. An empty table uses the existing single-line controls. Images are read
once for all lines and intersections; extracted stationary counters stay in
memory until results are saved one line at a time. The ROI preview continues
to show the line in the existing controls.

Fixed-Pixel Integration
-----------------------

The ``fixed`` tab integrates a detector ROI at a fixed pixel position through
the scan. The same detector coordinates are used for each image, while orGUI
records the corresponding reciprocal-space coordinates and diffractometer angles
for the active scan state.

This mode is useful when the desired detector region is selected directly from
the image rather than from a reciprocal-space trajectory.

Rocking Reciprocal-Space Integration
------------------------------------

The ``rocking hklscan`` tab integrates multiple ROIs through a rocking scan.
The ROI centers are sampled along the reciprocal-space line
:math:`\vec{H}_0 + s\vec{H}_1`; each sampled coordinate is converted to a
detector position and integrated across the rocking scan.

Rocking integration is often a better choice for quantitative CTR extraction
because the rocking dimension helps separate the CTR signal from broad or
environmental background. It is more computationally expensive than stationary
integration.

Edits in ``Integration lines…`` apply to both stationary and rocking scans by
default, so the same rods are available when switching modes.

``Integration lines…`` also accepts several rocking lines. ROI sizing and
detector-resolution sampling are resolved separately for each line, using the
shared ROI/background settings and selected intersection. Results remain
separate rocking groups so each line can be selected in the rocking reducer.
Saved line IDs, sampled-point indices and effective step sizes identify the
original points even when a line has no detector coverage or masked points
are omitted.

To restrict each ROI to its predicted peak, open **Config → Rocking integration
window…**, select **Limit to predicted peak** and enter the **Half-width**
in motor degrees. A value of 5 includes both
endpoints of the interval from −5° to +5° around each prediction. A value of
zero selects exact angle matches. Theta windows repeat every 360° and mu
windows follow the linear mu axis. Leaving the box clear uses the full scan.

Windowed extraction reads an image once whenever at least one ROI needs it.
Several lines together can cover the entire scan even when each ROI needs
only a few frames. Saved curves keep their original frame indices and shapes.
Unmeasured positions read as NaN. The line's ``coverage`` group records the
measured intervals, including repeated visits.

With full scan coverage, extraction preallocates each line's raw-counter, geometry and
core corrected-curve datasets. One persistent worker pool fills two bounded
frame buffers while the collecting thread writes whole line/frame blocks
directly with HDF5. There is no separate intermediate counter store. Storage
chunk dimensions follow the actual frame/curve access patterns; they do not
limit each write to a small number of ROIs.

Geometry and correction-dependent fields are finalized in bounded curve
tiles after extraction. Raw counters are already in place and are not
rewritten. The NXdata display and reduction provenance can refer to the same
immutable HDF5 counter through hard links. Additional ``Cfactors_croi_pix``,
``Cfactors_bgroi_pix`` and, when a background image is used,
``bgimg_croi_pix``/``bgimg_bgroi_pix`` retain the exact pixel-count denominators.
The later angular reduction still uses each curve's complete scan axis.

The output datasets remain under a private job group until their line is
complete; publication moves HDF5 links without copying arrays. Fully masked
rows are compacted and trimmed once. Cancellation retains completed lines
and removes unpublished results. A failed source read aborts extraction
before any line is published. Deleting incomplete HDF5 datasets does not
necessarily shrink the database file.

The full-scan extraction array budget includes both frame buffers, simultaneous worker
counter arrays and one contiguous write transpose. Detector images,
backend-owned allocations, shared detector maps and application state remain
outside this budget. The worker count and frame batch are reduced together
when needed. Curve finalization has its own conservative allocation estimate
and runs after the frame buffers have been released.

Under **Config → ROI integration RAM limit**, set the per-job budget in MiB.
The limit is shared across all lines, frame workers and counters and is saved
as a local application preference. For windowed extraction, the planner
accounts for geometry, detector and worker buffers, packed counters, and
workspace for HDF5 writing and curve finalization. With automatic storage it
can retain the packed results in RAM or write bounded batches directly to
the destination HDF5 file.

Scripts can set line collections and execution limits explicitly::

    from orgui.app.scan_integration import BatchOptions

    window.scanSelector.set_integration_lines("rocking", [
        {"id": "rod_10", "H_0": [1, 0, 0], "H_1": [0, 0, 1]},
        {"id": "rod_01", "H_0": [0, 1, 0], "H_1": [0, 0, 1]},
    ])
    window.scanSelector.set_integration_options({
        "rocking_scan": {"peak_window_half_width_deg": 5.0},
    })
    window.rocking_batch_options = BatchOptions(memory_mib=4096, storage="auto")
    window.roPkIntegrTab.rocking_batch_options = window.rocking_batch_options
    window.rocking_extraction()

Set ``peak_window_half_width_deg`` to ``None`` in ``set_integration_options``
to restore full scan coverage. Passing ``None`` to ``rocking_extraction``
uses the current setting.
In windowed mode, an explicit ``frames`` value limits the maximum batch width.
Omitting it lets the planner use the available budget up to the full scan.

For fixed detector pixels, pass one predicted motor position per ROI in
``peak_centers_deg`` to ``rocking_static_extraction``. For a theta scan,
detector acceptance uses the incidence measured at the nearest source motor
position. The dataset ``rois/alpha_at_peak_deg`` stores that incidence in
degrees. When two positions are equally close, the first acquired frame wins.
Full fixed-pixel extractions can also be opened by pixel ROI index. If the
extraction has no predicted peak, enter a motor-angle reference when adding
windows, or supply one reference per ROI in the imported window table.
These references place the windows. Measured peak geometry is required to
publish canonical reflectivity.

The 1D peak editor can reload a single curve's saved signal and background
windows from a DAT, CSV, or NumPy file at the same reference angle. To
interpolate windows onto different peak positions, supply at least two
reference angles in degrees, with one row per distinct angle.

New extractions store the external exit circle in degrees and mark it with
``gamma_angle_frame="external"`` on the angle group (``sixc_angles`` or
``rois``). The reciprocal-space calculation uses crystal angles. A measured
fixed-pixel ray below the critical angle remains available even when the
kinematic structure factor cannot be determined. For older fixed-pixel
data with refraction, a stored crystal exit of zero cannot identify the
original external exit.

For theta and mu rocking scans in the z-axis geometry, orGUI takes a cut at
constant surface-frame azimuth through the peak and intersects it with all
four edges of the extracted ROI. The side edges can limit the acceptance on
a rolled detector. The exit-angle span between the intersections, in radians,
scales both the squared structure factor and its counting error. This estimate
requires the ROI to collect the full peak in the in-plane direction throughout
the selected rocking window. Widen or reposition an ROI that clips the
reflection in that direction. Schema-4 extractions preserve the
detector under ``detector_arm/detector_calibration`` with an HDF5 hard link,
so replacing the editable configuration preserves the calibration used for
reduction. The value of ``reduction/@detector_acceptance_method`` is
``constant_surface_azimuth_aperture_edges``. The rocking Lorentz and rod
factors use the z-axis model.

Detector coordinates are in pixels, with integer values at pixel centres.
A slice ``[start, stop)`` spans the physical edges ``start - 0.5`` and
``stop - 0.5``. A one-pixel ROI dimension selects the nearest row or column,
with exact ties rounded to the even index when both pixels are available.

Earlier extractions could select row 10 for a centre at ``y = 10.7``.
That row ends at 10.5, so the acceptance check rejects the point and
leaves ``F2_hkl`` and ``F2_hkl_errors`` undefined. The same issue can occur
along x. **Re-extract affected curves from the original detector images**
and repeat the rocking integration. Repeating the reduction alone or
editing the saved bounds cannot recover counts from the adjacent pixel.

For older files without saved edges, orGUI uses the historical ROI rounding
convention when the stored position, clipped size and detector dimensions
identify a unique interval. Ambiguous intervals produce an invalid width.
The reduction records the source of its bounds and detector-arm positions.
For reconstructed apertures, ``reduction/detector_acceptance_bounds_ambiguous``
identifies points for which multiple intervals fit the stored size and center.

Either ``"stationary"`` or ``"rocking"`` updates both lists by default. Scripts
can pass ``shared=False`` to update only the named mode. Line collections
survive configuration save/reload. When only one saved mode has lines, that
list is restored for both modes; two distinct nonempty saved lists are
preserved until edited. Configurations without any lines select the existing
single-line workflow. Batch limits do not change scientific corrections and
are reduced automatically when the estimated working arrays exceed the
budget. Application state needs additional RAM. Existing ``rocking_integrate`` calls still accept and
use their supplied geometry. Explicit ``get_all_ro_curves()`` calls continue
to return all curves; the normal reduction workflow uses bounded reads.

.. warning::

   A ***critical bug*** was fixed that affects rocking-scan ROI integration.
   Versions up to and including v1.5.0
   under-subtracted the background when more than one one-dimensional
   background ROI was used (including the default ``Add All`` configuration).
   They also used inconsistent ROI endpoint weights and, in some cases,
   incorrect propagated uncertainties. Consequently, previously saved rocking
   ``croibg`` and ``F2_hkl`` intensities and their errors are incorrect. The effect is most
   severe for background-dominated reflections and integrations with multiple
   background ROIs (underestimates the background).

   To recover an affected result, repeat the final rocking integration with the
   corrected version. The Nexus database retains the source rocking ROI curves
   (``rois/croibg`` and ``rois/croibg_errors``) and the one-dimensional ROI
   definitions, so the detector images do not need to be integrated again when
   those source datasets are still available. Retain or clearly label the old
   measurement rather than treating it as comparable with the regenerated one.

ROI summing uses the C++ acceleration backend by default. See
:doc:`acceleration_backends` for the process-global backend selector and the
optional Numba ROI backend.

Rocking Bragg Integration
-------------------------

The ``rocking Bragg`` tab calculates detector coordinates for Bragg peak
positions from the current crystal, UB matrix, detector calibration, strain, and
scan state. Valid Bragg positions are then integrated as rocking-scan ROIs.

Masks, Backgrounds, and Corrections
-----------------------------------

The image-view mask tool can be used to mask detector pixels before
integration. Center ROIs and background ROIs are defined from the ROI controls
on the scan selector. Background subtraction is performed from neighboring
background regions or from a compatible background image when configured.

Solid-angle and polarization correction factors can be applied during
integration. The current implementation records the applied ROI sizes,
reciprocal-space coordinates, detector coordinates, and relevant scan metadata
with the integrated intensities.

The **polarization correction follows the detector arm**. In per-pixel mode,
both ROI integration paths adjust the calibrated correction by the ratio of
the mean inverse polarization at the measured arm position to that at the
calibrated position. This factor is exactly one at the calibrated position.
For example, at the detector centre in a specular scan with the arm following
the reflection in the plane of polarization, the correction for a fully
polarized beam increases by about 3 % at a scattering angle of 10 degrees,
11 % at 18 and 33 % at 30 relative to a direct-beam calibration.
Reciprocal-space reconstruction applies polarization per pixel at the
calibrated detector position and rejects scans with a moving detector arm.

In **Corrections and normalization → Detector signal**, polarization offers
two ROI integration methods:

* **Per-pixel polarization (default)** preserves the existing valid-pixel
  average and arm correction. Stationary integration collects polarization
  sums alongside image extraction. Mask-repair acceptance is prepared once,
  avoiding a second serial repair pass after the integration progress ends.
* **ROI center polarization (approximate)** evaluates one inverse polarization
  factor at the signal ROI center, using calibrated pixel coordinates and
  each frame's incidence and detector arm angles. The same scalar scales
  the background-subtracted signal and its uncertainty. It skips the full
  polarization map and the sampled ROI arm correction. This ignores
  variation across the signal and background ROIs; the error depends on ROI
  angular extent and can grow near a polarization minimum.

Both stationary and rocking ROI extraction support these methods. The
selection is saved with the configuration; older configurations default to
per-pixel polarization. Scripts select the approximation with
``set_integration_options({"polarization": True, "polarization_mode": "center"})``;
use ``"pixel"`` for the default. Reciprocal-space reconstruction continues
to apply per-pixel polarization independently of this ROI-only setting.

Fitted Local Background
~~~~~~~~~~~~~~~~~~~~~~~

The optional local background fit supports polynomial degrees zero through
four. Degree zero is constant, degree one is a plane, and higher degrees
include every two-dimensional term of total degree up to the selected order
(for example, degree two includes :math:`x^2`, :math:`xy`, and :math:`y^2`).
The default remains degree one. The selected degree is saved with the ROI
settings and also controls the fitted-background preview.

Only original, unmasked, non-NaN background pixels enter the unweighted fit.
If there are too few independent samples, the fit tries successively lower
degrees. With no usable background samples, no fitted background is subtracted.
Coordinates are centered on the signal ROI; cubic and quartic fits also scale
coordinates over the complete fit support to reduce numerical conditioning
problems. A larger polynomial degree requires more independent background
samples and is not evidence that the physical background has that shape.

Fitted-background counting errors propagate the fit's linear influence
weights. They include repeated pixels in overlapping background regions and
covariance when signal and background footprints overlap. For signal sum
:math:`S`, stored background estimator :math:`B`, and background multiplier
:math:`r`, the propagated variance is

.. math::

   \operatorname{Var}(S-rB) = \operatorname{Var}(S)
       + r^2 \operatorname{Var}(B) - 2r\operatorname{Cov}(S,B).

Original detector counts supply the Poisson variance estimates; these errors
do not quantify bias from an unsuitable background model. Saved versioned
curves retain separate signal/background variances, their covariance, and the
uncertainty convention. Previously saved curves retain their existing values.

For repeated frames with fixed ROIs, the integration reuses an immutable fit
plan built from that job's mask and settings. A change in valid background
pixels rebuilds the affected fit. Moving ROI footprints require a new fit;
cubic and quartic fits therefore cost more on that path.

The Corrections Dialog
~~~~~~~~~~~~~~~~~~~~~~

All corrections are configured in one non-modal dialog, opened with
``Corrections and normalization ...`` on the ``ROI integration`` tab. It stays
open while you work, because an integration is often repeated with a
correction switched on or off.

Below the button, a status line abbreviates the enabled corrections in colour:
``MASK`` (pixel mask), ``SOLA`` (solid angle), ``POL`` (polarization),
``LOR`` (Lorentz correction), ``FOOT`` (beam footprint) and
``NORM`` (exposure and monitor normalization). With nothing enabled it reads
*no corrections applied*. Hovering the line explains each abbreviation.

Detector masks are still drawn with the mask tool of the image view, and the
reciprocal-space reconstruction keeps its own settings dialog; both are
reachable from buttons inside the corrections dialog, and the mask, solid
angle, polarization and normalization settings are shared between the two
workflows rather than duplicated.

Geometrical Corrections
~~~~~~~~~~~~~~~~~~~~~~~

``Lorentz correction`` divides out the Lorentz factor :math:`L` and stores the
structure factor. A rocking scan also divides out the rod interception
:math:`C_\mathrm{rod}`:

.. math::

   F^2_{hkl,\mathrm{rocking}} &=
      \frac{I_\mathrm{corr}}{L_\mathrm{rocking} C_\mathrm{rod}} \\
   F^2_{hkl,\mathrm{stationary}} &=
      \frac{I_\mathrm{corr}}{L_\mathrm{stationary}}

The factors are those tabulated for the **z-axis geometry** in Appendix A of
the ANA/ROD manual (E. Vlieg, *J. Appl. Cryst.* **30** (1997) 532), with
:math:`\alpha` the incidence angle (the ``mu`` circle), :math:`\delta` the
in-plane and :math:`\gamma` the out-of-plane detector angle:

.. math::

   L_\mathrm{rocking} &= \frac{1}{\sin\delta\,\cos\alpha\,\cos\gamma} \\
   L_\mathrm{reflectivity} &= \frac{1}{\sin 2\alpha} \\
   L_\mathrm{stationary} &= \frac{1}{\sin\beta_\mathrm{out}} \\
   C_\mathrm{rod,rocking} &= \cos\gamma

The three Lorentz factors are alternatives, not factors to be combined, and
orGUI selects between them by how the scan was measured:

* a **rocking scan** about the sample rotation (``th``) uses
  :math:`L_\mathrm{rocking}`,
* a **rocking scan** about the incidence angle (``mu``), which is how a
  reflectivity curve is measured, uses :math:`L_\mathrm{reflectivity}`,
* a **stationary scan** (``hklscan`` and ``fixed``), integrated across the rod
  on the area detector, uses :math:`L_\mathrm{stationary}` without a rod
  interception factor. Vlieg's stationary expression, equation (54), omits
  :math:`C_\mathrm{rod}` because the detector already integrates across the
  rod. Here :math:`\beta_\mathrm{out}` is the physical glancing exit angle.
  It equals the external detector angle :math:`\gamma` in z-axis geometry.
  For a tilted surface, stationary footprint and exit-angle corrections use
  the rotated surface normal. Canonical reflected-rod values require
  positive physical incidence and exit angles.

Using the rocking-scan factor for a stationary scan, or the reverse, is a
silent scaling error, which is why the choice follows the integration mode
rather than a user setting.

The manual also lists an area correction :math:`1/\sin\delta` "ignoring
footprint and sample size". orGUI does not apply it: the footprint corrections
below evaluate the beam profile and the finite sample size numerically
instead, which is the row the manual marks as calculated numerically.

.. _comparing-scan-modes:

Comparing Scan Modes
~~~~~~~~~~~~~~~~~~~~

A rocking scan and a stationary scan of the same rod are reduced to the same
``F2_hkl`` and may be plotted and fitted together. Verified on simulated data
to a relative :math:`10^{-6}`, the residual being the trapezoidal sampling of
the rocking profile.

Vlieg's rocking-scan expression (equation 42) contains three factors that the
stationary expression (equation 54) does not, and all three are applied:

* the **counting time and monitor**, divided out per frame *inside* the
  rocking integral, so that a varying counting time or a drifting monitor is
  handled correctly and not merely on average. A rocking integration takes
  these from the counters stored with the scan, so it needs a beamline backend
  that lists ``exposure_time`` among its auxiliary counters; a counter that is
  not there is skipped, and what was applied is recorded with the result.
* the **unit of the rocking angle**. The published expressions integrate in
  radian; the motor axis is in degrees, and the factor :math:`\pi/180` is
  applied when ``F2_hkl`` is formed. The stored ``croibg`` and the integration
  interval stay in degrees, the unit they were measured in.
* the **out-of-plane angular acceptance** :math:`\Delta\gamma` of the region
  of interest. A rocking scan intercepts a slice of rod whose length is
  proportional to :math:`\Delta\gamma`, so its integrated intensity is too; a
  stationary measurement intercepts the whole rod cross-section and has no
  such factor. Because ROIs are sized per detector position, this factor is
  not constant along one rocking data set, so leaving it out changed the
  *shape* of a rod and not only its scale.

The **detector solid-angle correction** is treated separately, and does not
reach a structure factor. Summing a region of interest already produces the
complete angular integral, each pixel weighted by the solid angle it subtends,
so dividing by that solid angle again would double-count the detector
obliquity -- 0.7 % for a detector at 1 m and 7 % at 0.3 m, varying across the
detector face, and therefore a rod *shape* error.

The switch remains, because the correction is the right one for a **broad or
diffuse feature**, where a differential cross section rather than an
integrated rod intensity is what is wanted. What it does is scoped:

* it scales the **intensity** counters, as before;
* a new extraction builds a **separate CTR photon curve** from the same
  background-subtracted signal using the polarization correction but not the
  solid-angle correction. ``F2_hkl`` uses that direct curve, so it is the same
  number whether or not the switch was on, without dividing one independently
  estimated region mean by another;
* the **reciprocal-space reconstruction** keeps applying it and does not
  divide it out, since that path forms a differential cross section per pixel.

For a rocking scan both curves are saved when the images are extracted. An
older database has no direct photon curve, so its reduction retains the scalar
solid-angle fallback read from the configuration stored with the scan. If the
old correction state cannot be established, integration warns and leaves it in
rather than guessing.

The Lorentz and rod-intersection terms can both vary through a rocking window.
They are therefore multiplied point by point and averaged with the same
trapezoidal angular quadrature for the saved diagnostic factor means.
To form ``F2_hkl``, their dimensionless product divides the CTR photon curve
and its errors **per frame before integration and background subtraction**:

.. math::

   F^2_{hkl} \propto \frac{1}{\Delta\gamma}
       \int \frac{N(\omega)}{T(\omega) M(\omega)
          C_\mathrm{illum}(\omega) L(\omega) C_\mathrm{rod}(\omega)}
          \,\mathrm{d}\omega .

Here :math:`N` is the polarization-corrected photon count per frame,
:math:`T` is exposure in seconds, :math:`M` is the legacy relative monitor
reading and :math:`C_\mathrm{illum}` is its numerical illumination divisor.
For total-flux curves, the stored :math:`QH` replaces that fluence/illumination
product and is already divided out when the curve is reconstructed; it is
applied only once.

Both :math:`\omega` and :math:`\Delta\gamma` are in radians. A peaked
rocking curve and its nearly empty tails do not sample the same geometry;
dividing the integrated counts by a window mean gives a window-dependent
structure factor when incidence varies during a ``mu`` scan. Constant
geometry gives the same result as before. This correction uses the local
z-axis angular factors; extraction retains its existing ROI-mean
polarization approximation and assumes complete in-plane peak collection.

Each integrated rocking scan stores a ``reduction`` group beside ``F2_hkl``
recording the mode, the angle unit, the ``framewise_lorentz_rod_v1`` angular
correction, which normalizations were applied, the
acceptance that was divided out, whether the direct photon curve or legacy
solid-angle compensation was used, and the active-area assumption, so that a
saved rod can be placed on a common scale after the fact.

The relative squared structure factor ``F2_hkl`` uses the same relative
fluence scale with either setting in the total-flux correction dialog.
Calibrated total flux additionally provides the incident photon count per
frame. An eligible result then also stores the dimensionless flux reflectivity
``R_hkl``. Detector efficiency, external transmission and complete in-plane
collection are recorded assumptions. Historical calibrated results stored
electron-squared values under ``F2_hkl``. The legacy reader uses their saved
wavelength and surface unit-cell area to convert them for plotting.
For stationary measurements the incidence selected for the footprint must
agree with the glancing incidence at the reported reflection. A disagreement
prevents a canonical result at the affected point. A singular angular or
inverse-polarization correction also leaves the corrected result undefined.
New measurements using legacy monitor products or numerical active area
retain their diagnostic intensities. To obtain canonical F², select total
flux with incident-fluence and footprint correction.

This contract has independent simulated forward validation on calibrated
pixel rays, including rate-like and integrated monitors, changing exposure,
moving detector arms, full and clipped regions, measured beam profiles and
rocking-grid convergence. The repository does not contain a distributable raw
CTR scan with independently calibrated flux, so no real-data absolute-accuracy
claim is made. In-plane detector acceptance :math:`C_\mathrm{det}` also remains
an experimental responsibility: the reduction assumes a region wide enough
to contain the complete in-plane peak unless clipping is deliberately retained
as part of the measured resolution integral.

:mod:`orgui.datautils.xrayutils.corrections.measurement` contains the pure
forward/inverse functions and the absolute-reflectivity conversion.
``doc/physics/ctr_structure_factor_physics.tex`` is a typeset reference for
every normalization and integration interval described here.

.. _ctr-counter-names:

Public measurement counters (schema 4)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The measurement result carries ``orgui_schema_version = 4``. For a stationary
trajectory, open ``/<scan>/measurement/<result>/counters``. A rocking line
stores frames under ``/<scan>/measurement/<line>/rois`` and reduced counters
under ``<line>/measurement/<reduction>/counters``. A rocking frame counter is
indexed by ROI and acquisition frame. A reduced counter has one value per ROI.
Rocking window definitions belong to the editable ``<line>/integration``.

For example, with polarization and calibrated fluence, the measurement paths
can include the following groups and counters. Each signal has a matching
``_errors`` field. The actual variants depend on the corrections selected.

.. code-block:: text

   <scan>/measurement/<stationary-result>/
     counters/{croibg_p, croibg_q, C_norm, C_illumination, F2_hkl, R_hkl}
     normalization/
     illumination/beam_profile/
     absolute_scale/

   <scan>/measurement/<rocking-line>/
     rois/{croibg_p, croibg_q, C_norm, frame_angle}
     detector_arm/detector_calibration
     normalization/
     illumination/
     absolute_scale/
     integration/{sig_1, bg_1}
     measurement/<reduction>/
       counters/{F2_hkl, R_hkl}
       counters/integrated/{sig_1, bg_1}
       reduction/{detector_acceptance, detector_acceptance_valid, windows_complete, angular_factors_valid}

The signal name records the operations applied to its stored values, in the
order ``p``, ``s``, one of ``m/e/q``, then ``f``. On rocking lines the signal
counter carries only the pixel corrections; its frame divisors are applied when
the window integrals are formed, so the ``f`` combinations occur only in
stationary results. The out-of-plane acceptance :math:`\Delta\gamma` is not
part of any counter name: it is divided out when ``F2_hkl`` is formed and
listed in that dataset's ``applied_corrections``. The dataset attributes
``applied_corrections``, ``scale_convention`` and ``units`` give the numerical
meaning. The matching ``_errors`` dataset contains one-sigma counting
uncertainties. Each result stores the combinations it uses.

.. list-table::
   :header-rows: 1
   :widths: 26 47 27

   * - Counter or example
     - Stored value
     - Applied corrections
   * - ``croibg``
     - Counts in the center ROI after background subtraction. Values can be negative.
     - Empty list
   * - ``croibg_p``, ``croibg_s``
     - ROI counts with the indicated pixel correction
     - Polarization or solid angle
   * - ``croibg_m``, ``croibg_e``
     - Net counts divided by relative frame fluence
     - Monitor or exposure
   * - ``croibg_q``
     - Bare net detected counts per calibrated incident photon in the frame
     - Monitor or exposure, calibrated scale
   * - ``croibg_f``
     - Net counts divided by the saved illumination divisor (stationary results)
     - Footprint
   * - ``croibg_mf``
     - Net counts after relative monitor and footprint normalization (stationary
       results)
     - Monitor, footprint
   * - ``croibg_psmf``
     - Diagnostic intensity with both pixel corrections and both frame divisors
       (stationary results)
     - Polarization, solid angle, monitor, footprint
   * - ``F2_hkl``
     - Relative squared structure factor, including the mode's geometric corrections
       and the recorded polarization treatment
     - See the dataset's correction list
   * - ``R_hkl``
     - Absolute fraction of incident flux scattered into the rod
     - Calibrated conversion of ``F2_hkl`` to the incident beam channel

Read ``structure_factor_input`` relative to the owning result to find the
reversible photon signal. This takes the place of
``ctr_curve_v3/base/croibg``. For example, ``rois/croibg_p_errors`` gives
the standard deviation that corresponds to the old stored variance.
``normalization/``, ``illumination/``, ``sample_interception/`` and
``absolute_scale/`` record the applicable settings at extraction. Existing
files can be opened in place. **Use a schema-4-capable reader for new files.**
An earlier reader can silently apply legacy normalization when it finds
the unsuffixed ``rois/croibg``. Schema 4 is written by orGUI versions after
1.5.0. Re-reducing historical extractions uses their original correction
convention.

For example, a rate monitor ``ic2`` at 120 counts/s and an exposure of
2 s give a relative divisor of 240 counts. A calibration of 1000 photons
per monitor count gives ``C_norm = 240000`` photons. A net ROI estimate of
48 detected counts gives ``croibg_m = 0.2`` and ``croibg_q = 0.0002``.
The original readings are under ``/<scan>/auxillary/ic2`` and
``/<scan>/auxillary/exposure_time``. The result's ``normalization/components``
and ``normalization/source_paths`` identify the channels used for its divisor.
Paths in ``source_paths`` are relative to the measurement result.
A window sum of ``ic2`` is a statistic of those readings over selected frames.

The pixel-factor counters distinguish a sum over pixels (``Cfactors_croi``)
from the mean used for the ROI (``Cfactor_croi``). Its ``statistic`` and
``mean_denominator`` identify the arm correction and contributing pixel count.
``Pfactor_croi`` records how the inverse polarization factor was evaluated.
In pixel-mean mode, it averages over the calibrated ROI mask and uses the
actual detector-arm geometry at the center ROI. The ``pixel_selection`` and
``arm_correction_region`` attributes identify these choices. When polarization
is the only detector correction, ``Cfactor_croi`` references this factor.
``croi`` and ``bgroi`` carry counts, and their variances and covariance carry
counts squared.
Only finite detector samples contribute to the ROI sums and their measured
pixel counts. For a strip-scaled reference image, its center-to-strip weight
enters the counting variance squared. Missing estimates and their errors are
recorded as NaN.

In a rocking reduction, ``sig_1`` and ``bg_1`` select separate motor windows.
Under ``counters/integrated/sig_1`` and ``counters/integrated/bg_1``, the
``cnts`` stem takes the same correction suffix as the input to the integral.
Each window retains its own uncertainty. Shared frames contribute to the net
variance with the difference of their signed integration weights.
Canonical results require the selected windows to lie within the acquired
motor range and to have coverage throughout. Each selected window must follow
one sweep with finite motor readings. Ascending and descending sweeps are
both supported. A reversal within a window makes its integral ambiguous.
The per-window ``C_norm`` for applied normalization reports the arithmetic
mean of the actual frame divisors in that window. The reduction uses each
frame's divisor before integration.
These integrated intensities carry the motor-axis unit (normally degrees)
times the input intensity unit. Out-of-plane detector acceptance enters
the rocking structure factor after conversion of the angular integral to
radians. A missing acceptance leaves the diagnostic intensity available.
The reduction stores eligible points and their uncertainties. If no point
qualifies it omits ``F2_hkl`` and ``R_hkl``.

Plotting absolute reflectivity
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

In **ROI integrated data**, right-click the saved integration result or its
``counters/F2_hkl`` dataset and choose **Plot absolute reflectivity**. The
action uses the calibration saved with the scan. It is available for
stationary and integrated rocking results reduced with calibrated total flux,
fluence normalization, footprint and the CTR structure-factor correction.
Rocking results also require the detector acceptance correction.
For reductions with a per-point ``reduction/detector_acceptance_valid`` mask,
the plot includes the points with valid acceptance and leaves gaps at the others.

The plot shows dimensionless :math:`R` against the saved trajectory, with
the counting uncertainties propagated from :math:`|F_{hkl}|^2`. For a
stationary specular ROI that collects the full reflected beam, this gives
the background-subtracted reflected photons divided by the incident photons
that hit the sample. If only part of the beam hits, the denominator is the
calibrated frame fluence times the intercepted fraction. For a rocking
scan, the conversion uses the integrated peak and its incidence and exit
angles. It restores the beam polarization factor when the reduction removed
it. Off specular, the fraction refers to the selected diffraction rod.

For calibrated stationary files written with schema 3, the plot reverses the
incidence, exit and polarization factors used by that writer. This recovers
the photon yield on the original footprint calibration, including for a
tilted surface. The physical surface orientation determines which rays are
above the horizon. A new footprint calibration requires re-integration.

Exposure and Monitor Normalization
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For the total-flux convention, ``Normalize integrated intensities`` stores one
fluence divisor :math:`Q_f` per frame. The selected primary monitor must be
declared ``rate-like`` or ``integrated``. A rate-like ion chamber such as an
``ic2`` counts-per-second channel uses
``flux * exposure * monitor / reference``. An integrated monitor already
contains the frame exposure and uses
``flux * reference_exposure * monitor / reference``. Exposure therefore
enters exactly once. The dialog shows the effective formula and units; it does
not infer monitor kind from a counter name.

Without a flux calibration, the same exposure rule produces a relative
fluence and the saved scale remains explicitly relative. The legacy
normalization continues to divide by exposure and by every selected monitor
counter, matching reciprocal-space reconstruction. This compatibility path
is deprecated and scheduled for removal, and logs a warning when used.

In the legacy path, a scan backend that provides no exposure time skips that
part of the normalization. In the total-flux path, missing inputs required by
the selected monitor convention stop extraction. A monitor counter that is
missing, zero or non-finite always stops the integration, since it would
otherwise produce an undefined scale. The dialog lists compatible one-value-
per-frame counters from the loaded scan.

Footprint Corrections
~~~~~~~~~~~~~~~~~~~~~

In the total-flux convention, ``Beam footprint`` uses the vertical beam
profile and an explicit horizontal interception choice, and applies the
dimensionless divisor

.. math::

   H = \frac{f_z f_x}{\sin\alpha},

where :math:`f_z` is the vertical intercepted fraction and :math:`f_x` is the
stated full or fractional horizontal interception. Both :math:`Q_f` and
:math:`H` must be applied before the result may be labeled ``F2_hkl``. The
intercepted photon fraction itself is :math:`f_zf_x`, not :math:`H`.

The legacy ``Beam footprint`` convention applies one numerical active-area
correction that depends
on the incidence angle :math:`\alpha` and on the
vertical profile :math:`p(z)` of the incident beam, normalized to
:math:`\int p(z)\,\mathrm{d}z = 1`. With a sample of length :math:`L` along the
beam, its projected size across the beam is :math:`h(\alpha) = L\sin\alpha`,
and with the sample centered at :math:`z_0`:

.. math::

   C_\mathrm{flux} = \int_{z_0-h/2}^{z_0+h/2} p(z)\,\mathrm{d}z
   \qquad
   C_\mathrm{area} = \frac{C_\mathrm{flux}}{p_\mathrm{max}\,h}

``C_flux_on_sample`` is the fraction of the incident flux that strikes the
sample. It is the overlap integral in the numerator of ``C_illum_area`` and is
stored as a diagnostic. ``C_illum_area`` is the mean of
:math:`p(z)/p_\mathrm{max}` over the projected sample footprint: Vlieg's
numerically illuminated active surface area, up to an angle-independent
normalization. It tends to 1 when a centered sample is small compared with the
beam and falls off as :math:`1/\sin\alpha` once the beam is fully on the
sample.

Integrated intensities are divided by ``C_illum_area`` only. Dividing by
``C_flux_on_sample`` as well would count the same beam/sample overlap twice,
because

.. math::

   C_\mathrm{illum\ area} =
   \frac{1}{p_\mathrm{max}L\sin\alpha}
   \int_{z_0-h/2}^{z_0+h/2}p(z)\,\mathrm{d}z.

This is the one-dimensional form of equations (40)--(41) and (54) of Vlieg
(1997). For a beam that clips a sample edge, the overlap can initially grow
faster than :math:`\sin\alpha`, so the active-area factor can rise before it
turns over to its large-angle :math:`1/\sin\alpha` behavior.

Only the cumulative integral of :math:`p(z)` and its peak value enter these
expressions, so any distribution can describe the beam. The ``options``
button next to the checkbox chooses between an analytical shape and a
measured profile.

Analytical Beam Shapes
~~~~~~~~~~~~~~~~~~~~~~

All widths are entered in micrometers.

``Gaussian``
   The default, and numerically identical to the correction orGUI applied up
   to and including v1.5.0.

``Top hat``
   A beam of uniform intensity, as defined by a slit. ``C_flux_on_sample`` is
   then ``L sin(alpha) / width`` until the sample intercepts the whole beam,
   while the applied ``C_illum_area`` stays at 1 over the same range because
   the entire finite sample sees the peak intensity. Once the full beam is on
   the sample, ``C_illum_area`` falls as ``width / (L sin(alpha))``.

``Trapezoid``
   Two slits of different aperture, entered as the base and flat-top widths.
   A flat top of zero gives the triangle of two matched slits.

``Smoothed top hat``
   A slit-defined beam whose edges are blurred by the finite source size:
   flat in the middle with error-function flanks of the given sigma.

``Generalized normal``
   Density proportional to ``exp(-|z / scale| ** flatness)``. A flatness of
   2 is exactly Gaussian, 1 gives a cusp, and large values approach a top
   hat. This is the one-parameter family for a focused beam that is neither
   Gaussian nor flat.

``Skew normal``
   An asymmetric profile with a Gaussian core, for a beam whose two flanks
   differ. A skew of 0 is Gaussian.

Each shape is scaled to the requested full width at half maximum, so
switching between them changes the shape rather than the width.

Measured Beam Profiles
~~~~~~~~~~~~~~~~~~~~~~

``measured beam profile`` reads a profile measured at the beamline from a
two-column text file and integrates it numerically. Use it when the beam is
asymmetric or has more than one maximum, which no analytical shape with one
or two parameters can represent.

Measuring the Beam Profile
~~~~~~~~~~~~~~~~~~~~~~~~~~

A sample height scan measures the beam profile directly. As the sample edge
cuts into the beam, the transmitted intensity is the beam profile integrated
over the part of the beam that still passes the sample, so the profile is the
negated derivative of the measured curve:

.. math::

   I(z) = I_0 \int_z^\infty p(z')\,\mathrm{d}z'
   \qquad\Longrightarrow\qquad
   p(z) \propto -\frac{\mathrm{d}I}{\mathrm{d}z}

Differentiating assumes no beam shape at all, unlike fitting a width to the
transmitted curve, and the constant offset of a partially transparent or
background-affected scan drops out. Because the sample itself is the cutting
edge and the diode integrates the whole transmitted beam, the result needs no
deconvolution of a detector aperture.

Set ``file contains`` to ``height scan (-dI/dz)`` to have orGUI differentiate
a height scan on loading; it then keeps only the range over which the sample
cuts into the beam, discarding the mirrored second edge a scan that moves the
sample fully through the beam records afterwards. Set it to ``beam profile``
for a file that already holds a profile.

``examples/beam_profiles`` contains a measured profile in the expected
format.

Placing the Sample in the Beam
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A profile carries no absolute position, so ``sample centered on`` selects the
point of the beam that the center of the sample sits on: the intensity
centroid, the maximum, or the median (the half-cut position an edge-scan
alignment converges to). All three coincide for a symmetric beam, but for an
asymmetric one they give measurably different corrections. ``sample offset``
displaces the sample further, in micrometers, and applies to analytical
shapes as well, which is how an alignment error is modeled.

The preview at the bottom of the dialog plots whichever profile is currently
described, normalized and against position relative to the sample center. A
black line marks that center and a green line the centroid of the beam, so
the effect of the centering choice is visible directly: the two coincide for
a symmetric beam and separate for an asymmetric one. The line below the plot
reports the full width at half maximum, the rms width, the extent of the
profile and the centroid offset.

Detector Masks
~~~~~~~~~~~~~~

Detector masks mark invalid pixels. In orGUI, mask values are interpreted as:

* zero or ``False``: valid detector pixel
* nonzero or ``True``: invalid detector pixel

Masks can be created or edited interactively with the image-view mask tool.
They can also be loaded from the config file with ``[Mask]``. Config masks are
loaded with FabIO, so EDF, NumPy ``.npy``, and other FabIO-readable 2D image
formats are supported.

When ``Use pixel mask`` is enabled for integration, masked pixels are excluded
from center ROI sums, background ROI sums, background-image counters, fitted
background samples, and correction counters unless pixel repair explicitly
repairs a tiny signal-ROI defect as described below.

When only some center-ROI pixels remain valid, orGUI retains the established
nominal-area/valid-pixel scaling and emits a warning. That scaling preserves a
flat intensity density; it is not a physical reconstruction of peak intensity
hidden by a detector gap or mask.

.. _pixel-repair-algorithm:

Pixel Repair Algorithm
~~~~~~~~~~~~~~~~~~~~~~

Pixel repair is an optional, conservative correction for tiny masked defects
inside signal ROIs. To enable it in the config, include ``[Mask]`` and set
``enabled = True`` in ``[Mask.PixelRepair]``. It requires the C++ ROI
backend. If the C++ backend is unavailable, orGUI logs a warning and continues
without repair.

Repair is intended for isolated dead pixels or very small clusters. It is not
image-wide inpainting, spline fitting, or detector-gap interpolation.

Candidate Selection
^^^^^^^^^^^^^^^^^^^

The repair code first treats the boolean detector mask as connected components
of masked pixels. A component is rejected when any of the following is true:

* the component intersects or touches an analytical detector gap interval;
* the component contains more than ``max_component_pixels`` pixels;
* the component row span or column span exceeds ``max_span`` pixels;
* fewer than ``min_valid_neighbors`` original-valid neighboring pixels are
  found within ``radius`` pixels;
* the valid neighbors are not distributed on enough sides of the defect.

Only original-valid neighboring pixels are used for interpolation. Other masked
pixels and ``NaN`` image values are ignored.

Detector Gap Exclusion
^^^^^^^^^^^^^^^^^^^^^^

When ``use_pyfai_gaps = True``, orGUI excludes analytical detector gaps from
repair. The pyFAI detector mask is reduced to full-width row gaps and
full-height column gaps, stored as ``int32`` ``[start, stop)`` intervals.
Repair candidates that intersect or touch one of these intervals are rejected.

If pyFAI cannot provide a useful analytical gap mask, orGUI falls back to
detector module-size metadata when available. In that metadata fallback path,
``gap_size_px`` supplies the detector gap width only when the detector metadata
do not provide one. It is not used to grow or dilate arbitrary masked pixels.

Interpolation
^^^^^^^^^^^^^

Accepted defects are filled from local original-valid neighbors:

* isolated one-pixel defects use the local valid-neighbor median;
* tiny multi-pixel clusters use an inverse-distance weighted mean.

No polynomial, spline, cross-gap, or image-wide interpolation is performed.

Counter Accounting
^^^^^^^^^^^^^^^^^^

Repaired pixels are counted only where their use is scientifically narrow and
explicit:

* repaired pixels may contribute to the signal ROI raw intensity sum;
* repaired pixels may contribute to the finite correction sum for the signal
  ROI;
* repaired pixels do not contribute to background ROI sums;
* repaired pixels do not contribute to background-image counters;
* repaired pixels do not contribute to fitted-background samples;
* repaired pixels do not alter fitted-background preview images.

For fitted local background integration, successful repairs extend the signal
and predicted-background footprints. The fit still uses only original valid
background samples. Its counting covariance includes shared donors between
the repaired signal and the fitted background.

Counting Uncertainty
^^^^^^^^^^^^^^^^^^^^

The ROI uncertainty follows original detector samples rather than treating
each repaired pixel as another independent Poisson measurement. Multi-pixel
weighted repairs propagate their fixed coefficients, including covariance
between repaired pixels, directly counted donors, and background estimators.
Overlapping background strips also retain their repeated-sample covariance.

When background strips are enabled, a frame with no usable strip pixels has
an undefined background-subtracted signal and counting error. This applies
equally to a full scan and to a sparse window containing only that frame.
Disabling strip subtraction explicitly uses the center signal.

An isolated-pixel median is nonlinear. Its uncertainty uses an explicit local
model: original donors are independent Poisson samples with one common rate
per connected donor neighborhood. Neighborhoods are connected when their
repairs share original valid donors. The rate estimate is the arithmetic mean
of the distinct original donor counts in that connected neighborhood. Repaired
values never enter this estimate. The same rate supplies the directly counted
donor variances whenever that neighborhood contributes a repaired signal.
Neighborhoods containing only weighted repairs retain independent per-donor
count estimates and do not require the common-rate assumption.

Median intensities retain the original sample median, including the mean of
the two middle values for an even donor count. Deterministic Poisson
order-statistic calculations account for ties, odd/even counts, covariance
with original donors, and overlapping medians. Prepared moment tables use a
common rate grid and linear interpolation of complete covariance entries.
This preserves positive semidefiniteness; it does not freeze the observed
middle-donor identities. Missing donors change the dependency graph. Uncached
donor-count/overlap combinations are evaluated at the same grid endpoints,
without per-frame simulation.

This is a **model-conditioned, estimated-rate counting uncertainty**. A peak,
gradient, or other spatial structure can violate the common-rate assumption.
Interpolation bias and error in the intensity model are not included. Rate
estimation uncertainty is not separately propagated, and the plug-in moment
estimate can be biased at low counts. For example, six equal-rate donors at
0.3 counts have median variance about 0.0661 counts squared, whereas averaging
the plug-in variance over repeated samples gives about 0.0743. These are
distinct from numerical table interpolation errors.

The validated median model supports up to 32 donors and rates through
:math:`10^8` counts per donor. Default radius two uses at most 12 donors;
radius three uses at most 28. Larger radii can exceed the supported domain.
Intensities are preserved, but affected ROI uncertainties are stored as
``NaN`` rather than receiving an unvalidated approximation. The application
warns when the planned geometry contains such neighborhoods. Negative or
nonfinite donor counts also make that neighborhood's uncertainty unavailable.
Tables extend through :math:`2^{20}` counts; rates outside the table interval
but within the supported model domain use deterministic evaluation, which
can cost more than a lookup.

The geometry and tables are immutable snapshots for one job's mask and repair
settings. Normal frames reuse their dependency graph; altered valid-donor
subsets rebuild it. Geometry-independent moment tables are shared across jobs
in a process cache bounded to 32 MiB; first use of a new donor-count/overlap
combination has a preparation cost. Preparation is restricted to the job's
signal footprints; connected-neighborhood rate estimates still use the full
set of original donors. Saved curves retain separate
signal/background variances, their covariance, and the
``median_poisson_neighborhood_plugin_v1`` convention.
No migration changes existing curves: repeat extraction to obtain these new
uncertainties. Reference background images are treated as fixed; their own
measurement uncertainty is not included.
