Automatic UB Setting
====================

The automatic UB workflow searches a scan for a Bragg peak, assigns a plausible
``hkl``, constructs an initial ``U`` matrix, and validates that orientation by
finding another Bragg peak predicted by the trial matrix. The goal is to obtain
a reliable starting orientation without first manually identifying two
reference reflections.

The controls are in the ``Auto UB`` group of the
``Reciprocal space navigation`` panel.

Prerequisites
-------------

Before starting the automatic search, configure the same scientific state that
is required for manual UB work:

1. Load the scan that should be searched.
2. Load or enter the detector calibration.
3. Load or enter the crystal lattice and structure model. Calculated
   reflection norms and relative intensities come from this model.
4. Set the X-ray energy or wavelength.
5. Check the starting orientation in ``Reciprocal space -> Edit orientation
   matrix``. To restore a preset, select it under ``Default geometries`` and
   click ``reset``.
6. Set a detector mask if one is available. The automatic search can run
   without a mask, but masked-pixel rejection and mask-aware peak refinement are
   disabled. In GUI mode orGUI asks before continuing without a mask.

The default ``hkl`` assignment path uses the current ``U`` matrix to predict
detector positions. This does not require a correct final orientation, but the
current matrix should be a reasonable geometry convention for the mounted
sample. The slower Q-norm path can be selected when the current detector
prediction is not useful.

Peak-to-Q conversion, predicted detector positions, and reference-based ``U``
recalculation use the detector-arm position of each scan frame, relative to the
arm reference stored with the calibration. Scan arm readbacks are in degrees;
the shared scan geometry resolves them to primary-beam-frame angles in radians,
including scans that declare surface-frame arm angles. When arm readbacks are
absent, the configured fixed arm angles apply, defaulting to zero. Mu scans
also use each reflection's incidence angle.

Overview of the Automatic Workflow
----------------------------------

The ``auto Bragg/UB`` play button opens the automatic UB/reflection status
dialog. The dialog can be used in two ways:

* Click ``seed UB`` to run the full automatic UB seeding workflow.
* Click ``Add calculated`` to add calculated Bragg reflections from an already
  seeded ``UB`` matrix.

The ``seed UB`` button performs the following sequence:

1. Stream through the scan images and watch the one-dimensional max-pixel trace.
   Images are read only until a sharp candidate is detected and validated.
2. Refine the candidate by a local three-dimensional peak search over detector
   position and scan-axis position.
3. Test the raw counts from the fine centroid's pixel ROI and rocking frames. For a
   significant excess, convert the refined peak to a measured momentum-transfer
   norm and generate candidate ``hkl`` assignments.
4. For each candidate ``hkl``, calculate a one-reflection ``U`` matrix using
   the z-mode assumption that the reciprocal ``L`` direction points along
   ``z``.
5. Predict additional allowed Bragg reflections from the trial ``U`` matrix.
6. Refine the predicted confirmation reflection by another local
   three-dimensional peak search.
7. Require a significant count excess on the confirmation peak's fine curve
   and a refined position within the detector and rocking angle tolerances.
8. Validate the seed and confirmation intensities against the calculated
   structure-factor intensities, when intensity validation is enabled.
9. Add the seed and confirmation reflections to the reference-reflection table,
   set the accepted ``U`` matrix, and update the mismatch display.
10. Revisit other refined candidate peaks that were already observed during the
    search. For each, calculate ``hkl`` from the final angles, round to the
    nearest integer, and add it only if mismatch and intensity checks pass.

The status dialog stays open during this process and prints the candidate
images, refined positions, adaptive broadening events, confirmation attempts,
intensity checks, and accepted reflections.

Automatic Bragg Options
-----------------------

The gear button opens ``Automatic Bragg options``. The same settings apply
when adding calculated reflections after a successful seed and when running
``Add calculated`` directly.

``Sample horizon``
   Applies to both ``seed UB`` and ``Add calculated``. The default searches
   both sides. Choose ``Exclude below`` to skip reflections with negative
   surface-frame gamma, or ``Exclude above`` to skip positive gamma.
   Reflections at zero gamma qualify in either mode. The UB search takes each
   image maximum on the selected side using that frame's incidence and detector
   arm angles. Both tools also check the final refined peak position.

``HKL assignment``
   Selects how the first refined peak is assigned to candidate Miller indices.

   ``Detector position (fast)``
      The default path. orGUI calculates allowed reflections near the measured
      Q shell and uses the current ``U`` matrix to predict their detector
      positions. Candidates whose predicted detector positions are near the
      observed peak are tried first. If one ``hkl`` has multiple
      ``delta``/``gamma`` solutions, each selectable solution is considered.

   ``Q norm shell (slower)``
      Uses only the measured Q norm to collect candidate reflections. This can
      test many more hypotheses because it does not filter by predicted
      detector position. It is useful when the current ``U`` matrix is too poor
      for detector-position prediction.

``HKL search half-width``
   Both assignment modes start with the allowed reflections whose Q norms
   lie within this half-width of the measured norm. The default is
   :math:`0.05\,\mathrm{\AA}^{-1}`.

``Detector angle tolerance``
   Maximum difference in surface-frame delta and gamma between a prediction
   and its refined peak. Each angle must pass independently. Confirmation
   and calculated additions use 0.10° by default. Initial detector-position
   assignment allows four times that difference because the starting
   orientation is approximate.

``Rocking angle tolerance``
   Maximum difference between predicted and measured scan motor angles for
   confirmation and calculated additions. The default is 0.30°. For a
   ``th`` scan, the predicted motor angle is minus omega. For a ``mu`` scan,
   it is alpha. Initial detector-position assignment uses the rocking
   difference to rank solutions. A calculated-add pass currently requires
   a ``th`` scan.

``Retry multiplier``
   After five unmatched refined peaks by default, the UB search widens
   its detector and rocking angle tolerances by this factor (default 3).
   The retry also uses a wider Q shell and can estimate a reciprocal-lattice
   scale from the unmatched peaks.

``Peak false-positive limit``
   Each rocking window must show both an exposure-adjusted count excess
   (one-sided binomial probability :math:`p_r`) and a larger fraction of counts
   near the refined pixel than in its rocking sidebands (one-sided Fisher exact
   probability :math:`p_s`).
   Accept when :math:`\min(1,MK\min_w\max(p_{r,w},A p_{s,w}))\le\alpha`, where
   :math:`M` bounds the pixel ROI placements, fine frame ranges and peak
   centres searched, :math:`K` counts candidate widths, :math:`A`
   counts detector apertures, and the default :math:`\alpha` is 1%.

``Also require calculated |F|² match``
   This optional check is off by default. When enabled, the seed and
   confirmation reflections must have integrated
   rocking-curve intensities whose ratio is consistent with the calculated
   structure-factor intensity ratio ``abs(F)**2``. The default tolerance is a
   50 percent relative error.

   For additional observed or calculated reflections, orGUI builds a list of
   observed intensity scales,

   .. math::

      S_i = I_{\mathrm{obs},i} / |F_i|^2,

   from the already accepted reflections. A new reflection is accepted only if
   its scale is within 50 percent of the current mean scale. Accepted
   reflections are appended to the scale list before testing the next
   reflection.

Advanced Settings
~~~~~~~~~~~~~~~~~

Expand ``Advanced settings`` to adjust the following groups.

* **Matching.** Adjust the delta and gamma limits separately and control
  how many HKLs to try. The assignment-reflection count applies to
  detector-position assignment. The seed-hypothesis count applies to Q-norm
  assignment. The confirmation-reflection count applies to both.
  The maximum Q mismatch for ``Add calculated`` is independent of the
  UB retry shell and defaults to :math:`0.25\,\mathrm{\AA}^{-1}`.
* **Retry.** Set how many unmatched peaks trigger broadening and the wider
  Q-shell half-width. Each angular limit set to ``Auto`` follows the retry
  multiplier. Enter a value in degrees to override that limit individually.
* **Q-scale estimation.** Control the Q-residual cutoff for provisional
  lattice-scale matches. Detector-position mode also offers a broad detector
  region and a delta/gamma outlier cutoff. Both are fractions of the
  detector extent.
* **Peak refinement.** Each pass projects the four corners
  :math:`(\delta_0 \pm t_\delta,\gamma_0 \pm t_\gamma)` around the nearest
  detector pixel at its centre frame and uses the enclosing pixel rectangle,
  clipped to the detector. Select **Override detector ROI size in pixels**
  to enter coarse and fine heights and widths (initially 80 × 80 and 40 × 40
  pixels), and allow background on both sides of the peak when setting the fine
  rocking half-width.

For scripts, pass the dialog's ``get_options()`` result to use its angular
settings. For example, ``confirmation_angle_tolerances_deg=(0.10, 0.10, 0.30)``
sets the delta, gamma and rocking half-widths for confirmation and calculated
addition. Scripts can override either projected ROI with an explicit
``roi_size`` or ``fine_roi_size`` in (height, width) pixels.

Status Dialog and Additional Reflections
----------------------------------------

The ``auto Bragg/UB`` play button opens a non-modal status dialog. It reports
running statistics and appends one line for each important event: candidate
detection, peak refinement, HKL hypotheses, confirmation attempts, adaptive
broadening, intensity tests, accepted reflections, and failures.

``seed UB``
   Starts the automatic max-trace peak search, one-reflection ``U`` seeding,
   confirmation-reflection search, and optional post-seed reflection addition.

``Abort search``
   Requests a stop during seeding or calculated reflection addition. An
   image read or calculation already in progress can finish before control
   returns. An unconfirmed trial orientation is discarded. Reflections
   accepted before the abort and their orientation are retained. Closing the
   status dialog during a run also requests an abort.

``add calculated after seed``
   When checked, orGUI automatically runs the calculated Bragg-reflection add
   pass after ``seed UB`` succeeds. This is enabled by default. Disable it when
   you want to inspect the seed and confirmation reflections before adding more
   references.

``Additional reflections``
   Number of additional calculated Bragg reflections to add from the current
   ``UB`` matrix. The default is ``50``.

``add all Bragg``
   Ignores the number field and keeps testing calculated Bragg reflections
   until no further candidates pass count significance, peak refinement,
   mismatch, and optional intensity validation.

``Add calculated``
   Calculates allowed Bragg reflections from the current ``UB`` matrix using
   the same candidate ordering as the manual ``add Bragg reflection`` button.
   For each candidate, orGUI refines the real peak position, checks detector
   movement, checks angular and Q mismatch, requires count significance, applies
   the optional intensity scale validation, and recalculates ``U`` after
   every accepted reflection.

``Reset``
   Clears the status log and statistics in the dialog. It does not remove
   reference reflections and does not change the current ``UB`` matrix.

What Is Added to the Reflection Table
-------------------------------------

When the automatic seed succeeds, orGUI adds at least two reflections:

1. The seed reflection used to construct the first trial ``U`` matrix.
2. The independently found confirmation reflection that verified the trial
   matrix.

orGUI may then add additional observed peaks that were already refined during
the max-trace search. These are not assigned by a Q-shell search. Instead,
orGUI calculates continuous ``hkl`` from the final measured angles, rounds to
the nearest integer ``hkl``, and accepts the reflection only if the angular
mismatch, Q mismatch, count significance, and optional intensity-scale check pass.

The ``Add calculated`` button can add more reflections after the initial seed.
Those reflections start from calculated Bragg positions rather than from
previously observed max-trace candidates. The measured peak position is still
found by local 3D peak refinement before the reflection is accepted.

Failure Modes and Practical Checks
----------------------------------

If no candidate is accepted, inspect the status dialog for the first repeated
failure mode:

``no HKL hypotheses in local Q region``
   The measured peak Q norm is not close to any allowed reflection under the
   current lattice constants and Q-shell tolerance. Broadening or correcting
   the lattice constants may be required.

``no second Bragg peak confirmed``
   A seed candidate could be constructed, but its predicted confirmation peak
   was not found within the detector and rocking angle tolerances. Check the
   z-mode assumption, current ``U`` convention, and confirmation tolerances.

``intensity check failed``
   The geometry looked plausible, but the observed rocking-curve intensity was
   inconsistent with the calculated relative intensity. This can indicate a
   wrong ``hkl`` assignment, a poor background estimate, a saturated or masked
   peak, or a structure model that does not describe the measured sample.

``running without a detector mask``
   The search can proceed, but bright bad pixels or detector artifacts may be
   selected as candidates. Set a mask when possible.

After automatic setup, inspect the reference-reflection mismatch table. For a
``th`` scan, step through the scan with calculated Bragg or CTR overlays enabled
and confirm that predicted positions track real peaks across the detector and
scan axis.
