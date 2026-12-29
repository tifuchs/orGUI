.. _ctr-performance:

Repeated calculations and fit performance
=========================================

Use ``ctr_fitting()`` around the **entire fit** for kinematic scattering,
DWBA or XRR. In this chapter, ``opt`` is a
:class:`~orgui.datautils.xrayutils.CTRopt.CTROptimizer`. It owns copies
of the model and measurements, applies trial parameters and returns
predictions or residuals. The numerical solver chooses the next trial.
See :ref:`Fitting CTR measurements <ctr-fitting>` for parameter selection,
scales and interpretation of the results. The
:ref:`complete example <ctr-optimized-example>` runs all three calculations
with synthetic data.

ctr_fitting
-----------

.. autofunction:: orgui.datautils.xrayutils.ctr_fitting
   :no-index:

Use ``with ctr_fitting():`` for the defaults. The
:ref:`complete example at the end <ctr-optimized-example>` sets every
argument explicitly to show where each optimization applies.
See :ref:`ctr-cache-sizing` for measured memory requirements and a
check for cache misses after warm-up.

Caching and batching during a fit
---------------------------------

.. list-table::
   :header-rows: 1

   * - Calculation
     - Within one evaluation
     - Across parameter trials
   * - Kinematic
     - Compatible rods share stack geometry and material preparation.
     - Reuse unchanged component amplitudes and matching form factors.
   * - DWBA
     - One automatic batch shares the atomic snapshot and packed atoms.
     - Reuse matching angles, fields and complex form factors.
   * - XRR
     - Share equivalent stacks, angle grids and polarization predictions.
     - Keep the structural reference until a structural parameter changes.

**DWBA batching is automatic.** ``opt.prepareFit()`` computes an initial
prediction. Each subsequent ``opt.weighted_residues(x)`` or
``opt.flat_prediction(x)`` applies ``x`` and opens a fresh batch when it
needs new scattering calculations. Rods and polarization channels share
that batch. A height mixture can reuse all its intensities without
opening a batch. Never wrap the minimizer in ``opt.model.dwba.batch()``. The
snapshot would survive into the next trial.

**What stays in memory?** Leaving ``ctr_fitting()`` releases its amplitude
cache, DWBA tables and shared DWBA work. Prepared kinematic tables remain available while
your code holds them. The optimizer keeps grids and convolution weights
for later predictions. The separate process-wide form-factor cache stays
warm across fits. Check ``CTRuc.form_factor_cache_stats()["resident_bytes"]``
or call ``CTRuc.clear_form_factor_cache()`` to release its entries.

The :ref:`fitting API <api-ctr-fitting>` describes the diagnostics.
The :doc:`benchmark notebooks </benchmarks/ctr>` measure single-model
evaluations and fitting trials separately.

.. _ctr-cache-sizing:

Choosing cache sizes and checking misses
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. rubric:: Default cache limits

Start with ``with ctr_fitting():``. You can omit all cache arguments.
Each cache grows on demand up to its limit.

.. list-table::
   :header-rows: 1

   * - Cache
     - Argument
     - Default limit
   * - Kinematic amplitudes
     - ``max_cache_bytes``
     - 256 MiB per fit
   * - DWBA complex form factors
     - ``dwba_cache_bytes``
     - 32 MiB per fit with native support
   * - DWBA domain material and intermediate results
     - ``dwba_work_bytes``
     - 64 MiB per fit
   * - DWBA electric fields
     - ``dwba_field_cache_capacity``
     - Inherits the crystal's limit, initially 16,384 entries

The form-factor and field arguments default to ``None``. For form factors this selects
the 32 MiB budget when the native extension supports it and disables the
table otherwise. For fields it preserves the current limit, including
any override from an enclosing fit.

.. rubric:: Suggested byte budgets for example fits

Use the measurements below if you want to set smaller limits, for example
when running several fits at once. These suggestions apply only to the
kinematic amplitude and DWBA form-factor budgets. The shared work cache
and electric-field cache have separate limits.

The table gives **resident size after preparation → suggested budget**
for two rods. Reflections count both rods together. Atoms count all film
sites plus two sites in the substrate repeat. The Ni film is the one in
the :ref:`complete example <ctr-optimized-example>`. The mixed film has
seven different elements per repeat. Each suggested budget allows twice
the measured size, rounded up to a power of two with a 1 MiB minimum.

.. list-table::
   :header-rows: 1

   * - Reflections
     - Atoms
     - Film
     - Kinematic amplitudes
     - DWBA form factors
   * - 384
     - 14
     - Ni
     - 18 KiB → 1 MiB
     - 0.20 MiB → 1 MiB
   * - 1,024
     - 14
     - Ni
     - 48 KiB → 1 MiB
     - 0.52 MiB → 2 MiB
   * - 4,096
     - 14 or 64
     - Ni
     - 192 KiB → 1 MiB
     - 2.09 MiB → 8 MiB
   * - 4,096
     - 65
     - Mixed
     - 192 KiB → 1 MiB
     - 4.53 MiB → 16 MiB
   * - 8,192
     - 128
     - Ni
     - 384 KiB → 1 MiB
     - 4.18 MiB → 16 MiB
   * - 8,192
     - 128
     - Mixed
     - 384 KiB → 1 MiB
     - 9.05 MiB → 32 MiB

**Estimate before fitting.** Count the points the solver actually evaluates,
including displaced resolution samples or a denser source grid. Kinematic
storage is 16 bytes per point per cached complex amplitude. These examples
retain three amplitudes per rod. DWBA stores wavevector keys and complex
factors for each distinct scattering row in each occupied medium. Repeated
atoms can share both, so a site count alone can overestimate the budget.
The :func:`~orgui.datautils.xrayutils.estimate_ctr_cache_bytes` helper
allows for two sets of arrays and rounds up to whole MiB. For the
4,096-point Ni model with 64 sites it suggests 33 MiB for DWBA.
Repeated Ni sites shared factors, so the measured recommendation is
only 8 MiB. Prefer the measured size when you can run a trial.

.. code-block:: python

   from orgui.datautils.xrayutils import estimate_ctr_cache_bytes

   limits = estimate_ctr_cache_bytes(4096, atoms=14, rods=2, amplitudes=3)
   # max_cache_bytes = 1 MiB, dwba_cache_bytes = 8 MiB

.. rubric:: Checking for misses with the defaults

Start with a configured kinematic or DWBA optimizer ``opt``. Repeat its
initial prediction at unchanged parameters. Taking a snapshot after
``prepareFit()`` excludes the initial cache misses from the two flags.
To test the suggested byte budgets instead, replace ``ctr_fitting()``
with ``ctr_fitting(**limits)`` using the counts for your model.

.. code-block:: python

   from orgui.datautils.xrayutils import ctr_fitting, ctr_fitting_info

   with ctr_fitting():
       opt.prepareFit()
       warm = ctr_fitting_info()
       opt.flat_prediction(opt.get_parameters())
       report = ctr_fitting_info(since=warm)
       for name in ("kinematic", "dwba", "dwba_fields", "dwba_work"):
           cache = report[name]
           if cache and cache["hits"] + cache["misses"]:
               if name == "dwba_fields":
                   print(name, cache["entries"], "entries, limit per cache", cache["capacity"])
               else:
                   print(name, cache["resident_bytes"] / 1024**2, "MiB")
               print("Miss on repeat", cache["cache_miss"])
               print("Evicted or too large to store", cache["capacity_limited"])

* If both flags are true on an unchanged trial, increase the affected
  limit and repeat the check. ``evictions`` counts older entries removed
  to make room. For byte budgets, ``oversized`` counts results too large
  to store even alone.
* A miss alone can be expected when the model, fields or grid change.
  Evicting obsolete trials during a long fit can also be harmless.
  Check reuse on unchanged inputs before allocating more memory.
* Counts remain cumulative. ``resident_bytes`` measures the current cache
  charge. Process-wide factors, prepared kinematic handles, fields,
  resolution weights and temporary arrays have separate storage.

Kinematic fits
~~~~~~~~~~~~~~

The context caches complex bulk, film, interface, surface and water structure factors
at each evaluated HKL grid. The cache compares the realized atomic basis,
scattering factors, lattice transforms and placements for each component.
A change in an underlying film can therefore invalidate a surface that
moves with it. Changing only an outer population reuses the intrinsic
amplitudes. Native translated motifs can also be reused when the height
distribution changes. For a native finite surface, the optimizer prepares the
probability-weighted material once per eligible placement domain and reuses it
on all rods in the same parameter trial.

For built-in kinematic stacks the optimizer can also reuse the first rod's
stack geometry within a single trial. On a component cache miss, the C++
backend can sum compatible interface, film or surface cells in one call.
It skips exactly zero domain weights and retains all nonzero weights,
including negative surface corrections.

Custom scattering callbacks are evaluated live. To supply a prepared
kinematic table for a recurring grid, use ``ctr_fitting(form_factors=(table,))``
when preparing the fit. See :ref:`preparing a grid <ctr-fixed-grid>` below.

DWBA fits
~~~~~~~~~

Within a trial, the optimizer shares the batch even when
``dwba_cache_bytes=0``. Across trials, it reuses generated central and
displaced angles while the scan geometry and grid match. Measured angles
still undergo validation.

For an ``SXRDCrystal`` with incoherent domains, the rod loop shares each
populated domain. With a dry finite film and fitted optical
layers, DWBA also reuses the averaged atomic records and packed atoms while
the structural inputs match. A cap-only change renders new optical stacks.
A change in the height distribution recomputes the weighted average and
can reuse unchanged terrace profiles. Up to 32 MiB of flat terrace arrays
are retained for the last structure, independently of the form-factor budget.
Within one optical snapshot, dry placements that preserve the same normal
stretch and height can share flat terrace inventories. Each domain keeps
its own scattering phases. The optimizer still checks the cap against
the current film at every step.

For native dry finite films with a common placement across the stack,
``ctr_fitting()`` can build the optical profile directly from the material
remaining at each height. Only the average scattering crystal is needed
for each pose. The fit stores each component's optical planes and signed
contributions in ``dwba_work_bytes``. For example, a substrate occupancy
edit can reuse the film planes while rebuilding the combined profile.
Water, separate overlayers and domain-specific material changes retain
the individual terrace calculation.

Dry films without incoherent domains also benefit from this reuse.
For a structural change, XRR and DWBA can use the optical snapshot
already checked during the parameter update. Changing only the cap
reuses the underlying film. For a single Maxwell cap on one native dry
film with an optional finite surface, a kinematic fit checks the proposed
local film density (electrons per cubic angstrom) without building the optical
stack. Linked layers and water still require full validation.
Keep purely optical cap parameters fixed during a kinematic fit because
the kinematic structure factors do not constrain them.

Within ``ctr_fitting()``, matching trials can reuse detached finite-film
domains, terrace arrays and water anchor placements. When only the
incoherent height fraction changes, the optimizer can mix the stored
coherent and incoherent intensities again for each domain and polarization.
It still applies resolution, measurement reduction and scale fitting.
If either intensity is missing, the optimizer computes the scattering.

For a native finite film with incoherent domains or a dry finite film
without them, the same budget can
hold the summed field intensity, flux reflectivity and amplitude prefactor
for matching scans. Changes to the crystal, cap, angles or polarization
require new scattering. On dry stacks, the fit also stores Vlieg conversions
separately so an optical change can reuse geometry while solving new fields.
The optimizer checks the converted HKL against the measured rod on every call.

Check ``ctr_fitting_info()["dwba_work"]`` for hits, misses and evictions.
The byte count estimates stored payloads and excludes active scratch
and Python object overhead. Use ``dwba_work_bytes=0`` to disable this
cross-trial reuse. Each nested fit has an independent budget.

The crystal's DWBA state caches geometry, optical references and prepared
scans (up to 32 entries each). The layered solver stores one electric field
per distinct glancing angle, polarization and optical reference. Incident
and exit angles can share an entry. The default is 16,384 entries per cache.

Use ``ctr_fitting(dwba_field_cache_capacity=32_768)`` to raise that limit
for the fit. The previous limit applies again on exit, including after an
exception. Any excess entries are discarded. To change the optimizer's
persistent setting, use ``opt.xtal.dwba.set_field_cache_capacity(32_768)``.

Read ``ctr_fitting_info()["dwba_fields"]`` for field lookups across the fit.
A prepared scan can bypass those lookups entirely. The entry count sums
live caches, so multiple crystals can exceed the displayed per-cache limit
in total. Inspect ``opt.xtal.dwba.cache_info()`` for the optimizer's crystal
alone. The crystal retains matching fields for its incoherent domains.
Private terrace caches of a ``SurfaceHeightDomains`` ensemble are released
at batch exit.

In the :doc:`single-rod benchmark </benchmarks/dwba_evaluation>`, 1,025
entries held all the fields for 1,024 points. Increasing the limit beyond
that did little. The :doc:`two-rod occupancy benchmark </benchmarks/dwba_fitting>`
revisited nine optical states. Keeping all 18,441 fields cut the median
trial from 76.2 to 64.9 ms and eliminated all 30,735 timed misses.
If every trial uses new optical constants,
a larger cache cannot avoid those first solves.

The default allows up to 32 MiB for fit-local complex form factors.
Inspect ``ctr_fitting_info()["dwba"]`` inside the block.

A lateral displacement may leave the wavevectors unchanged. Occupancy
changes can alter the fields and require new factors. Reuse checks the
actual in-plane wavevectors, incident and exit wavevectors, point maps,
occupied media and scattering coefficients. Each medium and channel can
have a different complex :math:`Q_x^2 + Q_y^2 + Q_z^2` grid. A kinematic
HKL table cannot supply these values. Set ``dwba_cache_bytes=0``
to disable the fit-local tables while keeping the process cache active.
In the :doc:`two-rod fit </benchmarks/dwba_fitting>`, the extra table
removed all 1,560 process-cache lookups during lateral position trials
and reduced the median from 9.70 to 8.73 ms. Occupancy changes still
required 644 process-cache misses and the median barely changed
(11.49 to 11.47 ms). Check the time per trial before increasing the budget.

XRR fits
~~~~~~~~

Check the usable angle range against full DWBA as shown in the
:doc:`XRR guide <xrr>`.

Optical-only trials reuse the frozen structural contribution. A change to
fitted structural parameters rebuilds it. After manually editing fixed
inputs on ``opt.model``, call ``opt.prepareFit()`` again.

The evaluator reuses rendered profiles while the modifiers and slice width
stay fixed. Identical stacks can share amplitudes for the same angle grid,
polarization and slab tolerance, even across domains. The optimizer skips
unused polarizations and shares identical channel predictions across
measurements. See :ref:`api-xrr` for the live and frozen profile interfaces.

The optimizer also shares identical angle grids and evaluates repeated
stacks once per compatible group. Terrace phases and weights still enter
the final prediction individually.

.. _ctr-performance-resolution:

Instrumental resolution during fitting
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Configure broadening on ``opt`` before ``opt.prepareFit()``, as in the
:ref:`complete example <ctr-optimized-example>`. It changes the predicted
curve, so it belongs to the measurement model. The same ``ctr_fitting()``
context works with or without broadening.
The optimizer averages calculated intensity along L at fixed H and K.
Measured values and their uncertainties stay unchanged.

.. code-block:: python

   from orgui.datautils.xrayutils.CTRresolution import GaussianResolution

   opt.set_resolution(
       GaussianResolution(delta_l_0=0.015),  # FWHM in reference L r.l.u.
       calculation="convolve",
   )

Choose the method according to how well the scan resolves the features
that contribute to each measurement.

* **Convolve** when the measured L grid resolves the peaks and fringes.
  The optimizer evaluates the model on that grid and reuses the weights
  across trials. Kinematic fits can also supply a denser source ``grid``.
* **Sample** when a sharp peak could fall between measured points.
  ``calculation="sample"`` evaluates the model at displaced L values
  (default ``quadrature_order=25``). Try a higher odd order at the same
  parameters and compare the change with the measurement uncertainties.
  DWBA needs a scan rule and fixed widths for sampling. XRR needs an
  equal-angle scan rule.

**What gets cached?** For measured-grid convolution, rods with identical
L grids and widths can share a sparse Gaussian or box kernel. Changing
the widths requires new weights. ``cache_entries`` on ``opt.set_resolution``
budgets weights across rods (8,000,000 by default). Zero streams the
weights while preserving the same integration rule. After preparation,
``opt.cache_info()["resolution_weights"]`` counts stored measured-grid
weights. It excludes explicit source grids and streamed rows.

In the :doc:`three-rod benchmark </benchmarks/kinematic_fitting>` with
a dense source grid, caching weights cut the median trial from 91.5 to
36.8 ms. Adding the amplitude cache brought it to 26.7 ms. See
:doc:`/ctr_resolution` for angle-dependent widths, fitting the resolution
with ``opt.fit_resolution()`` and checking the Gaussian cutoff near Bragg
peaks.

Single model evaluation
-----------------------

For one direct calculation, call the model without a fitting context.
Each line below is an independent example. Supply ``h, k, l`` in
reference-cell r.l.u. and the glancing angles ``alpha`` in radians
inside the incident medium. DWBA requires :doc:`scan geometry </dwba>`.

.. code-block:: python

   amplitude = crystal.F(h, k, l)
   scattering = crystal.dwba.evaluate(h, k, l)
   reflectivity = crystal.specular_reflectivity(alpha)

For finite cells whose coherent placements share the same linear transform,
the native kernel can evaluate the motif once per point and sum the
translation phases separately. Uniformly weighted periodic stacks of eight
or more placements use a finite geometric series with an explicit limit at
Bragg positions. This also works when atomic positions change between fit
trials. The change in summation order can affect floating-point rounding.

The native DWBA kernel groups species by occupied medium and shares
identical squared momentum-transfer grids
between opposite wave channels. The phases remain distinct. All slabs
still contribute to the planar optical reference.
The XRR slab solver computes just the surface reflection amplitude.

**Atomic form factors.** Kinematic and layered DWBA kernels share a native
process-wide cache. It has a separate 256 MiB default budget. Reuse requires
identical computed squared momentum-transfer grids and scattering
coefficients. Use ``CTRuc.form_factor_cache_stats()`` to check hits and
evictions and ``CTRuc.set_form_factor_cache_budget(bytes)`` to change the
budget.

Several direct evaluations of a fixed model
-------------------------------------------

These examples are for scripts that call the model directly. When
``opt`` evaluates the rods, use the :ref:`fitting example <ctr-optimized-example>`.

.. _ctr-fixed-grid:

Kinematic scans on recurring grids
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For a series of scans on known HKL grids, prepare immutable tables in
reference-cell r.l.u. before entering the loop.

.. code-block:: python

   rods = list(rods)
   tables = [crystal.uc_bulk.prepare_form_factors(h, k, l) for h, k, l in rods]
   with ctr_fitting(form_factors=tables):
       amplitudes = [crystal.F(h, k, l) for h, k, l in rods]

Pass several tables to the same context for components with different grids
or species. Workers read matching vectors directly, including when the
process cache budget is zero. Changed coordinates or cell parameters are
checked against the squared momentum-transfer grid, and changed scattering
coefficients trigger a lookup or calculation for the affected species.
The Python handle retains the table across contexts and process-cache evictions.

DWBA rods and polarization channels
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For a fixed crystal with :doc:`configured scan geometry </dwba>`, group
several rods in a single batch. Each ``(h, k, l)`` is in reference-cell
r.l.u. The same pattern works with a height ensemble in place of the crystal.

.. code-block:: python

   with crystal.dwba.batch():
       results = [crystal.dwba.evaluate(h, k, l) for h, k, l in rods]

**Keep the model fixed inside a batch.** The batch shares the atomic
snapshot, compatible packed atom tables, cell profiles and assembled fields.
Small compatible scans can also reuse finite-film sums across exit
polarizations. Nested batches share this work until the outermost batch
exits. :ref:`Height ensembles <dwba-height-domains>` reuse terrace
preparations and, where applicable, a common field and sums of layer
corrections. State-specific fields remain distinct.

**Frozen optics** is a separate choice. With
``scan = crystal.dwba.prepare(h, k, l)``,
``crystal.dwba.evaluate_prepared(scan)`` evaluates current atomic parameters
on the retained fields. Use this only when holding the optical reference
fixed is appropriate. Use ``evaluate`` for live optics. See :ref:`api-dwba`
for the measured-angle variants.

XRR scans on several angle grids
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For repeated specular scans of a fixed structure, freeze the crystalline
and liquid reference at the current energy. The evaluator reads the
crystal's optical modifiers. Freeze again after a structural or energy
change. Supply glancing angles in radians inside the incident medium.

.. code-block:: python

   profile = crystal.dwba.profile.freeze()
   curves = [profile.reflectivity(alpha) for alpha in angle_grids]

Slab merging for DWBA and XRR
-----------------------------

By default, propagation merges adjacent identical finite media. To test a
faster approximation, compare predictions at the same parameters with and
without a positive tolerance on the relative changes in both :math:`\delta`
and :math:`\beta` from the last retained medium.

.. code-block:: python

   with ctr_fitting(slab_skip_rtol=1e-3):
       approximate = opt.flat_prediction(result.x)
   with ctr_fitting(slab_skip_rtol=0):
       reference = opt.flat_prediction(result.x)

The tolerance controls local optical contrast. It gives no bound on
intensity errors. Compare the difference with the measurement uncertainties
before using the approximation around a fit. Use fresh DWBA preparations
for this comparison. An explicit ``slab_skip_rtol`` on a frozen XRR evaluator
overrides the context. The target slab size in angstroms controls how smooth
profiles are sampled and should be checked separately.

Native threads for all three calculations
-----------------------------------------

The native kernels run serially by default. Use ``ctr_fitting(threads=4)``
for a whole fit or ``ctr_threads(4)`` for a direct calculation. The limit
includes the caller. Workers can share the work over kinematic HKL points,
layered DWBA scattering points, XRR and DWBA slab angles, and optical
profile rows. The layered DWBA kernel also distributes wave channels and
form factors across occupied media. Propagation through the slabs at a
single angle is sequential.

The adaptive kinematic scheduler uses the point, atom and coherent-domain
counts to choose how many workers to use. Workers process contiguous ranges
in blocks of up to 256 points.

Compare one and four threads with identical caches and parameter vectors.
Short scans and cache hits can leave too little work to offset scheduling
costs.
In the :doc:`kinematic scan benchmarks </benchmarks/kinematic_evaluation>`,
forcing four threads increased the 200-point median from 0.0811 to
0.1545 ms, but cut the 4,000-point median from 0.593 to 0.231 ms.
On a :doc:`warm 1,024-point DWBA scan </benchmarks/dwba_evaluation>`,
four threads reduced the median from 14.99 to 6.30 ms. With a retained
preparation, the corresponding times were 13.91 and 4.98 ms.

Use ``ctr_fitting(threads=0)`` for automatic selection. With a positive limit and
``force=True``, each participating thread takes one contiguous range. The
hardware thread count and the number of independent points still limit the
team. If several fits run in parallel, budget threads per fit. See
:doc:`/acceleration_backends` for process and environment settings.

.. _ctr-optimized-example:

Complete example with all fitting optimizations
-----------------------------------------------

Run the two blocks in order with the native CTR extension and SciPy.
The first defines the fit for all three calculations. The second builds
a synthetic film and runs the fits without any input files.

* **Kinematic** prepares bulk and film form factors on two rods and
  reuses unchanged amplitudes as the Ti atom moves.
* **DWBA** fits the same fractional coordinate with live optics. The
  optimizer batches both rods and exit polarizations on each evaluation.
  The fit retains complex form factors across trials.
* **XRR** fits the optical extension of the film. Pure s, pure p and mixed
  polarization scans share one angle grid and two reflection amplitudes.

Configure and run the optimizer
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Each minimization runs inside one ``ctr_fitting()`` context. All three
paths cache Gaussian convolution weights and request four native threads
with forced scheduling. The second prediction for DWBA and XRR checks
the slab approximation at the fitted parameters.

.. code-block:: python

   import numpy as np
   from scipy.optimize import least_squares

   from orgui.datautils.xrayutils import CTRuc, ctr_fitting, ctr_fitting_info
   from orgui.datautils.xrayutils.CTRcalc import SXRDCrystal
   from orgui.datautils.xrayutils.CTRfilm import Film
   from orgui.datautils.xrayutils.CTRopt import CTROptimizer
   from orgui.datautils.xrayutils.CTRplotutil import (
       CTR, CTRCollection, CTRScanGeometry, MeasurementReduction, PolarizationReduction,
   )
   from orgui.datautils.xrayutils.CTRresolution import GaussianResolution

   CTRuc.set_accel_backend("cpp")


   def make_optimizer(path, crystal, measured_ctrs):
       """Configure the solver and fixed instrumental resolution."""
       if path not in ("kinematic", "dwba", "xrr"):
           raise ValueError(path)
       opt = CTROptimizer(
           crystal, measured_ctrs, calculation="xrr" if path == "xrr" else None,
           scale_policy={"F": "fixed", "R": "fixed"},
       )
       if path == "dwba":
           opt.set_dwba()
       opt.set_resolution(
           GaussianResolution(0.002 if path == "xrr" else 0.015),  # L FWHM in r.l.u.
           calculation="convolve", gaussian_cutoff=5.0, cache_entries=8_000_000,
       )
       return opt


   def fit_rods(path, crystal, measured_ctrs, *, slab_skip_rtol=0):
       """Fit the selected parameters and check the optical approximation."""
       opt = make_optimizer(path, crystal, measured_ctrs)
       tables = []
       if path == "kinematic":
           for rod in opt.CTRs:
               for cell in (opt.xtal.uc_bulk, opt.xtal["film"].unitcell):
                   tables.append(cell.prepare_form_factors(rod.harr, rod.karr, rod.l))

       with ctr_fitting(
           threads=4,
           force=True,
           max_cache_bytes=256 * 1024**2 if path == "kinematic" else 0,
           form_factors=tables,
           dwba_cache_bytes=32 * 1024**2 if path == "dwba" else 0,
           dwba_field_cache_capacity=32_768 if path == "dwba" else None,
           slab_skip_rtol=slab_skip_rtol,
       ):
           opt.prepareFit()
           result = least_squares(
               opt.weighted_residues, opt.get_parameters(), bounds=opt.get_bounds()
           )
           if not result.success:
               raise RuntimeError(result.message)
           prediction = opt.flat_prediction(result.x)
           print(path, result.x, ctr_fitting_info())
           print(opt.cache_info())

       # Check optical predictions at the same parameters and thread count.
       if path != "kinematic" and slab_skip_rtol > 0:
           with ctr_fitting(threads=4, force=True, slab_skip_rtol=0):
               reference = opt.flat_prediction(result.x)
           _, sigma = opt.flat_data()
           change = np.max(abs(prediction - reference) / sigma)
           print("Maximum change in units of uncertainty", change)
       return opt, result

For measured data, select the fit parameters on your crystal and call
``opt, result = fit_rods("dwba", crystal, measured_ctrs)``, substituting
``"kinematic"`` or ``"xrr"`` as appropriate. Adapt the widths, scaling
and film name to your model. Start with ``slab_skip_rtol=0`` and compare
thread settings on your workload.

Try all three calculations
~~~~~~~~~~~~~~~~~~~~~~~~~~

The synthetic observations use fixed scales and uniform uncertainties.
Generate them with only identical slabs merged, then fit from different
starting values. The two optical fits use a relative slab tolerance of
0.001 to demonstrate the accuracy check.

.. code-block:: python

   def synthetic_data(path):
       """Generate noiseless observations for one calculation."""
       # Synthetic cells with lengths in angstroms and angles in degrees.
       bulk = CTRuc.UnitCell([3.8, 3.8, 5.6], [90.0] * 3)
       bulk.addAtom("Ti", [0.17, 0.23, 0.31], 0.18, 0.37, 1.0)
       bulk.addAtom("O", [0.61, 0.47, 0.72], 0.12, 0.29, 1.0)
       cell = CTRuc.UnitCell([3.8, 3.8, 5.6], [90.0] * 3)
       cell.addAtom("Ni", [0.0, 0.0, 0.0], 0.1, 0.1, 1.0)
       crystal = SXRDCrystal(bulk, Film(cell, width_layers=12, name="film"))
       crystal.setEnergy(10_000.0)  # eV

       if path == "xrr":
           growth = crystal.dwba.profile.augment_film(
               "film", extension=12.0, extension_roughness=2.0,
           )
           growth.addFitParameter("extension", limits=(8.0, 16.0))
           target = 12.5  # angstroms
           scans = [((0, 0), fraction) for fraction in (1.0, 0.0, 0.5)]
           geometry = CTRScanGeometry("eq")
           quantity = "reflectivity"
           ell = np.linspace(0.015, 0.18, 256)
       else:
           crystal.uc_bulk.addFitParameter(([0], "x"), limits=(0.1, 0.3))
           target = 0.20  # fractional Ti coordinate
           scans = [((1, 0), 1.0), ((1, 1), 1.0)]
           geometry = CTRScanGeometry("in", angle=np.deg2rad(0.4))
           quantity = "structure_factor"
           ell = np.linspace(0.15, 0.88, 192)

       rods = CTRCollection([
           CTR(hk, ell, np.ones_like(ell), np.full_like(ell, 0.01),
               reduction=MeasurementReduction(
                   quantity, PolarizationReduction(fraction, "unanalysed")
               ), scan_geometry=geometry)
           for hk, fraction in scans
       ])
       # Generate noiseless observations at the target, keeping the starting
       # crystal unchanged. The optimizer works on its own copy.
       reference = make_optimizer(path, crystal, rods)
       with ctr_fitting(threads=1, max_cache_bytes=0, slab_skip_rtol=0):
           reference.prepareFit()
           values = reference.flat_prediction([target])
       for rod, data in zip(rods, np.split(values, len(rods)), strict=True):
           rod.sfI = data.copy()
       return crystal, rods


   for path in ("kinematic", "dwba", "xrr"):
       crystal, measured_ctrs = synthetic_data(path)
       tolerance = 0 if path == "kinematic" else 1e-3
       opt, result = fit_rods(path, crystal, measured_ctrs, slab_skip_rtol=tolerance)

**Check the output.** The kinematic and DWBA fits should recover a
fractional Ti coordinate near 0.20. The XRR extension should be close to
12.5 Å. Each optimizer should report one shared resolution matrix.
The optical checks print the largest change in prediction divided by the
corresponding measurement uncertainty. If it matters for your experiment,
reduce the tolerance and repeat the fit.
