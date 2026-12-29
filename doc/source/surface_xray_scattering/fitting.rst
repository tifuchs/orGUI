.. _ctr-fitting:

Fitting CTR measurements
========================

In these examples, ``opt`` is a
:class:`~orgui.datautils.xrayutils.CTRopt.CTROptimizer`. It combines a
crystal model and a measured ``CTRCollection`` to compute predictions,
residuals and statistics. A numerical solver such as SciPy's
``least_squares`` searches the selected structural parameters.
The :doc:`/ctr_data_workflow` tutorial provides complete
examples for structure-factor data and absolute reflectivity.

Define the model and fitted parameters
--------------------------------------

Start with a configured ``SXRDCrystal`` and reduced measurements with known
quantity metadata. H, K, and L are reference-cell reciprocal lattice units;
``sfI`` contains F amplitudes or dimensionless corrected R, as declared by
``ctr.reduction.quantity``. Supply finite, point-aligned observations and
strictly positive uncertainties in the same units as those observations.

Select the structural parameters and bounds on the model before constructing
the optimizer. For example, if the first two atoms of a surface ``UnitCell``
form its terminating plane, this registers one shared fractional-z parameter:

.. code-block:: python

   surface.addFitParameter(
       ([0, 1], ["z", "z"]),
       limits=(-0.03, 0.04),
       name="surface_expansion",
   )

The bounds here are fractional cell coordinates, not Angstrom. Choose them
for the actual model; other atomic parameters retain their own documented
units. Crystal-level ``addFitParameter`` can couple parameters across named
components, and :doc:`/wyckoff_fitting` covers symmetry-aware parameter binding.
Unselected model parameters remain fixed.

Fit an absolute material lattice length in Angstrom with
``cell.addFitParameter({"lattice": "c"}, limits=(3.7, 4.0), name="film_c")``.
For a linked film, interface and surface, register one crystal parameter:

.. code-block:: python

    crystal.addFitParameter(
        {"film": {"cell": "unitcell", "lattice": "c"},
         "interface": {"cell": "top", "lattice": "c"},
         "cap": {"cell": "terminations", "lattice": "c"}},
        limits=(3.7, 4.0), initial=3.84, name="film_c",
    )

The fit updates the material geometry at fixed fractional atomic coordinates.
The measurement reference retains its original lattice. Supply an initial
length when the selected cells start at different values.

The optimizer deep-copies both the model and measurements. Changes made later
to the originals do not change the fit; use ``opt.model`` for the fitted
model and ``opt.xtal`` for its coherent crystal. These are the
same object for an ordinary ``SXRDCrystal``; an incoherent model wrapper owns
the coherent crystal separately.

Choose the scattering calculation and scale policy
-------------------------------------------------------

The default crystal calculation is kinematical and accepts F datasets only.
For optical fits of specular R data, see :doc:`xrr`. For mixed F/R collections,
non-specular R data, or other distorted-wave calculations, enable
``opt.set_dwba()`` before preparation and provide the measurement
geometry and polarization described in :ref:`dwba-fitting`.

By default, every F rod has its own positive analytical scale
(``"F": "scaled"``), including a specular F rod, while R remains on its
absolute scale with multiplier one (``"R": "fixed"``). The declared quantity
determines these defaults; the indices ``(0, 0)`` do not imply reflectivity.

Each rod resolves to one of three policies:

* ``"fixed"`` multiplies the prediction by one. Use it when the model and
  measurement already share an absolute scale.
* ``"scaled"`` determines an independent multiplier for each selected rod.
* ``"global"`` determines one shared multiplier for all rods assigned to the
  global group. That group must contain only F or only R; combining both
  quantities in one global group raises ``ValueError``.

For unscaled prediction :math:`m_i`, observation :math:`y_i`, supplied
uncertainty :math:`\sigma_i`, and rod weight :math:`w_i`, the fitted scale is

.. math::

   a = \frac{\sum_i w_i m_i y_i / \sigma_i^2}
            {\sum_i w_i m_i^2 / \sigma_i^2}.

The sums cover one rod for ``"scaled"`` or the complete global group for
``"global"``. The scale multiplies the prediction in the stored F or R
representation; observations and uncertainties are preserved. It is
recalculated at every model evaluation rather than added to the numerical
parameter vector. A zero prediction norm or a nonpositive/nonfinite fitted
scale is invalid, so select physically meaningful starting parameters.

The constructor accepts ``scale_policy={...}``, and
``set_scale_policies({...})`` partially updates the current configuration.
``"F"`` and ``"R"`` keys select quantity defaults; rod identifiers select
overrides, which take precedence over those defaults. For example:

.. code-block:: python

   opt.set_scale_policies({"F": "global"})
   rod_id = opt.CTRs[0].ctr_id
   opt.set_scale_policy(rod_id, "fixed")
   policies = opt.get_scale_policy()  # complete configuration
   selected_policy = opt.get_scale_policy(rod_id)

Use a rod's full ``ctr_id`` when multiple datasets have the same h and k.
The shorthand ``(h, k)`` is accepted only when it identifies exactly one rod.
An override affects that dataset alone; it does not rescale the observations
or change the other quantity's default.

Prepare, minimize, and inspect
------------------------------

With ``model`` already configured and at least one fitted parameter selected,
a basic kinematical F fit is:

.. code-block:: python

   from scipy.optimize import least_squares
   from orgui.datautils.xrayutils import ctr_fitting
   from orgui.datautils.xrayutils.CTRopt import CTROptimizer
   from orgui.datautils.xrayutils.CTRplotutil import CTRCollection

   measured_ctrs = CTRCollection.fromCTRFile("sample.ctr")
   opt = CTROptimizer(model, measured_ctrs)
   with ctr_fitting():
       opt.prepareFit()
       result = least_squares(
           opt.weighted_residues,
           opt.get_parameters().copy(),
           bounds=opt.get_bounds(),
       )
       prediction = opt.flat_prediction(result.x)
       diagnostics = opt.statistics(result.x)
   fitted_model = opt.model

The :ref:`fitting context <ctr-performance>` spans the full minimization.
For DWBA, ``opt`` opens a separate batch for each evaluation automatically.

Check the solver's ``result.success`` and ``result.message`` along with the
predicted curves and residuals. ``weighted_residues`` returns
:math:`\sqrt{w_i}(y_i-a m_i)/\sigma_i`; least squares minimizes their squared
sum. Rod weights are empirical objective weights, not replacement measurement
uncertainties. This example uses bound constraints only; it does not enforce
optional displacement inequality constraints.

``fitparnames``, ``get_parameters()``, and ``get_bounds()`` describe the
prepared numerical vector in the same order. ``n_parameters`` is its length;
analytical scales are counted separately in the statistical degrees of freedom.
If no numerical parameters are selected, use ``prepareFit()`` and the
prediction/statistics methods directly without calling ``least_squares``.

.. _ctr-fit-statistics:

Prediction and statistics contract
----------------------------------

Constructing a ``CTROptimizer`` does not evaluate the model. Call
``prepareFit()`` after defining fitted parameters, callbacks, resolution-width
parameters, or displacement constraints. Prediction, residual, likelihood,
and statistics methods reject an unprepared layout with a message directing
the caller back to ``prepareFit()``. Scale-policy changes invalidate the
current result, which the next evaluation refreshes. Changing a fixed
resolution model works the same way for kinematic and DWBA fits. For XRR,
call ``prepareFit()`` again after changing the resolution.

``flat_prediction(x=None, specular=True)`` is the quantity-neutral flattened
prediction API. It returns the final model values after analytical scaling, in
the same rod and point order as the stored data. ``flat_Fcalc`` remains the
F-only spelling and rejects a collection containing reflectivity. The public
``calculated_CTRs`` collection carries the same final prediction arrays and no
copied observation uncertainties. ``Rfactor`` selects only F data and
``Rfactor_R`` selects only R data; a quantity absent from the collection
returns ``None`` without warning.

The built-in kinematical optimizer still accepts structure-factor data only.
These quantity-aware outputs also define the common result contract used by
models that can predict reflectivity.

Call ``opt.set_dwba()`` to opt into live DWBA predictions. In that mode,
each rod's polarization reduction and measured six-circle records or z-mode
scan rule determine the intensity calculation. Structure-factor rods
receive an effective F prediction using their conventional pointwise P;
corrected-reflectivity rods receive the flux reflectivity R directly. Stored observations and errors
are never converted between these representations. The complete geometry,
polarization, bulk, and limitation contract is documented in
:ref:`the DWBA fitting section <dwba-fitting>`.

Analytical scale policies are configured explicitly:

.. code-block:: python

   opt.set_scale_policies({
       "F": "global",       # one scale shared by the default F group
       (0, 0): "fixed",      # use full ctr_id when hk is ambiguous
   })
   opt.prepareFit()
   prediction = opt.flat_prediction()
   diagnostics = opt.statistics()

``"fixed"`` uses a multiplier of one, ``"scaled"`` fits one analytical scale
per selected rod, and ``"global"`` fits one scale for the nonempty global
group. Analytical scales count as fitted parameters in the reported degrees
of freedom. ``statistics()["covariance"]`` is scaled by the reduced
chi-square, so its diagonal square root equals the reported parameter errors.
When the degrees of freedom are nonpositive or the local covariance is not
estimable, the unavailable statistics and parameter errors are ``None`` and a
warning is emitted. Raw chi-square and the available F/R diagnostics remain
reported. The p-value retains the existing chi-square interpretation and is
therefore heuristic when empirical per-rod weights differ from one.

As an example of a specialized subclass, ``CTROptAngleCorrection`` adds an
optional empirical sinusoidal correction based on measured omega, with fitted
phase and amplitude when ``useAnglecorr=True``. It is a kinematical extension
of ``CTROptimizer`` and does not support DWBA fitting.

Instrumental resolution for mixed acquisition modes
---------------------------------------------------

See :doc:`/ctr_resolution` for the convolution and sampling conventions.

For a kinematic fit of a rod containing more than one acquisition mode,
assign one resolution label per observation before constructing the optimizer.
Set the resolution model for each label and the source L grid for each rod:

.. code-block:: python

    from orgui.datautils.xrayutils.CTRresolution import GaussianResolution
    from orgui.datautils.xrayutils.CTRopt import CTROptimizer
    from orgui.datautils.xrayutils.CTRplotutil import CTRCollection

    rod.resolution_labels = acquisition_modes
    opt = CTROptimizer(model, CTRCollection([rod]))
    opt.set_resolution(
        {"rocking": GaussianResolution(0.04), "stationary": GaussianResolution(0.06)},
        calculation="convolve", grid={rod.ctr_id: source_l},
    )
    opt.prepareFit()

The example widths are FWHM in reference L units. A width that depends on
gamma or delta uses the measured central angles in radians. The calculation
integrates intensity on each rod's source grid augmented by its measured
centers, then takes the square root. Repeated L centers remain distinct
observations, and the optimizer estimates one scale per scaled rod.

Saving and resuming a fit
-------------------------

To resume a crystal fit, save the optimizer and supply the same measurements
when loading it. For example, with a prepared optimizer and a CTR collection
named ``rods``, use

.. code-block:: python

    from orgui.datautils.xrayutils.CTRopt import CTROptimizer

    opt.toFile("fit.xpr")
    restored = CTROptimizer.fromFile("fit", rods)
    chi2 = restored.weighted_residues2().sum()

A bare output name selects ``.xtal``. The ``.h5`` companion stores named
constraints, scale policies, the DWBA switch, orientation and bulk attenuation,
the optical-only ``calculation="xrr"`` selection and box or Gaussian resolution
settings. Resolution widths and source grids remain in reference r.l.u.
Linear constraints reload directly. Supply callable constraints by name with
``functions={"constraint_name": function}``. The separate
``constraintsToDict()`` and ``constraintsFromDict()`` methods remain available.
Frozen profiles, optimizer subclasses, fit callbacks and custom resolution
kernels cannot be saved this way.

The companion references the measurements. Supply the original rod order,
weights, reduction, scan geometry, measured angles and resolution labels.
The loader checks the supplied measurements before preparing the fit.
``CTRCollection.fromCTRFile`` and file-based ``fromANAROD`` record a SHA-256
digest at import. The companion stores that digest and the data path relative
to the companion. If the file is on another Windows drive, the writer warns
and stores only the file name and digest. For externally
imported arrays, ``data_file=`` on
``opt.toFile`` records a file reference at save time.

``SXRDCrystal.fromFile("fit")`` still loads the crystal and fit parameters
alone. Its ``source`` records the absolute model path and hashes of the files
read. A derived companion retains that input record. Saving only the model
with ``fit_settings=True`` replaces any previous optimizer settings at that
basename. Use ``opt.toFile`` to keep them.

For repeated evaluations of the same rods, see :ref:`ctr-performance`.
