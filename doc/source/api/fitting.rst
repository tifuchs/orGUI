.. _api-ctr-fitting:

CTR fitting and performance controls
====================================

Fit preparation and evaluation
------------------------------

For a crystal, the default calculation is kinematic. Call
:meth:`~orgui.datautils.xrayutils.CTRopt.CTROptimizer.set_dwba` before
``prepareFit()`` for live DWBA, or pass ``calculation="xrr"`` at construction
for specular optical fitting. See the :ref:`fitting guide <ctr-fitting>`
and :doc:`/ctr_resolution` for examples and supported resolution modes.

.. autoclass:: orgui.datautils.xrayutils.CTRopt.CTROptimizer
   :class-doc-from: init
   :no-members:

.. automethod:: orgui.datautils.xrayutils.CTRopt.CTROptimizer.set_scale_policies

.. automethod:: orgui.datautils.xrayutils.CTRopt.CTROptimizer.get_scale_policy

.. automethod:: orgui.datautils.xrayutils.CTRopt.CTROptimizer.set_resolution

.. automethod:: orgui.datautils.xrayutils.CTRopt.CTROptimizer.fit_resolution

.. automethod:: orgui.datautils.xrayutils.CTRopt.CTROptimizer.prepareFit

.. automethod:: orgui.datautils.xrayutils.CTRopt.CTROptimizer.cache_info

.. automethod:: orgui.datautils.xrayutils.CTRopt.CTROptimizer.get_parameters

   Return the current parameter vector in fit order.

.. automethod:: orgui.datautils.xrayutils.CTRopt.CTROptimizer.get_bounds

   Return the lower and upper bounds in the same order after ``prepareFit()``.

.. automethod:: orgui.datautils.xrayutils.CTRopt.CTROptimizer.set_parameters

.. automethod:: orgui.datautils.xrayutils.CTRopt.CTROptimizer.flat_prediction

.. automethod:: orgui.datautils.xrayutils.CTRopt.CTROptimizer.weighted_residues

.. automethod:: orgui.datautils.xrayutils.CTRopt.CTROptimizer.statistics

The fitting context
-------------------

Use ``ctr_fitting()`` around preparation and minimization for all three
calculations. The :ref:`performance guide <ctr-performance>` shows the
complete loop. The optimizer automatically batches the rods of each DWBA
evaluation, including when the optional DWBA table budget is zero.
Use ``dwba_field_cache_capacity`` for the number of electric-field entries
per cache and ``dwba_cache_bytes`` for the fit's complex form-factor budget.
The :ref:`cache diagnostics example <ctr-cache-sizing>` checks both limits.

.. autofunction:: orgui.datautils.xrayutils.ctr_fitting

.. autofunction:: orgui.datautils.xrayutils.estimate_ctr_cache_bytes

.. autofunction:: orgui.datautils.xrayutils.ctr_fitting_info

Native form-factor cache
------------------------

The process cache serves kinematic and DWBA calculations. The explicit
tables returned by
:meth:`~orgui.datautils.xrayutils.CTRuc.UnitCell.prepare_form_factors`
apply only to kinematic calls. Supply them through the ``form_factors``
argument of ``ctr_fitting`` for a fit or use the following standalone context.

.. autofunction:: orgui.datautils.xrayutils.CTRuc.use_prepared_form_factors

.. autofunction:: orgui.datautils.xrayutils.CTRuc.form_factor_cache_stats

.. autofunction:: orgui.datautils.xrayutils.CTRuc.form_factor_cache_expected_bytes

.. autofunction:: orgui.datautils.xrayutils.CTRuc.set_form_factor_cache_budget

.. autofunction:: orgui.datautils.xrayutils.CTRuc.clear_form_factor_cache

.. autofunction:: orgui.datautils.xrayutils.CTRuc.reset_form_factor_cache_stats

DWBA and XRR controls
---------------------

For several direct calls on a fixed model, use
:meth:`~orgui.datautils.xrayutils.CTRdwba.DWBAState.batch` or
:meth:`~orgui.datautils.xrayutils.CTRincoherent.SurfaceHeightDWBA.batch`
across DWBA rods. Keep these contexts outside the optimization workflow.
For repeated XRR calculations, see
:meth:`~orgui.datautils.xrayutils.CTRopticalfit.CrystalOpticalProfile.freeze`.

.. autofunction:: orgui.datautils.xrayutils.slab_skipping

.. autofunction:: orgui.datautils.xrayutils.get_default_slab_size

.. autofunction:: orgui.datautils.xrayutils.set_default_slab_size

Native threads
--------------

For a whole fit, pass ``threads`` to ``ctr_fitting``. For individual scans,
use ``ctr_threads``. Both reuse native workers until the outer thread
context exits. See :ref:`ctr-performance` for examples.

.. autofunction:: orgui.datautils.xrayutils.ctr_threads

.. autofunction:: orgui.datautils.xrayutils.get_ctr_threads

.. autofunction:: orgui.datautils.xrayutils.set_default_ctr_threads
