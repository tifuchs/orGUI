.. _api-dwba:

Distorted-wave Born approximation (DWBA)
========================================

Contributions and results
-------------------------

.. autoclass:: orgui.datautils.xrayutils.CTRdwba.DWBAContribution
   :members:
   :member-order: bysource

.. autoclass:: orgui.datautils.xrayutils.CTRdwba.DWBAResult
   :members:
   :member-order: bysource

Geometry and field calculations
-------------------------------

Use ``crystal.dwba`` for a single crystal. See
:ref:`api-ctr-fitting` for native threads, slab merging and optimizer setup.

.. autoclass:: orgui.datautils.xrayutils.CTRdwba.DWBAState
   :members: profile, set_orientation, set_ctr_geometry, batch, prepare, prepare_from_glancing,
             prepare_from_vlieg, evaluate, evaluate_prepared, evaluate_from_glancing,
             evaluate_from_vlieg, reflectivity, polarization_reflectivity,
             polarization_reflectivity_from_glancing, polarization_reflectivity_from_vlieg,
             set_field_cache_capacity, cache_info, clear_cache
   :member-order: bysource

Optimizer settings
------------------

.. automethod:: orgui.datautils.xrayutils.CTRopt.CTROptimizer.set_dwba

.. automethod:: orgui.datautils.xrayutils.CTRopt.CTROptimizer.get_dwba

Height ensembles
----------------

.. autoclass:: orgui.datautils.xrayutils.CTRincoherent.SurfaceHeightDWBA
   :members: profile, evaluate, evaluate_from_glancing, evaluate_from_vlieg,
             polarization_reflectivity, polarization_reflectivity_from_glancing,
             polarization_reflectivity_from_vlieg, batch

.. autoclass:: orgui.datautils.xrayutils.CTRincoherent.DWBAEnsembleResult
   :member-order: bysource
