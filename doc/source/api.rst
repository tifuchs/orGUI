API
===

GUI API
-------

Application Entry Point
~~~~~~~~~~~~~~~~~~~~~~~

.. automodule:: orgui.main
   :members:
   :member-order: bysource
   :show-inheritance:

Main GUI
~~~~~~~~

.. automodule:: orgui.app.orGUI
   :members:
   :member-order: bysource
   :show-inheritance:

.. _backend-api:

Backend API
-----------

.. automodule:: orgui.backend.scans
   :members:
   :member-order: bysource
   :show-inheritance:

Surface X-ray scattering API
-----------------------------

Distorted-wave Born approximation
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. autoclass:: orgui.datautils.xrayutils.CTRdwba.DWBAContribution
   :members:
   :member-order: bysource

.. autoclass:: orgui.datautils.xrayutils.CTRdwba.DWBAResult
   :members:
   :member-order: bysource

.. autoclass:: orgui.datautils.xrayutils.CTRdwba.DWBAState
   :members: set_orientation, set_ctr_geometry, prepare, prepare_from_glancing, prepare_from_vlieg, evaluate, evaluate_prepared, evaluate_from_glancing, evaluate_from_vlieg, reflectivity, set_field_cache_capacity, cache_info, clear_cache
   :member-order: bysource

.. automethod:: orgui.datautils.xrayutils.CTRopt.CTROptimizer.set_dwba

.. automethod:: orgui.datautils.xrayutils.CTRopt.CTROptimizer.get_dwba

Optical layers and water
~~~~~~~~~~~~~~~~~~~~~~~~

.. autoclass:: orgui.datautils.xrayutils.CTRopticalfit.CrystalOpticalProfile
   :members: add_layer, attach_water, layer_summary, freeze
   :member-order: bysource

.. autoclass:: orgui.datautils.xrayutils.CTRopticalfit.OpticalProfileModel
   :members: from_model, add_layer, layer_summary, stratified_optical_profile, reflectivity
   :member-order: bysource
