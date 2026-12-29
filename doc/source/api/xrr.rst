.. _api-xrr:

XRR profiles, optical layers and water
======================================

Access the live profile through ``crystal.dwba.profile`` or
``ensemble.dwba.profile``. For direct XRR use
:meth:`~orgui.datautils.xrayutils.CTRcalc.SXRDCrystal.specular_reflectivity`
or :meth:`~orgui.datautils.xrayutils.CTRincoherent.SurfaceHeightDomains.specular_reflectivity`.
See :ref:`api-ctr-fitting` for the ``calculation="xrr"`` option, native
threads and optical slab controls.

Live crystal profile
--------------------

.. autoclass:: orgui.datautils.xrayutils.CTRopticalfit.CrystalOpticalProfile
   :members: slab_size, water_solver, freeze, augment_film, add_layer, attach_water,
             layer_summary, stratified_optical_profile, state_profiles, validate_dwba
   :member-order: bysource

Frozen optical profile
----------------------

.. autoclass:: orgui.datautils.xrayutils.CTRopticalfit.OpticalProfileModel
   :members: from_model, augment_film, add_layer, layer_summary, state_profiles,
             stratified_optical_profile, reflectivity, validate_dwba
   :member-order: bysource

Layered propagation
-------------------

For a slab stack, use ``reflection_amplitude`` when only the surface
reflection is needed. Use ``solve_electric_field`` for the internal fields.

.. autoclass:: orgui.datautils.xrayutils.CTRoptics.StratifiedProfile
   :members: from_function, reflection_amplitude

.. autofunction:: orgui.datautils.xrayutils.CTRoptics.solve_electric_field

.. autofunction:: orgui.datautils.xrayutils.CTRoptics.sample_electric_field
