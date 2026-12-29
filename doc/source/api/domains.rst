.. _api-ctr-domains:

Domain populations and height ensembles
=======================================

Coherent and incoherent states
------------------------------

.. autoclass:: orgui.datautils.xrayutils.CTRincoherent.IncoherentModel
   :members: coherent_model, setParameters, validate, to_config
   :member-order: bysource

.. autoclass:: orgui.datautils.xrayutils.CTRincoherent.IncoherentF2Model
   :members: F2
   :member-order: bysource

.. autoclass:: orgui.datautils.xrayutils.CTRincoherent.CoherentStateEnsembleModel
   :members: incoherent_fraction, accumulate_states
   :member-order: bysource

Height domains
--------------

.. autoclass:: orgui.datautils.xrayutils.CTRincoherent.PoissonHeightDomains
   :members: incoherent_fraction, target_surface
   :inherited-members:
   :member-order: bysource

.. autoclass:: orgui.datautils.xrayutils.CTRincoherent.SurfaceHeightDomains
   :members: incoherent_fraction, target_surface, optical_reference, dwba,
             specular_reflectivity

Model selection and construction
--------------------------------

.. autofunction:: orgui.datautils.xrayutils.CTRincoherent.available_incoherent_models

.. autofunction:: orgui.datautils.xrayutils.CTRincoherent.create_incoherent_model

.. autofunction:: orgui.datautils.xrayutils.CTRincoherent.create_incoherent_model_from_config
