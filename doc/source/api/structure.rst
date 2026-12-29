.. _api-ctr-structure:

Unit cells, crystals and films
==============================

Unit cells and crystals
-----------------------

.. autoclass:: orgui.datautils.xrayutils.CTRuc.UnitCell
   :members: F_uc, F_bulk, prepare_form_factors, crystallinity, crystallinity_layers,
             layer_crystallinity,
             getLayerCrystallinity, setLayerCrystallinity, addCrystallinityParameter,
             setReferenceUnitCell, supercell, affine_layer_transform,
             as_surface_termination, wyckoff_sites, wyckoff, set_wyckoff_atom_parameter,
             set_wyckoff_site_parameter, wyckoff_couplings, wyckoff_site_couplings,
             atom_wyckoff_metadata, addWyckoffParameter, addWyckoffParameters,
             addWyckoffShift, addWyckoffShifts
   :member-order: bysource

.. autoclass:: orgui.datautils.xrayutils.CTRcalc.SXRDCrystal
   :members: from_stack, F, F2, F_surf, evaluate_kinematic, setGlobalReferenceUnitCell,
             addWyckoffParameter, addWyckoffShift, dwba, specular_reflectivity
   :member-order: bysource

Films and epitaxial interfaces
------------------------------

.. autoclass:: orgui.datautils.xrayutils.CTRfilm.Film
   :members: F_uc, uc_area, setReferenceUnitCell, addWyckoffParameter,
             addWyckoffParameters, addWyckoffShift, addWyckoffShifts
   :member-order: bysource

.. autoclass:: orgui.datautils.xrayutils.CTRfilm.EpitaxyInterface
   :members: F_uc, uc_area, setReferenceUnitCell, setCrystallinityProfile,
             crystallinity_profiles, addWyckoffParameter, addWyckoffParameters,
             addWyckoffShift, addWyckoffShifts
   :member-order: bysource

Crystallinity profiles
----------------------

.. autoclass:: orgui.datautils.xrayutils.CTRcrystallinity.CrystallinityProfile
   :members: evaluate
