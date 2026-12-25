.. _api-ctr-surfaces:

Surface profiles and terminations
=================================

Height distributions
--------------------

.. autoclass:: orgui.datautils.xrayutils.CTRdistributions.SurfaceProfile
   :members: support, occupancy, correction, surface_occupancy
   :member-order: bysource

.. autoclass:: orgui.datautils.xrayutils.CTRdistributions.PoissonProfile
   :members:
   :member-order: bysource

.. autoclass:: orgui.datautils.xrayutils.CTRdistributions.RecenteredSkellamProfile
   :members:
   :member-order: bysource

Rough surfaces
--------------

.. autoclass:: orgui.datautils.xrayutils.CTRfilm.PoissonSurface
   :members: F_uc, uc_area, setReferenceUnitCell, flat_domain_corrections,
             setCrystallinityProfile, crystallinity_profile, addWyckoffParameter,
             addWyckoffParameters, addWyckoffShift, addWyckoffShifts
   :inherited-members:
   :member-order: bysource

.. autoclass:: orgui.datautils.xrayutils.CTRfilm.SkellamSurface
   :members: F_uc, uc_area, setReferenceUnitCell, flat_domain_corrections,
             setCrystallinityProfile, crystallinity_profile
   :inherited-members:
   :member-order: bysource

Height corrections and termination cells
----------------------------------------

.. autoclass:: orgui.datautils.xrayutils.CTRfilm.FlatHeightCorrections
   :members: excluded_probability, iter_states, as_array
   :member-order: bysource

.. autofunction:: orgui.datautils.xrayutils.CTRutil.generate_surface_termination_cells
