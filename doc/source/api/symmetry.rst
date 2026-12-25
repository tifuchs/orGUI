.. _api-ctr-symmetry:

Surface symmetry and Wyckoff sites
==================================

.. automodule:: orgui.datautils.xrayutils.CTRsymmetry
   :members: SurfaceCellSpec, SurfaceSymmetryModel, possible_wyckoff_positions,
             sites_from_seed, model_from_seed, surface_unitcell_from_seed
   :member-order: bysource

Surface terminations and CIF input
----------------------------------

.. autofunction:: orgui.datautils.xrayutils.CTRsymmetry.surface_terminations

.. autofunction:: orgui.datautils.xrayutils.CTRsymmetry.structure_from_cif

.. autoclass:: orgui.datautils.xrayutils.CTRsymmetry.SurfaceTermination
   :members: build_unitcell, outermost_atoms
