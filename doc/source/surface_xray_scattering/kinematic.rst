Kinematic scattering of CTRs and diffraction rods
=================================================

For a rod scan, hold the in-plane indices :math:`h,k` fixed and vary
:math:`L` in reference-cell reciprocal lattice units. Truncating a bulk
crystal at the surface produces crystal truncation rods (CTRs) through
its Bragg reflections. A surface superstructure can also produce rods
at fractional substrate indices.

**Build a model.** Start with :ref:`ctr-amplitudes` to see how the
unit-cell and bulk amplitudes combine. Choose the surface cell and its
atomic sites using :doc:`/wyckoff_fitting`, then define the
:ref:`film and its interfaces <ctr-film-structure>`. For an older fit,
check :doc:`/ctr_film_migration` before changing the termination.

**Model the exposed surface.** Use :ref:`ctr-surface-structure` for a
rough film or a relaxed termination. The :doc:`dissolution example
</ctr_film_dissolution>` follows specular and non-specular rods as a film
disappears. See :ref:`ctr-domains` for averaging over terraces and
placing water above them.

**Fit measured rods.** Identify the :ref:`measured quantity
<ctr-measurements>` before comparing a prediction with the data.
The :doc:`measurement tutorial </ctr_data_workflow>` follows a rod from
loading through fitting. Use :doc:`/ctr_resolution` to account for the
instrumental width and :ref:`ctr-fitting` to choose scales and inspect
the residuals.

.. toctree::
   :maxdepth: 1

   /ctr_structure_factors
   /wyckoff_fitting
   /ctr_film_migration
   /ctr_film_dissolution
   /ctr_data_workflow
   /ctr_resolution
