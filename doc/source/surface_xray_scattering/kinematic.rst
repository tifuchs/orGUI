Kinematic scattering of CTRs and diffraction rods
=================================================

For a rod scan, hold the in-plane indices :math:`h,k` fixed and vary
:math:`L` in reference-cell reciprocal lattice units. Truncating a bulk
crystal at the surface produces crystal truncation rods (CTRs) through
its Bragg reflections. A surface superstructure can also produce rods
at fractional substrate indices.

**Calculate a rod.** Start with :ref:`ctr-amplitudes` to see how the
unit-cell and bulk amplitudes combine. For a coherent crystal,
``SXRDCrystal.F`` gives the complex amplitude and ``SXRDCrystal.F2``
gives its squared magnitude. Use ``F2`` for an incoherent mixture of
domains, where there is no unique complex amplitude.

**Check the range of the approximation.** For a fixed incidence angle,
the :doc:`attenuation notebook </dwba/kinematic_attenuation>` compares
the kinematic and DWBA predictions along a non-specular rod. It shows
how to estimate the lowest exit angle at which a single bulk attenuation
parameter works for the example film.

To calculate rods for a specific sample, :doc:`build a model <models>`
and :doc:`fit the measured rods <refinement>`.

.. toctree::
   :maxdepth: 1

   /ctr_structure_factors
