Surface X-ray scattering
=========================

Start with a :doc:`crystal or interface model <models>` to predict
diffraction rods, or go straight to :doc:`structure refinement <refinement>`
if you have measured crystal truncation rods (CTRs). For raw detector
images, begin with :doc:`data reduction </data_reduction>`.

Choose a calculation
--------------------

* :doc:`Kinematic scattering <kinematic>` gives the amplitude along a
  diffraction rod from the atomic positions, occupancies and termination
  of the crystal.
* The :doc:`distorted-wave Born approximation (DWBA) </dwba>` includes
  the incident and exit wave fields at the interface.
  Use it to examine refraction, reflection and interference with the
  crystalline amplitude, on or off the specular rod.
* :doc:`Fast specular X-ray reflectivity (XRR) <xrr>` uses the
  depth-dependent optical profile.
  Compare it with DWBA over the measured range before using it to fit
  a cap, a film surface or a liquid interface.

For a direct comparison, the :doc:`RuO₂/TiO₂ diagnostics notebook
</dwba/dwba_diagnostics>` shows how surface and interface roughness
affect the kinematic and DWBA predictions.

Guides and examples
-------------------

.. toctree::
   :maxdepth: 1

   Kinematic scattering and CTRs <kinematic>
   models
   refinement
   DWBA for specular and non-specular rods </dwba>
   X-ray reflectivity (XRR) <xrr>
   notebooks

For method signatures, see the API entries for :ref:`crystal models
<api-ctr-structure>`, :ref:`DWBA <api-dwba>` and :ref:`optical layers
and water <api-xrr>`.
