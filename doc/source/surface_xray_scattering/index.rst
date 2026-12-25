Surface X-ray scattering
=========================

Choose a calculation from the geometry of the measurement and the
contrast you need to resolve.

* **Kinematic scattering** gives the amplitude along a diffraction rod
  from the atomic positions, occupancies and termination of the crystal.
* **DWBA** includes the incident and exit wave fields at the interface.
  Use it to examine refraction, reflection and interference with the
  crystalline amplitude, on or off the specular rod.
* **Fast specular XRR** uses the depth-dependent optical profile.
  Compare it with DWBA over the measured range before using it to fit
  a cap, a film surface or a liquid interface.

For method signatures, see the API entries for :ref:`crystal models
<api-ctr-structure>`, :ref:`DWBA <api-dwba>` and :ref:`optical layers
and water <api-xrr>`.

.. toctree::
   :maxdepth: 1
   :numbered: 1

   kinematic
   /dwba
   xrr
