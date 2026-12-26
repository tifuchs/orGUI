Example notebooks
=================

Each example shows saved plots and results. To change parameters,
download the notebook from its page and run it in Jupyter with
:doc:`orGUI installed </installation>`. For the measured rods, film
dissolution and DWBA examples, open the notebooks in ``doc/source`` or
its subdirectories in an `orGUI checkout <https://github.com/tifuchs/orGUI>`_.
This keeps the data in ``doc/source/_static`` and the crystal models in
``examples/CTR`` available. The XRR example needs no external data files.

Measured rods and film structure
--------------------------------

* :doc:`Load, plot and fit CTR measurements </ctr_data_workflow>`
  with examples for structure factors and absolute reflectivity.
* :doc:`Follow a dissolving RuO₂ film </ctr_film_dissolution>` through
  five stages and compare the density profile with two diffraction rods.

Kinematic scattering and DWBA
-----------------------------

* :doc:`Separate surface and interface roughness </dwba/dwba_diagnostics>`
  by comparing three versions of the same film.
* :doc:`Estimate kinematic attenuation </dwba/kinematic_attenuation>`
  and find the range of a rod where it reproduces the DWBA result.

Caps and water
--------------

* :doc:`Compare film–cap interfaces <xrr_cap_interfaces>` at fixed
  cap inventory and examine the resulting X-ray reflectivity.
* :doc:`Compare dry and hydrated films </dwba/water_model_comparison>`
  on rough and flat surfaces.
* :doc:`Compare optical references </dwba/water_dwba>` for step and
  layered water models.
* :doc:`Vary the damping of water layers </dwba/layered_water_damping>`
  while keeping the layer spacing fixed.
