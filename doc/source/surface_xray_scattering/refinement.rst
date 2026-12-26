Structure refinement
====================

The :doc:`measurement tutorial </ctr_data_workflow>` follows reduced rods
from loading and plotting through fitting. Use the same sequence with
your own :doc:`crystal model <models>`.

**Identify the measured quantity.** Check each rod's
``reduction.quantity``, uncertainties and polarization metadata.
A specular rod can contain structure factors or reflectivity. Its indices
alone cannot tell you which. Check the :ref:`file formats and column
definitions <ctr-measurements>` before combining datasets.

**Select the calculation.** Match the fit to the measured quantity and
the range of the scan.

* For structure-factor data, start with the :ref:`kinematic fit
  <ctr-fitting>` if the approximation holds over the fitted range.
* For a joint fit of structure factors and reflectivities, follow the
  :ref:`DWBA fitting guide <dwba-fitting>` to supply the scan geometry
  and polarization.
* For small-angle specular reflectivity, the :doc:`XRR guide <xrr>`
  shows how to check the optical approximation against DWBA before
  refining the film profile.

**Prepare and check the fit.** Select the model parameters and bounds
before constructing ``CTROptimizer``. Use :doc:`/ctr_resolution` to
account for instrumental broadening. The :ref:`fitting guide <ctr-fitting>`
explains how to choose independent or shared scales, examine residuals
for each rod and save the fitted model. For repeated evaluations, see
:ref:`how to cache amplitudes and set thread limits <ctr-performance>`.

.. toctree::
   :maxdepth: 1

   measurements
   Fitting tutorial </ctr_data_workflow>
   fitting
   /ctr_resolution
   performance
