orGUI documentation
===================

.. image:: https://img.shields.io/pypi/v/orGUI.svg
   :target: https://pypi.org/project/orGUI/
   :alt: Latest orGUI release on PyPI

Use orGUI to reduce single-crystal X-ray diffraction data, model scattering
from surfaces and thin films, or follow a measurement from detector images
to fitted rods.

.. container:: workflows

   .. container:: workflow

      .. rubric:: :doc:`Data reduction <data_reduction>`

      Start with 2D detector images. Orient a crystal, integrate stationary
      and rocking scans, and reconstruct reciprocal space.

      :doc:`GUI overview <gui_overview>` ·
      :doc:`Image integration <image_integration>`

   .. container:: workflow

      .. rubric:: :doc:`Surface X-ray scattering <surface_xray_scattering/index>`

      Start with measured rods or a crystal model. Fit crystal truncation
      rods (CTRs), compare kinematic scattering with DWBA and calculate
      X-ray reflectivity (XRR).

      :doc:`Fit measured rods <ctr_data_workflow>` ·
      :doc:`XRR example <surface_xray_scattering/xrr_cap_interfaces>`

**New to orGUI?** See :doc:`installation` for the Python package and Qt bindings.
For Python classes and methods, see the :doc:`API reference <api>`.

.. toctree::
   :hidden:

   installation
   Data reduction <data_reduction>
   Surface scattering <surface_xray_scattering/index>
   api
   Project <project>

AI use in development
---------------------

Version 1.4.1 was the last orGUI release with no recorded AI assistance.
Since then, the maintainers have used OpenAI Codex and Claude Code to
write and review code, develop tests, and draft documentation.
