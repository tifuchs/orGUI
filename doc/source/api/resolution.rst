.. _api-ctr-resolution:

Instrumental resolution
=======================

Resolution functions
--------------------

.. autoclass:: orgui.datautils.xrayutils.CTRresolution.ResolutionFunction
   :members: width, weights, quadrature
   :member-order: bysource

.. autoclass:: orgui.datautils.xrayutils.CTRresolution.BoxResolution
   :members:
   :member-order: bysource

.. autoclass:: orgui.datautils.xrayutils.CTRresolution.GaussianResolution
   :members:
   :member-order: bysource

Convolution and sampling
------------------------

.. autofunction:: orgui.datautils.xrayutils.CTRresolution.fast_convolve

.. autofunction:: orgui.datautils.xrayutils.CTRresolution.sample_structure_factor

.. autofunction:: orgui.datautils.xrayutils.CTRresolution.fast_convolve_intensity

.. autofunction:: orgui.datautils.xrayutils.CTRresolution.sample_intensity
