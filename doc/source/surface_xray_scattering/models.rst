Crystal and interface models
============================

Start with the substrate and work towards the exposed surface. If you
already have a fitted crystal, check :doc:`/ctr_film_migration` before
changing the film termination.

Build the crystal
-----------------

Choose a surface cut and check that the calculated rods and the
measurements use the same :ref:`reference cell <ctr-amplitudes>`.
Stack the films in growth order, then set the strain coupling and
offset at each buried interface. Use the crystallinity guide if the
degree of order varies through a layer.

.. toctree::
   :maxdepth: 1

   /wyckoff_fitting
   films
   epitaxy
   crystallinity

Describe the surface
--------------------

Choose the termination of each terrace and how to average scattering
over domains. For a wet surface, distinguish water attached to individual
terraces from :ref:`an optical layer above a cap <xrr-stacked-interfaces>`.
The :doc:`dissolution example </ctr_film_dissolution>` follows the density
and diffraction rods as a film disappears.

.. toctree::
   :maxdepth: 1

   surfaces
   domains
   water
   dissolution

To adjust a model against measurements, continue to :doc:`refinement`.
