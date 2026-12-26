Single-crystal data reduction
=============================

Use orGUI to locate reflections on 2D detector images, integrate intensities
along a crystal truncation rod (CTR) or reconstruct a reciprocal-space map.
If you already have reduced rods, go straight to
:doc:`loading, plotting and fitting CTR measurements <ctr_data_workflow>`.

Open a scan
-----------

Load the experiment configuration and select the beamline backend that reads
your scan files. Open a scan in the **Scan data** dock and inspect a frame
in the **Scan Image browser**.

.. toctree::
   :maxdepth: 1

   GUI overview <gui_overview>
   Startup and configuration <startup_configuration>
   Beamline backends <beamline_backends>

Orient the crystal
------------------

Check the detector calibration and sample angles. Assign known reflections
manually or use automatic indexing to determine the crystal orientation.
Before integrating, check that predicted reflections coincide with the
observed peaks.

.. toctree::
   :maxdepth: 1

   Detector and diffractometer geometry <geometry>
   Setting the UB matrix <ub_matrix>

Integrate reflections or reconstruct a map
-------------------------------------------

For stationary scans, use ``hklscan`` to integrate a region of interest (ROI)
where the rod crosses the Ewald sphere in each image. For rocking scans,
use ``rocking hklscan`` to integrate across the scan at selected points along
the rod. To examine the intensity distribution around a rod or peak,
reconstruct a three-dimensional grid. The :doc:`worked comparison
<scan_mode_equivalence>` shows all three approaches on synthetic detector
images.

.. toctree::
   :maxdepth: 1

   Image and rocking scan integration <image_integration>
   Reciprocal-space reconstruction <reciprocal_space_reconstruction>

Repeat the reduction
--------------------

Once you have checked a scan in the GUI, use a startup script to repeat the
reduction across a series of scans.

.. toctree::
   :maxdepth: 1

   Command line and scripting <entry_points>

Before fitting, check :ref:`what the reduced values and their uncertainties
represent <ctr-measurements>`. Continue to :doc:`surface_xray_scattering/refinement`
to compare the rods with a crystal or thin-film model.
