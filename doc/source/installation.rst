Installation
============

.. image:: https://img.shields.io/pypi/v/orGUI.svg
   :target: https://pypi.org/project/orGUI/
   :alt: Latest orGUI release on PyPI

orGUI requires Python 3.10 or newer. Source installations additionally need a
C++17 compiler; pip installs the Meson build tools automatically, while matching
binary wheels need no compiler.

orGUI can be installed from PyPI with its full optional dependency set:

.. code-block:: bash

   pip install orGUI[full]

For a smaller installation with only the core dependencies, use:

.. code-block:: bash

   pip install orGUI

For a worked example of fitting rods or calculating reflectivity, see
:doc:`surface_xray_scattering/notebooks`. You can read the saved results
in the documentation without installing Jupyter.

Starting the GUI
----------------

Neither command installs Qt, which is large and often supplied by the
surrounding environment. Install one binding yourself —
`PyQt5 <https://pypi.org/project/PyQt5/>`_, `PyQt6 <https://pypi.org/project/PyQt6/>`_
or `PySide6 <https://pypi.org/project/PySide6/>`_ — and select it with
``QT_API`` if several are present.

The application is started from the command line with:

.. code-block:: bash

   orGUI

To start orGUI with a configuration file, pass the file path as the first
argument:

.. code-block:: bash

   orGUI <configfile>

If OpenGL plotting fails, launch with the matplotlib backend:

.. code-block:: bash

   orGUI --no-opengl <configfile>

This overrides the saved OpenGL preference for this launch without changing it.
To keep matplotlib on future launches, disable ``OpenGL rendering`` in the
``Application style`` dialog, select ``remember this selection``, apply and
restart. Conversely, ``--opengl`` (or ``--gl``) enables OpenGL for one launch.

Machine and crystal parameters are available from the GUI through
``Config -> Machine parameters`` and ``Config -> Crystal parameters``.
Example configuration files are distributed with the source code release.

To reduce a scan, continue with :doc:`data_reduction`.

Data Loading
------------

orGUI is designed to load scans stored as Nexus files or as SPEC files with
separately stored detector images. The file browser on the left side of the
main window displays the scans found in the selected file, and a scan is opened
by double-clicking it.

SPEC columns with empty labels appear as disabled ``Unnamed SPEC column`` rows
in the file tree. Measurement groups can still be expanded and their named
counters inspected; this workaround does not rewrite the source file.

Beamlines often use different counter names, metadata conventions, and image
locations. orGUI therefore uses backend modules for beamline-specific loading.
Current backends support ID31 at ESRF and P21.2 at DESY. Support for another
beamline usually requires adding a backend in ``orgui/backend`` that normalizes
the scan metadata into orGUI conventions. See :doc:`beamline_backends` for
backend usage from the GUI or config file and for the backend implementation
structure.

For simple image stacks without scan metadata, use
``File -> Generate scan from images``.
