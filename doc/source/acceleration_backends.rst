Acceleration Backends
=====================

orGUI has two independent acceleration selectors: one for ROI image
integration and one for CTR structure-factor calculations. Both selectors use
the same process-global syntax. Set ``ORGUI_ACCEL_BACKEND`` before importing
the affected module, before starting ``orGUI``, or before launching a batch
script.

ROI Integration
---------------

ROI integration uses the C++ backend by default. If the C++ extension is not
available and no backend is requested, ROI integration falls back to NumPy.
This is the normal path for the GUI and for batch integrations that call
``orgui.app._roi_sum_accel``.

To select the ROI backend globally for the current process, set
``ORGUI_ACCEL_BACKEND``:

.. code-block:: bash

   # Default: C++ ROI summing and C++ fitted-background support.
   export ORGUI_ACCEL_BACKEND=cpp

   # Optional: Numba ROI summing for strip-background integration.
   export ORGUI_ACCEL_BACKEND=numba

   # Disable acceleration and use the explicit NumPy fallback paths.
   export ORGUI_ACCEL_BACKEND=numpy

Valid values are ``cpp``, ``numba``, and ``numpy``. If the variable is unset,
``cpp`` is used when available. ``numpy`` means no ROI acceleration backend is
selected; the application uses its explicit NumPy fallback integration code.
The Numba backend is imported only when ``ORGUI_ACCEL_BACKEND=numba`` is set
or when it is selected explicitly in Python:

.. code-block:: python

   import orgui.app._roi_sum_accel as roi_sum

   roi_sum.set_accel_backend("cpp")
   roi_sum.set_accel_backend("numba")
   roi_sum.set_accel_backend("numpy")  # disable acceleration

The Numba ROI backend mirrors the C++ strip-background and image accumulation
functions:

* ``processImage_Carr``
* ``processImage_bg_Carr``
* ``calcMaxSum``
* ``calcBgSub``
* ``calcMaxSum_bg``

Polynomial fitted-background integration is C++ only. When the C++ extension
is available, ``processImage_polybg_Carr`` and ``interpolate_polybg_croi``
remain available from ``orgui.app._roi_sum_accel`` even if
``ORGUI_ACCEL_BACKEND=numba`` selects Numba for the strip-background counters.

CTR Structure Factors
---------------------

CTR calculations default to the C++ backend when it is available. If the C++
extension is unavailable and no backend is requested, they run the explicit
NumPy structure-factor code path. Numba is never selected or imported
automatically.

To select the CTR backend globally for the current process, set
``ORGUI_ACCEL_BACKEND``:

.. code-block:: bash

   export ORGUI_ACCEL_BACKEND=cpp
   export ORGUI_ACCEL_BACKEND=numba
   export ORGUI_ACCEL_BACKEND=numpy

Alternatively, select the backend in Python:

.. code-block:: python

   from orgui.datautils.xrayutils import CTRuc

   CTRuc.set_accel_backend("cpp")    # default when available
   CTRuc.set_accel_backend("numba")  # optional Numba backend
   CTRuc.set_accel_backend("numpy")  # disable acceleration

The active backend is stored in ``CTRuc.CTR_ACCEL_BACKEND``. To check whether
the optional Numba backend can be loaded, use:

.. code-block:: python

   CTRuc.ctr_numba_accel_available()

Calling ``CTRuc.ctr_numba_accel_available()`` imports the optional Numba CTR
module when it has not already been probed. ``CTRuc.set_accel_backend("numba")``
raises ``ValueError`` if the optional Numba backend cannot be imported.

The :doc:`calculation backend benchmark <benchmarks/ctr_accel_backends>`
compares NumPy, C++ and Numba on the same Pt rods with form-factor
caching disabled. It also measures cold DWBA calls at native thread
limits of one, two, four and eight. For repeated scans and fit trials,
see the :doc:`surface scattering benchmarks <benchmarks/ctr>`.

Native threads for XRR, DWBA and kinematic structure factors
------------------------------------------------------------

The C++ solvers for XRR, DWBA and kinematic structure factors share a
per-call thread limit. The default is one thread (serial). A positive limit
includes the calling thread. Use zero for automatic thread selection.

To set the default for programs launched from a shell, set
``ORGUI_CTR_THREADS`` before starting Python or orGUI. For example, in Bash:

.. code-block:: bash

   export ORGUI_CTR_THREADS=4

In Python, the process-wide setter overrides the environment variable.
Use the context manager to override either default for one calculation or fit:

.. code-block:: python

   from orgui.datautils.xrayutils import ctr_threads, set_default_ctr_threads

   set_default_ctr_threads(2)
   with ctr_threads(8):
       residuals = opt.weighted_residues(opt.get_parameters())

   # The limit is 2 again. Clear it to use the environment default.
   set_default_ctr_threads(None)

For kinematic structure factors and cached motif placements, the default
scheduler can use fewer workers when a scan has few atom–domain contributions.
To distribute a scan over eight workers even for a small calculation:

.. code-block:: python

   with ctr_threads(8, force=True):
       amplitude = crystal.F(h, k, l)

For repeated evaluations during fitting, use ``ctr_fitting(threads=8)``
around the entire fit as shown in :ref:`ctr-performance`.
Its first parallel kernel starts the helpers it needs. Later kinematic, DWBA,
XRR and optical-profile kernels reuse them. Nested limits share the team on
the same calling thread. Concurrent Python callers have independent teams.
Helpers sleep between calls. Exiting the outer context releases its team
when no copied context still owns it.

Eight includes the caller and up to seven helpers. The hardware thread count
and the number of independent HKL points, angles, depths or profile rows cap
the team size. With ``force=True``, each participating thread takes one
contiguous range even for a short scan. Python model assembly and sequential
slab recursion for an individual angle remain outside the parallel ranges.

For fits that evaluate the same rods many times, see
:ref:`ctr-performance` for amplitude caching and prepared form factors
and :doc:`benchmarks/ctr` for measured costs and numerical comparisons.
