Surface X-ray scattering benchmarks
===================================

Use the evaluation pages to estimate the cost of a scan with a fixed
structure. Use the fitting pages to estimate the cost of one new parameter
vector, including model updates. A full minimization also depends on how
many trials the solver requests. See :ref:`ctr-performance` for the
corresponding Python contexts and their lifetimes.

.. list-table::
   :header-rows: 1

   * - Calculation
     - Fixed model
     - Changing parameters
   * - Kinematic
     - :doc:`Backends, factors and motifs <kinematic_evaluation>`
     - :doc:`Component and resolution caches <kinematic_fitting>`
   * - DWBA
     - :doc:`Wavefields, form factors and batches <dwba_evaluation>`
     - :doc:`Position, occupancy and field reuse <dwba_fitting>`
   * - XRR
     - :doc:`Frozen profiles and reflection solvers <xrr_evaluation>`
     - :doc:`Optical edits and shared scans <xrr_fitting>`

What the timings show
---------------------

* **Kinematic.** Caching Gaussian convolution weights cut the median
  three-rod trial from 91.5 to 36.8 ms. Adding the amplitude cache brought
  it to 26.7 ms. Forcing four threads on the 200-point Pt scan increased
  the median from 0.0811 to 0.1545 ms. On the 4,000-point scan it fell
  from 0.593 to 0.231 ms.
* **DWBA.** One 1,024-point rod needed 1,025 field entries. Revisiting
  nine occupancies on two rods needed 18,441 entries. Raising the field
  limit from 16,384 to 18,441 cut the median trial from 76.2 to 64.9 ms.
  Batching four fixed-model evaluations cut the serial median from
  13.11 to 8.04 ms. With a retained preparation, four threads reduced
  the 1,024-point scan from 13.91 to 4.98 ms.
* **XRR.** Freezing the profile was 34.9 times faster than checking the
  live crystal on an identical scan and 1.3 times faster on new grids.
  Preparing the optimizer once cut the one-thread median from 1.83 to
  1.28 ms per optical trial. Four threads brought it to 0.52 ms.

The :doc:`uncached backend comparison <ctr_accel_backends>` measures a
different workload. On a 4,000-point Pt rod, the serial full-crystal
calculation took 1.13 ms with NumPy, 0.95 ms with Numba and 0.58 ms
with C++. Cold DWBA on the same rod took 77.52 ms with one thread and
51.71 ms with a limit of eight, including preparation and field solves.

Reading the tables
------------------

In the six evaluation and fitting notebooks, each row runs separately,
in table order. The runner clears the native
form-factor cache between settings, constructs the model, opens the
specified contexts and runs two warm-up rounds. It then measures 15
rounds with a monotonic clock. Each sample is the mean time per call
within that round. The tables give the median and middle 50% of these
samples. Speedup divides the first row's median by the current median
within the same table. Small differences can reflect machine load or
clock changes between settings.

All settings in a table receive the same input sequence. The runner
checks shapes, finite values and pointwise agreement outside the timer,
including on warm-up calls. Fit outputs must change during the sequence.
The **Max abs. Δ** column reports the largest absolute difference from the first
row over all points and calls. Rows marked **approx.** report the effect
of a deliberate optical approximation and skip the equality test.

The saved run used an AMD Ryzen AI 9 HX 370 with 24 logical CPUs on
Windows 11, Python 3.14.10 and NumPy 2.5.5. Thread counts are limits
including the caller. The runner sets common BLAS, OpenMP and Numba
thread limits to one before importing NumPy. The
:download:`round timings and cache counters <../../../benchmarks/ctr/results.json>`
include version information. The process and electric-field tables count
only timed calls. Each row's ``field_cache`` gives these field counts.
``fit_cache`` contains cumulative counts from setup onward and flags
relative to the end of warm-up. Cache sizes describe the end of each run.

Dry films with a Maxwell cap
----------------------------

Which part of a fit changes matters. A film occupancy edit requires a new
optical snapshot for DWBA and XRR. A cap-only edit reuses that snapshot
and updates the optics. The kinematic fit checks the cap against the film
density without rendering optical profiles.

The separate ``python -m benchmarks.ctr.no_domains`` diagnostic measures
one call per update with four native threads. These times include call
counters and can vary with system load. The 18-layer films have no
incoherent domains. DWBA and kinematic trials use three 128-point rods.
XRR uses one 256-point specular scan.

.. list-table:: Time per fit update in milliseconds
   :header-rows: 1

   * - Calculation
     - Surface
     - Occupancy
     - Growth rate
     - Cap thickness
     - Repeat
   * - DWBA
     - Poisson
     - 277.84
     - 188.42
     - 84.83
     - 7.98
   * - DWBA
     - Skellam
     - 317.59
     - 262.74
     - 135.58
     - 7.94
   * - XRR
     - Poisson
     - 178.80
     - 78.75
     - 12.10
     - 0.29
   * - XRR
     - Skellam
     - 174.65
     - 100.09
     - 19.03
     - 0.37
   * - Kinematic
     - Poisson
     - 21.27
     - 20.22
     - 11.19
     - 11.20
   * - Kinematic
     - Skellam
     - 23.55
     - 23.44
     - 13.80
     - 13.28

Each row applies the updates from left to right, then repeats the last
parameter vector. Both DWBA repeats reused the scattering intensities.
The cap-only kinematic step illustrates the cost of checking a parameter
that has no effect on the calculated structure factors. Keep it fixed
when fitting kinematic data alone.

Reproducing the results
-----------------------

Open any of the six notebooks in a checkout with the native CTR extension
built. Use a kernel with Matplotlib and the house styles from the separate
``datautils`` package (``from datautils import styles``). The first code cell
measures the workload,
then each comparison cell draws its plot and table. Run one notebook at
a time to avoid competing for CPU resources.

To run just one page from the command line without changing the saved
results, use the first command below. To refresh the published results,
run the second command and then the third. They measure all six workloads
sequentially and rebuild the notebook outputs from the saved samples.

.. code-block:: console

   python -m benchmarks.ctr --path dwba --mode fitting --rounds 15
   python -m benchmarks.ctr --rounds 15 --json benchmarks/ctr/results.json
   python -m benchmarks.ctr.notebooks

Add ``--figures doc/build/ctr-figures`` to the last command to export
the same plots as vector PDFs and 300 dpi PNGs. The plots use the
``JACS_comm`` double-column format.

Numba is optional. Sphinx reads the saved results without executing any
benchmarks. To refresh the separate uncached comparison, run the
``ctr_accel_backends.ipynb`` notebook in ``doc/source/benchmarks``
with the intended orGUI build on the kernel's import path.

.. toctree::
   :hidden:

   kinematic_evaluation
   kinematic_fitting
   dwba_evaluation
   dwba_fitting
   xrr_evaluation
   xrr_fitting
   Uncached calculation backends <ctr_accel_backends>
