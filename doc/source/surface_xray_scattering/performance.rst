.. _ctr-performance:

Repeated calculations and fit performance
=========================================

Native threads and repeated motifs
----------------------------------

The C++ backend evaluates kinematic bulk and finite-cell structure factors
on one thread by default. Use ``with ctr_threads(4):`` around a calculation
or fit to divide its reciprocal-space points among up to four native
threads. The adaptive scheduler uses the point, atom and coherent-domain
counts to choose how many workers to use. Workers process contiguous ranges
in blocks of up to 256 points. A zero limit lets the scheduler use up to the
hardware thread count. The context reuses helpers across kernel calls.
With ``force=True``, each participating thread takes one contiguous range.
See :doc:`/acceleration_backends` for process and environment settings.

For finite cells whose coherent placements share the same linear transform,
the native kernel can evaluate the motif once per point and sum the
translation phases separately. Uniformly weighted periodic stacks of eight
or more placements use a finite geometric series with an explicit limit at
Bragg positions. This also works when atomic positions change between fit
trials. The change in summation order can affect floating-point rounding.

Caching amplitudes during a fit
-------------------------------

For repeated kinematic objectives, wrap the fit loop in ``ctr_fitting``.
It caches complex bulk, film, interface, surface and water structure factors
at each evaluated HKL grid. The cache compares the realized atomic basis,
scattering factors, lattice transforms and placements for each component.
A change in an underlying film can therefore invalidate a surface that
moves with it. Changing only an outer population reuses the intrinsic
amplitudes. Native translated motifs can also be reused when the height
distribution changes. For a native finite surface, the optimizer prepares the
probability-weighted material once per eligible placement domain and reuses it
on all rods in the same parameter trial.

For built-in kinematic stacks the optimizer can also reuse the first rod's
stack geometry within a single trial. On a component cache miss, the C++
backend can sum compatible interface, film or surface cells in one call.
It skips exactly zero domain weights and retains all nonzero weights,
including negative surface corrections.

.. code-block:: python

   from orgui.datautils.xrayutils import ctr_fitting
   from scipy.optimize import least_squares

   optimizer.prepareFit()
   with ctr_fitting(threads=4):
       result = least_squares(optimizer.weighted_residues,
                              optimizer.get_parameters(), bounds=optimizer.get_bounds())

The optional thread limit follows ``ctr_threads``. The default cache retains
up to 256 MiB of amplitude arrays and evicts the least recently used entries.
Set ``max_cache_bytes=None`` to keep all entries for the fit or give a byte
limit for a larger set of rods. A fresh context starts with an empty cache.
Custom scattering callbacks are evaluated live. DWBA and XRR continue to use
their optical preparation and field caches.

Reusing atomic form factors
---------------------------

The native bulk and finite-cell kernels share the process form-factor cache.
For repeated fits, Python can also prepare and retain an immutable table
before the first evaluation:

.. code-block:: python

   from orgui.datautils.xrayutils import CTRuc, ctr_threads

   cell = crystal.uc_bulk
   table = cell.prepare_form_factors(h, k, l)
   with CTRuc.use_prepared_form_factors(table), ctr_threads(8):
       amplitude = crystal.F(h, k, l)

Pass several tables to the same context for components with different grids
or species. Workers read matching vectors directly, including when the
process cache budget is zero. Changed coordinates or cell parameters are
checked against the squared momentum-transfer grid, and changed scattering
coefficients trigger a lookup or calculation for the affected species.
The Python handle retains the table across contexts and process-cache evictions.
