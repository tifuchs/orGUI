# Full-model CTR fitting performance

Baseline commit `2ed9a58` includes the five-sigma convolution window and
full-content fit cache keys. Keep those settings fixed in comparisons.
The target is a warm objective evaluation in which the bulk, interface,
film and surface atomic coordinates, growth rate and linked material c
length can all change.

## Evidence and priorities

The synthetic 40-layer film used 1,200 observations per rod, 50,001 source
L nodes and Gaussian FWHM 0.018 r.l.u. A four-rod trial had 4 amplitude
cache hits and 68 misses. Median times in one run were 348, 160 and 143 ms
with one, four and eight native threads. Thread limits remain caller-owned.
In a separate temporary prototype, sharing termination sets and avoiding
duplicate lattice rebuilds reduced a one-rod, four-layer-cycle trial from
283 to 176 ms. These local timings depend on machine load.

## Implementation sequence

1. **Build only the required termination sets.** Within one surface binding,
   generate the film reference bank and its tagged row map once per distinct
   vertical repeat count. When the same parameter update will rebuild a
   legacy surface for changed lattice lengths, perform that binding once
   after updating all cells. Preserve standalone setters, explicit banks,
   changing motifs, reference geometry and live basis synchronization.
2. **Separate a motif from its translations.** In the native finite-cell
   sum, detect identical linear domain transforms. Compute each atom's
   scattering once per point, then multiply the complex sum by the weighted
   translation sum. Keep the direct path for unequal transforms, small
   unprofitable cases and bulk attenuation. Do not reuse a stale grid or
   motif when a parameter changes.
3. **Sum periodic translations analytically.** Require uniform weights and
   a regular translation sequence. Reduce the phase increment modulo a
   full turn and use a stable finite sum near integral turns. Retain direct
   weighted summation for irregular translations or weights.

## Conventions and verification

Reference HKL in r.l.u. maps to local HKL through the existing
`refHKLTransform`. Domain linear maps in Cartesian space act on fractional
sites through `R_mat_inv @ linear @ R_mat`. Translations are fractional in
the local cell. Use positive phase `2*pi*(h*x + k*y + l*z)`. Keep the same
Q components in inverse angstroms, Debye-Waller terms, complex atomic
factors, signed dimensionless weights and amplitude in electrons. The
surface and film c lengths used for repeat counts are in angstroms.

Test changes against independently rebuilt stacks, including atom and
lattice updates, mixed slab lengths and copied models. Compare complex
amplitudes with explicit sums for irregular, signed, strained, rotated and
periodic placements, exact and nearby Bragg points, and cancellation.
Rebuild the extension, run targeted and broader CTR regressions and time
the same complete model updates before and after. Record any limitations
and benchmark results here.

## Implementation and measurements

All three steps are implemented. The native shortcut applies to finite
cells with identical linear transforms across the placement list. For
eight or more equally weighted placements, the candidate period is the
end-to-end displacement divided by the number of intervals. Each original
translation must be reproduced exactly. This accommodates a fractional
starting height without rounding away any measured displacement. Single
atoms use the direct path unless this periodic check succeeds. Bulk cells
retain their original attenuation calculation.

Run `python -m benchmarks.benchmark_ctr_full_fit` from the checkout after
building the native extension. The script prints the binary path. Use
`--save baseline.npz` on the baseline checkout with the same benchmark
script and `--reference baseline.npz` on the updated one to compare all
predictions. Each row below is the median of nine changed trials after two
warmups. The four fractional z coordinates and growth rate vary every
trial. Linked c also varies where indicated. Timing includes parameter
updates, scattering, convolution and publication of fixed-scale amplitudes.

| Layers per cycle | Linked c | Rods | Threads | Baseline (ms) | Updated (ms) | Speedup |
| ---: | :---: | ---: | ---: | ---: | ---: | ---: |
| 2 | no | 1 | 1 | 59.95 | 40.41 | 1.48× |
| 4 | yes | 1 | 1 | 206.41 | 126.26 | 1.63× |
| 2 | yes | 4 | 1 | 361.40 | 225.42 | 1.60× |
| 2 | yes | 4 | 4 | 169.21 | 127.81 | 1.32× |

The largest relative amplitude difference across these trials was below
1.54e-13. Changing the summation order can change floating-point rounding,
especially near extinction. Regression tests compare complex amplitudes
against sums of separate placements with an absolute tolerance near zero.

## CTR prediction profile at a09b495

The synthetic 40-layer kinematic model in
`benchmarks/benchmark_ctr_full_fit.py` has four rods with 1,200 observations
each. Each rod uses 48,342 retained grid points and 1,176,415 weights with a
Gaussian FWHM of 0.018 r.l.u. and a ±5σ cutoff. Each call changes all six
fitted values (`linked_c`, `bulk_z`, `interface_z`, `film_z`, `growth` and
`surface_z`). Scale, resolution and HKL grids stay fixed. Times cover
`flat_prediction`, including parameter updates and convolution. They exclude
model setup, optimizer search, GUI and plotting.

### Elapsed time

Three runs per thread setting with a fresh fit cache and cleared native
form-factor cache, two warmups and nine unique timed vectors per run. The
median and middle 50% of 27 uninstrumented predictions were 316.9 ms
(289.2–375.2) with one native thread and 146.0 ms (127.1–151.4) with four. All
predictions passed the saved pre-change reference check at `rtol=2e-10` and
`atol=1e-9`.

### Time by stage

Separate instrumented runs used the same protocol. These are mean elapsed
milliseconds per prediction. Rows exclude work attributed to other rows.
Timing varies with system load. C++ measurements cover the entire native
function call, including worker time as observed from Python.

| Stage | 1 thread | 4 threads | 4-thread share |
|---|---:|---:|---:|
| Native interface | 116.34 | 39.72 | 24.2% |
| Native surface | 64.84 | 26.18 | 16.0% |
| Native film | 28.68 | 10.64 | 6.5% |
| Native bulk | 14.53 | 5.45 | 3.3% |
| Other scattering including array operations | 27.96 | 29.56 | 18.0% |
| Stacking across update and rods | 23.03 | 23.00 | 14.0% |
| Remaining parameter update | 13.31 | 12.61 | 7.7% |
| Fingerprints including XXH3 | 5.23 | 5.38 | 3.3% |
| Amplitude cache lookup, copies and storage | 3.68 | 4.14 | 2.5% |
| Sparse kernel multiplication | 4.88 | 4.85 | 3.0% |
| Remaining work | 2.19 | 2.30 | 1.4% |
| Total | 304.66 | 163.82 | 100% |

Per prediction there were 20 interface, 24 surface, 8 film and 4 bulk native
calls. The interface's 16 calls with four or eight domains cost 35.87 ms at
four threads. The Python amplitude cache had 4 hits in 72 lookups. The
separate native form-factor cache had 68 hits in 76 lookups. The 96 XXH3 calls
took 1.48 ms at four threads, included in fingerprints. Removing the digest
alone would save less than 1% on this workload.

### Follow-up experiment

The model stacks during lattice refresh and again for each rod, rebuilding the
interface five times. A diagnostic retained the lattice refresh and the first
rod's stack and skipped the three subsequent stacking calls in that batch. Two
independent optimizers were timed in alternating order, sharing the
process-wide form-factor cache. Over 18 paired trials with four threads the
medians were 167.85 ms normally and 145.06 ms with reuse. Paired median saving
was 23.97 ms (middle half 6.04–30.50 ms), or 14.6% using the median paired
percentage. Reuse won 15 of 18 pairs. Maximum absolute prediction difference
was zero. The timing spread warrants repeating this on a production model.
This shortcut was confined to the probe. A production implementation would
need to guard against model mutations and cover other stacking and boundary
policies.

### Implementation plan

1. Reuse successful stacking inside one synchronous, fixed-parameter rod
   batch. Start fresh for each parameter update. Preserve the behavior of
   custom evaluators and nonstandard components.
2. Reduce the cost of multi-domain interface scattering. Keep each cell's
   local HKL transform, fractional translations, signed weights and area
   normalization in square angstroms. Preserve the phase convention above.
3. Batch compatible finite cells in the native calculation, retaining
   component-level caching and the existing path for unsupported inputs.
   Compare complex amplitudes, including extinctions and unequal areas.
   Rebuild the native extension and compare warm predictions against the
   committed code with all six parameters changing.

### Implementation and paired measurements

The optimizer records successful stacking in the current rod loop for
eligible built-in components. The marker expires even if a prediction
raises. A linked lattice update still performs its own stack refresh.
Custom component evaluators and the existing finite-boundary and
incoherent-domain evaluators keep their separate paths.

On a component cache miss the C++ backend sums eligible finite cells in
one call. Each worker visits the cells in the original order on its own
range of points. The cells can share a Q-squared grid when both the
reference transform and B matrix match exactly. Each cell retains its
own real-space transform, species order, crystallinity and domain weights.
The interface multiplies by its area and then by the reciprocal of the
cell area to match NumPy's complex division. The batch drops exactly zero
weights, retaining even the smallest nonzero populations. In this model
four of the six surface cells per rod have zero weight.

The four-rod trial now calls the native backend 16 times (12 component sums
and four bulk calls), down from 56. Stack and interface rebuilds fell from
five to two each. Amplitude cache lookups fell from 72 to 16 because the
component result replaces the separate cell entries.

Always batching made the fixed-lattice single-rod case 18.5% slower in a
paired run. Four of six interface cells and one of two film cells remained
unchanged. To retain these hits, the fit cache remembers the previous
resolved cell states per live component. When at least half of the states
match in position, the component uses the individual cell cache. This
heuristic selects the evaluation path only. All amplitude lookups still
require exact inputs, including the full HKL grid. A new component starts
with batching, so individual entries may need one trial to warm up.

For a paired comparison, two Python processes loaded the code and release
extension from `a09b495` and the updated build respectively. Each ran two
sets of the same 11 vectors with a fresh fit and cleared native cache.
The first two vectors per set warmed the model. The processes took turns
predicting the same vector and alternated which ran first. The four-rod
case changes all six parameters. The first single-rod case changes the
five parameters other than the lattice length.

| Layers per cycle | Linked c | Rods | Threads | Before median (ms) | After median (ms) | Median paired time saved | Faster trials |
| ---: | :---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | no | 1 | 1 | 57.69 | 43.91 | 14.4% | 13/18 |
| 4 | yes | 1 | 1 | 136.37 | 114.54 | 13.9% | 13/18 |
| 2 | yes | 4 | 1 | 233.46 | 186.02 | 20.7% | 17/18 |
| 2 | yes | 4 | 4 | 140.70 | 96.22 | 31.5% | 18/18 |

All 1,200 predicted values per rod agreed exactly, including warmups.
The paired percentages use each trial's own baseline. The table reports
the run after the regression suite finished. During that suite the same
four cases saved 16.6%, 18.0%, 12.4% and 32.0% respectively.

### Verification

The native tests exercise mixed grids, signed and zero weights, unequal
areas, disabled and warm form-factor caches and forced thread counts.
Fit tests check that a new trial refreshes the stack, custom evaluators
remain live and partial updates retain individual cell hits. A separate
three-rod check against NumPy at three growth settings gave a maximum
absolute difference of 9.31e-13 in amplitude.

The broad CTR run had 2,460 passes after rerunning 69 temporary-directory
setup errors with a writable test directory. Two tests were skipped
(POSIX fork on Windows and unavailable h5netcdf). The local, untracked
rutile interface stress suite reported 27 failures in
`test_skew_thresholds_converge_without_jumps`. All 27 cases reproduced
with the original `a09b495` model code and native binary, including the
same displayed density and complex amplitude differences. Rounding the
remaining Film width adds a whole layer at the failing threshold, even
at zero strain coupling. The [fixed-termination plan](epitaxy_interface_anchor_implementation_plan.md#stage-3-fixed-film-termination-and-file-migration)
records the diagnosis, migration checks and proposed file versions. These
optimizations leave the skew convention and test tolerances unchanged.
