# CTR fitting contexts and reuse opportunities

Status on 2026-12-29, audited against `ad4ce53` and the six
[benchmark workloads](../../benchmarks/ctr). Implemented in the working tree following the initial audit. The measured
examples below document the original opt-in policy and the subsequent
choice of a bounded default.

## Decision

Use the existing public `ctr_fitting` as the common *fit* scope. Keep the
fixed-state scope inside each objective evaluation. The two lifetimes have
different validity rules. The first is a good place for resource limits,
threading and diagnostics. Only the second can assume an immutable model.
Keep all three standalone evaluation APIs usable without a fit context.

| Lifetime | Existing work | Owner and invalidation |
| --- | --- | --- |
| Process | Native factor vectors for kinematic and layered DWBA | `CTRcalc_cpp.cpp` uses exact grid bytes and a 13-double coefficient row. The 256 MiB budget and counters are global. |
| Fit context | Worker team, kinematic component amplitudes, translated motifs, prepared kinematic handles and optional layered DWBA factors | `_CTRthreads.py` and `_CTRfit_cache.py`. Nested fit caches are independent. Matching requires the realized structural inputs and grid. The amplitude budget is separate from the process cache. |
| Optimizer or model | Resolution kernels, DWBA geometry, fields and prepared scans, XRR structural reference and rendered stack amplitudes | `CTRopt.py`, `CTRdwba.py`, `CTRopticalfit.py`. Each has its own dependency checks. Some objects can outlive a context. |
| One trial | Kinematic rod preparations, DWBA snapshots and atom packing, terrace work, XRR predictions by angle grid and polarization | `CTROptimizer._calculation_inputs` runs after parameter and callback updates. Batches must end before the next update, even after errors. |

Use `ctr_fitting(form_factors=(table,))` to retain both kinds of factors.
The DWBA budget defaults to 32 MiB with native table support and zero
otherwise. Explicit zero disables it even when supported.
`max_cache_bytes` still limits only kinematic amplitude arrays.
`threads`, `force` and the optional `slab_skip_rtol` use the standalone
contexts. Positive tolerances deliberately change propagation.
`dwba_field_cache_capacity` temporarily overrides each crystal's field
entry limit. The fit tracks field lookups and holds weak references to
the states so it can trim surviving caches on exit without retaining
temporary domain crystals. Process-cache budgets and frozen optics are unchanged.
It still yields None. Inspect `ctr_fitting_info()` before leaving the
scope and `CTROptimizer.cache_info()` for optimizer-owned resources.

## Sizing the default

The original timing comparisons below gave little reason to pin extra
data for small models. A separate serial capacity sweep tested how much
memory is required for a repeated evaluation, independent of speedup.
Use the two-rod setup in the [performance chapter](../source/surface_xray_scattering/performance.rst)
with N/2 evenly spaced points on each rod. Keep the two-site substrate.
Use 12, 62 or 126 Ni layers for 14, 64 or 128 sites. For mixed films add
Co, Mn, Fe, V, Cu and Zn to the Ni cell in that order at fractional
`(i/7, (3*i % 7)/7, i/7)` for i = 1 to 6 with the same displacement and
occupancy as Ni. Use 2, 9 or 18 repeats for 16, 65 or 128 sites.

Read resident bytes immediately after preparation and compare the counters
after a second evaluation of the same parameter vector. For 8,192 points
and 128 sites, the Ni and mixed films used 4,378,932 and 9,494,452 DWBA
bytes respectively. Both used 393,216 kinematic bytes. Two full mixed
sets fit inside 32 MiB, the next power of two above 18.11 MiB. This limit
is per context and allocates only on demand. A larger table can still be
counterproductive for changing optical references.

Repeating at 75% of each measured capacity triggered misses and evictions
on both paths. Twice the observed residency rounded up to a power of two
(minimum 1 MiB) avoided repeat misses in all eight cases. Predictions
matched exactly. A separate Ti occupancy sweep at 4,096 points and 64
sites grew from 2,190,644 to 15,334,508 DWBA bytes over six new proposals.
Lateral moves kept the original tables. Budget for reusable inputs, not
the entire optimizer history.

The count-only helper assumes one occupied medium and coefficient row
per explicit site. On 64-bit builds the nominal key takes 24 bytes per
grid, 32 per point for Qxy and index maps, 16 per medium and 104 per
coefficient row, plus complex incident and exit kz arrays. Each occupied
pair adds four shared pointers and typically two distinct complex factor
vectors. Native capacity rounding and vector aliasing affect the actual
charge. The live measurement is more informative than the atom proxy
for repeated cells and terrace ensembles.

## Evidence from the serial benchmark run

The [current run](../../benchmarks/ctr/results.json) has 15 rounds after
two warm-ups per setting. The runner executes cases in sequence. A row
with several native workers still runs alone. Compare medians within
each workload. Before the native changes the warm 1,024-point layered
scan made 52 process lookups per call, including 26 duplicate requests.
The equivalent scan now makes 26. Absolute times between different runs
can change considerably with CPU load.

| Comparison | Observation | Implication |
| --- | --- | --- |
| 1,024-point layered DWBA, one thread, fields warm | 18.57 ms with zero process budget, 16.14 ms with the default. The latter made 390 hits and zero misses over 15 calls. | The ordinary cache already saves most of the repeated exponential work. |
| Same scan, prepared-scan reuse disabled | 256 field entries gave 11,550 misses and a 24.83 ms median. At 1,025 entries there were zero misses and a 19.58 ms median. | One incident field and 1,024 exit fields cover the scan. |
| Two 1,024-point rods cycling through nine occupancies | 16,384 entries gave 30,735 misses and an 85.56 ms median. At 18,441 entries the median was 66.35 ms with zero misses. | The 36 preparations exceed the 32-scan limit. Both rods share their field grids. |
| Single 1,024-point scan, retained preparation | 14.95 ms with the process cache, 14.41 ms with the 32 MiB fit cache. | Avoiding process lookups still requires checking live inputs. Compare against an explicit zero budget. |
| Two-rod DWBA fit, lateral Ti x | 10.09 ms with automatic reuse, 10.23 ms with a fit table. The table removed all 1,560 measured process lookups. | Stable optics enable reuse. The small timing difference is inconclusive. |
| Same fit, varying Ti occupancy | 13.87 ms with automatic reuse, 14.83 ms with a fit table. The table retained 36 entries and both rows had 644 process misses. | The second polarization can hit the table even when the next trial needs new optics. |
| Kinematic growth fit, three rods | Prepared tables removed 90 process lookups. The fit cache alone took 12.77 ms vs 12.57 ms with tables. | Test end-to-end trials before paying the memory cost. |
| XRR optical-only fit, 256 points | 1.27 ms per trial vs 3.93 ms with repeated preparation. | Keep structural reuse automatic. Repeating preparation includes validation and angle work as well as freezing. |

The historical `benchmark_ctr_full_fit.py` fixture uses zero elapsed
time, so the Skellam rate by itself has no effect. The new suite fixes
time at 1 s and rejects constant fitting outputs. Keep historical reference
files separate from this workload.

## DWBA form factors

The existing native cache already saves the five exponential evaluations
per species and point on a hit. It still costs work to construct and look
up each grid. See `cpp/CTRdwba_records.hpp` (channel geometry, scattering
pairs and factor groups), `cpp/CTRcalc_cpp.cpp` (`FormFactorCache`,
`KinematicFactors`, `KinematicGrid::prepare`) and
`CTRdwba.py` (`DWBAState._evaluate_raw`) under
`orgui/datautils/xrayutils`.

Kinematic tables derive a real squared momentum transfer from reference
HKL in r.l.u. and the cell transforms. The real factor vector is combined
with the anomalous imaginary term by the kernel. Layered DWBA uses
`Qz = -(sigma_i * kz_i + sigma_f * kz_f)` per medium, point and wave
channel. Its argument is **Qx² + Qy² + Qz²** in Å⁻² with complex Qz in
Å⁻¹. Taking a magnitude squared or using the external kinematic grid
would change evanescent and absorbing cases. The native cache distinguishes
the complex grid with a leading NaN tag followed by interleaved real and
imaginary doubles. The factor values are complex too.

### Implemented safeguards

* Build each channel grid once for all species in an occupied medium.
  Compare opposite channels (++/-- and +/-/-+) byte for byte, including
  signed zeros, before sharing immutable vectors. Preserve each phase,
  propagation coefficient, planar contribution and polarization weight.
* The bounded native table uses actual in-plane vectors, incident and exit
  kz arrays, point maps and an ordered list of occupied media and scattering
  rows. Rebuild that list from live atoms even under frozen optics. Retain
  all four channels together. Continuous water remains independent.
* Charge the binary key, vector slots and each unique payload within a
  table. Two tables can pin the same vector, so their total is conservative
  for payloads. Counters exclude allocator overhead. Oversized results
  bypass the table. The process cache can evict a pinned vector independently.
* The fit context prepares tables on demand. A second public handle tied
  to a frozen scan would add another lifetime and could not guarantee
  an unchanged packing. The measured results give little reason to add one.

## Other implemented changes

| Area | Reuse and remaining limits |
| --- | --- |
| Generated DWBA angles | Cache up to 64 central or displaced angle grids and 16 MiB of arrays per optimizer. Match the actual grid, geometry, mirror branch, energy, ambient index and transforms. Clear for callbacks and preparation. Keep measured-angle validation live. |
| Kinematic preparation | Filter equal-length candidates by a precomputed grid hash after a coordinate miss. Verify exact grid bytes and stop once all scattering rows have matches. |
| XRR | Share immutable angle grids and precompute conditional state groups. Skip repeated identification for a single common stack. Compute the angular phase factor once for a group, preserving individual height shifts and populations. Rebuild snapshots when structural parameters change. |
| Resolution | Share sparse built-in measured-grid matrices on matching centers, order, widths, cutoff and budget. Keep custom models and streaming plans separate. |
| Diagnostics | Fit statistics count table hits, misses, oversize results, evictions and retained bytes. The optimizer reports generated grids, sparse weights and XRR amplitudes. Use DWBA state diagnostics for fields and process statistics for individual factor rows. |

## Acceptance checks

Use the same trial vectors with caches disabled, warm and undersized.
Compare complex amplitudes before intensity reduction, flux reflectivity
and final residuals. Include A–B–A updates, coefficient changes, medium
crossings, a changed optical reference, repeated angles, all polarization
pairs, periodic substrates and zero-to-positive domain weights. Check
nested contexts, cleanup on exceptions, and serial versus threaded calls.
Exercise `test_CTRfitting_cache.py`, `test_CTRkinematic_threads.py`,
`test_CTRdwba_reuse.py`, `test_CTRdwba_motifs.py`,
`test_CTRincoherent_dwba_performance.py` and the optical fit and live
profile tests. Measure peak memory and cold setup as well as steady
state before changing defaults.
