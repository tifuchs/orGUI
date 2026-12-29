# DWBA fit evaluation with many terrace states: Python snapshot rebuilding dominates (≈ 110 s per trial)

Status: snapshot reuse implemented and benchmarked 2026-12-29. The full-size timing target remains open.
Measured with orGUI `1.5.1.dev506+gd59d4047a` (HEAD d59d404, "perf(phys): unify CTR fitting caches and reuse DWBA
and XRR calculations"). Use case: LaNiO3/SrTiO3(001) air, stage-3 DWBA fit of all rods, intended as the final
refinement after kinematic and XRR stages.

## Implementation and measurements (2026-12-29)

The optimizer already opened one batch. Each rod nevertheless created separate domain crystals for preparation
and evaluation. The batch now owns one child per populated selection. For native dry finite films with fitted
optics, the Maxwell feasibility check and DWBA share the captured material after checking the live structural
contents. The per-state array cache retains up to 32 MiB for the latest structure. The scan key includes the
structural and optical inputs, actual Vlieg angles in radians, polarization and slab tolerance. A cap change
alone leaves the record geometry hash unchanged, so that hash cannot establish scan validity.

Single instrumented runs on Windows at 12 threads, using the supplied XPR and three synthetic rods (800 points).
The baseline was e29196f. The times below include counters and depend on system load. Steps are relative to the
initial vector and were run in table order. The rate step also resets the cap. The maximum absolute difference
from the saved baseline residuals was zero for all four calls to `weighted_residues`.

| Trial | Before (s) | After (s) | Speedup |
|---|---:|---:|---:|
| Initial preparation | 52.58 | 7.23 | 7.3× |
| Identical parameters | 57.13 | 1.61 | 35.5× |
| Cap thickness +0.1 Å | 56.71 | 2.13 | 26.7× |
| `k_down` +0.05 (71 to 72 terraces) | 72.43 | 4.73 | 15.3× |
| Restore initial parameters | 59.26 | 4.91 | 12.1× |

On the identical trial, `_atomic_model_snapshot` went from 2,904 calls to 16 lookups with zero builds.
There were no freezes, Vlieg preparations, packing builds or field solves. All four poses shared one optical
reference in this example. The old 4,812 hits and 1,604 misses below are cumulative. Only the two flags in
`ctr_fitting_info(since=...)` are relative. Subtraction gives 2,406 hits and 802 misses in the old warm call.
The new fit retained 501 distinct fields. Keeping obsolete cap grids led to unnecessary memory growth, so
new domain scans retire old preparations and retain fields only for matching optical references.

Run `python -m benchmarks.ctr.dwba 12` for the self-contained Poisson benchmark (94 populated heights,
two poses, three rods, Maxwell cap). It distinguishes calls from actual builds. A growth step rebuilt four
snapshots, while lattice and substrate occupancy steps each rebuilt 192. In a separate thread sweep on the XPR
with BLAS limited to one thread, median identical-trial times over three calls were 5.13, 2.73 and 2.12 s
at 1, 4 and 12 CTR threads. The C++ point loop already uses the configured workers.

A larger synthetic check used the same XPR, eight 536-point F rods with incidence from 0.34° to 0.54°,
and two specular F/R rods of 537 and 538 points. At 12 threads, preparation took 19.27 s, identical 11.87 s,
cap change 14.10 s and rate change 17.19 s. The largest sampled process RSS was 1.67 GiB. This check used
synthetic coordinates and two fit parameters. It cannot establish the speedup for the original 37-parameter
experiment. Raw scattering took 11.67 s of the identical trial, making it the next profiling target.

## Incoherent height domains and water

### Fit-scoped reuse

The following investigation led to a shared ``ctr_fitting`` cache. The fit owns a bounded LRU
of material and intermediate results. One batch at a time borrows a detached finite-film domain.
On successful exit the batch discards the runtime DWBA state and returns the crystal and its
bound records. The next batch installs fresh geometry and field-cache bindings. Optical height
ensembles use the same detached source groups for inventory and scattering, rebind cached
material arrays to live records, and reuse water anchors before applying conditional probabilities.
Fully off-specular scans skip the planar integral using the kernel's own specular mask.

The optimizer caches separate coherent and incoherent intensities per pose before reduction.
Their key includes material, placements, water and optical layers, orientation, slab settings,
height policy, the actual Vlieg angles in radians, polarization and attenuation. Changing the
fraction preserves the original mixing order. Resolution, data reduction and scale fitting
still run. Custom wrappers and absent endpoints take the ordinary evaluation path.

The 20-case benchmark recorded all 82 residual vectors before and after the changes. Every
element was identical. These single Windows runs used the same 48 points, 12 CTR threads and
one BLAS thread. Values below are seconds per call. The first call can include joint layer
validation. Growth and cap trials follow the fraction step and change one parameter each.

| State-specific cap and water | Poisson before | Poisson after | Skellam before | Skellam after |
|---|---:|---:|---:|---:|
| Preparation | 1.771 | 3.020 | 2.579 | 4.164 |
| First unchanged trial | 2.237 | 0.437 | 3.264 | 0.644 |
| Repeat | 2.303 | 0.012 | 3.231 | 0.013 |
| Fraction only | 1.976 | 0.012 | 2.713 | 0.013 |
| Growth only | 2.578 | 3.405 | 3.183 | 4.955 |
| Cap only | 2.316 | 3.190 | 3.208 | 4.371 |

Both mixtures needed zero snapshot builds, packing builds or field solves for the repeat and
fraction steps. Growth still needed 92 and 136 snapshots, and moving the cap needed 46 and 68.
The timing runs show slower cold and changed-structure cases. System load varied, including
time in the raw kernel. Use ``--work-mib 0`` and ``--work-mib 64`` to compare cache settings
on the same revision. Disabling the cache retains the within-batch improvements.

A paired check on the final code used ``--surface poisson --mode attached --reference state_specific``.
With ``--work-mib 0`` followed by ``--work-mib 64``, preparation rose from 2.225 to 2.902 s,
the first unchanged trial fell from 3.051 to 0.348 s, the repeat from 3.223 to 0.013 s, and
the fraction step from 2.744 to 0.015 s. Growth went from 3.711 to 3.319 s and the cap step
from 4.013 to 3.108 s. Raw scattering in the growth step took 0.423 and 0.419 s respectively.
The cache held 4.46 MiB after the last step with no evictions.

On the 71-terrace XPR diagnostic described below, the cap-attached variant used 48.1 MiB
of work-cache charges. A 32 MiB trial evicted the intensities during optical validation and
took 53.28 s for the first unchanged call. With the 64 MiB default there were no evictions.
Preparation took 27.13 s (previously 19.97 s). The first unchanged call took 7.18 s
(previously 39.07 s), the repeat 0.018 s and the fraction step 0.024 s. All three had
zero snapshot builds and field misses. The fraction residuals matched the cache-disabled
evaluation exactly. A separate dry cap run with a 128 MiB limit used 10.9 MiB, took
4.59 s for the first unchanged call (previously 12.49 s) and 0.024 s for the fraction step.
These are synthetic 48-point checks on the supplied structure. The original 37-parameter
experiment is still unmeasured.

### Original investigation

The dry Maxwell fast path does not cover all roughness models. To isolate per-trial work, run
`python -m benchmarks.ctr.dwba_roughness` from the repository root. This uses a ten-layer film,
two component poses, 12 CTR threads and three synthetic F rods of 16 points each (00L, 10L and 11L).
The small scans emphasize fixed costs. They do not predict the runtime of the 5,363-point dataset.
The benchmark counts actual snapshot and packing builds, field misses and inclusive time in
`_evaluate_raw`. Each parameter step changes one input relative to the preceding call.

`crystal` retains component domains without adding an incoherent height mixture. The other cases
wrap the crystal in `SurfaceHeightDomains` with an incoherent fraction of 0.37. Shared and
state-specific optical references have different physical meanings. Water requires state-specific
fields for the height mixture. The water tests use a tanh reference, either on the surface without a
cap or attached to the top of a Maxwell cap with an independent contact interface.

The table gives the second unchanged call after preparation. Warm and repeat residuals matched
exactly in all 20 cases. Poisson started with 22 populated heights and Skellam with 33. These
single instrumented runs vary with system load. The attached cases were timed in a separate run.

| Model | Optics | Poisson (s) | Builds | Skellam (s) | Builds |
|---|---|---:|---:|---:|---:|
| Crystal | Dry | 0.333 | 48 | 0.470 | 70 |
| Crystal | Maxwell cap | 0.074 | 0 | 0.088 | 0 |
| Crystal | Surface water | 0.739 | 50 | 0.977 | 72 |
| Crystal | Cap + water | 2.276 | 324 | 3.233 | 478 |
| Shared | Dry | 0.552 | 46 | 0.748 | 68 |
| Shared | Maxwell cap | 2.889 | 92 | 5.263 | 136 |
| State-specific | Dry | 0.626 | 46 | 0.872 | 68 |
| State-specific | Maxwell cap | 1.247 | 92 | 1.956 | 136 |
| State-specific | Surface water | 1.528 | 92 | 2.196 | 136 |
| State-specific | Cap + water | 2.332 | 276 | 3.183 | 408 |

With state-specific fields and cap-attached water, increasing only the fraction from 0.37 to
0.47 still cost 1.84 s and 184 builds for Poisson, 2.71 s and 272 builds for Skellam. The field
misses matched the unchanged calls (759 and 1,122). Growth-only and cap-only steps each rebuilt
276 and 408 snapshots respectively for the two distributions.

### Shared contact grid issue

The water contact setting is separate from the choice of optical reference across heights.
Run `python -m benchmarks.ctr.dwba_roughness --surface skellam --reference state_specific --mode attached --shared-contact`
to reproduce a failure during preparation on this machine. The synthetic Skellam model generated
adjacent edges at 4.499999999999999 and 4.5 Å in the common continuous water profile. No float64
center lies strictly between them. The rounded center equals the upper edge and
`CTRoptics._validated_boundaries` raises `ValueError`. This remains open. Check how the grid
combines coincident physical edges before changing any solver tolerances. The independent
contact used in the table is a different physical model.

### Diagnostic checks

- With two poses, the Poisson mixture with cap-attached water rebuilt 276 snapshots for one rod
  and 276 for three. With one pose and three rods it rebuilt 138. The batch shares work across
  rods, but disposes of the private terrace crystals at exit. In `SurfaceHeightDWBA.batch`, freezing
  the fitted optical profile already enumerates the source groups. The subsequent `_source_groups`
  call constructs a second set of crystals for scattering.
- Water placement in `_CTRoptical_attachment._anchor_rows` freezes a detached dry crystal to
  recover each optical edge. The placement cache belongs to the individual profile. A separate
  probe of the unwrapped Poisson crystal with cap-attached water found 324 snapshot builds
  despite zero field misses on a repeat.
- Shared dry Maxwell fields have another cost. In a Poisson probe, `_planar_contrast` called
  the paired kernel 132 times. The 88 off-specular calls returned exactly zero. A shortcut should
  use the kernel's specular criterion and be tested on mixed scans and near-specular points.

For a larger check, start from the LaNiO3 XPR and finite boundary in
`dwba_terrace_snapshot_repro.py`. Keep the four tilt domains, 71 heights and fitted Maxwell cap.
Wrap the crystal with `SurfaceHeightDomains` on `LaNiO3_surface` using `state_specific` and 0.37,
fit the fraction alongside the rate and thickness, and use the same 48 synthetic points as above.
The wet variant adds `profile.attach_water(_water("tanh"), anchor=("cap", "top"))` using the
benchmark fixture and the default shared contact. These are single measurements of the first unchanged call after
`prepareFit`, which can include validation work.

| XPR variant | Prepare (s) | First call (s) | Snapshot builds | Field misses | Raw evaluation (s) |
|---|---:|---:|---:|---:|---:|
| Dry cap | 9.75 | 12.49 | 864 | 2,376 | 1.55 |
| Cap-attached water | 19.97 | 39.07 | 1,728 | 2,376 | 3.37 |

Both calls made 852 raw evaluations. The wet trial spent 16.94 s inside `_water_components`
and ran 12 anchor probes. Timings are inclusive. First target reuse of frozen terrace material
and anchor placements within a trial, preserving state probabilities and contact geometry.
For fraction-only changes, the coherent and incoherent intensities already exist separately.
Reusing those two outputs requires unchanged structural, optical and scan inputs and a fresh
reduction and scaling step after mixing.

## Original report

### Setup

**Model.** `SXRDCrystal` made of:
- an STO bulk;
- an `EpitaxyInterface`;
- a 38-layer `Film`;
- a `SkellamSurface` on a `FiniteFilmBoundary` with four multi-plane termination cells that carry native plane
  metadata. The Skellam rates give **71 terrace states**.

The crystal carries **4 incoherent tilt domains** (`set_component_inc_domains`, equal weights) on interface, film and
surface. A Maxwell optical cap is attached through `dwba.profile.add_layer(..., interface="maxwell")`. The fit has
37 free parameters: 32 structural (lattice, plane displacements, occupancies, Debye–Waller links, interface, Skellam)
and 5 for the cap.

**Data.**
- 10 rods with 5,363 points in total:
  - 8 non-specular F rods, `CTRScanGeometry("in", α_rod, mirrorx=True)` with α 0.34–0.54°;
  - one 00L F rod, `"eq"`;
  - one 00L R rod, `"eq"`.
- Polarization reduction s → s with a pointwise factor P.
- `scale_policy={"R": "scaled"}`, F scaled per rod.
- No resolution unless stated.

**Context.** Every trial is evaluated inside
`ctr_fitting(threads=12, max_cache_bytes=None, dwba_cache_bytes=4 GiB, dwba_field_cache_capacity=10_000_000)`.
- That is unlimited for this model. The 32 MiB default was capacity-limited, and with 512 MiB the timing was the same.
- Hardware: Windows, 24 logical cores, otherwise lightly loaded (< 15 % CPU).

## Timing (one objective evaluation, `opt.weighted_residues(x)`)

| Call | Wall time | Cores used (CPU time / wall) | RSS |
|---|---|---|---|
| `opt.prepareFit()` (cold) | 104–112 s | 1.1 | — |
| warm, identical `x` | 107–108 s | 1.1 | 383–584 MB |
| warm, one structural parameter changed (film 2c) | 114 s (148–194 s with 32 MiB budget) | 1.1 | 482 MB |
| warm, other parameters changed (32 MiB budget) | 148–328 s | 1.0–1.1 | 584 MB |
| *same model, kinematic, all caches* | *0.15 s identical, 0.21–0.91 s changed* | *1–5* | *245–336 MB* |

**Target** for a practical fit: a few seconds, ideally < 1 s per evaluation. The DWBA path is 100–1000× slower than that, and
the identical repeat costs as much as a cold evaluation.

## Cache use measured with unlimited budgets (identical repeat after `prepareFit`)

| Cache | Result |
|---|---|
| `dwba` (fit-local complex form factors) | 10 entries, 86.2 MB resident, 70 hits / 10 misses per trial, no evictions, `cache_miss=False`. The 32 MiB default is too small (capacity-limited with 77 evictions); 128 MiB would suffice. |
| `dwba_fields` | **0 entries retained** after each trial; 32,226 hits and **10,742 misses per identical trial** at capacity 1e7. The lookups happen inside private terrace caches that are released at batch exit (performance.rst: "Private terrace caches are released at batch exit"), so the 71 × 4 state fields are rebuilt every trial. |
| optimizer `cache_info()` | 10 DWBA angle grids, 0.26 MB |
| kinematic (`max_cache_bytes=None`) | not used in the DWBA path |

## Profile of one warm, identical evaluation

`cProfile` total 187.5 s (108 s without the profiler).

| Function (file at d59d404) | Calls | Cumulative / own time |
|---|---|---|
| `CTRopt.CTROptimizer._dwba_prediction` (l. 1349) → `CTRdwba.evaluate_from_vlieg` (l. 3260) | 10 (one per rod) | 182.7 s cum |
| `CTRdwba._atomic_model_snapshot` (l. 1541) | 9,132 (3,292 primitive) | **145.5 s cum** |
| `_CTRsurface_states._optical_snapshot` (l. 1033) | 80 | 94.6 s cum |
| `CTRdwba._cell_profile` (l. 1389) | 245,892 | 66.3 s cum |
| `CTRdwba._tagged_component_profile` (l. 1430) | 20,584 | 52.3 s cum |
| `CTRuc.split_in_layers` (l. 1431) | 87,832 | 41.8 s cum |
| `CTRuc.optical_profile_asbulk` (l. 1566) | 45,260 | 37.9 s cum |
| `CTRoptics._optical_profile` (l. 258) | 254,944 | 64.3 s cum |
| `CTRdwba.prepare_from_vlieg` (l. 2514) / `_prepare_geometry` (l. 2244) | 10 / 50 | **116.8 s cum**, inputs unchanged |
| `CTRopticalfit.freeze` (l. 1017) → `_CTRoptical_snapshot.freeze_model` (l. 456) | 41 | 66.1 s cum |
| `_CTRoptical_snapshot._capture` (l. 180) | 3,212 | 54.3 s cum |
| `CTRdwba._validate_prepared` (l. 2821) | 40 | 48.7 s cum |
| `CTRdwba._evaluate_prepared_domains` (l. 3143) | 10 | 65.8 s cum |
| `CTRdwba._hash_record_geometry` (l. 345) / `_hash_arrays` (l. 97) | 12,504 / 471,416 | 15.0 / 9.1 s cum |
| `CTRdwba._validate_planar_transform` (l. 2652) | 265,544 | 15.0 s cum |
| `CTRuc.UnitCell.__init__` / `HKLVlieg.setLattice` | 259,600 each | 25.1 / 10.6 s cum |
| numpy `isclose` / `unique` / `reduce`, `copy.deepcopy` | 1.1 M / 1.65 M / 11.3 M / 6.7 M | ≈ 40 s own time in total |
| **native kernel** `_CTRcalc_cpp.unitcell_F_DWBA_records` | 40 | **6.3 s** |

The native scattering work is about 3 % of the trial. The rest is Python that rebuilds per-state optical snapshots,
cell profiles and prepared geometry. It runs again for each of the 10 rods, even when no parameter changed, and runs
serially.

## Expected behaviour and fix options

Gain estimates are shares of the 187.5 s profiled trial; they overlap.

1. **Build the atomic and optical snapshot once per trial, not once per rod.**
   - `_atomic_model_snapshot` is entered 9,132 times for 10 rods. The batch should hand the same per-state snapshot
     to every rod.
   - Expected: most of the 145 s, i.e. roughly a factor of 5–10.
2. **Reuse prepared geometry and validation when inputs are unchanged.**
   - `prepare_from_vlieg` / `_prepare_geometry` (117 s) and `_validate_prepared` (49 s) run every trial with fixed
     scan rules, angles and lattice.
   - Key the prepared scan on the geometry hash, which is already computed by `_hash_record_geometry`.
   - Expected: up to ≈ 100 s on identical trials; a lattice-parameter step would still rebuild.
3. **Invalidate per terrace state and domain only what a parameter changes.**
   - Most fit parameters touch only the termination cells or the cap. The 38-layer film profile and the bulk
     (`optical_profile_asbulk`, 45,260 calls, 38 s) and the cell profiles of unchanged states can be kept across
     trials.
   - Expected: most of `_cell_profile` (66 s) for typical steps.
4. **Keep terrace field caches across batches** while the optical reference of a state is unchanged.
   - 10,742 field misses per identical trial with 0 retained entries.
   - Expected: the solve share inside `_evaluate_prepared_domains` (≈ 66 s cum), if the reference really is
     unchanged.
5. **Freeze the optical profile once per trial.**
   - `freeze` / `freeze_model` is called 41 times (66 s), apparently per rod and per domain.
6. **Parallelize per state × domain × rod.** The trial uses 1.1 cores out of 12 requested.
   - Once the Python overhead is gone, the native work (6 s here) can scale over threads.
   - Python-level work could also be distributed over states.
7. **Avoid the generic numpy helpers** (`isclose`, `unique`, `deepcopy`, `UnitCell.__init__`) in hot paths,
   e.g. by caching the `UnitCell`/`setLattice` objects built for each layer split.

Items 1 and 2 alone should bring the identical trial from ≈ 110 s to ≈ 10 s. Together with items 3–6 a changed-parameter
trial of a few seconds looks reachable. That would be comparable to the kinematic path (0.2–0.9 s) times a small DWBA
factor.

## Tests and benchmarks to add

- `benchmarks/ctr/dwba.py`: a fitting-trial case with a Skellam/Poisson surface of ≥ 50 terrace states, ≥ 2
  incoherent domains, ≥ 3 rods and an optical cap. Report identical and changed-parameter trials, and count
  `_atomic_model_snapshot` and `prepare_from_vlieg` calls per trial. The current terrace benchmark
  (`_terraces`, `PoissonProfile(0.35)`) uses a single rod and a few states.
- Regression tests:
  - one snapshot per state per trial, independent of the rod count;
  - no `prepare_from_vlieg` on an identical trial;
  - `dwba_fields` retains entries across trials with an unchanged optical reference;
  - the number of cores used under `ctr_fitting(threads=n)` is > 1 for multi-rod trials.

## Reproducer

Run `python -m benchmarks.ctr.dwba_roughness` for the self-contained comparison.
The original XPR check also requires two local files in `doc/design/`,
`dwba_terrace_snapshot_repro.py` and `xrr_maxwell_spike_model.xpr`. The latter
contains the fitted model with 71 terrace states, 4 tilt domains and a Maxwell cap.
- It builds 3 synthetic rods (800 points), enables all caches, and prints the times of `prepareFit`, the warm identical
  trial and the changed-parameter trial, the cache report, and a cumulative profile.
- Run from the repository root: `python doc/design/dwba_terrace_snapshot_repro.py 12`.
- Measured at d59d404 with 4 threads while a second benchmark was running: `prepareFit` 70.9 s, warm identical 76.5 s for 800 points.
  - `dwba`: 3 entries, 8.3 MB, no miss on repeat.
  - `dwba_fields`: 4,812 hits, 1,604 misses, 301 entries.
