# DWBA fit performance with many terrace states

The original experiment spent about 110 s per trial rebuilding snapshots. At 5ef161a a
full-size trial took 11.5 s. The latest synthetic check below still exceeds the one-second
target when the structure changes. The original experimental data are unavailable here.

## Verification after direct assembly (2026-12-30)

The ten-rod LaNiO3 benchmark used the local XPR, 5,363 synthetic observations, 12 CTR
threads and one BLAS thread. All five residual vectors matched the saved 5ef161a arrays
exactly. These are single instrumented calls in execution order. The component columns
measure selected parts of each call and exclude other work such as packing and reduction.

| Trial | Total (s) | Freeze (s) | Validate (s) | Fields (s) | Native kernel (s) |
|---|---:|---:|---:|---:|---:|
| Prepare | 4.3385 | 0.6799 | 0.0000 | 0.7600 | 2.2480 |
| Identical | 0.0149 | 0 | 0.0012 | 0 | 0 |
| Film occupancy −0.03 | 4.2246 | 0.6230 | 0.0011 | 0.7021 | 2.1851 |
| Also change `k_down` by +0.05 | 4.0973 | 0.3952 | 0.0011 | 0.7150 | 2.2451 |
| Also change cap thickness by +0.1 Å | 3.3966 | 0 | 0.0012 | 0.7151 | 2.2210 |
| Repeat | 0.0158 | 0 | 0.0016 | 0 | 0 |

Run `python -m benchmarks.ctr.dwba_trials doc/design/xrr_maxwell_spike_model.xpr --compare-snapshots --sweep --save trial.npz`.
The isolated setter check compared direct assembly with individual crystals in three
paired runs. The occupancy median fell from 0.9803 to 0.6125 s and the rate median from
0.6965 to 0.4024 s. All checked snapshot arrays and source fingerprints matched. Vlieg
conversion took 0.0025 s at preparation and did not run again.

The isolated specular kernel replay took 7.020 and 7.100 s at one thread, 2.181 and
2.246 s at four, and 1.288 and 1.268 s at twelve. The ratio of mean times was 5.5×
from one to twelve threads. CPU time divided by wall time gave 8.68 and 8.76 cores
at twelve threads. All complex outputs matched across thread counts.

The self-contained `python -m benchmarks.ctr.dwba 12` run used 94 Poisson heights,
two poses and 800 points. Preparation took 1.607 s. The identical trial took 0.009 s
with no snapshot, packing or field builds. Changing cap thickness took 0.515 s.
Growth, film lattice and occupancy trials took 1.271, 1.780 and 1.531 s respectively,
each with two snapshot builds and two packing builds.

The four-thread `python -m benchmarks.ctr.no_domains` run reproduced all 84 saved
residual vectors exactly. The 12-thread `python -m benchmarks.ctr.dwba_roughness`
matrix completed its 20 supported cases. Four combinations of shared fields with water
require state-specific fields and were skipped. With cap-attached water and state-specific
fields, a fraction-only change took 0.009 s for both Poisson and Skellam, with no snapshot
builds, packing builds or field misses. Growth changes took 1.489 and 2.028 s respectively.

## Original measurement context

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

The earlier self-contained Poisson benchmark used 94 populated heights,
two poses, three rods and a Maxwell cap. It distinguished calls from actual builds. A growth step rebuilt four
snapshots, while lattice and substrate occupancy steps each rebuilt 192. In a separate thread sweep on the XPR
with BLAS limited to one thread, median identical-trial times over three calls were 5.13, 2.73 and 2.12 s
at 1, 4 and 12 CTR threads. The C++ point loop already uses the configured workers.

A larger synthetic check used the same XPR, eight 536-point F rods with incidence from 0.34° to 0.54°,
and two specular F/R rods of 537 and 538 points. At 12 threads, preparation took 19.27 s, identical 11.87 s,
cap change 14.10 s and rate change 17.19 s. The largest sampled process RSS was 1.67 GiB. This check used
synthetic coordinates and two fit parameters. It cannot establish the speedup for the original 37-parameter
experiment. Raw scattering took 11.67 s of the identical trial, making it the next profiling target.

## Full-size measurement at 5ef161a (2026-12-29)

Measured with orGUI `1.5.1.dev508+g5ef161af9` on the original experiment: LaNiO3 air, 10 rods, N = 5363,
37 free parameters, bare `SXRDCrystal` (SkellamSurface on `FiniteFilmBoundary`, four incoherent tilt domains,
Maxwell cap as fitted optical layer; no `SurfaceHeightDomains` wrapper), one Gaussian resolution law with
`calculation="convolve"` on the measured points, s→s, per-rod z-mode scan rules (incidence 0.34–0.54°).
All calls ran inside one `ctr_fitting(threads=12, max_cache_bytes=None, dwba_cache_bytes=4 GiB,
dwba_field_cache_capacity=1e7, dwba_work_bytes=4 GiB)`. χ² = 55823.6, identical to d59d404.

| Call | d59d404 (s) | 5ef161a (s) | Cores | RSS |
|---|---:|---:|---:|---|
| `prepareFit` (cold) | 210 | 11.6 | 1.9 | — |
| Identical parameters | 205 | 6.2 | 2.5 | ≈ 1.7 GB |
| Structure step (`film_2c`) | 189 | 11.5 | 2.0 | 1.75 GB |
| Height-distribution step (`k_down`) | — | 11.6 | 2.0 | 1.95 GB |
| Cap thickness step | 164 | 11.4 | 2.0 | 2.03 GB |

Cache use per call (no evictions): `dwba` form factors +10 entries ≈ 86 MB per new trial (346 MB after four
trials with unlimited budget); `dwba_fields` 5,371 retained entries, 5,371 new solves per changed trial;
`dwba_work` 8 → 36 entries, 31.5 MB, only 8–16 hits in total. Suggested fit limits: `dwba_cache_bytes`
≈ 256 MiB (last ~3 trials), `dwba_work_bytes` 64–128 MiB, field capacity 16k–32k.

Speedup 10–17×; the target (a few s, ideally < 1 s per trial) is still missed by ≈ 10×. A least-squares fit with
a finite-difference Jacobian (38 trials per iteration) costs ≈ 7.5 min per iteration.

### Remaining slow points

cProfile of one changed-parameter trial (`film_2c`, 13.6 s under the profiler):

1. **Optical cap freeze on every parameter update (5.1 s, ≈ 38 %).** `set_parameters` → `_validate_layers` →
   `_freeze` → `_CTRoptical_snapshot.freeze_model` runs for every step, including purely structural ones.
   Inside: `_capture` / `_flat` / `_fit_atomic_snapshot` (292 calls, 4.2 s) and pickling in `_terrace_token`
   (583 calls, 1.2 s). Expected: validate the cap only when cap or boundary inputs change, and share one freeze
   per trial with the DWBA evaluation; replace pickled tokens by cheap structural hashes.
2. **Native DWBA kernel (6.1 s, ≈ 45 %; 40 calls of `unitcell_F_DWBA_records`).** It runs on ≈ 2 of 12
   requested threads, and an identical trial (6.2 s) is almost entirely this kernel, so its results are not
   reused. Expected: parallelize across terrace states, domains and rods (not only the point loop, which is short
   per call here), and return stored amplitudes when the trial inputs match.
3. **Geometry re-preparation (1.5 s).** `prepare_from_vlieg` / `_prepare_geometry` still runs although angles and
   scan rules are unchanged. Expected: reuse the prepared geometry keyed on the angle records and scan rule.

Fixing 1 and 3 should bring a step to ≈ 6 s; item 2 then limits. The layered field solve is 0.19 s and hashing,
`isclose`, `unique` and `deepcopy` together < 1 s. Logs and profiles (project scratch, not in this repo):
`scratch/LaNiO3/dwba_0112/diag/bench_5ef.log`, `profile_dwba_conv_film_2c_{cum,tot}.txt`.

### Follow-up on the three slow points

The measured split below uses the LaNiO3 XPR with synthetic observations. The original 37-parameter
experiment and its profile logs are outside this repository. These are single instrumented runs on
the same computer, using the cache limits above, 12 CTR threads and one BLAS thread. Timings vary with
system load. Compare columns within this table, independently of the experimental timings above.

| Trial in execution order | 5ef161a (s) | Updated (s) |
|---|---:|---:|
| Cold preparation | 12.876 | 6.948 |
| Identical parameters | 10.269 | 0.021 |
| Film site 0 occupancy −0.03 | 20.783 | 6.772 |
| Also change `k_down` by +0.05 | 15.158 | 7.236 |
| Also change cap thickness by +0.1 Å | 13.657 | 5.809 |
| Repeat last trial | 10.529 | 0.023 |

All five residual vectors matched 5ef161a exactly at all 5,363 points. The structural trial here
changes occupancy, whereas the experimental trial changed `film_2c`. Changed trials still exceed
the one-second target.

* **Freezing dominates.** On the occupancy trial, 6.397 s went into one `freeze_model` call and
  0.0032 s into checking the layers. A structural change can alter the available film inventory
  at a Maxwell contact, so the feasibility check remains. The four in-plane poses now share 71
  flat inventories when their normal stretches and shifts agree exactly. Their average records
  and scattering phases stay separate. Captures fell from 288 to 75 and freezing took 1.545 s.
  The flat material key is computed once per lookup. The cap-only trial required no freeze.
* **Native scattering.** The point loop already had workers. Complex wave channel setup and
  form-factor preparation were serial across media. Both now distribute work over media. Large
  stacks omit unused propagation-only channels and the planar integral visits nonzero shares in
  their original order. On the occupancy trial the 40 raw evaluations fell from 11.211 to
  3.269 s. Repeated trials reuse domain intensities in `ctr_fitting` before applying resolution
  and measurement reduction.
* **Geometry and fields.** The Vlieg conversion took 0.012 s of 2.180 s in preparation on the
  baseline occupancy trial. Field work took 1.798 s, including 0.231 s solving, 0.807 s slicing
  and 0.675 s reassembling columns. The fit now reuses the conversion for matching angle records,
  orientation, bulk reciprocal basis, reference transform, energy and ambient convention. The
  measured HKL check still runs. A cold solve returns the ordered field block directly and keeps
  independent columns for partial cache hits. Preparation took 1.220 s with no Vlieg reconversion.

Run `python -m benchmarks.ctr.dwba_trials doc/design/xrr_maxwell_spike_model.xpr --sweep --save trial.npz`
with the local XPR and a rebuilt native extension. Set `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS` and
`OMP_NUM_THREADS` to 1 before starting Python. The script constructs eight 536-point off-specular
F rods and specular F/R rods of 537 and 538 points, with the same incidence range as above and
Gaussian convolution on the measured grid. The optional sweep replays both specular rods across
four poses, checking the atomic and reference arrays against a single-thread calculation.

The sweep took 7.203 and 7.176 s on one thread, 2.384 and 2.422 s on four, and
1.298 and 1.299 s on twelve (5.5× speedup). Process CPU time divided by wall time gave
8.80 and 8.58 cores at twelve threads. All complex outputs matched exactly. These are isolated
specular kernel calls with warm factor caches. The whole occupancy trial averaged 4.58 cores,
including optical snapshot construction, field handling and packing.

### Direct assembly of dry terrace profiles

The preceding timings include construction of a separate crystal for every populated height
in every domain. In a dry finite film with native placement-only domains, the fit now selects
the retained, added and signed replacement records directly. It shares a height plan and keeps
one average scattering crystal per pose. For the 71-height occupancy trial this eliminated
284 individual terrace crystals and retained four averages. Matching normal projections still
share one set of flat profiles. Other models retain the materialized path.

The fit caches component planes and signed optical shares with local layer indices, then maps
those indices into the current terrace before merging planes. The key covers the actual motif,
the ordered placements and weights, the bulk reciprocal frame and the external pose. A new
substrate composition invalidates the combined stack while leaving matching film planes usable.
Changed support can add or remove a component without shifting another component's cached shares
into the wrong slots. The cache uses the existing bounded `dwba_work_bytes` budget.

Use `--compare-snapshots` with the command above to run three paired parameter-setter trials
in the same process, alternating the previous construction path and direct assembly. The table
gives medians in seconds for the setter alone. Both paths had the same 64 MiB fit work budget.
The benchmark checks the source fingerprints, profile values, boundaries, film densities,
optical contributions, growth heights and weights for exact equality.

| Parameter update | Individual crystals (s) | Direct (s) |
|---|---:|---:|
| Initial | 2.072 | 1.311 |
| Film occupancy | 1.992 | 1.088 |
| Skellam rate | 1.339 | 0.761 |
| Cap thickness | 0.011 | 0.009 |

These are separate runs from the end-to-end trials above. Neither the electric-field solve nor
the native scattering kernel runs in the setter. Profiling the occupancy edit showed a reduction
from 147 to 80 calls to `_tagged_component_profile`.

### No-domain regression check before single-domain reuse

I compared the working tree with 5ef161a in separate Python processes, alternating which
process ran first on each round. The existing `benchmarks.ctr` cases had two warm-up rounds
and ten measured rounds. All 2,916 outputs per version (including warm-up) matched byte for
byte. For each case, I took the median of the ten paired current/baseline time ratios.

| Path | Cases | Median ratio across cases | Largest ratio |
|---|---:|---:|---:|
| Kinematic evaluation | 20 | 0.990 | 1.021 |
| Kinematic fitting | 13 | 0.999 | 1.040 |
| DWBA evaluation | 18 | 0.982 | 1.038 |
| DWBA fitting | 13 | 0.877 | 0.970 |
| XRR evaluation | 9 | 1.000 | 1.028 |
| XRR fitting | 6 | 1.010 | 1.035 |

Use the **same native toolchain** for both sides. The previous installed extension was built
with MSVC 14.52. Rebuilding with 14.43 initially made the one-thread 512-angle reflection
benchmark about one third slower. Building 5ef161a itself with 14.43 reproduced the slowdown.
The 14.52 rebuild of 5ef161a matched the original executable code section exactly. Both builds
in the table used 14.52 and /O2.

Run `python -m benchmarks.ctr.no_domains --save baseline.npz` on the reference checkout and
`python -m benchmarks.ctr.no_domains --reference baseline.npz` on the candidate, using the
same benchmark file. The 21 cases have no incoherent domain placements or height wrappers.
They cover bare bulk, a flat 18-layer film and finite Poisson and Skellam surfaces, with and
without a fitted Maxwell cap on each film. The four-thread fit uses three 128-point F rods
for DWBA and kinematic scattering, or one 256-point specular R rod for XRR. Trials change
occupancy, then roughness rate and cap thickness where applicable. All 84 residual vectors
matched exactly. The counts below are individual terrace crystals on one occupancy update.
They were the same on both builds.

| Path | Poisson (34 heights) | Skellam (41 heights) | Skellam wall time (ms) |
|---|---:|---:|---:|
| DWBA | 34 | 41 | 178 |
| DWBA with cap | 102 | 123 | 581 |
| XRR | 34 | 41 | 189 |
| XRR with cap | 68 | 82 | 289 |
| Kinematic | 0 | 0 | 14 |
| Kinematic with cap | 34 | 41 | 218 |

The counts identify three existing gaps. Wall times are single instrumented calls on this
machine and serve only to show scale.

1. A finite boundary still has populated heights even with one orientation. The no-domain
   DWBA path calls `_SurfaceStatePlan._optical_snapshot` to build a fresh union grid, including
   on identical trials. With a coupled cap, changing structure also freezes the proposal
   for validation and the live structure for rendering. The dry domain optimization currently
   requires incoherent placements. The plain flat film also freezes twice with a cap, but
   the occupancy update took only 35 ms because it has no terrace loop.
2. Live XRR calls `_refresh_crystal_optics` after the proposal check, freezing the stack
   again. Repeated and cap-only XRR trials already reuse the structure. The capped Skellam
   repeat took 0.37 ms and the cap edit took 19 ms.
3. Kinematic scattering shares one average across the three rods. A coupled cap invokes
   the full optical validation path in `SXRDCrystal.setParameters` before scattering.
   The setter took 208 of 218 ms on the capped Skellam occupancy update. Changing only
   cap thickness produced exactly zero residual change in all three kinematic film cases.
   Keep cap-only parameters fixed or absent in a kinematic refinement. For the dry Maxwell
   thickness case, investigate validating the local material density directly while preserving
   rejection of invalid joint proposals.

A temporary experiment on these dry fixtures allowed direct assembly for one pose and
shared the validated average with DWBA and the evaluator with XRR. It built zero individual
terrace crystals, reproduced all 84 residual vectors and reduced the capped Skellam occupancy
trial to 302 ms for DWBA and 179 ms for XRR. Kinematic fitting still took 169 ms. The
experiment used fixture-specific assumptions. The implementation below adds eligibility
checks and handles the uncapped and kinematic paths separately.

### Single-domain reuse inside `ctr_fitting`

For dry native finite boundaries, DWBA and XRR can now assemble the optical planes directly
from the selected material. With a fitted cap, a successful joint proposal supplies the
optical evaluator and averaged atomic reference. The live crystal must match its structural
key before reuse. Uncapped DWBA forms just the union grid and signed atomic shares, so it
does not need per-film compositions. An identical finite-film DWBA scan can reuse intensity
and prefactor before resolution and reduction. A flat film still uses its live atomic records.
The DWBA batch binds the validated evaluator before stacking updates the derived layer cells.

For a single native dry film with an optional finite boundary and one Maxwell cap, the
kinematic optimizer checks the proposed density in e/Å³ and solves the local layer constraints
once. Neither depends on terrace height. The proposal still checks the height population and
rejects an infeasible dose before changing the lattice or the cap. Public crystal setters,
linked layers, water and more complex stacks retain full optical validation. Setting
`dwba_work_bytes=0` disables the new single-domain shortcuts.

The table gives median milliseconds from three paired runs of the 21 cases above,
alternating the first process each round. Each process used four native threads and
the same call counters. Each round matched all 84 residual vectors byte for byte
against 5ef161a. Exact timings depend on CPU load. The structural trial changes
film occupancy, then the rate trial changes `W` or `k_down`, with the cap unchanged.

| Model with Maxwell cap | Occupancy before | After | Rate before | After | Repeat before | After |
|---|---:|---:|---:|---:|---:|---:|
| Flat DWBA | 70.96 | 40.11 | n/a | n/a | 34.79 | 15.56 |
| Flat XRR | 14.73 | 6.68 | n/a | n/a | 0.13 | 0.19 |
| Flat kinematic | 10.78 | 3.79 | n/a | n/a | 2.16 | 1.91 |
| Poisson DWBA | 793.26 | 362.56 | 608.01 | 229.69 | 311.74 | 7.44 |
| Poisson XRR | 296.20 | 186.07 | 169.65 | 79.84 | 0.48 | 0.29 |
| Poisson kinematic | 201.45 | 22.03 | 101.73 | 19.40 | 11.12 | 22.19 |
| Skellam DWBA | 775.41 | 366.97 | 808.59 | 328.27 | 422.63 | 8.33 |
| Skellam XRR | 365.16 | 242.50 | 262.54 | 159.52 | 0.38 | 0.55 |
| Skellam kinematic | 204.19 | 24.00 | 117.71 | 24.29 | 12.96 | 13.33 |

The Poisson and Skellam cases constructed zero individual terrace crystals in
all three modes, both with and without the cap. A capped occupancy update now
freezes once for DWBA or XRR and zero times for kinematic scattering. An identical
finite-film DWBA scan made no native scattering calls. Changes in cap thickness
still require new optical fields for DWBA and a new optical rendering for XRR.
The fit caches local film density for kinematic cap-only trials and checks the
proposed dose every time.

Short calls varied appreciably between rounds. For example, in the three runs above
the Poisson kinematic repeat appeared slower. To check this, I prepared each capped
film once after changing occupancy and rate, then alternated 20 measured pairs
after two warm-ups. Each pair ran two calls per version. The median candidate/baseline
ratio for Poisson kinematic repeats was 0.95 and for Skellam it was 0.94.
For cap-only XRR updates the ratios were 1.01 and 0.98, respectively. On uncapped
bulk and flat films, the same check with eight calls per version gave ratios from
0.97 to 1.05 for kinematic and XRR occupancy edits and repeats. Treat the speedups
as specific to the work that each update can reuse.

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
