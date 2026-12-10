# Kinematic surface-state evaluation repeats the atom sum for every height placement

Status: translated-placement reuse and fit-scoped component amplitude caching
implemented. Cross-rod reuse of the finite material plan remains open.
Reported 2026-12-09.
Found with orGUI `1.5.1.dev484+g7433e00b8` (branch `codex/periodic-bulk-dwba`, contains 7713e1e).
Related: 7713e1e, "perf(phys): reuse native CTR workers and accelerate optical profiles", added the combination of identical placements and `_sum_motif_placements`.

## Summary

A kinematic fit of a LaNiO3/SrTiO3 model costs 23–32 s per objective call with one thread. The original implementation (legacy fit 0036) took 0.65–1 s on the same rods with the same four incoherent tilt domains and resolution. The model is a C2/c film, a `SkellamSurface` with four terminations, an `EpitaxyInterface` and a `FiniteFilmBoundary`. The new caching should make it faster, not 20–40× slower.

The cause is in `_SurfaceStatePlan._evaluate_kinematic` (`_CTRsurface_states.py`, around line 845). It builds `averaged_crystal(indices, probabilities, combine_placements=True)` and evaluates the averaged crystal directly. Each frozen cell then carries one `coherentDomainMatrix` entry per height state. The native `unitcell_F_uc` (`cpp/CTRcalc_cpp.cpp`, around lines 705–718) expands every atom into one position per entry, so the cost is atoms × placements × points.

The 7713e1e merge only combines byte-identical matrices. Here none are identical: each placement is the same motif shifted by a whole layer along z. The motif-reuse path `_translated_motif_evaluator` computes each motif once and adds the placement phases, but `_evaluate_kinematic` never calls it (0 calls in the profile below).

## Observations

One coherent evaluation of `CTR/settings/master/0104.xtal` with the finite boundary and no tilt domains:

| Component | Cells | Atom × placement terms | Placements per cell | Unique linear parts | Placements with weight > 1e-8 |
|---|---|---|---|---|---|
| `LaNiO3_surface` (SkellamSurface) | 4 terminations t1–t4, 40 atoms each | 1600 | 10 | 1 | 3 |
| | 4 `LaNiO3_C2c_reference_termination_*`, 40 atoms each | 1600 | 10 | 1 | **0** |
| | 4 film layer cells | 180 | 4–5 | 1 | 0–1 |
| `LaNiO3` (Film) | 4 layer cells | 248 | 6–7 | 1 | all |
| `STO_to_LaNiO3` (EpitaxyInterface) | 12 layer cells | 840 | 3–12 | 1–7 | 0–6 |
| **Total** | | **4468** | | | |

Evaluating each cell once per domain frame would need 520 atom terms per point, which is **8.6× fewer**.

Placements of `LNO_surface_t4`: one linear part, translations differing by whole layers.

```
weight 1.910e-29  t = (0, 0, 3.0476)      weight 3.179e-07  t = (0, 0, 9.0476)
weight 2.360e-22  t = (0, 0, 4.0476)      weight 2.161e-16  t = (0, 0, 10.0476)
weight 1.096e-15  t = (0, 0, 5.0476)      weight 1.584e-26  t = (0, 0, 11.0476)
weight 1.386e-09  t = (0, 0, 6.0476)      weight 2.820e-37  t = (0, 0, 12.0476)
weight 2.484e-04  t = (0, 0, 7.0476)
weight 6.590e-01  t = (0, 0, 8.0476)
```

There are 68 height states in the plan, and only 6 have probability above 1e-3 (0.003, 0.031, 0.20, 0.66, 0.10, 0.003).

Timings with one thread, measured while four other fits ran on the 24-core machine, so the absolute values are inflated:

- **Single F2 call:** 4 domains on 3400 points take 2.03 s. The identical call repeated with unchanged parameters takes 1.33 s, so it is not reused.
- **Native atom loop:** 47 ns per atom and point for a plain film cell, against 200–580 ns per atom and point for the cells inside the averaged crystal. The ratio matches their 4–12 placements.
- **One `CTROptAngleCorrection` objective** (0V8: 5869 data points, 32362 resolution-grid points, 10 rods × 4 domains), with only the surface parameter `k_up` changed between calls: 32.0 s in total, of which:

| Function | Calls | Cumulative time |
|---|---|---|
| `unitcell_F_uc` (native) | 1120 | 22.7 s |
| `averaged_crystal` | 40 | 4.6 s |
| `deepcopy` | 514071 | 4.4 s |
| `_surface_state_plan` | 40 | 3.7 s |
| `_translated_motif_evaluator` | 0 | 0 |

Changing only a surface parameter still triggers all 1120 native cell evaluations. The same happens with the full 26-parameter fit setup:
- calling the objective twice with identical parameters gives 20.3 s and 1120 native cell calls;
- perturbing each of the first six parameters on its own gives 20–27 s and 1120 native cell calls every time. Film and interface cells are not reused across objective calls, and the plan and averaged crystal are rebuilt for each of the 40 rod × domain calls.

The surface model itself is not redundant. t1/t3 (La top plane) and t2/t4 (Ni top plane) are the two compositions at the two octahedral-tilt phases of the 2c C2/c cell, and the half-order rods distinguish them.

## Expected behaviour / suggested fixes

1. **Translated placements:** placements that share a linear part should be evaluated once per (cell, linear part, domain frame). Multiply the result by $\sum_k w_k\, e^{2\pi i\,\mathbf{q}\cdot\mathbf{t}_k}$, the same factorisation `_translated_motif_evaluator` and `_sum_motif_placements` already provide.
   - Either route `_evaluate_kinematic` through that evaluator,
   - or make `combine_placements=True` group by linear part and pass the translations as a phase sum.

   Expected gain for this model: about 8.6× in the native part.
2. **Negligible placements:** drop placements whose weight is below the support tolerance (`tail_probability`, 1e-10 here) before evaluation. In this model all four reference-termination cells (1600 of 3380 surface terms) and the `unnamed_layer*` interface cells have no placement above 1e-8.
3. **Plan and cell caching:**
   - Cache the `_SurfaceStatePlan` and averaged crystal per parameter state, not per F2 call. `_inc_eval_cache` is created anew inside each `_reduce_domains`, so nothing survives between the 10 rods or between objective calls.
   - Cache motif amplitudes of components whose parameters did not change (film, interface) across objective calls.
4. **Strained interface cells:** they have up to 7 distinct linear parts (strain coupling), so fix 1 does not cover them fully. They are a smaller share (840 terms).

Suggested regression check: a coherent SkellamSurface with finite boundary and four terminations. Count native atom × placement terms, or time `F2`, against an expanded reference. The number of atom-sum evaluations per cell should not grow with the number of height states.

## Implementation and verification

The coherent kinematic path groups each averaged cell's composed scattering
domains by their Cartesian linear transform. It evaluates one atom sum per
group in each outer domain frame and applies each fractional translation at
the cell's local HKL. Signed and arbitrarily small nonzero weights participate.
The height-support tolerance bounds the omitted distribution tail, so using it
as a per-placement cutoff would change the amplitude.

On the 0104 model, instrumentation at the atom sum counted 4,468 terms per
point before grouping and 920 afterward. The earlier estimate of 520 counted
each cell only once, including cells with several distinct strain transforms.
On the 3,400-point half-order rod the largest absolute change in the coherent
amplitude was 3.9e-12 or less. For the four-domain intensity it was below 7e-11.

| Single-thread measurement on 0104 | Before | After |
|---|---:|---:|
| Four-domain `F2`, 3,400 points | 2.46 s | 0.92 s |
| Profiled 0V8 objective, 10 rods × 4 domains | 25.9 s | 15.5 s |
| Time in native `unitcell_F_uc` during that objective | 18.19 s | 4.52 s |

These are single runs. The objective still builds 40 plans and 40 averaged
crystals. The reproducer's placement table describes the stored geometry.
To count work after grouping, count matrices at `UnitCell._F_uc_domains`.

### Fit-scoped component cache

`ctr_fitting(threads=1)` retains the native kinematic component amplitudes
and individual motif amplitudes by their realized numerical inputs. Within
this context singleton strain groups also retain their untranslated motif.
This lets a new set of terrace weights reuse the same atom sums.

Single-thread runs of the 0104 objective on the same 10 rods gave:

| Evaluation | Time | Native finite-cell sums | Native bulk sums |
|---|---:|---:|---:|
| Uncached, changed `k_up` | 12.10 s | 1,120 | 10 |
| First cached call | 14.21 s | 2,560 | 10 |
| Identical parameters, warm cache | 6.13 s | 0 | 0 |
| Changed `k_up`, warm cache | 6.94 s | 0 | 0 |

The changed-parameter objectives agreed within 3e-11 absolute at an
objective of about 24,820. These times include optimizer setup work within
each objective, materialization, placement and resolution. The cache retains
scattering amplitudes across calls.

### Finite material preparation across rods

Within a kinematic optimizer trial, each eligible placement domain now
prepares its finite material once for all rods. Existing layers are weighted
by the probability of surviving dissolution, and a growth layer at index
`j` has weight `P(height > j)`. Termination and signed reference records
retain their individual height probabilities. Each detached material also
reuses its atomic-basis fingerprint across rods.

The 0104 benchmark below compares commit `425c258` and the cross-rod
implementation on the same ten rods and four domains, using one native
thread. Warm times are medians of three successive small changes to `k_up`.
Other regression tests were running on the machine during the comparison.

| Per objective | Component cache at `425c258` | With cross-rod preparation |
|---|---:|---:|
| Finite material plans and averaged crystals | 40 each | 4 each |
| First cached call | 10.83 s | 8.94 s |
| Warm call, changed `k_up` | 6.44 s | 1.60 s |
| Warm native finite-cell and bulk sums | 0 | 0 |

The largest absolute change in objective value over all four comparisons
was below 3.7e-12 at an objective of about 24,820.

In a separate profiled warm trial, 640 native translation-phase sums took
0.66 s out of 2.45 s. Reusing phase arrays for the same translations and
local HKL would allow a height-rate trial to update only the weights.
Deep copying took 0.47 s across the objective. The placement-only domain
reducer still copies the source crystal and reapplies stacking on each rod.

## Reproduction

Project root: `F:\fuchs-4355-a`; the drive letter can change. Run from `processed\LaNiO3` with `C:\Users\timof\miniforge3\python.exe`:

```
python CTR\fits_manual\kinematic_placement_profile.py
```

It takes about 2–3 min. It prints the placement table, the atom × placement totals, the `LNO_surface_t4` placements, the F2 timings and the cProfile counts of one objective call. Inputs:

- `CTR\settings\master\0104.xtal`: the start model with the finite boundary.
- `CTR\fits\master\lno_model.py`: `prepare`, `apply_tilt_domains`, `attach_acquisition`, `apply_resolution`.
- `CTR\rod_data\0V8\0V8_dataset_0007.dat`.

The fit that exposed it is `CTR\fits\master\fit_0104.py`. The legacy timing reference is `processed\LaNiO3\FIT\FIT-040_skellam-poisson-comparison\0V8\asymmetric.log`: 51 objective calls in 49 s, with the same four domains and a precomputed resolution kernel.
