# Crystal-owned optical profiles

These timings compare commit `7f2bc11` with the crystal-owned optical
profile implementation on `codex/optical-profile-xrr-fit`. The inputs
were the archived LaNiO3 crystal at
`F:/fuchs-4355-a/processed/LaNiO3/CTR/settings/master/0100.xtal` and
`examples/CTR/RuO2_TiO2_water_erf.xtal`. Both used synthetic angle or L
grids on the specified structure. No measured intensities were fitted.

## Single-core wall time

Each value is the median of seven warm batches, in milliseconds per call,
on a Ryzen AI 9 HX 370 under Windows, with one CTR thread, one BLAS thread
and the worker pinned to logical CPU 2. File loading, setup and initial
preparation are excluded.

| Operation | Points | LaNiO3 before (ms) | LaNiO3 after (ms) | Wet RuO2 before (ms) | Wet RuO2 after (ms) |
|---|---:|---:|---:|---:|---:|
| Crystal XRR, native default, changing angle grid | 128 | 2,279.68 | 4.98 | 25.05 | 1,448.04 |
| Frozen slab XRR, changing angle grid | 128 | 2.42 | 2.28 | 18.02 | 19.60 |
| XRR fit, changing film density | 64 | 7.50 | 7.85 | 10.16 | 10.00 |
| XRR fit, changing film density | 512 | 17.12 | 15.88 | 77.09 | 74.10 |
| Original crystal, off-specular DWBA | 128 | 2,761.73 | 2,927.59 | 234.26 | 247.48 |
| Full specular DWBA, changing film density | 128 | 11,941.50 | 2,989.87 | 211.60 | 387.37 |

The fit timings include setting a new parameter, rendering the changed
profile and evaluating the optimizer's prediction. The film density gain
alternates between 0.02 and 0.03. For the legacy full specular calculation
the benchmark prepares its source groups once and calls the original DWBA
adapter on each edited profile. The new calculation uses ordinary
`crystal.dwba.evaluate_from_glancing`. The off-specular control repeatedly
evaluates a fixed (1,0,L) scan on the unedited crystal.

## Default water solver after the slab-size change

The table above predates the change to slab water by default. On the same wet
RuO2 crystal, a follow-up timed seven warm ordinary XRR calls on changing
128-point angle grids from 0.065 to 0.55 degrees, pinned to the same core.
The default 0.25 Å slabs took a median 19.15 ms and the explicitly selected
native erf solver took 1,352.73 ms. The maximum relative intensity difference
was 0.00909%. Both used the same water and crystal parameters.

## Why the wet timings differ

On the LaNiO3 crystal, successive ordinary XRR scans reuse the optical
reference across angle grids. On the wet crystal, ordinary unedited XRR
now honors the native numerical erf-water reference selected for DWBA.
The previous standalone crystal XRR evaluated sampled layers. The direct
wet row therefore includes a change of optical convention.

For fast scans on a common slab description, explicitly set
`crystal.dwba.profile.water_slice_width = 0.25` (Å) and use
`crystal.dwba.profile.freeze().reflectivity` on the retained evaluator.
Registering a modifier also selects slab optics in both solvers.
The wet film with density gain has 2,241 optical media on this grid.
Ordinary DWBA computes fields and reference subtraction for these media.
Skipping atomic form-factor lookups in media containing no corresponding
atoms reduced this wet calculation from 483.44 to 387.37 ms in the new
implementation. The planar reference integral still includes atom-free slabs.

## Reproduction

Run `benchmarks/benchmark_crystal_optical_profile.py` from the new checkout,
with `PYTHONPATH` pointing to the checkout to measure and its matching
compiled extension. Set `OPENBLAS_NUM_THREADS=1` and `OMP_NUM_THREADS=1`.
For the shipped wet model, the arguments are
`examples/CTR/RuO2_TiO2_water_erf.xtal RuO2 --cpu 2 --repeats 7`.
Use `--output result.json` to retain individual samples and batch sizes.
