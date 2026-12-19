# Sublattice film performance

Measured results and raw sample ranges are in [RESULTS.md](RESULTS.md).

Run from the checkout root using the same installed native extension and one
fixed CTR thread limit:

```powershell
python -m benchmarks.ctr_sublattices.model_performance --output tmp/sublattice_timing.json
python -m benchmarks.ctr_sublattices.ordinary_revision --output tmp
```

`model_performance` compares an ordinary finite surface and two/three named
sublattices with equal or different Skellam profiles. Every model has the same
five canonical atomic sites, two structural planes, 40 nominal layers, a
nonzero-width interface and 10 keV radiation. The three-rod objective contains
one specular rod and two asymmetric rods; grid sizes are points **per rod**.
Equal-profile complex amplitudes must match the ordinary reference before any
timing is reported. This is a synthetic workload, not a LaNiO3 fit result.

The modes distinguish:

- `public`: separate public calls, including fresh material assembly per rod.
- `warm_fit`: fixed-parameter objectives in a fit-scoped native amplitude cache;
  preparations are shared only within each three-rod objective. One warmup
  objective precedes each timed sample. This resembles repeated objective calls
  but does not include a least-squares solver or residual normalization.
- `roughness_update`: the same fit scope, alternating one rate by 0.01 between
  objectives. All equal-profile branches change together; different-profile
  branches retain their rate offsets. No model mutation occurs inside a batch.

DWBA uses a native batch within a trial and reports the summed amplitude in a
single shared optical field. It does not sum independently propagated branch
crystals. Ordinary finite-surface and sublattice assembly may have different
profile preparation costs; describe their measured ratio rather than attributing
every difference solely to atom-kernel dispatch.
Optical assembly retains empty structural planes as zero-population geometry
templates so a missing branch cannot widen a neighbouring slab into its gap.
Inactive atoms are pruned from the native DWBA packing after that shared
optical grid has been established.

Output contains raw samples, medians, ratios to the ordinary model, DWBA cache
counter deltas, Python/NumPy versions, native availability, thread count and
loaded module paths. Variant order rotates each round. Imports, construction,
correctness checks and warmups are excluded from timing. The public-mode name
does not mean that OS caches, scattering-factor lookup or previously allocated
native workers are cold. Use an otherwise quiet machine, inspect dispersion,
and avoid interpreting a few percent difference as a reproducible regression.

`ordinary_revision` overlays tracked Python CTR modules from `HEAD` in an
isolated subprocess, then evaluates the identical ordinary workload against the
current checkout. Dependencies, native binary and benchmark objective stay
fixed. It writes `sublattice_ordinary_before.json` and
`sublattice_ordinary_after.json`. This baseline is appropriate for these Python
changes; a native-kernel change would require separate rebuilt binaries.

The earlier `partition_dispatch` script measures separate atom-kernel calls
only. It is a diagnostic microbenchmark and cannot establish model overhead.
