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
