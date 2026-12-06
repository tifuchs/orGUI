# Native CTR scattering thread benchmarks

On 6 December 2026 we compared the serial release build at `96dd882` with the native kinematic and layered DWBA scattering changes on the same Windows host. The archived LaNiO₃ kinematic prediction took 2.367 s before the change and 1.571 s at four threads. The prepared 512-point DWBA film calculation took 120.9 ms before the change and 17.0 ms with automatic thread selection.

## Wall time

Medians in milliseconds over seven measured evaluations per setting follow one warm-up per setting. **Before** uses the previous binary at one thread. All other columns use the new binary. **Auto** uses `ctr_threads(0)`.

| Workload | Before | 1 thread | 2 threads | 4 threads | Auto |
| --- | ---: | ---: | ---: | ---: | ---: |
| LaNiO₃ 0100 prediction, 26,042 nodes | 2366.7 | 2385.1 | 1776.0 | 1570.8 | 2296.0 |
| Kinematic film amplitude, 4,096 points | 25.31 | 25.47 | 13.93 | 7.63 | 6.26 |
| DWBA film, fresh preparation, 512 rays | 130.21 | 134.83 | 74.83 | 49.47 | 35.50 |
| DWBA film, prepared, 128 rays | 30.90 | 26.44 | 14.40 | 8.32 | 5.36 |
| DWBA film, prepared, 129 rays | 32.20 | 32.77 | 17.59 | 10.10 | 6.11 |
| DWBA film, prepared, 512 rays | 120.93 | 126.13 | 64.61 | 39.19 | 17.00 |

The LaNiO₃ case evaluates the archived four-tilt height-domain prediction at the 0100 seed, applies the resolution kernel, fits the rod scales, and produces residuals for 5,596 observations. The objective reproduced χ²/N = 6.3441491421. The film cases use a deterministic 48-atom silicon motif in a film on a substrate. The fresh DWBA timing clears the model's DWBA caches and includes preparation. The prepared cases reuse the prepared fields inside a batch. The 128- and 129-ray cases span the finite-scattering cache eligibility boundary.

The benchmark alternated builds and rotated the order of the thread counts. A single controller waited for every calculation to finish before starting the next. Both builds used CPython 3.14.10, the same release compiler configuration, and one thread for BLAS. Windows reports four high-performance cores and eight efficiency cores on the Ryzen AI 9 HX 370. Fixed limits used one hardware thread on each of the first N selected performance cores. Automatic mode could use all 24 logical CPUs. The four-thread speedup on the archived prediction was 1.51×. Automatic selection produced a 7.11× speedup on the prepared 512-ray DWBA case. At the serial default, the latter took 4.3% longer in this comparison.

For every workload the full returned arrays had identical SHA-256 digests across the two builds and all thread settings. On LaNiO₃ the digest covers broadened amplitudes, rod scales, residuals and χ²/N. On DWBA it covers the atomic, reference and total complex amplitudes.

## Reproduction

Build the native extension from `96dd882` and save its binary. Build the candidate in the same release configuration. From the candidate checkout run the following command with local paths and CPU IDs appropriate to the host.

```console
python -m benchmarks.benchmark_ctr_scattering_threads --baseline-native PATH_TO_OLD_EXTENSION --ctr-root PATH_TO_LANIO3_CTR --threads 1 2 4 0 --fixed-thread-cpus 2 4 6 0 --trials 7 --output results.json
```

Omit `--ctr-root` to run the portable film cases alone. The JSON includes all timing samples, output digests, both binary hashes, and hashes of the archive inputs.
