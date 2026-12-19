# Sublattice film performance results

Measured 2026-12-16 on the implementation checkout, using the installed native extension.

Python 3.14.10, NumPy 2.5.5, backend `cpp`, one CTR thread, 24 logical CPUs, `Windows-11-10.0.26300-SP0`.

Each objective evaluates three rods. Times below are milliseconds: median [minimum, maximum] of per-round averages; each parenthesized ratio is relative to the ordinary model median in that row. The ranges describe observed variation, not confidence intervals.

Kinematic measurements use five rounds and three timed objectives per round. DWBA uses three rounds and one timed objective per round. One warmup objective precedes each sample. Equal-profile amplitude assertions pass before timing. Raw JSON includes every sample and loaded source paths.

## Kinematic public calls

| Points per rod | Ordinary | Two equal | Three equal | Two different | Three different |
| --- | ---: | ---: | ---: | ---: | ---: |
| 32 | 94.8 [85.8, 114.6] (1.00x) | 97.6 [94.9, 103.3] (1.03x) | 99.9 [97.6, 105.5] (1.05x) | 146.8 [144.8, 178.3] (1.55x) | 195.2 [182.9, 203.5] (2.06x) |
| 512 | 139.0 [134.3, 147.9] (1.00x) | 140.4 [132.0, 144.9] (1.01x) | 142.1 [140.9, 210.9] (1.02x) | 209.9 [203.9, 246.3] (1.51x) | 282.1 [275.6, 324.5] (2.03x) |
| 4096 | 211.6 [205.0, 228.8] (1.00x) | 243.5 [209.4, 269.5] (1.15x) | 225.3 [217.1, 237.3] (1.06x) | 333.4 [303.9, 338.2] (1.58x) | 457.3 [445.9, 474.5] (2.16x) |

## Kinematic warm fit scope

| Points per rod | Ordinary | Two equal | Three equal | Two different | Three different |
| --- | ---: | ---: | ---: | ---: | ---: |
| 32 | 29.6 [28.1, 33.6] (1.00x) | 33.1 [32.3, 34.4] (1.12x) | 32.7 [30.5, 73.4] (1.10x) | 49.6 [45.4, 52.6] (1.67x) | 64.8 [61.1, 67.8] (2.19x) |
| 512 | 44.5 [44.1, 49.3] (1.00x) | 43.9 [40.2, 56.7] (0.99x) | 46.7 [43.2, 51.9] (1.05x) | 66.1 [65.1, 71.0] (1.49x) | 89.8 [88.1, 103.7] (2.02x) |
| 4096 | 47.6 [44.2, 56.2] (1.00x) | 52.1 [47.8, 60.7] (1.09x) | 50.2 [45.3, 56.0] (1.05x) | 69.6 [62.9, 77.3] (1.46x) | 92.9 [79.9, 106.5] (1.95x) |

## Kinematic changing-rate trials

| Points per rod | Ordinary | Two equal | Three equal | Two different | Three different |
| --- | ---: | ---: | ---: | ---: | ---: |
| 32 | 32.1 [31.1, 32.6] (1.00x) | 34.7 [33.2, 34.8] (1.08x) | 35.8 [32.6, 36.6] (1.11x) | 51.8 [46.9, 55.2] (1.61x) | 73.1 [64.1, 94.1] (2.28x) |
| 512 | 42.0 [40.0, 59.9] (1.00x) | 49.7 [47.0, 51.7] (1.18x) | 46.4 [42.3, 57.7] (1.10x) | 71.4 [66.7, 81.0] (1.70x) | 93.2 [81.6, 104.9] (2.22x) |
| 4096 | 70.0 [57.7, 74.2] (1.00x) | 64.4 [61.1, 68.3] (0.92x) | 68.3 [58.3, 77.0] (0.98x) | 101.5 [93.7, 121.5] (1.45x) | 134.1 [131.0, 150.4] (1.92x) |

## DWBA public calls

| Points per rod | Ordinary | Two equal | Three equal | Two different | Three different |
| --- | ---: | ---: | ---: | ---: | ---: |
| 32 | 5094.6 [4839.1, 5242.5] (1.00x) | 422.6 [393.4, 471.7] (0.08x) | 466.3 [443.0, 492.8] (0.09x) | 697.3 [665.5, 742.2] (0.14x) | 903.0 [853.2, 1052.5] (0.18x) |
| 512 | 4877.5 [4803.3, 5058.7] (1.00x) | 556.5 [525.6, 595.0] (0.11x) | 554.7 [511.8, 580.6] (0.11x) | 751.3 [731.9, 837.3] (0.15x) | 1046.3 [1022.7, 1181.6] (0.21x) |

## DWBA warm fit scope

| Points per rod | Ordinary | Two equal | Three equal | Two different | Three different |
| --- | ---: | ---: | ---: | ---: | ---: |
| 32 | 1638.9 [1584.5, 1680.1] (1.00x) | 112.5 [108.5, 131.7] (0.07x) | 111.7 [111.0, 132.3] (0.07x) | 161.4 [145.9, 177.3] (0.10x) | 248.8 [233.1, 257.0] (0.15x) |
| 512 | 1756.6 [1664.6, 1818.0] (1.00x) | 274.6 [223.6, 305.1] (0.16x) | 258.0 [242.5, 284.2] (0.15x) | 332.5 [325.7, 344.8] (0.19x) | 396.5 [395.2, 410.1] (0.23x) |

## DWBA changing-rate trials

| Points per rod | Ordinary | Two equal | Three equal | Two different | Three different |
| --- | ---: | ---: | ---: | ---: | ---: |
| 32 | 1474.6 [1462.7, 1510.1] (1.00x) | 112.3 [110.5, 121.3] (0.08x) | 125.5 [116.0, 126.2] (0.09x) | 141.2 [130.4, 149.0] (0.10x) | 190.3 [173.9, 191.3] (0.13x) |
| 512 | 1706.3 [1706.2, 1839.1] (1.00x) | 293.9 [243.0, 331.4] (0.17x) | 288.8 [244.1, 304.6] (0.17x) | 315.7 [307.1, 387.4] (0.19x) | 396.0 [361.1, 480.4] (0.23x) |

## Ordinary model versus HEAD

The same benchmark runs in isolated processes, first with tracked Python CTR modules from HEAD and then with the implementation. Both use the same native binary and dependencies. Before and after are sequential blocks; timing drift can affect these ratios.

| Points per rod | Mode | HEAD ms [min,max] | Current ms [min,max] | Current / HEAD |
| --- | --- | ---: | ---: | ---: |
| 32 | public | 99.2 [97.6,104.4] | 94.2 [90.5,98.1] | 0.949x |
| 32 | warm_fit | 32.1 [30.2,52.3] | 32.5 [30.2,53.5] | 1.013x |
| 32 | roughness_update | 32.6 [30.5,38.2] | 32.2 [29.8,32.7] | 0.987x |
| 512 | public | 148.8 [133.4,186.5] | 133.2 [119.2,137.3] | 0.895x |
| 512 | warm_fit | 43.1 [35.1,48.9] | 39.7 [36.2,47.6] | 0.921x |
| 512 | roughness_update | 48.5 [42.2,49.4] | 45.5 [42.3,48.3] | 0.938x |
| 4096 | public | 198.6 [182.2,224.1] | 211.9 [198.8,235.6] | 1.067x |
| 4096 | warm_fit | 40.7 [36.5,41.9] | 42.7 [37.6,49.5] | 1.048x |
| 4096 | roughness_update | 60.3 [55.1,66.9] | 57.8 [56.5,66.0] | 0.959x |

## Interpretation and limits

- Ordinary model ratios range from 0.895x to 1.067x with no consistent slowdown across grid sizes/modes. These measurements do not establish a zero-overhead guarantee.
- Equal profiles share one inventory and coalesce to ordinary material. Warm kinematic ratios range from 0.99x to 1.12x here; changing-rate ratios range from 0.92x to 1.18x. Small differences should be read alongside the sample ranges.
- Distinct profiles require additional selection/support assembly. Warm kinematic cost is 1.46x–2.19x the ordinary model in this workload. This is meaningful overhead, rather than a promise of free abstraction.
- DWBA is faster for the new compiler in this workload because it assembles a direct shared mean-material profile. The ordinary finite-surface path prepares an all-state optical union. This is a difference in preparation work; it is not a 4x–15x improvement in the native atom kernel. The benchmark checks equal-profile amplitudes, and separate scientific tests compare physical profiles and independent atom-record oracles.
- Optical-only zero-population templates retain absent-plane gaps. Native atom packing removes inactive sites after building the common optical grid. Changing-rate trials mutate outside each batch.
- These are illustrative five-site models at nominal width40 and 10keV, not production LaNiO3 data or complete solver fits. No construction time, optimizer/residual overhead or peak-memory claim is included.

## Final source validation checkpoint

After the final ownership, callback-validation and immutable-copy checks, a
short repeat on the final source used 512 points per rod, three rounds and two
objectives per round. It confirms the same cost pattern, with visible timing
variation from the longer run above:

| Mode | Ordinary ms | Two equal | Three equal | Two different | Three different |
| --- | ---: | ---: | ---: | ---: | ---: |
| Warm fit | 39.1 | 44.0 (1.13x) | 44.8 (1.15x) | 61.1 (1.56x) | 79.5 (2.03x) |
| Changing rate | 45.0 | 51.1 (1.13x) | 50.2 (1.11x) | 66.2 (1.47x) | 100.4 (2.23x) |

Raw samples are in [final source validation](results/final_validation.json).
Do not interpret small differences between these repeats as an isolated effect
of validation: process state, cache warmup and workstation timing vary. Across
the observed fit modes, equal-profile overhead can reach roughly 15–18%; distinct
profiles carry a larger, reproducible assembly cost. No zero-overhead guarantee
is claimed.

## Reproduction

See [benchmark instructions](README.md). Raw [kinematic](results/kinematic.json), [changing-rate kinematic](results/kinematic_roughness.json), [DWBA](results/dwba.json), [changing-rate DWBA](results/dwba_roughness.json), [ordinary HEAD](results/sublattice_ordinary_before.json) and [ordinary current](results/sublattice_ordinary_after.json) reports retain all samples.
