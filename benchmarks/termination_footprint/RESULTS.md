# Reference-depth fix: isolated performance check

Only `_SurfaceStatePlan._termination_records` changes between old/new variants. The dirty sublattice feature, all other runtime code, native binary and inputs are common to both. This measures the footprint bugfix, not sublattice cost.

Environment: Python 3.14.10, NumPy 2.5.5, cpp backend, one native thread. Three rods of512points;24atoms/4planes and40nominal layers. Explicit full-metadata termination banks contain one/two parent repeats.

Five alternating-order rounds; one timed end-to-end objective per sample (prepared eligibility uses100calls per sample). Excluded warmups precede samples. Times below are median [min,max] milliseconds. Paired ratios compare old/new samples from the same round; ranges are observed variation, not confidence intervals.

| Slab repeats | Workload | Old ms [min,max] | New ms [min,max] | Ratio of medians | Median paired ratio [min,max] |
| --- | --- | ---: | ---: | ---: | ---: |
| 1 | eligibility | 20.33 [19.78,24.22] | 19.01 [18.00,21.14] | 0.9349 | 0.8931 [0.8729,1.0067] |
| 1 | kinematic | 191.14 [186.15,193.41] | 187.61 [170.22,255.50] | 0.9815 | 0.9740 [0.9144,1.3477] |
| 1 | dwba | 2057.49 [2023.70,2114.04] | 2066.95 [1974.18,2091.19] | 1.0046 | 0.9919 [0.9575,1.0247] |
| 1 | freeze | 2612.99 [2597.52,2935.09] | 2799.36 [2614.48,2970.93] | 1.0713 | 1.0157 [1.0065,1.0725] |
| 2 | eligibility | 28.45 [16.95,36.07] | 22.68 [15.66,28.38] | 0.7972 | 0.9239 [0.6288,0.9978] |
| 2 | kinematic | 211.21 [194.00,220.65] | 208.41 [193.63,215.72] | 0.9868 | 1.0055 [0.8776,1.0562] |
| 2 | dwba | 2348.47 [2098.26,2545.34] | 2436.42 [1955.74,3329.20] | 1.0375 | 1.0352 [0.9321,1.3080] |
| 2 | freeze | 3466.95 [3421.45,3789.31] | 3496.88 [3471.78,3502.90] | 1.0086 | 1.0014 [0.9228,1.0238] |

## Optical freeze followup

The first one-repeat freeze run showed +7.13% by ratio of medians, but only +1.57% by median paired ratio. A separate seven-round alternating repeat measured old 2.1481s versus new 2.1025s (0.9788x); median paired ratio 0.9866, observed paired range 0.8397–1.1825. The initial slowdown was not reproduced. Both raw runs are retained.

No consistent end-to-end regression was established; small apparent speedups are also not a reliable improvement claim. No performance-driven runtime modification was made.

## Correctness and limitations

- Eligibility records agreed exactly. Kinematic and native DWBA amplitudes had maximum absolute error0 in every measured case.
- Optical comparison checked623 arrays across69states per case: common/state profile values and boundaries, state identity/probability, and every film’s rho, delta/beta, material optics, growth heights/weights, bottom/top. All were exactly equal, including the followup.
- Fresh public preparations, new DWBA batches and direct `freeze_model` calls prevent a cached profile evaluator from hiding the affected work. Persistent native field caches remain available equally to both variants.
- These are valid full-metadata inputs where both old and corrected depth criteria agree. Legacy collapsed-plane inputs can fail optical freezing under the old bug; a failed old calculation cannot supply a fair successful optical runtime baseline.
- This synthetic workload does not establish zero overhead on all production models or confidence intervals.

See [commands and methodology](README.md), [main raw samples](results.json), and [isolated optical followup](freeze_followup.json).
