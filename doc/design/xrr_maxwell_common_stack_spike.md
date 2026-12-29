# Shared optical stack: per-state cap edits added to a parent reference that does not match the states (Maxwell spike)

Status: fixed (reported 2026-12-29).
Found with orGUI `1.5.1.dev503+ge2a279408` (installed = HEAD e2a2794, after the cap rework 3971da1).
Use case: LaNiO3/SrTiO3(001) stage-2 XRR fits 0111 (erf cap) and 0112 (Maxwell cap) on a fixed kinematic crystal
with a `SkellamSurface` on a `FiniteFilmBoundary` (bare `SXRDCrystal`, so the optical reference policy is
`"shared"`), four incoherent tilt domains, terminations with native `optical_plane` metadata.

## Resolution and verification

`CTRopticalfit._shared_profile` implements option (a) below. It averages
the complete slab values of δ and β with conditional
terrace weights in each outer domain. This includes terraces with no local
edit. The grid retains distinct parent interfaces for DWBA's crystalline
subtraction and merges roundoff duplicates outside the repeating bulk cell.
The parent supplies no additional film density. The initial fix in
`ab27c22` kept the parent at zero edit strength. On the two-state crystal
with an erf cap this caused a 5.73% maximum change in R between zero and
10⁻¹⁰ e/Å³ over 721 points at L = 0.12–0.5 r.l.u. The same test with
attached water gave 4.77–5.03%. Using the terrace average throughout
and retaining the shared liquid mesh at zero cap density reduced the
maximum across these tests to less than 4 × 10⁻⁸%.

For independently attached native water the edit must remove exactly
the frozen liquid already in the weighted totals. Subtracting the
parent's separately sampled water instead introduced errors of 0.027
and 0.019 e/Å³ for erf and tanh respectively. The native reference now
receives the signed change relative to the parent solid plus the weighted
frozen terrace water. The remaining discrepancy was below 2 × 10⁻¹⁰ e/Å³.

Run `python -m pytest orgui/datautils/xrayutils/test/test_CTRoptical_shared_validation.py`
for a self-contained regression. The original observations and output below
describe the pre-fix calculation.

| Case | Peak shared density (e/Å³) | Peak state density (e/Å³) |
|---|---:|---:|
| Two terraces, cap disabled | 2.337 | 2.365 |
| Two terraces, fitted Maxwell cap | 2.337 | 2.365 |
| Two terraces, sharp Maxwell contact | 2.337 | 2.365 |
| Fitted 0112, four domains with 71 terraces each | 2.244 | 2.365 |

For the fitted cap, both optical constants matched the weighted state totals
at every shared slab center. All finite centers lay strictly inside their
boundaries. At L = 0.005, 0.010, 0.015, 0.020 and 0.025 r.l.u., the largest
relative difference between full s-polarized DWBA and XRR was 0.0024% for
two terraces and 0.0022% for the four-domain fit. Full DWBA includes
crystalline scattering. The regression in `test_CTRoptical_shared_validation.py`
checks its optical term separately on a displaced four-plane termination.

## Symptom

For a Maxwell cap, the shared optical stack that XRR and DWBA propagate (`_rendered_groups()[g][1]`) contains a thin
region near the mean film front whose density exceeds that of **every** individual terrace state:

| Model | Max density, shared stack | Max density, any single state | Where |
|---|---|---|---|
| 0112 (Maxwell cap, 71 terrace states) | 3.008 e/Å³ | 2.365 e/Å³ | z ≈ 70.07 Å (front 70.41 Å), excess over the state average 1.12 e/Å³ |
| earlier test (Maxwell cap on the 0110 crystal) | 3.13 e/Å³ | 2.365 e/Å³ | slabs at z 70.04–70.12 Å (≈ 0.07 Å), three repeated boundaries (zero-width slabs) at 70.071 Å |
| 0111 (erf cap, `interface_width=0`, same crystal) | 2.213 e/Å³ | – | normal |

The total inventory is conserved: shared stack − probability-weighted state totals = −0.001 e/Å² over 60–90 Å. The
excess is a local redistribution of about 0.05 e/Å².

## Minimal reproducer

The original beamtime comparison uses two local files in `doc/design/`,
`xrr_maxwell_spike_repro.py` and `xrr_maxwell_spike_model.xpr`. These are
outside version control. The model contains only the fitted 0112 model
text, with the Maxwell cap in its `CTRModel` line.

The script reduces the model to one tilt domain and Skellam rates 0, which leaves two terrace states. It then
compares the shared stack with the states. Run it from the repository root:

```
python -m doc.design.xrr_maxwell_spike_repro
no cap                       2 states | max shared stack 2.267, max single state 2.365 e/A^3 | shared - state average 1.870 at z 70.0425; group.common - average of state baselines there 1.870
Maxwell w=fit                2 states | max shared stack 3.820, max single state 2.365 e/A^3 | shared - state average 1.870 at z 70.0425; group.common - average of state baselines there 1.870
Maxwell w=0.0                2 states | max shared stack 2.267, max single state 2.365 e/A^3 | shared - state average 1.870 at z 70.0425; group.common - average of state baselines there 1.870
```

What the three runs show:
- The mismatch between the shared reference and the average of the state baselines exists already **without** a cap:
  1.87 e/Å³ in a sliver at the front.
- The Maxwell inner rise with its film fill raises the maximum from 2.27 to 3.82 e/Å³.
- A Maxwell cap with `interface_width=0` has no fill and gives no spike.

A synthetic two-terrace film does not show the effect: one Ni atom per 3 Å cell, a `PoissonSurface`, the shared
policy and the same Maxwell cap (the `examples/CTR/xrr_cap_interfaces.py` cells without the `SurfaceHeightDomains`
wrapper). There the parent stack equals the state average, so multi-plane terminations or the Skellam front seem to
be needed for the mismatch.

## Suspected cause (code at HEAD e2a2794)

1. **The shared reference is the parent crystal, not the state average.** For a bare crystal with a height boundary,
   `_CTRoptical_snapshot.source_groups` sets `common = parent` (`_CTRoptical_snapshot.py` l. 132 for a wrapper's
   averaged crystal, l. 146 otherwise). `group.common` is then captured separately from the parent crystal (l. 486,
   `_capture(group.common_crystal, …)`).
   - That stack is the parent's own laterally averaged optical profile. It is not the probability-weighted sum of the
     per-state baselines.
   - Its film edge sits on a slightly different slab grid and position: a sliver of film density where some states
     already have none, and the reverse elsewhere.
   - On the 0111 crystal, `group.common` minus the average of the state baselines is up to −0.76 e/Å³ over about
     0.75 Å. Its inventory is +0.0002 e/Å².
2. **State edits are added to that reference.** `CTRopticalfit._common_profile` (l. 298–317) builds the edited shared
   stack as `group.common + Σ_s p_s · extra_optics_s`. Each `extra_optics_s` is defined relative to state `s`'s own
   baseline (`_render_state`, l. 200 ff.). The sum is consistent only if `group.common` equals `Σ_s p_s ·
   baseline_s` pointwise.
3. **Why Maxwell shows it and erf does not.** The Maxwell contact adds the film density `f (1 − F(x))` immediately
   above each local film top (`_CTRoptical_layer_shapes._maxwell_contact`). Where the parent reference still carries
   film density at that height, the film is counted twice, and the excess reaches up to about `f`.
   - An erf cap adds only `c` (here 0.5 e/Å³) starting at the offset, so the same mismatch gives no visible spike.
   - With `interface_width=0` the Maxwell contact is a plain step without fill, so there is no spike.
4. The zero-width slabs of the first observation come from `_grid` merging nearly coincident edges of the parent grid
   and the state grids. This is a symptom of the same two-reference mix.

## Effect on R

These numbers are for optical XRR with s polarization, on the 0112 shared stack, over L 0.12–0.5 (r.l.u. of SrTiO₃,
λ = 0.6199 Å), with 721 points. The median relative data error is 5.7 %.

| Change to the 0112 shared stack | max \|ΔR/R\| | rms ΔR/R |
|---|---|---|
| clip the 6 slabs (0.073 Å) above the maximum single-state density to that density | 8.6 % | 4.0 % |
| replace all slabs in z 69.5–71.0 Å by the probability-weighted state average | 12.0 % | 5.3 % |
| same replacement on the 0111 crystal without a cap (reference mismatch alone) | 2.0 % | 0.6 % |

So the spike changes R by about as much as the data error, mostly near fringe minima. This matters for the cap fits.
Script: `scratch/LaNiO3/maxwell_spike/spike_effect.py` in the beamtime project (not part of orGUI).

## Expected behaviour

- The shared stack used for propagation equals the probability-weighted sum of the edited state stacks, at least for
  every region an edit touches. No slab exceeds the largest density any state has there unless an edit adds it.
- Options:
  - (a) build the edited shared stack as `Σ_s p_s · total_s` on the joint grid;
  - (b) keep the parent reference but express each state edit relative to that reference, i.e. add
    `Σ_s p_s · (total_s − baseline_s)` onto `Σ_s p_s · baseline_s` and not onto `group.common`;
  - (c) define `group.common` as `Σ_s p_s · baseline_s` for the shared policy.
- No zero-width slabs.
- Tests:
  - the reproducer above, where the maximum of the shared stack must be ≤ the maximum of any state, and the shared
    stack minus the state average must be 0 to rounding in every region an edit touches;
  - a regression check that the stack without edits matches the zero-strength
    limit (supersedes the original request to keep the unedited parent);
  - XRR = DWBA at low L for the Maxwell cap, against [the XRR guide](../source/surface_xray_scattering/xrr.rst).
