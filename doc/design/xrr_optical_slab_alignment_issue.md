# XRR optical profile: slabs offset from their atomic planes; film too thick by 1.4 Å

Status: fixed (reported 2026-12-09, after the periodic-bulk fix 7433e00).
Found with orGUI `1.5.1.dev484+g7433e00b8` (branch `codex/periodic-bulk-dwba`).
Related, fixed: [xrr_optical_substrate_halfspace_issue.md](xrr_optical_substrate_halfspace_issue.md).

## Resolution and verification

The saved models put each stacking origin at the lower end of an interval.
For example, the first LaNiO3 layer starts at fractional z = 0 and its atoms
sit at 0.125. The optical code treated 0 as its center. When all sites lie
strictly inside the interval, the optical center now follows their mean z
weighted by occupancy and the real forward scattering factor. The stacking
origin still groups corresponding sites across different terrace states.
Signed delta integrals and their first moments determine the combined center
after subtraction of the sharp substrate. Atomic coordinates and stacking
transforms are unchanged.

The second error came from using source densities on slabs whose widths
changed during assembly. Both delta and beta now carry their source integrals
through merging and are divided by the final midpoint widths. This extends
the conservation previously applied to whole-cell terminations to the
interface, ordinary film layers and finite substrate repeats.

The following comparison uses the original saved atomic profiles, the new
optical profiles sampled on the same 0.01 Å grids with periodic continuation,
and the 3 Å diagnostic below. Direct and frozen optical stacks agreed exactly.

| Model | Interface, atomic → optical (Å) | Surface, atomic → optical (Å) | Thickness, atomic → optical (Å) | Thickness error (Å) |
|---|---|---|---|---|
| 0102 | 0.494 → 0.455 | 66.395 → 66.393 | 65.901 → 65.939 | +0.037 |
| 0100 | 0.478 → 0.439 | 51.361 → 51.366 | 50.883 → 50.927 | +0.044 |

Recomputing both reflectivities at the saved 1,500 angles gave the following
RMS of ln(R_XRR / R_DWBA), before → after. Smaller values mean closer agreement.
The rough model still needs care above L = 0.2. The edge check measures
smoothed density and does not guarantee better agreement at every L.

| Model | 0.02 ≤ L < 0.2 | 0.2 ≤ L < 0.5 |
|---|---|---|
| 0102 | 0.117 → 0.010 | 0.355 → 0.147 |
| 0100 | 0.417 → 0.033 | 0.137 → 0.345 |

The original observations and exploratory rebuild below describe the
pre-fix implementation.

## Original summary

After averaging over 3 Å, the optical profile used by XRR (`crystal.dwba.profile.stratified_optical_profile()`)
and the atomic density that DWBA uses (`crystal.zDensity_G`) agree to better than 0.5 % in the substrate and the
film interior. The film edges, however, sit in different places:

| Model | Interface: atomic → optical | Surface: atomic → optical | Thickness: atomic → optical |
|---|---|---|---|
| LaNiO3/SrTiO3 `0102` (sharp surface) | 0.49 → −1.84 Å (−2.33) | 66.40 → 65.46 Å (−0.93) | 65.90 → 67.30 Å (**+1.40**) |
| LaNiO3/SrTiO3 `0100` (rough surface) | 0.48 → −1.87 Å (−2.35) | 51.36 → 50.42 Å (−0.94) | 50.88 → 52.29 Å (**+1.41**) |

The shift is not rigid: the optical interface moves down by 2.3 Å, but the optical surface moves down by only 0.9 Å.
The optical film is therefore 1.4 Å (0.74 plane spacings) thicker than the atomic one.
The offsets are the same to 0.02 Å in two models with very different surfaces, so the surface model does not cause them.
An XRR fit used for model finding would therefore return an interface position and a film thickness that are off by 1–2 Å from those of the DWBA model.

Two effects combine:

1. **Each slab carries the plane at its upper boundary, which shifts all density by −d/2 ≈ −0.95 Å.**
   The slab boundaries coincide with the atomic plane positions (to 0.05 Å). Each slab's δ is that of the plane at its **upper** boundary.
   For example, the first LaO plane of the film, at z = 1.24 Å, fills the slab from −0.83 to 1.26 Å, so its density is centred 1.05 Å too low.
   Centring each slab on its plane (same values, same widths) moves the surface edge to within 0.02 Å of the atomic edge.
   It also reduces the rms difference of the 3 Å averages from 2.5 % to 0.8 % of the peak (0102), and from 1.4 % to 0.6 % (0100).
   Expected behaviour: slab boundaries at the midpoints between planes, as in the regression test `test_CTRoptical_zdensity.py`, whose layer bins are centred on the structural layers.
   Alternatively, a plane-weighted equivalent that preserves the first moment of each plane.
2. **Extra density at the interface (another −1.3 Å after centring).**
   With centred slabs the interface edge is still at −0.77 Å, against +0.48 Å in the atomic density.
   Over z = −8.8 to 12.6 Å the mean optical δ is 3.026×10⁻⁶ against 2.893×10⁻⁶ atomic. That is about 2.7×10⁻⁶ Å of extra δ inventory, located in the last SrTiO3 cell and the first LaNiO3 cells.
   The total inventory agrees to 0.25 %, so a deficit higher in the film compensates it. The cumulative integral of (optical − atomic) δ rises to +4.4×10⁻⁶ Å at z = 20 Å and falls back to about 0 by the surface.
   The mean δ over z = 12.6–48.4 Å is 0.7 % (0102) or 2 % (0100) lower in the optical profile.
   Plausible sources, not checked in the code:
   - the interface or strain-coupling cells normalise a plane's electrons by a slab width different from the true plane spacing;
   - the interface intermixing (EpitaxyInterface, Skellam) is converted to optical slabs differently from the atomic sum.

Not affected: the substrate (mean δ 2.4213 optical vs 2.4175×10⁻⁶ atomic over −40 to −8.8 Å, i.e. 0.16 %) and the film-interior plateau of the 3 Å average (3.2624 vs 3.2622×10⁻⁶).

## Diagnostic method: 3 Å edge test

1. **Profiles on one grid**, z from 4 bulk periods below the explicit stack to 15 Å above it, Δz = 0.01 Å:
   - atomic: δ + iβ = `zDensity_G(z, 0, 0)` · $r_e\lambda^2/2\pi$ ($r_e$ = 2.818×10⁻⁵ Å, $\lambda$ = 0.6199 Å at 20 keV);
   - optical: the step function of `stratified_optical_profile()`. Below its lowest boundary, the lowest bulk period (3.905 Å) is repeated, matching the periodic substrate of 7433e00.
2. **Averaging:** both δ(z) are convolved with the same Gaussian window, rms width σ = 3 Å, normalised to unit area.
   This suppresses the plane modulation (periods 1.9–3.9 Å; transfer $e^{-2\pi^2\sigma^2/p^2} < 10^{-5}$) but keeps the edges.
   It is the same window as the Gaussian check in `test_CTRoptical_zdensity.py` (budget 2.5 % of peak).
3. **Edges:**
   - Levels:
     - $\delta_\mathrm{sub}$ = mean of the atomic average below z = −30 Å;
     - $\delta_\mathrm{film}$ = maximum of the atomic average.
   - Interface: the first z where the average crosses $(\delta_\mathrm{sub}+\delta_\mathrm{film})/2$.
   - Surface: the last z where it crosses $\delta_\mathrm{film}/2$.
   - Thickness: surface − interface.
   - Cross-check: the edge centroids (first moment of dδ/dz on each side) agree with the half-height values to 0.1 Å (0102) and 0.6 Å (0100, whose surface edge is asymmetric).
   - Interpretation:
     - a symmetric offset (both edges shifted by the same amount) only moves the origin, which is harmless for fits;
     - a thickness difference is a model error.
4. **Slab-centring test:** rebuild the optical step profile with each slab centred on the plane at its upper boundary, then repeat step 3.
5. **Inventory:** the mean δ per region and the cumulative integral of (optical − atomic) δ from z = −40 Å locate where the two profiles differ.

Suggested regression check: apply steps 1–3 to a fixture with a film/substrate contrast and a finite film, for example the SrTiO3/LaNiO3 case below or a synthetic one with unequal layers. Require interface and surface edge shifts equal to within 0.1 Å.
The current tests use bins centred on the structural layers, so they do not detect a slab assignment that is consistently shifted by half a plane.

## Results (Δz = 0.01 Å, σ = 3 Å)

```
=== 0102: delta_sub 2.4220e-6, delta_film 3.2632e-6
atomic (DWBA)            interface    0.49  surface   66.40  thickness   65.90 A
optical (XRR)            interface   -1.84  surface   65.46  thickness   67.30 A
optical, slabs centred   interface   -0.77  surface   66.41  thickness   67.19 A
optical (XRR) 3 A |optical-atomic|/peak: rms 2.54%, max 9.8%;  slabs centred: rms 0.80%, max 3.7%
slab boundaries near the interface: -6.83 -4.88 -2.93 -0.83 1.26 3.18 5.07 6.96
atomic planes near the interface:   -6.83 -4.87 -2.88 -0.83 1.24 3.17 5.06 6.95
mean delta (1e-6): [-40,-8.79] 2.4175 / 2.4213   [-8.79,12.61] 2.8925 / 3.0264   [12.61,48.40] 3.2534 / 3.2308 (atomic / optical)
cumulative (optical-atomic) from -40 A (1e-6 A): -8.79 +0.08, 5.07 +2.70, 20 +4.49, 40 +1.92, 60 +1.17, 72 -0.78
=== 0100: delta_sub 2.4220e-6, delta_film 3.2566e-6
atomic (DWBA)            interface    0.48  surface   51.36  thickness   50.88 A
optical (XRR)            interface   -1.87  surface   50.42  thickness   52.29 A
optical, slabs centred   interface   -0.80  surface   51.38  thickness   52.19 A
optical (XRR) 3 A |optical-atomic|/peak: rms 1.43%, max 6.9%;  slabs centred: rms 0.62%, max 3.8%
```

The slab-centred numbers come from a local rebuild of the optical step function, not from orGUI.

## Effect on reflectivity

- Up to L ≈ 0.5 (SrTiO3 r.l.u., 20 keV), XRR and DWBA agree well after 7433e00. Above that, atomic relaxation matters and XRR is not expected to follow.
- An edge mismatch of this size shifts the phase of the Kiessig fringes and biases the fitted thickness and interface position. It does not change the fringe contrast.
- I have not tested the reflectivity of the slab-centred rebuild.

## Reproduction

Project root: `F:\fuchs-4355-a`; the drive letter can change. Run from `processed\LaNiO3` with `C:\Users\timof\miniforge3\python.exe`.

| Script | Purpose | Run time |
|---|---|---|
| `processed\LaNiO3\CTR\DWBA_validation\xrr_dwba_reflectivity_density.py [0102 0100]` | Builds the models (`CTR\settings\master\0102.xtal`, `0100.xtal`, `FiniteFilmBoundary(films=("LaNiO3",))`). Computes XRR/DWBA reflectivities and both densities. Writes `plots\xrr_dwba_density_<model>.dat`, `plots\xrr_dwba_reflectivity_<model>.dat` and `plots\xrr_dwba_reflectivity_density.png/pdf/svg`. | ≈ 6 min, mostly `zDensity_G` |
| `processed\LaNiO3\CTR\DWBA_validation\optical_edge_diagnostic.py [0102 0100]` | The 3 Å edge test, slab-centring test and inventory above, from the `.dat` files. | seconds |

Columns of `xrr_dwba_density_<model>.dat`: z (Å), δ and β atomic, δ and β optical, then the 3 Å averages of δ (atomic, optical).
