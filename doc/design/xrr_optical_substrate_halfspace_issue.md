# Bug: optical substrate half-space takes one bulk-layer value, and the layered bulk block is truncated

Reported 2026-12-09 against orGUI 1.5.1.dev483+g556fa391b, installed in site-packages. Found while validating optical XRR against full DWBA for LaNiO3 on SrTiO3(001) at 20 keV.

## Summary

`crystal.dwba.profile.stratified_optical_profile()` builds the stack used by XRR and by the DWBA optical reference. For a perovskite substrate (SrTiO3: SrO/TiO2 layers of different density) it has two problems:

1. **Wrong half-space value.** The semi-infinite substrate half-space gets the optical constants of a single bulk layer (SrO) instead of the bulk unit-cell average.
   - Half-space: $\delta = 2.631\times10^{-6}$, $\beta = 1.503\times10^{-7}$.
   - Cell average: $\delta = 2.422\times10^{-6}$, $\beta = 0.853\times10^{-7}$.
   - Step: +8.6 % in $\delta$ and +76 % in $\beta$.
2. **Truncated layered block.** Above the half-space sits a finite, layer-resolved block of alternating SrO/TiO2 slabs, 114 slabs of 1.9525 Å from $z = -233$ Å to $-12$ Å. It ends abruptly at $z = -233$ Å. Full DWBA has a semi-infinite crystal and no such edge.

Both edges lie about 300–430 Å below the surface. Together they act like a thick buried film and add high-frequency fringes to the XRR reflectivity. The fringe period is
$$\Delta L \approx c/D \approx 0.01\text{–}0.017,$$
where $D$ is the depth of the edge below the surface (Å) and $c = 3.905$ Å is the STO reference lattice constant ($L$ in r.l.u.). In one model (start model 0100) these fringes reach full contrast, while full DWBA is smooth.

Replacing the half-space and the finite STO block by the cell average, in an edited copy of the stack, removes the high-frequency oscillation completely. XRR then agrees with DWBA at low $L$, apart from the slowly varying difference expected from the missing atomic structure.

## Likely location

`orgui/datautils/xrayutils/CTRdwba.py`, around lines 1528–1544 (added in 66e234c, "fix: preserve optical density across epitaxial interfaces and terminations"):

```python
if len(structural) > 1 and low < np.mean(structural[:2, 0]):
    substrate = structural[0].copy()          # <- lowest structural LAYER, not the bulk average
    substrate[0] = min(2 * low - substrate[0], 2 * substrate[0] - structural[1, 0])
    structural = np.vstack((substrate, structural))
```

- **Half-space source.** This prepends a copy of the lowest structural slab, which is one SrO layer here. The bulk average from `homogeneous_bulk_profile(uc_bulk)` is not used.
- **Finite block source.** The finite block appears to come from the layer-resolved bulk record profile (`self._cell_profile(records[0].cell, kind="bulk")`, around line 1489), repeated over a finite depth.
- **Not verified.** I have not checked whether the problem existed before 66e234c. The optical path needs the native extension, so the parent commit could not be run from a source export.

**Why the orGUI tests don't catch it.** The fixture `test/testdata/RuO2_TiO2_Poisson_etching.xtal` hides the bug. Rutile TiO2 has two chemically identical layers per bulk cell, so a single-layer value equals the cell average. There the substrate is one 184 Å slab equal to the half-space. A regression test needs a bulk cell whose layers differ in density, such as the SrTiO3 perovskite.

## Expected behaviour

The cell-average experiment below diagnoses the artificial lower interface.
For a layer-resolved substrate, the proposed solution uses the first complete
pristine SrO/TiO2 repeat as the boundary for both XRR and DWBA. Its Bloch
mode supplies the optical field in each slab, and the product of the incident
and reciprocal exit multipliers sums the bulk DWBA contrast to infinite depth.
Moving one whole repeat between the explicit stack and the periodic bulk must
preserve both complex amplitudes at a fixed ambient phase origin.
See [the periodic-bulk derivation](DWBA/chapters/06_periodic_bulk.tex) in the
[DWBA design note, Chapter 5](DWBA/dwba_bulk_specular_math.pdf#nameddest=chapter.5).

### Homogeneous-reference diagnostic

- **Half-space:** the substrate half-space carries the bulk unit-cell average, `homogeneous_bulk_profile(uc_bulk)`.
- **Bulk below the interface:** either the layered bulk block is replaced by the same average, or the layer-resolved region must not end in an abrupt edge.
- **Test:** the optical profile, averaged with the 3 Å Gaussian of `test_strained_interfaces_match_zdensity`, should also match `zDensity_G` at the lower end of the stack.

**Suggested regression check.** For a perovskite bulk (SrO/TiO2), compare XRR with full specular DWBA for $L \lesssim 0.2$. The ratio should vary slowly with $L$, without fringes of period $c/D_\mathrm{stack}$.

## Measurements

**Setup.** Start models 0102 and 0100, finite LaNiO3 dissolution `FiniteFilmBoundary(films=("LaNiO3",))`, s polarization, 20 keV. The unedited rebuild reproduces orGUI XRR exactly.

**Results.** Values are rms of $|\ln(R_\mathrm{XRR}/R_\mathrm{DWBA})|$:

| Model, $L$ range | orGUI as is | Half-space = cell average | Plus finite STO block cell-averaged |
|---|---|---|---|
| 0102, 0.02–0.20 | 0.160 | 0.120 | 0.129 |
| 0102, 0.20–0.50 | 0.453 | 0.394 | 0.323 |
| 0100, 0.02–0.20 | 0.604 | 0.442 | 0.460 |
| 0100, 0.20–0.50 | 0.765 | 0.440 | 0.476 |

**Density cross-check.** The atomic `zDensity_G` and the optical profile were compared with the 3 Å Gaussian window, as in the regression test. The film and substrate interior agree. The total $\delta$ inventory agrees to 0.03 % (0102) and 0.08 % (0100). Two smaller deviations remain, probably separate issues:

- **Interface offset.** At the STO/LaNiO3 interface the optical density rises about 1.5 Å too early, about +7 % of the peak, in every model tested.
- **Surface deficit.** At the film surface of model 0102 the optical density is about −10 % of the peak.

**Legacy terminations: user input, not this bug.** Legacy terminations without plane metadata (the legacy air fit 0016, warning "Legacy termination ... uses a single termination plane") put up to 65 % of the peak density in the wrong place at the surface.

## Reproduction

**Location of the scripts.** They live in the beamtime project, currently mounted at `F:\fuchs-4355-a`. The drive letter can change, and all paths inside the project are relative. Run them from `F:\fuchs-4355-a\processed\LaNiO3` with `C:\Users\timof\miniforge3\python.exe`.

| Script | Purpose |
|---|---|
| `CTR\DWBA_validation\substrate_fix_test.py` | **Main reproducer.** Rebuilds the stack, edits the half-space and the finite STO block, recomputes $R$ with `StratifiedProfile.reflection_amplitude`, compares with DWBA, and writes `CTR\DWBA_validation\plots\substrate_halfspace_test.png`. About 1 min. |
| `CTR\fits_manual\xrr_vs_dwba_air.py 0102` (or `0100`) | XRR versus DWBA reflectivity over $L = 0.02$–1.2, with the air 00L data overlaid. |
| `CTR\fits_manual\zdensity_vs_optical_air.py 0102` (or `0100`) | Atomic `zDensity_G` versus the optical profile, in 3 Å Gaussian windows and structural-layer bins. Several minutes. |

- **Start models:** `CTR\settings\master\0102.xtal` and `0100.xtal`. Both use current terminations with `optical_plane` metadata.
- **Model setup:** `CTR\fits\master\lno_model.py`, `prepare()`, sets the reference cell (a = 3.905 Å) and the attenuation.
- **Write-up and plots:** `CTR\DWBA_validation\README.md`, with all figures in `CTR\DWBA_validation\plots\`.

**Minimal inline check** (prints the step):

```python
import sys, numpy as np
sys.path.insert(0, r"F:\fuchs-4355-a\processed\LaNiO3\CTR\fits\master")
import lno_model as lno
from orgui.datautils.xrayutils.CTRcalc import SXRDCrystal
from orgui.datautils.xrayutils.CTRfilm import FiniteFilmBoundary
from orgui.datautils.xrayutils.CTRoptics import homogeneous_bulk_profile

x = SXRDCrystal.fromFile(r"F:\fuchs-4355-a\processed\LaNiO3\CTR\settings\master\0102.xtal")
lno.prepare(x)
x["LaNiO3_surface"].boundary = FiniteFilmBoundary(films=("LaNiO3",))
x.apply_stacking()
p = x.dwba.profile.stratified_optical_profile()
v, b = np.asarray(p.values), np.asarray(p.boundaries)
print("half-space (delta, beta):", v[0, 1:])
print("bulk average           :", homogeneous_bulk_profile(x.uc_bulk).values[0, 1:])
print("lowest boundary z (A)  :", b[0], " first slabs delta:", v[1:5, 1])
```

In the original build, the half-space took the SrO slab value and the explicit SrO/TiO2 block ended at −233 Å. In the periodic implementation, inspect `p.periodic_layers`. Rows 1 through that index span one complete optical repeat. Row 0 supplies the basis for expressing the boundary field. The outgoing Bloch mode supplies the load.

## Validation on the reported models

Both scans used the same 20 keV model settings, s polarization and 1,401 equally spaced points from 0.02 to 1.16 STO r.l.u. In the reported fringe region, $0.05<L<0.30$, we subtracted a cubic trend from the natural logarithm of reflectivity, applied a Hann window, and integrated the one-sided spectral power from 55 to 115 cycles/r.l.u. The table gives the square root of this power, normalized by the window energy. It includes physical film fringes within the band.

| Model | XRR baseline | XRR periodic | DWBA baseline | DWBA periodic |
| --- | ---: | ---: | ---: | ---: |
| 0100 | 0.43234 | 0.05693 | 0.06297 | 0.06294 |
| 0102 | 0.12583 | 0.00598 | 0.00494 | 0.00492 |

![Low-angle XRR and DWBA before and after periodic substrate matching](DWBA/periodic_bulk_validation.png)

Extending the explicit crystal by several complete periods changed complex XRR amplitudes by at most $2.0\times10^{-12}$ and DWBA intensities by less than $1.0\times10^{-9}$ relative over either full scan. The regression suite also compares complex s and p reflection with an independent 600-bilayer Parratt recursion and checks the individual atomic and planar-reference amplitudes when the matching plane moves, on and off specular.

### First substrate Bragg peak

A second scan resolves the peak with a spacing of 0.00002 r.l.u. from 0.999 to 1.001. At the sampled maximum, $L=1.00038$, the periodic optical reflectivities are 0.3453 and 0.3446 for 0100 and 0102. The corresponding first-order DWBA reflectivities are 1.1091 and 1.1071. The correction amplitude has magnitude about 1.06 in each case, compared with about 0.59 for the unperturbed field. A first-order intensity can exceed unity when the correction is this large. Quantitative peak heights in this interval are outside the verified DWBA range.

Moving the matching plane deeper changed the fine-scan reflectivities by less than one part in ten billion. As an independent sign and normalization check, scaling the entire optical contrast by $1\pm10^{-6}$ gives a central-difference derivative of the exact optical amplitude. At the peak the DWBA planar-reference term reproduces this derivative within 0.0012% for both models.

### Performance

The baseline at `556fa39` and periodic builds used the same MSVC release configuration. The scans used 257 angles, one CTR thread and the same CPU core. Each entry is the median of five alternating measurements after warm-up. The XRR measurement averages twelve reflection calls per sample. Prepared DWBA reuses the fields. Full DWBA includes preparation.

| Model | Build | XRR (ms) | Prepared DWBA (ms) | Full DWBA (ms) |
| --- | --- | ---: | ---: | ---: |
| 0100 | Baseline | 4.87 | 994 | 5,503 |
| 0100 | Periodic | 2.58 | 1,114 | 4,432 |
| 0102 | Baseline | 4.15 | 366 | 2,246 |
| 0102 | Periodic | 2.24 | 334 | 1,917 |

The five-sample prepared DWBA wall time for 0100 increased by 12%. A separate prepared-only run used nine alternating samples of two calls each to isolate CPU cost. For 0100, median wall time fell from 953 to 900 ms, process CPU time from 750 to 719 ms, and native kernel CPU time from 211 to 180 ms. For 0102 the corresponding values fell from 425 to 359 ms, 313 to 281 ms and 94 to 70 ms. The prepared wall-time increase did not reproduce in isolation.
