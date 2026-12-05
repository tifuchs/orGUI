# Water above a CTR-derived film in low-angle XRR

## Scope

The orGUI optical fit freezes the crystalline reference from a CTR model, edits the depth-dependent optical constants, and evaluates specular reflectivity for each proposal. These findings describe branch `codex/optical-profile-xrr-fit` at `0fe28e3`, before the wet-film fixes. The tests use local glancing angles inside the incident medium. Water is the semi-infinite incident medium in the wet examples. An external cell window and the beam path through the cell would require additional geometry.

## What the existing solvers reproduce

| Configuration | Observation before the fixes |
| --- | --- |
| Dry absorbing interface, bilayer and RuO₂/TiO₂ | On identical slabs the largest absolute difference in reflectivity was 7.75 × 10⁻¹¹ against Refl1D for s polarization and tmm for s and p. |
| Independent smooth cap | On 44 measured points at 20 keV (L = 0.015–0.119), a 0.5 Å target grid differed from an independent 0.015625 Å reference by at most 0.00895 measurement standard deviations for an 8 Å cap with 2 Å rms interface width. With 5% film densification and 4 Å mean growth with 1 Å rms variation, the maximum was 0.01986 standard deviations. Error for combined growth rose slightly at 0.25 Å before decreasing on finer grids. |
| Flat RuO₂ film with separate sharp-reference water | The fast fit agreed with the Refl1D matrix kernel within 7.2 × 10⁻¹² in absolute s-polarized reflectivity, including a 4 Å extension. Both solvers used the same exported stack, including the fixed water onset. |
| Water attached to the rough RuO₂ film | The underlying DWBA sharp-reference optical intensity agreed with Refl1D within 4.2 × 10⁻¹² across eight angles from 0.04° to 0.32° at 20 keV. At 0.12°, dry optical reflectivity was 0.41215 and layered-water optical reflectivity was 0.11676. |

The dry benchmark yielded about a 27-fold speedup versus rebuilding the atomistic baseline for each trial. The 0.5 Å setting is a target for edited regions. The renderer preserves physical interfaces and averages the smooth density through each finite slab. These numerical checks establish propagation and discretization accuracy for the tested profiles. The domain of validity of the optical-only approximation is a separate comparison with the full DWBA intensity. On the shipped dry example the first measured point already exceeded the previously tested 0.25-standard-deviation criterion. XRR alone does not uniquely identify the chemical or crystalline origin of excess density.

## Wet-film implementation findings

1. **Attached sharp water fails during setup.** The rough surface owns the water record. Film-inventory assembly selects records by component name, then sends that water record into the solid-atom composition routine. Its one-dimensional water-parameter array raises an indexing error. This reproduces for both the step and layered water families with a sharp optical reference.
2. **Continuous optical references fail during setup.** The fast snapshot explicitly rejects finite-width tanh and erf water references. Ordinary step water defaults to a tanh optical reference. DWBA already has an analytic s-polarized tanh reference and a numerical continuous erf reference. A layered physical density can use a sharp optical reference, with the remaining molecular contrast entering the DWBA perturbation. The crystal's sampled specular convenience method and the DWBA optical reference can therefore produce different predictions.
3. **Solid growth leaves the frozen water onset behind.** Agreement between two solvers on this stack verifies propagation only. A compact layer growing into liquid displaces the water from the volume it occupies. In bulk water the incremental optical contrast is the newly occupied volume fraction times the solid–water contrast. The nonnegative constraint belongs to added solid inventory. Densification at fixed thickness has a different effect from outward growth.
4. **The choice of transmitted wave in an absorbing incident medium needs an independent check.** In the synthetic flat-film fixture the incident water absorbs more strongly than the substrate. At 0.04°, orGUI returned R = 14.1014 and the Refl1D matrix kernel returned 0.07109. The discrepancy increased across the scan. Refl1D was evaluated with a complex incident normal wavevector and signed optical contrasts relative to the water. A correct change must account for the incident-angle and radiation conventions, including the evanescent regime. Clipping an intensity would hide the disagreement.
5. **Geometry and domain assumptions matter.** The fast equal-angle 00L path uses the incident-medium wave number. The fitter rejects externally supplied wet-cell Vlieg angles without a cell-refraction mapping. Shared-reference finite-height terrace ensembles with water also have a distinct explicit restriction. Keep these boundaries visible when reporting coverage.

## Implementation and verification

The repaired snapshot distinguishes water records from solid atoms. It keeps the bulk water, the placement and probability of each liquid column, and its optical and electron-density profiles. The fit holds the liquid discretization fixed during optimization. The default target for smooth water is 0.25 Å, independent of the 0.5 Å target for solid edits.

At fixed film thickness, an increase in solid density leaves water in place. Outward growth translates water attached to the growing film by the local added thickness. A separately positioned liquid is displaced where the added solid occupies volume. A cap can specify its occupied volume fraction directly. When the cap uses a named material, its electron density and the full material density supply the default fraction. These rules distinguish fitted solid inventory from the signed change in solvent.

The slab and continuous Maxwell solvers now continue the outgoing transmitted wave from the real tangential-wavevector solution. In the lower-absorption synthetic substrate fixture, the revised s-polarized result at 0.04° is 0.0710911. The Refl1D comparison covers all eight original angles. Separate Fresnel tests check inward propagation and evanescent decay for both s and p polarization.

The following comparison uses the 44 low-L measurement coordinates and their reported uncertainties on the RuO₂/TiO₂ example. Each entry is the largest absolute difference between the frozen s-polarized reflectivity and the native water optical reference divided by the uncertainty at that point. It measures the water discretization and reference choice with the crystal held fixed.

| Water grid target | Sharp reference | Tanh reference | Erf reference |
| --- | ---: | ---: | ---: |
| 0.5 Å | 0 | 0.0462 σ | 0.0161 σ |
| 0.25 Å | 0 | 0.00804 σ | 0.00486 σ |
| 0.125 Å | 0 | 0.00251 σ | 0.00169 σ |
| 0.0625 Å | 0 | 0.000671 σ | 0.000633 σ |

The native tanh reference composes analytic s-polarized interface solutions. The frozen model samples a depth profile that combines the water onset with the solid steps. Overlapping or coincident transitions can lead to a model-dependent difference even on a converged grid. The full DWBA window check compares the chosen optical range with the native scattering model. Polarization, incident-medium angle conventions and the availability of a state-specific water reference still apply.

Two additional regressions emerged during implementation. A cap can have the same refractive index as water and still remove a localized molecular scattering contribution. The full DWBA check now applies the cap coverage to that contribution at its physical depth. It handles narrow layers and zero-width sheets at cap edges. It retains the native approximation of evaluating molecular scattering with the wavevectors on the water side of the local onset. In absorbing liquid, a vanishing mean extension with large rms roughness can also produce a very distant numerical tail. The optical solver drops upper padding indistinguishable from the incident liquid at floating-point precision. The inventory grid retains the added material.

In a local eight-angle benchmark, changing the film extension from 3 to 5 Å with 1 Å rms roughness took about 5 ms per tanh proposal and 24–28 ms per erf proposal. The initial wet implementation took approximately 29 ms and 973 ms respectively on the same benchmark. This compares two implementations of the water update. A deterministic regression test also checks the number of expensive grid evaluations so elapsed-time noise cannot conceal a return to evaluating every water jump on the entire grid.

## Reproduction

The wet models are in `examples/CTR`. The dry reference and performance benchmark uses `benchmarks/benchmark_optical_profile_fit.py`. The regression suite covers the water snapshot, material displacement, low-angle optical validation and the absorbing-ambient Fresnel comparison in `orgui/datautils/xrayutils/test`. The sharp-water numerical oracle uses the Refl1D 1.0.1 Abelès matrix kernel, with a complex incident normal wavevector and signed optical contrasts relative to the liquid. The dry tests also used tmm 0.2.0 for s and p polarizations.

[Refl1D Abelès solver](https://refl1d.readthedocs.io/en/stable/api/probe.abeles.html) · [tmm release](https://pypi.org/project/tmm/0.2.0/).
