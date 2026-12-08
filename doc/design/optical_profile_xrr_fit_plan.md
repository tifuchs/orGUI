# Optical-profile XRR refinement after a CTR fit

**Implementation plan · orGUI · 4 December 2026**

Revised against published master `febb43f059debdff0ac629dc1ef5af7be67225f8`. The original review used `66af688`. The proposed API below accounts for the merged domain, terrace, and water changes. This is a source review and implementation plan.

## Deliverable and acceptance

Given a fitted CTR forward model, measured absolute specular reflectivity with uncertainties, and an accepted low-`L` interval, fit a nonnegative excess electron density on top of the frozen, stepwise constant CTR optical reference. Return the fitted reflectivity, the base and total slab profiles, the excess profile, and the excess electrons per unit area. The expensive crystal assembly runs at snapshot time. Repeated parameter proposals operate only on slabs. A separate final DWBA evaluation tests the interval on the fitted model.

Release requires pointwise add-only density, zero-edit reproduction of the existing optical reflectivity, and measured acceleration of the complete optimizer evaluation at the same numerical accuracy. A fitted excess describes material unaccounted for by the chosen CTR model. Attributing that excess to amorphous material requires accounting for crystalline occupancy, coverage, and disorder.

## Public API and example

```python
from scipy.optimize import least_squares
from orgui.datautils.xrayutils import CTRopt
from orgui.datautils.xrayutils.CTRopticalfit import OpticalProfileModel

# Capture the fitted forward model, including its domain/height policy.
optical = OpticalProfileModel.from_model(ctr_fit.model)
film = optical.augment_film(
    "RuO2", density_gain=0.05, extension=4.0, extension_roughness=1.0
)
film.addFitParameter("density_gain", limits=(0.0, 0.30))
film.addFitParameter("extension", limits=(0.0, 20.0))
film.addFitParameter("extension_roughness", limits=(0.0, 8.0))

# low_L_xrr is a CTRCollection selected with the DWBA diagnostic.
fit = CTRopt.CTROptimizer(optical, low_L_xrr, scale_policy={"R": "fixed"})
fit.prepareFit()
result = least_squares(
    fit.weighted_residues, fit.get_parameters(), bounds=fit.get_bounds()
)
fit.flat_prediction(result.x)
fitted = fit.model                         # optimizer owns the fitted copy
profiles = fitted.state_profiles()         # state IDs, weights, baseline and edited slabs
z, rho_extra = fitted.added_electron_density()  # area-weighted, common physical z
electrons_per_area = fitted.added_areal_density()
```

For a conventional layer, start from the same snapshot and register the quantities to vary. Unregistered values remain fixed. Parameter starts and limits here are illustrative.

```python
cap = optical.add_layer(
    "cap", anchor=("RuO2", "top"), offset=0.0,
    thickness=8.0, electron_density=0.25, roughness=2.0, material="RuO2"
)
cap.addFitParameter("thickness", limits=(1.0, 30.0))
cap.addFitParameter("electron_density", limits=(0.0, 0.8))
```

The two modifiers may be used separately or together. Named anchors refer to frozen interfaces. `offset`, `thickness`, `extension`, and widths are in Å. Electron densities are in e/Å³, areal inventories in e/Å², and `density_gain` is dimensionless. Require a unique source for a named film and a defined composition for optical conversion. A string matching a source film in the example inherits its composition. Use the model's energy for all scattering factors.

## Master compatibility and scattering contract

Capture either a coherent `SXRDCrystal` (which can itself declare incoherent domains) or a supported fitted `IncoherentModel` wrapper. `CTROptimizer.model` retains that wrapper. `CTROptimizer.xtal` exposes its underlying crystal. A prospective `from_crystal` convenience may delegate to `from_model` for a bare crystal. Require a supported reduction for every accepted wrapper or fail at construction with the model type and reason.

| Source at snapshot time | Optical-only prediction for one polarization |
|---|---|
| Single planar state | Use the existing slab amplitude and return its squared modulus. |
| Named motif or placement domains | At the same laboratory beams, evaluate each populated joint state and sum its reflected **intensity** with its fitted probability. Preserve linked IDs, independent factors and any explicit joint table through master’s domain plan and selection normalization. |
| Conditional height states with `state_specific` optics | Within each outer domain, solve each terrace stack. Transport its complex amplitude to the common incident/exit phase plane using master’s `_phase_to` convention. With normalized conditional weights `p_j`, aligned amplitudes `a_j` and fitted incoherent fraction `κ`, use `(1−κ) abs(sum_j p_j a_j)² + κ sum_j p_j abs(a_j)²`. Then sum the outer domains’ intensities. |
| Conditional height states with `shared` optics | Build the conditional common optical reference as master does, applying local density edits before taking the reference average. Parratt on that common stack gives the shared optical-only prediction for that outer domain. The full DWBA validation retains the common coherent endpoint and the conditional terrace contrasts in the incoherent endpoint. |

Apply analyzer/polarization weights to the channel intensities and the existing compatible instrumental resolution to the measured observable. Freeze CTR-fitted orientation and height populations, joint IDs, coherence fractions, and poses in this XRR fit. A simultaneous population refit would change identifiability and cache ownership. `state_profiles()` should identify physical states separately from shared solver stacks, including the mapping, populations, and phase origins. The depth profile and areal inventory reported for the sample are physical population-weighted additions even when height amplitudes interfere. Preserve per-state results for inspection.

Master sources for these contracts are `_CTRdomains._DomainPlan.select`, `CTRdwba.DomainDWBAResult`, and `_CTRincoherent_dwba.SurfaceHeightDWBA` (particularly `_evaluate_domains`, `_state_intensities`, and `_evaluate_finite_in_batch`). Implement in this order: single state, named domain mixture, state-specific terrace endpoints, then shared-reference validation including conditional additions. Each enabled path must pass its own zero-edit reference. Continuous references require the explicit discretization decision in stage 1.

## Implementation sequence

### 1. Freeze the optical reference and establish the oracle

- Add the model beside `CTRoptics`. Reuse `StratifiedProfile` and the crystal/DWBA reference assembly. Copy physical boundaries, optical constants, energy, incident and substrate media, and the geometry needed to interpret the measured `00L` rod. For bulk-only input preserve orGUI's homogeneous bulk reference. Capture the same simplification used by the optical oracle.
- During snapshot construction, retain named film contributions, true electron inventory, fully occupied film material, footprint coverage, and any weighted surface-height states. Reuse the tagged records in `DWBAState._atomic_model_snapshot` where available. The stored reference shares run from ambient to substrate, while profile boundaries run from substrate to ambient. Reorder explicitly and check conservation. Signed replacement terms in reference bookkeeping require reconstruction of the physical material contribution before using it for a density gain.
- Freeze state-local boundaries, exposures and component identities from the selected parent and its finite inventories. Retain laboratory-frame vertical translations, coherent copies, conditional probabilities, and both phase origins. Reuse master’s placement checks for planar domains; its kinematic machinery also accepts cases outside the supported DWBA geometry. Deduplicate only after establishing identical edited optics and compatible geometry, and keep the state-to-stack map for phase alignment and weighting. A translated film on a fixed substrate can change specular intensity.
- Keep true electron counts separate from dispersive optical constants. Reuse the source's forward factors and orGUI convention `n = 1 - delta - i*beta`; the existing solver accepts eV and grazing angles in radians. A single energy-dependent delta value is insufficient to recover true electron density for unspecified composition.
- Freeze immutable data without retaining a mutable crystal dependency in trial evaluation. For a source using a continuous optical reference, report that a stepwise reference is required unless an explicit discretization has independently passed the zero-edit test over the fitted range. Preserve master’s shared-field restriction on continuous water. For layered wet cases, retain the placed water on exposed film and exhausted substrate. An add-only edit represents excess on the frozen background; an operation that physically displaces water or a cap requires a separate replacement model.
- **Exit test.** Bare substrate, finite film, and rough/partially covered film reproduce the existing optical calculation, including `s`, `p`, and mixed polarization. Mutating the source crystal after capture leaves the snapshot untouched. An asymmetric film/substrate fixture detects reversed slab order and a top-edge inferred from slab centers.

### 2. Implement both density additions

- **Conventional layer.** Let `a` be the anchored lower edge, `t` the thickness, `A` the plateau density, and Φ the standard normal CDF. Add `A * [Phi((z-a)/sigma) - Phi((z-a-t)/sigma)]`. Use the sharp-box limit at zero width. A common width on both edges gives a nonnegative addition with integral `A*t`, including overlapping transitions. Expose the conventional width as the RMS Gaussian width. [Refl1D layer representation](https://refl1d.readthedocs.io/en/latest/guide/sample.html) · [refnx interface models](https://refnx.readthedocs.io/en/latest/different_roughness.html)
- **Film density gain.** Add `density_gain * frozen_selected_film_contribution` to the inventory and its corresponding optical constants. A partially occupied slab receives the gain only on its film fraction. Apply coverage once.
- **Anchoring across states.** Resolve film anchors on the actual named film in each materialized state. Apply film augmentation only where that film survives. A film-linked cap follows that film's local anchor; an explicitly surface-anchored blanket cap also covers exposed substrate. Reject an unresolvable/ambiguous anchor and distinguish it from known zero film coverage. Weight state contributions once when forming observables and inventories.
- **Film extension.** For each occupied local film top `z_s`, add the augmented film's fully occupied density times `P(H > z-z_s)` above that top, weighted by its footprint fraction. `H` is the local outward growth thickness. This gives a sharp extension for zero roughness and adds exactly `coverage * augmented_film_density * extension` electrons/Å² for a homogeneous film. Keep the bottom interface fixed.
- **Rough extension.** Interpret `extension` and `extension_roughness` as the mean and standard deviation of `H`. A proposed construction is the rectified Gaussian `H = max(0, mu + tau*Z)`, where `Z` is standard normal. At positive mean and width solve the two moment equations once per distinct growth proposal. For (k=mu/tau), the first moment is `tau*phi(k) + mu*Phi(k)`; the second is `(mu²+tau²)*Phi(k) + mu*tau*phi(k)`. It yields an erf outer edge and permits zero-growth patches. At zero mean define the extension as identically zero and its width as inactive; at positive mean and zero width set `H` equal to the mean. Use stable tails and an inventory-based truncation criterion when the width is large relative to the mean. Report roughness as unidentifiable for a zero-growth solution.
- **Render the stack.** Preserve original interface positions and half-spaces, insert any new sharp boundaries exactly, and subdivide smooth regions using slab averages. Control inventory lost at the numerical tail and avoid applying a second roughness correction to an already smoothed edge. Rebuild every proposal from the baseline. Resolve the spatial grid sufficiently for smooth finite-difference residuals; validate finite-difference stability on refining the mesh.
- **Exit tests.** Verify pointwise nonnegativity, exact sharp limits, erf-slab inventory, coverage-weighted extension inventory, roughness moments, substrate isolation, repeated A→B→A predictions, overlapping modifiers, thin layers, and refinement of both mesh and tails. Include growth much smaller than roughness.

### 3. Connect to the existing optimizer

- Use `CTRutil.LinearFitFunctions` on each modifier. Aggregate `fitparnames`, `priors`, `getStartParamAndLimits`, `getInitialParameters`, `setParameters`, and `setFitErrors` in registration order. Keep the frozen crystal outside the parameter vector. Validate physical bounds on direct and fitted values.
- Give `CTROptimizer.prepareFit()` and its prediction dispatch an explicit optical path. Keep shared validation, scale policy, objective weights, uncertainty handling, calculated CTR publication, and `statistics()`. The existing fixed scale is the default for calibrated `R`. Preserve preparation/signature invalidation and optimizer copy ownership. Route crystal-mutating callbacks, displacement constraints, and legacy angle corrections only to compatible types.
- Accept measured specular reflectivity with aligned finite data and positive uncertainties. Reuse measured Vlieg angles or existing scan geometry and verify physical specularity for every point. Preserve the current ambient/external angle convention. For a reduced `00L` file without measured angles, require the matching `CTRScanGeometry` with equal incident and exit angles and check the reconstructed coordinates. Keep master’s priority for measured Vlieg records. Preserve `ctr_id` and point-aligned weights, errors, resolution labels and polarization metadata when applying the low-angle selection. Apply the incident (s/p) fractions and analyzer selection as intensity weights. Isotropic slabs give zero crossed-channel intensity. Preserve absolute `R` through the fit.
- At prepare time, store angle grids, channel weights, and the accepted interval. At each trial, render once per distinct needed optical stack and call `CTRoptics.solve_electric_field(..., boundaries=...).r_S` on each necessary angle grid/channel. Reuse the existing finite-slab solver. Route any supported specular resolution through intensity averaging and evaluate the cutoff with that same resolution. Reject incompatible off-specular resolution settings explicitly. Exercise the non-DWBA cache paths in parameter updates as well as initial prediction. Master’s per-point resolution path is kinematic today. Gate it by capability until its optical prediction and intensity averaging are verified; preserve existing mixed-rod/constraint behavior for current callers.
- **Exit tests.** Recover injected synthetic additions in a well-conditioned fixture; for a thin, correlated cap check the areal inventory. Test measured/generated angles, analyser selection, absolute scale, errors, argument rejection, published best-fit predictions and covariance behavior. Run the existing kinematic and DWBA optimizer suites unchanged.

### 4. Close the loop with DWBA

- Use the existing `00L` diagnostic to identify candidate low-`L` points. Select a contiguous fit range by comparing the fitted model’s full observable (`.reflectivity` for an ensemble) with its optical-only prediction under the same domain/height policy, selection, polarization and resolution. For a single state this reduces to comparing `abs(r0 + rh)**2` with `abs(r0)**2`. Ensemble results expose mixed intensities. The first prepared state is insufficient to construct this comparison. Record an explicit error budget in units of measured reflectivity uncertainty. A proposed starting budget is 0.25 standard deviations per fitted point; inspect the accumulated change in the fit objective for coherent bias. Use the red/orange crossing as a locator in the single-amplitude diagnostic.
- Provide a validation-only entry, e.g. `fitted.validate_dwba(ctr_fit.model, measurements, ...)`. Verify the frozen geometry, poses, selected material, populations and optical policy against the supplied source. Recompute the fields and optical reflection with edited references. Rebin crystalline shares conservatively and preserve their signs and reference frame. In each state-specific calculation the smooth addition enters the physical and reference density equally and its direct contrast cancels. Repeat master’s phase alignment and endpoint mixing.
- For a shared terrace reference, retain master’s shared coherent endpoint and its common-reference subtraction for each terrace amplitude. If added density varies by terrace, include the planar difference `extra_j(z) − extra_common(z)` in that terrace’s residual contrast using the common distorted fields and phase origin. Its weighted mean cancels for the coherent mean; its contribution to the incoherent endpoint can survive. Test both a common blanket addition and a cap tied to a moving terrace. Add edited-stack, placement and extra-contrast identities to field/contrast cache keys wherever they affect the answer.
- Compare the final curves with the same selection rule; report both, the accepted range, and failing points. If the window shrinks, refit on the retained contiguous interval and revalidate. Surface an inconclusive result if the remaining data cannot constrain the model.
- **Single-state tests.** Zero edit recovers both the existing `r_0` and crystalline correction; pure optical addition with zero crystalline contrast yields the edited slab reflectivity. Check a film with nonzero contrast against a small independently assembled field-plus-contrast reference and verify that a change of cap thickness invalidates the correct cached fields. [orGUI extended specular rod diagnostic](https://orgui.readthedocs.io/en/latest/dwba/dwba_diagnostics.html#4.-Extended-specular-(0,0,L)-rod)

### Domain acceptance tests

- Compare the mixed optical prediction against independently materialized plain states at fixed beams. Use unequal populations, coincident and distinct optical stacks, a nonzero vertical shift, linked and independent domain IDs, a conditional selection, and a zero-weight endpoint. A two-film fixture with separated fringe minima must distinguish intensity averaging from solving the population-averaged stack.
- Cross `κ=0`, an interior value, and `κ=1` with `shared` and `state_specific`. Include different reference origins, complete film exhaustion, and a surviving partial-coverage film. Validate shared state-minus-mean additions against independent flat-film fields. Compare both zero-edit and nonzero-edit predictions with the matching reference. Cover the case where forgetting phase transport changes the coherent endpoint.
- Use master’s independent oracles in `test_CTRincoherent_dwba.py` and `test_CTRdissolution.py`, the cap cases in `test_CTRsurface_overlayers.py`, and the optimizer case `test_CTRheight_domain_states.py::test_optimizer_predicts_wet_conditional_reflectivity`. Exercise the real geometry and water placements from `test_CTRwet_orientation_dwba.py` and `test_CTRfinite_terrace_water.py` for supported layered cases. Test rejected continuous reference/tilt configurations at snapshot time. Use `test_CTRmixed_fit.py` for regressions in unrelated optimizer dispatch.

## Performance regression tests

Use the dry finite film obtained by detaching the water from `examples/CTR/RuO2_TiO2_finite_film_water.xtal` and `doc/source/_static/ctr_ruo2_tio2_00l.ctr` for a representative workflow. Record the accepted `L` endpoints and point count once established. Include a synthetic three-medium film to isolate numerical correctness and a finer angle grid to expose scaling. Add 1-, 4-, and 8-state cases using the fixtures/patterns in `benchmarks/benchmark_ctr_domain_components.py`, including orientations sharing optical stacks and terraces with genuinely different thicknesses. Record active domain/height counts and unique optical stacks separately. Keep identical model, grid, modifiers, polarization, resolution, slab accuracy, and proposals in paired comparisons.

| Proposed test | How to run it | Pass condition |
|---|---|---|
| No atomistic work during fitting | In ordinary pytest, complete one snapshot, then instrument the crystal profile builders and DWBA record preparation/evaluation at class level. Exercise optimizer construction, `prepareFit()`, several distinct `weighted_residues(x)` calls, and publication of the best trial. | Zero subsequent domain materializations, crystal copies for individual states, height inventory builds, atomic profile builds, record packs, or native DWBA evaluations. Instrument `_materialize_inc` and finite terrace assembly alongside the counters patterned on `test_CTRincoherent_dwba_performance.py::_work_counts`. Different proposals change predictions and a repeated proposal reproduces the original. Count the deliberate final validation separately. |
| No redundant work per trial | Count slab renders and native field solves for multiple measurements sharing a grid, one selected polarization, and mixed polarization. Include two distinct grids. | At most one slab render per distinct required edited stack per trial, and one vector solve per distinct (stack, geometry/angle grid, polarization) with resolution disabled. A four-orientation fixture with identical optics must reuse solves; distinctly thick terraces must retain the independent state answers. Baseline arrays and their shapes remain unchanged. |
| Numerical accuracy at benchmark settings | Compare single-state zero-edit against the existing crystal optical path and domain zero-edit against independently evaluated and mixed constituent optical references, modified profiles against a slow rebuild-per-trial oracle, and smooth profiles against a converged fine mesh. Compare residual vectors as well as reflectivity. | Same-grid oracle agrees to floating-point tolerance established on the fixture, including an absolute floor at deep minima. Proposed slicing budget is max `abs(R-R_fine)/errorR < 0.1` over fitted points. Set separate tighter inventory tolerances from analytic integrals. Reject timing runs that fail accuracy. |
| Whole-fit trial latency | Add `benchmarks/benchmark_optical_profile_fit.py`. Time public `weighted_residues` including rendering, solver, weighting, and publication. Cover cap, film, and combined cases. Compare to a reference that rebuilds the atomistic baseline on each trial and otherwise executes identical work. | Proposed commissioning target: at least 2× faster on the representative changing-proposal fit. Also report matched-grid full DWBA latency separately as context. Measure its model discrepancy independently. |
| Regression after release | After accepting the feature, retain a known-good build and benchmark manifest. Alternate this build and the candidate in fresh processes on the same host. | Proposed fixed-host gate: flag a median paired evaluation slowdown above 20%; repeat an independent paired run before failing. Ratify the budget using commissioning variance. A change to the mesh must pass the same accuracy gates. |

**Timing protocol.** Follow the alternating fresh-process approach in `benchmarks/benchmark_dwba_c1_paired.py` and thread controls in `benchmarks/benchmark_surface_boundary.py`. Use matched release builds and native library versions, pin numerical thread counts before imports, warm both paths twice, then measure at least seven alternating pairs. Each timed batch must include at least 16 distinct parameter proposals; repeat batches to exceed 250 ms. Keep curve input, proposal order, measurement publication, and output checks equivalent across variants. Keep fixture generation, process startup, I/O, test instrumentation, and comparison outside timed batches. Record cold snapshot/prepare cost, final DWBA validation cost, and one complete fixed-start least-squares fit separately, including evaluation count and final objective.

**Benchmark output.** Save raw paired times, median and spread, point and slab counts, parameter cases, fitted window, largest normalized numerical difference, package revisions, native build identity, CPU, and thread settings in JSON. Report the amortization point in trial evaluations using measured setup cost and per-trial savings. Establish the first passing benchmark as the reference for future regressions. Normal pytest CI enforces deterministic work counts and scientific correctness; enforce elapsed-time gates on the controlled runner. All targets above are proposed. This planning change supplies no measured speedup.

## Handoff and verification order

1. Establish the snapshot oracle, fixtures, and initial rebuild timing. Deliver stages 1 and 2 with focused `test_CTRoptical_fit.py` cases and existing `test_CTRoptical_profile.py` passing.
2. Deliver stage 3 with `test_CTRopt_optical.py`. Run it alongside `test_CTRopt.py` and `test_CTRopt_dwba.py`. Confirm importing and testing the candidate build from the intended worktree or installed wheel.
3. Deliver stage 4 with `test_CTRdwba.py` and the new validation cases. Run the domain acceptance suites above, the full CTR suite and the controlled paired benchmarks with the correct ensemble policy on both sides. Report actual speed, accuracy, and any missed performance targets before calling the feature complete.
4. Add a usage example to the existing CTR fitting workflow and a short entry to the unreleased changelog; regenerate release notes using the repository workflow. The code, tests, benchmarks, and user documentation above belong to the subsequent implementation.
