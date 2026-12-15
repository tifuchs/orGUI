# Epitaxy interface anchor implementation plan

Stages 1–3 are implemented. [Stage 3](#stage-3-fixed-film-termination-and-file-migration)
records the fixed-termination policy, migration and verification results.

### Withdrawn common-origin experiment (2026-11-08)

An uncommitted density investigation translated the independent upper lattice
so its statistical mean coincided with the lower mean. That changed the
established coordinate convention and propagated a translation into the Film
above it. The original signed-atom and upper-anchor tests were then modified
to expect that new geometry; passing those modified tests did not establish
compatibility with the validated stage-2 implementation.

The common-origin experiment is withdrawn. The original geometry tests are
restored without changing their expected positions, and the corresponding
upper-anchor, lower-registration and Film stacking implementation is restored.
The dissolution and overlayer work must preserve this geometry. Any remaining
interface-density concern requires a separate diagnosis against the unchanged
native baseline; density plots alone do not justify moving either lattice.
Experimental scripts and test expectations are archived under the ignored
`output/native_surface_refactor/withdrawn_common_origin` directory. Earlier
claims that this experiment established a correction or invalidated saved fits
are withdrawn.

Restoration validation: the unchanged anchor/registration tests reproduced
21 failures with the experimental code (84 passed). With the committed
interface implementation restored, the combined original geometry, CTR,
substrate-preservation, overlayer and boundary suites passed 328 tests and
81 subtests. Four additional nominal-state DWBA comparisons against the native
crystal passed; local Ruff and whitespace checks passed. A saved-model replay
matched all 170 sampled original total-density values exactly. Its nominal
state matched unchanged native density within 8.9e-16 electrons/Angstrom^3 and
complex amplitude within 2.4e-13 electrons. Complete STO density was identical
at nominal, partial and exhausted states. This restores the baseline; it does
not settle the remaining concern about the initial interface profile.

### Proposed fixed structural reference after history audit (2026-11-08)

Status at proposal: diagnosis and isolated-process prototype only. The
subsequent authorized implementation and validation are recorded below.

The relevant commits on master are:

- `1e54f7d` (2026-07-13), "fix: gap in zDensity": restored full upper
  occupancy because Film already starts above generated interface support.
- `d5fdb3d` (2026-07-28), "anchor film correctly to the bulk at lower end":
  anchored the coupled field to the lower side and propagated its displacement
  into the Film-side width reference.
- `994a616` (2026-07-29), "extend epitaxy interface strain coupling":
  generalized independent/coupled lattices and the explicit offset field.
- `9b1ba8d` (2026-08-26), "classify EpitaxyInterface cells by their own
  occupancy": replaced the mean-index subtraction mask with a CDF threshold.
- `c256ab6` (2026-08-26), "register EpitaxyInterface bulk domains on whole
  unit cells": corrected a layer/cell conversion and rounded the lower anchor.
- `d020372` (2026-10-16), "preserve cyclic epitaxy anchors and lower
  registration": removed skew-dependent lower rounding, used actual source
  subtraction, and corrected cyclic upper-anchor interpolation. The lower
  origin became fixed, while the independent upper origin remained tied to
  the Skellam mean. This combination leaves the present partial-coupling hole.

The August regressions compare neighboring skew values (1e-4 and a selected
structural-layer crossing), partly using absolute density. The October atom
oracle explicitly centers the upper lattice at the statistical mean while
fixing the lower lattice. These establish continuity and consistency with that
formula, not closure of a mixed interface in physical space. Do not restore
the old subtraction masks or rounded lower origin: those have separate known
failures.

The RuO2/TiO2 notebook uses symmetric interfaces. With its actual executable
width of 10 Angstrom, skew -0.8 and coupling 0.16372235324140877, the current
native bulk/interface/Film model has a one-repeat mean density of 0.424273
against bulk TiO2 1.189340 electrons/Angstrom^3. Positive skew yields excess
density instead. No dissolution, DWBA, surface roughness or explicit offset is
needed. A TiO2/TiO2 control falls to 29.1% of its plain-crystal density, while
full coupling reproduces the plain crystal to about 2e-12 electrons/Angstrom^3.

Historical interface-class replays against the current UnitCell evaluator
reproduce the progression: the August whole-cell anchor has a partial-coupling
minimum around 81% of bulk for this fixture; October and HEAD both give 36%.
These replays isolate interface algebra; they are not full historical builds.
Scripts and numerical evidence are under ignored `output/native_surface_refactor`.

Proposed correction:

1. Use the existing lower-stack registry to define structural index zero.
   Anchor both independent cyclic lattice maps at that same index. Interpolate
   real cyclic intervals, preserving nonuniform spacing and explicit transitions.
   At zero coupling, changing skew must not slide either independent lattice.
2. Keep the raw Skellam law, its occupancies and tail policy unchanged. Skew
   then changes which registered structural layers are occupied. Do not align
   two separate statistical means, recenter the law silently, clip densities,
   or refill missing material by changing occupancies.
3. Retain the actual-source signed subtraction and the lower coupled field.
   Correct upper registration consistently in all three coordinates. Check
   oblique repeats explicitly; matching z alone is insufficient.
4. Preserve Film inventory and continuity: if delta is the change from the old
   upper statistical anchor to the fixed-layer anchor (in Angstrom), include
   delta in the Film nominal reference while recomputing the strain displacement
   relative to the new upper lattice. This prevents the new anchor from silently
   adding/removing a Film layer. It does change affected physical upper positions.
5. Keep this correction separate from dissolution. The complete substrate
   generated by the chosen substrate/interface parameters remains invariant
   under changes to unrelated surface-distribution parameters.

An isolated-process prototype using the fixed structural anchor eliminates the
broad RuO2/TiO2 depletion and overlap over skew -0.8/0/+0.8 and coupling
0/0.1637/0.5/1. Identical-material coupling sweeps agree to 1.5e-12 in density
and 4.8e-12 in complex amplitude. This is preliminary evidence, not release
validation. In contrast with the withdrawn common-statistical-mean experiment,
the independent upper registry is fixed at structural index zero, not adjusted
to track a lower-material statistical mean through a different lattice map.

Required validation before implementation can be accepted:

- Add a failing physical closure test against an independently constructed
  plain crystal, with identical materials, zero offset, both skew signs and
  all coupling regimes. Compare raw density, atom coordinates, signed inventory,
  complex F and native DWBA; average-density plots are diagnostic only.
- Preserve original continuity, exact lower-subtraction, cyclic-rotation,
  support-convergence, persistence and overlayer tests. Identify the existing
  upper-mean-anchor expectations individually as the obsolete convention;
  review their replacements against the independent physical reference before
  modifying them. A green suite obtained by copying the new implementation's
  expectations is not sufficient.
- Cover unequal intervals, explicit layer transitions, oblique translations,
  finite registry Films, all domain rotations, nonzero offsets, forward/reverse
  parameter updates and support changes. Check Film counts and inventories.
- Validate native kinematic and DWBA paths, shared/state-specific fields,
  coherent/incoherent mixing and complete-STO preservation during dissolution.
- Recompute RuO2/TiO2 and the actual LaNiO3 density and atom-position diagnostics
  with saved parameters held fixed. Do not silently refit or migrate parameters.
  Explicitly document changed predictions and invalidate stale derived caches.

### Fixed structural reference implemented (2026-11-09)

The authorized correction is implemented in `EpitaxyInterface`. Both
independent lattice maps now register structural index zero to the existing
lower-stack reference. The Film width reference includes the corresponding
translation, preserving generated Film counts and interface occupancies.
The repeat signature invalidates cached domains from the previous convention
without migrating saved parameter values. This is distinct from the withdrawn
experiment: at zero coupling, skew cannot translate either independent lattice.

Before changing production code, the new independent physical checks produced
50 failures and 23 passes (the cache test was excluded). The completed new
suite contains 90 tests, including plain-Film density, complex-amplitude and
native-DWBA comparisons, unequal cyclic layers, oblique repeats, nonzero
offsets and cache rebuilding. Original continuity and lower-subtraction tests
were retained. Three existing expectation sites were deliberately updated:
the cyclic anchor test separates the statistical width reference from the
fixed structural anchor; the signed-atom oracle enumerates the upper lattice
from index zero; and one Film stacking assertion includes the reference shift.
These changes followed the failing independent physical tests, rather than
using a plot or a rewritten oracle alone as evidence.

Validation passed 824 tests and 81 subtests across the focused geometry,
dissolution, substrate-preservation, overlayer, native-DWBA, optical-profile,
multilayer and coherent/incoherent suites. Ruff on all of
`orgui/datautils/xrayutils` and whitespace checks passed. Existing NumPy/spglib
deprecation warnings remain unrelated to this change. The Sphinx HTML build
succeeded with four warnings in unchanged DWBA/geometry text, notebook toctree
membership and an older release-note link; no warning points to the new topic
text. Importing the documentation also emitted the environment's pyFAI
strided-array diagnostic.

At unchanged saved LaNiO3 parameters, complete lower/reference domain arrays
are bitwise unchanged, upper occupancies are unchanged, and the generated Film
count remains 22. The complete STO density changes by at most 8.0e-14
electrons/Angstrom^3 from summation roundoff. The corrected upper geometry
removes the broad interface depletion in both the LaNiO3 model and the skewed,
partially coupled RuO2/TiO2 control. No density clipping or tail-policy changes
are used. The LaNiO3 mean front changes from 52.519410 to 45.480294 Angstrom;
affected scattering predictions therefore change and require reassessment.
No fit was rerun and the source model files were not modified.

Numerical records and the before/after plot are in ignored
`output/native_surface_refactor/fixed_reference_real_model_inventory.json`,
`fixed_reference_corrected_density_audit.json` and
`corrected_interface_density_comparison.png`. Raw native density is shown
separately from the explicitly labeled one-repeat averages used to make the
broad depletion visible.

### Full CTR and notebook validation (2026-11-09)

All 38 `test_CTR*.py` modules passed: 1,548 tests and 193 subtests in
265.21 seconds. Three optional optimizer/trace tests skipped because `arviz`
is not installed. The separate scattering-factor cache suite passed all three
tests. No production code or test expectations were changed in this validation
round. Ruff on the scientific core and the documentation figure generator
passed.

The strain-coupling notebook in `examples/CTR` was executed in full, including
its five-value coupling sweep and both five-value offset sweeps. The worktree
version uses a 30 Angstrom interface and has no stored outputs; the edited
notebook in the main checkout uses 10 Angstrom while retaining a 3 nm title.
Both versions were executed as copies, replacing only the widget plotting
backend with inline output and adding result-capture cells. The original
notebooks, parameters and stored figures were not overwritten.

For each width, a separate process replayed HEAD's pre-correction
`EpitaxyInterface` class using the same native evaluators. All 15 cases per
width have bitwise-identical sampled CTR magnitudes and native densities with
the corrected class. These symmetric, zero-skew examples are unchanged by
the fixed-reference correction. This is an isolated interface comparison,
not a full historical environment replay, and does not establish pixel-level
identity to older saved notebook images.

The documentation PNG generator exposed a separate pre-existing omission:
its manual lower-density sum included `bottom_layers` but not the exact
signed source-subtraction `_reference_layers`. The uncorrected generator
differed from native density by up to 6.684334 electrons/Angstrom^3 in the
checked zero-offset, half-coupling case. Including the reference layers fixes
that component sum. All nine coupling/offset cases then agree with native
`zDensity_G` to floating-point roundoff. The pre-correction and corrected
interface classes already produced bitwise-identical arrays in that script;
the generator error therefore predates the fixed-reference change.

Executed notebook copies, numerical arrays, original embedded images and
separately regenerated documentation figures are under ignored
`output/native_surface_refactor/notebook_validation`; `validation_summary.json`
records the comparisons. Full pytest results are in
`output/native_surface_refactor/all_ctr_nov09.log` and `.xml`. The checked-in
documentation PNG was preserved; regenerated output is not pixel-identical
to that historical raster.

After replay onto master `301974e`, the full CTR/cache run passed 1,557 tests
and 193 subtests, skipped three optional ArviZ tests, and exposed one stale
optical snapshot assertion. An isolated replay of master's interface class
reproduced the same failure and a bitwise-identical optical array: master's
empty-bookkeeping removal had changed its row count. The test now locates
the existing expected physical coordinate explicitly and checks that the old
zero-weight z=10 row is absent. Its physical density and complex-amplitude
expectations remain unchanged; no production calculation was modified for
this compatibility adjustment. The rerun of CTR calculation, optical-position
and fixed-reference suites passed 260 tests and 81 subtests; Ruff passed.

## Original staged implementation record

Assessment date: 2026-10-16.
Assessed revision: `2f7b1b63df79a988f7b80791b503e1fb7b49551a`.
The remote was fetched during assessment; local `master` and `origin/master`
matched at that revision. Existing unrelated working-tree edits must be preserved.

Implement the two discontinuities in separate stages. Stage 1 corrects the
upper-material anchor reconstructed from cyclic layer domains. Stage 2 removes
parameter-dependent jumps in lower-bulk registration while preserving exact
subtraction of the material already supplied by the underlying crystal.
Stage 2 builds on Stage 1, but each stage needs its own reproducer, numerical
comparison, tests, and release-note entry. Passing Stage 1 does not establish
continuity at lower-bulk registration thresholds.

## Stage 1 implementation decisions (historical stage boundary)

The production correction uses a private `_ideal_top_anchor` method in
`CTRfilm.py`. Interior intervals are half-open. The exact final support endpoint
is valid and uses the last interval with fraction one; nonfinite and
out-of-support coordinates are rejected. Upper intervals must be finite and
positive within one repeat. No public parameters or persistence fields changed.

Film W retains its existing nominal average-spacing convention. Stage 1 does
not redefine it as an exact height or invert the unequal-spacing boundary map.
The lower-bulk anchor, subtraction mask, and lower domains remain unchanged.
The remaining Stage 2 threshold issue is explicitly documented in the topic
guide and changelog.

Maintained regressions live in `test_CTRinterface_anchors.py`. They cover
zero-skew layer counts and density/complex-F convergence; cyclic and unequal
interval geometry; affine endpoints and invalid support; coupling, mismatch,
and offset; relabelling and explicit transitions; construction history and
copies; unchanged signed lower domains; upper site accounting under support
extension; and text geometry plus HDF5 companion fit-setting roundtrips.
Historical source-0035 replay remains unverified; synthetic odd/even registry
stacks provide the maintained fixtures.

Validation on 2026-10-16:

- Before the correction, the new zero-skew tests failed for reversed-order
  widths 17, 18, and 32; the corresponding default-order tests passed.
- All 40 new regression cases pass. For nominal widths 17, 18, and 32, the
  corrected reversed-order counts are 11, 12, and 26 at all three skew signs
  (negative, zero, and positive). The one-repeat height loss is gone.
- The combined anchor, CTR calculation, Film, optical-profile, DWBA, and DWBA
  optimizer suites pass: 308 tests and 99 subtests. The run used a freshly built
  CPython 3.14 native CTR extension selected explicitly in the test process;
  no installed binary was replaced. The default local extension discovery
  encountered incompatible pre-existing build artifacts before this selection.
- `ruff check orgui` and `git diff --check` pass. Existing NumPy deprecation
  warnings in `CTRplotutil.py` remain outside this change.
- Release notes were regenerated. A scoped Sphinx build of the changed CTR
  guide and release notes succeeds, with six warnings from omitted surrounding
  documents/toctrees and one existing release-note reference warning. The full
  site build remains unverified because importing the unrelated GUI API crashes
  in `pyFAI.units.ne_equation` with Windows exception `0xc06d007f`.

Detailed local validation logs are in `tmp/epitaxy_stage1_native_tests.txt` and
`tmp/epitaxy_stage1_scoped_sphinx.txt`. The Stage 2 lower-registration threshold
was unresolved at that stage and was not included in its completion claim.

## Stage 2 implementation decisions and evidence

The lower cycle origin is derived from the underlying stack, independently of
skew. With absolute origin `R`, first support index `j0`, lower repeat `a_b`, and
`N` layers, the lower support starts at `R + j0*a_b/N`. Equivalently the local
anchor subtracted from generated domains is `-j0*a_b/N - (R - below_H)`.
The coupled field starts at this same support boundary. Its accumulated
displacement propagates to the Film-side nominal origin as before.

Direct bulk includes native repeat zero in `F_bulk`. Its reference is the next
occurrence of the requested lower-cycle layer above that native termination;
assuming all bulk cells already end at zero would leave a duplicated native
cell in synthetic and user-defined positive-origin cells. Above a finite Film,
the actual upper boundary and next cyclic layer define the reference. An explicit
transition to another starting layer adds its forward phase offset, preserving
the lower lattice under nonuniform intervals. Layer renaming does not change
native geometry. Standalone interfaces without crystal context use a sharp
lower lattice at negative structural indices relative to the supplied height.

`SXRDCrystal.apply_stacking` binds preceding components and their weights before
generating each interface. This derived context is rebuilt on stacking and is
not added to persistence formats. Subtraction copies actual source atom rows,
domain matrices, and occupancies inside the half-open ideal lower support
window, including both bulk and finite registry Film when they overlap it.
It no longer uses `P_top >= 0.5`. Equal-material source corrections are merged
into their lower addition record; other source corrections have separate
records included in amplitudes, density, optical profiles, and DWBA. Energy and
reference-frame changes invalidate these derived copies.

The support window covers the union of statistical support and the fixed sharp
boundary. Large positive/negative skew otherwise leaves a fully occupied gap
or an unremoved part of bulk. `fixed_ucs` is rounded outward to complete cycles
and expanded to include the sharp boundary when needed. Its stored parameter
value is not rewritten. Film W retains the Stage 1 nominal average-spacing
meaning, including the existing integer count quantization.

The finite replacement uses the existing unattenuated surface-component
convention; the infinite bulk attenuation convention is unchanged. The
independent amplitude oracle compares the finite signed correction, so the
common deep bulk cancels without comparing an arbitrary slab to an attenuated
infinite sum. Tail convergence assumes the lower template and the actual deep
lower stack describe the same material and registry. In particular, a Film
whose native first layer is at 0.1 but is placed at absolute zero must be
paired with a correspondingly registered bulk in a tail-convergence fixture.
Otherwise varying support changes the physical amount of replaced material.

Validation on 2026-10-16:

- Six initial regressions failed before editing the implementation: both
  `S = +/-2/3` thresholds with coupling 0, 0.4, and 1.
- In the three-layer width-0.5, Film-W-32.25 reproducer, the old positive
  threshold produced a 6.58069633 Angstrom height jump and about 77.63 electrons
  of complex-amplitude change. At `2/3 +/-1e-8`, the corrected Film has 16 layers
  on both sides and no physical-height jump. Maximum complex-F and density
  differences are 3.31e-7 electrons and 3.04e-8 electrons/Angstrom^3. They decrease
  proportionally to epsilon from 1e-4 through 1e-10; nominal-origin displacement
  is continuous too (9.87e-8 Angstrom across the 1e-8 pair).
- Explicit signed atom coordinates and occupancies match a separately
  enumerated finite bulk/registry replacement. Complex amplitudes agree within
  1e-9 electrons across the sampled rods. Cases include unequal intervals,
  nonzero native origins, explicit transitions, coupling 0/0.4/1, mismatch,
  offset, and two registry Film thicknesses.
- All reachable nearest-repeat ties for width 1 in two-, three-, and four-layer
  cycles are covered in every rotation, including exact ties, reverse updates,
  and copies. Additional tests cover CDF=0.5, support changes, large skew,
  differing cycle labels, energy refresh, and text/HDF5 persistence at a
  lower-reference threshold. DWBA checks both merged and separate source
  correction records.
- The final combined native run passes 374 tests and 99 subtests, including
  63 Stage 2 registration cases and the Stage 1 suite. Existing NumPy
  deprecation warnings remain unchanged. `ruff check orgui` and
  `git diff --check` pass. The scoped Sphinx build succeeds with the same
  seven scoped/existing warnings as Stage 1. Logs are in
  `tmp/epitaxy_stage2_native_tests.txt` and
  `tmp/epitaxy_stage2_scoped_sphinx.txt`.

Historical source-0035 replay remains unavailable. The full Sphinx build still
has the unrelated GUI/pyFAI import crash described under Stage 1; the changed
guide and generated release notes are validated with the scoped build.

## Evidence and limits

The proposal's original `ruo2_model` loader and source-0035 historical models
were not replayed. Assessment used synthetic two-layer Si/C cells with matched
normal repeats of 6.58069633 Angstrom, Skellam width 0.15, coupling 1, offset 0,
and a sharp Poisson surface. Reversing the bulk registry with
`translate_layered([0, 0, -1])` produces interface order `[2, 1]` through native
stacking. Only interface `S` is registered as a fit parameter; Film `basis` and
`basis_0` both hold the requested width.

| Nominal Film width in layers | Current generated layers at negative/positive skew | Candidate generated layers at negative/zero/positive skew |
| --- | --- | --- |
| 17 | 12 / 10 | 11 / 11 / 11 |
| 18 | 13 / 11 | 12 / 12 / 12 |
| 32 | 27 / 25 | 26 / 26 / 26 |

For skew +/-1e-8, the original reversed stack loses 6.58069633 Angstrom of
surface height. An in-memory application of the proposed upper-anchor formula
removes that jump. Across three sampled rods, the maximum complex-amplitude
sign-pair difference decreases from approximately 1.41e-4 electrons at skew
+/-1e-4 to 1.41e-8 electrons at +/-1e-8, then approaches floating-point error.
The sampled default-order prediction is unchanged.

The prototype passed 156 comparisons against cumulative boundary interpolation,
including rotated and relabelled two- and three-layer cycles, unequal spacings,
and nonzero native origins. Twelve coupling/lattice/offset zero-crossing
combinations and odd/even registry construction-history checks passed. With the
candidate active, `test_CTRcalc.py` and `test_CTRfilm.py` reported 151 passed,
5 skipped, and 99 passing subtests. These are feasibility results, not complete
material-accounting or persistence validation.

A distinct failure remains with a uniform three-layer cycle, the same repeat,
interface width 0.5, Film width 32.25, coupling 1, and offset 0:

| Quantity | S = 2/3 - 1e-8 | S = 2/3 + 1e-8 |
| --- | --- | --- |
| Structural support index range | -9 through 17 | -9 through 17 |
| Generated Film layers | 16 | 16 |
| Lower registration anchor in Angstrom | 19.74208899 | 26.32278532 |
| Film top in Angstrom | 74.5812250733 | 68.0005287433 |

This one-repeat jump survives Stage 1. Identical support indices and Film layer
counts isolate it from support truncation and Film rounding. The maximum
sampled complex-amplitude difference is about 77.63 electrons.

Local assessment artifacts are `tmp/epitaxy_anchor_assessment.py` and
`tmp/epitaxy_anchor_assessment_results.txt`. These are scratch evidence tied to
the assessed pre-fix revision; the script's in-memory source substitution does
not target the corrected implementation. The maintained tests now contain the
required synthetic fixtures and do not import from `tmp`.

## Coordinate contract shared by both stages

| Quantity | Units and meaning |
| --- | --- |
| `loc = mu1 - mu2` | Statistical mean in structural-layer intervals. It is not an absolute height. |
| `unitcells` | Integer structural support indices despite the variable name. |
| `x = loc - unitcells[0]` | Continuous structural interval coordinate from generated support start. |
| `uc.layerpos[layer_id]` | Native fractional normal-repeat coordinate of a layer boundary. |
| Ordered layer spacing | Fractional normal-repeat distance to the next boundary, including cycle wrap. |
| Domain matrix | Affine transform of native fractional coordinates into generated fractional coordinates. |
| `a3_top`, `a3_bottom` | Normal repeat lengths in Angstrom under the existing implementation's geometry convention. |
| `loc_absolute` | Current statistical/stack reference in Angstrom, assigned from the component below. |
| `stacking_loc_absolute` | Film-side nominal width origin in Angstrom, including accumulated displacement and offset. |
| `stacking_height_absolute` | Actual upper support boundary in Angstrom; Film starts here. |
| Film `W` | Requested nominal width in structural layers, not the remaining generated layer count. |

Preserve supported cyclic rotations and explicit `LayerTransition` mappings.
Layer IDs are labels, not numerical coordinates. Relabel coordinates, cycle
order, and transition maps together when testing invariance. A physical change
of termination may change scattering and must not be confused with relabelling.

Preserve the current normal-coordinate convention; do not broaden this work
into a lattice-frame or arbitrary-rotation redesign. Keep the statistical
boundary, Film width origin, and physical support boundary distinct.

## Stage 1 Correct the upper anchor for cyclic layer order

### 1.1 Establish maintained failing regressions

Add focused tests under `orgui/datautils/xrayutils/test/`, preferably a dedicated
`test_CTRinterface_anchors.py` for the new matrix of cases. Reuse existing
fixtures where practical without moving unrelated tests.

1. Reproduce the table above through `SXRDCrystal.setParameters` and
   `apply_stacking`, using both default and reversed orders and widths
   17, 18, and 32. Include zero and sign pairs at 1e-4, 1e-6, 1e-8, 1e-10,
   1e-12, and 1e-14. Do not use numerical collapse at 1e-16 as success.
2. Test the anchor independently of Film rounding. Build monotonically
   unwrapped boundary positions by accumulating physical layer intervals, then
   interpolate that boundary list. Compare against the generated anchor just
   below, at, and above structural-layer and cycle boundaries.
3. Cover all rotations of two- and three-layer cycles, unequal spacing,
   nonzero native origins, arbitrary numeric IDs, and explicit transitions.
4. Exercise native updates in ascending and descending order, fresh models,
   and deep copies. Verify equality at identical parameters and preservation
   of source coordinates, layer metadata, and fixed reference widths.

Record the expected failures before editing the production formula. Keep the
Stage 2 counterexample separately identified; it must not be mistaken for a
Stage 1 acceptance failure or silently converted into a permanent expected result.

### 1.2 Apply the localized geometry correction

In `EpitaxyInterface.createInterfaceCells` in `CTRfilm.py`, reuse the existing
`top_layer_space` computed from the actual unwrapped stacking order:

```python
structural_index = int(np.floor(loc_rescaled))
cycle_index, order_index = divmod(structural_index, n_layers)
fraction = loc_rescaled - structural_index
layer_id = self.layer_order[order_index]
matrix = ideal_top[order_index][cycle_index]
native_z = self.uc_top.layerpos[layer_id]
interval = top_layer_space[order_index]
ideal_top_loc = a3_top * (
    matrix[2, 3] + matrix[2, 2] * (native_z + fraction * interval)
)
```

Use the half-open interval convention: an exact boundary selects the interval
starting there, with fraction zero. Validate that the coordinate is finite,
the selected domain exists, and the ordered intervals are positive and span a
valid cycle. Negative Python indices must not silently select the wrong domain.
If the coordinate reaches the terminal support endpoint, either evaluate the
last interval's upper endpoint explicitly or raise a documented support error;
choose based on which endpoint states the support API legitimately permits.
Do not extrapolate or clamp an invalid support coordinate.

Replace the incorrect comment claiming every `top_layer_offset` is zero.
A small private helper is appropriate if it makes independent anchor testing
clearer; avoid a public API or general domain-generation refactor.

Leave lower-bulk registration and its subtraction domains unchanged in this
stage. Trace the resulting upper anchor through `ideal_upper`, accumulated
strain displacement, `stacking_loc_absolute`, and Film support subtraction.
Do not compensate by changing Film width, skew sign, or stacking order.

### 1.3 Validate ownership and compatibility

For coupling 0, an intermediate value, and 1, check matched and mismatched
normal repeats and zero/nonzero offset. Compare occupied atom positions,
occupancies, density, and complex amplitudes for interface plus remaining Film.
Assert that their adjoining boundaries meet and that changing support length
does not duplicate fully occupied upper layers.

Include odd/even registry Films and both PoissonSurface and explicit UnitCell
terminations. Preserve default-order predictions where the old anchor was
consistent; unequal-spacing and nonzero-origin cases may intentionally change.
Record those changes against the independent geometry oracle rather than
requiring agreement with an incorrect old result.

Review Film's current conversion
`W - n_layers * (below_H - below_loc) / a3` separately from the anchor fix.
It uses average layer spacing. State whether W retains that nominal convention
for unequal-spacing cycles or requires inversion of an ordered boundary map.
Do not silently redefine W in Stage 1. If an additional width correction is
necessary, specify and test it explicitly before claiming unequal-spacing
end-to-end acceptance.

### Stage 1 completion criteria

- The two-layer zero-skew loss is removed at all three requested widths;
  exact zero agrees with the limiting geometry.
- Independent anchor interpolation passes all valid cyclic boundary cases.
- Complex amplitudes and density converge for shrinking sign pairs; finite
  opposite skews are not required to produce identical predictions.
- Fixed-bulk subtraction coordinates remain unchanged by this patch.
- Maintained regressions, existing CTR tests, and applicable persistence checks
  pass; prediction changes and the remaining Stage 2 issue are documented.

## Stage 2 Keep lower-bulk registration fixed across statistical thresholds

### 2.1 Isolate all affected registration boundaries

Start from the Stage 1 implementation and add the three-layer counterexample
above as a failing test. Use Film width 32.25 to stay away from a Film rounding
tie. Include exact S = 2/3, reverse update direction, and fresh construction.

Instrument or expose test diagnostics for `loc`, support bounds, the selected
integer lower anchor, all three absolute boundaries, Film count, and signed
lower-material domains. Identify crossings where
`loc_rescaled / n_layers = integer + 1/2`, including negative means and Python's
ties-to-even behavior at exact values. Choose widths that make each crossing
reachable within the supported skew range; do not test invalid skew values.

Separate fixed-support sweeps from sweeps that change truncated support. Extend
the matrix to rotated cycles, odd/even layer counts, transitions, unequal
spacing, and nonzero native origins. Record which jumps arise from lower-anchor
selection, sharp-subtraction membership, and actual support changes.

### 2.2 Establish the lower-material reference and subtraction rule

The current formula
`round(loc_rescaled / n_layers) * a3_bottom` lets the statistical mean select a
different lower-lattice registration. Replacing it with the continuous upper
anchor would misregister subtraction. Changing `round` to `floor`, introducing
an epsilon, or freezing a cached first anchor would merely move the jump or make
results depend on construction history.

Derive registration from the actual underlying component, its fixed termination,
cyclic state, and explicit transition. Keep that physical reference independent
of skew. Treat movement of the generated support window as an indexing change:
if its first index changes, compensate the local support origin so every
retained unstrained lower-lattice reference site stays fixed. Coupled material
positions may still move continuously as the occupancy-dependent strain changes.

Before choosing replacement arithmetic, write down and test these rules:

1. Which lower atom sites are already supplied by the underlying stack, and
   which generated negative domains remove those exact sites? Verify both a
   direct bulk interface and one following a finite registry Film.
2. How does a support index map to the lower cell's native layer and integer
   repeat under rotated order and explicit transitions?
3. Where is the coupled displacement field anchored, and how does its absolute
   reference remain stable when support is extended or shortened?
4. How do independent upper and lower lattices, explicit offset, and the
   Film-side nominal origin relate to that fixed reference?

Audit `sharp_top = probability_top >= 0.5` and the associated `sharp_bottom`
subtraction mask. A statistical occupancy threshold is not sufficient proof
that an already-counted bulk atom exists at a generated site. Define the mask
from the sharp underlying material's actual occupied sites if the audit shows
the current classification changes that reference. Test mask and anchor changes
together; a continuous reported height alone does not prove correct cancellation.

Use a finite, explicitly enumerated lower stack as an independent oracle.
Enumerate signed atom positions and occupancies, replace only the relevant
interface window, and compare with the assembled component representation.
For amplitudes, either compare differences where common deep bulk cancels or
use the same finite/attenuated bulk convention on both sides. Do not compare an
arbitrary finite slab directly with an infinite undamped bulk sum.

The replacement formula is a Stage 2 derivation deliverable, not a settled
design decision in this plan. If the desired reference cannot be determined
from existing component metadata, specify the smallest necessary internal state
addition and its persistence behavior before implementation. Preserve existing
public parameter meanings wherever possible.

### 2.3 Implement and test the complete registration change

Keep changes centered on `CTRfilm.py`. Modify `CTRstacking.py`, `CTRcalc.py`, or
`CTRuc.py` only if the reference derivation demonstrates missing information.
Do not redesign the whole stacking API as part of this repair.

Validate the independent-lattice endpoint at coupling 0, the coupled endpoint
at 1, and interpolation at intermediate coupling. Check offset accommodation
at both boundaries. Recalculate physical support, accumulated displacement,
and Film-side origin from the same fixed-reference convention on every update.

Compare signed domain sites and occupancies before comparing density and F.
Require exact site registration within numerical tolerance, cancellation of
only the underlying material that is replaced, and no missing or duplicate
occupied layers at the interface/Film join. Include all Stage 1 cases so this
repair cannot reintroduce the cyclic upper-anchor defect.

### Stage 2 completion criteria

- The three-layer S = 2/3 counterexample is continuous, including the exact
  threshold, without changing the requested Film width.
- Other reachable lower-registration thresholds show no finite jump caused
  solely by changing the integer reference or subtraction classification.
- Negative domains remain registered to actual underlying occupied sites;
  the independent signed-material oracle agrees with the assembled stack.
- Support-window changes alter predictions only within a justified truncation
  budget, not by a full repeat or a fully occupied layer.
- Results are independent of update direction, construction history, and copy
  history, with persistence and Stage 1 regressions passing.

## Numerical tolerances and validation sequence

At identical parameters, begin with absolute tolerances of 1e-9 Angstrom for
coordinates and 1e-9 electrons for complex amplitudes, then justify adjustments
from lattice size, atom count, and summation error. Specify density tolerances
separately in electrons per Angstrom cubed. Check real and imaginary amplitudes
or the norm of their difference, not only intensity or amplitude magnitude.

For different finite skews, measure convergence over several epsilon values
above the floating-point floor. Do not require strict monotonic decrease once
roundoff dominates. Isolate legitimate discrete Film count changes from
reference-induced jumps by using fixtures away from count-rounding ties, then
test the intended quantization behavior separately.

Vary tail probability and support independently. Relate omitted occupancy to
an amplitude bound using omitted atom contributions on the sampled rods, and
test density on a fixed absolute-z grid covering both supports. Do not assume
tail probability itself is an absolute tolerance for height or electron count.
For a coupled field, bound or measure any additional error accumulated in the
displacement through truncated tails.

Run checks in this order for each stage:

```powershell
python -m pytest orgui/datautils/xrayutils/test/test_CTRinterface_anchors.py -q
python -m pytest orgui/datautils/xrayutils/test/test_CTRcalc.py orgui/datautils/xrayutils/test/test_CTRfilm.py -q
python -m pytest orgui/datautils/xrayutils/test/test_CTRoptical_profile.py orgui/datautils/xrayutils/test/test_CTRdwba.py orgui/datautils/xrayutils/test/test_CTRopt_dwba.py -q
ruff check orgui/datautils/xrayutils
```

Use the configured scientific Python environment; on the assessed Windows host,
Miniforge's `Library/bin` must be on PATH for NumPy linear algebra. Fix lint
findings introduced by this work without unrelated scientific cleanup. Expand
testing further only when changed dependencies or failures warrant it.

For text and existing HDF5 model/fit persistence, verify layer state, transitions,
`basis_0`, fixed widths, and regenerated predictions after roundtrip. Compare
fresh and restored objects at the same parameters. Historical predictions need
not match a corrected calculation, but saved parameter values must not be
silently rewritten. Replay source-0035 cases if distributable; otherwise retain
equivalent synthetic registry fixtures and state that historical replay remains
unverified.

## Delivery and compatibility

Keep two separately reviewable changes, with suggested commit subjects:

- `fix(phys): reconstruct epitaxy upper anchors in cyclic layer intervals`
- `fix(phys): preserve lower bulk registration across interface skew changes`

Each change should contain its failing-then-passing regression, localized
implementation, before/after numerical evidence, public docstrings, and the
relevant additions to `doc/source/ctr_structure_factors.rst` and `CHANGELOG.md`.
Regenerate `doc/source/release_notes.rst` with
`python doc/generate_release_notes.py`; never edit it manually. Build Sphinx
when the topic/reference documentation is changed.

Document supported cyclic/transition semantics, boundary origins, and Film W
semantics. State that affected geometries, calculated amplitudes, and fitted
parameters can change. Existing saved fits remain historical records; users
should explicitly recompute affected predictions and reassess fits. If final
changes break generated-data or post-processing compatibility, use `!` and a
`BREAKING CHANGE:` footer as required by the repository convention.

Stage 1 may be delivered independently once its criteria pass, with the remaining
lower-registration limitation stated. Do not label the whole proposal complete
until Stage 2 and the shared accounting/persistence checks pass. Record any
remaining unequal-spacing width decision or unavailable historical fixture
explicitly rather than weakening the acceptance tests.

## Stage 3 Fixed film termination and file migration

**Decision (2026-12-14).** Give each eligible interface–Film pair an explicit
integer structural endpoint `K`. Use it for new fixed-termination models.
Keep nominal `Film.W` for legacy replay. Version `.xtal`, `.xpr` and the
companion `.h5` together. The prototype evidence below is followed by
production checks. Migration is explicit and leaves the source intact.

### Why a layer appears at a skew threshold

The 27 failures in the local rutile continuity suite also occurred before
the [fit optimizations](ctr_full_model_fit_performance.md). They reproduce
at zero strain coupling. For a two-layer repeat, `W = 40`, interface width
0.5 repeats and offset 0.03 bulk repeats, `Film.createLayers` gives

| Skew | Remaining width (layers) | Layers added | Film top (Å) |
|---:|---:|---:|---:|
| −0.5000001 | 29.4999999 | 29 | 124.043953 |
| −0.4999999 | 29.5000001 | 30 | 127.219569 |

All 132 upper and 132 lower interface sites stayed in place. Subtracting
the independently calculated outer RuO₂ layer reduced the maximum complex
amplitude difference from 113.904 to 6.85 × 10⁻⁶ electrons. The residual
density difference was 6.99 × 10⁻⁷ e/Å³. Both residuals fell by a factor of
100 when the skew half-step fell from 10⁻⁷ to 10⁻⁹. Preserve the Stage 1
and 2 anchors, strain field and tolerance checks.

### Physical meaning

`K` is the exclusive end of the film in structural layers counted from the
paired interface's local structural zero. It fixes the terminal layer for
a given cycle and registry. Skew may redistribute material between phases.
Physical thickness in Å may vary with spacing and strain, and offset may
move the stack. Derive material inventories from placed cells.

Keep fractional growth and dissolution in the surface model. Mixing
adjacent whole-film terminations with probabilities `1 − p` and `p` gives
partial area coverage of the last layer and adds variance `p(1 − p)` in
layers². `PoissonSurface` already produces this layer-completion oscillation
at `alpha = 0`. Retain its signed mean change, alpha and offset. Avoid a
second roughness contribution and a separate stack for each combination
of film terminations.

### Exact conversion of one legacy state

Restore the selected legacy parameter vector, including any matching fit
companion. Resolve domains and run the legacy stack bottom to top. For
each adjacent `EpitaxyInterface` and `Film` record

- `J`, one past the highest upper structural index in the interface support,
  including zero-weight slots. Use structural indices throughout, even
  when layer labels are sparse or renamed.
- `m`, the number of whole layers actually generated by that Film.
- `W`, its nominal width in layers, `N`, its number of layers per repeat,
  and `c`, its normal repeat length in Å.
- `H = below_H`, the physical support top, and `L = below_loc`, the legacy
  statistical width origin, both in Å.

```text
D = N × ((H − L) / c)
m = int(round(W − D, 0))
K = J + m
```

Prefer the freshly generated `m` to preserve floating-point order and
ties-to-even rounding. At `W = 32.5` and `J = D = 15`, rounding 17.5 gives
18 and hence `K = 33`. Rounding 32.5 directly gives 32.

On each new trial regenerate `J` and place `K − J` whole layers starting
at the current `H`. A longer interface support can take over layers that
Film previously supplied. Keep the existing lateral registry, cyclic layer
order, reference subtraction, offset and strain conventions. For comparison
with the old evaluator, `W_compatible = K − J + D` selects the centre of the
desired rounding interval. Many legacy widths give the same endpoint.

For equal intervals and matching repeats, the Skellam mean in structural
layers is `μ = μ_up − μ_down = (N × interface_width)² × skew`. Use the
profile's own rate handling at skew ±1. Then `D = J − μ`, so the exact
expression in real arithmetic is `K = J + round(W − J + μ)`. With unequal
intervals, the displacement follows the actual fractional boundaries.
For positions (0.1, 0.3, 0.8), width 0.5 repeats and skew 0.24, `μ = 0.54`
traverses 0.54 of a 0.2-repeat interval. The shift is 0.324 nominal layers.
At `W = 32` this gives 32, while `round(W + μ)` gives 33. That shortcut
missed 39 of 198 unequal-spacing cases in a 396-case audit. Use the
generated count for all supported geometries. No iterative solver is needed.

### Multi-film stacks and finite dissolution

Convert each pair in stack order. In the two-film rutile example, legacy
widths (40.25, 36.75) gave means (−2.592, +1.372), support ends (10, 16)
and counts (28, 22). The correct endpoints were (38, 38). Using rounded
widths changed the sampled complex amplitude by up to 184.85 electrons.

- Preserve transition selectors and validate each subsequent interface.
  A three-layer example held `K = 50` and terminal label 307 as `(J, m)`
  changed from (9, 41) to (18, 32) to (15, 35). Reject `J > K`, overlaps
  and incompatible transitions. Check zero remaining layers explicitly.
- Keep strict `from_stack` limited to supported pairs. Exercise terminal
  surfaces through general stacking. Rebuild the finite removal path from
  the actual placed material, preserving protected cells and signed
  references. Recheck front order and exhaustion on every geometry change.
  Neither the removable count nor the minimum state follows from `K` alone.
- In a Poisson dissolution scan with change −38.2 layers, alpha 0.35 and
  offset 0.1 layers, opposite skews crossing ±0.5 switched legacy endpoints
  from (39, 37) to (40, 36). Holding the first pair fixed reduced the worst
  change in mean complex amplitude from 29.99 to at most 7.75 × 10⁻⁶
  electrons at half-step 10⁻⁷ over couplings 0, 0.4 and 1.

### Versioned storage and historical replay

Extend the existing `// CTRModel` text metadata and `/ctr_model_fit` HDF5
group. Keep `// StackPolicy` responsible for stack topology. The v2
v2 contract applies to both text extensions and their optional companion.
Of seven tracked example files examined, six had zero skew and unchanged
integer endpoints. The seventh had a Film directly on bulk. The nonzero
skew cases above are essential for detecting conversion errors.

| Record | Legacy handling | Proposed v2 handling |
|---|---|---|
| `.xtal` and `.xpr` | Unmarked and v1 files retain nominal `Width/layers`. | Write `CTRModel` version 2 and an explicit policy per Film. Store an integer `K` for fixed termination or nominal `W` for legacy mode. Preserve `.xpr` parameter errors where applicable. |
| `.h5` fit companion | Keep the v1 SHA-256 check and legacy unversioned dictionary reader for old models. | Write `/ctr_model_fit` version 2 with model version, matching Film identities and policies, the text digest and fit settings for the converted model. Preserve unrelated groups. |
| Python and restored objects | Existing constructor calls, parameter dictionaries and pickles without policy metadata retain their original meaning. | Require an explicit fixed endpoint in the new API. New model builders can select this policy for eligible pairs. |

1. **Read safely.** Reject unknown versions, duplicate or conflicting
   records, missing endpoints, nonintegral `K` and mismatched companions.
   Current v1 readers reject a v2 header. Use a required, distinct Film
   record so readers that skip comments cannot consume a new endpoint as
   nominal width. Test that failure with an old reader. Never fall back to
   the legacy dictionary path for a v2 companion.
2. **Preview before export.** Show the source vector, Film identities,
   `W`, `J`, `m` and `K` for each domain. Keep unpaired films in legacy mode.
   Flag incompatible domain endpoints, ambiguous pairing and unsupported
   custom components. Preserve the source files for replay.
3. **Separate structure from fitting.** Treat `K` as a discrete choice.
   Keep original `basis_0`, relative or linked parameters, width bounds,
   covariance, errors and chains with the historical fit. Carry forward
   only settings whose meaning survives conversion. Report affected links
   and require a new fit for new uncertainties. A legacy fit reloaded
   from either extension had endpoints (38, 38) at the fitted vector and
   (40, 36) at the starting vector. One fixed pair cannot replay that
   trajectory. Replay it in legacy mode or convert snapshots individually.
4. **Write a matched pair.** Stage new files under a distinct basename,
   bind the companion to the serialized UTF-8 model with SHA-256, reload
   and verify before publishing. Handle interrupted writes and stale
   companions explicitly. Same-stem `.xtal` and `.xpr` currently share a
   single `.h5`. Require distinct stems for independent pairs. Test both
   explicit filenames and basename lookup, including text-only loads.

### Prototype evidence and acceptance criteria

The prototype changed only the generated Film count in an isolated process.
The following checks establish a baseline for production regression tests.

- In a separate API sweep of three stack types, three couplings and four
  skew thresholds, legacy rounding passed 18/36 continuity checks. Fixed
  endpoints at the original 40 and 36 passed 36/36. The worst fine/coarse
  ratio was 0.01000003 for half-steps 10⁻⁷ and 10⁻⁵. The original 27
  failures count construction routes and stop at the first failing threshold.
- Five rutile snapshots matched in geometry, density and complex amplitude.
  All 24 strict two-film snapshots matched in order, heights, transforms,
  occupancies, complex amplitudes and optical profiles, including unequal
  spacings and oblique registry. Finite Poisson and Skellam checks matched
  247 state heights and inventories and 35 sampled state amplitudes,
  including upper-film-only removal and full exhaustion.
- A matched-geometry timing control used 20 warm pairs per stack, one native
  thread and 256 points each on 00L and 10L. Median fixed/legacy time ratios
  for parameter update plus `F` were 1.013, 1.066 and 1.002 for one film,
  two films and two films with a surface. All interquartile ranges included
  1. This used equivalent widths as a proxy. Start with direct integer
  arithmetic in Python and profile the finished implementation before
  considering native changes.

### DWBA and XRR cross-check

At 18 keV the native shared-reference calculation used glancing angles
of 0.8, 1.5, 2.5, 3, 4, 6, 9, 15, 30 and 48 mrad for XRR. DWBA used the
same exit angles on 00L and 10L, with specular incidence on 00L and fixed
6 mrad incidence on 10L. Both s→s and p→p were checked. All 95 arrays
(19 per snapshot) matched exactly after conversion, including sampled
optical profiles, stratified media and
boundaries, complex atomic, reference and contrast amplitudes, total fields,
intensities and flux reflectivities. On the specular points XRR matched
the squared modulus of the unperturbed reflection amplitude. Total DWBA
also includes the contrast contribution.

| Snapshot | Legacy widths → endpoints | Max absolute change in s-XRR if widths were reused as endpoints |
|---|---|---:|
| One film | 40 → 37 | 0.024782 |
| Two films | (40, 38) → (37, 39) | 0.015555 |
| Strict unequal, oblique stack | (50, 51) → (52, 53) | 0.010740 |
| Finite Skellam dissolution | (40, 38) → (37, 39) | 0.018324 |
| Finite Poisson dissolution | (40, 38) → (37, 39) | 0.017669 |

At coupling 0.4, the s-polarized scans across lower skew −0.5 covered one
film, two films and finite Poisson dissolution. All 30 comparisons passed
the original convergence criterion. Reducing the half-step
from 10⁻⁵ to 10⁻⁷ gave a worst fixed-endpoint ratio of 0.01007. The
largest absolute changes at the smaller step were

| Observable | Legacy | Fixed |
|---|---:|---:|
| XRR | 8.905 × 10⁻³ | 2.27 × 10⁻⁹ |
| Complex DWBA `F_h` (electrons) | 14.818 | 2.82 × 10⁻⁶ |
| DWBA flux reflectivity | 8.984 × 10⁻³ | 2.14 × 10⁻⁹ |

These checks cover dry stacks with a shared optical reference. Separate
state references, incoherent averaging, water and custom optical changes
remain unverified.

### Implementation and verification (2026-12-14)

The interface now exposes its exclusive structural support end. A Film
constructed with `endpoint_layers=K` has an empty continuous Film basis
and retains its nested unit-cell parameters. Existing constructors keep
their width semantics. `preview_fixed_terminations()` reports candidate
endpoints at the current vector. `with_fixed_terminations()` copies the
crystal, clears uncertainties and refuses unresolved width links.
Independent width parameters require explicit removal.

Models with fixed films use v2. Every Film has a `Termination/layers`
header and a `fixed K` or `nominal W` record. The v2 fit group stores
the model version and SHA-256 digest. Its parameters include a map from
Film names to endpoints, with null for nominal films. The writer reloads
staged v2 files and checks the source bases and weights. A failed text
replacement restores the previous companion. The pre-change reader
accepted v1 and rejected v2 even after stripping all comment lines.

The self-contained regressions in `test_CTRfixed_termination.py` pin
the historical count step and test convergence with fixed endpoints.
Additional measurements used the production code and local rutile fixtures.

- All 108 crossings passed through text, API and symmetry construction
  (36 each). These used the original fit vectors with only the continuous
  width entries removed. The worst fine/coarse ratio was 0.01000003.
  The unmodified local stress test still selects nominal width.
- All 24 strict multilayer comparisons passed. Finite Skellam and Poisson
  cases preserved all 248 checked state heights and inventories, plus 35
  sampled state amplitudes. These runs used widths (40, 38), slightly
  different from the prototype's (40.25, 36.75).
- The five optical snapshots above matched exactly in memory and after
  both v2 text formats were saved and reloaded with fit settings. All 190
  on-disk array comparisons and all 30 optical convergence checks passed.
  Six paired tracked examples also preserved sampled complex amplitudes,
  XRR and DWBA contrast exactly after conversion and disk reload, including
  the erf, layered and tanh water examples. The direct-on-bulk film was
  ineligible. This leaves custom optics and state-specific references open.
- The same 20-pair timing control with production endpoints gave median
  fixed/legacy ratios of 1.040, 0.996 and 0.964 for one film, two films
  and two films with a surface. Every interquartile range included 1.
  The integer count needs no native solver.

The audit covers the current legacy evaluator. Older geometries predating
registry corrections require separate replay with the original implementation.

Local investigation scripts under `build/ctr-full-fit/` include
`strain_one_layer.py`, `structural_termination.py`, `strain_paired.py`,
`legacy_width_audit.py`, `endpoint_roundtrip.py`, `strain_migration.py`,
`strain_dissolution_scan.py` and `strain_dwba_xrr.py`. The prototype scripts
target the earlier source. `production_endpoints.py` and
`production_thresholds.py` use the new API. These scripts and the local
rutile stress fixtures are outside version control.
