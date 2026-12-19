# Sublattice films with independent surface profiles

**Status:** Implemented in the working tree; validation and benchmarks below.
**Date:** 2026-12-16.
**Decider:** Repository maintainer.

## Implementation outcome

The constructor and nested indexing below are implemented. `CTRfilm` exports
`SublatticeFilm`; named UnitCell selections write atomic parameters through to
the canonical parent. Crystal-level coupled targets also accept tuple paths.
Shared canonical Parameter objects occupy one fit-vector slot, including when
the interface and terminal film reference the same source cell.

The compiler reuses the existing native finite-material planner through a
private, pre-bound source entry point. It generates the common interface once,
shares structural inventory/termination geometry across equal-width branches,
and coalesces identical profiles. Kinematic and density records use selected
atoms; optical assembly also retains zero-population **actual parent sites**
to preserve empty structural intervals. Native DWBA packing removes inactive
atoms after those optical intervals are established. Dropping empty records
before optical assembly was tested and rejected: inferred slab boundaries
otherwise stretched occupied slabs across real gaps for distinct profiles.

Version 3 `.xtal`/`.xpr` files use explicit nested component terminators and
shared `TopUnitCellRef`/`BottomUnitCellRef` paths. The parent atom table is
stored once. Versioned HDF5 fit companions preserve canonical parameters,
branch memberships, fixed endpoints, surface support and boundary settings.
Existing model versions retain their original serialization rules. The v3
interface record additionally preserves whether its support came from an
explicit profile or the legacy sigma calculation; inferring that distinction
on reload changed the generated support and was rejected by regression tests.

An explicit complete configuration is available through
`sublattice_height_state(component='film', indices={...})`, returning an
ordinary detached native crystal for every calculator. Marginal profiles do
not imply a joint incoherent height distribution. The material group rejects
caps, stale partitions, incompatible source ownership, unbounded branch
surfaces, attached water and unsupported depth-dependent surface order.

The 66 focused scientific/persistence/selection tests cover independent
ordinary-film atom oracles, mean optical inventory on conservative grids,
standalone and batched DWBA, unequal/nonuniform lattices, interface strain and
offset, lateral registry, exhaustion above protected lower films, fit history,
tuple targets, copy/pickle and text/companion round trips. The wider regression
run passed 583 existing CTR tests and 99 subtests. Exact final test counts and
performance measurements are recorded in
`benchmarks/ctr_sublattices/RESULTS.md`, including raw sample ranges.

See `benchmarks/ctr_sublattices/README.md` for full-model timing methodology,
raw results, and an ordinary-model comparison against the pre-change Python
modules using the same dependencies and native binary. The earlier atom-call
probe below is retained as the design-stage evidence, not the final benchmark.

## Context and constraints

The requested model represents several interpenetrating sublattices of one
epitaxial material, with independently fitted surface and roughness models.
Examples are Ru/O in RuO2 and LaO/NiO2 in LaNiO3. It must support more than two
sublattices and indexing such as `xtal['film']['Olatt']`.

The abstraction describes atomic material, like UnitCell. Its meaning must not
depend on choosing kinematic CTR, DWBA, density, or optical calculations.
Independent profiles specify different populations/terminations, not separate
incoherent domains or normalized fractions of the film.

All branches have one incoming EpitaxyInterface, attached to either the bulk or
the preceding ordinary film. The branches form the terminal film component:
there is no uniquely defined outgoing epitaxy/termination. Reject a subsequent
crystalline component rather than silently using the last declared branch.

Preserve existing APIs, native models, conventions, and numerical paths for
models without sublattices. Avoid a general rewrite of all CTR ownership code.

## Design

Separate **lattice geometry**, **atomic selection**, and **material placement**.

1. A parent UnitCell owns the reference lattice, complete structural cycle,
   plane positions, repeat translation, and canonical atom table.
2. A named sublattice owns a validated, fixed selection of parent atom sites.
   It retains the entire parent structural cycle, even where it has no atoms.
3. A terminal SublatticeFilm owns any positive number of named branches. Each
   branch has its own Film and optional PoissonSurface or SkellamSurface. A
   branch without a rough surface is an ordinary finite film.
4. The shared interface supplies the lower origin, support extent, layer
   state, lateral registry, and strain geometry once. Every branch receives
   the same immutable incoming state. No branch stacks on a sibling.
5. A material assembly step resolves the branches into native atomic records
   with coordinates, transforms, occupancies, structural intervals, source-site
   identity, and ownership. Calculators consume these records.

This is a composition of existing scientific models. It is not a new analytic
roughness formula, a separate scattering calculator, or a copy of the whole
substrate stack for each sublattice.

## API

The following uses existing parent/substrate cells and explicit atom-index
lists. Existing Film/Surface methods keep their established meanings.

```python
# Atom indices refer to lno's canonical atom table, not chemical formula order.
parts = lno.define_sublattices({
    'LaO': lao_atom_indices,
    'NiO2': nio2_atom_indices,
})

lao_film = Film(parts['LaO'], width_layers=40, name='LaO')
nio2_film = Film(parts['NiO2'], width_layers=40, name='NiO2')

lao_surface = SkellamSurface(
    parts['LaO'], profile=RecenteredSkellamProfile(t=1, k_up=.3, k_down=.2),
    name='surface')
nio2_surface = PoissonSurface(
    parts['NiO2'], profile=PoissonProfile(mean_change=-.8, alpha=.2),
    name='surface')

film = SublatticeFilm({
    'LaO': (lao_film, lao_surface),
    'NiO2': (nio2_film, nio2_surface),
}, name='film')

# A single interface uses the full upper-material geometry.
interface = EpitaxyInterface(lno, substrate, name='interface')
xtal = SXRDCrystal(substrate, interface, film, stacking=np.array([1, 2]))

xtal['film']['LaO']['surface'].addFitParameter(
    'k_up', limits=(0, 2), name='lao_up')
xtal['film']['NiO2']['film'].addFitParameter(
    'W', limits=(30, 50), name='nio2_width')
xtal['film']['NiO2']['unitcell'].addFitParameter(
    ([0], ['oDW']), limits=(0, 2), name='nio2_dw')
```

Each branch is a small owner exposing `film`, `surface`, and `unitcell` roles,
not an independent crystal. `branch.addFitParameter` can forward to the Film's
existing width/atomic dispatch; explicit roles remove ambiguity. Unit-cell
atom indices in a branch are local indices, with a stable mapping to parent
sites. Branch names are exact, case-sensitive identifiers.

The atomic selection layer is general: after `define_sublattices`, `lno['LaO']`
returns the same selection as `parts['LaO']`. A substrate with named selections
also supports `xtal['bulk']['SrO'].addFitParameter(...)`. Merely naming subsets
of a UnitCell does not split its scattering into several evaluations or apply
surface models. The terminal restriction applies to **parallel film/surface
branches**, not to named atomic selections in an ordinary substrate or buried
film. Full crystal tuple paths can address these selections too.

For RuO2 the same construction uses Ru/O atom selections and a branch named
`Olatt`. Neither names nor species count are hard-coded. Selecting a chemical
element alone is insufficient for LaNiO3: oxygen sites belong to both planes.
Require explicit atom indices initially; any convenience selectors must resolve
to stable site indices at definition time, not during each evaluation.

### Selection and ownership rules

- By default selections must form an exhaustive, disjoint partition of the
  parent atom sites. Reject duplicate/out-of-range indices, empty selections,
  duplicate/reserved names, overlap, and unassigned sites. Deliberate vacancies
  use atomic occupancy, not accidentally omitted atom selections.
- Membership is by site identity, never by nearest current coordinate or element
  name. Fitting z, occupancy, or displacement parameters cannot change membership.
- Changing atom count/order must explicitly remap memberships (as CIF import,
  reorientation, and supercell construction already remap other atom metadata)
  or invalidate the definition before evaluation. Never silently keep stale rows.
- Parent and branch atomic parameter access must refer to the same canonical
  site values. Numpy advanced indexing yields copies, so it cannot implement a
  writable branch view by itself. Use explicit indexed write-through operations
  and refresh detached generated arrays at assembly boundaries. Fit registration
  maps local rows to canonical fields. For a gathered selection, expose atom
  arrays as read-only snapshots and provide an explicit indexed atom-value setter;
  do not offer array mutation that appears to work but loses the write. Existing
  direct edits to the parent's canonical basis remain supported and invalidate
  derived arrays. A writable array proxy would be a separate API choice, not a
  prerequisite for implementing parameter assignment.
- Lattice constants, structural cycle, and registry belong to the common parent.
  Atomic positions, occupancies, and displacement parameters can be selected per
  branch. Do not allow independent branch lattice fitting to silently violate the
  shared epitaxial frame. Independent height offsets belong to surface models.
- Overlapping additive species models are a different feature; do not make atom
  double counting an implicit option of this partition API.

### Paths and parameter vectors

Retain all old integer/top-level string indexing. Add tuple paths for unambiguous
root-level target resolution, for example
`('film', 'LaO', 'surface')`, with nested `[]` as the natural interactive API.
Do not overload punctuation inside legacy component names.

Compile path-based coupled targets to owner and local parameter slots during
fit setup. Existing `getUcIndex` returns a top-level numeric component index; it
cannot represent nested targets. Extend the coupled target representation rather
than pretending a sublattice is another top-level crystal component.

Traverse parent geometry and each branch in declaration order. Count canonical
atomic parameters once, include every branch's width/profile parameters, and
reject duplicate declarations of an independent parameter on the same site/field.
Explicit coupled parameters still link multiple distinct fields. Fit names,
limits, priors, errors, restart values, and parameter lists must use the same
traversal, including after deepcopy and pickle.

## Atomic assembly and scientific invariants

### Geometry independent of occupied atoms

All branches use the parent layer cycle, its order and physical plane positions.
An empty branch plane advances the structural index and physical height normally;
it emits no atomic record. Do not insert a dummy atom to represent that plane.

Current `UnitCell.layers`/`split_in_layers` derive occupied layers from basis
rows. `Film.createLayers` obtains its ending layer from `uc.basis[0, 7]`.
Consequently filtered UnitCells cannot safely represent empty structural planes
without explicit geometry support. Merely filtering rows and setting layerpos
does not solve this.

For a (001) two-plane example, the LaO and NiO2 planes retain their parent
fractional positions (often 0 and 1/2 in an idealized cell). Removing all NiO2
atoms from the LaO selection cannot collapse its repeat or change W's unit.
Rotated orientations and nonuniform plane spacings must use actual parent
geometry, not those illustrative positions.

Geometry boundaries retain repository conventions: lattice lengths and positions
in Angstrom; reciprocal inputs in reference r.l.u.; lattice angles as required
by existing APIs; atomic phase includes the established 2*pi convention. W,
Poisson changes, Skellam offsets and support indices use **parent structural
layers**, not the number of occupied planes in a branch. Preserve existing
nominal-width rounding and fixed-endpoint distinctions.

### Shared interface and finite inventory

Keep one full incoming interface definition and its reference closure. Partition
its upper-material records by source-site membership; lower material and signed
substrate/reference corrections remain shared. Preserve existing area ratios and
do not normalize sublattice contributions by the number of branches.

When a rough front reaches the interface region, it removes only that branch's
upper-material inventory. It must not remove sibling populations or the protected
lower substrate/film. Record provenance must survive interface generation,
termination rebasing, supercells, atom reordering, and detached snapshots. Signed
reference terms must cancel their paired material before interpreting removable
populations. Never clip negative algebraic reference terms as if they were atoms.

For terminal branches, finite exhaustion stops at that branch's finite material;
it does not etch into the lower ordinary film unless a separately defined model
explicitly requests that behavior. Reject unsupported legacy-boundary combinations
that would subtract nonexistent atoms below a branch's available inventory.

The shared height/index ladder comes from the complete parent geometry and
interface intervals **before** selecting sites. Build it once: reconstructing a
ladder from each branch's nonempty records changes the meaning of roughness.
Empty planes and exhausted branches still retain valid structural state.

Explicit termination banks need their own unambiguous site/branch ownership,
especially if reconstructed terminations have extra atoms. Do not infer that
ownership by element or coordinate matching. Initially allow generated
terminations with inherited provenance; support custom banks only when their
ownership metadata is supplied and validated.

### One representation for every calculation

The assembled material records carry intrinsic atomic occupancy and placement
probability separately from crystallinity. Physical density and optical inventory
retain the same material populations; existing crystallinity modifiers affect
coherent scattering according to their established contract.

Kinematic factors sum native atomic records; density sums the same physical atom
populations. DWBA flattens those records into the existing native packing path.
Optics builds one conservative common grid from all branch planes and intervals,
including sharp edges and empty structural slots where needed. Combine densities
on that grid; solve a shared wavefield for the complete assembled material.
Do not sum DWBA amplitudes computed under unrelated per-branch optical stacks.

For coherent kinematic scattering, F_total = F_shared + sum(F_branch). Different
roughness marginals suffice for mean atomic populations and mean amplitudes.
They do not specify a joint height distribution. In particular E[|F|^2] is not
|E[F]|^2, and configuration-dependent optical fields cannot generally be averaged
from marginal populations alone. Averaged-density DWBA remains an explicit
optical-reference choice, not a claim of exact ensemble-averaged DWBA.

Keep incoherent state selection above this material model. An explicit joint
height provider can request a tuple of branch states and their probability;
material assembly then produces that configuration for any calculator. Independent
and correlated heights are explicit choices; do not automatically multiply state
supports. Marginal-only models must reject requests needing an unspecified joint
distribution. Surface roughness does not require an incoherent wrapper merely to
define atomic coordinates/populations.

No branch owns an automatic water half-space. A common liquid has one placement
and exposure rule; independent fronts do not define that rule by themselves.
Require an explicit model rather than duplicate water for every sublattice.

## Performance

Aim for no material slowdown for existing models, and minimal dispatch overhead
for partitioned ones. Zero additional work for different profiles is not a
defensible guarantee: profile support and placements genuinely differ.

- Keep the existing ordinary Film path; the new abstraction is opt-in.
- Resolve names, selection validation, and parameter paths at definition/fit setup.
- Generate shared interface and geometry once per parameter state, not per branch.
- Retain compact selected atom arrays for scattering. Optical preparation must
  additionally preserve empty structural slots; its zero-population source
  templates are pruned before native DWBA atom packing.
- Reuse scattering factors and atomic motif sums at identical coordinates and
  transforms. Roughness-only updates should change placement weights/support,
  not repeat energy lookup or unchanged motif evaluation.
- Batch selected records through the existing `finite_cell_sum`/DWBA record
  packing where applicable. `_batch_amplitude` currently has an exact owner-type
  whitelist; the new records must explicitly participate with equivalent cache
  certificates, not silently fall back to a Python loop.
- Coalesce equal-placement records when safe. Do not merge across distinct
  crystallinity, optical plane, area, source-owner, or custom-callback semantics.
- Preserve request/fit-scoped cache lifetimes. Existing arrays are mutable;
  fingerprints and invalidation must include atom values, membership, geometry,
  profile values/settings, energy, domains, and relevant calculation inputs.
  Do not rely only on setters or object identity to detect direct basis edits.
- Custom evaluators retain the existing conservative fallback.

### Small baseline probe, not an end-to-end prediction

`benchmarks/ctr_sublattices/partition_dispatch.py` compares one five-atom
idealized LaNiO3 motif
with disjoint LaO/NiO2 and La/Ni/O selections. It invokes the current finite-cell
kernel separately for each selection; it does not implement sublattice geometry,
rough surfaces, interface assembly, batching, DWBA, or an optimizer benchmark.

Native extension available, one CTR thread, 10 keV; seven timed rounds after
warmup, rotating variant order. Median time per evaluation on this workstation:

| HKL points | Whole motif | Two selections | Three selections |
| --- | ---: | ---: | ---: |
| 32 | 12.59 us | 21.79 us (1.73x) | 31.05 us (2.46x) |
| 512 | 44.06 us | 56.77 us (1.29x) | 68.97 us (1.57x) |
| 4096 | 273.66 us | 309.37 us (1.13x) | 347.75 us (1.27x) |

This demonstrates why extra dispatch is worth avoiding; it does not measure the
proposed design. The probe also verifies amplitude additivity at off-specular
coordinates with rtol=2e-13 and atol=2e-12 electrons. Runtime is environment
dependent. Establish whole-fit benchmarks before committing to any speed claim.

Run from the repository root with
`python -m benchmarks.ctr_sublattices.partition_dispatch`.

## Integration and persistence

Relevant existing integration points:

- `CTRuc.py`: stable site membership, geometry-preserving selections, generated
  layer metadata and atomic fit write-through.
- `CTRfilm.py`: terminal composition, branch parameter ownership, shared stack
  binding, generated terminations and batched material factors.
- `_CTRsurface_states.py`: separate common ladder/protected material from
  branch-selected inventory; currently requires exactly one RoughSurface.
- `CTRcalc.py`: topology validation, nested targets, coherent material assembly,
  serialization dispatch and existing fit/energy/reference traversal.
- `_CTRdomains.py`: extend `domain_children` traversal using canonical source
  paths without treating two references to the same site owner as independent.
- `CTRdwba.py` and `_CTRoptical_snapshot.py`: consume common compiled material
  and full owner paths in diagnostics; both currently dispatch on known types.
- `CTRplotutil.py` and exports: preserve branch provenance and reject exporters
  that cannot represent the topology rather than silently drop branches.

Persist the parent atom table/geometry once, branch memberships and order,
film/surface definitions and boundaries, shared-interface connection, and all
fit settings. Native text and companion dictionaries must round-trip the same
ownership graph. Use a versioned new component/metadata entry; older readers
must fail explicitly on it. Existing files without this component load unchanged.

## Options considered

| Option | Advantage | Problem |
| --- | --- | --- |
| Separate top-level films/surfaces at repeated stacking levels | Small API change | Last sibling leaks termination; current finite planner requires a single ordered surface; ownership remains ambiguous |
| Calculator-specific sum of independent crystals | Easy kinematic prototype | Duplicates shared material/interface and gives inconsistent optical fields; violates calculation independence |
| Zero-mask full cells per branch | Convenient geometry prototype | Repeats inactive atoms in kernels and obscures provenance/parameter writes; not the production representation |
| Shared geometry, selected atomic records, terminal composition | Common meaning for all calculators; bounded assembly cost | Requires explicit empty-plane geometry and ownership propagation |

Recommend the final option. Generalize the source/owner protocol, not arbitrary
graph-shaped epitaxy. Only the terminal composition is needed here.

## Implementation and acceptance gates

1. [x] Introduce stable site membership and geometry-preserving selections.
   Validate disjointness/completeness, empty planes, atom remapping, and local
   parameter write-through. Keep bare UnitCell behavior unchanged.
2. [x] Add terminal composition and shared interface binding. Carry ownership
   into upper interface records and preserve shared lower reference closure.
   Reject caps, incompatible parent geometry, and ambiguous custom terminations.
3. [x] Reuse native material assembly for ordinary and partitioned finite
   surfaces. Support sharp, Poisson, and recentered Skellam branches with mixed
   widths, fixed endpoints, growth, etching, and complete exhaustion.
4. [x] Wire the native calculators, density/optical assembly, diagnostics,
   source traversal, fitting, and persistence to the shared representation.
5. [x] Validate explicit joint-state materialization separately from marginal
   averages. No implicit height-correlation assumption.
6. [x] Benchmark ordinary and partitioned multi-rod objective paths; optimize
   packing/caching using measured work counts before changing native kernels.
   Complete production solver fits and peak memory remain unmeasured.
7. [x] Add a runnable LaNiO3 example and RuO2 selection recipe, topic documentation,
   changelog, and
   regenerated release notes.

Required scientific regressions:

- Splitting into any number of branches with identical profiles recovers the
  unsplit amplitude, atomic inventory, density, conservative optical profile,
  and specular/off-specular DWBA (allowing floating summation roundoff).
- Check that limiting case also for nonzero interface width/strain/offset,
  lateral repeat translations, unequal structural spacings, alternate starting
  layers, area mismatch, and arbitrary valid parent atom order.
- Use independent explicit atom sums for different branch roughness. For two
  small finite supports, enumerate joint configurations and verify the mean
  amplitude/inventory, including cross terms in ensemble intensity when a joint
  model is explicitly supplied. The oracle must not call branch assembly.
- Removing all of one sublattice leaves the sibling unchanged, preserves lower
  material exactly, and maintains geometry through empty planes and exhaustion.
- Verify zero roughness, pure growth/etching, mixed Poisson/Skellam profiles,
  more than two branches, and surface reference-term cancellation.
- Fit after deepcopy/pickle/text/HDF5 round trips and after visiting several
  parameter vectors. Confirm errors, priors, canonical site values, and fresh
  rebuilt-model predictions agree; reject stale selection topology.
- Compare Python/native results and cache-enabled/disabled predictions. Rebuild
  extensions before testing if any C++ kernel is changed.
- Measure short/long rods, 1/2/3/many branches, roughness-only versus atomic and
  geometry updates, kinematic versus DWBA, cold/warm caches, one/multiple threads,
  and peak memory. Count interface builds, motif evaluations, and wavefield
  solves as well as elapsed time. Equal-profile coalescing must preserve both
  numerical results and declared branch diagnostics.

## Consequences

Users get named per-sublattice atomic and surface parameters without changing
the selected calculator. The geometry and finite-material bookkeeping become
explicit enough to retain physically empty planes. The cost is a focused
extension across material ownership and persistence, rather than a one-class
wrapper. Independent outgoing epitaxy, arbitrary overlapping atom selections,
unspecified incoherent correlations, and automatic liquid exposure remain
separate scientific questions rather than silent defaults.
