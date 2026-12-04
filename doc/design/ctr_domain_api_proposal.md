# Proposed CTR domain and fitting API

**Proposed API · 4 December 2026 · source baseline `66af688`**

The DWBA restriction in the initial compatibility section below was superseded for placements that preserve the positive surface normal. The native DWBA and height-ensemble entry points now accept named selections at fixed laboratory geometry. For finite terrace water, the existing attachment follows each retained structural front through film exhaustion. The current optical assumptions and result types are described in the [DWBA reference](../source/dwba.rst).

The unit cell declares its alternatives. The crystal resolves which owners switch together and combines the complete crystal amplitudes in intensity. `SurfaceHeightDomains` supplies the conditional height calculation for each selected orientation. The ordinary fitting entry point remains `CTROptimizer(model, rods)` or `CTROptAngleCorrection(model, rods)`.

Sections 1–4 specify the public domain API, section 5 shows the internal handoffs, and sections 6–7 cover persistence and the remaining fitting interfaces in the [implementation plan](ctr_orientational_domains_and_fit_plan.md). Signatures cover new and affected entry points. Ellipses stand for omitted bodies. Existing types retain their module names. In signatures, `ArrayLike` includes scalars, `RealArray` and `ComplexArray` are NumPy float64 and complex128 arrays, and `PathLike` accepts strings and filesystem paths. HKL arguments broadcast in reference r.l.u., and scalar inputs retain orGUI's one-point-array convention.

## 1. Store one identifier per incoherent row

Each `UnitCell` and `WaterModel` stores four parallel lists. At local row i, the matrix has shape (3, 4), the occupancy is a probability, the amplitude scale is a dimensionless multiplier, and the ID is a persistent, case-sensitive string scoped to the crystal. Equal IDs on different owners select the same physical alternative.

```python
class UnitCell(Lattice, DomainParticipant):
    incoherentDomainMatrix: list[RealArray]
    incoherentDomainOccupancy: list[float]
    incoherentDomainId: list[str]
    incoherentDomainAmplitudeScale: list[float]
    def set_inc_domains(self, matrices: Sequence[ArrayLike],
                        occupancies: Sequence[float], *, names: Sequence[str],
                        amplitude_scales: Sequence[float] | None = None) -> None: ...

class WaterModel(Lattice, LinearFitFunctions, DomainParticipant):
    incoherentDomainMatrix: list[RealArray]
    incoherentDomainOccupancy: list[float]
    incoherentDomainId: list[str]
    incoherentDomainAmplitudeScale: list[float]
    def set_inc_domains(self, matrices: Sequence[ArrayLike],
                        occupancies: Sequence[float], *, names: Sequence[str],
                        amplitude_scales: Sequence[float] | None = None) -> None: ...
```

The setter validates and replaces the four lists atomically. Direct assignment to `incoherentDomainId[i]` links, relinks or unlinks that row. A row-selecting ID must be unique within an owner. For each owner with alternatives validate aligned lengths, finite nonnegative occupancies summing to one, and the existing matrix conventions. When local populations determine a shared event, its occurrences must agree within numerical tolerance. An explicit crystal population supersedes those local defaults for that event. Validate a complete set of edits on the next evaluation, fit preparation or save; a transient mismatch while editing several corresponding rows is allowed. An owner with no assigned alternatives has four empty lists. It supplies its ordinary coherent amplitude and still responds to changes in placement from the stack below.

`amplitude_scales=None` supplies 1 for every row. Explicit scales are finite and individually in [0, 1], with no sum constraint. Each selected motif applies its scale once to its transformed coherent amplitude before addition to the surroundings. The scale leaves placement and supporting geometry intact. For a half-covered patch use two identity rows with `occupancies=[0.5, 0.5]` and `amplitude_scales=[1, 0]`. Film loss or a displaced water anchor requires the stack evaluator.

**ID allocation and text format**

```python
class SXRDCrystal:
    def newIncoherentDomainId(self) -> str: ...
    @property
    def incoherentDomainOccupancy(self) -> Mapping[DomainSelection, float]: ...
    def set_component_inc_domains(self, component: str | Sequence[str],
                                  matrices: Sequence[ArrayLike],
                                  occupancies: Sequence[float], *,
                                  names: Sequence[str] | None = None,
                                  pivot_ref_frac: ArrayLike = (0.0, 0.0, 0.0)) -> None: ...
    def set_inc_domain_occupancies(self,
                                   occupancies: Mapping[DomainSelection, float] | None
                                   ) -> None: ...
    def iter_inc_domains(self, *, include_zero: bool = False
                         ) -> Iterator[tuple[tuple[str, ...], float]]: ...
    def addFitParameter(self, parameter=None, limits=None, *,
                        incoherent_domain: DomainSelection | None = None,
                        **keyargs) -> Parameter: ...
```

`newIncoherentDomainId()` returns and reserves `f"{self.name}_domain_{n}"`, e.g. `xtal_domain_0` for the default crystal name. A crystal-wide domain counter starts at zero and advances past reserved or assigned names, including direct edits. Two calls yield distinct names even before assignment. Renaming an owner or the crystal leaves existing IDs intact. Fit parameters use `Parameter.name: str`, and `SXRDCrystal.addFitParameter` defaults to `f"{self.name}_par_{self._parIdNo}"`. The proposed domain allocator follows that pattern with its own counter so reading a domain leaves fit-parameter numbering intact. [Parameter definition](../../orgui/datautils/xrayutils/CTRutil.py) · [Crystal parameter creation](../../orgui/datautils/xrayutils/CTRcalc.py)

Read `Incoherent weight m11 ... m33 [tx ty tz] [id=<name>] [scale=<value>]` in both unit-cell and water blocks. During whole-crystal loading, reserve **all** explicit IDs first, including ones appearing later in the file. Then assign a fresh ID to every unlabelled row in file order using the same crystal allocator across owners. The reader must never restart numbering at each cell. A detached parser assembling rows for a crystal uses the enclosing load's allocator. Callers constructing separate owners in Python can obtain fresh IDs from their destination crystal and pass them via `names=`. An explicit repeated ID means deliberate linking, even across independently authored file blocks. A generated layer or internal copy inherits source IDs; it is not a new physical owner.

Write the assigned name as `id=<name>` on every row in both `.xtal` and `.xpr`. Use a bare token for simple names such as `tilt_A` and a JSON-quoted string for names containing spaces or delimiters, e.g. `id="film tilt A"`. Both readers preserve the exact nonempty string, including case and leading zeros. Local probabilities and amplitude scales round-trip on the motif rows. A missing `scale=` defaults to 1. Store explicit crystal populations separately in the versioned crystal record as an ordered list of selections (arrays of ID strings) and weights. A missing table means use the local declarations. Fit settings target the same persisted selections.

**Linking and evaluation**

For film IDs `["tilt_A", "tilt_B"]` and termination IDs `["term_A", "term_B"]`, the handler visits four independent pairs with product probabilities. Assigning `termination.incoherentDomainId[:] = film.incoherentDomainId` links corresponding rows. The handler now visits only `"tilt_A"` and `"tilt_B"`, applying each population once. If the local order differs, put each film ID at the matching termination row. To unlink a row, replace its ID with `crystal.newIncoherentDomainId()`.

A shared ID denotes the same event wherever it occurs. Local rows are mutually exclusive. For a partial link such as [A,B] and [A,C], selecting A selects it on both; otherwise B and C co-occur with probability 1−p(A). With several unshared alternatives on each side of the same shared event, the proposed default is independence *conditional on that event being absent*, using the residual probabilities normalized on each owner. For more complex overlaps with an ambiguous joint distribution, require an explicit table over the affected owners or raise `ValueError` listing their paths and IDs. Never multiply a shared population twice or silently renormalize an inconsistent model.

**Local and crystal occupancies.** A cell or water model stores local fractions for its own motif. `SXRDCrystal.incoherentDomainOccupancy` is a read-only view of the explicit crystal population table, empty when no table is configured. Use `iter_inc_domains()` for effective populations from all sources. `set_inc_domain_occupancies(occupancies)` atomically replaces the table. Passing `None` clears an unfitted table. With no explicit table the crystal derives the default mixture from the local fractions and shared IDs. For example, local tilt fractions 0.5/0.5 together with crystal weights `{"tilt_A": 0.7, "tilt_B": 0.3}` give full-stack intensities weighted 0.7/0.3. Clearing the table restores 0.5/0.5. A local fraction is never multiplied into the crystal probability for the same choice.

Each table key selects a complete realization of the owners governed by the table. A string selects one shared event, and a tuple selects a joint event across multiple owners. Every row must resolve exactly one alternative on the same governed owners, including linked participants. Combinations omitted from an explicit table are forbidden on the governed owners. Keep explicitly listed zero-probability rows available for inspection. Canonicalize each key to a sorted tuple of distinct names, so `"A"` and `("A",)` select the same event. Preserve the table’s row order independently for fitting. Disjoint owners retain their local distributions. Reject unknown IDs, duplicate selections (including permuted tuples), conflicting selections, and nonfinite, negative or unnormalized table weights. Report stale keys after relinking, before evaluation or saving. The table can describe correlations; adding a statistically independent local tilt or a generated height distribution requires no extra crystal rows.

**Fitting.** Reuse the crystal assignment call, e.g. `crystal.addFitParameter(incoherent_domain="tilt_A", name="tilt_fraction")`. Exactly one of `parameter` and `incoherent_domain` is supplied. The latter targets a key in the explicit crystal table and creates one ordinary named `Parameter` owned by the crystal. Omitted limits default to [0, 1] for a domain target and to the existing limits for each other target. Reject invalid bounds, bounds outside [0, 1] for domain targets, and initial values outside the chosen limits before registering the parameter. Preserve existing positional assignments. The table order defines N−1 fractions of the remaining mass. In the two-row example the fitted coordinate is exactly the population of tilt A and tilt B gets the balance. For N rows, each unassigned coordinate retains its starting conditional fraction. The last row takes the remainder and cannot be assigned a fit coordinate. For three rows the physical populations are q₁, (1−q₁)q₂ and (1−q₁)(1−q₂). Keep q₂ in fit state and in the fit companion when q₁ reaches one. When initializing from physical weights alone at zero remainder use the explicit initial conditional fraction if provided, otherwise zero. The occupancy property reports the resulting physical probabilities. Persist row order, parameter names and target IDs. Refuse a table replacement that invalidates a live fit assignment or changes its coordinate ordering. Update the crystal fit vector, errors and model persistence through the existing domain parameter slot. The present fit-vector and error readers still raise `NotImplementedError` for that slot. Local declarations stay available for cell inspection and are never rewritten by this fit. [Existing fit-vector branch](../../orgui/datautils/xrayutils/CTRcalc.py)

## 2. Component identifier contract and stacking

The handler reads the IDs advertised by each logical owner. In a resolved joint realization it passes each participating component its selected string ID. The owner finds the row with that ID in its own list. An independent owner can receive a different ID in the same realization. This contract applies equally to a film cell, a termination and a water model owned by a surface.

```python
class DomainParticipant:
    incoherentDomainId: list[str]
    incoherentDomainOccupancy: list[float]
    def domain_effect(self, domain_id: str) -> Literal["amplitude", "stack", "unknown"]: ...
    def domain_children(self) -> Mapping[str, DomainParticipant]: ...
    def apply_domain_state(self, domain_id: str) -> None: ...

class DomainAmplitudeProvider(Protocol):
    def amplitude_for_state(self, context: DomainContext,
                            domain_id: str, *,
                            bulk_attenuation: float | None = None
                            ) -> ComplexArray: ...
```

- Each owner has its own mutable ID and occupancy lists in local row order. Passive participants start with two empty lists. Their length gives the state count. A provider can derive a temporary ID → row index for lookup. Scope that index to a validated evaluation or fit layout so direct list edits cannot leave a stale link.
- `domain_children` returns **logical sources** by stable role. For Film use `unitcell`; for an interface use `top` and `bottom`; for rough surfaces use the source cell or the explicit termination keys (e.g. `termination_2`), and `water` if attached. Standalone water is a named top-level component. Both water and unit cells are leaves. Stack backlinks, generated layer copies and cached material lists are excluded. At the root, the handler starts from `bulk` and the named top-level components. Also discover the crystal-owned placement for each top-level occurrence. A shared source cell retains its selected ID across occurrences. Reject ambiguous owner paths and ownership cycles during discovery.
- `apply_domain_state` looks up the supplied ID in the owner's ID list and pins its local choice on a fresh, detached working owner. It consumes its declarations on that copy and leaves selected descendants intact. Rebuild derived layers from the selected sources. The handler skips this hook on owners without the ID; a direct request to apply an unbound ID raises `KeyError`. An unbound owner can still depend on a changed parent and need restacking.
- `amplitude_for_state` is optional. It returns the selected coherent contribution at `context.coordinates` in electrons per **component lateral cell**. Use the already placed owner for the current incoming stack, preserving its internal coherent domains and including the local amplitude scale exactly once. `bulk_attenuation=None` selects the finite component calculation; a float (including zero) selects the existing semi-infinite bulk convention. The crystal still applies outer coherent-domain operations, weights and reference-area scaling exactly once. For a composite, descendants must already be pinned or have their selections carried in the context. Without this hook the handler evaluates the ordinary amplitude of the materialized owner.
- A `domain_effect(domain_id)` result of `"amplitude"` is a promise that the switch leaves outgoing stack geometry **and material read by other components** fixed. `"stack"` identifies a possible dependency via an anchor, layer, registry, termination or coverage. `"unknown"` selects conservative rebuilding. Only a validated placement/material binding can narrow the affected set; the same motif can have different consumers in two stacks. Unknown inputs to an interface or a bound surface propagate to their consumers. For a selected ID the handler takes the union of the participating owners' effects. A stale cache hit can never be justified solely by equal outgoing heights. [Stacking inputs](../../orgui/datautils/xrayutils/CTRcalc.py) · [Owned film and termination cells](../../orgui/datautils/xrayutils/CTRfilm.py)

Water retains its continuous, specular-only `F_uc` calculation. For terrace-attached water, the height state sets the base placement and the selected water row supplies its own relative transform once. An unbound attached water model still follows the surface's existing placement rule. The height index, crystal contribution ID and local water row remain distinct. [Water scattering](../../orgui/datautils/xrayutils/CTRuc.py) · [Flat-state water placement](../../orgui/datautils/xrayutils/CTRfilm.py)

`set_component_inc_domains` stores placement rows and their pivot on the crystal, keyed by named top-level occurrence. A string addresses one occurrence. A sequence applies the rows to all listed occurrences in one atomic update. Validate all targets before mutation. With `names=None`, allocate one shared name per row for the entire call. Empty row lists clear placements on the selected occurrences. The motif keeps its own lists even when a `UnitCell` or `WaterModel` is itself a top-level component. Apply the motif operation first, then the placement operation to the assembled component. Linked names select both transforms with one probability. Distinct independent declarations can select different rows.

The first three columns of a placement matrix hold the active reference-Cartesian operation U. Its last column holds the translation. Translations and the common pivot are given in reference-fractional coordinates. With their Cartesian equivalents d and p, the placed contribution is exp(i Q·[(I−U)p+d]) F(UᵀQ). For a legacy operation R acting on column-vector reference HKL h, let B include the configured reference orientation so Q = B h. Use **U = (B R B⁻¹)ᵀ** to reproduce the query F(Rh). Validate orthogonality in Cartesian space and keep permitted reflections. The cell setter uses the existing cell-frame convention. For the seed, address the film, interface and surface in one call with a common zero pivot and the substrate passive. Check each named intensity before comparing the unequal-weight sum.

## 3. Evaluation, inspection and cache control

In crystal and wrapper evaluation signatures below, `DomainSelection = str | tuple[str, ...]` is a single ID or a selection across one or more owners. Component hooks always receive one scalar ID. Heights have their existing signed structural-layer indices. `Trace = Callable[[DomainEvent], None]`.

```python
class DomainEvent:
    def __init__(self, domain_id: DomainSelection | None, owner: str, *,
                 action: Literal["reuse", "compute", "restack", "complete"],
                 reason: str, height: int | None = None,
                 termination: str | None = None,
                 coverage: float | None = None) -> None: ...

class DomainContext:
    @property
    def coordinates(self) -> tuple[RealArray, RealArray, RealArray]: ...
    @property
    def domain_id(self) -> str | None: ...
    @property
    def cache_domains(self) -> bool: ...
    def memoize(self, key: Hashable, compute: Callable[[], T]) -> T: ...

class SXRDCrystal:
    @property
    def has_coherent_amplitude(self) -> bool: ...
    def F(self, harray: ArrayLike, karray: ArrayLike, Larray: ArrayLike, *,
          domain_id: DomainSelection | None = None) -> ComplexArray: ...
    def F_surf(self, harray: ArrayLike, karray: ArrayLike, Larray: ArrayLike, *,
               domain_id: DomainSelection | None = None) -> ComplexArray: ...
    def evaluate_kinematic(self, harray: ArrayLike, karray: ArrayLike,
                           Larray: ArrayLike, *, domain_id: DomainSelection | None = None
                           ) -> KinematicAmplitudeResult: ...
    def F2(self, harray: ArrayLike, karray: ArrayLike, Larray: ArrayLike, *,
           domain_id: DomainSelection | None = None, cache_domains: bool = True,
           trace: Trace | None = None) -> RealArray: ...
    def materialize_domain_state(self, domain_id: DomainSelection) -> SXRDCrystal: ...
```

`iter_inc_domains()` streams complete named selections and their unconditional probabilities in deterministic order. Keys are canonical tuples. An ordinary crystal yields `((), 1.0)`. By default only positive-mass states appear. `include_zero=True` adds allowed zero-mass states. Generated heights are available through `height_distribution(domain_id=...)` for the resolved orientation.

`F2` with no selection averages all allowed realizations. For a partial selection S, filter the joint distribution to matching states and return Σⱼ pⱼ Iⱼ / Σⱼ pⱼ over those states. For example, a table containing only (A,X) and (B,Y) forces X when A is selected. For a fully specified allowed state, return its ordinary unweighted intensity even at zero population. A zero-mass partial request raises `ValueError`. An unknown name raises `KeyError`, and a forbidden or conflicting combination raises `ValueError`.

On a crystal, `F`, `F_surf` and `evaluate_kinematic` resolve the sole positive realization automatically when called without a selection. This is also when `has_coherent_amplitude` is true. With multiple populated states a coherent evaluation requires a selection resolving one realization. `materialize_domain_state` takes an unambiguous selection, including a fully specified allowed zero-weight state.

`F_surf` follows the same selection rule and preserves its existing surface-amplitude convention on ordinary inputs. On a selected mixed crystal it returns the selected decomposition's surface sum. Each `F2` call owns its cache for a fixed HKL input and model vector. The handler caches full complex component contributions by occurrence, incoming stack, selected material and evaluated coordinates. Shared sources can reuse internal motif work when their inputs agree. Providers receive an owner-scoped `DomainContext` whose `domain_id` is the selected scalar ID for that owner or `None` for a passive owner. Its memo table is also scoped to the incoming placement, evaluated coordinates, bulk/finite mode and request. A provider's key must include any relevant selected states or computation-specific inputs, e.g. the specific rotated HKL for an unshifted motif. Providers can thereby reuse motif work across translations. `T` is the type of the cached value. With `cache_domains=False`, `memoize` calls `compute` afresh, and the complete traversal bypasses optional amplitude shortcuts altogether. Release both cache levels on return or exception.

Trace events identify the logical owner path and complete current selection. Height events carry the signed physical layer number. For stacking, a restack event names the dependency that caused it. For termination-dependent components emit the termination/coverage when available, with one event per contributing termination if needed. A trace contains immutable snapshots. The caller can inspect complex amplitudes separately through selected `F` and `iter_height_amplitudes`. The flag and trace are evaluation options, never serialized.

## 4. SurfaceHeightDomains rework

Keep the existing registered wrapper and optimizer integration in `CTRincoherent`. It still owns the fitted `incoherent_fraction` and targets a rough surface by name. For each selected orientation it supplies the height distribution, efficient state stream, and independent complete-height materialization. The crystal handler applies orientation probabilities only after the wrapper has computed its conditional height intensity.

```python
class HeightPopulation:
    def __init__(self, layer_number: int, probability: float) -> None: ...

class IncoherentState:
    def __init__(self, index: int, probability: float, amplitude: ComplexArray) -> None: ...

class IncoherentF2Model(IncoherentModel):
    def F2(self, h: ArrayLike, k: ArrayLike, l: ArrayLike, *,
           domain_id: DomainSelection | None = None, cache_domains: bool = True,
           trace: Trace | None = None) -> RealArray: ...

class SurfaceHeightDomains(CoherentStateEnsembleModel):
    def __init__(self, crystal: SXRDCrystal, *, surface: str,
                 incoherent_fraction: float = 0.0, exact_layer_count: int = 10,
                 optical_reference: Literal["shared", "state_specific"] = "shared",
                 name: str = "incoherent") -> None: ...
    @property
    def coherent_model(self) -> SXRDCrystal: ...
    @property
    def has_coherent_amplitude(self) -> bool: ...
    @property
    def incoherent_fraction(self) -> float: ...
    @incoherent_fraction.setter
    def incoherent_fraction(self, value: float) -> None: ...
    @property
    def optical_reference(self) -> Literal["shared", "state_specific"]: ...
    @optical_reference.setter
    def optical_reference(self, value: Literal["shared", "state_specific"]) -> None: ...
    @property
    def dwba(self) -> SurfaceHeightDWBA: ...
    def target_surface(self) -> RoughSurface: ...
    def validate(self, *, forward_model: str) -> None: ...
    def height_distribution(self, *, domain_id: DomainSelection | None = None
                            ) -> tuple[HeightPopulation, ...]: ...
    def materialize_height_state(self, layer_number: int, *,
                                 domain_id: DomainSelection | None = None) -> SXRDCrystal: ...
    def iter_height_amplitudes(self, h: ArrayLike, k: ArrayLike, l: ArrayLike, *,
                               domain_id: DomainSelection | None = None,
                               cache_domains: bool = True,
                               trace: Trace | None = None) -> Iterator[IncoherentState]: ...
    def F2(self, h: ArrayLike, k: ArrayLike, l: ArrayLike, *,
           domain_id: DomainSelection | None = None, cache_domains: bool = True,
           trace: Trace | None = None) -> RealArray: ...
    def statistics(self, *, domain_id: DomainSelection | None = None) -> dict: ...
    def coherence_reconstruction_error(self, h: ArrayLike, k: ArrayLike, l: ArrayLike,
                                       *, domain_id: DomainSelection | None = None) -> float: ...
    def accumulate_states(self, context: KinematicIncoherentContext
                          ) -> tuple[RealArray, ComplexArray, float]: ...
```

**State inspection.** `height_distribution` returns normalized retained probabilities ordered by signed structural-layer number for one resolved orientation. These numbers can be negative at a finite boundary. `iter_height_amplitudes` streams complete crystal amplitudes with the bulk, underlying material, termination, and appropriate overlayer included exactly once. Use the existing `IncoherentState(index, probability, amplitude)` record; on this **new** iterator `index` is the physical layer number, even if optimized traversal visits heights out of order. The existing generic state interface keeps its source-defined index convention. `materialize_height_state` accepts a retained layer number and returns an independently evaluable coherent crystal. Each inspection call resolves one orientation using the crystal selection rules. Carry the signed layer number from the height source through the public iterator, trace and materializer. `statistics` and `coherence_reconstruction_error` are likewise conditional; keep the existing finite-boundary applicability of inventory statistics. The wrapper inherits the public `F2` dispatch shown above; its signature is repeated on the concrete class for review. Its public output is intensity-only (`has_coherent_amplitude=False`).

**Physical contract.** For each orientation obtain M₂ = Σ pₕ |Fₕ|², M₁ = Σ pₕ Fₕ, and the retained normalized mass using `accumulate_states`. For a legacy surface, the coherent endpoint is the live coherent amplitude at that orientation. For a finite-film boundary, it is M₁. Return (1−κ)|F_endpoint|² + κ M₂ for this orientation. Keep the legacy κ=0 shortcut. Distribution support and κ come from the current fitted model and can change between calls. Existing `KinematicIncoherentContext` methods remain conditional on their resolved crystal; they must never call a public mixed `F2` to obtain a coherent contribution. [Wrapper and two coherent endpoints](../../orgui/datautils/xrayutils/CTRincoherent.py)

**When roughness reduces to a local calculation.** Condition on the global state first. If all height dependence in a complete amplitude is confined to an additive term Aₕ, write Fₕ = B + Aₕ with the surrounding complex amplitude B fixed. The exact incoherent endpoint is |B + ⟨Aₕ⟩|² + ⟨|Aₕ − ⟨Aₕ⟩|²⟩. For uniform amplitude occupancy Aₕ = cₕ A with real cₕ, the correction is Var(cₕ)|A|². A binary occupied/empty patch of probability p has correction p(1−p)|A|². The same identity applies to a rigid shift or an allowed rotation using Aₕ(Q) = exp(iQ·Δrₕ) A(RₕᵀQ) in Cartesian coordinates; rotations may require another HKL evaluation. Use this shortcut only when material, scattering convention and surrounding stack support it. Combine contributions sharing the same ID before taking moments to retain their covariance. A changing termination, retained film inventory, or water placement can require a joint amplitude for the affected components. Keep the height distribution generated by the surface and stream those states. The reduced expression applies to the incoherent endpoint; the existing κ interpolation and its two coherent endpoints still apply. Validate against `cache_domains=False` before enabling an optimization.

**Two evaluation paths.** The cached legacy path reuses the common amplitude and streams flat surface corrections; the finite path streams protected material, retained/grown prefixes and terminations. The complete path starts each joint orientation/height realization from the source, resolves its cells, binds/restacks, and evaluates its coherent `F`. If the optimized finite-film planner cannot represent the selected transforms, use the complete evaluator. Resolve placements on pristine material and restack affected occurrences before evaluating that height. For the finite case use `surface_height_state(surface=..., index=...).crystal` on the resolved parent. The legacy case requires constructing the selected flat termination, film correction and attached water with the same sharp-film reference. Preserve separate mean-anchored overlayers in both cases. `cache_domains=False` also reconstructs the live coherent endpoint independently when legacy κ requires it. It cannot use the optimized prefix stream, dependency-pruning decisions, or cached state amplitudes as an oracle. [Finite-state constructor](../../orgui/datautils/xrayutils/_CTRsurface_states.py) · [Flat-state corrections](../../orgui/datautils/xrayutils/CTRfilm.py)

**Compatibility.** `PoissonHeightDomains` inherits these signatures and keeps its existing registry key and Poisson target restriction. The existing wrapper fit-vector contract (local parameters, then crystal parameters), errors, priors and registry config keep their ownership. `optical_reference` still controls DWBA field policy. Preserve height-only DWBA; reject the new affine-domain/DWBA combination in optimizer validation and at direct DWBA entry until optical-field semantics have been specified. A registered kinematic wrapper with fully serializable forward state can evaluate each materialized coherent crystal via `create_incoherent_model_from_config(resolved, wrapper.to_config()).F2(h, k, l)`. Use this as the generic fallback. A wrapper with additional live forward state must implement conditional evaluation or report the unsupported combination. [Existing DWBA wrapper](../../orgui/datautils/xrayutils/_CTRincoherent_dwba.py)

## 5. Private boundaries required for implementation

Keep the handler behind `SXRDCrystal`. These are proposed internal seams for ownership discovery, cached evaluation and independently rebuilding a reference state. Record types prefixed with an underscore here are implementation data: `_Owner` carries path, logical source and incoming dependency keys; `_DomainPlan` carries owners, the derived ID-to-row indices and compatible joint choices, consumer links and the conservative rebuild set. `ConditionalIntensity` is a callable from one resolved `KinematicIncoherentContext` to a real intensity array.

```python
class SXRDCrystal:
    def _domain_plan(self) -> _DomainPlan: ...
    def _reduce_domains(self, h: ArrayLike, k: ArrayLike, l: ArrayLike, *,
                        domain_id: DomainSelection | None, cache_domains: bool,
                        trace: Trace | None, evaluate: ConditionalIntensity) -> RealArray: ...

class KinematicIncoherentContext:
    def __init__(self, crystal: SXRDCrystal, h: ArrayLike, k: ArrayLike, l: ArrayLike, *,
                 domain_id: DomainSelection | None = None, cache_domains: bool = True,
                 trace: Trace | None = None) -> None: ...
    def _for_domain(self, domain_id: DomainSelection) -> KinematicIncoherentContext: ...
    def _component_context(self, owner: _Owner, h: ArrayLike, k: ArrayLike, l: ArrayLike,
                           *, bulk_attenuation: float | None = None) -> DomainContext: ...

class SurfaceHeightDomains:
    def _iter_states(self, context: KinematicIncoherentContext) -> Iterator[IncoherentState]: ...
    def _evaluate_F2(self, context: KinematicIncoherentContext) -> RealArray: ...
    def _materialize_legacy_height(self, resolved: SXRDCrystal, layer_number: int
                                   ) -> SXRDCrystal: ...
```

`_reduce_domains` uses the same allowed-state distribution and conditioning rules as the public API. It snapshots the current weights and creates one root context using the public `KinematicIncoherentContext` constructor above. For each compatible joint selection, `_for_domain` binds a child sharing the same request-local cache. A context retains the untouched input crystal and selection for fresh complete-state evaluation; its existing `crystal` and `coherent` accessors provide the selected geometry/decomposition lazily and require a resolved selection. With no height wrapper the callback returns |F_selected|²; with the wrapper the callback is `_evaluate_F2`. Both routes terminate at a coherent evaluator on a resolved state. `_iter_states` uses the parent context's caches in production. Calling the public iterator independently starts a new request. A full rebuild must start from pristine sources even after an optimized sibling or a failed evaluation.

## 6. Public entry points for text models and fit settings

```python
class SXRDCrystal:
    def toStr(self, showErrors: bool = True) -> str: ...
    def toRODStr(self) -> str: ...
    def toRODFile(self, filename: PathLike) -> None: ...
    @staticmethod
    def fromStr(string: str, atten: float | None = None, *,
                forward_model: bool = False) -> SXRDCrystal | IncoherentModel: ...
    def toFile(self, filename: PathLike, *, fit_settings: bool = False) -> None: ...
    @staticmethod
    def fromFile(filename: PathLike, *, forward_model: bool = False,
                 fit_settings: bool | None = None) -> SXRDCrystal | IncoherentModel: ...

class IncoherentModel:
    def to_config(self) -> dict: ...
    def toStr(self, showErrors: bool = True) -> str: ...
    def toFile(self, filename: PathLike, *, fit_settings: bool = False) -> None: ...
    def parametersToDict(self) -> dict: ...
    def parametersFromDict(self, data: Mapping, override_values: bool = True) -> None: ...

def create_incoherent_model_from_config(crystal: SXRDCrystal,
                                        config: dict) -> IncoherentModel: ...
```

The existing component text entry points gain the following proposed reader signatures for parsing a detached block directly.

```python
class UnitCell:
    @classmethod
    def fromStr(cls, string: str, *, crystal: SXRDCrystal | None = None) -> UnitCell: ...

class WaterModel:
    @staticmethod
    def fromStr(string: str, *, crystal: SXRDCrystal | None = None) -> WaterModel: ...
```

The whole-crystal reader resolves all unlabelled records in a scan that reserves explicit IDs followed by allocation in file order, before dispatching the annotated blocks to existing nested readers. A caller parsing an isolated block with unlabelled records supplies the destination via `crystal=` for the same allocation semantics. Without a destination, a detached reader accepts explicit IDs and legacy inputs, and raises `ValueError` for an unlabelled incoherent row. A detached block intended for a different crystal must use IDs chosen for that destination. Use the existing `UnitCell.domainsToStr(self)` and component writers for cell assignments. Write the operation, local occupancy, ID and amplitude scale on each owner's row. Reconstruct links from repeated IDs. For whole-component placements write `IncoherentComponent` rows immediately after the component occupancy, using the placement occupancy, reference-Cartesian matrix, reference-fractional translation, ID and a final `pivot=px,py,pz` in reference fractional coordinates. Strip these rows at the crystal parser before dispatching to component readers. Round-trip implicit and explicit termination ownership. Both file forms preserve attenuation and global reference cell/rotation. Explicit `atten` overrides the stored value when reading a string, and legacy text without attenuation defaults to 0.01. Crystal reads restore local rows and rebuild the derived ID index even when `forward_model=False`; `forward_model=True` also instantiates the recorded outer height model via the registry. Geometry-only callers retain an `SXRDCrystal` return. A missing wrapper record yields the crystal. Reject ROD export of ensembles the format cannot represent.

`fit_settings=None` preserves today's basename lookup and explicit-extension behavior. `True` requires the matching HDF5 companion, `False` reads text only. Writing with `fit_settings=True` emits the matching model fit definitions alongside the text. For a model-fit restart pair `toFile(path, fit_settings=True)` with `fromFile(path, forward_model=True, fit_settings=True)`. Reconstruct physical populations before restoring fit blocks for the respective sets of alternatives. Missing or mismatched requested companions and unsupported records fail explicitly. Optimizer-owned constraints are separate from model fit parameters; their restart entry points follow.

For standalone and surface-owned water, extend `WaterModel.toStr` and `WaterModel.fromStr` to write/read the same local `Incoherent` rows. Consume those rows before parsing the existing water parameter line. The same crystal-wide allocator serves unlabelled water rows and unlabelled unit-cell rows. Existing water text yields empty domain lists.

## 7. Other public signatures in the fitting plan

These interfaces complete the mixed-mode seed and later fitting milestones. Type shorthand: `RodID` is the existing `ctr.ctr_id` tuple, `Widths` is `ResolutionFunction | Mapping[str, ResolutionFunction]`, and `Grid` is `Mapping[RodID, ArrayLike]` of source L coordinates in r.l.u.

```python
class CTR:
    def __init__(self, hk, l=None, sfI=None, err=None, phi=None, *,
                 reduction=_DEFAULT_REDUCTION, scan_geometry=None,
                 resolution_labels: Sequence[str] | None = None, **keyargs) -> None: ...
    @property
    def resolution_labels(self) -> tuple[str, ...] | None: ...
    @resolution_labels.setter
    def resolution_labels(self, labels: Sequence[str] | None) -> None: ...
    def toNXdict(self) -> dict: ...
    @classmethod
    def fromNXdict(cls, nxdict, *, angle_units=None) -> CTR: ...
    def get_scale(self, xtal, omitErrors=False, lognorm=False) -> float: ...
    def scaleToXtal(self, xtal, omitErrors=False, lognorm=False) -> None: ...

class CTRCollection:
    def generateCollectionFromXtal(self, xtal, samples=None, lrange=None) -> CTRCollection: ...
    def get_scale(self, xtal, omitErrors=False, lognorm=False) -> float: ...
    def scaleToXtal(self, xtal, individual=True, omitErrors=False, lognorm=False) -> None: ...

class CTROptimizer:
    def set_resolution(self, resolution: Widths | None, calculation: str | None = None,
                       *, grid: Grid | None = None) -> None: ...
    def fit_resolution(self, resolution: ResolutionFunction, lower_bounds,
                       higher_bounds, calculation="sample") -> None: ...
    def add_linear_constraint(self, name: str, coefficients: Mapping[str, float], *,
                              lower: float | None = None, upper: float | None = None) -> None: ...
    def add_constraint(self, name: str, parameter_names: Sequence[str],
                       function: Callable[[Mapping[str, float]], float], *,
                       lower: float | None = None, upper: float | None = None) -> None: ...
    def remove_constraint(self, name: str) -> None: ...
    def constraintsToDict(self) -> dict: ...
    def constraintsFromDict(self, data: Mapping, *,
                            functions: Mapping[str, Callable[[Mapping[str, float]], float]]
                            | None = None) -> None: ...
    def get_inequalconstraints(self) -> RealArray: ...
    def get_nic(self) -> int: ...

class UnitCell:
    def addFitParameter(self, indexarray, limits=(-np.inf, np.inf), **keyargs) -> Parameter: ...

class SXRDCrystal:
    def addFitParameter(self, parameter=None, limits=None, *,
                        incoherent_domain: DomainSelection | None = None,
                        **keyargs) -> Parameter: ...
```

- **Resolution.** Single functions and `None` keep their existing roles. Mappings are fixed-width models keyed by per-point labels; a source grid is valid for kinematic `"convolve"`. Validate all measured labels and rod IDs. Widths use measured central angles in radians. Evaluate the mixed `F2` on the per-rod source nodes, integrate normalized kernel rows, take one square root, then use the original CTR's scale group. Independent coincident observations remain distinct. Preserve same-point labels and omit them on synthetic plot grids. Mapped `"sample"` groups quadrature calls by label. The normal fit path deep-copies inputs, so assign labels before constructing the optimizer. `CTROptAngleCorrection` inherits these methods.
- **Plots.** Honor `has_coherent_amplitude` first when present. A resolved complex crystal can return phase; an unresolved model supplies `sqrt(F2)` and no phase. Existing F-only crystal-like objects retain their fallback. Forward scaling flags by name.
- **Lattice targets.** `UnitCell.addFitParameter({"lattice": "c"}, limits=..., name=...)` accepts a, b or c in Å. `SXRDCrystal.addFitParameter` maps each owner name to `{"cell": selector, "lattice": axis}`, with `unitcell`, `top`, `bottom`, `terminations` or a specific termination role as supported by the owner. Accept `initial` through existing keyword settings. Validate all targets up front, apply one linked absolute length to the material sources, then rebuild reference transforms and placements with fractional atom coordinates fixed. Existing atom tuple selectors and relative factors retain their meanings.
- **Constraints.** Require at least one finite bound. Resolve all names at preparation. Emit lower then upper residuals in registration order following existing DW constraints. A callable receives only its named parameters; save references by constraint name and require explicit function rebinding on import. Restoring definitions validates atomically and requires reprepare. `constraintsToDict`/`constraintsFromDict` supply the optimizer-owned companion subtree; the fit script stores/restores it along with measurement labels, resolution and scale configuration. The file methods in section 6 persist model-owned state.

## Review checks

1. Load the four-line cell from the plan; its two incoherent alternatives must agree for the equal coherent mixture. Change the coherent weights and use an asymmetric off-specular fixture to distinguish them. Explicitly exercise reflection, translation, matrix direction and bulk–film interference. Verify the B-frame conversion against the four named legacy queries, a non-orthogonal reference and a nonzero pivot.
2. Load two unlabelled rows on each of two owners and verify four distinct string IDs and four product-weighted realizations. Overwrite corresponding IDs, verify two linked realizations, then unlink with fresh IDs. Check conflicting local weights, a late explicit name colliding with the next generated name, a quoted name with spaces, a numeric-looking ID such as `"01"`, the [A,B]/[A,C] partial link, and exact persistence in both text formats. Check canonical singleton keys, forbidden combinations, conditional intensities, explicit zeros and the empty selection on an ordinary crystal. Compare `iter_inc_domains()` with explicit enumeration.
   Repeat with `("surface", "water")` bound to a different local row for the same ID. Check the four motif lists and separate occurrence placements after deep copy and text round trip. At nonintegral specular L compare the complex phase for a translated water state against its independently materialized result. Also exercise unbound water following a changed terrace height.
   Set local tilt fractions to 0.5/0.5, fit explicit crystal fractions from 0.7/0.3, and round-trip both levels independently. Clear the fit assignment and table, then check the original local mixture. Compare a binary occupied/empty patch with explicit full-state intensities at nonzero complex bulk amplitude and at both κ endpoints. Verify default fit bounds, rejected bounds, sole-positive `F()`/plotting and recovery of a conditional split after a zero remainder. For common amplitude 1 and patch amplitude 2 the 50/50 binary mixture must give 5.
3. For each legacy/finite height model compare the fast and complete-state amplitudes per physical layer, then `F2` at κ = 0, an intermediate value and 1. Include linked orientations, changed termination coverage at fixed height, attached water and a mean-anchored overlayer. Check A→B→A, exception cleanup, and bulk/termination call counts with both cache settings. Match results by (selection, signed layer number), including a negative height. Compare a registry-restored kinematic wrapper with the same wrapper explicitly applied to each materialized crystal.
4. Pass the restored wrapper through both optimizers with per-point resolution; compare the seed on the original grid with one scale per rod. Use the frozen manual 5,596-point result and the [five-minute benchmark protocol](ctr_domain_parallel_implementation_plan.md#before-and-after-each-performance-sensitive-landing) for the native comparison. Report numerical differences, paired runtimes and API opportunities above 10% separately.
