# Changelog

This is the changelog for the software orGUI, written by Timo Fuchs


## [Unreleased] (2026-07-19)

Other user-visible changes:

- `ctr_fitting` accepts prepared kinematic form factors, a separate
  `dwba_cache_bytes` budget for complex form factors, a temporary
  `dwba_field_cache_capacity` in entries and an optional `slab_skip_rtol`
  for DWBA and XRR. Native DWBA tables grow on demand up to 32 MiB per fit.
  Use `estimate_ctr_cache_bytes()` to size the amplitude and form-factor budgets
  and `ctr_fitting_info(since=...)` to check misses and capacity limits.
  Fits also reuse compatible DWBA angle
  grids, XRR stacks and measured resolution weights across matching scans.
  Multi-rod DWBA fits share domain preparation across rods and reuse
  unchanged dry terrace profiles and packed atoms across parameter trials.
  A separate `dwba_work_bytes` budget (64 MiB by default) enables fit-local
  reuse of domain material, water placements and height intensities.
  Changing only the incoherent fraction can reuse both intensity endpoints.
  DWBA fits now reuse Vlieg conversions and matching finite-film domain
  intensities. For dry finite films with common domain placements, the
  fit builds optical profiles directly from the selected material and
  reuses unchanged component planes. Native workers share wave and form-factor
  calculations across optical media.
  For dry films without incoherent domains, XRR and DWBA reuse the optical
  snapshot checked during a fit update. Kinematic fits can validate a single
  Maxwell cap directly from the proposed film density.
  Check `ctr_fitting_info()["dwba_work"]` for cache activity.

- XRR and DWBA now average complete terrace profiles for shared fields
  even without added material. This removes a density spike at Maxwell
  contacts and a jump in reflectivity at zero edit strength. Attached
  water retains its contact at zero erf cap density, and the native solver
  accounts for each terrace's water only once. Recheck shared-field fits
  near reconstructed film edges, including fits without a cap.

- Optical layers and water can follow a cap's outer edge on each terrace
  in XRR and DWBA. Attached layers share a tanh transition by default.
  Choose `interface="erf"` for a Gaussian contact or `share_interface=False`
  to fit separate transitions.

- XRR and DWBA optical layers can fit an independent inner width or a
  Maxwell transition at the film top. Use `add_layer` to fix the outer
  position or the deposited amount and `layer_summary` to inspect each
  terrace. Existing layers retain the shared Gaussian width.

- `CTROptimizer.toFile` and `fromFile` save and restore constraints, scale
  policies, forward calculations and resolution settings alongside the crystal.
  Unevaluated unit-cell and optical-layer parameters now reload without warnings.

- Fit companions store model sources and CTR data files relative to the
  companion, so projects stay valid when moved to another drive or mount point.
  Without a relative path only the file name and SHA-256 are kept, with a warning.
  Older absolute paths are still read, and a missing data file only warns.

- XRR and DWBA now center optical slabs on atomic planes inside stacking
  intervals and conserve their integrated dispersion and absorption when
  slab widths change. This corrects film thickness and interface offsets
  in strained stacks. Recheck fits that used the earlier optical reference.

- Finite Skellam and Poisson surfaces now check the full native reference-slab
  thickness before applying a reconstructed termination. Collapsed labels in
  older surface files could otherwise remove more material than survives near
  exhaustion, causing negative optical film density and failures in XRR and
  optical-overlayer calculations.

- CTR models support named atomic sublattices and terminal `SublatticeFilm`
  branches sharing one epitaxy interface. Each branch can have its own film
  width and Poisson or Skellam surface profile. Atomic assembly is shared by
  kinematic scattering, density, optical profiles and DWBA; version 3 model
  files retain the parent atom table and branch memberships.

- Use `Film(..., endpoint_layers=40)` to keep a film's terminal layer fixed
  while refining interface width and skew. `preview_fixed_terminations()`
  and `with_fixed_terminations()` convert a selected crystal snapshot.
  Fixed models use v2 `.xtal`, `.xpr` and optional `.h5` fit records.
  Older models keep their nominal width and rounding behavior.

- CTR fits reuse film termination sets during structural updates and share
  stack geometry across rods within a trial. Native kinematic calculations
  batch finite cells, skip zero-weight contributions and use a finite
  geometric series for uniformly repeated layers.

- CTR fits reuse convolution weights and skip unused source points. Gaussian
  convolution now extends five standard deviations to either side. Pass
  `gaussian_cutoff=None` to `set_resolution` or `fit_resolution` for the full
  grid. Use `cache_entries` to set the convolution memory budget and
  `quadrature_order` to adjust the sample count in sampling mode.

- XRR and DWBA now propagate through a repeating layered substrate. This
  removes fringes from the artificial bottom interface and sums the bulk
  DWBA amplitude over the same infinite crystal.

- XRR and DWBA merge optically identical slabs during propagation. Use
  `slab_skipping(rtol)` to fit with a relative tolerance on both delta and beta.

- Legacy surface terminations recover missing optical planes from matching
  film atoms, correcting artificial density gaps in XRR and DWBA profiles.
- XRR and DWBA now conserve each material's areal density when partially
  coupled epitaxial lattices place their planes at different depths. Their
  optical predictions approach full strain coupling continuously.
- Smooth water defaults to slab propagation in XRR and DWBA. `set_default_slab_size` sets the shared resolution in angstrom (initially 0.25), and `crystal.dwba.profile.slab_size` overrides it per crystal. Select `water_solver="native"` for the original analytic or numerical water reference. `StratifiedProfile.from_function` also accepts user-defined depth-dependent optical constants.
- `crystal.dwba.profile` stores film extensions, density increases and smooth
  added layers on the crystal. XRR and ordinary DWBA use the same edited
  optical slabs. `CTROptimizer(crystal, measurements, calculation="xrr")`
  reuses the crystalline contribution during optical-only fitting.
  For relative reflectivity, XRR fits and `profile.validate_dwba` accept
  `scale_policy={"R": "scaled"}` per rod or `{"R": "global"}` for a shared scale.
  Model files retain the edits and the optional HDF5 companion retains fit settings.
  Film extension and zero-offset film-top caps meet the last occupied optical
  slab, including for films with attached water.
  Pure XRR fits evaluate only the surface reflection amplitude for each stack.
  DWBA evaluates atomic form factors only in slabs containing those atoms,
  while retaining the optical contribution of every slab.
  The native kinematic structure factors, layered DWBA scattering, and
  XRR and DWBA slab solvers run serially by default. Use
  `with ctr_threads(n):` to set a limit for one fit. Use
  `set_default_ctr_threads(n)` or `ORGUI_CTR_THREADS` for a process default.
  A limit of 0 requests automatic thread selection.
  The context reuses native workers across kinematic, DWBA, XRR and optical
  profile calculations. Kinematic workers process contiguous ranges in
  blocks of up to 256 points. Bulk and finite cells share cached form factors.
  Use `cell.prepare_form_factors(h, k, l)` before a fit and pass the table
  to `CTRuc.use_prepared_form_factors(table)` for read-only reuse.
  Wet-film fits support sharp and smooth liquid references and account for
  displaced water during growth. For local incidence in absorbing media, the
  field solver now selects the inward propagating substrate wave even when
  the substrate absorbs less strongly than the incident liquid.
- Stationary integration and rocking-curve reduction now save variable-length
  text metadata without compression. This avoids a Blosc crash during saving
  and keeps the selected compression on numeric counter arrays.
- CTR models can name incoherent unit-cell and water motifs, link orientations
  across placed components, and fit their crystal-wide populations. Kinematic
  surface-height calculations expose complete amplitudes at signed heights.
  Kinematic fits with finite film boundaries now reuse each atomic motif
  across translated height placements that share the same linear transform.
  Wrap repeated kinematic objectives in `ctr_fitting(threads=4)` to reuse
  unchanged component amplitudes across rods and fitting iterations.
  Fits can link material lattice lengths and use measurement-specific resolution
  widths while retaining one fitted scale per rod.
- DWBA can mix named orientations that preserve the surface normal at fixed
  beam geometry. Water attached to a dissolving film follows each terrace
  down to the exposed substrate, including in state-specific DWBA.
- Automatic UB assignments require a significant rocking peak in raw photon
  counts and a localized increase at the refined detector position. The count
  test uses the fine centroid curve's pixels and frames before detector
  background subtraction. The dialog uses the projected corners of the δ/γ
  acceptance interval to size both detector ROIs by default, with a manual
  pixel-size override under Peak refinement. The false-positive limit
  accounts for the rocking widths and apertures tested.
  Matching the calculated structure-factor intensity ratio is now opt-in.
- Automatic UB search and calculated Bragg reflection addition can exclude
  peaks above or below the sample horizon using surface-frame gamma.
- Automatic Bragg options now express detector and rocking tolerances in
  degrees and use one multiplier for broader UB retries. Manual retry limits,
  Q-scale estimation and refinement windows are available under Advanced
  settings. The status dialog can abort a running search and retain reflections
  already accepted.
- CTR measurement schema 4 publishes correction-named ROI counters, their
  one-sigma errors and the applied divisors under each measurement. Scripts
  reading `ctr_curve_v3` should use `structure_factor_input` and the result's
  normalization and illumination groups. New rocking data require a v4 reader.
  The stored counters are renamed: `croibg`, `ctr_croibg` and `croibg_bgimg`
  are now written under names that list their applied operations, for example
  `croibg_ps`, `croibg_p` and `croibg_bgimg_ps`, and each dataset's
  `applied_corrections` attribute states the corrections. Unsuffixed names
  occur only in files written by earlier versions.
- New `F2_hkl` values use a relative scale. Calibrated results can also
  provide bare photon yield (`croibg_q`) and canonical flux reflectivity
  (`R_hkl`). Rocking points require valid detector acceptance for F² and R.

- Stationary structure factors and flux reflectivity use the physical
  glancing angles for tilted surfaces. Detector NaNs are excluded from
  measured pixel counts, and strip-scaled reference backgrounds propagate
  their own counting uncertainties.
- Rocking reductions use the extraction's detector calibration and all four
  clipped ROI edges for the CTR acceptance. Incomplete motor windows and
  invalid widths are flagged per point. Full fixed-pixel curves can be
  reopened and integrated by pixel ROI index.
- One-pixel ROI widths and heights now select the nearest detector column
  or row. Previously, a fractional centre above 0.5 could select the
  preceding pixel and leave rocking `F2_hkl` and its error undefined.
  Re-extract affected curves from the detector images before reducing them.
- Rocking reductions flag windows spanning a motor reversal or a missing
  motor position. Window normalization summaries report the frame divisors
  actually used. Fixed-pixel flux reflectivity uses the external detector ray.
- ROI subtraction marks the signal and its error as missing when requested
  background strips contain no usable pixels. Moving-arm pixel polarization
  uses the extracted ROI bounds. An undefined polarization correction leaves
  the measured photon yield available.
- Calibrated stationary reflectivity plots for schema-3 files recover the
  photon yield using the geometry factors applied by the historical writer.
- Database Save As copies the values of externally backed virtual datasets
  into the destination file. Same-file virtual datasets retain their layout.
  Failed integration writes and window replacements preserve previous
  results, and deleting the default result selects an available sibling.

- Calibrated stationary and integrated rocking results now offer **Plot
  absolute reflectivity** in the database, with propagated counting errors.

- Rocking ROI extraction can use a peak half-width in motor degrees for each
  predicted peak. It reads the images needed across the selected lines and
  stores covered samples in dense-shaped HDF5 arrays. The Config menu now
  includes a shared ROI integration RAM limit in MiB.
- Bragg searches and CTR calculations now read atomic scattering factors
  with XrayDB 4.6's compressed database as well as older JSON databases.

- The View menu now lets you turn off **Automatically plot rocking scans**.
  Extracted curves are still saved to the database.

- CIF import for surface terminations and symmetry models now reads
  anisotropic displacements given as dimensionless `_atom_site_aniso_beta_ij`,
  the form exported by ICSD, converting with
  `U_ij = beta_ij / (2 pi^2 a*_i a*_j)`. Such files previously reported missing
  displacement data. When several forms of one tensor are published, U, B and
  beta must agree.

- ROI integration now collects polarization factors during image extraction,
  reusing mask-repair acceptance instead of repeating repair for every frame
  after the progress bar closes. An optional ROI-center polarization method
  provides a faster approximation; per-pixel averaging remains the default.

- Added an executable RuO2/TiO2 dissolution notebook with five material-inventory
  stages, native density and paired CTR plots, and checks for complete RuO2
  removal while preserving the original TiO2 interface.

- Epitaxy interfaces now register both independent lattices at the same fixed
  structural-layer reference. This removes skew-dependent depleted/overfilled
  interfaces under partial strain coupling, including artificial interfaces
  between identical materials. Substrate domains, statistical occupancies and
  Film layer counts are preserved; affected upper positions and kinematic/DWBA
  predictions change. Reevaluate affected saved fits. Old generated-domain
  caches rebuild automatically; saved parameters and numerical tolerances stay
  unchanged.

- Finite-film ensemble averaging retains the complete protected substrate once
  at its original coordinates and weights, including signed interface terms.
  Unrelated surface-distribution changes no longer duplicate and probability-
  weight those records. Substrate/interface parameters remain active, and
  explicit finite substrate Films can still dissolve.

- Optical-profile coalescing now places a merged plane at its lowest nonzero
  contributor, preserving signed reference shares and wholly empty groups.
  Exactly zero interface subtraction records no longer shift occupied optical
  centers when numerical support expands. This corrects affected native and
  ensemble DWBA amplitudes without changing atomic populations or tail budgets.

- `SurfaceHeightDomains` and `PoissonHeightDomains` now evaluate native DWBA
  terrace ensembles through their public `dwba` API and `CTROptimizer`.
  Complete substrate-film-surface amplitudes retain interference within each
  state, with native probabilities, partial coherence, polarization channels,
  orientational domains, and intensity-first resolution broadening. Persisted
  `shared` and `state_specific` optical-reference policies distinguish averaged
  fields from separately solved terrace fields. Shared-field preparation handles
  floating-point-coincident state/reference boundaries without moving averaged
  optical interfaces or discarding resolvable state-reference splits.
  Shared-field evaluation reuses complete common amplitudes and a native
  terrace-correction basis where applicable. Evaluation batches reuse state
  preparations, atom packing, and fields across channels and rods without
  retaining stale fitted parameters.
  Identical cell optics are shared across terrace snapshots. Small batched
  scans also reuse finite-film scattering across polarization and damping
  controls, with bounded native storage and separate substrate calculations.
  The native layered kernel reuses lateral atomic sums and depth phases within
  each evaluation, accelerating new fit proposals as well as repeated calls
  while retaining distinct scattering parameters, optical media and signed
  contributions (up to floating-point summation roundoff).
  Private terrace field caches are released at batch exit to reduce memory
  retained between fit proposals.

- Added `SkellamSurface` with elapsed time and upward/downward event rates.
  Its recentered integer-layer profile preserves mean layer coverage, with
  explicit probability and material-moment tail tolerances and exact
  compensated Poisson limits. Physical mass conservation additionally requires
  equal inventories in transported layers. The model supports fitting, native
  saves, termination banks, attached water, crystallinity, and coherent DWBA.
  `SurfaceHeightDomains` adds opt-in kinematic domain averaging for either
  Skellam or Poisson surfaces; existing Poisson and interface models keep their
  behavior.

- DWBA's field cache now defaults to 16384 entries and supports a configurable
  capacity. Dense requests larger than that capacity remain valid even when
  required fields are evicted from the persistent cache; scattering amplitudes
  and prepared-scan validity are unchanged.

- Structural layers can override the unit-cell crystallinity, including internal
  planes in whole-cell surface terminations. Kinematic and DWBA amplitudes apply
  each layer's order to its own contrast while preserving physical density and
  the optical reference. Layer overrides support fitting and text/HDF5 saves;
  existing models retain their cell-wide default. `PoissonSurface` and
  `EpitaxyInterface` can additionally own independently fitted Poisson/Skellam
  order-recovery profiles alongside occupancy distributions. Order follows
  local terrace/interface depth, including buried film layers, with occupancy
  counted once; profiles persist in text/HDF5 models.

- Multi-plane surface terminations now retain internal optical-plane geometry
  independently of their stacking selector. DWBA reference shares conserve
  each group's integrated electron inventory through strain and slab assembly;
  native saves retain the plane geometry. This corrects underestimated optical
  reference density in earlier termination models. Affected DWBA fits and
  crystallinity-to-disorder conversion fractions need reevaluation.

- New native `SkellamSurface` and `PoissonSurface` objects default to complete
  dissolution through all finite Films below the target surface;
  omitted `boundary` and `boundary=None`
  are equivalent. Explicit `FiniteFilmBoundary(films=...)`
  restricts the removable upper sequence; `boundary=LegacySurfaceBoundary()` and old saved models
  without boundary metadata retain legacy surface corrections. This changes
  the default physical model for newly constructed surfaces. It removes finite
  Film inventories, including their mixed-interface populations, while protecting
  the semi-infinite bulk. With a finite boundary,
  `SkellamSurface.terrace_distribution()` now returns the parent distribution
  even when its support extends below the underlying Film.
  Exhausted probability, material inventories, realized
  height moments and numerical tail certificates are exposed explicitly. Native
  kinematic and DWBA calculations support coherent/incoherent mixing. DWBA now
  evaluates bare-bulk states correctly on shared multilayer optical fields.
  Kinematic evaluation reuses native material amplitudes across heights and
  evaluates the protected bulk once. DWBA batches reuse state snapshots and
  packing, share wavefields on the common optical grid where requested, and
  release private caches on exit. State-specific optics retain distinct fields.
  Overlayers remain at the realized mean front height as common contributions
  in every state, preserving native weights, domains and optical references.
  They are not removed with the underlying Film. Separately stacked water works
  with coherent and state-specific DWBA; shared analytic-water fields remain
  unsupported.

- Copying plots to the clipboard works with silx 3.1.3 and PySide6 again.
  The main plot takes a single snapshot including the colorbar. If the snapshot
  fails, orGUI reports the error and stays open so the copy can be retried.
  PNG buffer exports used by copying and printing retain the colorbar.

- Water models now support terrace-following attachment to `PoissonSurface`,
  correlated kinematic height domains, and DWBA with a semi-infinite water
  incident medium. The public physical families are `step` (including an
  optional A0 adsorbed layer) and `layered`, with independent O + 2H factors.
  A separate `optical_reference="tanh"` setting uses exact complex Epstein
  amplitudes for s-polarized effective interfaces, including Poisson terrace
  onsets. `optical_reference="erf"` supplies a full
  numerical confirmation reference for the same physical density and factors;
  sharp interfaces support s and p; analytic tanh explicitly requires s.
  Old family names `tanh`, `erf`, `1layer`,
  `1layer_O`, `layered_O`, and `1layer_s_O` are deprecated but remain readable.
  Versioned text/HDF5 settings preserve their imported conventions, including
  inactive A0 in old plain-step files. Shared density/amplitude formulas fix legacy oxygen-profile
  inconsistencies. Saved models and fit settings retain owned water.
  A RuO2/TiO2 notebook compares density and local 00L reflectivity through L=3.
  Analytic tanh interface composition avoids ODE integration and keeps
  molecular layering out of the optical background. The comparison notebook reports
  first/reused timings, tanh/erf differences and numerical convergence.
  A companion layered-water notebook varies cumulative broadening at fixed,
  literature-motivated 2.8 Angstrom spacing and compares density with 00L
  reflectivity through L=3.
  A four-case notebook compares dry, step, step plus one adsorbed monolayer,
  and layered water, with explicit coverage normalization, density profiles,
  full 00L/01L/11L CTRs, and a separate water-only signal.
  Its atomically flat counterpart preserves mean film thickness and compares
  water sensitivity against the rough-surface calculation.
  Sharp/tanh water DWBA now uses closed-form step/adsorption transforms and
  the infinite damped Hosemann sum, with constant optical wavevectors on each
  terrace's water side. No profile slicing, layer enumeration, or quadrature
  occurs on these fitting paths; the solid retains its native DWBA kernel.
  A benchmark covers all four models on rough and flat surfaces, with optional
  erf references and fit-like updates.

- Unit cells support a fitted `crystallinity` amplitude fraction in [0, 1].
  Film, interface, and Poisson-surface layers inherit their source material's
  value; removed material retains the underlying source's crystallinity.
  Kinematic amplitudes and DWBA atomic-minus-reference contrasts scale while
  optical profiles stay fixed. Text models and HDF5 fit settings preserve the
  parameter, and older models default to fully crystalline material.

- CTR models can use `SXRDCrystal.from_stack` for validated bottom-to-top
  sequences of films separated by epitaxy interfaces, with `Film(width_layers=...)`
  for nominal structural-layer widths. Evaluation rejects overlapping interface
  supports, and native text/HDF5 fit settings preserve this validation policy.
  The existing constructor retains its behavior; terminal surface models and
  overlapping multi-material transitions remain outside the strict API.
  Explicit layer transitions can connect differently labelled descriptions of
  the same adjacent layer geometry. Lower registration follows physical plane
  correspondence even when numeric labels are exchanged; unequal layer counts
  still require a separate interface model.

- Mu/reflectivity-scan ROI trajectories now keep the scan theta fixed instead
  of imposing equal incident and exit angles. Stationary and rocking overlays
  therefore agree for tilted rods, including 00L with nonzero phi/chi. The
  machine-parameter dialog accepts signed chi and phi from -360 to 360 degrees.

- Rocking extraction preallocates final HDF5 counter arrays and fills them
  directly during image integration. A persistent worker pool overlaps bounded
  frame buffers with writing; the shared array budget includes both buffers,
  worker counters and the write transpose. Correction finalization no longer
  rewrites raw counters or resizes every curve tile. Completed-line publication,
  masked-row filtering and numerical results are preserved.

- Rocking-curve reduction reuses stored detector geometry and correction
  metadata across batches, reads only the correction arrays it needs, and
  batches detector acceptance geometry. This removes repeated setup and I/O
  when integrating with "Keep stored correction" while preserving the
  framewise corrections and propagated errors.

- Failed or cancelled rocking integrations remove unpublished data and refresh
  the database tree even when no line completed, preventing crashes from stale
  staging entries. Scan metadata is published with the first completed line;
  existing completed lines remain available. Rocking and stationary integrations
  validate normalization and footprint inputs before image extraction, so missing
  exposure/monitor data or invalid correction settings fail before long jobs run.

- Stationary and rocking scans now share edits to integration lines by default.
  Loading a configuration with lines saved for only one mode populates both
  modes, including existing databases with stationary lines and an empty
  rocking list. Distinct nonempty saved lists remain intact until edited.

- CTR surface construction can enumerate distinct bulk terminations from
  Miller indices or a full surface matrix, with inspectable layer sequences,
  equivalent cuts and automatic translation bounds. CIF import preserves
  partial occupancy and published displacement values; mixed-species and
  inconsistent Wyckoff-orbit properties now fail explicitly. Isotropic reduction
  of anisotropic data requires an explicit choice. Source-preserving defaults
  can change calculated intensities; explicit occupancy/B overrides remain
  available for reproducing older uniform assignments. Miller-based construction
  now defaults to a perpendicular surface c with an explicit lateral stacking
  translation, supported by bulk/film scattering, interfaces, Poisson height
  states, density and DWBA. This changes reciprocal indexing: use
  `cell_mode="lattice"` to preserve the old basis, or transform HKL when migrating.
  Full matrices retain their geometry unless surface mode is requested. Native
  files preserve the repeat; ROD/SUR export rejects unsupported lateral repeats.

- Expanding SPEC measurement groups with empty column labels no longer crashes
  the file browser. Unnamed entries appear as disabled placeholders while named
  counters remain available; the source file is left unchanged.

- Fixed the integration-curve delete/hide dialog for Qt6.

- Fatal OpenGL paint errors are reported after the failing callback returns, with
  OpenGL redraws paused so the error and database-save dialogs do not trigger
  recursive paint failures. Use `--no-opengl` to launch with matplotlib despite
  a saved OpenGL preference; the saved selection is left unchanged.

- Sample-interception batches now use a native C++ kernel for all named
  analytical and measured beam profiles with rectangular, circular or polygonal
  samples. Native frame workers run with the Python GIL released; automatic
  worker selection avoids thread overhead for small or aligned calculations.
  Progress and cancellation remain available between bounded batches. Native
  adaptive quadrature handles difficult panels and propagates numerical profile
  integration errors. Custom and other SciPy distributions, and frames the native
  calculation cannot resolve, retain the Python/SciPy fallback and its numerical
  tolerance checks.

- HDF5 database I/O errors reported from native cleanup no longer take the
  GUI's fatal-exit path. orGUI disables the failed database, clears its views
  on the GUI thread, and asks the user to reconnect the drive and create or
  open a database. Integration controls remain usable after an aborted job;
  database locations and integration calculations are unchanged.

- Reciprocal-space mapping skips detector-tile/grid calls already proved
  empty, reducing native thread overhead on multi-grid jobs while preserving
  map values and resumable checkpoint coverage.

- Legacy flux normalization is deprecated and scheduled for removal. Its
  density and monitor-product controls are hidden and disabled in the GUI;
  only relative and calibrated total-flux modes can be selected. Imported
  configurations, saved curves and prepared jobs retain their numerical
  behavior and log a deprecation warning when legacy normalization runs.
  Frame normalization remains unchecked by default.

- Opening a prepared reciprocal-space reconstruction job in a fresh session
  preserves its primary monitor and normalization mode in the correction
  editor when restoring the saved correction switches.

- Startup checks pyFAI's strided detector-coordinate equations against an
  independent calculation. If the check fails, a warning recommends
  reinstalling numexpr and appears as a popup in GUI mode. orGUI attempts a
  best-effort workaround with contiguous inputs; correct results are not
  guaranteed.

- Preparing reciprocal-space reconstruction jobs, previewing settings and
  checking status no longer evaluate the full-scan footprint correction.
  Preparation validates and freezes its inputs; execution computes the factors
  with progress and cancellation. Status distinguishes pending evaluation from
  recorded factors.

- Prepared reciprocal-space maps preserve custom azimuth counters and embed
  measured footprint profiles, including their saved alignment. Explicit
  file-backed profiles support a relative base and content checksum. Preview
  and saved-job status distinguish requested, resolved and recorded illumination
  and explain why older jobs retain their original scale.

- Sample-shape footprint settings now follow shape, azimuth and angular
  alignment. Centred rectangles and polygons use one parallel omega reading;
  circles need no orientation. A collapsible Off-centre sample section retains
  the separate placement references and opens when nonzero offsets are loaded.
  The exact 2D overlap editor can set the beam-parallel omega and rotation
  sign from a real-space crystal direction using the current lattice and U matrix.
  Incidence and azimuth default to acquisition/config
  angles named explicitly as mu and omega = -th in the dialog, with counter or
  fixed-value overrides behind a manual override button.
  Existing angle representations and numerical conventions are preserved;
  the surface-normal confirmation checkbox is removed. Applied footprint angles
  and alignment references are saved for correction replacement.

- Correction dialogs reopen with their controls intact when OpenGL plotting
  is enabled, while retaining the selected plotting backend. Loading HDF5
  calibrations also strips nested NeXus attributes before passing settings to
  pyFAI, avoiding the spurious detector-configuration error.

- Beam profile and sample-shape corrections now share one tabbed editor.
  Rectangular sample dimensions are entered once, and both beam profiles,
  geometry and diagnostics use the same settings. Cancel restores all tabs.
  A live 2D beam-density/sample-outline preview stays on the right, with
  independent scan-readout or manual incidence/azimuth controls. Settings and
  scan/frame changes refresh it while the dialog is visible and either it or
  the main orGUI window is active, without requiring a click back into the
  dialog after image navigation. Preview overrides do not alter the applied
  correction settings.

- UB calculation accepts fixed scalar omega values from scans with constant
  theta, avoiding an indexing error when using their reference reflections.

- Stationary and rocking hklscan integration can process several named
  reciprocal-space lines in one pass through the images. Line definitions
  survive configuration save/reload. Stationary counters stay in RAM; rocking
  extraction and later curve reduction use bounded batches, retaining the
  existing per-line results and correction conventions.
  Sample interception is now evaluated once per integration job and reused
  across stationary lines and rocking curve batches. Only frames with usable
  ROI data in at least one selected line/intersection require the calculation;
  zero-signal data remain included. Unused factors are marked as not required
  and saved as NaN, preserving frame indices, angular alignment, and corrected
  results for usable data.

- Integration saves now flush the HDF5 database before reporting success. If
  the database drive disconnects during a write, orGUI reports the failed save
  and detaches the unusable file so a new database can be opened.

- Rocking extraction preserves normalization-component names as shared
  metadata. Their encoded string array previously caused a curve-row mismatch
  when saving calibrated monitor-normalized scans.

Scientific and analysis additions:

- Epitaxy interfaces reconstruct upper anchors from the actual cyclic layer
  intervals, removing the artificial zero-skew Film-layer loss in rotated
  stacks. Interpolation uses native layer origins and unequal physical
  intervals. Affected geometries and
  amplitudes change; recompute predictions and reassess affected saved fits.

- Epitaxy lower references stay fixed across skew and 50% occupancy thresholds.
  Bulk and registry-Film subtraction uses the actual underlying atoms and
  domains, including the native bulk repeat zero. Support spans both the
  statistical transition and sharp boundary, including at large skew, and
  signed corrections participate in DWBA. Affected predictions change;
  recompute them and reassess saved fits. Parameter formats are unchanged.

- Sample-shape footprint corrections integrate thin rectangle and polygon
  sections in local coordinates, avoiding roundoff-driven quadrature failures
  near beam alignment without rounding the angles. Nearly coincident rotated
  edge breakpoints retain their contribution and error bound. Built-in beam
  profiles now evaluate quadrature nodes in batches, accelerating overlap
  calculations while retaining the integration tolerance and adaptive fallback
  for unresolved sections.

- Reciprocal-space mapping now applies the shared beam-profile or sample-shape
  illumination/footprint correction, including angle overrides and squared
  variance scaling. Applied divisors are saved in output provenance; undefined
  illumination contributes no pixels. Older prepared jobs keep their original
  scale when resumed; newly prepared jobs honor the footprint switch.

- **HKL maps can now be reduced to CTR structure factors through
  `corrections.measurement.reciprocal_map_structure_factor_squared`.** The
  scripting API integrates voxel means across the rod and averages over its
  selected length, with explicit pixel solid angle and illumination scales.
  Detector-level simulations verify agreement with stationary and rocking
  integration, including repeated acquisitions and both map weighting modes.
  Missing voxels are rejected instead of silently counted as zero signal.
  An executed diagnostic notebook in the documentation demonstrates the three
  paths with smooth RuO2/TiO2 thin-film CTRs, detector and map plots, grid
  refinement, and finite-resolution averaging. A three-frame illustration
  shows stationary and rocking integration boundaries with zero, uniform and
  oblique gradient Poisson backgrounds, including a peak-pixel SNR of one.
  The complete noisy scans are now integrated through all three techniques,
  with stationary ROIs, corresponding native reciprocal maps and saved
  stationary/rocking photon-count error bars. The notebook runs the app
  extraction and reduction routines and the reconstruction HDF5 pipeline.
  Map integration returns no uncertainty; its points have no error bars.
  An unused native back-projection prototype remains as a reminder of that
  production gap and is not used to supplement notebook results.
  The normalization control also displays loss from a smaller stationary ROI
  alongside the full-detector result, without compensating for lost signal.

- **Rocking CTR reduction now applies the joint Lorentz and rod-interception
  divisor per frame.** Averaging that divisor over the signal window biased
  peaked curves when incidence varied during a ``mu`` scan. The corrected
  reduction recovers the stationary structure factor in independent simulated
  measurements, including changing exposure and monitor values, nonuniform
  and reversed axes, and degrees or radians. Errors follow the same framewise
  divisor; diagnostic intensity counters and saved factor means retain their
  existing meanings. Constant-geometry results are unchanged.

- **Stationary and rocking integration offer explicit 2D sample interception.**
  Rectangles, circles and simple polygons rotate about a declared surface-normal
  readback and overlap independent vertical/horizontal beam profiles. The editor
  previews overlap and source-frame footprints. Saved curves retain the applied
  factors, angles and embedded measured profiles for safe keep, remove and
  replace operations. Existing configurations retain the 1D correction. A
  diagnostic notebook compares beam profiles and correction factors for a
  10 mm square in mu and th scans. Sequential footprint evaluation reuses beam
  quantiles and evaluates Gaussian and top-hat profiles directly. Circular
  overlap uses exact angular chords, reducing integration work and retaining
  accuracy at narrow beam edges.

- **Integration and reciprocal-space reconstruction now share frame
  normalization controls.** New reconstruction jobs follow the integration
  normalization switch and its rate or integrated primary-monitor convention.
  The reconstruction dialog opens the shared editor, removing duplicate
  monitor fields that could display stale values. Older prepared jobs retain
  their saved legacy exposure and multi-monitor product behavior.

- **Reciprocal-space feature selection can reconstruct fractional-order rods
  and Bragg peaks.** Explicit family and exclusion rules select rods across
  measured L or compact boxes at noninteger H,K,L positions, including
  half-order and index-sum parity conditions. Both fractional modes omit
  integer reflections; existing integer CTR and Bragg selection remain
  separate.

- **Reciprocal-space reconstruction now offers explicit sampled-volume
  weighting for continuous scans.** The opt-in mode weights each corrected
  detector/exposure cell by a centred-secant reciprocal-space Jacobian and
  conserves that volume through adaptive voxel subdivision. It refuses
  stationary exposures and center-only depth because neither defines the
  required three-dimensional source cell. The legacy parameter-space average
  remains the default, detector solid-angle correction remains independent,
  and output HDF5 files record the selected mode and weight units.

- **The end-to-end CTR correction contract now has an independent
  calibrated-pixel forward validation and published limits.** A finite-width
  Gaussian rod is simulated directly on calibrated detector rays without using the
  production normalization, illumination, angular-factor or structure-factor
  helpers, then reduced through the stationary and rocking workflows. The
  matrix covers changing flux/exposure, rate-like and integrated monitors,
  measured-profile width and offset, moving detector arms, complete and
  clipped ROIs, and convergence of the rocking quadrature before its tolerance
  is chosen. Finite apertures are compared with their resolution-weighted
  structure-factor integral rather than a point value. No distributable raw
  CTR scan with independent absolute-flux calibration is present, so the docs
  deliberately stop short of a real-data absolute-accuracy claim and identify
  detector efficiency, external transmission and in-plane acceptance as the
  remaining experimental inputs.

- **CTR correction controls now state what is saved and what the next
  operation will do.** The integration dialog separates detector signal,
  incident beam and CTR result settings; new sessions use an explicitly
  relative total-flux convention, while calibrated photon flux, one
  rate-like or integrated primary monitor, its calibration reference and the
  effective normalization formula are shown with units. Legacy flux density
  and multi-monitor products remain labeled and are not reinterpreted.
  Horizontal interception must be selected as full or as a known fraction;
  unresolved imported settings stay ``Not specified``. The rocking reducer
  shows the loaded curve's saved normalization/footprint provenance separately
  from the next reduction and replaces the footprint checkbox with safe
  keep/apply/remove actions. Unknown legacy provenance disables replacement
  and removal and directs the user to re-extract rather than guessing.

- **The numerical correction core now has an explicit total-incident-flux
  convention.** New pure APIs calculate calibrated photons per frame from a
  constant flux or an explicitly rate-like/integrated monitor, distinguish the
  intercepted fraction from the dimensionless illumination divisor
  ``H = f_hit / sin(alpha)``, and reduce photon-normalized yield with
  ``K = r_e^2 lambda^2 / A_u^2``. Built-in beam profiles retain the finite
  grazing-incidence limit, and horizontal interception must be stated
  separately because a vertical profile cannot infer it. This stage adds the
  unit-audited numerical path; the extraction/reduction wiring described
  below activates it only for explicit version-3 settings. Legacy
  flux-density APIs retain their original units and meaning.

- **Stationary and rocking CTR integrations now share one framewise total-flux
  policy.** An explicitly configured primary monitor is classified as a rate
  or an integrated reading, so exposure enters its photon-fluence divisor
  exactly once; an ``ic2``-style ion-chamber rate is therefore handled as
  ``exposure * monitor_rate`` before applying its calibration factor. New
  total-flux curves require both the stored incident-photon divisor ``Q`` and
  the stated horizontal plus calculated vertical illumination divisor ``H``
  before they can be labeled ``F2_hkl``. Stationary scans form that result
  immediately. Rocking scans keep the existing later reduction step, but the
  reducer now recognizes ``framewise_ctr_total_flux_v1``, reconstructs the
  curve from its immutable polarization-only base values and exact stored Q/H
  arrays, and does not call the live legacy normalization or footprint path a
  second time. Calibrated curves additionally use the stored wavelength and
  surface unit-cell area with ``r_e^2 lambda^2 / A_u^2``; detector efficiency
  and external transmission remain explicit unity assumptions. Footprint
  keep/remove/replace operations always restart from the saved base curve,
  reject unknown provenance, and require explicit permission to cross between
  the legacy active-area and new total-flux conventions. Legacy databases and
  reconstruction defaults retain their existing numerical behavior.

- **Saved CTR curves now carry a versioned correction record.** This is a
  persistence-only compatibility step: numerical defaults and the established
  ``rois``, ``croibg`` and ``Cfactors_*`` meanings are unchanged. A separate
  ``ctr_curve_v3`` branch records the reversible pre-normalization scalar
  curve and variance, exact applied normalization and illumination divisors,
  explicit applied/not-applied/unavailable/unknown states, pixel-factor
  provenance, detector-arm/ROI geometry and embedded beam-profile data. The
  requested correction settings schema is version 3 and stores total incident
  flux separately from the legacy flux density, together with primary-monitor
  kind/reference and horizontal-interception fields; absent values remain
  unknown rather than physical zero or unity. The rocking reducer explicitly
  accepts unchanged legacy-algorithm records, dispatches the supported
  total-flux algorithm through its stored divisors, and refuses any other
  normalized contract, preventing it from silently normalizing a new curve
  twice.

- **The polarization correction now follows the detector arm.**
  *This changes saved numbers for scans that move the detector arm and for
  arm-corrected integrations using a nonzero configured polarization axis;
  the conventional axis-zero case is unchanged.* The per-pixel polarization
  array is built from the calibrated
  geometry, which is right only while the arm stays there. On a scan that
  drives the arm -- a reflectivity curve, where it follows twice the incidence
  angle -- the same pixel looks in a different direction on every frame, and
  the calibrated-position value understated the correction by 3 % at a
  scattering angle of 10 degrees, 10 % at 18 and 33 % at 30. Both integration
  paths now apply a per-frame factor,
  ``corrections.detector.polarization_arm_correction``, that moves the
  correction onto the arm position each frame was measured at. It is exactly
  one while the arm sits at its calibrated position when both paths use the
  same configured polarization axis, so an axis-zero fixed-arm scan is
  bit-identical and needs no switch. The factor is a ratio of two region
  means rather than a rebuilt per-pixel array, which keeps the cost to a
  region-sized evaluation per frame; the polarization is not flat across a
  region at a large scattering angle, so the means matter. The arm-following
  evaluator now rotates the incident electric-field basis by the configured
  ``polarization_axis``, matching the calibrated array for zero, 90-degree and
  intermediate axes and for mixed polarization fractions; it previously
  assumed an axis of zero. The detector solid
  angle needs no such correction: an arm rotation is a rigid rotation about
  the sample, so every pixel keeps its distance and its obliquity to its own
  line of sight, and the solid angle is invariant under it exactly. The
  reciprocal-space reconstruction applies the polarization per pixel rather
  than as a region mean and is unchanged; correcting it there would need the
  array rebuilt per frame.

- **The arm-following polarization correction no longer makes a mu-scan
  rocking reduction unusably slow.** It evaluates once and broadcasts when
  the incidence angle and the arm are constant across a curve, which covers
  every fixed-arm scan and every th-scan rocking curve; a mu scan rocks the
  incidence angle itself, and a reflectivity rocking curve additionally
  tracks the arm at twice it, so nothing was constant and it fell back to a
  Python loop calling the per-frame correction once per point -- about 20
  seconds for a thousand-point mu scan, a minute or more for several
  thousand, with no error, just a reduction that looked stuck. It is now one
  batched call per rocking curve instead of one per frame
  (``corrections.detector.polarization_arm_correction_frames``, backed by
  ``DetectorCalibration.Detector2D_SXRD._tthAzimuthAtArms``), verified
  against the per-frame loop to floating-point precision and measured about
  7-8x faster end to end. A stationary integration tracking a rod across the
  detector has no single region to batch on and keeps the per-frame loop,
  unchanged. **No saved value changes** -- this is the same correction,
  computed the same way, just not one frame at a time.

- **Rocking and stationary integration now produce the same structure factor.**
  *This changes saved numbers in both modes.* A rocking scan and a stationary
  scan of the same rod previously differed by exactly exposure time times
  monitor times the out-of-plane acceptance in degrees; they now agree. Four
  corrections changed. The rocking path gained the per-frame exposure and
  monitor normalization, applied inside the rocking integral so that a varying
  counting time or a drifting monitor is handled correctly rather than only on
  average; it now integrates the rocking angle in radian as the published
  expressions require, rather than in degrees; and it divides by the
  out-of-plane acceptance of its region of interest, without which a rod
  measured with regions resized along the scan came out with a distorted
  *shape* -- a factor 2.3 across a simulated Pt(111) rod -- and not merely a
  wrong scale. Separately, the detector **solid-angle correction no longer
  reaches a structure factor** in either mode: summing a region of interest
  already yields the complete angular integral, with every pixel weighted by
  the solid angle it subtends, so dividing by that solid angle again
  double-counted the detector obliquity (0.7 % for a detector at 1 m, 7 % at
  0.3 m, varying across the detector and therefore a rod shape error). The
  switch stays, because that correction is the right one for a broad or
  diffuse feature where a differential cross section is wanted: it still
  scales the intensity counters, while a direct polarization-only photon
  branch forms ``F2_hkl``, so a structure factor is the same number whether or
  not it was enabled. Its tooltip and the
  ``SOLA`` status badge say so. The reciprocal-space reconstruction keeps
  applying it uncompensated, since that path does form a differential cross
  section per pixel. For rocking scans the correction is applied when the
  curves are extracted. New extractions now derive a second CTR photon curve
  from the same background-subtracted signal using only the polarization
  correction, including its detector-arm adjustment; ``croibg`` retains the
  combined solid-angle and polarization correction as the diagnostic
  intensity. This direct branch removes the covariance error from dividing a
  combined correction mean by a separately estimated solid-angle mean. Older
  databases without the photon curve retain the configuration-driven scalar
  fallback and warn if its correction state cannot be established. A partly
  masked center ROI now also warns that nominal-area scaling preserves a flat
  density but cannot physically reconstruct peak intensity hidden by a mask
  or detector gap. Integrated rocking scans store a
  ``reduction`` group beside ``F2_hkl`` recording the mode, the angle unit,
  which normalizations were applied, the acceptance used, whether the
  direct photon curve or legacy solid-angle compensation was used, and the
  active-area assumption, so that a saved rod can be placed on a common scale
  afterwards. Rocking reductions also average the joint Lorentz and
  rod-intersection factor with the same angular quadrature as the counts,
  avoiding a covariance residual from multiplying two separately averaged
  factors.
  Rocking normalization uses the counters stored with the scan, so it requires
  a backend that declares ``exposure_time`` in ``auxillary_counters``; a
  missing counter is skipped and recorded rather than failing the integration.
  Existing configuration files load unchanged.
  This equivalence has now been checked on real data as well as in simulation:
  on a LaNiO3 rod measured both ways, the two modes agree to a median 1.03
  along the rod, with the remaining spread explained by the resolution
  difference between them rather than by a normalization. At a Bragg peak on
  the same rod they differ by a factor of five, which is expected — a
  stationary region cannot collect a peak much wider than itself.

- **The settings that decide what was integrated are now stored with every
  integration.** A reduction could previously not be reproduced from its own
  output: the background ROI margins, the automatic-sizing switches, the
  projected sample size, and the effective ``delta_s`` of a rocking scan were
  not written anywhere. They are now saved under
  ``configuration/orgui/roi_integration`` as typed groups carrying their
  units — ``region`` (sizes, margins, automatic sizing), ``advanced`` (sample
  size in meter, offsets, the inclination and projection switches) and
  ``rocking_scan`` (``delta_s`` and ``max_s``, with ``delta_s`` stored as the
  value actually used after the resolution clipping, not as typed). The
  correction switches move the same way: ``integration_corrections`` is now a
  group of typed datasets instead of one opaque JSON string, so a stored
  configuration can be read in any HDF5 browser. Databases written with the
  JSON layout are still read. The Lorentz, footprint and normalization
  switches are recorded alongside the others, and a configuration that predates
  them leaves those controls as the user has them rather than silently
  switching a correction off. New curve records save the combined and
  polarization-only region factors separately, which makes the
  diagnostic-intensity and CTR-photon branches reproducible; legacy reductions
  continue to read ``C_solid_angle`` where it is available.

- **The corrections dialog now asks for the sample size across the beam.** A
  second size ``W`` sits beside the existing sample size ``L``, in millimeter.
  It is the sample extent perpendicular to the beam in the surface plane, and
  it is taken to be the width of the illuminated area, on the assumption that
  the beam is at least as wide as the sample -- so the sample bounds the lit
  area rather than the beam. Nothing in a *relative* structure factor uses it:
  the active-area correction that is applied to an integrated intensity is
  ``illuminated_area_fraction``, which is dimensionless and unchanged, so no
  saved number moves. ``W`` supplies the missing input for the *absolute*
  active area in square meter, ``IntegrationCorrectionsDialog.activeArea``,
  which an absolutely scaled structure factor needs. The measurement is
  assumed throughout to be made with open post-sample slits and an area
  detector, which is what makes the footprint the active area; the
  slit-limited case, where ``1/(sin(delta) cos(alpha - beta_in))`` would apply
  instead, is not supported. Both size controls now say so in their tooltips.

- **A beam flux input, and every footprint-dialog input, is now stored with
  the configuration.** The corrections dialog gains a beam flux field, the
  incident photon flux density needed together with the active area for an
  absolutely scaled structure factor (issue #15); called "beam flux" rather
  than ``Phi_0`` or ``phi`` to avoid confusion with the diffractometer's own
  sample-circle ``phi``. It, and the existing ``L`` and ``W`` sample sizes,
  are now recorded in a typed ``integration_corrections/footprint`` NeXus
  group beside the correction switches -- previously none of the three
  reached the saved configuration at all, so a stored active-area calculation
  could not be reproduced from its own output. **The beam shape itself was
  the same gap and is now closed too:** whether the beam is described
  analytically or by a measured profile, the selected shape and its
  parameters, the profile file and how to read it, and where the sample sits
  in the beam are all recorded in a new ``integration_corrections/beam_shape``
  group, in the same units the dialog itself shows them in. A configuration
  written before any of this existed, or a dialog that was never opened,
  leaves the running dialog exactly as it is rather than resetting it to
  defaults.

- **All correction factors collected into one package.** Every factor between
  detector counts and a structure factor now lives in
  ``orgui.datautils.xrayutils.corrections``, split by what it depends on:
  ``geometry`` (the z-axis Lorentz, rod-interception and area table),
  ``beamprofile``, ``activearea``, ``detector`` (per-pixel solid angle and
  polarization), ``normalization`` (counting time and monitor), ``roi``, and
  ``measurement``. The rocking integration, the stationary integration and the
  reciprocal-space reconstruction previously each carried their own copy of
  several of these; they now share one definition, so they cannot drift onto
  different scales. The package is physics only -- numbers in, numbers out --
  and reads no scan object, configuration or widget; ``orgui.app``
  ``integration_corrections`` is the adapter that supplies those.
  ``orgui.datautils.xrayutils.geometrycorrections`` and
  ``orgui.datautils.xrayutils.beamprofile`` keep working as aliases of the
  moved modules. **No calculated value changes.**

- **Out-of-plane detector acceptance.**
  ``orgui.datautils.xrayutils.corrections.acceptance`` estimates
  ``Delta_gamma``, the angular height of a region of interest as seen from the
  sample, which a rocking-scan integrated intensity is proportional to (Vlieg
  equations 20 and 42) and which orGUI previously did not compute at all.
  Measured edge to edge, at the region's centre column where the rod crosses
  the aperture, and vectorized over a scan because orGUI resizes regions per
  detector position. ``gamma_range`` reports the span over the whole region as
  a check on rolled-detector geometries, and ``pixel_acceptance`` the one-row
  case. New rocking extractions store the true primary-beam detector-arm
  angles for every source frame, in radians, and evaluate the acceptance at
  the frame nearest each calculated peak. This matters for rolled or oblique
  detectors, where the actual-arm span can differ by several percent from the
  calibrated-position span. Older databases have no arm history and retain
  the calibrated-position result with an explicit warning. The rocking
  integration now divides by this acceptance -- see the mode-equivalence entry
  below.

- **One structure-factor scale for rocking scans, stationary scans, and
  reflectivity.** The new public module
  ``orgui.datautils.xrayutils.corrections.measurement`` reduces an integrated
  intensity to ``|F_hkl|^2`` for any scan mode, following E. Vlieg,
  *J. Appl. Cryst.* 30 (1997) 532 and J. Drnec et al.,
  *J. Appl. Cryst.* 47 (2014) 365. It normalizes counts by exposure time and
  monitor, converts a rocking integral from degrees to radians, applies the
  mode-dependent angular factor (rocking scans additionally require the
  out-of-plane acceptance of the region of interest, stationary measurements
  reject it), and, given the incident flux density and the illuminated area,
  puts the result on the absolute electron-unit scale. It also converts
  between ``|F_hkl|^2`` and absolute reflectivity, so a reflectivity curve and
  a set of truncation rods can be brought onto one scale.
  ``doc/design/ctr_structure_factor_scale.md`` records the full analysis with
  the measured size of every correction, and
  ``doc/physics/ctr_structure_factor_physics.tex`` is a typeset reference for
  the normalizations and integration intervals.
- **Added opt-in incoherent CTR models for large surface height domains.**
  A `PoissonSurface` distributes surface heights, and by default those heights
  add as amplitudes: the coherent limit, in which every height lies inside one
  coherence patch. When the lateral height domains are large compared with the
  projected coherence area, each patch instead sees one flat height and the
  patches add in intensity. The new `CTRincoherent.PoissonHeightDomains`
  interpolates between the two through a dimensionless `incoherent_fraction`,
  mixing the *complete* crystal amplitude of each height so that bulk-surface
  and Film-surface interference stays inside every domain. Constructing a
  `PoissonSurface` does not opt into the averaging: wrapping the crystal is
  the explicit opt-in, and existing scripts, saved crystals, and optimizer
  setups stay coherent and numerically unchanged. The fraction is a fixed
  setting until it is added as a fit parameter, after which the wrapper is
  fitted through `CTROptimizer`'s existing model argument, with
  `optimizer.xtal` still the coherent crystal for callbacks and constraints.
  `SXRDCrystal` gains `F2` and `evaluate_kinematic`, resolution now acts on
  `F2` before the conversion back to a stored amplitude, and `CTROptimizer`
  gains `n_parameters` for the full prepared vector. The first implementation
  is kinematical: combining it with DWBA fails explicitly during
  `prepareFit`. A component such as a water layer may be stacked above the
  target surface, where it is common to every domain at the mean surface
  height, as in the coherent model.
- **Added live DWBA predictions to CTR fitting.** ``CTROptimizer.set_dwba``
  now evaluates the optimizer-owned crystal through the semi-infinite DWBA
  model, forms predictions independently in each dataset's stored F or
  corrected-R representation, and passes them through the common analytical
  scaling and residual pipeline without converting observations or
  uncertainties. Measurement polarization selects only the required field
  channels, while measured Vlieg records or per-dataset z-mode rules provide
  validated geometry. Resolution broadens the incoherent field intensity
  before conversion to F/R; measured-grid convolution and fixed-width sampling
  are supported. One outer DWBA batch shares live atomic work across rods and
  channels. ``CTROptAngleCorrection`` and fitted-width DWBA sampling remain
  explicitly unsupported. The CTR acceleration benchmark reports the complete
  uncached DWBA cost and slowdown relative to kinematical evaluation.

- **Unified CTR fit predictions, lifecycle, and statistics.** CTR optimizer
  predictions, residuals, likelihoods, and diagnostics now use one final
  analytically scaled result path. ``flat_prediction`` supports the common
  F/R result contract, while ``flat_Fcalc``, ``Rfactor``, and the new
  ``Rfactor_R`` enforce quantity-specific diagnostics. ``calculated_CTRs`` now
  always exposes the latest successful final predictions, independently of
  resolution broadening. Evaluation requires ``prepareFit()`` after parameter
  layout changes, supported fixed-model changes refresh automatically, and a
  failed evaluation cannot leave a stale public result. Fit statistics count
  eliminated analytical scales in their degrees of freedom, report covariance
  on the same reduced-chi-square scale as parameter errors, and clear
  unavailable errors throughout the fitted crystal instead of retaining an
  older estimate.

- **Preserved signed CTR intensities during amplitude conversion.**
  ``CTR.convertToF`` now maps every finite intensity through
  ``sign(I) * sqrt(abs(I))`` instead of discarding negative measurements.
  Its symmetric uncertainty is half the transformed input interval, remains
  finite at zero, and uses a stable evaluation at high signal-to-noise.
  Conversion remains in place, preserves aligned metadata, applies the signed
  mapping to auxiliary intensity counters, and rejects reflectivity-tagged
  data and invalid uncertainties explicitly.

- **Added measurement-owned CTR reduction and scan metadata.** ``CTR`` datasets
  can now distinguish stored structure factors from corrected reflectivity,
  record incident/outgoing polarization and the conventional pointwise
  polarization factor P, and carry an optional fixed-incidence, fixed-exit, or
  equal-angle z-mode scan rule in radians. The immutable metadata survives
  copying, point selection, plain-array/ANAROD imports, and schema-2 NeXus
  round trips. Quantity-aware plots keep F and R on distinct axes. Existing
  kinematical scaling/fitting, difference, symmetry-averaging, and binning paths
  that depend on reduction metadata now reject unsupported quantities or
  reduction semantics instead of silently treating them as structure factors.
  The new one-line ``CTRCollection.fromCTRFile`` loader reads an ANAROD-like
  whitespace table whose comment header carries the reduction metadata. A new
  CTR data-workflow tutorial demonstrates this preferred API and explicit
  migration of legacy ANAROD files.

- **Repaired CTR angle generation and NeXus persistence.**
  ``CTR.calcAnglesZmode`` and its collection counterpart accept an explicit
  ``hkl_transform`` from reference HKL to the calculator lattice, allowing
  generated bulk-lattice angle records to round-trip through DWBA correctly.
  DWBA measured Vlieg input now clearly rejects unsupported nonzero chi/phi
  sample circles. NeXus export writes K independently from H and labels angle
  records as radians; import preserves all six angle columns for any scan
  length. New payloads carry schema provenance, and an ``angle_units`` override
  supports genuine external degree data while unversioned historical orGUI
  angles retain their numeric radian values. Previously corrupted K values
  require independent source metadata to repair.

- **Added a native four-channel Renaud DWBA state and result API for atomic
  bulk, UnitCell, Film, EpitaxyInterface, and PoissonSurface models.** Each
  ``SXRDCrystal`` now owns
  a lazy, runtime-only ``dwba`` state. ``set_ctr_geometry`` configures fixed
  incident, fixed exit, or equal-angle rods; specular rods route to equal
  angles automatically, and ``set_orientation`` supplies the Vlieg
  orientation. ``prepare``/``evaluate`` resolve hkl, while measured glancing
  and six-circle Vlieg angles have vectorized counterparts. Immutable
  ``PreparedCTR`` objects freeze the exact optical reference and remain usable
  after automatic LRU eviction. Split geometry, optical-reference,
  unique-angle field, and preparation caches let multiple rods share one
  ``n_0`` profile and avoid repeated field solves during fitting. The old
  ``SXRDCrystal.prepare_DWBA*``, ``F_DWBA*``, and ``specular_DWBA*`` methods
  were removed because the feature was not yet shipped.

  ``DWBAResult`` exposes a deliberately small set of quantities: the contrast
  matrix element ``F_h``; its actual-density and planar-reference parts
  ``F_atomic`` and ``F_reference``; ordered per-generated-cell
  ``DWBAContribution`` records; the unperturbed Fresnel, scattered, and total
  amplitudes; ``F_effective``; and the coherent specular ``reflectivity``.
  ``F_effective`` is the total reflection amplitude with the prefactor
  inverted, i.e. the structure factor a kinematic analysis would infer from the
  modelled reflectivity; it is a DWBA output and not the kinematical model's
  own structure factor, which is ``SXRDCrystal.F``. Every returned amplitude is
  normalized to one reference lateral cell, and the classical electron radius
  enters once, inside the prefactor.

  Only ``F_h``, ``unperturbed_amplitude``, and the per-record atomic and
  reference arrays are stored; the native kernel computes exactly those, and
  every other quantity is derived on access. Off specular the planar reference
  has no Fourier component, so all records share one zero array instead of each
  holding its own, which cuts the retained footprint of a non-specular result
  by roughly two thirds. Quantities that are a single expression away
  (``abs(F_h)**2``, ``abs(scattered_amplitude)**2``, the ``r_e**2`` cross-section
  kernel, and the strictly linearised reflectivity) are not provided as
  properties; ``dwba.rst`` spells each of them out once. The four channels are summed for every transformed
  atom in its physical optical medium, while the planar reference is
  subtracted only at specular points. ``bulk_mode="unit_cell"`` remains a
  diagnostic one-repeat-plus-finite-record calculation with no reference
  subtraction or unperturbed reflection. Continuous water models and in-plane
  strain transforms remain unsupported. Unpolarized
  reflectivity is the incoherent mean of independently evaluated ``s`` and
  ``p`` results. The optical API uses immutable ``LayeredElectricField``
  objects with Renaud-signed ``kz``, ``A_plus``, and ``A_minus`` and radians
  throughout. Complex channel-specific Waasmaier--Kirfel and anisotropic
  Debye--Waller factors remain native. Physical absorption comes from complex
  DWBA wavevectors, so optional empirical ``bulk_attenuation`` defaults to
  zero and, when requested for kinematical comparison, is continuous within
  and between cells. ``CTRutil.set_atten_from_dwba`` and its vectorized
  non-mutating counterpart derive the comparable kinematical attenuation.

- **Documented how a DWBA rod differs from a kinematical rod off specular.**
  ``ctr_structure_factors.rst`` now separates the four terms that make
  ``DWBAResult.F_h`` and ``SXRDCrystal.F`` differ even in the
  weak-scattering limit: the polarization contraction that the DWBA matrix
  element carries and ``SXRDCrystal.F`` does not, the optical field amplitude
  of the medium holding each record, the empirical ``atten`` against
  ``Im k_z`` bulk truncation, and the refraction shift of the nominal ``l``.
  Only the third is a convention mismatch, and it is removed with
  ``CTRutil.attenuation_from_dwba``. It is also the term that dominates a
  rough or partly dissolved non-specular rod between its Bragg poles, where
  the bulk term and the surface correction nearly cancel and a one percent
  change of the bulk term is the size of the whole remaining amplitude. The
  new ``examples/CTR/RuO2_TiO2_nonspecular_DWBA.ipynb`` works the
  decomposition through on the ``(0, 1, L)``, ``(1, 1, L)``, and
  ``(2, 0, L)`` rods of the RuO2/TiO2 Poisson dissolution family and shows the
  corrected kinematical rod converging onto the DWBA rod in the Born limit.
  A dedicated DWBA chapter now collects the calculation, observable, and
  kinematical-comparison documentation. Its rendered
  ``doc/source/dwba/dwba_diagnostics.ipynb`` tutorial compares flat and rough
  RuO2/TiO2 films through the ``n = n_0 + delta_n`` split, logarithmic
  critical-edge scan, extended specular rod, and fixed-incidence non-specular
  rods, with kinematical curves alongside each DWBA CTR diagnostic.
  A second rendered RuO2/TiO2 tutorial derives the fixed-incidence
  kinematical ``atten`` value from the DWBA wavevectors and converts a
  configurable exit-path tolerance into minimum reliable ``alpha_f`` and
  ``L`` cutoffs.

- **Added the geometry and scan support for a moveable detector arm.** The
  calibrated pyFAI geometry now describes the detector at a *home* arm
  position, and the conversions accept the arm position of the frame they are
  working on. A detector arm rotates the detector rigidly about the sample,
  which pyFAI's ``rot1/rot2/rot3`` represent exactly while leaving the
  sample-detector distance and the PONI offsets untouched, so the six-circle
  diffraction equations are unchanged: they still receive per-pixel
  ``(gamma, delta)`` meaning what they always meant.

  The arm is a scanned motor, so it is passed to the conversions rather than
  stored on the detector, and per-frame geometry is a pure function that is
  safe to call concurrently against the one calibration the reconstruction
  workers share. Scans may expose ``gamma_arm``/``delta_arm`` per frame, plus
  ``gamma_arm_bounds_rad``/``delta_arm_bounds_rad`` and
  ``continuous_exposure`` for an arm that moves *during* the exposure; a
  continuously moving arm always has to be declared and is never inferred.
  ``Scan.exposure_angle_bounds`` therefore returns six angles per frame rather
  than four, and a backend that supplies the old four-column
  ``exposure_bounds_rad`` keeps working unchanged.

  The mechanical arm angles are deliberately distinct from the per-pixel
  ``(gamma, delta)``: rotations do not add, and treating the arm position as a
  constant offset is wrong by up to 1.4 degrees at the detector edge for an arm
  at 30/60 degrees. The circle order follows orGUI's own Vlieg equations, with
  ``delta`` as the base circle and the ``gamma`` circle riding on the delta
  arm. The arm position at which the calibration was taken is recorded with it,
  so only the difference between the two matters and the arm's motor zero need
  not mean anything.

  Arm angles are the **true scattering angles** ``gamma_p``/``delta_p``,
  measured from the primary beam, which is what a floor-mounted arm reads and
  does not depend on the incidence angle. A diffractometer whose arm motors
  report the six-circle surface-frame ``gamma``/``delta`` instead declares
  ``arm_angle_frame = "surface"`` on the scan, or ``angle_frame = surface`` in
  the ``[DetectorArm]`` config section, and the values are converted once with
  each frame's own incidence angle. ``armAnglesFromSurface`` performs the same
  conversion for callers that need it directly.

  Nothing changes for a detector that does not move: the conversions take their
  original code path and produce bit-identical arrays, and configurations and
  stored calibrations written before this release load as a detector calibrated
  at arm zero. The optional ``[DetectorArm]`` config section is documented in
  ``examples/config_minimal``.

- **Fixed reciprocal-space ROIs disappearing once a scanned detector arm swung
  past its calibrated reach.** The momentum transfer a detector can reach was
  taken once from the calibrated arm position and then used to reject ROIs as
  unreachable. Swinging the arm out moves that whole band to higher ``Q``, so
  on a theta-2theta scan the calculated position climbed past the stale
  ceiling partway through and every frame after that lost its ROI, even though
  the detector was pointing straight at the reflection. The bound now follows
  the arm, through the new ``Detector2D_SXRD.qRangeAtArm``; ``Qrange`` keeps
  reporting the calibrated position and is unchanged for a detector that does
  not move.

- **Fixed the refraction correction modifying the angles it was given.**
  ``crystalAngles_singleArray`` and ``vacAngles_singleArray`` converted their
  input array in place, so anything that handed the same incidence angles to
  more than one consumer refracted them once more on every pass: the first
  consumer got the right angle and each later one drifted further. This hit
  code that reuses one ``mu`` array across several ROIs or scan segments, and
  it also quietly corrupted the detector's cached surface angles, since
  ``crystalAngles`` converted the cache in place. Both helpers now return a
  new array and leave their argument untouched.

- **Fixed the incidence angle being refraction-corrected twice when placing
  reciprocal-space ROIs.** The rod intersections are solved in the crystal
  frame, but their conversion back to detector pixels was handed the vacuum
  incidence angle where it expects the crystal-frame one, so it refracted it a
  second time and displaced both ROIs of an hkl scan. The shift is small --
  about 2 pixels at 0.36 degrees incidence with a typical refraction index --
  and grows towards the critical angle. Verified against the specular
  condition, which the corrected calculation now reproduces exactly.

  ROI positions for stationary scans and hkl scans also follow the detector
  arm, so they stay on the reflection when the detector moves during a scan.

  The cursor readout under the image follows the arm: on a scan that moves the
  detector, ``delta``, ``gamma``, the hkl and the momentum transfer reported
  for a pixel now change from frame to frame, instead of being reported at the
  calibrated arm position for the whole scan. The rest of the GUI -- searching
  for an hkl, the reflection overlays, ROI integration and the Q-plot -- does
  not follow the arm yet.

  Reciprocal-space reconstruction cannot map a moving arm yet -- the detector
  geometry is baked into a ray array built once per run -- so it **refuses** a
  scan whose arm moves rather than silently mapping every frame at the
  calibrated position, which would produce a plausible-looking but wrong
  volume. Scans with a stationary arm are unaffected.

- **Fixed the angle-to-pixel conversion being half a pixel off.**
  ``pixelsTthChi``, and with it ``pixelsPrimeBeam`` and
  ``pixelsSurfaceAngles``, converted a distance on the detector into a pixel
  coordinate by dividing by the pixel pitch, which yields a pixel *edge*
  index. The forward direction (``primBeamPoints``, ``surfaceAnglesPoint``,
  and everything built on pyFAI's ``calc_cartesian_positions``) indexes
  pixels by their *centre*, so the two were not inverses: a round trip
  through both came back displaced by exactly 0.5 pixel in each direction,
  at every geometry. This shifted calculated Bragg-reflection markers,
  the reflection positions offered by the CTR navigation helpers, and the
  on-detector test used to decide whether a reflection is visible at all.
  Measured intensities were unaffected, since the integration path converts
  in the forward direction only. The round trip is now exact rather than half
  a pixel off, and a new regression test asserts it on well-conditioned
  geometries for both a module and a regular detector.
- Known limitation, now documented rather than changed: ``surfaceAngles``
  recovers the in-plane ``delta`` with an arcsin, so it saturates instead of
  wrapping once a pixel reaches ``|delta| = 90`` degrees, and the conversion
  is not invertible there. This only arises for a detector large enough, or
  close enough to the sample, to span 90 degrees in plane.

- **Fixed ROI integration multiplying every corrected intensity by the size of
  its ROI.** When any per-pixel detector correction was enabled, the factor
  applied to an ROI was the summed correction array rescaled to the nominal
  ROI area, ``Corr_croi * roi_size / Corr_cpixel``, rather than the mean
  correction over the ROI, ``Corr_croi / Corr_cpixel``. The integrated
  intensity already carries the ``roi_size / cpixel`` rescaling from the
  background subtraction, so the area entered twice and intensities came out
  scaled by their ROI area -- a factor of order 200 to 500 on measured data.
  Worse, the projected ROI size varies over the detector, so two measurements
  of one crystal truncation rod recorded on opposite sides of the direct beam
  were scaled apart: on a measured rod the two branches differed by a factor
  1.96 with corrections enabled against 1.37 with them disabled, matching the
  1.43 ratio of their ROI sizes. This affected both stationary and
  rocking-scan integration, and appeared only when the solid-angle or
  polarization correction was switched on, since those are what enable the
  correction path at all. **Any integration run with a solid-angle or
  polarization correction has to be repeated.**
- Known, unfixed: the background ROI is corrected with the *center* ROI's mean
  correction factor rather than its own. Both are accumulated, and the
  background one is even stored as ``Cfactors_bgroi``, but only the center
  factor is applied. Since the background ROIs sit next to the signal ROI and
  the detector corrections vary smoothly, the two factors differed by at most
  0.04% on measured data, shifting the background-subtracted intensity by a
  median of 0.004%. Correcting it properly means moving the correction inside
  the background subtraction across all four background branches, including
  the error propagation, which is not worth the risk for that size of effect.

- **Fixed the polarization correction, which was evaluated in the wrong
  direction and with the wrong parameterization.** Both of pyFAI's arguments
  were passed in orGUI's own conventions rather than pyFAI's, and neither
  translation was made:
  - pyFAI places the polarization node at its own detector azimuth
    ``chi = -axis_offset``, while orGUI measures azimuth in the diffractometer
    frame, ``azimuth = chi + azimuthal_reference``. orGUI passed
    ``polarization_axis`` alone, leaving the azimuthal reference out. For the
    usual vertical-scattering setup that reference is 90 degrees, which
    rotates the polarization plane by a right angle and swaps the polarized
    and unpolarized directions of the detector.
  - ``polarization_factor`` is the *fraction* of horizontally polarized light,
    as in the ANA/ROD manual and in ``HKLVlieg.UBCalculator.polarization``,
    while pyFAI's ``factor`` is ``(Ih - Iv) / (Ih + Iv)``. The two are related
    by ``factor = 2 * fraction - 1`` and coincide only for a fully
    horizontally polarized beam, which is why this stayed hidden.
  Both corrections now go through ``Detector2D_SXRD.polarizationArray()``,
  which reproduces orGUI's own z-axis expression -- the ANA/ROD Appendix A
  formula -- to the precision pyFAI stores its result in. Measured on a real
  20 keV geometry with a 90 degree azimuthal reference, the previous call was
  wrong by -31% to +75% depending on the detector position, and along one
  crystal truncation rod it distorted the intensity by up to 34%, growing
  smoothly with L. Because the error varies across the detector, two
  measurements of the same rod recorded on different parts of it were
  corrected differently and did not agree. **Any integration or
  reciprocal-space reconstruction that had the polarization correction
  enabled needs to be repeated**; results with it disabled are unaffected.

- **Fixed the beam footprint being divided out twice in rocking and stationary
  integrations.** ``C_illum_area`` is Vlieg's numerically illuminated active
  surface area: its numerator is already the beam/sample overlap stored as
  ``C_flux_on_sample``. The integrations divided by their product, making the
  overlap enter as ``C_flux_on_sample**2``. A centered sample hid much of the
  error once it intercepted the whole beam, but a beam clipping a sample edge
  produced orders-of-magnitude overcorrections at low incidence angle.
  Integrated intensities now divide only by ``C_illum_area``;
  ``C_flux_on_sample`` remains stored as a useful diagnostic. Any rocking or
  stationary integration made with ``Beam footprint`` enabled by an affected
  build must be repeated.

- Stationary-scan integration (``hklscan`` and ``fixed``) now applies the same
  correction factors as the rocking-scan integration. Previously only the
  solid-angle and polarization corrections reached it, and its ``Lorentz
  correction`` switch was permanently disabled. It now applies the Lorentz
  factor, the numerical beam footprint, and an exposure and monitor
  normalization, and stores the structure factor ``F2_hkl``
  alongside the intensity together with every applied factor
  (``C_Lorentz``, ``C_illum_area``, ``C_norm``) and the diagnostic overlap
  ``C_flux_on_sample``.
  **The Lorentz factor of a stationary scan is not the
  rocking-scan one**: the z-axis geometry of the ANA/ROD manual (E. Vlieg,
  *J. Appl. Cryst.* 30 (1997) 532) gives ``1/sin(gamma)`` for a stationary
  measurement, against ``1/(sin(delta) cos(alpha) cos(gamma))`` for a rocking
  scan and ``1/sin(2 alpha)`` for a reflectivity rocking scan. Rocking scans
  also use rod interception ``cos(gamma)``; stationary integration does not,
  as stated before equation (54) of Vlieg. orGUI picks the factor from the
  integration mode rather than from a setting, because using the wrong one is
  a silent scaling error. The formulas moved into
  ``orgui.datautils.xrayutils.geometrycorrections``; the rocking-scan Lorentz
  and rod-interception values are unchanged, and a test pins them.
- Stationary-scan integration can divide each image by its exposure time and
  by monitor counters, the normalization the reciprocal-space reconstruction
  already applied. The settings are shared with the reconstruction, so one
  scan integrated and reconstructed is normalized identically. A backend
  without an exposure time skips that part; a missing, zero or non-finite
  monitor counter stops the integration instead of scaling by infinity.

- The footprint correction of rocking-scan integration can now use a beam
  profile measured at the beamline instead of the analytical Gaussian. Beam
  overlap (``C_flux_on_sample``) and the numerical active surface area
  (``C_illum_area``) were only available in closed form for a Gaussian beam,
  which cannot
  represent a beam that is asymmetric or has several maxima — a measured
  profile of that kind differs from the equal-FWHM Gaussian by over 10% in the
  total correction, non-monotonically in the incidence angle, so no single
  scale factor absorbs it. The ``options`` dialog next to the ``footprint``
  checkbox now offers a measured profile read from a two-column text file,
  integrated numerically over the projected sample footprint. A sample height
  scan can be loaded directly and is differentiated into the profile
  (``p(z) = -dI/dz``), keeping only the range over which the sample cuts into
  the beam. Because a measured profile has no absolute position, the point the
  center of the sample is aligned to is selectable (intensity centroid, maximum
  or half-cut median) together with an explicit offset. The Gaussian model
  remains the default, and feeding a sampled Gaussian to the numerical path
  reproduces the analytical profile quantities. The applied active area and
  its diagnostic overlap are available outside the GUI as
  ``orgui.datautils.xrayutils.beamprofile``.
- The footprint corrections also accept analytical beam shapes other than a
  Gaussian. Both corrections need nothing from the beam but its cumulative
  distribution and its peak density, so any continuous distribution can
  describe it; the dialog now offers a top hat, a trapezoid, a top hat with
  error-function flanks, a generalized normal and a skew normal alongside the
  Gaussian, each scaled to the entered full width at half maximum. The top hat
  is the slit-limited beam whose correction is linear in the incidence angle,
  and the trapezoid the beam two unmatched slits define, both of which
  previously had no representation at all. Arbitrary distributions are
  available in scripts as ``DistributionBeamProfile``, which takes any frozen
  ``scipy.stats`` distribution; a distribution whose density diverges, or
  whose center of mass does not converge, is rejected with an explanation
  rather than silently producing a cut-off-dependent correction.
- The integration correction switches moved from four checkboxes on the ROI
  integration tab into one non-modal ``Corrections and normalization ...``
  dialog, which stays open while scans are integrated. Under the button a
  status line abbreviates the enabled corrections in colour -- ``MASK``,
  ``SOLA``, ``POL``, ``LOR``, ``FOOT``, ``NORM`` -- with a tooltip explaining
  each, so what a saved intensity has had applied to it is visible without
  opening anything. The mask tool and the reciprocal-space reconstruction
  settings are reachable from inside the dialog, and the mask, solid-angle,
  polarization and normalization settings remain shared between the ROI
  integration and the reconstruction rather than duplicated. The beam profile
  is now configured once for the whole session instead of separately for
  rocking and stationary integration.
- The footprint correction options gained a preview of the beam profile,
  showing the normalized profile against position relative to the sample
  center, with the centroid of the beam marked, for measured and analytical
  profiles alike. The sample centering and offset now apply to analytical
  shapes as well, so an alignment error can be modelled without a measured
  profile.
- Added interface-based optical ``delta``/``beta`` profiles and layered
  wavefield calculations for s- and p-polarized X-rays. Scalar and
  multidimensional angle inputs are supported, and specular reflectivity can
  be calculated for s, p, or unpolarized incidence. This provides the optical
  wavefield foundation for future distorted-wave Born approximation (DWBA)
  calculations; the full distorted-wave scattering amplitude is not included
  yet.
- Added optional CTR intensity-resolution modeling with constant or
  gamma-dependent box and Gaussian functions. Calculations can convolve
  irregular existing L points or sample the crystal structure factor with
  deterministic quadrature.
- Added Poisson-distributed surface occupancies and coherent out-of-plane
  epitaxy/strain coupling for film-interface models.
- Added py3Dmol atom-sphere rendering for Jupyter notebooks. ``plot3d`` now
  selects py3Dmol automatically in a notebook, can be directed to either
  py3Dmol or Mayavi explicitly, and can incrementally add unit cells to a
  shared viewer. Covalent radii are interpreted consistently by both backends
  and can be adjusted with the dimensionless ``radius_scale`` parameter.
- ``PoissonSurface``'s basis now requires three parameters (``W``, ``alpha``,
  ``offset``) instead of two. The previous two-parameter form was only ever
  used in test code, so no migration path is provided; a saved ``.xtal``/
  ``.xpr`` file with a two-parameter ``PoissonSurface`` basis will fail to
  load.
- Wyckoff-parameterized fit values are now interpreted as absolute atomic
  positions instead of deltas relative to the Wyckoff position. Wyckoff
  parameter fitting was development-only and never part of a release, so no
  migration is provided.
- The reciprocal-space reconstruction dialog can now select its output volumes
  automatically, with ``Select CTRs or Bragg peaks`` on the ``Output grids``
  tab. It builds one small grid per crystallographic feature — a column along
  ``L`` for every allowed crystal truncation rod, or a box around every allowed
  Bragg reflection — taking the candidate indices from the reference unit cell
  and dropping every feature the active scan does not reach. Index limits are
  symmetric by default, half-widths and voxel steps are given once per axis and
  shared by every selected grid, and the output frame may be ``hkl`` (r.l.u.)
  or ``crystal`` (``Angstrom^-1``); the sample-rotating Q frames have no fixed
  box for a fixed ``(H, K, L)`` and are not offered. Since every selected grid
  shares a frame and a step, the reconstruction maps them all from the same
  corrected images, reading and correcting the scan once regardless of how many
  features were selected. The same selection is available to scripts as
  ``orgui.reconstruction_selection.derive_ctr_grids`` and
  ``derive_bragg_grids``.

Scientific correctness and performance fixes:

- DWBA `reflectivity` is now the flux reflectivity on every rod: the fraction
  of the incident photon flux, `|r|^2 Re(kappa_f) / Re(kappa_i)`. It equals
  Vlieg (1997) eq. (63), and so matches reflectivity converted with
  `corrections.measurement`. Off specular, earlier versions returned the
  field intensity `|r|^2` instead, which for a dry sample is
  `R sin(alpha_i)/sin(alpha_f)`. DWBA fits to off-specular reflectivity data were biased by
  that factor; refit them. Specular reflectivity and fits to structure-factor
  data are unchanged. The old value is available as `field_intensity`, and the
  conversion as `flux_factor`, on DWBA results and terrace/dissolution
  ensemble results.

- Finite-film dissolution now removes material by height through relaxed
  (weakly strain-coupled) interfaces between mismatched lattices, where the two
  sides of one structural index can sit layers apart. Depending on the drift
  direction, such stacks were either rejected as having unordered front
  heights, and now evaluate, or accepted while keeping atomic planes above
  removed material; the states, CTRs and front statistics of the latter change,
  and affected dissolution fits need reevaluation. Coupled interfaces and
  matched lattices keep exactly the previous states.

A ***critical bug*** was fixed that affects rocking-scan ROI integration:

- Versions up to and including v1.5.0 under-subtracted background when more
  than one background ROI was used, including the default ``Add All``
  configuration; they could therefore overstate saved ``croibg`` and
  ``F2_hkl`` intensities and report incorrect errors. The correction also
  aligns integration endpoint handling and propagated uncertainties.
  Regenerate affected measurements by repeating the final rocking integration
  with this version. The saved source rocking ROI curves and ROI definitions
  are sufficient when they remain in the Nexus database; re-integrating the
  original detector images is not required.

A ***critical bug*** was fixed that affects bulk CTR calculations:

- ``UnitCell.F_bulk``'s semi-infinite geometric lattice sum used the raw,
  untransformed ``l`` index instead of the index converted by
  ``refHKLTransform`` when computing the out-of-plane attenuation phase. This
  was only correct for the default case where a component uses its own bulk
  cell as the reference (no ``reference_uc`` set); any explicit
  ``reference_uc`` whose out-of-plane reciprocal axis differs from the
  bulk's — including a plain scale difference between the reference and bulk
  out-of-plane axis length, not only a rotated or reindexed reference — gave
  incorrect bulk structure-factor amplitudes. This bug was present in both
  the accelerated (numba/C++) and plain-Python code paths in all previous
  released versions, up to and including v1.5.0. See the CTR structure-factor
  documentation for details.
  
- Corrected the reciprocal-coordinate transform of the Film reference slabs
  generated for multi-cell ``PoissonSurface`` terminations. Previously, these
  slabs retained the underlying one-cell transform, so surface-minus-Film
  replacement failed to cancel for a bulk-equivalent supercell and introduced
  artificial finite-slab oscillations into calculated CTRs.
- Corrected ``PoissonSurface`` etching to retain every empty structural layer
  that subtracts material from the underlying Film. Deterministic negative
  integer widths now remove exactly the requested number of layers and retain
  the correct exposed termination and surface height.
- Corrected ``EpitaxyInterface`` to accumulate the strain-coupled height of
  every structural layer. The previous calculation advanced a complete unit
  cell using only its final layer's strain, creating a layer-cycle-periodic
  displacement and artificial quasi-Bragg intensity at systematic extinctions
  for broad interfaces.
- Optical profiles now preserve areal optical content under surface-normal
  strain, keep ionic forward scattering factors for charged species, avoid
  merging layers beyond the requested z tolerance, and remain finite at the
  exact p-polarized critical-angle limit.
- Optical reflectivity and full wavefield calculations now evaluate angle
  arrays with NumPy-vectorized kernels while preserving the caller's input
  shape.
- Corrected film and epitaxy-interface anchoring, stacking, and support
  ownership across strained interfaces.
- Fixed missing support in one-dimensional electron-density calculations and
  corrected atomic-coordinate stacking when splitting unit cells into layers.
- Added a C++ electron-density backend and bounded caches for atomic form
  factors, anomalous scattering factors, and accelerated form-factor lookup.
- Reciprocal-space mapping now maps detector images through a work block
  shaped as a brick in (row, column, frame) rather than a run of one
  flattened image, and can map several consecutive images in a single native
  call. On a rotation scan two adjacent images land as close together in
  reciprocal space as two adjacent pixels do, so a brick merges
  contributions the per-image block could not see: on a 3651-frame Pilatus
  6M scan, mapping eight images together emits 0.60x the records for the
  same samples. Contributions merge inside the kernel rather than in the
  checkpoint accumulator, which associates the same sums differently — with
  fewer intermediate roundings, so slightly better conditioned. Which voxels
  are reached, and how many detector samples reach each of them, are
  unchanged. Reciprocal-space reconstruction has not appeared in a release
  before this one, so no previously published result is affected; but a job
  resumed against a scratch directory written by an earlier development
  build will contain checkpoint parts from both association orders.
- Mapping several images per call uses a scheduler of its own, which runs a
  few concurrent native calls with the thread budget split between them and
  hoists whole-frame correction into the prefetch pool, so one call's
  GIL-held Python work overlaps the next call's native work instead of
  queueing behind it. Measured 0.87x the mapping wall time of the
  per-image pipeline at four images per call on a 3651-frame rotation scan.
- The number of images per call is now measured per job rather than
  configured. Grouping only helps while consecutive images land within about
  one voxel of each other, so the job's own geometry is probed at three
  points in the scan to decide whether it does, and the group size is then
  the largest the memory budget can afford without giving up concurrency.
  Scans whose angles do not advance monotonically, such as interlaced ones,
  map one image per call as before. On a 0.1 deg/frame rotation scan this
  chooses four images per call and maps at 0.88x the previous wall time.
- Reciprocal-space mapping now proves a detector pixel cannot reach the
  output grid before subdividing it, instead of subdividing every pixel to
  full depth whatever it reaches. The adaptive subdivision stopped early
  when a cell's corners shared one voxel, but had no case for a cell whose
  corners all fall *outside* the grid, so a pixel that contributed nothing
  cost exactly as much as one landing squarely inside — 41 coordinate
  evaluations per pixel at ``balanced`` accuracy either way. That is the
  common case for the small feature volumes automatic volume selection
  produces, where most pixels miss most grids: mapping one crystal
  truncation rod measured 7.7x faster, and a grid the scan does not reach at
  all 6.5x, with mapping a grid every pixel reaches unchanged. The test is a
  bounding box around the pixel's mapped corners, widened by a rigorous
  bound on how far the footprint's interior can stray outside them, so a
  grid narrower than a single pixel's footprint is still subdivided; which
  voxels are reached, and how many detector samples reach each of them, are
  unchanged. A new ``skipped_pixels`` profile counter reports how many
  pixels were settled this way.
- The reciprocal-space checkpoint estimate now measures each output grid
  on a frame that actually reaches it, and scales it by how much of the scan
  does. It previously probed one frame in the middle of the scan for every
  grid, which is sound for a single grid spanning the measured volume but
  not for the small feature volumes automatic selection produces: a crystal
  truncation rod at a fixed ``(H, K)`` is crossed over a narrow range of
  sample rotations, so the middle frame usually reaches none of them and the
  estimate came back as no data at all, for every grid, whatever its size.
  On a 27-rod job every grid now returns an estimate, where none did before.
  Three things were wrong underneath and are fixed together: one wall-clock
  probe budget was divided between the grids, leaving as few as two sampled
  pixels of a six-megapixel frame at a few dozen grids (the budget is now
  per grid); the sample was capped at two megapixels regardless of detector
  size, so a thin locus of reaching pixels was found or missed depending on
  where the sample tiles landed (the cap is now the detector, which is
  affordable because a pixel that cannot reach the grid is no longer
  subdivided); and a run of sample tiles that found no records has a spread
  of exactly zero, which the convergence test read as a converged
  measurement and stopped on, ending the sampling precisely on the grids it
  had learned nothing about. The frame it probes is a typical reaching one
  rather than the one that reaches most squarely, since the density is
  multiplied by every reaching frame and a peak reported as an average
  overstated a rod's records by nearly nine times; the strongest frame is
  kept as a fallback for volumes a typical frame grazes too lightly to
  measure. Checked against a mapped slice of a 27-rod scan, the estimate is
  now within about twice the records actually accumulated, where the same
  comparison before these changes was zero. It remains an estimate from a
  sampled frame and a sampled set of pixels, not a count. Estimated file
  counts and sizes shown in the dialog are affected; the mapping itself is
  not.
- Corrected the detector band height used for reciprocal-space mapping,
  which was still derived from the worst-case adaptive leaf count rather
  than from the record ceiling the memory prechecks use. At the
  ``very_high`` and ``maximum`` accuracy settings this over-estimated a
  pixel's cost by four orders of magnitude and split the detector into
  extremely thin bands — one row per band on a Pilatus 6M at ``maximum``,
  giving 2527 native calls per image instead of six. Band height no longer
  depends on the accuracy setting. Measured throughput at ``balanced``
  accuracy is unchanged; the fix matters at the two highest settings.
- Reciprocal-space mapping no longer copies each detector tile out of the
  corrected images before mapping it. Detector tiles partition the image,
  so gathering every tile into its own buffer copied each corrected image
  exactly once — about 105 MB per image on a Pilatus 6M — purely to give
  the native call a shape it did not need. It now takes the whole images
  plus the rectangle to map and reads that rectangle in place. Measured
  0.84x the mapping wall time at ``Center only`` accuracy on a 3651-frame
  rotation scan, with every reconstructed value identical bit for bit.
- Image correction now applies the per-pixel solid-angle and polarization
  factor, the exposure and monitor normalizations, and the non-finite
  check that masks bad pixels in a single native pass, instead of eight or
  nine full-image NumPy passes over the same arrays. The arithmetic, its
  order and its uncertainty propagation are unchanged, and the results are
  identical bit for bit. Measured 0.92x the mapping wall time at ``Center
  only`` accuracy on the same scan; the saving is memory traffic, so it is
  largest where the mapping itself is cheap.
- The reciprocal-space reconstruction documentation now says which footprint
  accuracy setting to choose, and why. Each setting's effect on a
  reconstructed intensity was measured against that voxel's own counting
  error: ``Balanced`` is sufficient for a full rotation scan, while
  ``High``, ``Very high`` and ``Maximum`` shift intensities by 0.02 sigma or
  less and are not distinguishable from ``Balanced`` by the data, at roughly
  4x, 15x and 100x the runtime. ``Center only`` is genuinely lossy and also
  misses about 4% of the voxels the other settings reach. No behaviour or
  default has changed.
- A segmented ("interlaced") scan now provides the counters its segments
  share. It previously reported no counters at all, so combining scans in the
  segmented scan loader silently dropped every monitor, the exposure time and
  everything else the backend reads from the file: the monitor normalization
  offered nothing to pick, exposure normalization was skipped, and no
  auxiliary counter was written to the database. A counter is taken over when
  *every* segment provides it, since one that only some segments have would
  misalign all following values, and the counters that are dropped for this
  reason are named in the log. Counters held once per segment, such as a
  segment's exposure time, are expanded to one value per image, so segments
  measured with different exposure times or monitors now normalize correctly
  against each other. Sorting the segments by axis value reorders the counters
  with the images.
- A segmented scan now also describes its detector arm. ``gamma_arm``,
  ``delta_arm``, ``arm_angle_frame`` and ``continuous_exposure`` were dropped
  along with the counters, so the per-pixel conversions fell back to the fixed
  arm position from the configuration and converted every image of a segmented
  scan at the wrong place -- an XRR measurement split into several
  ``a2scan th tth`` segments was the case that showed it. The arm is merged
  conservatively, since a wrong arm position yields plausible-looking angles
  rather than an error: the arm motors have to be provided by every segment
  and all in the same form, either a single fixed value per segment or one
  value per image, and a mix of the two is refused because a fixed value often
  means a backend did not find the motor. Fixed values that differ between
  segments are expanded to one value per image, which is where the arm
  actually was. ``arm_angle_frame`` and ``continuous_exposure`` must match
  exactly; segments that disagree, or that state one of them only in part, are
  reported in the log and the property is left to the configuration.
  Disagreement about ``arm_angle_frame`` also blocks the arm angles
  themselves, since the segments' motor values would then be in different
  conventions. Reciprocal-space reconstruction was never affected: its
  exposure bounds already read each segment's own arm, and they now agree with
  the arm the rest of the program sees.

- **Reducing a rocking scan now uses the detector geometry stored with that
  scan**, instead of whatever calibration the application happens to hold.
  *This changes saved numbers for any reduction run against a different
  calibration than the one the curves were extracted with.* The out-of-plane
  acceptance and the solid-angle compensation are properties of the geometry
  the data was taken with, so reducing from a script that has not loaded the
  matching configuration, or after another calibration was opened, silently
  produced a wrongly scaled ``F2_hkl``: on a real scan it scaled every
  acceptance by 2.3, with nothing in the output to show for it. A scan that
  stores no detector geometry warns and is left on the acceptance-blind scale
  rather than using the wrong one.

- **Integrating a scan whose rod leaves the detector no longer fails.** Frames
  where the rod never reaches the detector carry region positions that are not
  finite; the solid-angle and polarization corrections rejected those with
  ``OverflowError`` or ``ValueError`` and aborted the integration. They now
  yield a neutral factor for such frames, which carry no counts anyway. A
  region size that is finite but not positive is still an error.

- **The command-line interface starts again.** ``--cli`` selected the Qt
  ``minimal`` platform plugin, which has no font database, so loading the
  icon font raised ``FontError`` before any batch script could run. It now
  uses ``offscreen``, and an explicitly set ``QT_QPA_PLATFORM`` is respected.

GUI changes:

- The "Scan data" and "Reciprocal space navigation" panels no longer reserve
  horizontal space they do not need. In the "Scan data" panel, spin boxes are
  sized for the values that are typically entered instead of
  the widest value of their range, the integration option check boxes reflow
  into one or two columns depending on the available width, tab labels and the
  backend combo box elide, and long descriptions wrap. That panel can now be
  made about 20% narrower than before and, unlike before, can be resized at
  all. All widths follow the font metrics and the current widget style, so
  they scale with high DPI settings. Some labels were shortened: the ROI sizes
  state their pixel unit in the group title instead of on every spin box,
  "Start H_0:"/"Direction H_1:" became "H_0:"/"H_1:", "ROI size (hxv):" became
  "ROI (h, v):", and "Integrate at multiples of:" became "Multiples of:"; the
  full wording is available as a tool tip.
- In the "Reciprocal space navigation" panel, the ``H``/``K``/``L`` boxes of the
  reflection tool bar keep their previous width but are no longer fixed, so the
  tool bar compresses them before it moves controls into its overflow menu. The
  reflection edit and automatic UB tool bar groups wrap onto a second row when
  the panel is narrow, the mismatch read-out wraps, and the reflection table
  tabs elide. That panel can now be made about 45% narrower. The
  ``Auto UB/Reflections`` group is now called ``Auto UB`` and the
  ``Resolution limit`` control ``Resolution``; the documentation was updated
  accordingly.

- The position readout of the image plot now shows ``HKL`` as a single
  bracketed triplet instead of three separate ``H``, ``K`` and ``L`` fields,
  and reports the momentum transfer of the selected reciprocal-space frame as
  ``Q[alpha]``, ``Q[lab]``, ``Q[omega]``, ``Q[chi]``, ``Q[phi]`` or
  ``Q[cryst]``. The field is relabelled when the frame selection changes.
  Both triplets are shown with five decimals, and the two fields are sized so
  that the full triplet is visible instead of being elided. Pixel coordinates
  are shown with two decimals, which is the space this needs.

GUI fixes:

- The Q-plot now restores the plot orientation when it is switched off. The
  x-axis origin was flipped on entering but never recorded or restored, and
  the y-axis restore was tied to the maximum/sum image, so it was skipped
  whenever no additional image was displayed. The conversion itself is now
  guarded as well: a failure reports an error and leaves the displayed image
  and both axes untouched, instead of leaving the plot half-converted with the
  scan image hidden.
- The Q-plot ordinate now follows the geometry instead of always pointing
  upwards. In an inverted, downward-scattering setup such as the one at ID31 —
  recognised from the azimuthal reference, not hardcoded — the out-of-plane
  coordinate grows towards the bottom of the detector image, and drawing it
  upwards showed the reciprocal-space image mirrored with respect to the
  detector image.
- The position readout is now correct while the Q-plot is switched on. The
  plot axes hold momentum transfer there and not detector pixels, so the
  ``X``/``Y`` labels were wrong and ``HKL``, ``del``, ``gam`` and ``Q`` were
  computed as if the cursor were on a pixel. The two axis fields are now
  labelled ``q_par[<frame>]`` and ``q_perp[<frame>]`` and shown with five
  decimals, and the remaining fields are obtained by inverting the conversion,
  so hovering a point of the Q-plot reports the same ``HKL`` and the same
  detector angles as hovering the pixel it came from. The reported ``Q`` is
  the reconstructed vector, so its components are exactly the coordinates
  under the cursor; it is unrefracted in the Q-plot because the axes are
  unrefracted as well, while ``HKL`` stays refraction corrected in both modes.
  Positions that no pixel maps to — the corners of the rebinned grid, or
  anything outside the Ewald sphere — are shown as ``------``.
- Cancelling or resetting the machine parameter or the crystal parameter
  dialog now restores the configuration that was active when the dialog was
  opened. Both dialogs apply every edit immediately, so restoring the widgets
  alone left the edited values active, and the discarded configuration stayed
  in use until it was overwritten or a config file was loaded.
- The footprint correction dialog now fits a normal screen. Both the
  analytical-shape and the measured-profile groups used to be given layout
  space at once, only one of them disabled, and everything was stacked in a
  single column below a full-width schematic image and a 220-pixel preview
  plot -- together taller than most displays. It is now two columns, the
  beam and sample inputs on the left and the sample position and preview on
  the right; the inactive beam-model group is hidden rather than merely
  disabled, so it stops reserving space it is not using; the schematic image
  is capped; and the preview plot is a little shorter.
- Loading a stored configuration from the database now refreshes the ROI and
  reflection overlays and the Q-plot. ``mu``/``chi``/``phi``, the UB matrix
  and the detector geometry were already updated correctly and immediately --
  every live angle and HKL readout reads them fresh rather than from a cache
  -- but nothing told the plot to redraw, so it kept showing reflection
  markers, ROI positions and the reciprocal-space conversion computed from
  the geometry active *before* the load, which looked like the angle-to-HKL
  conversion itself had not updated. Loading a configuration now emits the
  same replot request every interactive machine-parameter, crystal-parameter
  or U-alignment change already does.

ESRF ID31 beamline support and reciprocal-space display:

- Detector images can now be displayed in reciprocal space. The new ``Q-plot``
  toolbar action rebins the currently shown image (single image, maximum, or
  sum) onto a regular grid of in-plane and out-of-plane momentum transfer
  using pyFAI's ``FiberIntegrator``, which requires pyFAI >= 2025.1. With an
  older pyFAI the action reports an error and stays disabled. A drop-down next
  to the action selects the reciprocal-space frame: ``Q_alpha`` (the surface
  frame returned by ``QAlpha``, the default), ``Q_lab``, ``Q_omega``,
  ``Q_chi``, ``Q_phi`` and ``Q_cryst``. The frames that undo the ``omega``
  rotation are only defined for a single image and are refused for maximum and
  sum images. **This feature is experimental and its conventions may still
  change.**
- The reciprocal-space conversion lives in the new module
  ``orgui.app.qconversion`` and is exact for arbitrary azimuthal references.
  It is deliberately part of the application layer rather than of
  ``orgui.datautils.xrayutils``, so that it is not mistaken for production
  reciprocal-space code. pyFAI's ``sample_orientation`` flag can only express
  quarter turns and its rotations are composed about fixed axes, neither of
  which matches orGUI's continuous azimuth convention, so orGUI supplies
  ``FiberIntegrator`` with its own unit definitions. The result agrees with the
  per-pixel ``QAlpha`` calculation to numerical precision; see the geometry
  documentation for when to use which.
- Added the compiled extension ``_qconversion_cpp``, which converts a full
  detector image in a single pass. A 6.2 megapixel Pilatus 6M image is
  converted in roughly 50 ms; a numpy implementation is used when the extension
  has not been built. The pyFAI integrator is reused while the conversion is
  unchanged, so stepping through images no longer resets it for every image.
- HDF5 files that are still being written can now be refreshed from the GUI.
  The tree view is rebuilt and the current scan reloaded without restarting
  the application.
- Added a ``BlissScan_EBS_p4`` backend for the ID31 Pilatus4 detector, an
  example backend under ``examples/backend/ID31_EBS_p4_backend.py``, and the
  ``ch8153`` beamtime.
- Automatic beamtime detection now falls back to ``id31_default_p4`` when no
  listed beamtime matches; the fallback geometry describes a Pilatus4 4M CdTe
  detector. For older ID31 P3 data, disable automatic backend selection and
  select ``id31_default`` manually.
- Maximum and sum images are now untoggled when the image number changes, and
  the maximum/sum toolbar icons no longer get out of sync with the displayed
  image.
- The Q-plot now stays switched on and follows the display instead of being
  turned off. It is rebuilt when the image number changes, when the maximum or
  sum image is toggled, when the frame is changed, and when the machine angles,
  the azimuthal reference, the energy or the orientation matrix are edited.
- The ``Q-plot`` toolbar action now has an icon, a capital Q, instead of being
  the only text button in that toolbar. The text is kept as the action name
  and the tooltip is unchanged.
- **BREAKING CHANGE:** HDF5 file locking is now disabled by default
  (``HDF5_USE_FILE_LOCKING=False``), so that files still open for writing by
  the acquisition system can be read. A manually set environment variable
  still wins, and ``--hdflocking`` / ``-l`` restores the previous behavior.
- **BREAKING CHANGE:** the segmented ("interlaced") scan loader no longer
  guesses a file's layout from a hardcoded list of beamtime ids. Backends can
  now answer directly with the new optional ``Scan.listScans`` classmethod,
  which returns the scan identifiers -- numbers such as ``[1, 2, 10]``, names
  such as ``["ascan_12", "dscan_3"]``, or ``(identifier, label)`` pairs to
  label the rows of the selection dialog. Backends that do not implement it
  are handled by applying their own ``parse_h5_node`` to every entry of the
  file root, which requires no backend change but relies on ``parse_h5_node``
  raising for entries that are not scans. Either way the loader can no longer
  disagree with how the same backend opens a single scan. This fixes the
  ``id31_default_p4`` backend, which the old list did not cover, and makes
  custom backends work regardless of what their class is called -- the example
  backend under ``examples/backend/ID31_EBS_p4_backend.py`` was itself
  affected. Backends addressed by a name rather than by a number are now
  supported here as well, which makes segmented scans work for the legacy
  ``ch5523`` beamtime for the first time: it was listed as ID31-style, so the
  loader looked for a ``"<scan>.<subscan>"`` name its files never had and
  raised before showing the dialog. Subscans such as ``1.10`` are no longer
  mistaken for the ``1.1`` fast-counter subscan.

Reciprocal-space reconstruction:

- Reciprocal-space jobs run from the command line, including SGE and Slurm
  batch tasks, are now much more verbose. Every ``orGUI rsmap`` command
  writes a log to standard error (the result JSON still goes to standard
  output alone) recording the orGUI version and interpreter, host and
  process ID, the scheduler environment variables that are set, the job
  digest, output and scratch paths, the selected grids, the resolved thread
  and memory budgets, the frame ranges the process owns, how many
  checkpoints were reused instead of remapped, and how long each stage
  took. A failing task logs its traceback before exiting. New
  ``--log-level``/``--verbose`` and ``--log-file`` options select the
  verbosity and keep an additional copy on disk; the Cluster tab has
  matching ``Log level`` and ``Log directory`` fields that are baked into
  the generated batch scripts, which now also echo the task index, host,
  and start time before Python starts.

- Fixed a rare hang at the end of a mapping run. Every frame was mapped and
  every checkpoint written, and the job then waited forever while shutting
  down its worker pools, consuming no CPU. Worker pools now wake their
  workers explicitly when they stop instead of relying on a queue timeout,
  which a CPython 3.12 defect could leave pending indefinitely. Affected
  runs produced no wrong data: the reconstruction was complete and could be
  resumed after killing the process.
- A run that maps frames but produces no records now fails instead of
  writing an empty checkpoint that later resumes count as finished. Set
  ``ORGUI_ALLOW_EMPTY_MAPPING=1`` for the legitimate case of a grid that
  covers no part of the reciprocal space the selected frames reach.
- Known limitation: roughly one mapping run in twenty was observed during
  development to produce no records at all for reasons not yet understood,
  which the check above now turns into a failed run that can simply be
  repeated rather than a silently empty result.
- Added optional per-frame content fingerprinting
  (``ORGUI_FRAME_FINGERPRINT``) that reports detector frames arriving with
  duplicated or empty content, and a shutdown watchdog
  (``ORGUI_SHUTDOWN_WATCHDOG_SECONDS``, default 300 s) that reports the
  state of a worker pool taking unusually long to stop. Both are diagnostic
  only and change no results; see the reciprocal-space reconstruction
  documentation.
- Added a centralized, out-of-core reciprocal-space reconstruction pipeline.
  A new "Reconstruct reciprocal space" dialog (Configuration menu) defines
  HKL/Q output grids, previews coverage and storage cost, and prepares,
  runs, and resumes jobs locally or from the command line via a new
  ``reconstruction_cli`` entry point.
- Added a shared HDF5 output-settings dialog (chunk shape, compression)
  reachable from both the reconstruction dialog and the Configuration menu.
- Exposure-time normalization and monitor-counter corrections now live in
  the reconstruction dialog rather than the shared scan-options panel, since
  they affect reconstruction output only, not ROI/CTR image integration.
- Replaced the Parquet-based scratch format and its separate reduce phase
  with checkpointed HDF5 scratch files: scratch/checkpoint file count is now
  driven by data volume versus the configured memory budget (a small,
  user-configurable ``Checkpoint count`` floor, default 10), not by output
  grid chunking. This fixes a real crash (``OSError: Too many open files``)
  that the old chunk-driven file count could trigger on a large production
  job, and removes the ``pyarrow`` dependency (``orGUI[reconstruction]`` now
  only needs ``hdf5plugin``). Reduction is now folded into mapping instead of
  running as a separate pass.
- Restored multi-node cluster batch execution (SGE/Slurm job arrays) for the
  checkpointed scratch format: each array element now maps a full,
  independent, disjoint share of the scan's frames, and a single dependent
  finalizer job merges every node's checkpoint files directly. The array
  size is a new **Number of nodes** cluster setting, baked into the
  generated ``cluster-map``/``cluster-finalize`` commands as an explicit
  ``--total-tasks`` argument rather than inferred from the scheduler at run
  time -- most schedulers besides Slurm never expose a running task's total
  array size to it.
- Reciprocal-space mapping now overlaps image loading with image
  processing instead of loading each frame fully before starting the
  next: a small prefetch-reader pool feeds a bounded queue that a pool of
  compute workers drains, and the reader pool grows and shrinks live
  based on how often compute sits waiting for an image. Progress messages
  now also report the current prefetch reader count.
- Fixed a race in that prefetch pool where a frame already claimed by a
  reader thread could be silently dropped -- never mapped, and never
  counted as done -- if the reader pool happened to shrink (or the job
  failed) while that reader was still waiting for a compute slot. The
  dropped frame's count was never decremented, so the affected job would
  hang indefinitely instead of finishing or reporting the failure.
- ``Native threads per image`` is now automatic by default: mapping
  starts image-parallel and periodically rebalances native threads per
  image against concurrent images live, using the real, currently
  measured image delivery rate, instead of a single fixed value used for
  the whole job. The dialog's field is now an optional override
  (unchecked = automatic, checked = pin a fixed value as before).
  **Breaking:** a prepared-but-not-yet-run job JSON from an older orGUI
  version is no longer accepted (schema version bump) -- re-prepare it.
- Fixed the concurrent-image-worker memory estimate summing every
  detector tile's worst-case native working set instead of using only
  the single largest tile (a worker processes its tiles one at a time,
  never simultaneously). On any job with more than one detector tile,
  this had silently capped concurrent image workers to roughly
  ``thread_budget / tile_count`` regardless of the actual memory budget
  -- on a real multi-tile production job this meant only 6 of 24
  requested threads were ever used.
- The "Output grids" tab now shows a live estimate of checkpoint
  scratch-file and cluster-job counts (single-node total, per-grid
  breakdown when more than one grid is defined, and a separate estimate
  for the Cluster tab's node count when it's more than one), updating
  automatically as grids or related settings change.
- Narrowed the native per-record chunk index, local-voxel index, and
  contributor count from 64-bit to 32-bit, reducing the native reduction
  step's per-record footprint from 48 to 40 bytes -- measured 12-24%
  faster mapping under realistic multi-threaded load, since that step is
  memory-bandwidth-bound rather than compute-bound. A new
  construction-time check rejects any output grid whose ``chunk_shape``
  or grid size could overflow the narrower 32-bit index, with a clear
  error naming which bound was exceeded, instead of silently producing
  corrupted indices deep inside the native kernel.
  **Breaking:** this changes both the checkpoint scratch format (schema
  version bump; an already-running job's in-progress checkpoints cannot
  resume under the new 40-byte row format and must be re-run from
  scratch, in addition to the usual re-prepare-a-not-yet-run-job
  consequence) and the final output file schema -- every grid's
  ``contributors`` output dataset is now ``uint32`` instead of
  ``uint64``. Any downstream script that reads ``contributors`` assuming
  ``uint64`` needs updating.
- Each native mapping worker thread now reuses a single memory arena
  across every detector block it processes, instead of allocating and
  freeing a fresh working buffer per block. Under heavy thread
  contention this previously caused a severe slowdown from allocator
  lock contention (tens of times slower at high thread counts in
  isolated testing); reuse removes that contention with no change to
  the mapped result.
- Combining every detector block's mapped records within one frame now
  merges them directly instead of concatenating everything into one
  list and re-sorting it from scratch. Each block's own records were
  already sorted and deduplicated; the merge exploits that instead of
  discarding it, with no change to the mapped result.
- The native two-way sorted-batch merge used when combining each frame's
  records into a checkpoint now runs in a single pass instead of
  scanning the input twice (once to size the output, once to fill it),
  halving its comparison work with no change to the merged result.
- Routing a frame's records into its checkpoint no longer holds one
  job-wide lock for the entire merge. That merge can itself take longer
  than a single frame's own mapping time under fine (low-redundancy)
  output grids, and the lock previously serialized every concurrently
  running frame worker behind it, even for frames destined for a
  different checkpoint or grid entirely. The merge now runs outside the
  lock; an in-flight-call counter keeps the checkpoint-flush decision
  correct so a later frame's routing can never flush a checkpoint while
  an earlier frame's merge into it is still running.
- Mapping a pixel onto its output voxel no longer needs integer
  divisions. The native kernel identifies a voxel internally by packing
  the three axis indices into one 64-bit value, so splitting that value
  into the stored chunk and within-chunk indices is now shifts and masks
  instead of ten 64-bit divisions per mapped voxel, and the per-axis
  grid-bounds test evaluates all three axes without an early exit. On a
  real beamtime dataset this made the mapping stage 1.13-1.22x faster
  (1.22x at a 1000-voxel-per-axis grid, 1.13x at 2000) with
  bit-identical output -- verified record for record against the
  previous implementation over 1.5 million mapped voxels. The internal
  voxel identifier is not part of any file format; stored chunk and
  local voxel indices are unchanged. A new construction-time check
  rejects any grid needing more than 64 bits of voxel index across the
  three axes, which no physically meaningful grid approaches (a
  5000-voxel-per-axis grid uses 39).
- Mapping now remembers the previous pixel's output voxel, and the
  ``center`` accuracy preset no longer builds a per-pixel list of
  sub-pixel contributions it cannot have. Neighbouring detector pixels
  usually land in the same voxel, so reusing the previous accumulator
  replaces most of the per-voxel lookups with a single comparison; and at
  ``center`` accuracy each pixel contributes exactly one voxel with a
  weight of one, so the scratch list, its sort, and its
  duplicate-merging pass had nothing to do. Together these made mapping a
  further 1.14-1.31x faster on a real beamtime dataset, again with
  bit-identical output verified record for record. The gains stack with
  the change above: from before both, mapping is 1.57x faster single
  threaded at a 1000-voxel-per-axis grid.
- Mapping walks each detector block's row and column forward instead of
  recovering them from the pixel's flat index, removing an integer
  division and remainder per pixel for about 2% less mapping time, with
  identical output.
- The native work block is now sized from the accuracy preset instead of
  being a fixed 65536 detector pixels: 16384 pixels at ``center``,
  halving for each further adaptive depth (8192 at ``low``, 4096 at
  ``balanced``, and so on). A block's working set is the pixel stream it
  reads (roughly 41 bytes per pixel of intensity, variance, mask and
  detector corner rays) plus the accumulator it builds, and throughput
  is best when that stays inside a typical 1 MiB per-core L2 cache;
  65536 pixels overran it at every depth, and also left a detector tile
  with only 16 blocks, too few to occupy every worker thread. Deeper
  subdivision adds per-pixel state that competes for the same cache, so
  the block that fits shrinks with depth. Measured across every size
  from 2048 to 131072 pixels, at depths 0 to 2, at 12 and 24 threads and
  at two grid resolutions: mapping a frame is 1.3x to 1.4x faster.
  **Results can differ in the last bits from runs made with the previous
  block size.** Voxel contributions are summed per block and the blocks
  are then merged, so the block size determines the order in which
  floating-point values are added, and that order determines the final
  rounding. This is inherent to accumulating in parallel over a
  partition -- any block size, thread count or partitioning that changes
  the grouping changes the last bits -- so it cannot be designed away
  and is reported here rather than hidden. Differences are at the level
  of double-precision rounding and far below counting statistics; set
  ``work_block_pixels`` explicitly in a job to reproduce an older run
  bit for bit.
- Detector tiles are now full-width row bands of equal height instead of
  a square grid. The grid left tiles of very unequal size (a 2527x2463
  detector became nine tiles spanning 198,785 to 1,048,576 pixels, a
  factor of 5.3), and because every tile was cut in both directions, no
  tile was a contiguous slice of the corrected frame -- so the copy each
  tile makes before the native call was a strided gather rather than a
  no-op. Equal full-width bands make that copy free, give every tile the
  same number of native work blocks, and cut the number of native calls
  per frame. Measured on a real dataset: the per-tile copy drops from
  16.8 ms to 3.2 ms per frame, and mapping is about 1.05x faster end to
  end. An explicit ``tile_shape`` on the job still produces the previous
  grid, unchanged. Like the work-block size, tile boundaries determine
  how voxel contributions are grouped before being merged, so results
  can differ in the last bits from earlier runs -- see the note on
  summation order above.
- Fixed the calibration probe raising ``Detector tile exceeds the native
  memory budget`` instead of returning an estimate. The probe sizes its
  own sample tiles from a fixed two-million-pixel ceiling, while the
  native kernel refuses any tile whose worst-case record footprint
  exceeds its memory budget -- a limit that shrinks by the subdivision
  factor at every adaptive depth (about 50 million pixels per call at
  ``center`` against 128 thousand at ``maximum``). Once that limit fell
  below what the probe could ask for, the probe failed, which for the
  highest accuracy presets meant an error raised from GUI code on an
  ordinary settings change. Sample tiles are now bounded by the same
  limit the kernel enforces.
- The calibration probe's bootstrap tile is no longer taken from the
  detector corner. The bootstrap fixes the per-pixel rate that the rest
  of the sample size is derived from, and a corner is systematically
  unrepresentative -- it maps partly outside the output grid and is
  often masked, measuring half the records per pixel of the detector
  centre on a real dataset. Underestimating there inflated every later
  sample, so the probe overran its wall-clock budget by up to 2.2x.
  The bootstrap now starts at the centre and moves outwards to avoid
  masked regions, keeping the probe within 1.1x of its budget at every
  accuracy preset.
- The calibration probe now samples adaptively over a scrambled Sobol
  sequence instead of committing to one sample size up front and drawing
  independent uniform positions. The quantities it averages vary smoothly
  across the detector, so where its tiles land decides how good the
  average is, and at the handful of tiles a 0.1 s budget allows,
  independent draws leave whole regions unsampled often enough to matter.
  Tile size is now re-estimated after every tile and bounded in how fast
  it may grow, so an unusually cheap first tile costs one more small tile
  rather than the entire budget, and sampling stops early once the
  estimate has converged. The first tile grows from a single pixel until
  it is long enough to time, rather than starting at a fixed size: at the
  deepest subdivision one pixel already costs tens of milliseconds, so a
  fixed starting tile spent several budgets before the probe had learned
  anything. Measured against a real detector at every adaptive depth the
  kernel supports, 0 through 8, the probe now stays within its budget
  (0.04 to 0.10 s against a 0.1 s budget) where it previously ran up to
  2.5x over, and its record-density estimate varies about 3% between
  repeated probes. What degrades with depth is the sample it can afford
  -- about 1.3 million pixels over 14 tiles at ``center`` against 450
  pixels over 12 tiles at the deepest setting -- not the time it takes.
  The result also reports ``records_per_pixel_relative_error``, so a
  caller can size a safety margin from measured scatter rather than a
  fixed guess. That figure is deliberately conservative -- it treats the
  tiles as independent, while the Sobol sequence is stratified, so it
  overstates the true scatter by roughly two to four times.
- **Dependency:** scipy's minimum is now 1.9 (was 1.0), for
  ``scipy.stats.qmc``. scipy is already a hard dependency; 1.7, the first
  release providing this module, reached end of life in 2021.
- The native work block is now chosen by name rather than as a raw pixel
  count. A block's working set is the pixel data it reads plus the
  accumulator it builds, so a name selects a cache scale: ``minimum`` is
  about 50-75 KiB and fits a typical per-core L1 data cache, ``medium``
  about 0.8-1.2 MiB and fits a typical 1 MiB L2, with ``tiny``, ``small``,
  ``low``, ``high`` and ``maximum`` in between and beyond. ``medium``
  measured fastest and is the default, so the setting can simply be left
  alone; the reconstruction dialog now offers the names instead of a
  free-form number. An explicit pixel count is still accepted and is
  taken literally.
- Every work-block setting, including a pinned pixel count, is now capped
  so the native arenas fit the job's memory budget. Previously nothing
  connected the two, and the arena was reserved for the worst case that
  every leaf of every subdivided pixel reaches a distinct voxel -- so a
  large block at a deep accuracy setting could ask for tens of gigabytes
  per worker thread.
- Automatic ``Native threads per image`` now re-evaluates itself early
  and then backs off, instead of waiting a fixed ten minutes between
  checks. A single fixed cadence served neither end of the range: a job
  shorter than ten minutes never re-evaluated at all, and every longer
  job spent its first ten minutes on whatever the starting guess was. The
  first check is now after 30 seconds, doubling up to the same ten-minute
  ceiling for as long as nothing changes, and resetting whenever it does
  -- attentive while conditions are still moving, quiet once they settle.
- Fixed the same rebalance comparing a whole scan's frame-delivery rate
  against the time to map a *fraction* of one frame. It measures a
  sample tile, roughly a megapixel, and used that directly as though it
  were a frame's mapping time when deciding how many frames must be in
  flight to keep up. On a 6.2-megapixel detector the requirement came out
  six times too low, so every thread count looked affordable and the
  choice fell through to a tie-break rather than the measurement. The
  sample is now scaled to a whole frame, from the pixel count actually
  sampled rather than the requested one, since the sample tile is clamped
  to the detector.
- Automatic ``Native threads per image`` now starts from how many frames
  the memory budget can actually hold in flight, instead of always
  starting at one thread per image. The two are linked: the budget caps
  concurrent frames, so one native thread each can leave most of the
  thread budget idle -- five threads of twenty-four at ``balanced``
  accuracy on a real job. Mapping ran 1.85x slower than it needed to, and
  the live rebalance only corrects this after its first interval, which
  outlasts many jobs. Measured at ``balanced`` accuracy, automatic mode
  goes from 0.77 to 1.30 frames per second, within 2% of the best fixed
  setting; ``center`` accuracy is unchanged, where it was already the
  fastest choice available.
- Fixed reciprocal-space mapping exceeding the memory budget it was
  given. Two things claimed most of the budget independently: the frame
  pipeline sized its worker pool so that concurrent frames alone could
  fill it, while the in-memory checkpoint accumulators were each allowed
  the budget divided by the number that may be active at once -- so their
  sum could approach twice what was asked for. Measured on a real dataset
  at 24 threads against a 10 GiB budget, peak resident memory reached
  12.4 to 14.5 GiB depending on settings. The budget is now split once
  between the two, and the per-frame estimate also counts a frame's own
  mapped records -- every detector tile's output batch plus the transient
  copy made while merging them -- which it previously ignored, leaving
  the pool about a third larger than it believed. Peak is now 5.7 GiB
  (57% of budget) at ``center`` accuracy and 3.8 GiB (37%) at
  ``balanced``, and mapping is *faster* for it -- 3.14 to 4.94 frames per
  second -- because fewer concurrent frames contend for cache and memory
  bandwidth.
- The native accumulator's arena is now sized from measured record
  density rather than that worst case. Post-deduplication density stays
  between 0.46 and 0.87 records per pixel from the shallowest adaptive
  depth to the deepest, because deeper subdivision's extra samples
  overwhelmingly land in voxels a neighbouring sample already reached, so
  reserving one record per leaf over-reserved by up to four orders of
  magnitude at high depth while buying nothing. The arena keeps several
  times the headroom actually needed and still falls back to the heap if
  a block ever exceeds it, so this bounds memory, never correctness;
  mapped output is unchanged, verified record for record.
- **A reciprocal-space mapping run no longer stops partway through when
  automatic mode retunes its thread split.** Changing the native threads
  per image needs a whole new compute pool rather than a resize, and the
  replacement used to be started before the outgoing one was retired.
  Both then drew from the same queue, so the outgoing pool's shutdown
  signals were picked up by the incoming workers, which stopped
  immediately -- leaving the run with no compute workers, no error and no
  progress, indefinitely. Affected runs hung at whichever frame the
  retune landed on, typically within the first minute. The outgoing pool
  is now fully retired before its replacement starts, and any leftover
  signals are cleared while nothing is reading the queue. Mapped output
  is unaffected.
- **Reciprocal-space mapping now discards a whole block of detector at a
  time when it cannot reach the output volume.** The kernel could already
  prove that an individual pixel misses the grid, but only one pixel at a
  time, so every frame paid that proof for all 6.2 million of them --
  including the roughly half of a full rotation whose frames reach the
  selected volume nowhere at all. The same test now runs once per work
  block first, and a block it rejects is never opened. On the reference
  job a frame that contributes nothing became 5.3x faster to reject and a
  frame that does contribute 1.25x faster, 1.46x averaged over the scan;
  a block that cannot be rejected costs about 0.1% extra. Mapped output
  is identical, checked record for record on 21 frames across the scan.
  The profile reports `skipped_bricks`, and `valid_pixels` now counts
  only pixels actually visited. Applies to flat detectors without a
  distortion spline.
- **A reciprocal-space mapping run no longer reads frames that cannot
  reach the reconstruction volume.** Whether a frame's detector can reach
  the selected volume at all depends only on the exposure's angles, the
  detector geometry and the volume, so it is now decided for the whole
  scan before the first frame is opened. A frame ruled out costs no read,
  no correction and no mapping; on the reference job, a small volume
  crossed by a full rotation, 1516 of 3651 frames are ruled out, and
  deciding that for the whole scan takes 0.084 s. The test only ever
  rules a frame *out*, never in. Every one of those 1516 frames was mapped to
  confirm it produces no records. Skipped frames still count toward their
  checkpoint, so resuming an interrupted job is unaffected, and progress
  still reaches 100%. A volume that no frame reaches now fails with the
  existing empty-result error rather than mapping nothing. Set
  `ORGUI_NO_FRAME_SKIP=1` to disable.
- **Multi-volume reciprocal-space mapping skips volumes a frame group
  provably cannot reach.** The geometry prepass now keeps its result for
  each volume, so a frame that reaches one rod no longer invokes the
  native kernel for every other selected rod. Empty contributions still
  count toward each volume's checkpoint. On a 33-rod scan, 87.4% of the
  frame-volume pairs were proven empty; filtered and unfiltered
  checkpoints agree in focused tests for both single-frame and grouped
  mapping. `ORGUI_NO_FRAME_SKIP=1` also disables this per-volume filter.


## [1.5.0] (2026-06-07)

[532b60b](https://github.com/tifuchs/orGUI/commit/532b60bab3073ae9f0ff063a0e119aa9e9957857)...[c574bdf](https://github.com/tifuchs/orGUI/commit/c574bdf0bd5af6fa8258d108e7355c579bfef857)

This is a feature release focused on scripted/headless operation, release
infrastructure, documentation, and several GUI and integration robustness
fixes.

orGUI now has two startup modes. The default graphical user interface is still
the normal interactive application for inspecting images, setting reference
reflections, adjusting ROIs, and visually checking the experiment geometry. The
new command line interface is selected with ``--cli``, ``--nogui``, or
``--headless`` and is intended for scripting, batch jobs, and cluster use. In
CLI mode users can run a Python startup script with ``-i`` / ``--input`` and
work with the preloaded ``app``, ``orgui``, and ``ub`` objects instead of
clicking through the GUI.

Scientific and analysis-impacting fixes:

- Masked pixels are now excluded from rocking-scan counters and the same mask
  handling is applied to the static background image and correction arrays used
  in rocking integration. Results from workflows that combine rocking
  integration with masks, static background subtraction, or correction arrays
  should be checked against the new behavior.
- Fixes for NumPy 2.x compatibility.
- Reference reflection tables with image numbers outside the currently loaded
  scan no longer crash the GUI. Invalid image numbers are reported as warnings
  and the reflection table is updated more defensively.

CLI and scripting highlights:

- ``orGUI --cli`` / ``--nogui`` / ``--headless`` start the headless path, and
  ``-i`` / ``--input`` runs a Python startup script with ``app``, ``orgui``,
  and ``ub`` already available.
- ``--keep-running`` keeps the application alive after a startup script and can
  drop into the embedded shell for interactive inspection.
- ``--cpus``, ``--logfile``, ``--errorlog``, and HDF5 file-locking options make
  batch and cluster runs easier to control.
- CLI runs now print progress and errors to the terminal or selected log files,
  so batch jobs can finish or fail without waiting for a hidden dialog.
- Batch-oriented helpers were added for static and rocking ROI workflows,
  including support for multiple manually defined static rocking scans.

Documentation:

- The orGUI documentation is now available on Read the Docs:
  <https://orgui.readthedocs.io/>.
- End-user release notes are available in this changelog and on the Read the
  Docs release-notes page:
  <https://orgui.readthedocs.io/en/latest/release_notes.html>.

Other user-visible changes:

- Log files can be written for normal and error output.
- Backend load errors are more verbose.
- CHESS QM2/id4b backend examples now include the z motor in the scanned motor
  list, and QM2 log files can be parsed for more accurate timestamps.
- ``NUMEXPR_MAX_THREADS`` defaults to 1 when not already set, avoiding
  oversubscription during parallel or cluster runs.

Thanks to Finn Schröter (Finnjek) for the NumPy 2.x miscut fix and Bragg
reflection image-number crash fix.

### Added

- Add command line interface using Qt offscreen rendering and update logging ([9442123](https://github.com/tifuchs/orGUI/commit/94421236384dd5037e83a98274f2d9fe7a59d74a))
- Add orCLI input prompt token in cli mode ([2de769a](https://github.com/tifuchs/orGUI/commit/2de769a92eb4a71f6ed5e0fca8c1879848826b5f))
- Add batch scripting ([b1116ac](https://github.com/tifuchs/orGUI/commit/b1116ac914a8c2e3b4b6f0bc0eea3039180583ba))
- Add Progress logging API ([0cb8246](https://github.com/tifuchs/orGUI/commit/0cb82464d5461db6ae61e21565bf1c31d722a3d0))
- Add log file support ([28ffb92](https://github.com/tifuchs/orGUI/commit/28ffb928d88610f9c4a45eef7fa1fd604af6d74a))
- Limit deltaS to a median of 1 pixel ROI center distance ([43afb8c](https://github.com/tifuchs/orGUI/commit/43afb8cfe05753d1584ae0d3b9521bc091ca743a))
- Add multiple manual static rocking scans cli function ([7f4f5de](https://github.com/tifuchs/orGUI/commit/7f4f5de3694aae247630302f21321706f28420df))
- Add headless CLI and batch scripting support ([9f5db10](https://github.com/tifuchs/orGUI/commit/9f5db1079b224c7c9bc04c61f118812cb1722b89))
- QM2/id4b add z motor to scanned motor list ([be77c1a](https://github.com/tifuchs/orGUI/commit/be77c1aab81be792c498b6eae15b80eed7e74a4f))
- QM2 add log file parsing for accurate time stamps ([23bd0f7](https://github.com/tifuchs/orGUI/commit/23bd0f774cb58f5bdbb04621e3a0c4d49c725ddd))
- Publish the first orGUI documentation set on Read the Docs ([cdc47d6](https://github.com/tifuchs/orGUI/commit/cdc47d6846ce32403c983f187f5a458b99931d2e), [b71d867](https://github.com/tifuchs/orGUI/commit/b71d86705acabd5a703314238ca2872017d0a9af), [799335c](https://github.com/tifuchs/orGUI/commit/799335c9e2f6a34b55245ecf9be3db79c7f55052), [3417b2b](https://github.com/tifuchs/orGUI/commit/3417b2b41618ba39117c0566edbdb0f21e2a40f4), [5efb16e](https://github.com/tifuchs/orGUI/commit/5efb16e112520c0178ad9911da45c66f47b09a94), [7107429](https://github.com/tifuchs/orGUI/commit/7107429a2c81cf45d7a43ef394bb910731c09070))
- Add GitHub release workflow ([6582566](https://github.com/tifuchs/orGUI/commit/6582566ce3ea10e7dc9a5182c52d00340ea0e893))

### Changed

- Improve messages, progress output, and error reporting in both GUI and CLI runs ([c2ea4c3](https://github.com/tifuchs/orGUI/commit/c2ea4c3b0b51c9caa25f6016abe35cc56b9bd895), [c178fdc](https://github.com/tifuchs/orGUI/commit/c178fdcda1d5aa97bd72feffd48245da800fb09a), [3df9a16](https://github.com/tifuchs/orGUI/commit/3df9a162e68a0a4bba2802c590dffd5d50eb5a08), [e9dc755](https://github.com/tifuchs/orGUI/commit/e9dc7558347c931cb07ca79a9005121775820f69), [2002811](https://github.com/tifuchs/orGUI/commit/20028111fc99e30a439d984c064c006b662af2b7))
- Set the number of CPUs during startup and default ``NUMEXPR_MAX_THREADS=1`` when not already configured ([b6aeda6](https://github.com/tifuchs/orGUI/commit/b6aeda64d7b1285d875c2081bc7594cd950c9afe), [3598f0d](https://github.com/tifuchs/orGUI/commit/3598f0d149b3fa0519166d32233a088def0a3a26))
- Preserve variables created by input scripts for the GUI console ([a810dbf](https://github.com/tifuchs/orGUI/commit/a810dbfab33e4d98985de6abaf65d8180e1e5664))
- Refactor invalid reference reflection image-number handling into warnings and add regression tests ([c574bdf](https://github.com/tifuchs/orGUI/commit/c574bdf0bd5af6fa8258d108e7355c579bfef857))
- Expand project guidance for CTR stack, logging modes, public API docs, and conventional commits ([5df3d9d](https://github.com/tifuchs/orGUI/commit/5df3d9de9e817330dc2b412ff6056c375a89e7fd), [cf87b88](https://github.com/tifuchs/orGUI/commit/cf87b885028a4b2a0f5ee0bec0b011d3b6217ae7), [5f3d214](https://github.com/tifuchs/orGUI/commit/5f3d214ba131ffec360d42aff9cbad8e676ed38d))

### Fixed

- Missing display of static ROI due to numpy 0-d array concatenation ([7654956](https://github.com/tifuchs/orGUI/commit/765495650fd09c4eca92afd4fed7630dc99209e1))
- Restore shell init order, validate startup args, and harden integration errors ([7e9221f](https://github.com/tifuchs/orGUI/commit/7e9221fdfa8a2b2a9cde0cf9a51fc1052c0deb11))
- Handle empty exceptions in logger, ROI I/O and UI symmetry ([991cba3](https://github.com/tifuchs/orGUI/commit/991cba39d8f37368176b951174b3d3b1016cc1c2))
- Explicitly close database in cli mode ([5124656](https://github.com/tifuchs/orGUI/commit/5124656c09fb81188f70fc07c7bdcc80aa73a61d))
- Apply mask to bg image and Carr in rocking integration ([2d22cfb](https://github.com/tifuchs/orGUI/commit/2d22cfb83635597b7beb3f11e6dae95b1c5827ef))
- Exclude masked pixels from rocking counters ([b5f752f](https://github.com/tifuchs/orGUI/commit/b5f752fb9986a68113193eba2f427cdb91a34d0f))
- Resolve ipyconsole.pushVariables to the correct fun member ([a810dbf](https://github.com/tifuchs/orGUI/commit/a810dbfab33e4d98985de6abaf65d8180e1e5664))
- Fix miscut calculation for NumPy > 2.0 ([e2538d1](https://github.com/tifuchs/orGUI/commit/e2538d13e7c6b938ec27a2016df64805935e912f))
- Avoid crashes when Bragg reference reflections have image numbers outside the loaded scan ([9680bee](https://github.com/tifuchs/orGUI/commit/9680bee49af408c9ddd71d6d04834d46ae3502e1))

### Removed

- Remove old doc from README, which is now on Read the Docs ([147e53b](https://github.com/tifuchs/orGUI/commit/147e53b68ae31918034c29357486fce0412d2d2b))


## [1.5.0-rc.1] (2026-05-15)

[532b60b](https://github.com/tifuchs/orGUI/commit/532b60bab3073ae9f0ff063a0e119aa9e9957857)...[7107429](https://github.com/tifuchs/orGUI/commit/7107429a2c81cf45d7a43ef394bb910731c09070)

Release candidate for v1.5.0. The full user-facing release notes are included
in the final [1.5.0](#150-2026-06-07) section above.


## [1.4.1] (2026-03-27)

[260ab5d](https://github.com/tifuchs/orGUI/commit/260ab5d63d3e3cacbefdbc9f62eb640bb0d80e80)...[3f5ce1a](https://github.com/tifuchs/orGUI/commit/3f5ce1a77cfe8bde3f2551dba35d117fbe87f023)

This is a bugfix and maintenance release.

*The last version to support python <=3.10 and NumPy 1.x.* 

Two ***critical bugs*** were fixed that affect physics calculations:

- Allowed Bragg reflections close to the search bounds (usually high Q) were sometimes not found. This bug was present in all previous versions <v1.4.0.
- The complex phase of the Fourier components rho_G of the electron density along z was incorrectly calculated (zDensity_G). This bug was present in all previous versions <v1.4.0.

pyFAI versions 2025.12.0, 2025.12.1 and 2026.2.0 cause a software crash when selecting a detector in the machine parameters.

### Added

- Add support for Pilatus 4 4M in id31 backend ([8977d82](https://github.com/tifuchs/orGUI/commit/8977d82d09598c42b1357e33dd2d0afca4d6f0a4))
- Add ruff linting rules and apply simple fixes ([bb89a41](https://github.com/tifuchs/orGUI/commit/bb89a41f9bc8cc02733ec965e9dfd905ec669e26))

### Changed

- Drop pymca requirement ([9cbf849](https://github.com/tifuchs/orGUI/commit/9cbf8490578e920d1971dc4c8d9487a23e0bdbcc))

### Fixed

- Explicitly close data base upon quitting the app ([f9d0bf0](https://github.com/tifuchs/orGUI/commit/f9d0bf07f1b39fd8e06944b572b1ca256720989a))
- Add fallback version to setuptools_scm configuration ([c3b3345](https://github.com/tifuchs/orGUI/commit/c3b3345ad08de725b07230984a8f0f13a6a30551))
- Fix DetectorCalibration: Qrange and delgamrange calculation ([80c6a0b](https://github.com/tifuchs/orGUI/commit/80c6a0be6795a86c1a62b15eae95b00dd365f28f))
- ReciprocalNavigation: extend the negative hkl calculation bound for allowedReflections_G ([8cea91f](https://github.com/tifuchs/orGUI/commit/8cea91fe7483b9cba011d3763989ac91b3ab01db)), Addresses #29: Bragg reflections at high Q sometimes not found
- ReciprocalNavigation: fix hkl calculation array for allowedReflections_G ([6aad788](https://github.com/tifuchs/orGUI/commit/6aad788e62831ba4cd4c95ecd6ab16e6cf69b8cb)), Addresses #29: Bragg reflections at high Q sometimes not found
- HKLVlieg: PCO calculation - numpy compatibility ([a1ff3d9](https://github.com/tifuchs/orGUI/commit/a1ff3d927f590fe399d3b2c199b1c9edb1ecf325))
- Orgui: Numpy errors in ROI operations ([dc06b17](https://github.com/tifuchs/orGUI/commit/dc06b1770a625bd0ea8a3d80bfbc291ee6685841))
- Orgui: another fix for Numpy 2.4 compatibility ([a56714b](https://github.com/tifuchs/orGUI/commit/a56714bd3b885693cf3a4e147444bb6a414efe1f))
- Remove z phase factor of z Fourier components of electron density ([5cd1746](https://github.com/tifuchs/orGUI/commit/5cd17467eb83e28c5b62bb4298089b388bce50e6)), affected:UnitCell.zDensity_G and UnitCell.zDensity_G_asbulk. Absolute density unchanged., BREAKING CHANGE:phase of hk Fourier components of z electron density were incorrect
- Reenable array arguments phi, chi, omega in HKLVlieg.anglesToHkl ([3629b96](https://github.com/tifuchs/orGUI/commit/3629b968b4878db8308e5c51c8a03295cd40ecea)), addresses #48: Compatibility issues with NumPy 2.4
- Add np.trapz/np.trapezoid compatibility for NumPy 1.6 and >2.0 ([3f5ce1a](https://github.com/tifuchs/orGUI/commit/3f5ce1a77cfe8bde3f2551dba35d117fbe87f023)), addresses #48: Compatibility issues with Numpy 2.4


## [1.4.0] (2026-01-20)

[ef10ee8](https://github.com/tifuchs/orGUI/commit/ef10ee8e805c13b60bb51361c38868da928d7116)...[eb2d82f](https://github.com/tifuchs/orGUI/commit/eb2d82f796a5f34798d7f78f7794ef73b9231332)

This is a feature release with lots of additional bug fixes.

- Added a new dialog which automatically calculates the position of the
  Bragg peak, which helps to improve the U matrix the most and adds it
  to the list of reference reflections.
- Added a Bragg peak search, which searches for the center of mass in a
  small section of multiple images. This can be used to quickly find the
  image and position of a Bragg peak. To be used when an estimate of the
  Bragg position is already given (such as with the new Bragg peak
  dialog)
- Auxilliary counters (potential, temperature, \...) are now also
  integrated in all integration functions.
- A static background image can now be subtracted from the detector
  images. This can be used to subtract static sample environment
  scattering such as water or air (beamline background) scattering.
- Multiple scans can be concatenated and treated as a single scan. This
  is done to avoid high-intensity sample positions which would lead to
  damage to the detector (Thanks to Finn!).
- Positions of Bragg reflections can now be integrated as rocking scans.
  This enables fast conventional single crystal X-ray difffraction
  analysis of Bragg reflection structure factor. Strain with respect to
  the reference lattice can be added for epitaxially grown thin films.
- 2D ROI size can now be dynamically adjusted. Currently, the ROI size
  can be corected for
  - Peak size increase due to scattered beam - detector inclination
  - Peak size increase due to the illuminated sample size. Currently,
    the sample is approximated as a cuboid (size to be set in Advanced
    ROI options dialog) and its outlines are projected onto the
    detector.
- The orGUI hdf5 data base can now be compressed using
  [hdf5plugin](https://github.com/silx-kit/hdf5plugin). This compression
  is not visible to the user, but reduces the file size by a factor of
  2x - 3x. Calculation speed loss is possible and depends on the OS,
  available libraries , etc. See [Issue
  #16](https://github.com/tifuchs/orGUI/issues/16) for an overview.
  Opening compressed data bases with external software requires the user
  to install and import
  [hdf5plugin](https://github.com/silx-kit/hdf5plugin).

### Added

- [ReflectionSelector] add automatic peak search (2d image peak and rocking peak) and automatic Bragg reflection add function ([985f9ca](https://github.com/tifuchs/orGUI/commit/985f9ca803eead6487d68a3341c6652ff39b72cc))
- [ReflectionSelector] add automatic Bragg reflection search dialog ([4fe31db](https://github.com/tifuchs/orGUI/commit/4fe31dbc1a181b9d37561dd16bb488c1b8c6253e))
- [Database] add optional compression, add compression benchmarks ([e468efd](https://github.com/tifuchs/orGUI/commit/e468efdbfcba6bd13a2791674388f84274999a39))
- [RoIntegr] add aux counter integration ([2aa1cc9](https://github.com/tifuchs/orGUI/commit/2aa1cc9ee9e9a4b580562c0df6dd83ece1a4c40a))
- Add static background image subtraction ([b9777f9](https://github.com/tifuchs/orGUI/commit/b9777f90aed18ecad12c6a86c6b5fc6e1a109b08))
- Add social media logo ([e900408](https://github.com/tifuchs/orGUI/commit/e900408ba5c756744ef3a56ac2f5fceaa3c4479c))
- OrGUI.py - add 'select all' functionality when removing curves in the integrated data plot ([cf26b34](https://github.com/tifuchs/orGUI/commit/cf26b348ed726aaa0d51e9960f02f05a520ca39b))
- [CTRplot] add CTR average functions ([915c2d5](https://github.com/tifuchs/orGUI/commit/915c2d53c8e825314d8fbaae856f320c3d10bd10))
- Added functionality to concatenate scans ([2aa59b1](https://github.com/tifuchs/orGUI/commit/2aa59b1233d4bbd8bb4aaaa21622d59ad3da9368))
- Add Bragg reflection rocking integration, add variable ROI sizes ([798269f](https://github.com/tifuchs/orGUI/commit/798269fa23edfd7008f08b17d3d8cccb8f20147d))
- Add missing ROIutils.py ([871f486](https://github.com/tifuchs/orGUI/commit/871f486ea5544ae6d7b487938bfadd38b156de7a))
- Add title showing hkl and s to rocking peak integr graph ([bf42ad6](https://github.com/tifuchs/orGUI/commit/bf42ad67ebe17e0a532074577d80bc518883adbc))
- [config] add compression and autoload setting to config file ([598b558](https://github.com/tifuchs/orGUI/commit/598b55853a135332634edf6b98464209758bf19c))
- Add setuptools_scm for automatic version numbering, update .gitignore ([0c33c71](https://github.com/tifuchs/orGUI/commit/0c33c7194e5a748f8ab8b86d72d4668022329b6e))
- Add cliff.toml for automatic CHANGELOG creation, replace CHANGELOG ([a155cdb](https://github.com/tifuchs/orGUI/commit/a155cdb23fbef6245fba8cf4fb42016f53a805b2))

### Changed

- [orGUI.py] - integrated curves can now be hidden/removed ([9c0a93e](https://github.com/tifuchs/orGUI/commit/9c0a93e39e95a773ef2a5b26a10326548d057e93))
- [ROIRoIntegr] drop requirement of rocking_integrate for s, H_0 and H_1 ([d2400f7](https://github.com/tifuchs/orGUI/commit/d2400f72cb19fd14c8a68acdfd0d6744e62d95b3))
- [Recip Space Nav dock] automatically expand reflection table to its ma size ([02e842a](https://github.com/tifuchs/orGUI/commit/02e842a967d7ed56d53348753af8a42599cfb341))
- [integration] Normalize croibg by the number of available pixels ([c126d5c](https://github.com/tifuchs/orGUI/commit/c126d5c2b2f5ae56189e61c784cfee9585365ab5))
- [RoIntegr] force integrated intensities positive, bugfix in error propagation ([cfbf202](https://github.com/tifuchs/orGUI/commit/cfbf2029d714131c538c4efe3874f3ed5b79eb74))
- Rework integration: Corrections are applied after background subtraction, add scaling of bg image as method of background subtraction, croi, bgroi are now raw counts, add Corrections and bg image as counter in database ([9067dbb](https://github.com/tifuchs/orGUI/commit/9067dbbce4722fe470ea884a8c57e02ba4a3f40f))
- Integrate functions return a status message to handle errors in batch processing ([152a713](https://github.com/tifuchs/orGUI/commit/152a7137f36d46672a616c6a62b85542f85f1d19))
- [Database] Hdf5Model set ownfile=False to avoid multiple open file handles, improve handling of harddrive faults and general I/O errors ([e682e56](https://github.com/tifuchs/orGUI/commit/e682e562fa660f4de4ed05c70ef5b6394e8c90ca))
- Backends.py / id31_tools.py - adjustments to correctly read and process beamtime ch7856 datasets ([d90b3ff](https://github.com/tifuchs/orGUI/commit/d90b3ffeb3984ea8d8dddf11930134d22e8e35f3))
- Merge branch 'master' of https://github.com/tifuchs/orGUI ([fddbe5e](https://github.com/tifuchs/orGUI/commit/fddbe5eeabf4b4df239146bdd17eac3bbd53cc92))
- [CTR] raise more descripitve error when CTR is not in CTRcollection ([a8586ed](https://github.com/tifuchs/orGUI/commit/a8586ed5ab237527e8d5fe458e2ad0c3cd4eee7a))
- Backends.py - further improved ch7856 scan opening backend function ([dfcd034](https://github.com/tifuchs/orGUI/commit/dfcd03439a9cb8a8cec94c71fcdbbb645688bfc4))
- OrGUI.py - optimize plotting of rocking scan curves: scans over panel edges (zero intensity in every point) are not plotted anymore and hiding + removing of curves is fixed ([a3a35fb](https://github.com/tifuchs/orGUI/commit/a3a35fbc3d7838f7029ee4ae20b0aa21ee3e4bac))
- ReciprocalNavigation.py - hotfix of allowed Bragg peak searching function ([9f3ce20](https://github.com/tifuchs/orGUI/commit/9f3ce205eb5b73fd625d84f1cd11da3649212de5))
- QReflectionSelector.py - typo ([5e22e16](https://github.com/tifuchs/orGUI/commit/5e22e166ab053c52fa8b99458cd1249378217790))
- Revert "ReciprocalNavigation.py - hotfix of allowed Bragg peak searching function" ([96aeb74](https://github.com/tifuchs/orGUI/commit/96aeb7432969ce5804008be8b7db849ca109a24f))
- ReciprocalNavigation.py - temporary fix of incorrect Qmax ([5195d34](https://github.com/tifuchs/orGUI/commit/5195d3441173449fc81692eff2d5134ed0fd068a))
- QReflectionSelector.py - catch errors if Bragg lists are empty ([77d24da](https://github.com/tifuchs/orGUI/commit/77d24dad49803b15dfb12aeee880b3d3866f2867))
- OrGUI.py - catch exception in rocking_extraction() ([109c18e](https://github.com/tifuchs/orGUI/commit/109c18e199d1456cc7a50d9df0ef97e4c423410d))
- Orgui.py - small improvements to 'load segemented scan' functionality ([37fc6b7](https://github.com/tifuchs/orGUI/commit/37fc6b7b4b46df099cf76c9086ad954c81bd730c))
- Improvements to scan concatenation function ([64a9351](https://github.com/tifuchs/orGUI/commit/64a93514214847e818c85b741e34bef9d47e10ca))
- Merge pull request #32 from tifuchs/ro-Bragg ([bc77481](https://github.com/tifuchs/orGUI/commit/bc774812da79075f2d5ae9905826f30a75638736))
- [UI] make background image action checkable - allows to disable the image subtraction ([3785b65](https://github.com/tifuchs/orGUI/commit/3785b650d85dbea0f75876d74d28437b0204ca4f))
- Merge branch 'master' into concatenate-partial-scans ([e97da08](https://github.com/tifuchs/orGUI/commit/e97da08bf7e4922b8444bcee1ceebb5c965a7854))
- Merge pull request #35 from tifuchs/concatenate-partial-scans ([c3b6a73](https://github.com/tifuchs/orGUI/commit/c3b6a73cc6ca27dd7f4cc7427a15b524bab72965))
- Update deprecated pyFAI dependencies and functions ([24a4600](https://github.com/tifuchs/orGUI/commit/24a4600332cf4c61754317d23105278b48246dec))

### Fixed

- [RoIntegr] Bugfix: apply mask to s and hkl to handle missing data ([a9829fb](https://github.com/tifuchs/orGUI/commit/a9829fb957d4da457e1bc2dd91f599202a92cb3c))
- [Database] Bugfix: fix gui lock when database has pending operations and main thread is performing database operations by allowing Qt to process events in wait loop ([1822c35](https://github.com/tifuchs/orGUI/commit/1822c353c918fc822a0039fe26f0abcb39a7ada0))
- [RoPeakIntegr] Bugfix: normalize F2 to integration range ([cda3540](https://github.com/tifuchs/orGUI/commit/cda3540077d21eba800551f8efb16a42e93bc4cc))
- [RoIntegr] Fix crash when scan is active which is not in database. ([30b6dd0](https://github.com/tifuchs/orGUI/commit/30b6dd0b92663bde6acd2ba5ffa2ab04f0beefc6))
- [UBcalc] Fix loading of refraction index from config file ([285cbc1](https://github.com/tifuchs/orGUI/commit/285cbc1410f74bbff199567a3f7d45e609c78f64))
- [RoPeakIntegr] Fix peak position interpolation ([cbc907e](https://github.com/tifuchs/orGUI/commit/cbc907e12d46bc5cd629f66aee237bf77eab0473))
- [RoPeakIntegr] Fix fit along rod by using intersect point s as abscissa instead of axis ([eb04e01](https://github.com/tifuchs/orGUI/commit/eb04e0104f1a24933c1397d814bf6976bc1ff1cd))
- [CTRuc] Fix loading of xpr files, fix layered_O water model ([e7d1d00](https://github.com/tifuchs/orGUI/commit/e7d1d005f10dd46d01eab0f0f23de3b8889c68e8))
- [CTRplot] fix typo ([17543ab](https://github.com/tifuchs/orGUI/commit/17543ab8b3b6ddb6ace46b394e9b61fe752d9d32))
- OrGUI.py - bugfix in sum image creation ([6b82ccb](https://github.com/tifuchs/orGUI/commit/6b82ccbd02de704c002982c2e42ef56db39e8e1c))
- [interlacedScan] fix crash if data is missing or corrupted ([ab6abcf](https://github.com/tifuchs/orGUI/commit/ab6abcfd18e825647db742ff452763315f4d5abe))
- OrGUI.py - fix uncaught exception in integrdata Plot function ([e0ca4fe](https://github.com/tifuchs/orGUI/commit/e0ca4fe320cc833032520ea1cb79498fb49f0eaf))
- [CTRuc] fix crash in calculation of cartesian position of atom in UnitCell ([774dfe3](https://github.com/tifuchs/orGUI/commit/774dfe34d7672e93830ebd810624bc876181f046))
- Fix loading of Bragg reflection rocking scans in roIntegr window ([0469f61](https://github.com/tifuchs/orGUI/commit/0469f61eb26c5503491791771e52a69282307a43))
- [CTRuc] fix loading of unit cell from file with single atom ([baf1d12](https://github.com/tifuchs/orGUI/commit/baf1d121d1c997ab9a9951f6c44acb36c6474aa8))
- [RoIntegr] fix saving of x y coordinates ([26221e1](https://github.com/tifuchs/orGUI/commit/26221e19313a727c7e1db39fb1c59b27d2f91660))
- [Ro1DIntegr] fix / remove integration range normalization for F2 calculation ([88403f3](https://github.com/tifuchs/orGUI/commit/88403f33641be594f46c10789705105901da2faf))
- Fix commit links in clffi.toml template ([eb2d82f](https://github.com/tifuchs/orGUI/commit/eb2d82f796a5f34798d7f78f7794ef73b9231332))

### Removed

- InterlacedScanLoader.py - delete function that was defined twice ([2b77efc](https://github.com/tifuchs/orGUI/commit/2b77efc13d33a788ae2846de29b459f10a8a0e63))
- [ROIoptions] remove size adjustment of static ROI, remove unused scale factor in ROIoptions dialog. ([4ad37ba](https://github.com/tifuchs/orGUI/commit/4ad37bae01d9d69e5b64025f5851fac5b43e4392))

## [1.3.0] (2025-07-22)

[dd31b00](https://github.com/tifuchs/orGUI/commit/dd31b000c631d1df3752d39ad2f71414322a49c0)...[ef10ee8](https://github.com/tifuchs/orGUI/commit/ef10ee8e805c13b60bb51361c38868da928d7116)

This is a feature release with major improvements and bugfixes (\> 40
commits), while still preserving mostly backward compatibility. One
potential incompatibility is the file format of saved rocking scans,
which had to be changed for more efficient saving of the data (see the
Changed section).

- Simplisitic rocking scan integration feature is now available.
  Conventional rocking scans (\$phi\$- or \$omega\$-scans) and
  reflectivity rocking scans are supported.

  - New tab in main GUI called \`Rocking scan integrate\`:
    - Select rocking scan in database, which was previously ROI
      integrated, right click and select show as rocking
      scan to display the data in the new tab.
    - 1D ROIs can be added in the Modify ROIs area. These
      are set relative to the calculated position of the reflection.
      They are shown in the graph as vertical lines.
    - ROI positons can be modified by drag+drop. ROIs which are selected
      as anchor are fixed when using the Fit between
      anchors feature.
    - Fit between anchors linearly interpolates between
      ROI anchor positions
    - Lorentz and footprint corections can be applied.
    - Saving/Loading of ROI locations

  This process is very manual at the moment, but will be improved in the
  future.

- Image integration is now thread-parallel and jit compiled while
  releasing the gil in numba nopython nogil mode, leading to a speedup
  of up to 10x (depending on available thread count).

- Refactored CTR calculation code, which is now split internally into
  the following modules:

  - CTRcalc: Main entry point for the CTR calculation, the end user
    should only use this top level API. API should be completely
    backward compatible.
    - CTRutil: reading of constants (form factors etc.), Fit
      functionality such as FitMixins, Parameter class, \...
    - CTRuc: fundamental structure factor calculation of simple unit
      cells and water models
    - CTRfilm: Code to construct coherent thin films on a substrate.
      Includes interfacial models such as Skellam interfacial roughness

Thanks to Finn for the rocking extraction script, changing the default
scan name, fixing the reflections view bug and the maintenance of the
ID31 backend.

### Added

- Add layer idx to UnitCell, split_to_layers function, EpitaxyInterface now uses splitted UnitCells, add EpitaxyInteface.toStr and fromStr ([dff4a41](https://github.com/tifuchs/orGUI/commit/dff4a411ae81b8033adc02214a671fade2552978))
- Add fit code to EpitaxyInterface using common LinearFitFunctions mixin class ([08a3637](https://github.com/tifuchs/orGUI/commit/08a3637f19020f9c0ceeff22d25f8ed571731ac6))
- Add Film class, stacking of layers in SXRDcrystal, F and eDensity of test examples correct ([50dc46c](https://github.com/tifuchs/orGUI/commit/50dc46c6a736502051a1c230d6956ab1b9814446))
- Add set_arci_result to numpy CTRopt, fit bugfixes ([905ab66](https://github.com/tifuchs/orGUI/commit/905ab66bcabea4f82200a0500ac649403360e2a3))
- [Qutils] add DataRangeSlider ([87f887a](https://github.com/tifuchs/orGUI/commit/87f887af725c47d90e7d297e715506313c8a4bc8))
- Add rocking scan tab, scolling through ro scans possible, CHANGE RO SCAN DATABASE STRUCTURE ([ca08c5e](https://github.com/tifuchs/orGUI/commit/ca08c5e21be4947f2eb6a1746244d4e29a5ab7b6))
- Add ROI modification layout, adding, deleting, modify, area correnctions dialog ([32da858](https://github.com/tifuchs/orGUI/commit/32da8586fa731f482704d319a649e7832e374908))
- Add Ro scan integration, fit anchor along rod ([a472e85](https://github.com/tifuchs/orGUI/commit/a472e858fecbbd4e00b6fde0ce94ef10bf24934e))
- Add button to create new empty database ([13000fd](https://github.com/tifuchs/orGUI/commit/13000fd5c06fc5ada9cb8157ca18c0ae44ed2eff))
- Add saving/loading of roi locations, many bugfixes ([475506d](https://github.com/tifuchs/orGUI/commit/475506d2bf9ed86ac1a9615993ab570dadbcbb43))
- Backends.py - added recent ESRF beamtime CH7149 ([599fdbe](https://github.com/tifuchs/orGUI/commit/599fdbe311de02cf8fb765ac377e1f2207889f07))
- Id31_tools.py - added fast potential counter 'scaled_potv2f' as auxilliary counter ([341fed2](https://github.com/tifuchs/orGUI/commit/341fed2cf6b799f86df03be5647bc72a7aea6f16))
- Add script to perform rocking scan extractions ([cfc307d](https://github.com/tifuchs/orGUI/commit/cfc307d719de4eabced3d3a0f54003b1aa3b5505))
- Add QM2 backend for loading files in tiff folder, change phi name ([47a862f](https://github.com/tifuchs/orGUI/commit/47a862fefa2948381680b5b50444e76d7d0b9ae4))
- Add rocking scan CTR integration ([3033893](https://github.com/tifuchs/orGUI/commit/3033893a61aa0244742a6a20cd7143208445a0f7))

### Changed

- Merge branch 'master' of https://cau-git.rz.uni-kiel.de/ieap/solid/ec/members/t_fuchs/orgui into thinfilm ([2d9ec33](https://github.com/tifuchs/orGUI/commit/2d9ec33bcd25ae830f39e22e82a77024d7b1f859))
- Id31_tools.py - include new fast potential data in aux counters ([e7203b8](https://github.com/tifuchs/orGUI/commit/e7203b87ff877031b852370eeb9e9749832cf792))
- Merge branch 'master' of https://cau-git.rz.uni-kiel.de/ieap/solid/ec/members/t_fuchs/orgui ([e41f843](https://github.com/tifuchs/orGUI/commit/e41f843d54824bc35fea4b0e99747f2f98d4659b))
- Merge branch 'master' of https://cau-git.rz.uni-kiel.de/ieap/solid/ec/members/t_fuchs/orgui into thinfilm ([0969ee9](https://github.com/tifuchs/orGUI/commit/0969ee9bec419ba74d41fd99a82a250d6836e418))
- [CTRuc] pos_cart, plot3d, pos_cart_all now are calculated takng into account the domain transformations ([7758dc8](https://github.com/tifuchs/orGUI/commit/7758dc8757bc2cda5040bec03befa8319c8924f2))
- Merge branch 'master' of https://cau-git.rz.uni-kiel.de/ieap/solid/ec/members/t_fuchs/orgui into thinfilm ([9a0c604](https://github.com/tifuchs/orGUI/commit/9a0c6048f2eecdd8a04505dd8c92d29bab3f7ed2))
- [rocking_int] save each rocking scan in its own hdf5 path in database ([224398a](https://github.com/tifuchs/orGUI/commit/224398a5b94451b58d5b883368433fc6de4407ea))
- Save rocking curves and integration ranges in 2d arrays for speedup, add auto zoom ([5403779](https://github.com/tifuchs/orGUI/commit/540377951d4980c0fb18b776039cb9246c72702c))
- Run roi rocking integration thread parallel using nogil and nopython mode of numba jit: speedup of factor 10 with many rois ([dbdd016](https://github.com/tifuchs/orGUI/commit/dbdd016606f167f15d8f2907dd8e2ddbe56350af))
- Ro integr switching anchors update cureve slider value ([8fba6f1](https://github.com/tifuchs/orGUI/commit/8fba6f11559842576e4b33074efb712d94c85bb2))
- Merge branch 'ro-peak-integr' of https://github.com/tifuchs/orGUI into ro-peak-integr ([b92c801](https://github.com/tifuchs/orGUI/commit/b92c801ce5690676976712875ca61411478874c9))
- Sort images according to suffix number ([4a2785a](https://github.com/tifuchs/orGUI/commit/4a2785a4fe9135ec808bd7b2f3a742557df7f21b))
- QScanSelector.py - more information in ddict in _onLoadScan ([309f567](https://github.com/tifuchs/orGUI/commit/309f5672b553f8c4088b24f41afde66c3f4a8faf))
- OrGUI.py - further reduce number of plots created by repeated rocking integration ([872cbb0](https://github.com/tifuchs/orGUI/commit/872cbb0f7d45bbcc204d84315e6f1174951fcfba))
- Merge branch 'master' of https://github.com/tifuchs/orGUI into ro-peak-integr ([88dfdcf](https://github.com/tifuchs/orGUI/commit/88dfdcfaaaf4b64dc41ca7dd637412cc5bf816e6))
- [QUBcalculator] calcRefection adjusts angle range to data angle range in fscan, addesses #6 ([6771ba4](https://github.com/tifuchs/orGUI/commit/6771ba4802495e344010d725f1f25c1916048b1f))
- Update CHANGELOG.rst for release 1.3.0 ([ecdac8a](https://github.com/tifuchs/orGUI/commit/ecdac8a4f0188f26fb33e09b16279d88d550ee23))
- Bump version to 1.3.0, update file headers, implement license formatting according to PEP 639 ([ef10ee8](https://github.com/tifuchs/orGUI/commit/ef10ee8e805c13b60bb51361c38868da928d7116))

### Fixed

- [DetCal] Bugfix of detector binning if number of pixels is divisible ([c2737f8](https://github.com/tifuchs/orGUI/commit/c2737f827d79e463cb94a851582c5c6e1199c9ba))
- [CTRuc] fix loading of xpr file with errors, save layerpos and layer_behaviour in xtal, xpr file ([cc49330](https://github.com/tifuchs/orGUI/commit/cc49330c151bb10dd2b0d0c0fb3ec45cab10352c))
- [CTRuc] Bugfix: layer_behaviour can now be read with '_', add better error message, fix // comment in layer_behaviour line ([109eae5](https://github.com/tifuchs/orGUI/commit/109eae513783a14981eae188e720b8ebd2eb7a44))
- QReflectionSelector.py - fix bug that deletes list of set reflections when toggling 'view - reference reflections' option ([9260ed5](https://github.com/tifuchs/orGUI/commit/9260ed549c1d45dc65b25c61ed8a1031285017e7))
- [DetCal] Bugfix: calculation of detector Q range fixed ([702bb31](https://github.com/tifuchs/orGUI/commit/702bb3191ba0c1047f26461be5b8344c3c3dc93f))
- Rocking integration: populate C_arr ([0e0959c](https://github.com/tifuchs/orGUI/commit/0e0959c4d47c21949efb64c84d63ec49dad7f1f5))
- Bugfix database.py - disable renaming of 'rois' group ([bd677c9](https://github.com/tifuchs/orGUI/commit/bd677c99b73583e3836b8efa6df5d721260a2ac0))

## [1.2.0] (2024-12-03)

[524579a](https://github.com/tifuchs/orGUI/commit/524579a1718dd07f6129b7ea1d301731d09fb768)...[dd31b00](https://github.com/tifuchs/orGUI/commit/dd31b000c631d1df3752d39ad2f71414322a49c0)


Release that adds 3 major improvements:

1.  Rocking scan integration is now properly supported with fast
    calculation speed and visulalization of the ROIs
2.  Backends can now be loaded as standalone python file. No
    reinstalling of orGUI is required to add new backends.
3.  hdf5 file handling has been improved to enable reloading of changed
    hdf5 files

In addition, there are many more smaller improvements and changes. See
the detailed changelog.

### Added

- Add QM2 / CHESS standalone backend ([1a21fbb](https://github.com/tifuchs/orGUI/commit/1a21fbb19128a1924d8337b3d2a20ea262a56b29))
- Add manual Euler rotation adjustment ([570a83a](https://github.com/tifuchs/orGUI/commit/570a83ad34215d9a4e265388251a1810622890fd))
- Add user provided fscan.name used as database key. Add batch processing example ([0013132](https://github.com/tifuchs/orGUI/commit/001313244543b8988b9180813089dacf67ee506b))
- Added rocking scan integration tab into ROI integration area ([a0452ce](https://github.com/tifuchs/orGUI/commit/a0452ceabf162ddb4776281a2aa2b1614759061d))
- Add ROI class RectangleBgROI, that handles center and background, enable drag+drop editing of static ROI ([5a5efeb](https://github.com/tifuchs/orGUI/commit/5a5efeb3d7d53ba7849fbe6d945e8efc33fb7b2c))
- Add angles, desired hkl and more descriptive name to saved rocking scan data ([5879ac7](https://github.com/tifuchs/orGUI/commit/5879ac72ce47f28e83f29a62475325e953140fd5))
- Add CTRfilm.InterfaceEpitaxy with Skellam distr, Refactor CTRcalc ([e2be0c4](https://github.com/tifuchs/orGUI/commit/e2be0c43cc7ee613a516cf09e7fedd50ce6853f4))
- Added notebook to test hdf5 file locking behaviour of orGUI ([4b63d68](https://github.com/tifuchs/orGUI/commit/4b63d6882d3f381dd02791de44571ff01d28ab5d))
- Add HDF5_USE_FILE_LOCKING explicitly in argparser. Display setting of hdf5 locking upon startup. ([a5f8360](https://github.com/tifuchs/orGUI/commit/a5f836050dbb31c1e1cb023a5ddc1530d5dc8d2f))
- Add PyOpenGL to optional dependencies ([d3eeb18](https://github.com/tifuchs/orGUI/commit/d3eeb1885f052ff94bcffe1915d4a8659ff99b31))

### Changed

- Merge branch 'master' into 'backend-rework' ([41cb06c](https://github.com/tifuchs/orGUI/commit/41cb06cd55fd77e38036cccd23de1417091fcaee))
- Merge branch 'backend-rework' into 'master' ([9f1bfc8](https://github.com/tifuchs/orGUI/commit/9f1bfc83c14ffdbff9f51b5cd529059fddbfbb7e))
- UniversalScanLoader.py - adapt class to reworked 'Scan' backend class ([3c36f67](https://github.com/tifuchs/orGUI/commit/3c36f677ee08eb490112301f52480d715b9a7495))
- Merge branch 'master' into optimize_rocking_scan_integration ([f5137fd](https://github.com/tifuchs/orGUI/commit/f5137fd45dca75e17ac63577f39ed677899ed59d))
- Enable loading of backend from config file, add example config file, addresses #1 ([5c9f9c8](https://github.com/tifuchs/orGUI/commit/5c9f9c80ba0da4204c099aad8373d6450c8f95ef))
- Merge branch 'optimize_rocking_scan_integration' into 'master' ([7760056](https://github.com/tifuchs/orGUI/commit/77600563a309618fd57985c34765958e4d66b6ef))
- OrGUI.py - reduce number of plots created by rocking scan integration to max. 30 ([e920d19](https://github.com/tifuchs/orGUI/commit/e920d1923db1078136938ffc2d94a40533ccb401))
- QScanSelector - change text in ROI selection tab ([a629c91](https://github.com/tifuchs/orGUI/commit/a629c91463b70ae0be7714039330105fd30a3d76))
- QUbcalculator.calcReflection now accepts hkl ndarray ([3cc8053](https://github.com/tifuchs/orGUI/commit/3cc8053f84a33153c7da2b5cc2833aaf9c5c0342))
- Make anglesToHKL fully numpy parallel ([0977667](https://github.com/tifuchs/orGUI/commit/09776674ea491e49db76c5ce5c825528d3907971))
- Enable showing of ro scan ROIs, update ro scan options to general H_1*s + H_0 scans, add fast parallel rocking roi, angles and hkl calculation ([829e328](https://github.com/tifuchs/orGUI/commit/829e328edc195ec9d93fc9e10ab21c58a25ea4c5))
- Cosmetic changes to rocking scan integration: ([a72a312](https://github.com/tifuchs/orGUI/commit/a72a312bdafa1bef02ca9b3cb987781b0e1d3ea0))
- Rocking scan: Set auto h and v roi size to median of differences ([704fc27](https://github.com/tifuchs/orGUI/commit/704fc2741143bd459332d10fa30f01d4ac3b2adb))
- QScanSelector - change hdf5 tree refresh (adapted from silx view) ([61e2209](https://github.com/tifuchs/orGUI/commit/61e2209e6be3d683e75edb0a92428f0aa467f42b))
- Main - disable hdf5 file locking when starting orGUI ([c64489c](https://github.com/tifuchs/orGUI/commit/c64489c4eb29319dcaff98aa05b2eb2df0650375))
- Pyproject.toml - change directory name of version path to fix a bug blocking installation on case sensitive UNIX systems ([9172eed](https://github.com/tifuchs/orGUI/commit/9172eedaf7b4698026375d50a6b37ab8d2915b38))
- Updated tests for file locking/synchronization of hdf5 ([bb359b4](https://github.com/tifuchs/orGUI/commit/bb359b499befe129c1c60423cbed078ab11ca5d0))
- QScanSelector.py - rework of hdf5 refresh by creating a new HDF5TreeView object ([0451171](https://github.com/tifuchs/orGUI/commit/0451171a9dd2cdb9713e8a46fe4bc42494f320c5))
- Merge branch '2-make-rocking-scan-integration-more-user-friendly' into 'master' ([bbd640f](https://github.com/tifuchs/orGUI/commit/bbd640f321f871cfc05dec64b5054493369948e5))
- Merge branch 'master' of https://cau-git.rz.uni-kiel.de/ieap/solid/ec/members/t_fuchs/orgui into hdf5_handling/locking ([85eae51](https://github.com/tifuchs/orGUI/commit/85eae515e9470418c691c3813844d023183ae2a0))
- Merge branch 'hdf5_handling/locking' into 'master' ([b147a88](https://github.com/tifuchs/orGUI/commit/b147a883225488a9a3bdc7ee1cf48aa25df13720))
- Update CHANGELOG.rst for version 1.2.0 ([c5647e3](https://github.com/tifuchs/orGUI/commit/c5647e350721160854a8a64b24a9bd7925c02a20))
- Bump version to 1.2.0 ([dd31b00](https://github.com/tifuchs/orGUI/commit/dd31b000c631d1df3752d39ad2f71414322a49c0))

### Fixed

- Fix typo ([be2bbb7](https://github.com/tifuchs/orGUI/commit/be2bbb76d3be6c131593a30868b83ed80090589e))
- Fix legacy auxillary_counter in ro scan integration ([c415ddc](https://github.com/tifuchs/orGUI/commit/c415ddc31655d2d327b194775980d4e29bdcac81))
- QScanSelector - fixed a bug that would cause a crash when searching for the Ewald intersect position in rocking scan integration ([e4a0299](https://github.com/tifuchs/orGUI/commit/e4a02999b8beee9f8a1022e7853e6b58bde3dbec))
- Fix crash when closing spec or fio files ([cf60616](https://github.com/tifuchs/orGUI/commit/cf60616b5b6fd749c42c341bae4ce15d642fa7e9))

### Removed

- OrGUI.py - delete old rocking extraction functionality from 'data processing' menu ([f99ed7c](https://github.com/tifuchs/orGUI/commit/f99ed7c42b57086c6afa471318feef209bee80d5))
- Remove confusing fallback lattice vectors message ([94228b4](https://github.com/tifuchs/orGUI/commit/94228b4ee20965c649c349205feeee0053d01eb5))

## [1.1.2] (2024-11-04)

[4d2621c](https://github.com/tifuchs/orGUI/commit/4d2621c78a9cce3f98a9c42ae1d61b4de71ea155)...[524579a](https://github.com/tifuchs/orGUI/commit/524579a1718dd07f6129b7ea1d301731d09fb768)

Bugfix version that fixes a bug that prevents installing orGUI on
certain systems. Full install target advertised on pypi is now
available. More minor bug fixes, see Fixed list.

### Added

- Legacy id31 backend: Add 'potv' counter for fast potential measurement to backend ([ead0c80](https://github.com/tifuchs/orGUI/commit/ead0c8061f029aec9d8565bdb3099dd59ccfc49e))
- Add experimental rocking extaction function - avoids opening images multiple times but currently still worse runtime ([dc1ba12](https://github.com/tifuchs/orGUI/commit/dc1ba120cce1a9c1363eb32488fe13d880efca7a))
- [HKL] add universal coordinate transform function ([c7ba52c](https://github.com/tifuchs/orGUI/commit/c7ba52c50e0e34443c264f6fa0aa194f0191a367))
- Add full install target ([37df17d](https://github.com/tifuchs/orGUI/commit/37df17dc815700f0c4893d7df5f5921f5c9bb90f))

### Changed

- Changes to ensure compatibility with the new Kiel diffraction setup: ([d532920](https://github.com/tifuchs/orGUI/commit/d532920b94aad0b00706fe20a319079a5381d51e))
- Improved error handling of 'Generate scan from images' function ([13a7615](https://github.com/tifuchs/orGUI/commit/13a7615ecb9f80421a7ef34d934a9e437e01f05e))
- Improved error handling of 'Generate scan from images' function (continuation) ([c8e530c](https://github.com/tifuchs/orGUI/commit/c8e530c5eca27d6a193ee472c45d67a2068ee828))
- Moved all ROI operations from integrate_beta to rocking_extract_beta -> massive runtime improvement ([b54424b](https://github.com/tifuchs/orGUI/commit/b54424bcc08fc5d512989f87dfa3ec1ee48365f5))
- Apply new backend API to old backends ([5f13a77](https://github.com/tifuchs/orGUI/commit/5f13a77aeb090486b2c7208f1678f0b7f1e403e2))
- Merge branch 'master' of cau-git.rz.uni-kiel.de:ieap/solid/ec/members/t_fuchs/orgui into backend-rework ([2502039](https://github.com/tifuchs/orGUI/commit/25020397d207352f8e47f9320258eb8464cf4271))
- Bump version to 1.2.0a ([4c31a41](https://github.com/tifuchs/orGUI/commit/4c31a4182d2f412798c5b26efb9eaf98adc28ce5))
- Enable loading of backend file from GUI, add standalone P21.2 backend ([080642c](https://github.com/tifuchs/orGUI/commit/080642ca0d81e362dbff0fd1ff029df872cac6df))
- Qt - replace deprecated .desktop() API for screen size determination ([8ae7c18](https://github.com/tifuchs/orGUI/commit/8ae7c187de44b0f3704a06a57968bb1213776348))
- Pyproject.toml - change directory name of version path to fix a bug blocking installation on case sensitive UNIX systems ([f06fe9c](https://github.com/tifuchs/orGUI/commit/f06fe9ce36d25f51c1b837ec5db3ff17614df45e))
- Update CHANGELOG.rst for version 1.1.2 ([3fa618c](https://github.com/tifuchs/orGUI/commit/3fa618c2d8d0d178a629aa99f78d97e3287ccbb3))
- Bump version to 1.1.2 ([524579a](https://github.com/tifuchs/orGUI/commit/524579a1718dd07f6129b7ea1d301731d09fb768))

### Fixed

- Bugfix in database creation and removal of dataset2 ([b8f52ca](https://github.com/tifuchs/orGUI/commit/b8f52ca608fbdd5557eea2c8b51e952820276884))
- OrGUI.py - bugfix in rocking inegtation dataset creation and code cleanup ([22df1eb](https://github.com/tifuchs/orGUI/commit/22df1eb3ec7a86a3c282793ffdbad74da6951f67))
- [CTRcalc] Bugfix: 3dplot correct lookup of atom radius ([88ddb0e](https://github.com/tifuchs/orGUI/commit/88ddb0e40449ebe6f1127091eb419bbac1dfd73f))
- [CTRcalc] Bugfix: plot3d, pos_cart_all: translate arg replace np.matrix.A1 by np.ndarray.flatten since translate is ndarray ([888cdd9](https://github.com/tifuchs/orGUI/commit/888cdd92e51ff9c69c995dc10e72f1131cfe527b))

### Removed

- OrGUI.py - remove old rocking scan function and tidy up code ([d4e2015](https://github.com/tifuchs/orGUI/commit/d4e2015474fdd64a37272098cd6646b86f2c8923))

## [1.1.1] (2024-08-07)

[ef0ac24](https://github.com/tifuchs/orGUI/commit/ef0ac24af01de0a14ac6ee79d74c85a2a906afc5)...[4d2621c](https://github.com/tifuchs/orGUI/commit/4d2621c78a9cce3f98a9c42ae1d61b4de71ea155)

Version that fixes a critical bug in the config file reading when a poni
file is given.

### Changed

- Bump version to 1.1.1 ([d6c84a3](https://github.com/tifuchs/orGUI/commit/d6c84a3c3feb7fc4c6c09e47aa543477c436df42))
- Update CHANGELOG.rst for 1.1.1 ([4d2621c](https://github.com/tifuchs/orGUI/commit/4d2621c78a9cce3f98a9c42ae1d61b4de71ea155))

### Fixed

- Fix setting of energy when poni file was given in config file ([434fae4](https://github.com/tifuchs/orGUI/commit/434fae447351f626c280ab3f5c4b94dd4124b813))

## [1.1.0] (2024-08-05)

[3e19f24](https://github.com/tifuchs/orGUI/commit/3e19f2416c4e5f501db57685028d45016cccc8ad)...[ef0ac24](https://github.com/tifuchs/orGUI/commit/ef0ac24af01de0a14ac6ee79d74c85a2a906afc5)

This is a release, that reworks the configuration widgets. It is aimed
to correctly show all configuration options in the GUI, which were
previously only available through the config file.

orGUI now also has a proper logo.

- Enable optional loading of atomic coordinates and lattice from
  [ASE](https://wiki.fysik.dtu.dk/ase/) supported files. These include:
  - Cif files
  - VASP / CONTCAR files
  - many more \... see [files supported by
    ASE](https://wiki.fysik.dtu.dk/ase/ase/io/io.html)

### Added

- Crystal config widget: add lattice parameter scaling options ([51f21be](https://github.com/tifuchs/orGUI/commit/51f21be749ab7d16d7ae2ae883b5edd40489ecda))
- Add CHANGELOG ([461c111](https://github.com/tifuchs/orGUI/commit/461c111de426e38c183b83029772dc13eb7cc257))
- Add new logo and application icon, bump version for release 1.1.0 ([5b6a6d5](https://github.com/tifuchs/orGUI/commit/5b6a6d5c79fc42a4dff2aa35f7e4354b95ea1b96))

### Changed

- Bump version to 1.1.0a ([401368c](https://github.com/tifuchs/orGUI/commit/401368c496da5b0da87b1019ca293c139310208c))
- Merge branch 'master' into origin/config-rework ([2489f51](https://github.com/tifuchs/orGUI/commit/2489f5107ddbb75809eae6ab1d436be99b079e99))
- Reorder machine parameter widget, add load poni file button, rework machine parameter config API ([4bc8379](https://github.com/tifuchs/orGUI/commit/4bc83799e082c7ef8178e017b24c373dc0bec97c))
- Universal scan loader: close file handles after data was read ([0a9f5d8](https://github.com/tifuchs/orGUI/commit/0a9f5d8e8828bdc0523a2cd9673d04b45c634bd7))
- Suppress runtime warning in Snell law when angle is smaller than critical angle ([346547f](https://github.com/tifuchs/orGUI/commit/346547f848acafb1f3d8161019a3a5c9f2cc4a1b))
- Merge branch 'config-rework' into 'master' ([ce7ac6f](https://github.com/tifuchs/orGUI/commit/ce7ac6f29cc0d2d33266c9684e1de1dc635f194f))
- Machine parameter widget: make detector select button smaller, add border and title to detector geometry ([b0f7b19](https://github.com/tifuchs/orGUI/commit/b0f7b19f02b7f329b33d59c9562dabf639f2dffd))
- Enable loading of ASEsupported file types, Fix loading minimal config file, add button to show atoms in unit cell ([51d857c](https://github.com/tifuchs/orGUI/commit/51d857c5ef12c3381d136513b8c0b719781681d3))
- Rework example config files, now showing multiple options of config files ([210604f](https://github.com/tifuchs/orGUI/commit/210604f63b32fe2cdc367dbd96fd24df45a05a7e))
- Delete deprecated config in root directory, now config only in examples folder ([3ff9b9d](https://github.com/tifuchs/orGUI/commit/3ff9b9d487faa867cbeb9b5c5bcd2b7553a5aaa5))
- Update CHANGELOG.rst for 1.1.0 ([ef0ac24](https://github.com/tifuchs/orGUI/commit/ef0ac24af01de0a14ac6ee79d74c85a2a906afc5))

### Fixed

- Fix detector loading order, now starts gui ([956d652](https://github.com/tifuchs/orGUI/commit/956d6527bb5942f386671a1a206330f50b1bf677))
- Fix QLayout double assignment warning ([8950c9e](https://github.com/tifuchs/orGUI/commit/8950c9edd8841891f0f9ba15999345865d3419f3))
- Fix CHANGELOG syntax errors ([873501d](https://github.com/tifuchs/orGUI/commit/873501d561f77c68404b52dd08cc43f44d20192a))

### Removed

- Remove detector size from scan creator widgets, should now only be edited in machine config ([24bdffa](https://github.com/tifuchs/orGUI/commit/24bdffa41e2c61f3f57dc61cb2ccd11298daa4f7))
- Remove config warning on startup, add version number to splashscreen ([c36c05e](https://github.com/tifuchs/orGUI/commit/c36c05ea421239da28bf49d4adff7f0654f40f90))

## [1.0.1] (2024-07-31)

[4f09f6a](https://github.com/tifuchs/orGUI/commit/4f09f6aea2abc092e5b370ad444e0d7e5441f64a)...[3e19f24](https://github.com/tifuchs/orGUI/commit/3e19f2416c4e5f501db57685028d45016cccc8ad)

First release version on PyPi, project availabe under
[orGUI](https://pypi.org/project/orGUI/). This version aimes to fix some
minor issues from the first release and provides a minimal documentation
in form of a README and a diffractometer image showing the geometry.

### Added

- Add README and pyproject.toml ([3289878](https://github.com/tifuchs/orGUI/commit/3289878b71f0ea9e79fe2e4dfa9b154afb29f7dc))
- Add diffractometer image to README ([42f0081](https://github.com/tifuchs/orGUI/commit/42f00813635876263b966ae0ea83fec17f3ffe34))
- Add link to Busing Levy paper ([1dd4057](https://github.com/tifuchs/orGUI/commit/1dd4057b553e5172d822a64d9749fadcc34ad8be))
- Add DetectorDialog and pyFAI config widget ([08e20d8](https://github.com/tifuchs/orGUI/commit/08e20d85860d46aa09e7e8ab68bd9d2ebd4f7970))
- Add getting started section to README ([bb6fb2c](https://github.com/tifuchs/orGUI/commit/bb6fb2c861549f44f86e9185deaca78ad4c4ac35))

### Changed

- Update About statement, dependency fixes and include diffractometer image ([bb4fd67](https://github.com/tifuchs/orGUI/commit/bb4fd6724f7ec040cea1a764afa79cce5afb32cc))
- Adjust diffractometer image size ([d231004](https://github.com/tifuchs/orGUI/commit/d231004aa524e9d00f7cd4295213c79eef2f33c8))
- Correct phi-circle rotation axis ([5ab7611](https://github.com/tifuchs/orGUI/commit/5ab76111bce35f8cc6d94c2788ca0b26cf77df92))
- Correct Latex code ([6d31682](https://github.com/tifuchs/orGUI/commit/6d31682f9293b41b600a3574ba577ce42e6a71f5))
- HKLVlieg.py - np.product -> np.prod ([38348f1](https://github.com/tifuchs/orGUI/commit/38348f11dc0787413b5b1513b7bc9bcf93fda22e))

### Fixed

- Fix crash if hkl reflection is seached for static roi and no scan is selected ([6f6546d](https://github.com/tifuchs/orGUI/commit/6f6546ddeb9dd2a28ab11963f9d6d7bd694a78c8))
- Fix README typo and add clarification about poni files ([3e19f24](https://github.com/tifuchs/orGUI/commit/3e19f2416c4e5f501db57685028d45016cccc8ad))

### Removed

- Remove deprecated setup.py, Bugfix: enable loading of poni file relative to config file location, enable start of orGUI without config ([1cdae82](https://github.com/tifuchs/orGUI/commit/1cdae8219ab3124d28231bb2282e2475729ffec8))

## [1.0.0] (2024-06-29)

[fd93969](https://github.com/tifuchs/orGUI/commit/fd939694709cba6371affe51e047dc50f61ab748)...[4f09f6a](https://github.com/tifuchs/orGUI/commit/4f09f6aea2abc092e5b370ad444e0d7e5441f64a)

- First public release on Zenodo with the DOI
  <https://doi.org/10.5281/zenodo.12592486>.
- Added MIT License
- Merged with *datautils*
  - Backends
    - datautils.xrayutils.id31_tools -\>
      orgui.backend.beamline.id31_tools
    - datautils.xrayutils.P212_tools -\>
      orgui.backend.beamline.P212_tools
    - datautils.xrayutils.ID31DiffractLinTilt -\>
      orgui.backend.beamline.ID31DiffractLinTilt
    - datautils.xrayutils.fio_reader -\>
      orgui.backend.beamline.fio_reader
  - Physics / Diffraction caculations
    - datautils.util -\> orgui.datautils.util
    - datautils.xrayutils.unitcells -\>
      orgui.datautils.xrayutils.unitcells (and .bul files therein)
    - datautils.xrayutils.test -\> orgui.datautils.xrayutils.test (and
      datautils test code therein)
    - datautils.xrayutils.CTRcalc -\> orgui.datautils.xrayutils.CTRcalc
    - datautils.xrayutils.\_CTRcalc_accel -\>
      orgui.datautils.xrayutils.\_CTRcalc_accel
    - datautils.xrayutils.CTRopt -\> orgui.datautils.xrayutils.CTRopt
    - datautils.xrayutils.CTRplotutil -\>
      orgui.datautils.xrayutils.CTRplotutil
    - datautils.xrayutils.DetectorCalibration -\>
      orgui.datautils.xrayutils.DetectorCalibration
    - datautils.xrayutils.element_data -\>
      orgui.datautils.xrayutils.element_data
    - datautils.xrayutils.HKLVlieg -\>
      orgui.datautils.xrayutils.HKLVlieg
    - datautils.xrayutils.ReciprocalNavigation -\>
      orgui.datautils.xrayutils.ReciprocalNavigation
- *orGUI* is now a standalone package, that has only publicly available
  dependencies.

### Added

- Added a universal backend to load raw images as a scan into orGUI ([01e49bd](https://github.com/tifuchs/orGUI/commit/01e49bdb4734d9bb021154397c0896fd05a9d1a3))
- [scan loader backend] Add license ([4f09f6a](https://github.com/tifuchs/orGUI/commit/4f09f6aea2abc092e5b370ad444e0d7e5441f64a))

### Changed

- MERGE WITH DATAUTILS ([23253ce](https://github.com/tifuchs/orGUI/commit/23253ce989de52d245515795747e49c2988dffe0))
- Deleted old code - universalScanLoader.py ([6d97730](https://github.com/tifuchs/orGUI/commit/6d977301561ad09a351d5b5b7036360d76055d51))
- Include universal scan creation functionality into orGUI.py ([382d918](https://github.com/tifuchs/orGUI/commit/382d918f352d926c6bdb1a72bb8d186ddea3f1e6))
- Merge branch 'master' of cau-git.rz.uni-kiel.de:ieap/solid/ec/members/t_fuchs/orgui ([59b93df](https://github.com/tifuchs/orGUI/commit/59b93df5bf4d62cf26fce766c0a9ce651c36e141))

## [0.9-alpha] (2024-06-29)

- Last inoffical version before merge with the internal dependency
  *datautils*.
- Last version under *All rights reserved*.

### Added

- Add gitignore ([5a0365e](https://github.com/tifuchs/orGUI/commit/5a0365e5fa93de9a5d9a6dcc779778aa1e83366a))
- Add gitignore ([aeb956c](https://github.com/tifuchs/orGUI/commit/aeb956c9ede7444c95084f3010611c333bb4eb79))
- [packaging] added setup.py, orGUI can now be started as shell script ([7838377](https://github.com/tifuchs/orGUI/commit/7838377fc5280ae52d8306e367a4194d94d70c73))
- Add simulation mode: dummy scan, add licence statements ([bfec4d9](https://github.com/tifuchs/orGUI/commit/bfec4d9064085678b3197eb8e1263cda62983823))
- Add ROI integration along trajectory in reciprocal space ([86c3971](https://github.com/tifuchs/orGUI/commit/86c3971304f0db4684df0227265e335ca3e26065))
- Add crystal name in config file ([6f41c09](https://github.com/tifuchs/orGUI/commit/6f41c0960092727f8ba14eee0f94cbe0a558b6b0))
- Add basic angle-of-incidence scan capability: mu-scan ([b53e539](https://github.com/tifuchs/orGUI/commit/b53e539ce2623f840fbf36c0f00bc2ff2cc907a5))
- Add integration database ([4d9b5fd](https://github.com/tifuchs/orGUI/commit/4d9b5fd9b31867184ce35929d4a96aa1d46e5d7c))
- Add static ROI timescan integration ([843a0c6](https://github.com/tifuchs/orGUI/commit/843a0c6f1b16d0c3d05021e05ae50841448f3be9))
- Add beamtime id select box for P21 backend ([6a87369](https://github.com/tifuchs/orGUI/commit/6a8736914dc03d71bd1e7c3cc980b72c207ab32d))
- Add ArrayTableDialog for editing of arrays; Add button and viewer to exclude images from max/sum image ([d973d23](https://github.com/tifuchs/orGUI/commit/d973d23e2976c0e1bfc08dc6d88420628905d245))
- Add splash widget during orGUI loading ([2ff08f4](https://github.com/tifuchs/orGUI/commit/2ff08f4c6965b9608e9f02233c157c1bfdc37501))
- Add qutils.py for error messages in QMessageBox, where the python error traceback is in the detail text ([6ea625c](https://github.com/tifuchs/orGUI/commit/6ea625ca6801292026f192847b6f06327649b260))
- Add ipython console widget for debugging and orGUI scripting ([787a56c](https://github.com/tifuchs/orGUI/commit/787a56c8e50f1b7c4d6476e4f73e5d0e7d3ee011))
- [examples] add example poni file, used by config_id31_EBS ([ad171e9](https://github.com/tifuchs/orGUI/commit/ad171e94ee37de45f535ef29beae2bd1509c4353))
- Add U Matrix edit dialog, currently without functionality, some bugfixes ([d430397](https://github.com/tifuchs/orGUI/commit/d430397b0cfa9e79f0176371836a7f5d6a4275fc))
- Add enable OpenGL rendering action to plot toolbars ([7386161](https://github.com/tifuchs/orGUI/commit/738616112bdd4cdff2f4ad765f1a884af2501569))
- Add machine params view action ([9ed9b4a](https://github.com/tifuchs/orGUI/commit/9ed9b4ab144cd20d6e64093ec7ff3edee1500b7f))
- Add reflection select dialog, add mu scan as simulation scan ([a8cbff7](https://github.com/tifuchs/orGUI/commit/a8cbff71d2ff791fd4ba9d20ee963b0fcee6634e))
- Add default backends and toggle button for selecting the backend/beamtime id ([ba158cc](https://github.com/tifuchs/orGUI/commit/ba158cc7565c04d1fe11eb7139c0bb212fd7ac3a))
- Add pytz as dependency ([337bbc7](https://github.com/tifuchs/orGUI/commit/337bbc73968ddc64aabf17676a46acc2bce0c2fe))
- [UB] add calculate miscut function ([fd93969](https://github.com/tifuchs/orGUI/commit/fd939694709cba6371affe51e047dc50f61ab748))

### Changed

- Initial commit ([6157e95](https://github.com/tifuchs/orGUI/commit/6157e9581bf2d9b5dea457007a5a41d9257fcec7))
- Initial bliss scan / nexus file support ([b9dfe4a](https://github.com/tifuchs/orGUI/commit/b9dfe4a756b13a8bdb25a7ac17f6162bca533812))
- Initial configfile support, reads from ./config ([abd14b0](https://github.com/tifuchs/orGUI/commit/abd14b08659ba5536b502a4587f957596518aa0d))
- Put in option for poni file caibration, pyFAI not yet in use!, example config ([e119397](https://github.com/tifuchs/orGUI/commit/e119397a0c43c2e075713db90d96143fa7412b1b))
- Make readConfig for pyFAI ([62c2b31](https://github.com/tifuchs/orGUI/commit/62c2b313169a31548617c474c4488b7697fbf015))
- Config looks good, also HKL calculation seem to work with pyFAi ([cc7bc8a](https://github.com/tifuchs/orGUI/commit/cc7bc8a30c15278f1c77023a9fd9c6d52a8c5c56))
- First version pyFAI, has to be tested ([4aca32b](https://github.com/tifuchs/orGUI/commit/4aca32b5caad6f8c3055abab6aa43ab7df442731))
- Load config, but some bug: shows save dialog instead of load ([d26a605](https://github.com/tifuchs/orGUI/commit/d26a6052a273dc96bc668c25bd11d6c63b7b246a))
- Fit of lattice parameters ([3d7a348](https://github.com/tifuchs/orGUI/commit/3d7a34896e61119749db60b71176ddc3b13a1955))
- [11006959] snapshot after beamtime ([183a75c](https://github.com/tifuchs/orGUI/commit/183a75cf278bdf4e873cb7f9265b396ed80ee3d4))
- Merge branch 'CrudeP212' into 'master' ([483e19a](https://github.com/tifuchs/orGUI/commit/483e19a0a3573ec4c8926c30b09eb1c77fc2147d))
- Major rework: drop spec support, now only working with silx and bliss ([53f1fdb](https://github.com/tifuchs/orGUI/commit/53f1fdbb079799a03f0006f95c0400bcc2bd816b))
- Now also acccepts only one reflection for ub calculation in z-mode ([ef5550e](https://github.com/tifuchs/orGUI/commit/ef5550e96d48d6718c6bbba38abda02761971835))
- [Navigation] calcuation of available CTRs ([7122e77](https://github.com/tifuchs/orGUI/commit/7122e77680907d1fd49f37f1c3d9ede0622460a8))
- [navigation] saving of available CTRs; some bugfixes and error reporting ([7f97a83](https://github.com/tifuchs/orGUI/commit/7f97a83fdcfa1a0d58dd9520cee167e0fc0b6d9c))
- Improved the avaliable CTR save option and added a save-dialogue ([b619ada](https://github.com/tifuchs/orGUI/commit/b619ada54e0e5dec5c534c34762493d3d7c0e38a))
- Reenable legacy ch5523 bliss support ([6d2e011](https://github.com/tifuchs/orGUI/commit/6d2e01170911785a1a0d3e246f036086da713287))
- Toggle view of reference reflections ([edc622c](https://github.com/tifuchs/orGUI/commit/edc622c56cebe363b4eaccd76e0cab9ed4f14c43))
- Moved crystal parameters to a dialog ([14f8165](https://github.com/tifuchs/orGUI/commit/14f816541d60f348fb89069f6e60fa490c15de7d))
- Crystal bulk unit cell import, new crystal dialog ([2d37ed4](https://github.com/tifuchs/orGUI/commit/2d37ed402d8c029c1cae6ffd6c6aa3204c35b4ac))
- Show Bragg reflections ([c461215](https://github.com/tifuchs/orGUI/commit/c46121562c79b757fc0d5d8ffe245ad7c06b4bc7))
- ROI integration working. Reorder GUI ([a198274](https://github.com/tifuchs/orGUI/commit/a198274d371d68e982a7b6d032b26b5b28ba8960))
- Dialog for setting cpu count, prev and next icons in image slider ([4e8d09f](https://github.com/tifuchs/orGUI/commit/4e8d09fe65e1fb91f558eaf52c73bf52d6ef08cb))
- Integrated curves plot, add integration correction factors ([1419573](https://github.com/tifuchs/orGUI/commit/1419573a6fa1e9cc6bc45c8d2bc85d8fe2af51d0))
- Enable export of angles of allowed Bragg reflections ([880c427](https://github.com/tifuchs/orGUI/commit/880c427c1ca72747f70ee9887708220209ecce46))
- Update popup messages for Bragg reflection calculation. Fix crash when selecting showROI without scan ([702d9e4](https://github.com/tifuchs/orGUI/commit/702d9e421fe9cf2514af67dfa0532411ec316433))
- Scan loading now handled in dedicated backend file ([03643d1](https://github.com/tifuchs/orGUI/commit/03643d1724c21c9fffba9fa1d784bc703eb6c0d6))
- Mask persists when changing images ([495c19b](https://github.com/tifuchs/orGUI/commit/495c19b601141f78314d7544ffbfa46e026ace28))
- Reorder Max/sum/alpha buttons into toolbar ([4601033](https://github.com/tifuchs/orGUI/commit/46010332da6a84817ee3fc2b4a87a4fc5641c31a))
- Static scan support, i.e. without diffractometer motor movement ([8f30d7e](https://github.com/tifuchs/orGUI/commit/8f30d7e440c52caaf8c052b4e2fbec195677878a))
- Make splash screen prettier by setting transformation to smooth ([03ca642](https://github.com/tifuchs/orGUI/commit/03ca6422c0c42f3ea669a63ac0e16bff0eb72e9f))
- Complete functionality of edit U dialog. Add user defined defaults of U in backend ([e0a6203](https://github.com/tifuchs/orGUI/commit/e0a620361621a5ea7b69da851b4957bb9c22adc3))
- Update for datautils.HKLVlieg API change ([13a52f0](https://github.com/tifuchs/orGUI/commit/13a52f0ed17604245cdbeba8dc8ff2c6c4aa0543))
- Rework reflection selector view ([d7af74d](https://github.com/tifuchs/orGUI/commit/d7af74d37e2009a5411cb00f4462ed64ba7e5219))
- Replace hkl reflection search by toolbar, fix UncaughtHook, center window on screen ([5305bae](https://github.com/tifuchs/orGUI/commit/5305bae5aad264326182c250f51ba150593aed1c))
- Enable static hkl reflection search ([ebcbac6](https://github.com/tifuchs/orGUI/commit/ebcbac6cf2e7f6ffd2a86649738d3c064cfc8b0f))
- Correct a bug in refraction correction before calling intersectEwald function ([b3dc3c6](https://github.com/tifuchs/orGUI/commit/b3dc3c6924b5cb4540931ef0b44c5965cfdf2558))
- Saving and loading of UB matrix as ascii, manual U edit updates plot ([25f0761](https://github.com/tifuchs/orGUI/commit/25f07611452dd76647f0e0047038e68e059e8b34))
- Separate search for hkl reflection function ([e1b5755](https://github.com/tifuchs/orGUI/commit/e1b5755fce35a6d9c3d41bf31e30c027204bab50))
- Enable U calculation in time scans, use correct omega, if provided ([5b75220](https://github.com/tifuchs/orGUI/commit/5b75220ffc281503c389d87c7957037e0d795cc2))
- Update dependencies ([d56a9ab](https://github.com/tifuchs/orGUI/commit/d56a9abb17e5d94509302b66cda2abfb591fb5c3))
- Replace orGUI.py ([0cf55c9](https://github.com/tifuchs/orGUI/commit/0cf55c9f2058d96e207a392e560f38d93f94347a))
- Merge branch 'rocking_scan_integration' into 'master' ([0fc2566](https://github.com/tifuchs/orGUI/commit/0fc2566dbe504b2456de1e34160d226d6bbf8be6))
- Rocking scan integration: Use GUI settings for mask, solidangle etc., add selection dialog for reflection, add more error handling, Bugfix: race condition with async database writes ([7076b8f](https://github.com/tifuchs/orGUI/commit/7076b8f49e58c52c3c0ee64a1968023f83278b4b))

### Fixed

- Fix hkl api change, now also save xmirror ([30f76d1](https://github.com/tifuchs/orGUI/commit/30f76d13029828a0a0cd3afea58447eb984cd03c))
- Remove duplicate notifications in machine and crystal params widget during startup ([19991a1](https://github.com/tifuchs/orGUI/commit/19991a1d9e657232e3dcb8e0f16aea9e29db05a9))
- Calc U with > 2 reflections working again. Multithreaded reading of images ([97bf694](https://github.com/tifuchs/orGUI/commit/97bf6949e3e5cd70f26849d48f2e9614c081b08a))
- Fix program crash if mask is not selected ([d54f403](https://github.com/tifuchs/orGUI/commit/d54f4034754830f30944cde6cc3837bf43751302))
- Reflection select on dclick, Bugfix: ROI masking, Add title and aux counters to database, Add ROI offset ([fd150f1](https://github.com/tifuchs/orGUI/commit/fd150f11860a0063873d777ef08b70d4694563d2))
- Fix missing square in number of pix ratio in uncertainty progression ([bf90b2b](https://github.com/tifuchs/orGUI/commit/bf90b2bc027646df83cd8b7f952ddcf5509e61ed))
- [scan loading] Bugfix: enable image loading from menu if auto load is deselected ([4349d01](https://github.com/tifuchs/orGUI/commit/4349d01ab6a42e1930d47e89f89e0eda5fb45a64))
- Display image enable in taskbar button, fix load array if only one element in ArrayEditWidget ([c0506fb](https://github.com/tifuchs/orGUI/commit/c0506fb734226d32d2b58040d722334e8c5b707c))
- Completely clear Bragg reflection cache when setting new reflections ([c77773b](https://github.com/tifuchs/orGUI/commit/c77773ba79c9bea3086aa78fa4efbef55ca88866))
- Enable chi,phi in calculation of possible Bragg reflections / CTRs ([ab18d04](https://github.com/tifuchs/orGUI/commit/ab18d04bd658d0cae9e675b6523cb3fea0590886))
- [UBCalc] fix API change in datautils.DetectorCalibration.rangedelgam ([7a5c344](https://github.com/tifuchs/orGUI/commit/7a5c344e20dd45397bee8d2c75f962eb357f39d0))
- Exclude CTR reflections from the mirrored detector plane from calculations by checking the maximum and minimum available Q of the detector ([3bb97f2](https://github.com/tifuchs/orGUI/commit/3bb97f205528046cfc6d6512cc5267a817027ce6))
- Fix critical bug in SIXC angle view if reflections are deleted ([2333a6f](https://github.com/tifuchs/orGUI/commit/2333a6fbf4c0054ff2e5c633c07fba7401e8b1d3))
- Convert float to int as splashscreen scaling argument ([bdae0a3](https://github.com/tifuchs/orGUI/commit/bdae0a3e52ed31858c6c4cebb101d45efc6aa790))
- Bugfix numpy>1.20: rename np.float -> np.float64 ([6b016d6](https://github.com/tifuchs/orGUI/commit/6b016d6469e192171b0d4153a1c479426792146e))

### Removed

- Remove old reflection spinbox edit, add toolbar buttons instead ([7854679](https://github.com/tifuchs/orGUI/commit/7854679ff96344e40fd9d88334672309f62be219))
- Remove array index widget from ArrayTableWidget, as only 1D or 2D arrays are used ([25796e2](https://github.com/tifuchs/orGUI/commit/25796e21f103a2a6f9e4dd8544e941bd7886605d))

[1.5.0]: https://github.com/tifuchs/orGUI/compare/v1.4.1..v1.5.0
[1.5.0-rc.1]: https://github.com/tifuchs/orGUI/compare/v1.4.1..v1.5.0-rc.1
[1.4.1]: https://github.com/tifuchs/orGUI/compare/1.4.0..v1.4.1
[1.4.0]: https://github.com/tifuchs/orGUI/compare/1.3.0..v1.4.0
[1.3.0]: https://github.com/tifuchs/orGUI/compare/1.2.0..1.3.0
[1.2.0]: https://github.com/tifuchs/orGUI/compare/1.1.2..1.2.0
[1.1.2]: https://github.com/tifuchs/orGUI/compare/1.1.1..1.1.2
[1.1.1]: https://github.com/tifuchs/orGUI/compare/1.1.0..1.1.1
[1.1.0]: https://github.com/tifuchs/orGUI/compare/1.0.1..1.1.0
[1.0.1]: https://github.com/tifuchs/orGUI/compare/1.0.0..1.0.1
[1.0.0]: https://github.com/tifuchs/orGUI/compare/0.9-alpha..1.0.0
[0.9-alpha]: https://github.com/tifuchs/orGUI/tree/0.9-alpha

<!-- generated by git-cliff -->
