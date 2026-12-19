# Finite termination footprint bookkeeping

This benchmark isolates the finite Skellam reference-depth fix in
`_SurfaceStatePlan._termination_records`. It does **not** measure sublattice
overhead. The rest of the current checkout (including any sublattice changes),
dependencies and native binary are identical for both variants.

The old method counted the maximum number of crystallinity labels in the
termination bank. The corrected method counts the selected reference slab's
physical c-axis repeats and multiplies by the parent's structural layer count.
The script contains a self-contained copy of the pre-fix algorithm and swaps
only that method in memory, restoring it in `finally`. No runtime files or
installed packages are edited. No experimental data or external fit files are
read or written.

Run from the repository root, using the intended Python environment. On this
Windows workstation the explicit invocation was:

```powershell
$env:PATH = 'C:/Users/timof/miniforge3/Library/bin;C:/Users/timof/miniforge3/Scripts;C:/Users/timof/miniforge3;' + $env:PATH
& C:/Users/timof/miniforge3/python.exe -m benchmarks.termination_footprint.benchmark --rounds 5 --repeats 1 --points 512 --output benchmarks/termination_footprint/results.json
```

The synthetic model has 24 atoms on four equally spaced planes in an 8 Angstrom
cell, a 40-layer finite Film, 10 keV radiation and a recentered Skellam surface.
Each explicit termination contains one or two parent repeats, retaining all
four/eight physical-plane labels. Slightly modified displacement parameters
make the termination reconstructed, so its replacement records do not simply
cancel an identical film reference. The old and new depth criteria therefore
agree for these valid inputs; numerical equivalence is required before timing.

Each round alternates old/new ordering and uses one CTR thread. Warmups are
excluded. The workloads are:

- `eligibility`: stream all positive-probability heights from a prepared
  material plan, 100 times per sample. This isolates the changed eligibility
  path without snapshot setup or a scattering kernel.
- `kinematic`: public evaluations of one specular and two asymmetric rods,
  512 points each. Every call constructs fresh finite-material preparations.
- `dwba`: the same three rods inside one native batch. Every objective starts
  a new batch, forcing a fresh atomic/optical snapshot. Persistent native field
  caches remain available equally to both methods.
- `freeze`: call `freeze_model` directly, producing a fresh complete optical
  snapshot; an already cached profile evaluator cannot hide the changed work.

Eligibility records must agree exactly. Kinematic and DWBA complex amplitudes
are checked with rtol 2e-11 and atol 2e-12. Optical equivalence checks shapes and
values for the common profile, **every state's** profile boundaries/values,
state identity/probability, and each film's rho, delta/beta, material optics,
growth heights/weights, bottom and top. These checks occur outside timing.

The affected legacy cases whose labels collapse multiple physical planes can
produce negative optical density with the old algorithm; freezing or propagating
those old models fails. A failed old calculation is not a successful runtime
baseline and cannot support a meaningful before/after optical speed ratio.
Correctness of those cases belongs in separate regression tests.

Raw samples, median ratios, paired per-round ratios, equivalence errors and the
current function's source hash are retained in `results.json`. The report uses
observed ranges rather than treating timing noise as a precise confidence
interval. Imports/model construction and numerical checks are excluded, but
geometry preparation remains included in end-to-end workloads.
