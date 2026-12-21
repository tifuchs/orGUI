# Fit companion (.h5): optical-layer parameters round-trip, but unset values warn and optimizer settings are not persisted

Status: implemented (reported 2026-12-21).

## Resolution

Unevaluated absolute and relative parameters keep the current basis entries
and unknown errors. Save the optimizer with `opt.toFile("fit.xpr")` and
reload it with `CTROptimizer.fromFile("fit", ctrs, functions=...)`.
The versioned `ctr_optimizer/settings` JSON record shares the staged HDF5
write with `ctr_model_fit`. The loader checks the supplied measurements,
rebinds per-rod settings to the current IDs and prepares the fit.
The crystal's `source` captures the loaded files' hashes for derived fits.
`test_CTRoptimizer_io.py` covers the start model, DWBA predictions and
chi-square, optical-only fits, mixed resolution and source provenance.

### Paths in the companion (2026-12-21)

Companions never store absolute paths, so a project on a portable drive stays valid when its drive letter or
mount point changes. The crystal `source` (attribute `source` of `ctr_model_fit`) and the optimizer data
references (`ctr_optimizer/settings` → `data[i]`) store `path` relative to the companion's directory (POSIX
separators) plus `name` and `sha256`. If no relative path exists (another Windows drive) only `name` and the
digests are written and a `UserWarning` is issued (`CTRutil._portable_path` / `_portable_source`).
`CTROptimizer.fromFile` resolves `path` against the companion. A missing file only warns, and a record without a
path keeps its name and hash for the next save. Legacy companions with absolute paths are still read; they are
rewritten as relative paths only when saved again. In memory, `crystal.source["path"]` and the rods' data
sources stay absolute. Tests: `test_companion_paths_are_relative_and_survive_a_move`,
`test_missing_or_legacy_absolute_data_path_does_not_fail` and `test_cross_drive_reference_keeps_name_and_hash_only`
in `test_CTRoptimizer_io.py`.

## Original report

Found with orGUI `1.5.1.dev495+ga547267dd` (installed), checked against the source at `b43fae2` (`1.5.1.dev496`).
Found in: LaNiO3/SrTiO3 stage-2 XRR fit 0110 (fixed kinematic crystal + one `dwba.profile.add_layer` cap, specular DWBA,
one named linear constraint).

By design, `.xpr`/`.xtal` text never carries fit parameters; they belong in the companion `<basename>.h5`, and a
basename load (`SXRDCrystal.fromFile("<basename>")`) restores them. This note records what the companion does and
does not carry for an XRR (optical-layer) fit.

## Observed behaviour

**1. Optical-layer fit parameters are stored and restored (works).**
`SXRDCrystal.parametersToDict()` includes `optical_modifiers/<name>/{basis_0, absolute, relative}` with each
parameter's `name, indices, kind, limits, value, error` (`CTRcalc.py` l. 574–599). `parametersFromDict` restores
them (l. 646–652). The fitted bundle `0001_fit_air_0110.h5` (legacy root layout, written with
`silx.io.dictdump.dicttoh5(xtal.parametersToDict())`) reloads by basename without a warning: the four cap parameters
come back with their fitted values and limits, and the cap basis equals the fitted values.

An earlier project note ("reloading .xpr with fit_settings=True restores cap values but not its fit parameters") was
**wrong**: the Parameter objects were restored; only the warning in item 2 was emitted.

**2. A companion written before any optimizer evaluation stores `value: null` and every reload warns.**
`addFitParameter` creates `Parameter(value=None)`. `toFile(..., fit_settings=True)` on such a start model serializes
`"value": null` (JSON in `ctr_model_fit/parameters`). On reload, `LinearFitFunctions.parametersFromDict`
(`CTRutil.py` l. 146–165) calls `updateFromParameters` (l. 167 ff.), which raises
`ValueError("Can not set basis values from parameters. Value of Parameter cap offset is None.")` for the first unset
parameter; the caller turns it into the warning
`Can not apply fit parameter values to this Layer: ...`. The same code path exists for unit cells
(`CTRuc.py` l. 1235, 1259, 1271). The basis itself is correct (taken from the text model), so this is noise, but it
looks like a failed restore and is easy to misread.

**3. Optimizer-level fit settings are not part of any companion.**
For a reflectivity fit the result is not reproducible from the bundle alone. Not stored by orGUI:
- named constraints (`CTROptimizer.add_constraint` / `add_linear_constraint`), although
  `CTROptimizer.constraintsToDict` / `constraintsFromDict` exist (`CTRopt.py` l. 1808, 1827) — nothing writes them
  into the companion and `fromFile` never reads them;
- scale policy (`scale_policy={"R": "scaled"}`, `set_scale_policies` l. 287);
- forward model: DWBA on/off and `bulk_attenuation` (`set_dwba` l. 376, `get_dwba` l. 414), or `calculation="xrr"`;
- resolution model / calculation mode (`set_resolution`);
- the data the fit used (file + hash).
The project currently records these only as free text in its own `fit_info` group.

**4. (Optional, provenance)** A model built from another fit (`fromFile(kinematic_basename)` → `clearParameters()` →
`add_layer`) keeps no record of its source. In the project the source kinematic snapshot was overwritten by a running
fit while the XRR fit ran, and the hash written at export no longer matched what had been loaded. The project fixed
this on its side (hash before and after loading). orGUI could help by remembering the source path and sha256 of the
`.xpr`/`.xtal` and `.h5` read in `fromFile`, so that derived companions can carry it.

## Expected behaviour

- The companion carries all fit parameters, including `dwba.profile` optical modifiers (already true).
- Unset parameter values round-trip silently: either `toFile(fit_settings=True)` writes the current basis value for
  parameters whose `value` is `None`, or `updateFromParameters` keeps the basis entry for `None` values (and errors
  stay NaN). A warning should mean a real mismatch.
- A fit companion can also carry the optimizer state needed to rerun or audit the fit: named constraints (linear
  constraints fully; callable constraints by name, rebound with `functions=`), scale policies, forward model (DWBA
  flag, bulk attenuation, or optical-only), resolution settings, and a data reference (path relative to the
  companion + sha256). A basename load returns the crystal as today; an explicit optimizer loader restores the rest.

## Minimal reproducer

```python
from orgui.datautils.xrayutils.CTRcalc import SXRDCrystal
x = SXRDCrystal.fromFile("any_film_model")            # crystal with a film 'LaNiO3'
x.clearParameters()
cap = x.dwba.profile.add_layer("cap", anchor=("LaNiO3", "top"), material="LaNiO3",
                               offset=5.0, thickness=10.0, electron_density=0.6, roughness=2.0)
cap.addFitParameter("offset", limits=(0., 30.))
x.toFile("start.xtal", fit_settings=True)               # companion: "value": null
y = SXRDCrystal.fromFile("start")                       # UserWarning: Can not apply fit parameter values to this
                                                        # Layer: ... Value of Parameter cap offset is None.
# parameters are nevertheless present:
print([(p.name, p.value, p.limits) for p in y._optical_modifiers["cap"].parameters["absolute"]])

from orgui.datautils.xrayutils.CTRopt import CTROptimizer
opt = CTROptimizer(y, ctrs, scale_policy={"R": "scaled"}); opt.set_dwba(True)
opt.add_linear_constraint("cap_nonpenetration", {"cap offset": 1.0, "cap roughness": -2.5}, lower=0.0)
opt.model.toFile("fit.xtal", fit_settings=True)         # constraint, scale policy, DWBA flag: not written anywhere
```

Project files (read-only evidence): `processed/LaNiO3/CTR/settings_xrr/master/0110.{xtal,h5}` (start model, warns
on reload), `processed/LaNiO3/CTR/data_out_xrr/air/0110/0001_fit_air_0110.{xpr,h5}` (fitted, reloads cleanly).

## Source locations (b43fae2)

| What | Where |
|---|---|
| crystal parameters → dict, incl. `optical_modifiers` | `orgui/datautils/xrayutils/CTRcalc.py` `SXRDCrystal.parametersToDict` l. 574 |
| dict → crystal, incl. `optical_modifiers` | `CTRcalc.py` `SXRDCrystal.parametersFromDict` l. 615 (modifiers l. 646–652) |
| companion writer (`ctr_model_fit`, JSON + text sha256) | `CTRcalc.py` `toFile` l. 2907 / `_model_to_file` l. 2911–2990 |
| companion reader (basename rule, legacy root layout via `dictdump`) | `CTRcalc.py` `fromFile` l. 3001–3075 (suffix given and `fit_settings=None` → no companion, l. 3022) |
| `None` value → exception → warning | `CTRutil.py` `LinearFitFunctions.parametersFromDict` l. 146, `updateFromParameters` l. 167–195; unit cells `CTRuc.py` l. 1235/1259/1271 |
| optimizer constraint (de)serialization, unused by any file writer | `CTRopt.py` `constraintsToDict` l. 1808, `constraintsFromDict` l. 1827 |
| scale policy, DWBA flag | `CTRopt.py` `set_scale_policies` l. 287, `set_dwba` l. 376, `get_dwba` l. 414 |

## Suggested fix

1. In `Parameter.asdict` or in the companion writer, write the current basis value (and NaN error) for parameters
   whose `value` is `None`; alternatively let `updateFromParameters` skip `None` values silently. Add a round-trip
   test for an unevaluated start model (unit cell parameter and optical modifier parameter).
2. Add an optimizer section to the companion, e.g. `ctr_optimizer` next to `ctr_model_fit`, written by a new
   `CTROptimizer.toFile(basename)` (model via the existing `_model_to_file(..., fit_settings=True)` plus the section):
   `constraints` (from `constraintsToDict`), `scale_policies`, `forward_model` (`get_dwba()`, `calculation`),
   `resolution`, `data` (relative path + sha256 per collection). A matching `CTROptimizer.fromFile(basename, ctrs,
   functions=None)` restores them; callable constraints need `functions`.
3. Optional: `fromFile` records `source = {path, sha256 of text, sha256 of companion}` on the crystal, and
   `_model_to_file` copies it into the companion (`ctr_model_fit` attrs), so derived fits reference the exact input.
4. Tests: round trip of a DWBA XRR fit with one `add_layer` and one linear constraint: values, limits, errors,
   constraint, scale policy and DWBA flag equal after reload; χ² of the restored optimizer equals the saved one.
