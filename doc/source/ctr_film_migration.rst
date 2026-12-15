Migrating a legacy CTR film fit
===============================

Use this guide when a small change in interface width or skew adds or removes
an entire film layer in a fit. Choose the calculation you want to preserve
before converting any files.

* **Replay a historical fit or chain.** Keep the original model, matching
  fit companion, optimizer settings and software revision. Unmarked and v1
  files still use nominal width. A trajectory that visits several terminating
  layers cannot be reproduced by one fixed endpoint.
* **Refine a known termination.** Convert one selected parameter vector to a
  new model. The endpoint fixes the last structural layer for that cycle and
  registry. Strain can still change thickness in Angstrom and skew can
  redistribute material at the buried interface.
* **Fit growth or dissolution.** Keep the surface distribution and its
  parameters. A fixed endpoint defines the underlying stack. The surface
  still determines partial layer coverage, roughness and material removal.
  See :doc:`ctr_film_dissolution`.

1. Load the state to keep
-------------------------

The following example runs from the repository root. The example file has
no fit companion. For a fitted model, replace the path and set
``fit_settings=True`` to require the corresponding ``.h5``. An explicit
filename by itself loads only the text. A basename checks ``.xpr`` first,
then ``.xtal``, and attempts to load a companion when present.

.. code-block:: python

   from pathlib import Path
   import numpy as np
   from orgui.datautils.xrayutils.CTRcalc import SXRDCrystal

   source = Path("examples/CTR/RuO2_TiO2_Poisson_etching.xpr")
   old = SXRDCrystal.fromFile(source, fit_settings=False)
   # To select another saved vector, call old.setParameters(vector) here.
   rows = old.preview_fixed_terminations()
   for row in rows:
       print(row["domain"], row["film"], row["width_layers"],
             row["support_end"], row["generated_layers"],
             row["endpoint_layers"], row["width_parameters"])

Inspect ``fit_vector`` in the preview if you need to identify the selected
state. The example prints ``None RuO2 17.0 10 7 17 ()``. The interface
ends at structural index 10 and the Film generates seven more layers.
The exclusive endpoint is therefore 17.

2. Check the proposed endpoints
-------------------------------

The conversion adds the actual generated layer count to the exclusive
interface support end, including zero-weight slots. This preserves the
legacy rounding order, unequal layer spacings and skew at the selected
state. Each pair uses its own structural origin. In a two-film example
with nonzero skew the two different widths happen to give the same endpoint.

.. list-table::
   :header-rows: 1

   * - Film
     - Nominal width
     - Support end
     - Added layers
     - Endpoint
   * - Lower
     - 40.25
     - 10
     - 28
     - 38
   * - Upper
     - 36.75
     - 16
     - 22
     - 38

Check the proposed value for each domain, including zero-population
selections. Disagreeing endpoints require separate models or legacy replay.
An empty preview means there are no eligible nominal interface/Film pairs.
Films directly on bulk retain nominal width. See :ref:`ctr-fixed-termination`
for the geometry and new-model constructor.

3. Convert a copy and check the predictions
-------------------------------------------

.. code-block:: python

   fixed = old.with_fixed_terminations()
   ell = np.array([0.137, 0.373, 0.731, 1.217, 1.839, 2.413])
   expected = old.F(1.0, 0.0, ell)
   np.testing.assert_allclose(fixed.F(1.0, 0.0, ell), expected,
                              rtol=1e-10, atol=1e-10)

If ``width_parameters`` lists independent width parameters, review their
limits and dependencies. To discard those parameters in the copy, use
``old.with_fixed_terminations(drop_width_parameters=True)``. Resolve coupled
width parameters first. Keep the historical vector with the old model.

The check compares complex amplitudes on one rod in substrate reciprocal
lattice units. For your own model, also compare the rods and observables
used in the fit. Select a domain with ``domain_id=`` when needed. Compare
XRR or DWBA at the same energy, angles, polarization and reference settings.
For wrapped calculations, convert the coherent crystal and recreate the
wrapper with the original forward settings.

4. Save and reload under a new basename
---------------------------------------

.. code-block:: python

   target = Path("RuO2_fixed.xpr")
   if any(target.with_suffix(ext).exists() for ext in (".xtal", ".xpr", ".h5")):
       raise FileExistsError("Choose an unused basename")
   fixed.toFile(target, fit_settings=True)
   restored = SXRDCrystal.fromFile(target, fit_settings=True)
   assert restored["RuO2"].endpoint_layers == 17
   np.testing.assert_allclose(restored.F(1.0, 0.0, ell), expected,
                              rtol=1e-10, atol=1e-10)

Fixed films require v2 readers. Choose ``.xpr`` for text with available
parameter errors or ``.xtal`` for model text without errors. The companion
stores fit settings under ``/ctr_model_fit``. Both text extensions share
the same ``.h5`` name, so use different stems for independent exports.

A stale-companion error means the versions or the text digest disagree.
Restore the matched pair or deliberately load text alone and rebuild the
fit settings. Editing a width or version number by hand cannot migrate the
fit.

5. Start a new fit
------------------

Rebuild the optimizer and review parameter names, bounds and constraints.
The converted Film has no continuous ``W`` parameter. Compare other candidate
terminations as separate structures. The conversion clears fit errors.
Estimate new uncertainties under the fixed model.

Check that the interface support fits below the endpoint throughout the
search and that adjacent supports stay separated. If a trial fails these
checks, review the proposed geometry and physical bounds. For finite
dissolution, check the removable inventory and the exhausted state from the
placed material. The endpoint alone does not specify the available amount.
