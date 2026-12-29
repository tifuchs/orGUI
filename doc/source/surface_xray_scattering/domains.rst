.. _ctr-domains:

Incoherent orientations and height domains
==========================================

Named incoherent orientations
-----------------------------

A unit cell or water model can declare alternative motifs. Within each
alternative the coherent rows still add as complex amplitudes. The crystal
adds the intensities of the complete alternatives, preserving interference with
the substrate and other material in each realization.

The orientation mixture supports kinematic scattering and DWBA. In DWBA the
material rotates within the fixed laboratory geometry. The planar interfaces
must preserve the positive surface normal. A placement in a dependent stack
must also preserve the surface normal in the kinematic calculation.

A cell's text block can include the following lines. Each holds a probability,
nine elements of an active Cartesian rotation or reflection in row-major order,
and three fractional translation coordinates in the material cell. An omitted
ID receives a unique string when the crystal loads.

.. code-block:: text

    Incoherent 0.7  1 0 0  0 1 0  0 0 1  0 0 0  id="native"
    Incoherent 0.3  0 -1 0  1 0 0  0 0 1  0 0 0  id="rotated"

Sharing an ID on two components makes them switch together. Distinct IDs on
independent components produce product probabilities. A component with no
alternatives contributes to every realization. An optional per-row
``scale`` multiplies the local complex amplitude. For an occupied/empty
patch, use unit matrices with scales 1 and 0 and the corresponding area
fractions as the two probabilities.

Use a placement when the whole component, including its coherent motifs and
their positions, rotates about a common pivot. Placement translations and the
pivot are fractional coordinates of the crystal reference cell. This example
rotates a film and its cap together about the surface normal.

.. code-block:: python

    import numpy as np

    identity = np.eye(3)
    quarter_turn = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
    matrices = [np.column_stack((r, np.zeros(3))) for r in (identity, quarter_turn)]
    crystal.set_component_inc_domains(
        ["film", "cap"], matrices, [0.7, 0.3], names=["native", "rotated"]
    )
    intensity = crystal.F2(h, k, l)
    rotated = crystal.F2(h, k, l, domain_id="rotated")
    reference = crystal.F2(h, k, l, cache_domains=False)

``iter_inc_domains()`` yields the names and unconditional probability of each
populated realization. Use ``include_zero=True`` to include zero-probability
selections. An explicit crystal population table can override the
local fractions. For a surface-height wrapper, ``height_distribution`` and
``iter_height_amplitudes`` expose signed structural-layer numbers for one
orientation. Compare the complex amplitude at a given layer with the
corresponding ``materialize_height_state`` crystal when diagnosing a model.

To fit two populations, give the crystal its starting fractions and register
the first row as a fit parameter. The second receives the remaining fraction.
For three or more rows, each fitted value is the fraction of the population
remaining after the preceding rows in insertion order.

.. code-block:: python

    crystal.set_inc_domain_occupancies({"native": 0.7, "rotated": 0.3})
    crystal.addFitParameter(incoherent_domain="native", name="native_fraction")

To reload a complete wrapped model, save it with ``model.toFile(path)`` and
read it with ``SXRDCrystal.fromFile(path, forward_model=True)``.
Use ``fit_settings=True`` on both calls to save and restore the fitted
coordinates, limits and errors alongside the model. An unevaluated parameter
keeps the value in the text model and its uncertainty remains unknown.

Incoherent height domains
-------------------------

A :class:`~orgui.datautils.xrayutils.CTRfilm.PoissonSurface` describes a
distribution of surface heights. In the coherent limit, the default for
kinematic scattering, each coherence patch samples the height distribution.
Average the complex amplitudes over heights before taking the squared
modulus.

When the lateral height domains are large compared with the projected
coherence area, each patch instead sees a single flat height and the patches
add in intensity.  The two limits are

.. math::

   F^2_{\mathrm{coherent}} = \left| \sum_n p_n A_n \right|^2,
   \qquad
   F^2_{\mathrm{incoherent}} = \sum_n p_n \left| A_n \right|^2,

where :math:`p_n` is the probability of height state :math:`n` and
:math:`A_n` is the **complete** crystal amplitude when that height covers the
patch: bulk, Film, the flat-height Film correction, and the exposed
termination together.  Averaging only the surface correction would drop the
bulk-surface and Film-surface interference inside each domain and is a
different quantity.

:class:`~orgui.datautils.xrayutils.CTRincoherent.PoissonHeightDomains`
interpolates between them with a dimensionless ``incoherent_fraction``
:math:`\kappa` in ``[0, 1]``:

.. math::

   F^2_\kappa = (1 - \kappa) F^2_{\mathrm{coherent}}
                + \kappa F^2_{\mathrm{incoherent}}.

For a patch containing :math:`N_{\mathrm{eff}}` independent equal-area
domains, :math:`\kappa \approx 1 / N_{\mathrm{eff}}`.  A CTR-only fit cannot
separate domain size from beam coherence length; AFM, transverse scans,
rocking widths, or reciprocal-space maps are needed to constrain one of them.

Constructing a ``PoissonSurface`` does **not** opt a calculation into
incoherent averaging.  Wrapping the crystal is the explicit opt-in, and
existing scripts, saved crystals, and optimizer setups stay coherent::

    from orgui.datautils.xrayutils.CTRincoherent import PoissonHeightDomains
    from orgui.datautils.xrayutils.CTRopt import CTROptimizer

    # The crystal on its own is unchanged and fully coherent.
    coherent = crystal.F2(h, k, l)

    domains = PoissonHeightDomains(
        crystal,
        surface="rough_surface",
        incoherent_fraction=0.35,
    )
    mixed = domains.F2(h, k, l)

The fraction is a fixed setting until it is explicitly added as a fit
parameter, after which it occupies the first entry of the model block::

    domains.addFitParameter(
        "incoherent_fraction",
        limits=(0.0, 1.0),
        name="rough_surface incoherent_fraction",
    )

    opt = CTROptimizer(domains, ctrs)
    opt.prepareFit()
    assert opt.xtal is opt.model.coherent_model

The wrapper is passed through the optimizer's existing model argument.
``opt.xtal`` remains the coherent crystal, so registered fit callbacks
and displacement constraints keep receiving an ``SXRDCrystal``, while
``opt.model`` is the fitted model.  Resolution is applied to
``F2`` before the conversion back to a stored ``|F|``.

``SurfaceHeightDomains`` and its ``PoissonHeightDomains`` compatibility wrapper
also support native DWBA through ``domains.dwba.evaluate(...)`` and
``CTROptimizer(domains, ctrs).set_dwba()``. Their kinematic ``F2`` retains its
existing meaning. DWBA mixes complete reflection amplitudes, including the
substrate and film, and convolves intensity (flux reflectivity for R data,
field intensity for F data) before converting to the measured quantity. The persisted ``optical_reference`` policy selects shared
averaged fields (default) or fields specific to each terrace; see
:ref:`dwba-height-domains` for the physical assumptions and endpoint definitions.

The target surface does not have to be the topmost component: a water layer
or a cap may be stacked above it.  Anything above the surface is placed once
at the surface's *mean* height and is common to every domain, which is how
the coherent model already treats it, so the :math:`\kappa = 0` endpoint is
unchanged.  Note the approximation this carries: in a strict large-domain
limit an overlayer would follow each domain's own height rather than the
mean.

With the default finite boundary, height states are indexed by the signed
change in structural layers. Index zero is the nominal Film boundary. The
exhausted state collects the entire lower tail, and only the remaining states
are rescaled to account for the omitted upper tail. The surface's
``height_support`` controls the numerical budgets. See :ref:`ctr-dissolution`.

With ``LegacySurfaceBoundary()``, the index :math:`n` identifies the top filled
layer. Its mass before normalization is ``probability(n + 1)``, so the nominal
boundary corresponds to :math:`n=-1`. For legacy Poisson surfaces,
``exact_layer_count`` (default 10) retains every populated state for a narrow
distribution and sets a minimum interval size for a wider one.

See :ref:`api-ctr-domains` for the domain classes and :ref:`ctr-water` for
water that follows the height of each terrace.
