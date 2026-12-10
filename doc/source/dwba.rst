Distorted-Wave Born Approximation (DWBA)
========================================

This chapter documents the atomistic DWBA calculation for CTRs. Structure
factors and matrix elements use electrons per reference lateral cell, following
the normalization conventions in :doc:`ctr_structure_factors`.

Unit-cell distorted-wave Born amplitude
----------------------------------------

The DWBA interface is a lazy runtime state owned by each crystal.  It is not
written to ``.xtal`` files.  Configure a non-specular scan once, then evaluate
any compatible rod in reference-cell r.l.u.:

.. code-block:: python

   crystal.dwba.set_ctr_geometry(alpha_i=np.deg2rad(0.2))
   result_20L = crystal.dwba.evaluate(2.0, 0.0, L)
   result_00L = crystal.dwba.evaluate(0.0, 0.0, L_specular)

Exactly one of ``alpha_i``, ``alpha_f``, or ``equal_angles=True`` configures a
rule.  Angles are radians.  ``rods=None`` establishes the default
non-specular rule; ``rods=[(h, k), ...]`` establishes overrides.  The
``(0, 0, L)`` rod always uses equal angles.  ``set_orientation(U)`` replaces
the default identity orientation used by the internal ``UBCalculator`` and
``VliegAngles`` objects.

``prepare`` returns an immutable ``PreparedCTR`` that freezes geometry,
polarization, the optical reference :math:`n_0`, generated-record topology,
and incident and reciprocal exit fields.  ``evaluate`` caches preparations
automatically, while ``evaluate_prepared`` deliberately continues using the
retained preparation's frozen :math:`n_0` as atomic coordinates, species,
occupancies, displacement factors, component weights, and domain occupancies
change.  Energy, lattice, reference transform, orientation, reference area,
record set, domain matrix, or stacking-geometry changes invalidate retained
geometry.  ``cache_info`` reports the split geometry, optical-reference,
unique-angle field, and 32-entry preparation caches; ``clear_cache`` clears
them.  Repeated glancing angles are solved and stored once, with native index
maps selecting their field columns for each scan point.

For named incoherent domains, ``prepare`` freezes the fields of the selected
physical realizations at the same laboratory geometry. Pass ``domain_id`` to
select one orientation and obtain its complex amplitude, or omit it to read
the population-weighted ``result.reflectivity`` or ``result.field_intensity``.
When using a retained preparation, prepare again if a previously omitted
zero-population state becomes occupied. The same selection applies to the
glancing-angle and Vlieg entry points. Use
``evaluate(..., cache_domains=False)`` for a complete recomputation.

The field cache retains up to 16384 entries by default. Larger repeated scans
can raise that limit with ``crystal.dwba.set_field_cache_capacity(32768)``;
entries are allocated only as needed. Lowering the limit immediately evicts
the least-recently used entries without invalidating prepared scans.
Requests exceeding the limit still evaluate in full: their required fields
remain available for that request while persistent storage stays bounded.
``clear_cache`` preserves the configured capacity, which is reported as
``cache_info()["field_capacity"]``. Cache capacity does not change the optical
model or scattering amplitudes.

Measured geometries are available without changing a persistent rod rule.
``prepare_from_glancing(h, k, alpha_i, alpha_f)`` derives ``l`` from the Ewald
condition, and ``prepare_from_vlieg(alpha, delta, gamma, omega, chi, phi)``
derives hkl using the configured orientation.  Their ``evaluate_...``
counterparts prepare and evaluate in one call.  Inputs broadcast; scalar input
produces scalar amplitude properties.

The measured Vlieg entry points currently require ``chi=phi=0`` (within
``1e-12 rad`` of zero). These inner sample circles rotate the surface normal,
so nonzero values cannot be interpreted by simply using ``alpha`` and
``gamma`` as glancing angles in the configured DWBA surface frame. They raise
``ValueError``; general six-circle frame conversion is not implemented.
Kinematic ``CTR.calcAnglesZmode`` calculations retain support for nonzero
sample circles.

When generating angle records with a calculator configured for the bulk cell,
pass the reference-to-bulk mapping explicitly::

   angles = ctr.calcAnglesZmode(
       bulk_vlieg_angles,
       fixedangle=np.deg2rad(0.2),
       hkl_transform=crystal.uc_bulk.refHKLTransform,
   )
   prepared = crystal.dwba.prepare_from_vlieg(
       *(angles[name] for name in ("alpha", "delta", "gamma", "omega", "chi", "phi"))
   )

The calculator and DWBA state must use the same bulk lattice, energy, and
orientation. ``hkl_transform`` maps reference HKL columns into calculator HKL
columns, both in r.l.u.; omitting it preserves the existing convention that
the calculator already uses the CTR reference lattice. ``CTRCollection``
forwards the same transform to each rod. The DWBA measured-angle path applies
the inverse reference transform when recovering HKL.

The optical solver uses the Renaud-signed normal wavevector

.. math::

   k_{z,j}=-k_0\sqrt{n_j^2-n_0^2\cos^2\alpha},
   \qquad \Re k_{z,j}\leq0,\quad\Im k_{z,j}\geq0,

and stores downward and upward field amplitudes as ``A_plus`` and
``A_minus``.  For channel signs
:math:`\sigma_i,\sigma_f\in\{+1,-1\}` the native kernel uses

.. math::

   Q_{z,j}^{\sigma_i\sigma_f}
   =-\left(\sigma_i k_{zj,i}+\sigma_f k_{zj,f}\right).

The reciprocal exit field is solved through the same complex profile without
conjugating its amplitudes.  Explicit ``"s"`` and ``"p"`` fields use the
bilinear reciprocal-field contraction.  Each channel receives its own
generally complex :math:`Q^2`, analytic Waasmaier--Kirfel factor, anisotropic
Debye--Waller factor, and reference-position phase.  Every transformed atom is
assigned to the optical medium containing its physical surface-normal
coordinate; an atom exactly on an interface belongs to the upper medium.
The ``++``, ``+-``, ``-+``, and ``--`` amplitudes are summed coherently.  Bulk
repeats crossing finite graded media are evaluated explicitly.  A homogeneous substrate contributes only the ``++`` channel. For a layered
crystalline substrate, XRR and DWBA match the explicit stack to the outgoing
Bloch field of one complete optical repeat. Both travelling waves can be
present in each slab. The atomic amplitude of the repeat is multiplied by
:math:`1/(1-\\Gamma)`, where :math:`\\Gamma` is the product of the incident
and reciprocal exit Bloch multipliers and the in-plane translation phase.
This preserves the substrate termination and eliminates reflection from an
artificial bottom interface. The numerical erf-water solver uses the same periodic load at its
lower Maxwell matching plane. Near a strong substrate Bragg peak, inspect the
size of the scattered amplitude relative to the unperturbed amplitude. When
they are comparable, first-order DWBA can predict a reflectivity above unity.

Atomic ``UnitCell``, ``Film``, ``EpitaxyInterface``, and ``PoissonSurface``
components participate in this calculation.  Their stacking-generated cells,
signed domain occupancies, crystal weights and domains, and
:math:`A_{\mathrm{ref}}/A_{\mathrm{uc}}` lateral-area conversion are retained.
``WaterModel`` adds a specular water contribution and a water ambient,
as described below. Python special form-factor callbacks, surface-normal tilts,
changed projected areas, and in-plane strain transforms are rejected explicitly.

At a specular point, the kernel subtracts the Fourier amplitude of each
record's share of the same piecewise-constant :math:`\delta+i\beta` reference
used by the electric-field solver.  Finite layers use a stable finite-slab
integral. A periodic substrate sums those same slab integrals over all repeats
with the bulk multiplier. A homogeneous substrate uses its half-space integral.  This planar
reference amplitude is exactly zero for non-specular points; no near-specular
interpolation is applied.

The optional empirical ``bulk_attenuation`` exponent defaults to zero because
the complex DWBA wavevectors already contain physical absorption.  A nonzero
value remains available for kinematical comparisons and is applied
continuously within the top cell and between repeats.  At zero attenuation an
exact Bragg pole is rejected.  ``CTRutil.set_atten_from_dwba`` estimates the
corresponding scalar kinematical attenuation at a fixed incidence angle;
``CTRutil.attenuation_from_dwba`` supplies its broadcast diagnostic form.

Returned quantities and the prefactor
-------------------------------------

``DWBAResult`` returns one matrix element; every other amplitude is derived
from it by a single prefactor.  Writing :math:`\mathbf{h}` for the rod, the matrix
element :math:`F_{\mathbf{h}}` is converted into a dimensionless reflection
coefficient by

.. math::

   r_{\mathbf{h}}=
   \frac{2\pi i r_e}{A_{\mathrm{ref}}\,\kappa_f}\,F_{\mathbf{h}},
   \qquad
   \kappa_f=k_0 n_{\mathrm{ambient}}\sin\alpha_f,

with :math:`r_e` the classical electron radius and :math:`\kappa_f` the
**exit** normal wavevector in the incident medium, which off specular differs
from the incident one. It is complex for absorbing water and reduces to the
positive vacuum wavevector for a dry sample. The design note
``doc/design/DWBA/dwba_bulk_specular_math.tex`` writes the same relation as its
Eq. (1.33) with a minus sign because it uses the negative-root convention
:math:`k_{z,0,f}=-\kappa_f`.  The two are identical.

:math:`r_{\mathbf{h}}` is a ratio of field **amplitudes**, normalized to the
exit wave.  It is not itself a reflectivity: off specular the flux
reflectivity carries the additional factor
:math:`\mathrm{Re}\,\kappa_f/\mathrm{Re}\,\kappa_i` described under
``reflectivity`` below.

The classical electron radius therefore enters **once**, inside this
prefactor.  The separate convention, in which a bare matrix element becomes a
cross-section kernel through :math:`r_e^2|F_{\mathbf{h}}|^2`, applies to
``F_h`` and not to any reflection coefficient; the two must never be mixed.

Only ``F_h``, ``unperturbed_amplitude``, and the per-record arrays inside
``contributions`` are stored.  The native kernel computes exactly two arrays
per generated record — the atomic and the planar-reference amplitude — and
those, together with the Fresnel :math:`r_0` the field solver already
produced, are the only independent quantities.  Everything else below is
derived arithmetic evaluated on access, which costs microseconds and avoids
retaining redundant arrays during a fit.  The chain ``F_h`` →
``scattered_amplitude`` → ``total_amplitude`` → ``F_effective`` means these
members are not independent.

``F_h``
   *Stored.*  The coherent DWBA contrast matrix element
   :math:`F_{\mathbf{h}}`.  At the specular rod it already contains the
   constant :math:`\delta_m+i\beta_m` slab terms; on every genuine CTR it
   cannot, because the laterally uniform optical reference has no Fourier
   component there.
``F_atomic`` and ``F_reference``
   *Derived.*  The coherent sums of the actual atomic amplitude and the planar
   optical-reference amplitude.  ``F_reference`` is **positive** and
   enters by subtraction, ``F_h == F_atomic - F_reference``; the design note
   writes the same physics as one Fourier coefficient whose contrast
   :math:`\Delta\rho_f` already carries :math:`-\overline{\rho}_{f,m}`.  It is
   identically zero on every non-specular point, where all records share one
   zero array rather than each holding its own.
``contributions``
   *Stored.*  An ordered tuple of immutable ``DWBAContribution`` records: bulk
   first, followed by components in crystal order and their generated cells in
   model order.  Each record identifies its component, generated-record index
   and role, optional structural layer, and exposes read-only ``F_atomic`` and
   ``F_reference`` amplitudes plus the derived ``F_h``.  Roles are ``bulk``,
   ``unit_cell_layer``, ``film_layer``, ``interface_top``,
   ``interface_bottom``, ``surface_termination``, ``covered_film``, and
   ``sharp_film_correction``, and ``water``.
``unperturbed_amplitude``
   *Stored.*  The Fresnel reference amplitude :math:`r_0` for specular points and zero
   for non-specular points.
``scattered_amplitude``
   *Derived.*  The dimensionless scattered amplitude :math:`r_{\mathbf{h}}`, i.e. the prefactor
   above applied to ``F_h``.
``total_amplitude``
   *Derived.*  :math:`r=r_0+r_{\mathbf{h}}`, that is
   ``unperturbed_amplitude + scattered_amplitude``.
``F_effective``
   *Derived.*  ``total_amplitude`` with the prefactor inverted,

   .. math::

      F_{\mathrm{eff}}=
      \frac{A_{\mathrm{ref}}\,\kappa_f}{2\pi i r_e}\,\left(r_0+r_{\mathbf{h}}\right),

   i.e. the structure factor a kinematic analysis would infer from this
   reflectivity.  Use it to compare a DWBA model against kinematically reduced
   data.  Note it is a *DWBA* output, not the kinematical model's own
   structure factor; that is ``SXRDCrystal.F``, which the diagnostics notebook
   writes :math:`F_{\mathrm{kin}}`.  The two are compared with each other, not
   interchangeable.

   It is **not** linear in the model electron density, because
   :math:`r_0` is zeroth order and exact in the reference to all orders, so it
   is not the DWBA structure factor of the sample either; that is ``F_h``.  It
   vanishes as :math:`\alpha_f\to0` and is meaningful only well above the
   critical angle, and off specular it degenerates to ``F_h``.  Its
   justification is the large-:math:`Q_z` limit, where
   :math:`r_0\to4\pi r_e\overline{\rho}_f/Q_z^2` and it tends to
   :math:`F_{\mathbf{h}}+A_{\mathrm{ref}}\overline{\rho}_f/(iQ_z)`,
   the full kinematic structure factor of the actual density.
``field_intensity``
   *Derived.*  The squared field amplitude :math:`|r|^2=|r_0+r_{\mathbf{h}}|^2`,
   with no flux factor.  This is the quantity that ``amplitude_prefactor``
   converts into an effective :math:`|F|^2`; off specular it is **not** a
   reflectivity.
``flux_factor``
   *Derived.*  :math:`\mathrm{Re}\,\kappa_f/\mathrm{Re}\,\kappa_i`, with both
   normal wavevectors :math:`\kappa=k_0 n_{\mathrm{ambient}}\sin\alpha` in the
   incident medium.  It is exactly one on specular points.
``reflectivity``
   *Derived.*  The flux reflectivity

   .. math::

      R=|r_0+r_{\mathbf{h}}|^2\,
        \frac{\mathrm{Re}\,\kappa_f}{\mathrm{Re}\,\kappa_i},

   the fraction of the incident photon flux scattered into the rod, i.e. the
   conventional X-ray reflectivity on every rod.  The factor is the ratio of
   the normal energy flux of the outgoing and incident plane waves through the
   same sample area: the incident footprint grows as :math:`1/\sin\alpha_i`,
   and the exit beam leaving it has the cross-section :math:`\sin\alpha_f`.
   For a dry sample, :math:`R` of the scattered amplitude alone is Vlieg (1997)
   equation (63) with :math:`P_r=1`,

   .. math::

      |r_{\mathbf{h}}|^2\,\frac{\kappa_f}{\kappa_i}
      =\frac{r_e^2\lambda^2}{A_{\mathrm{ref}}^2\sin\alpha_i\sin\alpha_f}
       \,|F_{\mathbf{h}}|^2 ,

   the same relation :doc:`ctr_structure_factors` uses to convert between
   reflectivity and structure-factor data.  :math:`R` is symmetric in the two
   angles; ``field_intensity`` is not.

   This is the primary intensity observable.  On the specular rod at small angles it is
   *exact* up to the first-order truncation in the contrast: the problem is
   genuinely one-dimensional there, so the scalar reduction involves no
   approximation and the ``s`` and ``p`` channels become degenerate, while
   :math:`r_0` carries the exact Fresnel and refraction response of the
   prepared reference to all orders.  The residual error is therefore second
   order in the density contrast and shrinks as the angle decreases; below the
   critical angle the exact reflectivity is unity and this expression
   reproduces it.  A reference whose density is wrong by ten percent gives a
   relative error near :math:`10^{-4}` at one tenth of the critical angle,
   rising to a few percent near :math:`\alpha_c`, and falling quadratically as
   the contrast error is reduced.  Squaring the amplitude rather than expanding
   it also keeps the result non-negative.  ``reflectivity`` and
   ``field_intensity`` require a semi-infinite result.

Quantities that are one expression away are deliberately not provided, so that
there is exactly one way to spell each of them:

.. code-block:: python

   abs(result.F_h) ** 2                      # squared structure factor
   abs(result.scattered_amplitude) ** 2      # squared scattered amplitude
   r_e**2 * abs(result.F_h) ** 2             # cross-section kernel per cell,
                                             # not integrated over acceptance,
                                             # footprint, coherence, resolution,
                                             # flux, exposure, or efficiency

   # strictly linearised reflectivity, a regime diagnostic: a large difference
   # from result.reflectivity means |r_h| is not small against |r_0|, so the
   # first-order treatment is being pushed.  It can go negative for that reason.
   (abs(result.unperturbed_amplitude) ** 2
    + 2.0 * np.real(np.conj(result.unperturbed_amplitude)
                    * result.scattered_amplitude))

``crystal.dwba.reflectivity(..., polarization="unpolarized")`` evaluates the
``s`` and ``p`` channels independently and averages their reflectivities
incoherently.  The default ``bulk_mode="semi_infinite"`` performs the physical
atom-minus-reference calculation and includes the unperturbed specular
reflection.  Diagnostic ``bulk_mode="unit_cell"`` instead evaluates exactly
one bulk repeat plus every finite generated record, sets every
``F_reference`` to zero, and omits the unperturbed reflection.  Experimental
acceptance integration remains a separate operation.

.. _dwba-fitting:

Fitting measured CTRs with DWBA
-------------------------------

``CTROptimizer`` can evaluate the live DWBA model instead of the default
kinematical structure factor. The switch is explicit and runtime-only:

.. code-block:: python

   from orgui.datautils.xrayutils import CTRopt

   fit = CTRopt.CTROptimizer(
       crystal,
       measured_ctrs,
       scale_policy={"F": "scaled", "R": "fixed"},
   )
   fit.set_dwba()
   fit.prepareFit()

   prediction = fit.flat_prediction()
   normalized_residual = fit.weighted_residues()

Configure the crystal's energy, lattice, reference transform, and DWBA
orientation before constructing the optimizer: the optimizer owns deep copies
of both the crystal and the measurements. Each measured CTR must carry a
:class:`~orgui.datautils.xrayutils.CTRplotutil.MeasurementReduction` with a
non-``None``
:class:`~orgui.datautils.xrayutils.CTRplotutil.PolarizationReduction`.
The incident ``s_fraction`` and outgoing analyser setting select only the
required one, two, or four polarization channels; their intensities are
summed incoherently.

The prediction remains in each dataset's stored quantity. If
:math:`R_{\mathrm{res}}` is the direct or resolution-broadened flux
reflectivity (``DWBAResult.reflectivity``), :math:`I_{\mathrm{res}}` the
corresponding field intensity (``DWBAResult.field_intensity``), :math:`c` is
``DWBAResult.amplitude_prefactor`` at the central geometry, and :math:`P` is
the conventional polarization factor stored for F data, then

.. math::

   \widehat R = R_{\mathrm{res}}, \qquad
   \widehat F = \frac{\sqrt{I_{\mathrm{res}}/P}}{|c|}.

The two differ only off specular, by the flux factor
:math:`\sin\alpha_f/\sin\alpha_i` in a transparent ambient, so stored R on a
non-specular rod must be the absolutely or relatively scaled flux
reflectivity, as produced by
:func:`orgui.datautils.xrayutils.corrections.measurement.reflectivity_from_structure_factor`.
``P=None`` means :math:`P=1`. Corrected reflectivity data cannot carry P:
stored R is compared directly with :math:`\widehat R`. The optimizer never
converts measured values or uncertainties between F and R. Signed and zero
observations are therefore retained, while uncertainties must be finite and
strictly positive. Analytical ``fixed``, ``scaled``, and ``global`` policies
are applied to the prediction only; see :doc:`ctr_structure_factors` for the
common fitting-result and grouping contract.

Geometry is measurement-owned. Without resolution, and for convolution on the
measured L grid, point-aligned six-circle records in radians are sufficient.
Alternatively attach a z-mode scan rule before constructing the optimizer:

.. code-block:: python

   from orgui.datautils.xrayutils.CTRplotutil import CTRScanGeometry

   for rod in measured_ctrs:
       rod.scan_geometry = CTRScanGeometry(
           fixed="in", angle=np.deg2rad(0.3), mirrorx=False
       )

Fixed-width quadrature sampling requires this rule because displaced L points
need new physical angles. If both records and a rule are present, the rule must
reproduce the measured central physical geometry and scattering branch.
Every record is checked against its H, K, and L coordinates; periodic rotations
such as an omega shift by :math:`2\pi` remain equivalent. The existing
``chi=phi=0`` limitation of the measured-angle DWBA path still applies.

Resolution always averages intensity before the F/R representation is
formed: the flux reflectivity for R data, the field intensity for F data, each
evaluated at the sampled geometry. Measured-grid ``calculation="convolve"`` and fixed-width
``calculation="sample"`` are supported. Fitting widths with regenerated
sampling grids is not; use fitted-width convolution instead. Details and code
are in :doc:`ctr_resolution`.

Fitting uses physical ``bulk_mode="semi_infinite"``. A fixed nonnegative
empirical exponent can be supplied with
``fit.set_dwba(bulk_attenuation=value)`` for controlled kinematical
comparisons. ``get_dwba()`` returns both current settings. One outer
``DWBAState.batch()`` is used for every objective evaluation, sharing the live
atomic snapshot and atom packing across rods and requested polarization
channels. Persistent preparation and field reuse remains owned by
``DWBAState``.

``CTROptAngleCorrection`` deliberately rejects ``set_dwba`` because the
meaning of its empirical angle correction for mixed F/R DWBA predictions is
not defined. Nonzero chi/phi and the other core geometry limitations listed
above remain unsupported.

.. _dwba-height-domains:

Partially incoherent terrace heights
--------------------------------------------------

Keep the fitted surface and its native Poisson or Skellam probabilities when
switching to DWBA::

    from orgui.datautils.xrayutils.CTRincoherent import SurfaceHeightDomains

    model = SurfaceHeightDomains(
        crystal, surface="surface", incoherent_fraction=0.205,
        optical_reference="shared",
    )
    model.validate(forward_model="dwba")
    crystal.dwba.set_ctr_geometry(alpha_i=0.003)  # radians
    channel = model.dwba.evaluate(h, k, l)        # reference-cell r.l.u.
    intensity = model.dwba.polarization_reflectivity(
        h, k, l, s_fraction=0.6, outgoing="unanalysed",
    )
    fit = CTROptimizer(model, ctrs)
    fit.set_dwba()

Every terrace state includes the semi-infinite substrate, all films, the
surface termination and signed film replacement. Their amplitudes interfere
within each state. Coherent motif rows retain their amplitude weights.
Named incoherent orientations act on the selected material at fixed incident
and exit geometry. Within each orientation the height model combines the
coherent and incoherent terrace intensities according to its incoherent
fraction. The final field intensity is the population-weighted sum across
orientations. Incident and analysed exit polarization channels are then
summed in intensity. The result exposes ``reflectivity``, ``field_intensity``,
``flux_factor`` and ``amplitude_prefactor``, with the same meaning and units as
the coherent API, but has no mixed complex amplitude. States are mixed as
field intensities; ``reflectivity`` applies the common flux factor afterwards. The ``evaluate_from_glancing`` and
``evaluate_from_vlieg`` variants accept angles in radians.

Two optical-reference policies describe different physical assumptions:

* ``shared`` (default) propagates all states through the native coherent
  crystal's averaged optical profile. Each state's atomic and disordered
  planar density is evaluated on those fields, and the common planar
  reference is subtracted once. When state-dependent planar density is needed,
  one common grid subdivides the reference slabs at all state boundaries
  without changing their refractive indices. At zero incoherent
  fraction this returns the existing coherent DWBA intensity exactly,
  including its historical finite-support convention.
* ``state_specific`` treats each terrace as its own stratified optical medium.
  Each state receives its own Fresnel term and incident/exit fields. Before
  coherent averaging, the amplitudes are translated to the averaged
  reference's ambient phase origin. Its coherent endpoint is
  :math:`|\sum_n p_n r_n|^2`; it generally differs from DWBA on the averaged
  optical profile because the field solution is nonlinear in density.

For both policies the fully incoherent endpoint is
:math:`\sum_n p_n |r_n|^2`, and intermediate fractions interpolate between
the two intensity endpoints. ``coherent_intensity`` and
``incoherent_intensity`` expose those endpoints as field intensities; the
latter is ``None`` on
the shared, zero-fraction fast path. Native retained terrace probabilities
are normalized once using the same ``exact_layer_count`` and tail policy as
kinematic height domains. A single height reproduces native coherent DWBA
under either policy. For a Born comparison, match the polarization vector
contractions and pass the kinematic empirical attenuation explicitly as
``bulk_attenuation``; the DWBA default remains zero.

Resolution convolution and sampling act on the mixed intensity (flux
reflectivity for R data, field intensity for F data), before
polarization-reduction factors, the central-point amplitude prefactor, and
the square root used for structure-factor data. Independent components above
the target stay at their mean stacked positions, as in the kinematic wrapper;
water attached to the target follows its terrace. Shared fields currently
require a layered optical reference; continuous water references require
``state_specific``. Native DWBA geometry and polarization restrictions still
apply.

``optical_reference`` is included in ``to_config()`` and restored by the public
incoherent-model factory; older configurations default to ``shared``. Shared
fields for fully crystalline dry models evaluate a basis of Film-layer and
termination corrections in one additional native call per channel. Prefix
sums construct all complete terrace amplitudes, reusing the coherent
substrate and common Film contributions. Fixed partial crystallinity also
uses this basis off specular, where planar reference terms vanish.

Other shared-field cases solve a single common optical grid and retain each
state's packed records. State-specific references retain separate fields.
Both paths reuse terrace preparations across channels and rods inside an
evaluation batch; the optimizer opens one batch per objective evaluation.
Scripts evaluating several rods can do the same::

    with model.dwba.batch():
        intensities = [model.dwba.polarization_reflectivity(
            h, k, l, s_fraction=0.6, outgoing="unanalysed",
        ) for h, k, l in rods]

All terrace snapshots are released at batch exit, including after exceptions.
Standalone calls automatically open a batch, so geometry, domain, roughness,
order and optical changes are read on the next call. Models must not be
changed inside a ``model.dwba.batch()`` scope. Native field-cache controls
remain on ``crystal.dwba``. State-specific evaluation and state-dependent
crystallinity still require more work than the shared correction basis.

The native layered kernel also reuses lateral atomic sums within each call.
Atoms share a sum only when their output record, depth, optical medium and
scattering parameters agree exactly. All signed domain weights remain in the
sum; distinct optical interfaces and terrace probabilities remain intact.
This reduces repeated phase evaluation for both optical policies and for new
fit proposals. Regrouping the atomic sum can change floating-point rounding;
it does not change the optical approximation or the intensity-mixing order.
Private terrace field caches are cleared at batch exit so reference cycles
cannot retain these large tables until a later garbage-collection pass.

Within a batch, identical unit-cell optical profiles are also shared across
terraces. Each terrace still assembles its own optical discontinuities and
reference shares. Small state-specific scan blocks can reuse finite-film sums
across exit polarizations and bulk attenuation controls; their optical coefficients,
substrate contribution and reference subtraction are evaluated separately.
For example, both damping controls can share work through the existing API::

    with model.dwba.batch():
        physical = model.dwba.polarization_reflectivity(
            h, k, l, outgoing="unanalysed", bulk_attenuation=0.0)
        diagnostic = model.dwba.polarization_reflectivity(
            h, k, l, outgoing="unanalysed", bulk_attenuation=0.005)

Finite-sum retention is limited to one small scan block per state (at most
128 points and 1 MiB of retained native storage). Larger requests use the
complete uncached kernel; the limit never reduces the evaluated points or
atomic support. Explicit batches also retain up to four assembled field
requests per state. Standalone ``evaluate`` calls avoid these extra retained
tables, while still sharing profile construction across terraces. All this
additional storage is released at the outermost batch exit, including after
exceptions. No new fit-parameter cache survives into the next batch.
The shared-field correction basis keeps its existing complete-amplitude reuse
without these extra native or assembled-field caches.

Comparing a DWBA rod with a kinematical rod
--------------------------------------------

The :doc:`RuO2/TiO2 DWBA diagnostics tutorial
<dwba/dwba_diagnostics>` works through the refractive-index split,
specular Fresnel-plus-contrast amplitude, critical edge, extended specular
rod, and fixed-incidence non-specular rods for flat and rough film models.
Its executed plots compare each DWBA observable with the corresponding
kinematical curve. A short :math:`00L` crystallinity sweep also shows the
reflectivity through :math:`L=3` with a fixed optical profile.

``DWBAResult.F_h`` and ``SXRDCrystal.F`` are both amplitudes in
electrons per reference lateral cell, and off specular they are directly
comparable.  (Use ``F_effective`` instead when comparing on the specular rod,
where ``F_h`` alone omits the unperturbed Fresnel amplitude.)  They are not identical even in the weak-scattering limit, and
four separate terms account for the difference.  Three are physics and one is
a difference of convention, so a comparison that does not separate them can be
read the wrong way round.

Polarization
   The DWBA matrix element contains the bilinear polarization contraction; for
   ``"s"`` this is :math:`P_{ss}=\cos\varphi`, available as
   ``PreparedCTR.cos_azimuth``.  ``SXRDCrystal.F`` is a bare structure factor
   with no polarization factor, so the DWBA amplitude is smaller by
   :math:`\cos\varphi`.  For an in-plane scattering angle of
   :math:`12^\circ` this is a two percent effect.

Optical field amplitude
   Every record is weighted by :math:`A_i^{\sigma_i}A_f^{\sigma_f}` of the
   medium that contains it, not of the ambient.  A film that is denser than
   its substrate has its own, larger critical angle, and an incidence angle
   chosen as a safe multiple of the *substrate* critical angle can still sit on
   the flank of the *film* resonance.  Inspect ``field_i.n`` for the
   per-medium :math:`\delta` and ``field_i.A_plus`` and ``field_i.A_minus``
   for the branch amplitudes actually used.

Bulk truncation
   The kinematical bulk series is damped by the empirical scalar
   ``SXRDCrystal.atten``; the DWBA series is damped by
   :math:`\mathrm{Im}\,k_z`.  Off Bragg this changes the bulk term by a small
   percentage, which is invisible while the bulk term dominates the rod.  It
   is not invisible where the bulk term and a surface correction nearly
   cancel: a rough or partly dissolved surface has such near-cancellations
   between its Bragg poles, and there a one percent change of the bulk term
   can be the size of the whole remaining amplitude.  Match the two
   prescriptions with ``CTRutil.attenuation_from_dwba`` before comparing.

Refraction
   The internal normal wavevectors are smaller than the vacuum ones, so a DWBA
   feature sits at slightly larger nominal :math:`l`.  The shift is a fixed
   small number in r.l.u. and is negligible on a smooth part of a rod.  It
   dominates at any sharp feature, because :math:`|\mathrm{d}F/\mathrm{d}l|`
   is then large compared with :math:`|F|`.  The shift is medium dependent:
   a bulk Bragg pole follows the substrate :math:`\delta`, while the film-
   dominated rod between the poles follows the film :math:`\delta`.

``examples/CTR/RuO2_TiO2_nonspecular_DWBA.ipynb`` works this decomposition
through for the RuO2/TiO2 Poisson dissolution family on the ``(0, 1, L)``,
``(1, 1, L)``, and ``(2, 0, L)`` rods, and shows that once the four terms are
accounted for, the corrected kinematical rod converges onto the DWBA rod in the
Born limit.

DWBA diagnostics tutorial
-------------------------

The executed tutorial below works through the refractive-index decomposition,
specular reflectivity, and non-specular CTRs for flat and rough RuO2/TiO2 film
systems. Its rendered plots include the corresponding kinematical curves.

.. toctree::
   :maxdepth: 1

   dwba/dwba_diagnostics

Kinematical attenuation and valid L range
-----------------------------------------

The attenuation tutorial uses a RuO2/TiO2 model with both surface and
interfacial roughness set to zero. It answers how to set the empirical
kinematical `atten` exponent from the DWBA wavevectors and how to derive
a defensible minimum exit angle and minimum :math:`L` for a
fixed-incidence rod.

.. toctree::
   :maxdepth: 1

   dwba/kinematic_attenuation

Water ambient and analytic perturbations
----------------------------------------

A standalone ``WaterModel`` or ``surface.attach_water(water)`` supplies the
semi-infinite incident medium. The upper index is the model's exact bulk-water
index; there is no vacuum cap. One water component is supported, with a positive
weight and identity outer domain. Direct coherent water scattering is specular;
its optical field also changes every non-specular solid amplitude.

Use ``prepare_from_glancing`` with angles in water, or the configured HKL rod
geometry. The latter maps physical momentum transfer using the real part of the
ambient index. The wave solver conserves the complex tangential wavevector
:math:`k_\parallel=k_0 n_w\cos\alpha_w`. ``prepare_from_vlieg`` rejects wet
models unless ``angles_in_ambient=True`` explicitly identifies local angles;
entrance-interface propagation cannot be inferred from external angles alone.
Fitting from ``CTRScanGeometry`` without measured angle records generates local
angles automatically. Measured external records still require cell optics.
Reflectivity is the local normal-flux ratio,
:math:`|r|^2\,\mathrm{Re}\,\kappa_f/\mathrm{Re}\,\kappa_i`, at a finite
reference plane in water. Cell windows, remote air/water refraction and
macroscopic absorption paths must be applied separately. In absorbing incident
media this local ratio is not a globally conserved reflected-flux fraction.

``WaterModel`` has two physical families, ``step`` and ``layered``.
By default, smooth optical references use slab propagation. The sharp and
tanh references treat molecular excess as a separate perturbation. With ``crystal.dwba.profile.water_solver = "native"``,
``optical_reference="sharp"`` uses Fresnel interfaces;
``"tanh"`` uses analytic Epstein interface amplitudes for s polarization.
Both are available for either water family. Adsorption and molecular layering
do not create optical slabs, sampling grids, or integration panels.

All lengths below are in Angstrom and :math:`q` is in inverse Angstrom.
With :math:`f(q)=f_O(q)+2f_H(q)` and molecular number density
:math:`\rho_w`, the physical water transforms per lateral area are

.. math::

   W_{\rm step}(q)=f(q)e^{iqz_0-\sigma_0^2q^2/2}
       \left(\frac{i\rho_w}{q}+\Gamma e^{iq\Delta z_a}\right),

   W_{\rm layered}(q)=\rho_w d f(q)e^{iqz_0-\sigma_0^2q^2/2}
       \left[A_0-1+\frac{1}{1-\exp(iqd-\sigma_b^2q^2/2)}\right].

Here :math:`\Gamma=A_0/A_{\rm cell}` for step adsorption; layered
:math:`A_0` is the relative first-layer weight. The second expression is
the infinite damped Hosemann paracrystal sum. Smaller :math:`\sigma_b`
does not increase its computational cost. A homogeneous ambient requires
:math:`\sigma_b>0`.

The reference transform is

.. math::

   W_0(q)=\frac{i\rho_w f(0)}{q}e^{iqz_G}B(q),\qquad
   B_{\rm sharp}=1,\quad
   B_{\tanh}=\frac{\sqrt{3}\sigma_0q}{\sinh(\sqrt{3}\sigma_0q)}.

Equimolar reference positions conserve integrated density:

.. math::

   z_G^{\rm step}=z_0-\Gamma/\rho_w,\qquad
   z_G^{\rm layered}=z_0+d(1/2-A_0)-\sigma_b^2/(2d).

The code evaluates :math:`D=W-W_0` using ``expm1`` and small-q series.
The separate divergent half-spaces are never subtracted numerically;
:math:`D(0)=0` at the equimolar plane, including the opposite-branch DWBA
channels. Frozen references retain the finite excess when live parameters
move the equimolar plane.

For each terrace and each of the four incident/exit plane-wave channels,

.. math::

   F_{\rm water}^{\rm DWBA}=A_{\rm ref}\sum_j p_j
      \sum_{\mu,\nu=\pm1}C_{j,\mu\nu}
      D_j[-(\mu k_{z,i}+\nu k_{z,f})].

:math:`C` includes the local field coefficients, reference-plane phases,
and polarization contraction. Each terrace uses the constant optical
wavevectors on the water side of its frozen onset, extending them through
the localized perturbation, as for an atomic form factor in its host medium.
This declared **local constant-medium DWBA approximation** collapses the
whole water stack to one expression per channel; it does not integrate
the perturbation through varying internal fields. On rough surfaces the
finite coherent terrace sum remains, just as for the solid. Water is laterally
uniform and contributes directly only to specular rods.

The tanh interface coefficients are exact for an isolated s-polarized
Epstein transition in :math:`\varepsilon=n^2`, with
:math:`w=\sqrt{12}\sigma_0/\pi`. Scattering-matrix composition uses these
coefficients at the physical interfaces, separated by constant media.
It is an effective-interface construction, not an exact Maxwell solution
for overlapping smooth transitions. The plotted onset envelope uses the
existing first-order density-to-index convention. In particular, it must
not be interpreted as a globally continuous profile solved by this fast path.
The solid still uses the native DWBA kernel.

Analytic tanh supports **s polarization**. It raises for p instead of
silently invoking an ODE; sharp interfaces support both s and p. For
explicit numerical confirmation of step models, choose
``optical_reference="erf"``. That separate path solves the full physical
erf/adsorption profile with Maxwell integration and continuous DWBA matrix
elements. It preserves the same physical density and form factors, but also
tests the constant-medium approximation, so agreement is not guaranteed.
Its integration tolerances are independent of any plotting grid.

The ``water`` contribution's ``F_atomic`` diagnostic is a finite reference
baseline plus contrast; ``F_h = F_atomic - F_reference`` is the physical
perturbation. Water is not scaled by solid crystallinity. Live water widths,
coverage, and molecular parameters need no quadrature cache. Changes to
ambient density or terrace placements require a fresh preparation.

To reproduce the four-case notebook's timings on both rough and flat surfaces,
run from the repository root::

   python -m examples.CTR.benchmark_water_DWBA --output tmp/water_profile --include-erf --profile

The benchmark separates preparation, first evaluation, repeated evaluation,
and fit-like changes to solid and water parameters. It writes timings,
complex-amplitude snapshots and independent cProfile reports. The 01L and
11L rows follow 00L on the same model and can reuse optical fields; only
the first 00L row per model starts with empty caches. Frozen-optics timings
are distinguished from automatic re-preparation after changing water.

The executed example compares dry, terrace tanh, terrace erf, and layered water
on :math:`00L`, :math:`01L`, and :math:`11L` through :math:`L=3`, reports
first/reused timings and tightens the erf field tolerance. Layered water uses
different physical density parameters and a sharp equimolar reference; it is
not an alternative exact optical solver for the same smooth profile.
A dense critical-region zoom marks nominal substrate critical angles in water
and vacuum, with a secondary :math:`L` axis for the wet models. Depth panels
also show the atomistic index, the actual prepared reference, and their signed
complex difference :math:`\Delta n=n-n_0` for tanh and erf.
Set ``include_confirmation=False`` to omit erf, or ``include_layered=False``
to omit molecular layering. The sharp/tanh fitting paths use analytic
amplitudes throughout; erf is
the slower, explicit confirmation calculation. Reuse a prepared reference
where the fit's frozen-optics approximation is appropriate.

Water follows each physical terrace. The plotted reference envelope adds
the water onset to the solid slab density, so overlap can produce a ramp
before a solid boundary; an onset parameter alone is not a complementary
solid-to-water replacement profile. Numerical erf confirmation tests the
declared physical model, not its suitability for a particular interface.

The companion layered-water example varies only cumulative broadening
``sigma_bar`` from 1.4 to 0.40 Angstrom at fixed spacing and first-layer width.
It shows intrinsic and terrace-averaged density, local 00L reflectivity,
and full coherent DWBA 00L, 01L and 11L curves through L=3. A separate
kinematic water-only panel displays the complete water density's Fourier
signal, including terrace averaging. Its 2.8 Angstrom spacing is motivated by hydration
layer measurements on mica, cited in the notebook, and is not presented as
a measured RuO2 spacing. Decreasing broadening retains layering farther into
the liquid; all cases still approach homogeneous bulk water.

The four-case water comparison keeps the solid fixed and compares dry,
step, step plus one adsorbed monolayer, and layered water. It defines one
monolayer explicitly as one molecule per reference surface cell, verifies
the integrated excess, and shows densities, full 00L/01L/11L DWBA curves,
and the separate kinematic water signal.
It repeats the four cases on an atomically flat surface at the same mean
film thickness, then compares terrace attenuation and the full wet/dry
intensity ratios for rough and flat surfaces.

.. toctree::
   :maxdepth: 1

   dwba/water_dwba
   dwba/layered_water_damping
   dwba/water_model_comparison

API reference
-------------

.. autoclass:: orgui.datautils.xrayutils.CTRdwba.DWBAContribution
   :members:
   :member-order: bysource

.. autoclass:: orgui.datautils.xrayutils.CTRdwba.DWBAResult
   :members:
   :member-order: bysource

.. autoclass:: orgui.datautils.xrayutils.CTRdwba.DWBAState
   :members: set_orientation, set_ctr_geometry, prepare, prepare_from_glancing, prepare_from_vlieg, evaluate, evaluate_prepared, evaluate_from_glancing, evaluate_from_vlieg, reflectivity, set_field_cache_capacity, cache_info, clear_cache
   :member-order: bysource

.. automethod:: orgui.datautils.xrayutils.CTRopt.CTROptimizer.set_dwba

.. automethod:: orgui.datautils.xrayutils.CTRopt.CTROptimizer.get_dwba

Finite-film dissolution ensembles
-------------------------------------

``SurfaceHeightDomains.dwba`` on a surface with ``FiniteFilmBoundary``
evaluates complete native atomic states, including
the protected bulk, all surviving mixed-interface populations and the selected
exposed termination. It supports the usual geometry and polarization entry
points. ``optical_reference="state_specific"`` recomputes each state's native
optical medium; ``"shared"`` uses the native averaged material profile and a
common slab grid. These are different physical optical approximations, not
interchangeable numerical settings.

Amplitudes are transformed to a common ambient phase origin before mixing.
For incoherent fraction kappa, the result is
``(1-kappa)*abs(sum(p*A))**2 + kappa*sum(p*abs(A)**2)``. The shared-policy
coherent endpoint equals ``crystal.dwba.evaluate(...)``. Both use the same
all-state union optical grid, including boundaries introduced by exposed bulk.
Native coherent kinematics do not construct optical grids or solve wavefields.
Bare-bulk states on
shared multilayer fields use the complete multilayer kernel, even though their
atomic model contains only one record.

Each standalone call snapshots the current structure and parent distribution.
``with model.dwba.batch():`` reuses a snapshot across rods and channels; do not
mutate parameters inside that context. Unsupported dissolution configurations
raise explicitly. See :doc:`ctr_structure_factors` for material ownership,
exhaustion, numerical tail certificates and the frozen-interface closure.

Optical-profile coalescing retains the existing origin-based merge groups and
0.6 Angstrom tolerance. Within each group, its coordinate is the lowest origin
with a nonzero optical contribution. Tagged assembly checks individual signed
reference shares, including areal inventory, before cancellation. Exactly zero
interface subtraction records therefore cannot select the coordinate of a
nonempty group. Arbitrarily small nonzero tails still count; a wholly empty
group retains its lowest coordinate so empty physical regions are preserved.
The public ``combine_profiles`` API applies the same rule to delta/beta inputs.

This corrects the reproduced interface-support displacement in ordinary native
DWBA and both dissolution optical-reference policies. Run
``python -m benchmarks.audit_dissolution_dwba_partition --diagnose-zero-anchors``
to compare the correction with a temporary reproduction of the old coordinate
rule. The regression verifies this fixture, not arbitrary material repartition:
group membership still depends on input origins, and nonzero material tails
still affect optics. Keep the interface representation explicit and verify
optical-profile and observable convergence before a DWBA refit.

Refining the crystal's optical profile with XRR
-----------------------------------------------

A high-angle CTR fit supplies the crystalline contribution to the planar
optics. Register additional density on ``crystal.dwba.profile``. Ordinary
XRR and DWBA then use the same edited propagation slabs for each physical
state. DWBA also evaluates the crystalline scattering and any localized
molecular-water contrast. Supply a CTRCollection of specular reflectivities
with uncertainties in the same units, polarization metadata and measured
angles or an equal-angle scan rule. Absolute reflectivity is the default.
For relative intensities, pass the same ``scale_policy`` to validation and
fitting. Use ``{"R": "scaled"}`` for an independent multiplier per rod or
``{"R": "global"}`` when the rods share a normalization.

.. code-block:: python

   from copy import deepcopy
   from scipy.optimize import least_squares
   from orgui.datautils.xrayutils.CTRopt import CTROptimizer

   crystal = deepcopy(ctr_fit.xtal)
   crystal.clearParameters()  # keep the fitted structure fixed for optical-only trials
   profile = crystal.dwba.profile
   profile.slab_size = 0.25  # Å, shared by water and fitted material
   scale_policy = {"R": "fixed"}  # use "scaled" for relative intensities
   check = profile.validate_dwba(specular_measurements, sigma_limit=0.25,
                                 scale_policy=scale_policy)
   low_l = check.selected_measurements()
   if not low_l:
       raise ValueError("No measured low-L interval passes the optical error budget")

   film = profile.augment_film("RuO2", density_gain=0.05, extension=4.0,
                               extension_roughness=1.0)
   film.addFitParameter("density_gain", limits=(0, 0.30))
   film.addFitParameter("extension", limits=(0, 20))
   fit = CTROptimizer(crystal, low_l, calculation="xrr", scale_policy=scale_policy)
   fit.prepareFit()
   result = least_squares(fit.weighted_residues, fit.get_parameters(),
                          bounds=fit.get_bounds())
   fit.set_parameters(result.x)
   fitted = fit.model
   final_check = fitted.dwba.profile.validate_dwba(
       specular_measurements, sigma_limit=0.25, scale_policy=scale_policy)
   fitted.toFile("fitted.xtal", fit_settings=True)

The optimizer works on a copy of the input crystal. Use the fitted crystal
directly for ``fitted.specular_reflectivity(alpha)`` or
``fitted.dwba.reflectivity(h, k, l)``. The latter takes reference-cell
reciprocal lattice coordinates and uses the configured beam geometry.
The crystal file stores the current optical edits. Restore the bounds,
relative-parameter bases and uncertainties from its HDF5 fit companion
with ``SXRDCrystal.fromFile("fitted.xtal", fit_settings=True)``.

During optical-only trials the optimizer reuses the frozen crystalline
contribution. A trial changing a structural fit parameter rebuilds that
contribution. After manually editing structure, energy or fit definitions on
``fit.model``, call ``fit.prepareFit()`` again before evaluating new trials.
For a ``SurfaceHeightDomains`` model, use ``ensemble.dwba.profile`` and
``ensemble.specular_reflectivity(alpha)``. These use the ensemble's terrace
populations and field policy. The wrapped crystal owns the modifiers.
Inspect the individual stacks and their weights with ``profile.state_profiles()``.
For a standalone fast XRR calculation, ``fast = profile.freeze()`` captures
the crystalline and liquid reference at the current energy. It reads the
crystal's optical modifiers. Call ``profile.freeze()`` again after a
structural change. Existing scripts can still create a detached
``OpticalProfileModel.from_model(crystal)`` and edit its private copy.

For a fitted scale, each XRR trial multiplies the reduced model intensity
:math:`R_i` by :math:`a = \sum_i w_i R_i y_i / \sum_i w_i R_i^2`, where
:math:`y_i` is the measured intensity and :math:`w_i` is the CTR weight
divided by the squared measurement uncertainty. Validation estimates this
multiplier from full DWBA over the supplied grid before selecting the low-L
interval. Each entry in ``check.rods`` reports its ``scale`` and both curves
in measurement units. The selected measurements retain their original units.

The validation returns a signed difference in units of the measured
uncertainty and a low-L selection for each curve. The example budget is
illustrative. Inspect the final check and refit if the accepted interval
shrinks. Use the same resolution model during selection, fitting and final
validation. Fit parameters describe excess relative to the specified
crystalline reference. The integrated excess is available in electrons per
square angstrom through ``fitted.dwba.profile.added_areal_density()``.

For the shipped RuO2/TiO2 Poisson model and the 00L example data, the
first measured point at L = 0.015 gives optical R = 0.99266 and full
DWBA R = 0.99275 with the recovered termination planes. The example budget therefore
accepts no interval starting at that point. Apply the check to the actual
CTR fit, uncertainty and measured range for the sample.

.. _ctr-native-threads:

Native CTR threads
~~~~~~~~~~~~~~~~~~

The native kinematic structure factors, layered DWBA record amplitudes,
and XRR and DWBA slab solvers run serially by default. Set a process-wide
thread limit or override it for one fit to evaluate independent scan
points in parallel. Ordinary and prepared layered DWBA evaluations use
the same setting. Continuous-reference water uses a separate evaluator.

.. code-block:: python

   from orgui.datautils.xrayutils import ctr_threads, set_default_ctr_threads

   set_default_ctr_threads(8)
   with ctr_threads(1):
       result = least_squares(fit.weighted_residues, fit.get_parameters(),
                              bounds=fit.get_bounds())

``get_ctr_threads()`` in the same package returns the effective limit.
The innermost context takes priority over the process default, which takes
priority over the ``ORGUI_CTR_THREADS`` environment variable. With all three
unset, the limit is 1. An explicit 0 lets the solver choose a thread count
from the scan size, work per point, and available hardware threads.
``set_default_ctr_threads(None)`` restores the environment default. Nested
contexts restore the enclosing setting, including on exceptions. To configure
spawned processes, set the environment variable before launching them.

Water above a film
~~~~~~~~~~~~~~~~~~

For a wet sample use an equal-angle specular scan in the incident liquid.
An external cell angle requires a cell-refraction model. The upper half-space
of the optical stack contains the bulk liquid. The incident angle passed to
``crystal.specular_reflectivity`` is in radians inside that medium.

The default water solver is ``"slab"`` for XRR and DWBA. Smooth water,
added layers and film growth share a target slab size of 0.25 Angstrom.
Water uses cell averages and retains the exact solid interfaces and bulk
liquid half-space. Homogeneous regions can remain a single layer; narrow
features can introduce finer edges. The rare, dilute tail of a rough film
extension uses an occupied-thickness criterion.

.. code-block:: python

   from orgui.datautils.xrayutils import set_default_slab_size

   set_default_slab_size(0.25)       # process-wide, in angstrom
   profile = crystal.dwba.profile
   profile.slab_size = 0.125         # override for this crystal, water and solid
   profile.water_solver = "native"   # continuous Maxwell solve for erf water
   profile.water_solver = "slab"     # Parratt on the cell-averaged water profile

XRR and DWBA combine adjacent finite slabs with identical refractive index
during propagation. The optical profile and its atomic depth coordinates retain
their original resolution. For an approximate fit, set a relative tolerance
on both delta and beta in the calculation context. Each candidate slab is
compared with the last retained medium going upwards from the substrate.

.. code-block:: python

   from orgui.datautils.xrayutils import slab_skipping

   with slab_skipping(1e-3):  # 0.1% relative optical contrast
       R = crystal.specular_reflectivity(alpha)
       ctr = crystal.dwba.evaluate(h, k, l)

The tolerance applies to local optical constants. Compare against
``slab_skipping(0)`` to measure its effect on a fitted intensity. DWBA returns
the fields at every original interface. Analytic tanh propagation preserves
both sides of a smooth interface. The continuous Maxwell solver combines
only intervals identified as homogeneous and integrates the varying profile.

The native solver follows the water model's ``optical_reference``: numerical
Maxwell propagation for finite-width erf, analytic s-polarized interfaces for
finite-width tanh, and sharp Fresnel interfaces for sharp water. In native mode
optical edits add their signed slab-averaged change (including displaced water)
to that reference. The legacy ``slice_width`` and ``water_slice_width``
properties override just the solid-edit or water width. Assigning ``slab_size``
clears both overrides; assigning ``None`` restores the process default. Re-freeze a retained evaluator, or call
``fit.prepareFit()``, after changing solver or resolution.

A standalone profile can use the same slab size for any depth-dependent
optical constants. Supply the substrate and ambient as semi-infinite media,
and list any known discontinuities among the finite region's interfaces.
The callable receives an array of depths in angstrom and returns one
``(delta, beta)`` pair per depth at the intended X-ray energy.

.. code-block:: python

   import numpy as np
   from scipy.special import ndtr
   from orgui.datautils.xrayutils.CTRoptics import StratifiedProfile

   def graded_cap(z):
       fraction = ndtr((12.0 - z) / 1.5)
       return np.column_stack((5e-6 * fraction, 2e-8 * fraction))

   stack = StratifiedProfile.from_function(
       graded_cap, [0., 24.], substrate=(1.2e-5, 1e-7), ambient=(0., 0.)
   )
   reflectivity = abs(stack.reflection_amplitude(10000., np.deg2rad([0.1, 0.2]))) ** 2

Densifying a film at fixed thickness preserves its water profile. Extending
a film that owns terrace-following water translates the liquid column above
each growing terrace, including its offset from the solid. If a vacant
termination plane leaves two terraces at the same solid height, each retains
its own water onset and area fraction during growth or cap addition. Growth into a
separately placed liquid excludes water in the newly occupied volume. A cap
can specify ``volume_fraction`` between 0 and 1. For a named material its
default derives from the cap electron density and the frozen material's full
density. Supply the fraction explicitly when using optical coefficients
without a named material in a wet fit. Zero gives additive excess density at
fixed water occupation. The nonnegative fitted inventory counts added solid
electrons. Each rendered state's ``water_delta_rho`` reports the signed liquid
change in electrons per cubic angstrom. Wet finite-height ensembles with
state-specific optical references retain the individual liquid profiles.

Layer parameters
~~~~~~~~~~~~~~~~

For an additional layer, use ``profile.add_layer("cap", anchor=("RuO2", "top"),
material="RuO2", offset=0., thickness=8., electron_density=.25,
roughness=2.)`` and register its free parameters with ``addFitParameter``.
Thickness, offset and interface widths are in angstrom, electron density in
electrons per cubic angstrom. The common Gaussian width smooths both edges
and preserves the layer inventory. Film extension starts at the upper
optical boundary of the occupied film on each growing terrace. A film-top
cap uses the same boundary plus its requested offset. The water placement
keeps its native separation from this solid edge as the film grows.
Densification scales the frozen contribution of the selected film only.
A named material uses the film's optical factors at the crystal energy.
For an explicit pair of optical factors per electron density, the supplied
coefficients stay fixed. Supply factors for the working energy when using
that form of the API.
