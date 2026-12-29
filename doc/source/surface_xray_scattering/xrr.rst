Fast small-angle specular X-ray reflectivity
============================================

Use the optical profile to calculate specular X-ray reflectivity (XRR)
from a crystalline film and any additional layers. Start with
:ref:`a single cap <xrr-cap-interfaces>` or
:ref:`a stack with water <xrr-stacked-interfaces>` to explore how the
interfaces change the density and reflectivity. The
:doc:`worked notebook <xrr_cap_interfaces>` compares both cases with
the same underlying crystal.

.. contents:: On this page
   :local:
   :depth: 1

Refining the crystal's optical profile with XRR
-----------------------------------------------

A high-angle CTR fit supplies the crystalline contribution to the planar
optics. Register additional density on ``crystal.dwba.profile``. Ordinary
XRR and DWBA then use the same edited propagation slabs for each physical
state. DWBA also evaluates the crystalline scattering and any localized
molecular-water contrast. Supply a CTRCollection of specular reflectivities
with uncertainties in the same units, polarization metadata and measured
angles or an equal-angle scan rule. For a wet sample, supply the equal-angle
rule without measured angle records. Absolute reflectivity is the default.
For relative intensities, pass the same ``scale_policy`` to validation and
fitting. Use ``{"R": "scaled"}`` for an independent multiplier per rod or
``{"R": "global"}`` when the rods share a normalization.

The example below fits a change to the film itself. It uses
:doc:`/dwba` to select the angles where the optical calculation agrees
with the full result within a chosen fraction of the measurement uncertainty.

.. code-block:: python

   from copy import deepcopy
   from scipy.optimize import least_squares
   from orgui.datautils.xrayutils import ctr_fitting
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
   opt = CTROptimizer(crystal, low_l, calculation="xrr", scale_policy=scale_policy)
   with ctr_fitting():
       opt.prepareFit()
       result = least_squares(opt.weighted_residues, opt.get_parameters(),
                              bounds=opt.get_bounds())
   opt.set_parameters(result.x)
   fitted = opt.model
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
``opt.model``, call ``opt.prepareFit()`` again before evaluating new trials.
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

Layer parameters
----------------

Use ``augment_film`` to densify or extend a film. Densification scales
only the selected film's frozen contribution. Extension starts at the
upper optical boundary of each growing terrace. A film-top cap and an
extension both start from the original terrace boundary. If you combine
them, set the cap offset to account for the extension. Attached water
keeps its native separation from the solid edge as the film grows.

Water above a film
------------------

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

The native solver follows the water model's ``optical_reference``. It uses
numerical Maxwell propagation for finite-width erf, analytic s-polarized
interfaces for finite-width tanh, and Fresnel interfaces for sharp water.
For independent water in native mode, optical edits add their signed
slab-averaged change (including displaced water) to that reference.
For a shared field the solver subtracts the probability-weighted
sampled water from the terrace totals before restoring the native
liquid reference.
A shared liquid contact uses the :ref:`joint profile <xrr-stacked-interfaces>`.

The legacy ``slice_width`` and ``water_slice_width`` properties override just
the solid-edit or water width. Assigning ``slab_size`` clears both overrides.
Assigning ``None`` restores the process default. Re-freeze a retained
evaluator or call ``opt.prepareFit()`` after changing solver or resolution.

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

For a Maxwell cap, the transition can locally exceed the nominal cap
density. The model checks the maximum possible occupation before averaging
terraces. For a negative offset it uses a conservative upper bound that
allows the film and cap contributions to overlap fully. This can rule out
some partially overlapping profiles. Reduce the occupied fraction only
when the assumed packing permits it.

.. _xrr-cap-interfaces:

Choosing a film–cap interface
-----------------------------

The :doc:`worked notebook <xrr_cap_interfaces>` compares the projected
atomic density, optical slabs and XRR of a LaNiO₃ film at fixed cap inventory
and at equal geometric thickness. The 30 Å example separates the effects
of cap thickness and density matching.
:download:`Download the notebook <xrr_cap_interfaces.ipynb>` to vary the
attachment, widths, offset and size constraint in Jupyter.

.. toctree::
   :hidden:
   :maxdepth: 1

   xrr_cap_interfaces

Use ``add_layer`` for an additional material distribution. Choose how
the cap meets the film and, independently, which quantity to keep fixed
during fitting. For example, on a profile with a film named ``film``,
this call keeps the original Gaussian box and fits its geometric thickness.

.. code-block:: python

   cap = profile.add_layer(
       "cap", anchor=("film", "top"), material="film",
       thickness=10.4, electron_density=0.61, offset=0.25, roughness=2.05,
   )
   cap.addFitParameter("thickness", limits=(0.0, 25.0))

The name ``"cap"`` identifies the layer in the fit. A named ``material``
uses that film's optical factors at the crystal energy. Alternatively,
supply fixed :math:`(\delta,\beta)` coefficients per e/Å³ at the
working energy.

On a terrace with optical top :math:`h`, use the local height
:math:`x=z-h`, increasing towards the ambient. All heights and widths
are in Å. A cap on a low terrace can lie below the mean film height
without entering the local film.

* **Erf** (default) adds a layer with its own inner rise. The film keeps
  its original edge. Even at equal densities, a diffuse rise next to a
  sharp film edge can create a peak and dip in the total density. Use
  ``anchor=("film", "top")``, ``("film", "bottom")`` or ``"surface"``
  for a blanket layer on each state's exposed solid surface.
* **Maxwell** adds density at a named film top to smooth the total optical
  transition. With a uniform film and matching optical factors the added
  density compensates the film step. The width can therefore trade off
  against structural roughness in a fit. The name refers to a one-sided
  probability distribution, distinct from the numerical Maxwell solver
  for continuous water profiles.

Omitting ``interface_width`` links the inner width to ``roughness``
throughout a fit. Supply a number to control and fit the inner width
independently, even when both widths initially agree. Explicit zero gives
a sharp rise. To exclude added density from each local film, constrain
``offset`` to nonnegative values and use either ``interface_width=0``
for erf or any width for Maxwell. A positive offset alone still leaves a
Gaussian tail inside the film for a diffuse erf rise.

Both interfaces change the optical propagation profile used by XRR and
the fields weighting atomic scattering in DWBA. They leave the crystal
occupancies, atom positions, terrace populations and crystalline reference
contributions unchanged. The amorphous cap has no crystalline amplitude.

Which quantity stays fixed?
~~~~~~~~~~~~~~~~~~~~~~~~~~~

Let :math:`c` be the nominal cap density in e/Å³, :math:`d` the signed
offset and :math:`H` the half-height of the outer envelope relative to
the local anchor. This identifies the outer edge even when the total
density has several half-height crossings. On each covered terrace the
added electron count per unit area and the equivalent thickness are

.. math::

   N = \int_{-\infty}^{\infty}\rho_{\rm add}(x)\,dx,
   \qquad T_{\rm eq} = N/c \quad(c>0).

Choose **exactly one** of the four size keywords. Use that same keyword
when registering the size with ``addFitParameter``.

.. list-table::
   :header-rows: 1

   * - Size keyword
     - Constraint
     - Effect during fitting
   * - ``thickness``
     - Geometric span :math:`D=H-d` (Å)
     - Changing the offset moves both nominal edges.
   * - ``outer_position``
     - Outer edge :math:`H` (Å)
     - Changing the offset leaves the outer edge fixed on each terrace.
   * - ``equivalent_thickness``
     - :math:`T_{\rm eq}` (Å)
     - Changing the density changes :math:`N=cT_{\rm eq}` proportionally.
   * - ``areal_density``
     - :math:`N` (e/Å²)
     - Changing the density preserves the deposited electron count.

The first two choices prescribe geometry and integrate the resulting
amount. The other two solve for an outer position that gives the requested
amount. Specify ``areal_density=0`` or ``equivalent_thickness=0`` for
an empty layer. A zero geometric span can still leave material when
independent edges overlap.

Worked example
~~~~~~~~~~~~~~

Take a uniform film of density 1.896853 e/Å³ and a cap of density
0.61 e/Å³. Set :math:`d=+0.25` Å, an explicit inner width of 1 Å
and an outer roughness of 2.05 Å. Compare two fits on fresh profiles.

.. code-block:: python

   options = dict(
       anchor=("film", "top"), material="film", interface="maxwell",
       electron_density=0.61, offset=0.25, interface_width=1.0, roughness=2.05,
   )
   cap_a = profile_a.add_layer("cap", areal_density=6.344, **options)
   cap_b = profile_b.add_layer("cap", outer_position=10.65, **options)

At this density ``equivalent_thickness=10.4`` gives the first result.
At this offset ``thickness=10.4`` gives the second. Repeat with
``interface="erf"`` for the independent erf rows.

.. list-table::
   :header-rows: 1

   * - Interface
     - Fixed
     - :math:`H` (Å)
     - :math:`N` (e/Å²)
     - :math:`T_{\rm eq}` (Å)
   * - erf
     - Amount
     - 10.650
     - 6.344
     - 10.400
   * - Maxwell
     - Amount
     - 5.747
     - 6.344
     - 10.400
   * - erf
     - Position
     - 10.650
     - 6.344
     - 10.400
   * - Maxwell
     - Position
     - 10.650
     - 9.393
     - 15.399

The Maxwell transition starts at the higher film density. At fixed
amount, this uses more of the available electrons near the film and
the outer edge moves inward. At fixed position, the model needs more
electrons. With matched densities this difference nearly disappears
for these widths.

Inspect the result per terrace before interpreting a fitted thickness.

.. code-block:: python

   summary = profile_a.layer_summary("cap")
   for terrace in summary.terraces:
       print(terrace.weight, terrace.outer_position, terrace.outer_parameter,
             terrace.equivalent_thickness, terrace.areal_density,
             terrace.below_areal_density)
   print(summary.areal_density)  # area-weighted contribution of this layer

``below_areal_density`` counts added electrons per Å² below the local
anchor. Coverage and terrace populations enter the area-weighted result
once. ``profile_a.added_areal_density()`` includes all modifiers.
For Maxwell fits, ``summary.feasibility_margin`` gives the smallest
distance to the lower limit across the covered terraces. It is measured
in Å for fixed geometry and in e/Å² for fixed amount. The corresponding
local limits are ``minimum_outer_position`` and ``minimum_areal_density``.
An infeasible positive request raises ``ValueError``.

Reading the profiles and reflectivity
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The :download:`reproducible example <../../../examples/CTR/xrr_cap_interfaces.py>`
uses a synthetic uniform film on an optically identical substrate. Both
interfaces have :math:`T_{\rm eq}=10.4` Å and the widths and offset
specified above. The rough surface has two equally populated terraces
3 Å apart. The first three rows show area-weighted densities and the
derivative of their sum. Only the gradient display uses Gaussian smoothing
(0.10 Å RMS) so sharp steps have a finite plotted height. The last row
uses the unsmoothed optical slabs at 10 keV with s polarization. The
calculation combines the two terraces' complex reflection amplitudes
coherently after aligning their reference planes.

.. figure:: /_static/xrr_cap_matched.png
   :alt: Matched film and cap densities on flat and two-height surfaces, with total density, gradients and XRR.

   Equal densities. The Maxwell addition compensates the film step.
   The independent erf rise leaves a sharp drop in the total density
   at each terrace top, changing the interference pattern in XRR.

.. figure:: /_static/xrr_cap_unequal.png
   :alt: A lower-density cap at fixed added amount, comparing the two interfaces on flat and two-height surfaces.

   Lower cap density of 0.61 e/Å³. At the same deposited amount the
   Maxwell transition moves the outer edge closer to the film. The
   different spacing changes the reflectivity fringes.

How the profiles are constructed
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

**Erf.** Let :math:`\Phi` be the standard normal cumulative distribution.
With ``interface_width=None``, a single Gaussian displacement shifts
both edges together. Writing :math:`S` for ``roughness`` gives

.. math::

   \rho_{\rm add}(x)=c\left[\Phi((x-d)/S)-\Phi((x-H)/S)\right].

This box requires :math:`H\geq d` and has :math:`T_{\rm eq}=H-d`.
For a numeric ``interface_width`` :math:`w` the edges fluctuate
independently. The fraction above the inner edge multiplies the
fraction below the outer edge.

.. math::

   \rho_{\rm add}(x)=c\,\Phi((x-d)/w)\,\Phi((H-x)/S).

Even at equal widths these expressions differ when the edges overlap.
For :math:`H-d=4` Å and :math:`w=S=2` Å, the shared box has equivalent
thickness 4 Å and the independent edges give 4.101 Å. To deposit exactly
four nominal angstroms, set ``equivalent_thickness=4.0``. The solver
moves the independent outer midpoint inward. A zero width denotes a step.

**Maxwell.** Let :math:`f` denote the frozen bulk film density.
The inner transition uses the integral of a one-sided slope distribution
with standard deviation :math:`w`. For positive :math:`w` and :math:`x>0`,

.. math::

   a = \frac{w}{\sqrt{3-8/\pi}},\qquad
   F(x)=\operatorname{erf}\!\left(\frac{x}{\sqrt{2}a}\right)
   -\sqrt{\frac{2}{\pi}}\frac{x}{a}e^{-x^2/(2a^2)}.

Set :math:`F(x)=0` at and below zero. The additional density is

.. math::

   \rho_{\rm add}(x)=
   \begin{cases}
     c F(x-d), & x<0,\\
     \left[f(1-F(x))+c F(x-d)\right]B_L(x), & x\geq0 .
   \end{cases}

Both branches are nonnegative. At a sharp uniform film top, the added
component jumps up by :math:`f` as the film drops by :math:`f`. The sum
is continuously differentiable for positive widths. The offset separates
two smooth transitions. A positive offset creates depletion and a negative
one creates excess relative to zero offset. At zero inner width,
:math:`F` becomes a step.

The added component uses the cap's optical factors throughout. Matching
electron densities need not match both optical constants. A real terminal
slab can also differ from bulk. Inspect the actual propagation profile
before interpreting a fitted width.

With shared fields, XRR and DWBA average the complete terrace profiles
even at zero cap density or film gain. At each height they weight both
:math:`\delta` and :math:`\beta` by the terrace probabilities within
each domain, including terraces that receive no added material. This
keeps the Maxwell fill aligned with each local film edge. Removing the
last optical edit on a finite film retains the same averaging convention.

The outer envelope is one below the film top. Above it,

.. math::

   B_L(x)=
   \frac{\Phi((L-x)/S)-\Phi((-L-x)/S)}{2\Phi(L/S)-1}.

Reflection of the Gaussian about the origin makes the envelope flat at
contact. For Maxwell, ``outer_parameter`` gives the internal location
:math:`L` and ``outer_position`` gives :math:`H` where
:math:`B_L(H)=1/2`. For the fixed-amount Maxwell example, :math:`L=5.733` Å
while :math:`H=5.747` Å.

At positive outer width, taking :math:`L` to zero leaves the limiting
envelope :math:`\exp[-x^2/(2S^2)]`. It sets a minimum nonempty amount
and a minimum :math:`H=S\sqrt{2\ln 2}`. In the example the minimum
equivalent thickness is 6.246 Å. A smaller positive amount requires
changing other parameters. At zero outer width the envelope becomes a
step. A negative offset can still require material below the film top.

Before fitting, compare bare and capped optical reflectivities and check
convergence with slab size. Use ``validate_dwba`` over the measured
range. The crystalline contribution and its interference with optical
reflection can remain important even when the optical density looks smooth.

.. _xrr-stacked-interfaces:

Stacking optical layers and attaching water
-------------------------------------------

Section 8 of the :doc:`worked notebook <xrr_cap_interfaces>`
compares shared and independent transitions under water and checks
the optical reflectivity against the DWBA reference.

Start with the 1.896853 e/Å³ film named ``film`` from the comparison
above. Add the layers from the substrate upwards. Each new layer follows
the resolved outer edge of its parent on **each terrace**, including
during a fit. The example uses the film's optical factors for both
additions and varies their electron densities.
All layer lengths are in Å and densities in e/Å³.

.. code-block:: python

   profile = crystal.dwba.profile
   cap = profile.add_layer(
       "cap", anchor=("film", "top"), material="film",
       interface="maxwell", interface_width=1.0,
       thickness=30.0, electron_density=0.61, roughness=1.0,
   )
   oxide = profile.add_layer(
       "oxide", anchor=("cap", "top"), material="film",
       thickness=8.0, electron_density=0.30, roughness=0.7,
   )
   cap.addFitParameter("roughness", limits=(0.0, 3.0))
   for row in profile.layer_summary("oxide").terraces:
       print(row.anchor_height, row.outer_position, row.areal_density)

The Maxwell transition joins the crystal to the cap. The cap and oxide
share a tanh transition by default. Fit its RMS width once, on the cap.
The oxide's 0.7 Å roughness controls the *next* boundary. To give both
sides of the cap–oxide contact a Gaussian transition, pass
``interface="erf"`` to the oxide. The original film and its atomic
amplitude stay unchanged. Two layers anchored directly to the crystal
remain independent, even when their edges coincide.

**A shared probability.** At an isolated contact with midpoint :math:`h`
and RMS width :math:`\sigma`, the probability of passing into the upper
material is

.. math::

   P_{\rm tanh}(z) = \frac{1}{2}\left[1+\tanh\left(
       \frac{\pi(z-h)}{2\sqrt{3}\,\sigma}\right)\right],
   \qquad
   P_{\rm erf}(z) = \Phi\!\left(\frac{z-h}{\sigma}\right).

Zero width gives a step. Of the fraction :math:`R` reaching a contact,
the lower layer keeps :math:`R(1-P)` and passes :math:`RP` to the next
layer. This keeps the fractions nonnegative even when broad transitions
overlap. The same fractions weight electron density, dispersion and
absorption. At the midpoint of a fully occupied isolated contact each
material fills half the volume. Equal densities therefore give a flat
total density there. For a surrounding liquid the two solid fractions
are added before excluding water. Multiplying two half-empty masks would
leave a spurious 25% liquid fraction.

Sharing replaces the parent's free outer envelope. A Maxwell cap uses
the reflected form of the chosen transition to keep the value and slope
at the film top. A fixed geometric size keeps its edge. At fixed
inventory the edge can move, shifting every layer above it. Shared
midpoints must remain ordered, so a diffuse layer can have a nonzero
minimum inventory even at zero geometric thickness.

**Independent transitions.** To model a gap or overlap, replace the oxide
call above with the following one. The cap retains its own outer profile.
The oxide's rise follows the cap edge with a 0.5 Å offset and a separate
0.8 Å RMS width. Negative offsets move the oxide into the cap.
If water is present, the independent cap also has to satisfy the
liquid exclusion limits described above. Check the named material's
bulk density when adapting this example to another film.

.. code-block:: python

   oxide = profile.add_layer(
       "oxide", anchor=("cap", "top"), material="film",
       share_interface=False, interface="erf", offset=0.5, interface_width=0.8,
       thickness=8.0, electron_density=0.30, roughness=0.7,
   )

**Water above the oxide.** Bind the incident liquid on the live crystal
before freezing a profile. For a dry crystal, create a water model with
the appropriate cell lengths (Å) and angles (degrees). The first four
water parameters are fractional lengths, scaled by the cell volume
divided by its basal area. The last is the dimensionless adsorption weight.

.. code-block:: python

   from orgui.datautils.xrayutils.CTRuc import WaterModel

   water = WaterModel([3.0, 3.0, 4.0], [90.0] * 3, name="water",
                      optical_reference="tanh")
   water.setWaterParameters(0.0, 0.7, 0.2, 0.25, 0.0)
   profile.attach_water(water, anchor=("oxide", "top"))

If the crystal already has water, pass that same model. Each outer
edge can have one shared partner, including water. The water reference
plane follows the oxide edge and inherits its 0.7 Å width. Its
``optical_reference`` selects tanh or erf. A sharp reference requires
zero parent roughness. The shared liquid uses the fraction passed through
the stack directly, without a second solid exclusion mask. Use
``electron_density=0`` on a geometrically defined erf cap to retain
the shared water contact while removing the cap's solid density. Use
``share_interface=False`` on ``attach_water`` to retain the water's own
fractional position and width relative to the moving edge and fit them
independently. ``profile.attach_water(None)`` detaches the link and removes
only water originally added by that call.

Water attachment supports ordinary films and finite terraces. Declarative
``from_stack`` and parallel sublattice stacks do not support this binding.
It affects XRR and DWBA. Kinematic ``F()`` and ``zDensity_G()`` retain the
water model's original placement.

**Propagation.** Isolated, fully covered shared tanh contacts can use the
analytical s-polarized solution when both optical constants match the
isolated profile on either side. Overlapping contacts, erf transitions
and p polarization use the sampled profile. A shared liquid contact uses
the joint grid even with ``water_solver="native"``. Check convergence with
both ``slab_size`` and ``water_slice_width`` for thin wet layers.

.. _ctr-native-threads:

Native CTR threads
------------------

The native kinematic structure factors, layered DWBA record amplitudes,
and XRR and DWBA slab solvers run serially by default. Set a process-wide
thread limit or override it for one fit to evaluate independent scan
points in parallel. Ordinary and prepared layered DWBA evaluations use
the same setting. Continuous-reference water uses a separate evaluator.

.. code-block:: python

   from orgui.datautils.xrayutils import ctr_fitting, set_default_ctr_threads

   set_default_ctr_threads(8)
   with ctr_fitting(threads=1):
       result = least_squares(opt.weighted_residues, opt.get_parameters(),
                              bounds=opt.get_bounds())

``get_ctr_threads()`` in the same package returns the effective limit.
The innermost context takes priority over the process default, which takes
priority over the ``ORGUI_CTR_THREADS`` environment variable. With all three
unset, the limit is 1. An explicit 0 lets the solver choose a thread count
from the scan size, work per point, and available hardware threads.
``set_default_ctr_threads(None)`` restores the environment default. Nested
contexts restore the enclosing setting, including on exceptions. To configure
spawned processes, set the environment variable before launching them.
