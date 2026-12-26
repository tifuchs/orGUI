.. _ctr-dissolution:

Complete finite-film dissolution
================================

The executable :doc:`/ctr_film_dissolution` example follows a RuO2/TiO2 film
through five stages, from a flat film to zero remaining Ru inventory. It pairs
native electron densities with coherent kinematic (00L) and (20L) CTRs and
checks that the complete TiO2 interface remains protected.
The :download:`notebook source </ctr_film_dissolution.ipynb>` can also be run
locally from within the repository checkout.

Removable films and protected substrate
---------------------------------------

New ``SkellamSurface`` and ``PoissonSurface`` objects allow dissolution of all
finite Films below the target surface by default. Omitting ``boundary=`` or
passing ``boundary=None`` is equivalent to
``boundary=FiniteFilmBoundary()``. To protect lower Films, pass
``FiniteFilmBoundary(films=("film",))`` with a connected upper sequence of names.
The native surface owns its height parameters; native Film and interface
components own all material, including their populations within mixed
interfaces. Bulk protection preserves the complete original substrate profile,
including its mixed-interface populations above the nominal interface, in every
dissolution state. It does not replace that profile with a sharp bare substrate
or discard substrate populations according to the sign of their height.
Protection also holds between evaluations with different surface distributions:
width, asymmetry, mean and support changes do not translate or reweight the
substrate. Averaging includes the protected records once at their original
weights, and applies state probabilities only to removable populations.
Explicit changes to substrate or substrate-interface parameters still rebuild
that material. In DWBA its intrinsic material profile is protected; fields
illuminating it can change when the overlying film changes.
The same material assembly supplies density, kinematic amplitudes and DWBA
atomic and optical profiles. To model substrate
dissolution, represent its removable inventory as an explicit finite Film of
substrate material; the default includes it automatically. Creating such a Film does not
automatically subtract material from the bulk: the finite/bulk partition must
preserve atomic registry, chemical inventory and the original complex amplitude.

Configuring the surface boundary
--------------------------------

Configure the native surface when constructing the stack::

    import numpy as np
    from orgui.datautils.xrayutils.CTRcalc import SXRDCrystal
    from orgui.datautils.xrayutils.CTRdistributions import (
        RecenteredSkellamProfile, HeightSupport,
    )
    from orgui.datautils.xrayutils.CTRfilm import SkellamSurface, FiniteFilmBoundary
    from orgui.datautils.xrayutils.CTRincoherent import SurfaceHeightDomains

    surface = SkellamSurface(
        surface_cell, name="surface",
        profile=RecenteredSkellamProfile(
            t=1., k_up=0., k_down=12., offset=-4.),
        boundary=FiniteFilmBoundary(films=("film",)),
        height_support=HeightSupport())
    # The existing Film named "film" supplies the removable inventory.
    crystal = SXRDCrystal(substrate, film, surface,
                          stacking=np.array([1, 2]))
    coherent_amplitude = crystal.F(h, k, l)
    audit = crystal.surface_height_statistics(surface="surface")
    state = crystal.surface_height_state(surface="surface", index=-2)
    model = SurfaceHeightDomains(
        crystal, surface="surface", incoherent_fraction=0.2,
        optical_reference="shared")
    intensity = model.F2(h, k, l)

The same policy works with ``PoissonSurface(profile=PoissonProfile(...))``.
Its native ``W``, ``alpha`` and ``offset`` parameters remain unchanged. The
parent mean is ``W + offset``; the variance includes Poisson variance and
fractional structural-step variance. Explicit ``boundary=LegacySurfaceBoundary()`` preserves
legacy surface corrections and support selection. Old saved crystals and
parameter dictionaries without boundary metadata also retain legacy behavior.
New legacy models explicitly store ``LegacySurfaceBoundary()`` in text and
parameter metadata, so their behavior does not depend on constructor defaults.
New default models save the boundary policy explicitly; automatic Film selection
is resolved from the stack at evaluation time, including after a round trip.
An empty explicit ``films=()`` is rejected rather than treated as unrestricted.

Finite dissolution currently requires one rough surface, unit component
weights and common outer domains within the dissolving stack. Configurations
with depth-dependent surface or interface crystallinity raise errors.
Existing models using depth-dependent order can retain their
surface-correction behavior with ``boundary=LegacySurfaceBoundary()``.

Removal at a mixed interface
----------------------------

The discrete front states remove material by height, one structural index per
step. Each index, including both sides of an interface layer, has an
occupancy-weighted plane height in Angstrom; state ``k`` retains every atomic
plane below the midpoint between its last retained and first removed index
plane, so no state keeps material above removed material. With coincident
interface sides, for example at full strain coupling, this is exactly the
structural-index order. Weakly strain-coupled interfaces between mismatched
lattices place the two sides of one index at different heights; far from the
registry they can sit a layer or more apart, and such interfaces now dissolve
by height instead of being rejected.

Native overlayers above the target surface remain outside the removable
inventory. They are stacked at the realized mean front height in Angstrom and
held at that common position in every height state, retaining their own weights
and outer domains. This preserves the established common-overlayer approximation;
they do not follow individual terraces. At complete exhaustion they remain above
the protected material. Inventory and exposed-owner statistics describe the
stack below the target surface, excluding these common overlayers.
To attach water to individual terraces, call ``surface.attach_water(water)``.
Each realization places the same water profile at its retained structural
front in Angstrom. When the last removable film layer dissolves, the water
follows the exposed protected material. Its intrinsic profile offset is
measured from that front. Use ``optical_reference="state_specific"`` on
the height ensemble to calculate DWBA through each wet terrace.
Separately stacked water retains its native analytic optical reference for
coherent and ``state_specific`` DWBA. Shared ensemble fields with analytic water
remain unsupported and raise explicitly.

The frozen material-selective interface closure retains each surviving owner's
native coordinates, occupancies and displacement factors. Removing LaNiO3 from
a mixed interface leaves the original STO populations unchanged, including
those above z=0. Its negative sharp-substrate reference terms must also remain:
they encode replacement by the initial mixed/displaced interface, not substrate
lost during dissolution. Consequently ``total_density - bare_substrate_density``
is a signed correction and must not be labelled a standalone material density.
Comparisons of substrate preservation must use the complete original substrate
profile, not a different sharp-substrate reference. This is a static ensemble,
not a model of dissolution kinetics, atomic relaxation or microscopic lateral
interface correlations.

Exhaustion and numerical support
--------------------------------

The latent surface-height index H maps to ``max(H, exhausted_index)``. Its entire
lower-tail probability accumulates at the fully exhausted state; it is not
conditioned on survival. Consequently parent mean/variance and realized front
mean/variance differ when exhaustion is appreciable. The front is a structural
coordinate in Angstrom, not the highest occupied atom in a porous interface.
``surface_height_statistics()`` (also ``model.statistics()``) reports both
moment sets, exhausted and exposed-owner
probabilities, and initial, remaining, removed and added species inventories
per reference lateral cell. At exhaustion the selected owners have zero
inventory. Positive states continue the top Film's native structural cycle.

``exposure_policy="native_or_unreconstructed"`` applies the original surface
motif only while its complete depth fits in fully occupied surviving top-owner
material with native Film geometry and chemistry, including equivalent material
inside an interface component. This depth is the selected reference slab's
repeat count multiplied by the number of parent structural layers per cell.
It is independent of collapsed termination-selector or crystallinity labels,
which can describe a multilayer slab using a single identifier. No probability
cutoff makes a partial population
full. Thinner states expose the unchanged surviving material, with no ghost
termination at exhaustion. ``"preserve"`` exposes unchanged material in every
state. This
choice changes the physical model and is saved on the native surface.

Numerical support is separate from this boundary rule. The upper-tail
certificate bounds omitted probability and absolute first and second index
moments. The remaining non-exhausted probabilities are multiplied by the
reported ``normalization_factor`` to restore normalization; the exhausted
probability is never rescaled. Physical height-moment bounds include this
redistribution. Tighten the budgets and compare native observables before a
refit; the bounds are not themselves a scattering-error certificate. Existing
interface support is audited separately. ``max_states`` raises an error if
the requested accuracy cannot be represented; it never clips a distribution.
``RecenteredSkellamProfile.tight_support()`` is a separate numerical helper
using the existing probability/first-moment budgets. It does not change legacy
surface support or opt old models into dissolution.

The first version rejects surface-attached water, overlapping interfaces, non-unit
component weights or differing outer domains within the dissolving stack,
and depth-dependent surface/interface
crystallinity profiles. Common outer domains and constant native crystallinity
remain supported. Fit parent parameters on the native surface; only the
incoherent fraction belongs to ``SurfaceHeightDomains``. Existing legacy models
retain their finite-support rejection. No fit data or saved crystals are
migrated implicitly.

Saved models and scattering calculations
----------------------------------------

Native crystal text and parameter dictionaries store ``height_boundary`` and
``height_support`` with the surface. Text includes a mandatory format guard so
older readers fail instead of silently evaluating an unbounded model. A
companion wrapper configuration is needed only for incoherent mixing and its
optical policy. The unpublished ``FiniteFilmDissolution`` API has been removed;
there is no compatibility constructor, basis or configuration key.

Native ``F``, ``F2``, ``F_surf``, ``evaluate_kinematic`` and ``zDensity_G`` use
the complete averaged material. Decomposition retains original component
names. Realized bounded heights require the complete stack; use
``crystal.surface_height_statistics`` instead of the surface-only
``mean_height_absolute`` property. The nominal stacking boundary does not move.

Kinematic evaluation constructs native material amplitudes once per request
and accumulates the retained material across heights. Complete states remain
available for inspection, and custom unit-cell evaluators retain the complete
state path. DWBA batches reuse immutable state snapshots, atom packing and,
for ``optical_reference="shared"``, wavefields on the all-state union grid.
``"state_specific"`` retains each state's own fields. Do not mutate the model
inside ``model.dwba.batch()``; standalone calls take fresh snapshots. Private
state caches are released when the outer batch exits, including on errors.

See :ref:`dwba-dissolution` for optical field policies. A runnable synthetic
example is provided in ``examples/finite_film_dissolution.py``.

.. toctree::
   :hidden:

   /ctr_film_dissolution
