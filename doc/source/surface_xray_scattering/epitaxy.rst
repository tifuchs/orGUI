.. _ctr-epitaxy:

Epitaxial strain coupling and interface offsets
===============================================

An ``EpitaxyInterface`` can join materials with different lateral areas.  Its
canonical lateral cell is the lower unit cell.  Internally it combines the
upper and lower amplitudes as

.. math::

   F_{\mathrm{interface}}
   = A_{\mathrm{lower}}
     \left(
       \frac{F_{\mathrm{upper}}}{A_{\mathrm{upper}}}
       + \frac{F_{\mathrm{lower}}}{A_{\mathrm{lower}}}
     \right).

The result is therefore in electrons per lower interface cell.

The lower material is a correction to the semi-infinite bulk, whose atoms
remain at their unstrained positions below the nominal interface boundary.
For every represented lower-material layer, the interface therefore adds its
distributed occupancy at the strain-field position and subtracts the
corresponding sharp-bulk occupancy at the original bulk-lattice position.
This remains true when the statistical support extends below zero.  The
subtraction is deliberately *not* strained: it removes the density already
present in the sharp, semi-infinite bulk before the distributed replacement
is added.

Cyclic layer anchors and Film width
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Stacking continues the structural-layer cycle after the lower component's
terminal layer. Cyclic rotations are supported. As shown in
:ref:`ctr-film-structure`, an explicit
``LayerTransition`` maps between different cycles.  A later interface may
therefore start with any permitted layer, including after an odd-layer registry
Film.  Layer identifiers are labels: changing them consistently with the cycle,
layer coordinates, and transition mappings does not change the geometry.

The ideal upper-material anchor is a physical point inside the selected layer
interval.  If :math:`x` counts structural intervals from generated support
start, select interval :math:`j=\lfloor x\rfloor` and its fractional progress
:math:`f=x-j`.  For that interval's native fractional origin :math:`p`, actual
fractional width :math:`d`, domain normal scale :math:`s`, and translation
:math:`t`, the anchor in Angstrom is

.. math::

   z_{\mathrm{anchor}} = a_{3,\mathrm{upper}}\,[t+s(p+fd)].

The widths come from the unwrapped layer positions in stacking order, including
the interval to the next cycle.  Exact interior boundaries belong to the next
interval; the final support endpoint uses the last interval's upper boundary.
Coordinates outside generated support and nonpositive or nonfinite layer
interval widths are rejected.

Both independent lattices register structural index zero at the lower-stack
cycle origin :math:`R`. The statistical mean selects occupancies; it does not
set a separate upper-lattice phase. At zero strain coupling, changing skew
therefore leaves retained independent lattice sites fixed. Identical materials
with zero offset remain one uninterrupted crystal at every coupling and skew.

The same interval map separately locates the statistical Film-width reference.
Its shift to the fixed structural reference is included in
``stacking_loc_absolute``, together with strain displacement and offset. This
determines how much of a nominal width the interface consumes.
``stacking_height_absolute`` is the physical top of
interface support.  Both are in Angstrom.  Film starts at the latter so it does
not regenerate interface-owned layers.  In nominal mode ``W`` is a width in
structural layers: consumed support height is converted using the average
spacing :math:`a_3/N`, and the remaining count is rounded to an integer.  For
unequally spaced cycles, ``W`` is not an exact physical-height specification.

The upper-anchor correction removes the artificial zero-skew Film-layer loss
for rotated cycles.  Affected geometries and complex amplitudes can change;
previously saved fit parameters remain historical records and should be
explicitly reevaluated before reusing a fit. The fixed structural-reference
correction also changes nonzero-skew predictions for uniformly spaced cycles:
the former independent upper anchor followed the statistical mean while the
lower anchor stayed fixed, producing depleted or overfilled interfaces under
partial coupling. Saved parameter values are retained; stale generated-domain
caches are rebuilt. No probability law, tail tolerance or density normalization
is changed.

The lower reference is also fixed independently of skew.  Write :math:`R` for
its absolute cycle origin, :math:`j_0` for the first structural support index,
and :math:`N` for the layer count.  The lower support begins at

.. math::

   z_{\mathrm{lower,start}} = R + (j_0/N)\,a_{3,\mathrm{lower}}.

Moving the support window by a complete cycle changes its local origin but
leaves retained ideal lower sites at the same absolute coordinates.  The
coupled displacement field starts at this lower support boundary.  Its small
tail-truncation error converges as support grows.

For a direct bulk interface, :math:`R` continues the selected lower cycle above
the native bulk repeat zero, which is included in ``UnitCell.F_bulk``.  Native
bulk cells whose atoms lie between zero and one therefore differ from cells
already placed below zero.  Above a finite Film, its actual upper boundary
and next layer provide :math:`R`; an explicit transition selecting another
layer includes that layer's forward phase offset on the same lattice.
A standalone interface without bound lower components
assumes sharp material at negative structural indices relative to
``set_below(..., height)``.

Crystal stacking supplies the underlying UnitCell, Film, and earlier interface
components.  Subtraction copies their actual atoms, occupancies, and domain
matrices within the half-open lower support window.  Crossing 50% statistical
occupancy never changes which underlying atoms are removed.  Equal-material
signed domains with the same crystallinity source share a record for
sharp-interface cancellation in DWBA; other
reference material retains separate atomic and optical records.  Finite
corrections retain the existing unattenuated component convention; bulk
attenuation is unchanged.

Support includes both the statistical tails and the sharp boundary.  This also
applies to ``fixed_ucs``, whose initial half-width is rounded outward to complete
cycles: at large skew it may need to grow to reach the sharp boundary.  Tail
convergence assumes the interface's lower template represents the underlying
material in the deep lower tail; changing that material is a physical model
change, not a truncation error.

These changes remove the former lower-reference rounding jumps, including the
three-layer, width-0.5 case near skew 2/3.  They also correct subtraction and
direct-bulk origins, so affected predictions can change even away from a
threshold. Recompute affected predictions and reassess saved fits.

.. _ctr-fixed-termination:

Fixed film termination and migration
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Use ``Film(cell_A, name="film_A", endpoint_layers=40)`` to keep the same
outer layer while refining the width or skew of a buried interface.
The endpoint :math:`K` is an exclusive integer boundary measured in structural
layers from that interface's local structural zero. The interface supplies
layers up to its own exclusive support end :math:`J`, including zero-weight
slots. Film adds :math:`K-J` layers from the actual support height. A longer
support therefore leaves fewer layers for Film to generate. Fit bounds must
keep :math:`J \leq K` and avoid overlapping interface supports.

This fixes the termination for a given layer cycle and registry. Skew can
still change material amounts and strain can change thickness in Angstrom.
For fractional growth or dissolution, adjust the surface distribution.
For example, ``PoissonSurface`` with ``alpha=0`` describes layer completion
without adding another roughness distribution in Film.

Choose either ``endpoint_layers`` or ``width_layers``. A fixed Film must
immediately follow an unambiguous ``EpitaxyInterface`` with the same cycle
length. Its own continuous parameter array is empty. Its unit-cell fit
parameters remain available. Compare different integer endpoints as
separate structures.

Existing scripts and unmarked or v1 files retain nominal width.
Use ``preview_fixed_terminations()`` to inspect the current snapshot
before creating a copy with ``with_fixed_terminations()``. Simply rounding
the saved width can select a different terminating layer.
See :doc:`/ctr_film_migration` for a worked conversion, v2 file handling,
prediction checks and guidance on refitting.

Coordinate model
~~~~~~~~~~~~~~~~

The dimensionless ``strain_coupling`` parameter, written :math:`\kappa`,
controls the out-of-plane lattice transition, with
:math:`0\leq\kappa\leq1`.  It does not control whether film and bulk
amplitudes scatter coherently; those amplitudes are always summed as complex
structure factors.  Let :math:`z_{0,m}` be an atom's position on the
independent lattice of material :math:`m`, and let :math:`z_1` be its position
in the fully strain-coupled, zero-offset field.  Strain coupling alone gives
the linear interpolation

.. math::

   z_m(\kappa,0)
   = z_{0,m} + \kappa\left(z_1-z_{0,m}\right).

For the fully strain-coupled discrete profile, every structural layer supplies
its own physical interval.  If :math:`d_{\mathrm{top},i}` and
:math:`d_{\mathrm{bottom},i}` are the upper- and lower-lattice intervals for
layer :math:`i`, the coupled interval is

.. math::

   d_{1,i}
   = P_i d_{\mathrm{top},i}
     + (1-P_i)d_{\mathrm{bottom},i},

and the layer origins are the cumulative sum of these intervals.  The
calculation must therefore accumulate all structural layers independently;
one layer's strain cannot represent a complete multi-layer unit-cell cycle.

The ``offset`` parameter :math:`o` is expressed in fractional lower-bulk
:math:`c` coordinates.  Its physical displacement is

.. math::

   \Delta = o\,c_{\mathrm{bulk}}.

Positive :math:`o` points toward increasing :math:`z`.  Let :math:`P_i` be
the upper-material occupancy at represented interface layer :math:`i`.  The
profile used for the offset field is normalized over the complete represented
statistical support,

.. math::

   \widehat P_i
   = \frac{P_i-P_{\mathrm{deep\ bulk}}}
          {P_{\mathrm{film}}-P_{\mathrm{deep\ bulk}}},
   \qquad
   \widehat P_{\mathrm{deep\ bulk}}=0,\quad
   \widehat P_{\mathrm{film}}=1.

Using this occupancy coordinate, the generated upper- and lower-material
positions are

.. math::

   z_{\mathrm{top}}(\kappa,o)
   &= z_{0,\mathrm{top}}
      + \kappa(z_1-z_{0,\mathrm{top}})
      + \Delta\left[(1-\kappa)+\kappa\widehat{P}(z)\right], \\
   z_{\mathrm{bottom}}(\kappa,o)
   &= z_{0,\mathrm{bottom}}
      + \kappa(z_1-z_{0,\mathrm{bottom}})
      + \Delta\kappa\widehat{P}(z).

The offset terms have a useful decomposition:

.. math::

   u_{\mathrm{top}}(z)
   &= \Delta(1-\kappa) + \kappa\Delta\widehat P(z),\\
   u_{\mathrm{bottom}}(z)
   &= \kappa\Delta\widehat P(z).

The first term is a rigid registry offset between two independent lattices.
The second is a shared displacement field that expands or contracts the
interface as a whole.  Their difference is independent of :math:`z`,

.. math::

   u_{\mathrm{top}}-u_{\mathrm{bottom}}=(1-\kappa)\Delta,

while the shared displacement accumulated from deep bulk to film is

.. math::

   u_\kappa(\mathrm{film})
   -u_\kappa(\mathrm{deep\ bulk})
   =\kappa\Delta.

Equivalently, wherever the occupancy profile is differentiable, the additional
local strain due to the offset is

.. math::

   \epsilon_o(z)
   = \frac{\mathrm{d}u_\kappa}{\mathrm{d}z}
   = \kappa\Delta\frac{\mathrm{d}\widehat P}{\mathrm{d}z}.

This separates three named regimes:

.. list-table::
   :header-rows: 1
   :widths: 18 25 32 25 22

   * - ``strain_coupling``
     - Regime
     - Atomic positions
     - Residual registry offset
     - Shared expansion
   * - ``0``
     - Independent-lattice limit
     - Both materials retain their independent ideal lattice spacings.
     - :math:`\Delta`
     - :math:`0`
   * - ``0.5``
     - Partially strain-coupled interface
     - Half of the strain and offset field is applied.
     - :math:`\Delta/2`
     - :math:`\Delta/2`
   * - ``1``
     - Fully strain-coupled interface
     - Both distributed materials follow the same strain field.
     - :math:`0`
     - :math:`\Delta`

Thus :math:`\kappa=0` is the **independent-lattice limit**,
:math:`0<\kappa<1` is a **partially strain-coupled interface**, and
:math:`\kappa=1` is the **fully strain-coupled interface**.  In the
independent-lattice limit the lower material remains on its bulk lattice and
the upper material remains on its own lattice, translated rigidly by
:math:`\Delta`; there is no strain field.  In the fully strain-coupled limit,
coincident lattices receive identical occupancy-mediated displacements and
therefore remain coincident.  Intermediate strain coupling continuously
partitions :math:`\Delta` between rigid registry and shared interface strain.

The strain-coupled field is anchored to the unstrained deep bulk at the lower
edge of the represented statistical support.  Its accumulated displacement is
propagated upward rather than removed by re-anchoring at the nominal boundary.
The complete Film and all subsequently stacked surface, water, and other
components receive the full :math:`\Delta` translation without a thickness
change.  The fixed sharp-bulk subtraction, semi-infinite bulk, and nominal
statistical boundary remain unchanged.

The conventional epitaxial *relaxation degree* uses the opposite endpoint
direction: :math:`R=0` denotes a pseudomorphic, fully strained layer and
:math:`R=1` a layer at its relaxed lattice constant.  Consequently,
``strain_coupling`` is qualitatively analogous to :math:`1-R`, but it is not
the same model: :math:`\kappa` controls an occupancy-mediated, depth-dependent
out-of-plane coordinate field shared by both interface materials, rather than
a uniform in-plane film lattice parameter.  See `Zhylik et al., Journal of
Applied Crystallography 46, 919--925 (2013)
<https://doi.org/10.1107/S0021889813011907>`_ for the conventional relaxation
definition and its diffraction treatment.

Newly serialized interfaces use the explicit four-column header
``Width/cells Skew/cells StrainCoupling Offset/bulk_frac``.  ``.xtal`` and
``.xpr`` models written by orGUI v1.5.0 used the two-column header
``Width/cells Skew/cells``; these records remain readable and are interpreted
as :math:`\kappa=1` and :math:`o=0`, preserving the fully strain-coupled,
zero-offset model.  Saving the reconstructed model writes the current
four-column form.

The optional companion ``.h5`` file contains fit definitions rather than a
separate crystal model.  A v1.5.0 two-element interface baseline stored there
is likewise expanded to ``[Width, Skew, 1, 0]`` when loaded.  Existing Width
and Skew fit parameters retain their original indices; ``strain_coupling`` and
``offset`` become fit parameters only when explicitly selected.

RuO2 on TiO2 example
~~~~~~~~~~~~~~~~~~~~

The following density profiles use a 15 nm RuO2 film on TiO2 with a 1 nm
Skellam interface width.  The columns use offsets :math:`o=0`, :math:`0.02`,
and :math:`0.17`.  For the TiO2 lower-bulk lattice
:math:`c_{\mathrm{bulk}}=6.5807` Angstrom, these correspond to
:math:`\Delta=0`, :math:`0.13`, and :math:`1.12` Angstrom.  Each column
vertically separates the :math:`\kappa=0`, :math:`\kappa=0.5`, and
:math:`\kappa=1` densities.
Gray is the summed density, blue is the TiO2 contribution including the
semi-infinite bulk and lower-interface correction, and orange is the RuO2
interface-plus-film contribution.

.. figure:: /_static/epitaxy_strain_coupling_offset_density.png
   :alt: RuO2 on TiO2 interface densities and shared displacement profiles for three offsets and three strain-coupling values.
   :align: center
   :width: 100%

   Strain coupling partitions the physical offset into rigid registry and
   shared interface expansion.  Arrows above the density panels indicate the
   full bulk-to-film displacement :math:`\Delta`.  The lower panels show the
   shared displacement :math:`u_\kappa(z)` obtained from the generated
   lower-material domain transforms; its film-side plateau is
   :math:`\kappa\Delta`.

The :math:`\kappa=0` density peaks show two independently periodic lattices:
the TiO2 peaks retain the lower-bulk spacing, while the RuO2 peaks retain the
RuO2 film spacing and are shifted rigidly by :math:`\Delta`.  No density
feature is bent into a strain field.  At :math:`\kappa=1` the offset is
accumulated through the occupancy profile, so both distributed materials
follow the same displacement and the lower-panel curve rises from zero to
:math:`\Delta`.  The :math:`\kappa=0.5` row is the exact intermediate case:
half of the offset remains as registry separation and half appears as a
measurable expansion of the interface.

The lower curves are plotted at the represented lower-material layer
positions rather than inferred from peak maxima.  They therefore provide a
direct diagnostic of the coordinate transforms used by ``F_uc``,
``zDensity_G``, and the optical profile.

.. toctree::
   :hidden:

   /ctr_film_migration
