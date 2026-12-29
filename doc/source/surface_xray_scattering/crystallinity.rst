.. _ctr-crystallinity:

Crystallinity and occupancy
===========================

``UnitCell.crystallinity`` is a dimensionless coherent amplitude fraction
between zero and one, defaulting to one. It multiplies kinematic unit-cell
and bulk amplitudes once unless a structural layer overrides it. An isolated
contribution's intensity therefore scales with its square; interference with other components remains coherent.
This parameter does not model diffuse scattering or an incoherent crystalline
volume fraction.

Crystallinity leaves atomic occupancies, physical density helpers
(``zDensity_G`` and ``zDensity_G_asbulk``), and optical profiles unchanged.
In DWBA the reference index :math:`n_0(z)`, absorption, distorted fields, and
reference reflection amplitude remain fixed. For each generated material
record :math:`u`, the contrast is

.. math::

   \Delta\rho_u(c_u) = c_u(\rho_u^{\mathrm{at}}-\bar\rho_u),
   \qquad
   F_{\mathbf h,u}(c_u)
   = c_u\left(A_u-R_u\right).

Here :math:`A_u` and :math:`R_u` are the crystalline atomic and planar-reference
matrix elements under the same wavefields. DWBA diagnostics report
``F_atomic`` as the effective density amplitude
:math:`c_u A_u+(1-c_u)R_u`, and ``F_reference`` as the unchanged :math:`R_u`.
Their difference remains ``F_h``. At zero crystallinity that record has no
contrast, while its optical contribution remains present. The specular
reference reflection and any other crystalline components still scatter.

Cell and layer parameters
-------------------------

Set the property on the source material cell, or register it for fitting:

.. code-block:: python

   film_cell.crystallinity = 0.7
   film_cell.addCrystallinityParameter(
       name="film_order", limits=(0.0, 1.0)
   )

Use structural-layer overrides when order varies within a cell:

.. code-block:: python

   film_cell.setLayerCrystallinity(2, 0.3)
   film_cell.addCrystallinityParameter(layer=2, name="layer_2_order")
   film_cell.getLayerCrystallinity(2)  # 0.3, replacing the cell default
   film_cell.setLayerCrystallinity(2, None)  # resume the default/inherited value

``layer_crystallinity`` returns a copy of the explicit overrides;
``crystallinity_layers`` lists the available structural order IDs. These are
independent of optical slab discretization. Both atomic and reference matrix
elements are weighted by the same layer value:

.. math::

   F_{\mathbf h,u} = \sum_j c_{u,j}(A_{u,j}-R_{u,j}).

The reported ``F_reference`` remains :math:`\sum_j R_{u,j}` and
``F_atomic`` is :math:`\sum_j[c_{u,j}A_{u,j}+(1-c_{u,j})R_{u,j}]`.
The frozen reference retains each structural layer's density share, including
when several contributions share one optical medium. Changing layer order
reuses prepared wavefields, including inside a DWBA fit batch.

Generated Film and interface layers follow their source cell live, including
after deep copying a model for fitting. Poisson surface terminations follow
the supplied surface cell, or their individual cells in an explicit
termination bank. Use separate source cells to fit the film and interface
independently; sharing a source cell also shares its crystallinity.

Replacement and etching subtract material with the crystallinity of the
underlying source, independently of the crystallinity of the added material:

.. math::

   \Delta F = c_{\mathrm{added}}D_{\mathrm{added}}
              -c_{\mathrm{removed}}D_{\mathrm{removed}}.

Without overrides, zero crystallinity of a surface termination suppresses the
entire exposed slab represented by that cell. A layer override changes only
that structural group's contrast. Layer order IDs follow the atoms through
layered translations and are retained when ``as_surface_termination`` collapses
the stacking labels; inspect ``crystallinity_layers`` on the source slab.
Generated termination banks inherit subsequent source-layer edits live.
Supercells assign order IDs to their repeated structural layers. Signed
records from independently ordered materials remain separate even when their
atomic structures are identical.

Optical planes and saved models
-------------------------------

The stacking origin of a layer can mark its lower boundary. When all atoms
lie strictly inside the interval from that origin to the next, XRR and DWBA
place the optical center at their mean height weighted by occupancy and the
real forward scattering factor. A motif on or spanning the origin retains
the declared center. Stacking and atomic coordinates remain unchanged.
When several contributions share a stacking position, their signed integrated
dispersion determines the mean plane height after substrate replacement.

Whole-cell terminations retain their physical internal optical planes separately
from the collapsed stacking selector. Each group contributes its own planar
forward-scattering inventory in electrons per square Angstrom, including the
absorptive part. When strain or coincident-plane merging changes the assembled
slab widths, the reference density is normalized to those widths to conserve
that inventory. This applies to finite substrate repeats, interface planes,
film layers and terminations. The same construction supplies the crystal
optical profile and the frozen DWBA group shares. Consequently, replacing
ordered material by its planar reference conserves the group's electron
content.

At an epitaxial interface, incomplete strain coupling can place the two
materials at different depths for the same structural layer. XRR and DWBA
use their occupancy-weighted mean depth as the shared optical plane. Each
material's contribution is translated from that plane to its physical depth
by integrating the difference between two slabs of equal strained thickness
in Angstrom. This redistribution conserves the plane's areal contribution
and tends to zero as the two lattices register. The registered profile is
therefore recovered continuously at full coupling. Atomic CTR calculations
use the original material coordinates.

Native ``.xtal`` and ``.xpr`` files store ``optical_plane:`` records containing
the order-group ID, fractional origin and fractional thickness. Older saved
terminations with surviving ``crystallinity_layers:`` labels recover internal
origins from the groups' mean atomic z coordinates. If the original structural
origins differed from those means, regenerate the termination bank from its
source cell. For legacy terminations missing both kinds of metadata, orGUI
recovers the plane assignments if each saved atom matches a unique site of
the underlying film termination by species and fractional coordinates.
Occupancies and fitted displacement parameters remain those of the saved
termination. An ambiguous or reconstructed multilayer termination needs explicit
plane assignments; orGUI warns when it retains the single-plane fallback.
Earlier DWBA fits using collapsed multi-plane
references need reevaluation; their fitted crystallinity values cannot be
assumed to represent mass-conserving conversion fractions. The atomic kinematic
structure-factor convention is unchanged by this optical correction.

Native text models store a ``crystallinity:`` line per cell, optional
``layer_crystallinity:`` overrides, and ``crystallinity_layers:`` atom labels
when needed to preserve transformed or collapsed groups. Fit-settings
dictionaries and HDF5 files also preserve the default, layer overrides and fit
parameters, bounds, and uncertainty. Older models without this field load with
crystallinity one. ``clearParameters()`` removes the fit definition while
retaining the current crystallinity value.

Independent order and occupancy profiles
----------------------------------------

``PoissonSurface``, ``SkellamSurface`` and ``EpitaxyInterface`` can own independent
``CrystallinityProfile`` objects. In a stack with a rough surface, construct
the surface with ``boundary=LegacySurfaceBoundary()`` from ``CTRfilm`` to use
these profiles. The default :ref:`finite boundary <ctr-dissolution>` rejects
depth-dependent order on the surface and its underlying interfaces.
The existing probability distribution still
sets material occupancy. The added profile sets coherent order as a function
of depth from the **local** surface or interface boundary. Both profiles can
therefore coexist and be fitted independently.

For a surface whose top occupied structural layer is :math:`H`, a film layer
:math:`j` has local depth :math:`d=H-j`. Its material and coherent weights are

.. math::

   p_j = \sum_H P(H)\,\mathbf{1}_{j\leq H}, \qquad
   w_j = \sum_H P(H)\,\mathbf{1}_{j\leq H}\,C(H-j).

Occupancy is counted once. Order applies only to the material present in
each terrace state; the final amplitudes are averaged over those states.
Within an exposed termination slab, depth counts its internal structural
layers down from the top. The same recovery continues into the immediately
underlying ``Film``. Bulk and other stack components retain their own order.
Flat-height states used for incoherent intensity averaging carry this same
local-depth profile.

The profile is a cumulative distribution of recovery depths:

.. math::

   C(d)=c_{\min}+(1-c_{\min})P(D\leq d-d_0).

``minimum`` is a dimensionless amplitude fraction; depth zero is the first
occupied structural layer beside the local boundary. Poisson parameters and
``depth_offset`` use structural-layer counts. Skellam ``width`` retains its
existing unit-cell convention, converted using the host's layer count.
For example, deterministic recovery at depth two suppresses the first two
layers and recovers at the third. The result multiplies each material's
existing cell or layer crystallinity. Optical density and :math:`n_0` stay
unchanged.

.. code-block:: python

   from orgui.datautils.xrayutils.CTRcalc import CrystallinityProfile
   from orgui.datautils.xrayutils.CTRdistributions import PoissonProfile

   # surface.profile continues to control the distribution of terrace heights.
   order = surface.setCrystallinityProfile(
       CrystallinityProfile(PoissonProfile(2.0, alpha=0.5), minimum=0.2)
   )
   order.addFitParameter("mean_change", name="disorder_depth", limits=(0, 5))
   order.addFitParameter("minimum", name="surface_order", limits=(0, 1))

The setter copies the supplied object and returns the owned profile. For
an interface, use ``side="top"`` and ``side="bottom"`` to attach independent
profiles on either side of the same fluctuating boundary. Depth increases
away from that boundary into each material. Use distinct fit names for
independent parameters; the existing shared-name fitting convention still
applies. Passing ``None`` detaches a profile.

Interface recovery must reach unity, within the distribution tail tolerance,
before the represented interface support ends. Choose ``fixed_ucs`` large
enough for the entire intended fitting range; a profile that exceeds this
support raises ``ValueError`` instead of silently truncating the disorder.
Height/boundary sums use the occupancy distribution's retained support and
tail tolerance. Adding or removing a profile changes DWBA record layout and
requires preparing again. Changing its fitted values within the supported
range can reuse the frozen optical fields.

Text models save ``crystallinity_profiles:`` metadata. HDF5 companions also
preserve fit parameters, bounds and uncertainties. Models without the new
metadata retain their existing amplitudes.
