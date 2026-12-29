.. _ctr-surface-structure:

Surface roughness and termination
=================================

Surface structure on a rough Film
---------------------------------

A ``PoissonSurface`` is stacked immediately above a ``Film`` and replaces the
Film structure only on the fraction that is truly exposed. The following
expressions describe a Film thick enough to supply the full termination
slab at every represented height. See :ref:`ctr-dissolution` for thinner
states and complete exhaustion. Let
:math:`\theta_i` be the cumulative material occupancy of structural layer
:math:`i`, ordered from bottom to top.  Its exposed surface occupancy is

.. math::

   s_i = \theta_i - \theta_{i+1},

where the occupancy above the highest represented layer is set to zero.  The
part of layer :math:`i` that is covered by another layer remains Film material
with occupancy

.. math::

   c_i = \theta_i - s_i.

The sharp Film already supplies occupancy :math:`\chi_{i<0}` below its nominal
boundary.  Before applying a reconstructed surface structure,
``PoissonSurface`` adds the rough-Film correction

.. math::

   \Delta F_{\mathrm{rough}}
   = \sum_i \left(\theta_i-\chi_{i<0}\right)F_{\mathrm{Film},i}.

The exposed fraction is subsequently replaced by a termination-specific
surface slab as described below.  Film and surface structures can consequently
occur at the same terrace height on complementary lateral fractions.

.. figure:: /_static/poisson_surface_occupancies.svg
   :alt: Stacked bars of covered Film and exposed surface occupancy versus structural-layer offset.
   :align: center
   :width: 92%

   Occupancy decomposition for ``PoissonProfile(mean_change=2, alpha=0.5)``.
   Each bar has total height :math:`\theta_i`; its orange segment is the true
   surface fraction :math:`s_i`, and its blue segment is covered Film
   :math:`c_i`.

Termination-specific relaxed surface slabs
------------------------------------------

A reconstructed surface generally does not repeat the bulk layer cycle.  The
``layer`` column therefore has a narrower meaning for a surface slab: it
selects the Film termination to which the *complete slab* belongs.  Internal
planes of that slab are distinguished by their z coordinates, not by cycling
layer identifiers.  ``UnitCell.as_surface_termination`` makes this explicit by
assigning one termination identifier to every atom and setting
``layer_behavior="select"``.  Selection masks an inactive cell during the
calculation; it does not overwrite atomic occupancy fit parameters.

A ``PoissonSurface`` owns exactly one complete unit cell for every member of
the underlying Film's primitive stacking cycle.  For a two-layer RuO2 Film,
this means two termination cells regardless of how many bulk cells deep each
surface slab is.  The surface-normal length of every termination cell may be
an integer multiple of the Film c axis, while its lateral lattice constants and
lattice angles must match the Film.

Surface-supercell generation example
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``CTRutil.generate_surface_termination_cells`` automates the affine cycling,
top-plane selection, naming, and whole-slab relabeling.  For example, a
two-cell-deep RuO2 slab and both of its surface terminations can be built as

.. code-block:: python

   from orgui.datautils.xrayutils.CTRdistributions import PoissonProfile
   from orgui.datautils.xrayutils.CTRfilm import PoissonSurface
   from orgui.datautils.xrayutils.CTRutil import (
       generate_surface_termination_cells,
   )

   slab = ruo2_surface.supercell((1, 1, 2), symmetry="independent")
   terminations = generate_surface_termination_cells(
       slab,
       ruo2_film,
       name_template="RuO2_termination_{layer:g}",
   )

   surface = PoissonSurface(
       terminations,
       profile=PoissonProfile(mean_change=-0.55, alpha=0.5),
   )

Here ``ruo2_film`` may be the underlying ``Film``, its ``UnitCell``, its
``LayerCycle``, or simply the ordered tuple ``(1, 2)``.  The number of internal
layers in ``slab`` must be an integer multiple of this primitive Film-cycle
length.  ``symmetry="independent"`` gives repeated copies independent Wyckoff
sites; use ``symmetry="preserve"`` when all repeats should retain shared
symmetry parameters.

The helper chooses which original plane is at the top of each generated slab
and then assigns the complete slab to that Film-cycle state.  Atoms at the
selected top plane can consequently be relaxed independently of their former
internal layer numbers.  The returned termination cells are separate objects
and can carry independent coordinate, displacement-factor, occupancy, and
Wyckoff fit parameters.  The same mapping contract can be consumed by other
surface-roughness models; it is not specific to ``PoissonSurface``.

At exposed terrace :math:`i`, let :math:`t_i` be the corresponding Film-cycle
termination.  CTRcalc generates a bulk-reference slab with the same depth and
alignment as the selected surface slab and adds

.. math::

   \Delta F_{\mathrm{termination}}
   = \sum_i s_i
     \left(
       F_{\mathrm{surface\ slab},t_i}
       - F_{\mathrm{Film\ slab},t_i}
     \right).

Thus a multi-layer relaxed slab replaces, rather than duplicates, the same
depth of Film material.  If every termination slab is identical to its Film
reference, including crystallinity, this term cancels numerically in
``F_uc``, ``zDensity_G``, and the
optical profile.  A zero-width distribution selects and replaces only the
single sharp termination.

The immediately underlying ``Film`` and its current stacking phase are inferred
when ``SXRDCrystal`` applies stacking; no Film reference is serialized.
Termination banks are stored in ``.xtal`` and ``.xpr`` files as
``TerminationUnitCell <layer> <name>`` sections.  A legacy single ``UnitCell``
surface remains readable and is expanded automatically into one termination
variant per Film-cycle state.

Recentered Skellam surface roughness
------------------------------------

``SkellamSurface`` adds two-sided integer-layer roughness to a ``Film`` with a
fixed mean displacement before finite-film exhaustion. Its basis is
``[t, k_up, k_down, offset]``:
time is in seconds, each rate is in inverse seconds for a single structural-layer
event, and ``offset`` is the target mean displacement in structural layers.
All parameters are fixed until selected for fitting. For a single snapshot,
fix the measured time: only the products ``k_up*t`` and ``k_down*t`` are
independently determined by the profile.

For independent Poisson variables, define

.. math::

   X &= N_+ - N_-, \qquad N_\pm\sim\mathrm{Poisson}(k_\pm t),\\
   s &= \mathrm{offset} - (k_+-k_-)t,\qquad m=\lfloor s\rfloor,
        \quad f=s-m,\\
   H &= X+m+B,\qquad B\sim\mathrm{Bernoulli}(f).

The independent Bernoulli variable mixes two adjacent integer translations.
Atomic planes retain their crystallographic positions. The parent distribution
has mean and variance

.. math::

   \langle H\rangle=\mathrm{offset},\qquad
   \operatorname{Var}(H)=(k_++k_-)t+f(1-f).

In the parent distribution, layer :math:`n` is filled when :math:`H>n` and is
exposed when :math:`H=n+1`. At zero offset the summed occupancy correction to the
sharp Film boundary is zero. This conserves physical mass when each transported
layer has the same inventory per lateral area. Alternating chemically different
layers, modified terminations, and attached water do not acquire elemental mass
conservation merely from recentering the height distribution. Unequal physical
layer spacings also distinguish mean layer displacement from geometric mean
height; stacking retains the existing nominal average-layer-spacing convention.

This is a recentered family of profiles, not the solution of a conservative
transport equation. Evaluating at two successive times is not generally
equivalent to evaluating once at their sum. Integer centering crossings are
continuous but can introduce corners in fit derivatives. Interpolation adds
at most 0.25 layers squared of variance.

.. code-block:: python

   import numpy as np
   from orgui.datautils.xrayutils.CTRcalc import (
       Film, RecenteredSkellamProfile, SkellamSurface, SXRDCrystal,
   )

   # bulk_cell and surface_cell are existing UnitCell objects.
   film = Film(surface_cell, width_layers=80, name="film")
   surface = SkellamSurface(
       surface_cell,
       profile=RecenteredSkellamProfile(t=1.0, k_up=0.2, k_down=0.7),
       name="surface",
   )
   crystal = SXRDCrystal(bulk_cell, film, surface, stacking=np.array([1, 2]))
   surface.addFitParameter("k_up", limits=(0, 1), name="up_rate")

By default, the entire lower tail at or below the exhaustion boundary
accumulates at the exhausted state. This can change the realized mean and
variance. See :ref:`ctr-dissolution` for the removable inventory and numerical
support. With ``boundary=LegacySurfaceBoundary()`` from ``CTRfilm``, the surface
rejects etching support extending below its underlying Film.
``tail_probability`` and ``moment_tolerance`` bound omitted probability and
absolute first moment in structural layers, respectively. Both default to
``1e-10``.

When ``k_up=0``, the raw profile is negative Poisson. With
``lam=k_down*t`` the recentered profile is exactly equivalent to
``PoissonProfile(-lam, alpha=1, offset=lam+offset)``. The opposite one-sided
limit is ``PoissonProfile(lam, alpha=1, offset=offset-lam)`` for ``lam=k_up*t``.
Zero time and zero offset recover the sharp surface. The existing
``PoissonSurface`` and interface ``SkellamProfile`` retain their definitions.

``SkellamSurface`` supports complete termination banks, attached water,
native text/HDF5 saves, fitting, and coherent kinematical/DWBA evaluation.
Local-depth crystallinity profiles require ``LegacySurfaceBoundary()``.
To average large height domains in intensity, use
``SurfaceHeightDomains(crystal, surface="surface", incoherent_fraction=...)``
from ``CTRincoherent``. This wrapper accepts either surface family and has the
same complete-crystal averaging convention as ``PoissonHeightDomains``.
Native DWBA height-domain averaging supports shared and state-specific optical
references; see :ref:`dwba-height-domains`.

The executable example ``examples/CTR/recentered_skellam_surface.py`` compares
flat, symmetric, asymmetric, and one-sided profiles and their coherent CTRs,
and prints the coverage-conservation residual for each case.

Named sublattices and parallel terminal films
---------------------------------------------

``UnitCell.define_sublattices`` names disjoint, exhaustive selections of
canonical atom rows. The selections retain the complete parent structural
cycle, including planes without selected atoms. A LaO selection therefore
does not change the layer spacing by omitting the NiO2 atoms between its planes.
Indices in the definition refer to the parent atom table; atomic fit indices
on a selection are local to that selection.

``SublatticeFilm`` combines any number of parallel Film/surface branches.
Every branch receives the same incoming epitaxial interface and lattice
geometry, while its nominal width and surface profile can differ. It must be
the terminal crystalline component: its fronts do not define one outgoing
termination for another epitaxial layer.

For a parent ``lno`` whose first two sites form LaO and remaining three sites
form NiO2, the constructor is:

.. code-block:: python

   import numpy as np
   from orgui.datautils.xrayutils.CTRcalc import SXRDCrystal
   from orgui.datautils.xrayutils.CTRfilm import (
       EpitaxyInterface, Film, PoissonSurface, SkellamSurface, SublatticeFilm,
   )
   from orgui.datautils.xrayutils.CTRdistributions import (
       PoissonProfile, RecenteredSkellamProfile,
   )

   parts = lno.define_sublattices({"LaO": [0, 1], "NiO2": [2, 3, 4]})
   film = SublatticeFilm({
       "LaO": (
           Film(parts["LaO"], width_layers=40),
           SkellamSurface(parts["LaO"], profile=RecenteredSkellamProfile(
               t=1, k_up=0.3, k_down=0.2))),
       "NiO2": (
           Film(parts["NiO2"], width_layers=40),
           PoissonSurface(parts["NiO2"], profile=PoissonProfile(
               mean_change=-0.8, alpha=0.2))),
   }, name="film")
   interface = EpitaxyInterface(lno, substrate, name="interface")
   xtal = SXRDCrystal(substrate, interface, film,
                      stacking=np.array([1, 2]))
   xtal.setEnergy(10000.)  # eV

   xtal["film"]["LaO"]["surface"].addFitParameter(
       "k_up", limits=(0, 2), name="lao_up")
   xtal["film"]["NiO2"]["unitcell"].addFitParameter(
       ([0], ["oDW"]), limits=(0, 2), name="nio2_dw")

Both branches count widths and surface offsets in the **parent structural
layers**, even when a branch occupies only one plane per cycle. Atomic lengths
retain the usual Angstrom convention. Branches are additive material parts;
their populations are not normalized as alternative crystal domains.
``xtal["film"]["LaO"]["film"]`` addresses the finite Film, and
``xtal["film"]["LaO"]["unitcell"]`` addresses its atomic selection.
Named selections also work on an ordinary cell, for example
``xtal["bulk"]["SrO"]`` after defining a partition of that substrate.
Selection atom arrays are read-only snapshots; use fit parameters or
``selection.set_atom_values(atoms, parameters, values)`` for indexed edits.

For a RuO2 source cell, the same construction can use species selections:

.. code-block:: python

   parts = ruo2.define_sublattices({
       "Rulatt": np.flatnonzero(np.asarray(ruo2.names) == "Ru"),
       "Olatt": np.flatnonzero(np.asarray(ruo2.names) == "O"),
   })

Pass these selections to the same Film/surface constructor. This recipe assumes
the source uses the exact species labels ``Ru`` and ``O``; ionic or custom
labels require corresponding selections. LaO/NiO2 instead requires explicit
site or plane membership because oxygen belongs to both sublattices.

The material assembler first establishes the complete layer geometry, then
selects atomic records by site provenance. Kinematic scattering, physical
density, optical profiles and DWBA consume that same material. DWBA uses one
optical stack and wavefield for the summed sublattices. XRR and DWBA
average each branch's optical constants over its terrace heights before
summing the site contributions. The substrate and protected material
enter once. Branches with identical geometry and height distributions
therefore reproduce the unsplit film. Finite exhaustion
removes only the selected upper-material inventory, preserving siblings and
the lower substrate or film. Branch surfaces use finite boundaries; legacy
unbounded boundaries and independently attached water are not supported.
The group supports the native UnitCell, Film, PoissonSurface and SkellamSurface
models. Arbitrary overridden evaluators or custom layer generators cannot be
represented by this atomic descriptor and are rejected. Define named selections
after choosing the source atom topology; redefining them invalidates existing
branches, while supported reordering and supercells remap their memberships.

Different roughness marginals define the mean atomic material. They do not
specify correlations between realized branch heights. For an explicit
configuration use ``xtal.sublattice_height_state(component="film",
indices={"LaO": 0, "NiO2": -1})``; it returns a detached native crystal usable
by the existing calculators. Computing incoherent intensities or averages of
configuration-dependent fields additionally requires explicit probabilities
for the joint configurations. A single-surface height wrapper cannot infer
that joint distribution.

Version 3 native model files retain one parent atom table, branch memberships,
widths and surface definitions, and references to the shared interface cells.
Optional HDF5 companions retain the corresponding fit settings. Existing files
without sublattices keep their earlier format and behavior. See the runnable
synthetic example ``examples/CTR/sublattice_film_example.py``. The complete
model benchmark is ``benchmarks/ctr_sublattices/model_performance.py``; its
reported overhead includes material assembly and native scattering, rather
than only indexing or individual atom-kernel dispatch.

See :ref:`api-ctr-surfaces` for the surface classes and :ref:`ctr-domains`
for averaging over terrace heights.
