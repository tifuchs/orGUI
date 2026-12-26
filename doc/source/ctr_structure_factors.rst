CTR structure-factor normalization
==================================

The kinematic methods ``F`` and ``F_uc`` return complex scattering amplitudes
in electrons. Follow the calculation from a single unit cell to a complete
crystal and compare the result with squared structure factors and reflectivity.

.. warning::

   This convention changes amplitudes produced by older releases that divided
   unit-cell factors by area or volume. Legacy reference amplitudes and fitted
   experimental scale factors must be migrated by the corresponding constant
   normalization factor. Intensities change by the square of that factor.

.. _ctr-amplitudes:

From a unit cell to a diffraction rod
-------------------------------------

Unit-cell amplitudes
~~~~~~~~~~~~~~~~~~~~

``UnitCell.F_uc`` returns

.. math::

   F_{\mathrm{uc}}(\mathbf{Q})
   = c_{\mathrm{uc}} \sum_i o_i f_i(\mathbf{Q})
     \exp\left(i\mathbf{Q}\cdot\mathbf{r}_i\right),

including coherent-domain occupancies and displacement factors. No unit-cell
area or volume normalization is applied.

``Film.F_uc`` and ``PoissonSurface.F_uc`` sum their generated layer amplitudes
and return electrons for one lateral unit cell of their source
``UnitCell``.

Semi-infinite bulk amplitude
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``UnitCell.F_bulk`` sums ``UnitCell.F_uc_bulk_direct`` over an infinite stack
of downward crystal repeats using a closed-form
geometric series with attenuation:

.. math::

   F_{\mathrm{bulk}}(\mathbf{Q})
   = \frac{F_{\mathrm{uc,bulk}}(\mathbf{Q})}
     {1 - \exp\left(-i\mathbf{Q}\cdot\mathbf{T} - \eta\right)},

Here :math:`\mathbf{T}` is ``UnitCell.repeat_cartesian`` in Angstrom and
:math:`\mathbf{Q}` is in inverse Angstrom. ``atten`` is the empirical,
dimensionless amplitude-decay exponent per reference-cell out-of-plane repeat;
:math:`\eta` is its conversion to this bulk repeat, using
``atten * abs(refHKLTransform[2, 2])``. The
:doc:`RuO2/TiO2 kinematical-attenuation tutorial
<dwba/kinematic_attenuation>` shows how to derive it from the DWBA
wavevectors at fixed incidence and how to determine the corresponding
minimum reliable exit angle and :math:`L` range.

For ``stacking_translation=(sx, sy, 1)``, the repeat phase is
:math:`2\pi(h_{\mathrm{bulk}}s_x+k_{\mathrm{bulk}}s_y+l_{\mathrm{bulk}})`.
These reciprocal indices are obtained *after* conversion from the reference
unit cell via ``refHKLTransform @ (h, k, l)``. With the legacy default
``(0, 0, 1)``, the phase reduces to :math:`2\pi l_{\mathrm{bulk}}`.
The same coordinate transform phases the motif, so basis conversion and the
repeat phase are each applied once.

.. warning::

   Versions up to and including v1.5.0 used the raw, untransformed ``l`` in
   this denominator instead of the reference-transformed index. This was only
   correct when ``refHKLTransform``'s third row equals ``(0, 0, 1)``, i.e.
   only when the bulk cell's own out-of-plane reciprocal axis exactly
   coincides with the reference cell's, in both direction and length. Since
   ``refHKLTransform = B_mat_inv @ rotMatrix @ uc.B_mat`` (see
   ``UnitCell.setReferenceUnitCell``), this held only for the default case of
   a component using its own bulk cell as the reference (no ``reference_uc``
   set). Any explicit ``reference_uc`` whose out-of-plane reciprocal axis
   differs from the bulk's was affected — including a plain scale difference
   between the reference and bulk out-of-plane axis length, not only a
   rotated or reindexed reference.

Crystal composition
~~~~~~~~~~~~~~~~~~~

``SXRDCrystal`` automatically uses its bulk unit cell as the reciprocal-space
and lateral-area reference unless ``reference_uc`` is supplied explicitly.
The constructor propagates that reference to every source and generated layer
unit cell.

For each crystal component :math:`j`, ``SXRDCrystal.F`` evaluates

.. math::

   F_{\mathrm{crystal}}
   = \frac{A_{\mathrm{ref}}}{A_{\mathrm{bulk}}}F_{\mathrm{bulk}}
     + \sum_j
       w_j d_j
       \frac{A_{\mathrm{ref}}}{A_j}F_j ,

where:

* :math:`A_{\mathrm{ref}}` is ``reference_uc.uc_area``;
* :math:`A_j` is the component ``uc_area``;
* :math:`w_j` is the dimensionless crystal-component weight;
* :math:`d_j` is a dimensionless coherent-domain occupancy.

Thus ``SXRDCrystal.F`` returns electrons per reference lateral cell and is
invariant when a component is replaced by an equivalent in-plane supercell.
No illuminated footprint, detector response, or experimental scale factor is
included. Calculated intensity is proportional to
:math:`|F_{\mathrm{crystal}}|^2`.

Amplitudes, squared structure factors, and reflectivity
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Four quantities appear along the CTR path and are deliberately not
interchangeable.

``F``
   The coherent complex structure factor returned by
   :meth:`~orgui.datautils.xrayutils.CTRcalc.SXRDCrystal.F`, in electrons per
   lateral cell of the reference unit cell.  It carries a phase.

``F2``
   The squared structure factor
   :meth:`~orgui.datautils.xrayutils.CTRcalc.SXRDCrystal.F2`, equal to
   ``abs(F) ** 2`` for a coherent crystal, in the squared units of ``F``.  It
   is real and nonnegative and carries no phase.

``r``
   The optical reflection amplitude of the DWBA path, a dimensionless complex
   ratio formed from the electron-density profile.

``R``
   Reflectivity, the dimensionless intensity ratio ``abs(r) ** 2``.

None of these is detector counts.  Incident flux, illuminated footprint,
polarization and Lorentz factors, detector response, acquisition time,
background, and the fitted experimental scale all sit outside them.

An incoherent model has a ``F2`` but no ``F``: a mixed state has no unique
complex amplitude, so requesting one is a category error rather than a
missing feature.  ``F2`` never changes meaning with the optimizer mode; a
reflectivity is returned from a separately named boundary, never from a
method called ``F2``.

Distorted-wave Born approximation
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The DWBA calculation, observable-amplitude conventions, comparison with the
kinematical CTR, and worked RuO2/TiO2 tutorial are documented in
:doc:`dwba`.

Related guides
--------------

.. _film-structure-and-epitaxy:
.. _surface-roughness-and-termination:
.. _domains-water-and-film-dissolution:

To :doc:`build a crystal model <surface_xray_scattering/models>`, start
with the :ref:`film stack <ctr-film-structure>`, then choose the
:ref:`surface termination <ctr-surface-structure>` and
:ref:`domain populations <ctr-domains>`.

.. _measured-intensities-and-structure-factors:
.. _fitting-ctr-measurements:
.. _repeated-calculations-and-fit-performance:

For :doc:`structure refinement <surface_xray_scattering/refinement>`,
check the :ref:`measured quantity <ctr-measurements>` before
:ref:`fitting the rods <ctr-fitting>`. For repeated fits, see
:ref:`caching and thread settings <ctr-performance>`.
