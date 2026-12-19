# /*##########################################################################
#
# Copyright (c) 2020-2024 Timo Fuchs
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in
# all copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
# THE SOFTWARE.
#
# ###########################################################################*/
__author__ = "Timo Fuchs"
__copyright__ = "Copyright 2020-2024 Timo Fuchs"
__license__ = "MIT License"
__version__ = "1.2.0"
__maintainer__ = "Timo Fuchs"
__email__ = "tfuchs@cornell.edu"

import copy
import numpy as np
from .. import util
import re
import json
import warnings
from collections.abc import Mapping
from dataclasses import asdict, dataclass, field
# random.seed(45)


from .CTRutil import (
    _ensure_contiguous,
    generate_surface_termination_cells,
    next_skip_comment,
    LinearFitFunctions,
)
from .CTRoptics import combine_profiles, _without_empty_bookkeeping
from .CTRcrystallinity import CrystallinityProfile, _bound_cell

from .CTRuc import (
    UnitCell, WaterModel, _coherent_domain_arrays, _ctr_accel_module,
    ctr_accel_enabled,
)
from ._CTRfit_cache import _fit_cache, _native_material_grid
from .CTRdistributions import (
    DEFAULT_MOMENT_TOLERANCE,
    DEFAULT_TAIL_PROBABILITY,
    HeightSupport,
    PoissonProfile,
    RecenteredSkellamProfile,
    SkellamProfile,
)
from .CTRstacking import (
    LayerCycle,
    LayerState,
    LayerTransition,
    resolve_upper_start,
)
from ._CTRsublattice import Sublattice, SublatticeFilm, _select_cell  # noqa: F401


def _material_factor(owner, cells, h, k, ell, compute):
    """Reuse the sum of the resolved scattering cells of one placed component."""
    cache = _fit_cache.get()
    if cache is not None:
        cells = tuple(cells)
        if cells and all(type(c) is UnitCell and c._fit_cacheable() for c in cells):
            states = getattr(owner, "_prepared_fit_states", None)
            if states is None:
                states = _material_states(cells)
            with _native_material_grid(h, k, ell) as grid:
                key = (type(owner), compute, owner.uc_area, states, grid)
                return cache.evaluate(key, compute, owner, cells, h, k, ell, states)
    return compute(owner, cells, h, k, ell)


def _material_states(cells):
    return tuple(cell._fit_atomic_state(*cell._scattering_domains(),
                                        cell._coherent_basis()) for cell in cells)


def _batch_amplitude(owner, cells, h, k, ell, states, interface_area=None):
    """Sum native finite cells in electrons, retaining interface area ratios."""
    # Only _material_factor supplies states, after checking every cell for
    # custom evaluators. Leave custom owners on their original cell path.
    supported = (Film, EpitaxyInterface, SkellamSurface, PoissonSurface)
    if states is None or len(cells) < 2 or type(owner) not in supported:
        return None
    kernel = getattr(_ctr_accel_module(), "finite_cell_sum", None)
    if kernel is None or not _fit_cache.get()._prefer_batch(owner, states):
        return None
    terms = []
    for cell in cells:
        basis, factors, _, order = cell._coherent_basis()
        matrices, weights = _coherent_domain_arrays(*cell._scattering_domains())
        # Interface cells contribute electrons per their own lateral area
        # (angstrom squared), converted to the lower cell's area in order.
        areas = (1., 1.) if interface_area is None else (interface_area, cell.uc_area)
        terms.append((basis, factors, cell.refHKLTransform, cell.B_mat, cell.R_mat,
                      cell.R_mat_inv, matrices, weights, order, *areas))
    return kernel(h, k, ell, terms)


def _layer_sum(owner, cells, h, k, ell, states=None):
    result = _batch_amplitude(owner, cells, h, k, ell, states)
    if result is not None:
        return result
    amplitude = np.zeros_like(ell, dtype=np.complex128)
    for cell in cells:
        amplitude += cell.F_uc(h, k, ell)
    return amplitude


def _cyclic_layer_order(layer_ids, below_layer):
    layer_ids = np.asarray(layer_ids)
    if below_layer == -1:
        start = 0
    else:
        matches = np.flatnonzero(layer_ids == below_layer)
        if matches.size == 0:
            raise ValueError(
                f"Layer {below_layer} is not present in cyclic layer sequence {layer_ids.tolist()}."  # noqa: E501
            )
        start = (matches[0] + 1) % len(layer_ids)
    indices = np.roll(np.arange(len(layer_ids)), -start)
    return layer_ids[indices], indices


def _unwrapped_layer_positions(layer_positions, order):
    positions = np.asarray(layer_positions)[order].astype(np.float64)
    if positions.size == 0:
        return positions
    positions = np.copy(positions)
    for i in range(1, len(positions)):
        while positions[i] <= positions[i - 1]:
            positions[i] += 1.0
    return positions


@dataclass(frozen=True)
class _PoissonCandidates:
    """Unmasked profile arrays for one Poisson surface evaluation.

    No retention policy is applied here. The coherent layer assembly and the
    incoherent height-state ensemble select from these arrays separately,
    because they retain different sets for different reasons: the coherent
    path keeps every layer carrying either exposed surface or a Film
    correction and never renormalizes, while the ensemble keeps exposed
    heights only and renormalizes over them.

    :param PoissonProfile profile:
        Profile rebuilt from the live basis.
    :param numpy.ndarray layer_numbers:
        Consecutive structural layer offsets covering the profile support.
    :param numpy.ndarray material_occupancy:
        Cumulative material occupancy, ``P(H > n)`` for height change ``H``.
    :param numpy.ndarray surface_occupancy:
        Exposed fraction per layer as the coherent assembly uses it. Its
        terminal bin carries the folded upper tail.
    :param numpy.ndarray exposed_probability:
        Height-state mass ``probability(n + 1)``. Layer ``n`` is the top
        filled layer exactly when ``H == n + 1``, which is why the argument is
        shifted. This agrees with ``surface_occupancy`` on every interior bin
        and deliberately differs at the terminal one.
    :param numpy.ndarray film_correction_occupancy:
        Material occupancy relative to the sharp Film boundary.
    :param float tail_probability:
        Cumulative tail target carried by the profile.
    """

    profile: object
    layer_numbers: np.ndarray
    material_occupancy: np.ndarray
    surface_occupancy: np.ndarray
    exposed_probability: np.ndarray
    film_correction_occupancy: np.ndarray
    tail_probability: float


@dataclass(frozen=True)
class FlatHeightState:
    """One flat surface height and its occupancy-one correction.

    :param int layer_number:
        Structural layer of the top filled layer.
    :param float probability:
        Normalized mass of this state within the retained interval.
    :param amplitude:
        Complex correction relative to the sharp Film boundary, in electrons
        for one lateral surface unit cell. The probability is *not* folded
        into it.
    """

    layer_number: int
    probability: float
    amplitude: object


@dataclass(frozen=True)
class FlatHeightCorrections:
    """Retained flat-height states of a Poisson surface.

    ``probabilities`` are renormalized over the retained interval exactly
    once, after selection, so they sum to one. The masses excluded below and
    above the interval are reported separately and are taken from the
    profile's own cumulative distribution, so the three add to one regardless
    of where the candidate support was truncated.

    The stored arrays are read-only. Amplitudes are produced lazily by
    :meth:`iter_states` and are only valid while the surface's parameters are
    unchanged.

    :param numpy.ndarray layer_numbers:
        Retained structural layers in ascending order.
    :param numpy.ndarray probabilities:
        Normalized state masses aligned with ``layer_numbers``.
    :param float raw_retained_probability:
        Retained mass before normalization.
    :param float excluded_lower_probability:
        Mass of heights below the retained interval.
    :param float excluded_upper_probability:
        Mass of heights above the retained interval.
    :param callable amplitude_source:
        Internal. Called with no arguments to obtain a generator of
        ``(layer_number, amplitude)`` pairs.
    """

    layer_numbers: np.ndarray
    probabilities: np.ndarray
    raw_retained_probability: float
    excluded_lower_probability: float
    excluded_upper_probability: float
    amplitude_source: object = field(repr=False)

    def __post_init__(self):
        for name in ("layer_numbers", "probabilities"):
            array = getattr(self, name)
            array.flags.writeable = False

    @property
    def excluded_probability(self):
        """Return the total mass outside the retained interval."""
        return (
            self.excluded_lower_probability + self.excluded_upper_probability
        )

    def iter_states(self):
        """Yield one :class:`FlatHeightState` at a time.

        States are produced outward from the sharp Film boundary: those at or
        above it in ascending order, then those below it in descending order.
        That order lets the cumulative Film correction be built with one
        evaluation per structural layer and one amplitude array in flight, so
        it is the evaluation order rather than the ascending order of
        :attr:`layer_numbers`. Each state carries its own layer number and
        probability, so a consumer accumulating sums does not depend on it.

        :returns:
            Generator of flat-height states.
        """
        masses = dict(zip(self.layer_numbers.tolist(), self.probabilities))
        for layer_number, amplitude in self.amplitude_source():
            yield FlatHeightState(
                int(layer_number), float(masses[layer_number]), amplitude
            )

    def as_array(self):
        """Return every state amplitude, in ``layer_numbers`` order.

        Diagnostic only: this materializes an ``(n_states, n_points)`` complex
        array which the production path deliberately avoids.

        :returns:
            Stacked state corrections aligned with :attr:`layer_numbers`.
        :rtype: numpy.ndarray
        """
        collected = {
            int(state.layer_number): state.amplitude
            for state in self.iter_states()
        }
        return np.array(
            [collected[int(layer)] for layer in self.layer_numbers]
        )


def _retained_mass(candidates, low, high):
    """Return the exact mass of the retained height-state interval.

    Taken from the profile's cumulative distribution rather than by summing
    the candidate masses, so truncation of the candidate support does not
    leak into the reported retained and excluded masses.
    """
    layers = candidates.layer_numbers
    occupancy = candidates.profile.occupancy(
        [layers[low], layers[high] + 1]
    )
    return float(occupancy[0] - occupancy[1])


@dataclass(frozen=True)
class _LayerGeometry:
    """Placement of the three slabs belonging to one structural layer."""

    layer_number: int
    layer_id: float
    surface_uc: object
    surface_matrix: np.ndarray
    film_uc: object
    film_matrix: np.ndarray
    reference_uc: object
    reference_matrix: np.ndarray


def _translate_domains(layers, height, registry=(0, 0, 0)):
    for layer in layers:
        offset = height / layer.a[2]
        lateral = layer.R_mat_inv @ registry
        for matrix in layer.coherentDomainMatrix:
            matrix[2, 3] += offset
            matrix[:, 3] += lateral


def _move_domains(layers, delta_height):
    for layer in layers:
        offset = delta_height / layer.a[2]
        for matrix in layer.coherentDomainMatrix:
            matrix[2, 3] += offset


def _motif_population(source):
    """Physical source population used by generated structural layers."""
    return sum(source.coherentDomainOccupancy)


def _carry_motif(source, layers, *, film_geometry):
    """Preserve selected motif scattering inside subsequent layer placements."""
    if (len(source.coherentDomainMatrix) <= 1
            and getattr(source, "_inc_motif", None) is None):
        return
    matrices, weights = source._scattering_domains()
    if film_geometry:
        # Film/termination placement already includes the source z strain.
        # Factor it out of the motif so P(inner(x)) applies it only once.
        inverse = np.diag([1., 1., 1. / source.coherentDomainMatrix[0][2, 2]])
        frac = source.R_mat_inv @ inverse @ source.R_mat
        matrices = [np.column_stack((inverse @ m[:, :3], frac @ m[:, 3]))
                    for m in matrices]
        population = _motif_population(source)
        if population:
            weights = np.asarray(weights) / population
    for layer in layers:
        layer._inc_motif = None
        layer._inc_inner_domains = (matrices, weights)


class _RebasedTermination(UnitCell):
    """Apply source-motif operations before cycling or repeating the slab."""

    def _coherent_basis(self):
        basis, factors, names, order = super()._coherent_basis()
        offsets = self._termination_offsets
        rows = []
        for linear, translation, weight in self._termination_transforms:
            atoms = basis.copy()
            atoms[:, 1:4] = (basis[:, 1:4] - offsets) @ linear.T + translation + offsets
            atoms[:, 6] *= weight
            rows.append(atoms)
        return (np.concatenate(rows), np.tile(factors, (len(rows), 1)),
                np.tile(names, len(rows)), order)


def _rebase_termination(cell, offsets):
    """Retain each atom's construction offset outside the local motif operation."""
    inner = getattr(cell, "_inc_inner_domains", None)
    if inner is None:
        return cell
    transforms = [(cell.R_mat_inv @ m[:, :3] @ cell.R_mat, m[:, 3], w)
                  for m, w in zip(*inner)]
    if all(np.allclose(offsets @ linear.T, offsets, rtol=0., atol=1e-13)
           for linear, _, _ in transforms):
        return cell
    view = _RebasedTermination.__new__(_RebasedTermination)
    view.__dict__.update(cell.__dict__)
    view._inc_inner_domains = None
    view._termination_transforms = transforms
    view._termination_offsets = offsets
    return view


class _LayerStackingMixin:
    def domain_effect(self, domain_id):
        """Reject an unbound alternative on a passive assembly."""
        raise KeyError(domain_id)

    def apply_domain_state(self, domain_id):
        """Reject an unbound local alternative on a passive assembly."""
        raise KeyError(domain_id)

    def _basis_to_str(self, show_errors):
        if self.errors is not None and show_errors:
            return "   ".join(f"({p:.17g} +- {err:.17g})"
                              for p, err in zip(self.basis, self.errors))
        return "   ".join(f"{p:.17g}" for p in self.basis)

    @property
    def crystallinity_profiles(self):
        """Return independent order profiles keyed by surface, top, or bottom."""
        profiles = getattr(self, "_crystallinity_profiles", {})
        return {side: profiles[side] for side in ("surface", "top", "bottom")
                if side in profiles}

    @property
    def crystallinity_profile(self):
        """Return a rough surface's local-depth order profile, or None."""
        return self.crystallinity_profiles.get("surface")

    def setCrystallinityProfile(self, profile, *, side=None):
        """Attach independent order recovery relative to the local boundary.

        :param profile: :class:`CrystallinityProfile`, Poisson/Skellam profile,
            or ``None`` to detach. Supplied objects are copied, so the occupancy
            distribution and the two interface sides stay independent.
        :param str side: ``surface`` for RoughSurface; ``top`` or ``bottom``
            for EpitaxyInterface (default ``top``).
        :returns: The owned, independently fittable profile, or None.
        """
        if isinstance(self, EpitaxyInterface):
            side = side or "top"
            valid = ("top", "bottom")
        elif isinstance(self, RoughSurface):
            side = side or "surface"
            valid = ("surface",)
        else:
            raise TypeError(
                "Order profiles belong to RoughSurface or EpitaxyInterface.")
        if side not in valid:
            raise ValueError(f"Crystallinity side must be one of {valid}.")
        if isinstance(profile, (PoissonProfile, SkellamProfile)):
            profile = CrystallinityProfile(profile, name=f"{side}_order")
        if profile is not None and not isinstance(profile, CrystallinityProfile):
            raise TypeError(
                "Expected a CrystallinityProfile or a Poisson/Skellam profile.")
        profiles = self.crystallinity_profiles
        if profile is None:
            profiles.pop(side, None)
        else:
            profile._validate()
            profiles[side] = copy.deepcopy(profile)
        self._crystallinity_profiles = profiles
        self._order_cache = {}
        return profiles.get(side)

    def _order_settings(self, include_fit=False):
        return {side: profile.to_settings(include_fit)
                for side, profile in self.crystallinity_profiles.items()}

    def _restore_order_settings(self, settings):
        self._crystallinity_profiles = {}
        for side, values in settings.items():
            self.setCrystallinityProfile(CrystallinityProfile.from_settings(values),
                                        side=side)

    def _order_to_str(self):
        settings = self._order_settings()
        return ("\ncrystallinity_profiles: " + json.dumps(settings, allow_nan=False)
                if settings else "")

    def _order_from_str(self, string):
        for line in string.splitlines():
            if line.strip().startswith("crystallinity_profiles:"):
                self._restore_order_settings(json.loads(line.split(":", 1)[1]))
                return

    def _order_cached(self, key, compute):
        signature = (tuple(self.basis), tuple(
            (side, tuple(profile.basis), profile.tail_probability)
            for side, profile in self.crystallinity_profiles.items()))
        if getattr(self, "_order_cache_signature", None) != signature:
            self._order_cache_signature = signature
            self._order_cache = {}
        cache = self._order_cache
        if key not in cache:
            cache[key] = compute()
        return cache[key]

    def _repeat_signature(self):
        cells = [getattr(self, name, None) for name in
                 ("unitcell", "uc_top", "uc_bottom", "_source_unitcell")]
        cells.extend(getattr(self, "termination_cells", {}).values())
        film = getattr(self, "underlying_film", None)
        if film is not None:
            cells.append(film.unitcell)
        return tuple(cell.stacking_translation for cell in cells if cell is not None)

    def _repeat_state_changed(self):
        return getattr(self, "_repeat_created", None) != self._repeat_signature()

    def _initialize_layer_stacking(self, kwargs):
        self.incoherentDomainId = []
        self.incoherentDomainOccupancy = []
        self._below_registry = (0.0, 0.0, 0.0)
        self.layer_behavior = kwargs.get(
            "layer_behavior",
            kwargs.get("layer_behaviour", "select"),
        )
        transition = kwargs.get("layer_transition")
        if transition is not None and not isinstance(transition, LayerTransition):
            transition = LayerTransition(transition)
        self.layer_transition = transition
        self._start_layer_number = -1.0
        self.start_layer_number = -1.0

    @property
    def layer_behavior(self):
        """Return whether cyclic layer selection is applied."""
        return self._layer_behavior

    @layer_behavior.setter
    def layer_behavior(self, behavior):
        if behavior not in ("ignore", "select"):
            raise ValueError(
                f"layer_behavior must be 'ignore' or 'select', not {behavior!r}"
            )
        self._layer_behavior = behavior

    @property
    def layer_behaviour(self):
        """Return the legacy spelling of :attr:`layer_behavior`."""
        return self.layer_behavior

    @layer_behaviour.setter
    def layer_behaviour(self, behavior):
        self.layer_behavior = behavior

    def _wyckoff_target_unitcells(self, kwargs):
        if hasattr(self, "uc_top") and hasattr(self, "uc_bottom"):
            if "unitcell" not in kwargs:
                raise ValueError(
                    "Missing unit cell name. Provide unit cell name as kwarg "
                    "'unitcell'"
                )
            unitcell = kwargs["unitcell"]
            if isinstance(unitcell, list | tuple):
                return [self[ucn] for ucn in unitcell]
            return [self[unitcell]]
        return [self.unitcell]

    def _forward_wyckoff_call(self, method_name, *args, **kwargs):
        parameters = [
            getattr(unitcell, method_name)(*args, **kwargs)
            for unitcell in self._wyckoff_target_unitcells(kwargs)
        ]
        return parameters if len(parameters) > 1 else parameters[0]

    def addWyckoffParameter(
        self,
        site_id,
        variable,
        limits=(-np.inf, np.inf),
        absolute_limits=None,
        **kwargs,
    ):
        """Add an absolute Wyckoff variable parameter on contained unit cells.

        :param str site_id:
            Wyckoff site identifier.
        :param str variable:
            Wyckoff variable name, for example ``"u"``.
        :param tuple limits:
            Absolute variable limits in parent fractional units.
        :param tuple absolute_limits:
            Deprecated alias for ``limits`` retained for compatibility.
        :param kwargs:
            For ``EpitaxyInterface``, provide ``unitcell="top"``,
            ``unitcell="bottom"``, or a list of these names.
        :returns:
            Created parameter or list of parameters.
        """
        return self._forward_wyckoff_call(
            "addWyckoffParameter",
            site_id,
            variable,
            limits=limits,
            absolute_limits=absolute_limits,
            **kwargs,
        )

    def addWyckoffParameters(
        self,
        site_id,
        variables=None,
        limits=(-np.inf, np.inf),
        absolute_limits=None,
        **kwargs,
    ):
        """Add absolute Wyckoff variable parameters on contained unit cells.

        :param str site_id:
            Wyckoff site identifier.
        :param variables:
            Iterable of Wyckoff variable names. If ``None``, fit all variables.
        :param tuple limits:
            Absolute variable limits in parent fractional units, or a mapping
            from variable names to absolute limits.
        :param absolute_limits:
            Deprecated alias for ``limits`` retained for compatibility.
        :param kwargs:
            For ``EpitaxyInterface``, provide ``unitcell="top"``,
            ``unitcell="bottom"``, or a list of these names.
        :returns:
            Created parameters. A list of lists is returned when multiple
            contained unit cells are selected.
        """
        return self._forward_wyckoff_call(
            "addWyckoffParameters",
            site_id,
            variables=variables,
            limits=limits,
            absolute_limits=absolute_limits,
            **kwargs,
        )

    def addWyckoffShift(
        self,
        site_id,
        axis,
        limits=(-np.inf, np.inf),
        absolute_limits=None,
        **kwargs,
    ):
        """Add a relative symmetry-site shift along a parent direction.

        The parameter is a displacement from the representative symmetry-site
        coordinate, not an absolute parent coordinate.

        :param str site_id:
            Wyckoff site identifier.
        :param str axis:
            Parent conventional representative coordinate, one of ``"x"``,
            ``"y"``, or ``"z"``.
        :param tuple limits:
            Delta fit limits in parent fractional units.
        :param tuple absolute_limits:
            Optional absolute parent-coordinate bounds converted to relative
            shift bounds. The fitted value remains a relative displacement.
        :param kwargs:
            For ``EpitaxyInterface``, provide ``unitcell="top"``,
            ``unitcell="bottom"``, or a list of these names.
        :returns:
            Created parameter or list of parameters.
        """
        return self._forward_wyckoff_call(
            "addWyckoffShift",
            site_id,
            axis,
            limits=limits,
            absolute_limits=absolute_limits,
            **kwargs,
        )

    def addWyckoffShifts(
        self,
        site_id,
        axes=("x", "y", "z"),
        limits=(-np.inf, np.inf),
        absolute_limits=None,
        **kwargs,
    ):
        """Add relative symmetry-site shifts along parent directions.

        Every parameter is a displacement from the representative
        symmetry-site coordinate, not an absolute parent coordinate.

        :param str site_id:
            Wyckoff site identifier.
        :param axes:
            Parent conventional representative coordinate axes.
        :param tuple limits:
            Delta fit limits in parent fractional units.
        :param absolute_limits:
            Optional absolute parent-coordinate bounds converted to relative
            shift bounds. The fitted values remain relative displacements.
        :param kwargs:
            For ``EpitaxyInterface``, provide ``unitcell="top"``,
            ``unitcell="bottom"``, or a list of these names.
        :returns:
            Created parameters. A list of lists is returned when multiple
            contained unit cells are selected.
        """
        return self._forward_wyckoff_call(
            "addWyckoffShifts",
            site_id,
            axes=axes,
            limits=limits,
            absolute_limits=absolute_limits,
            **kwargs,
        )

    @property
    def start_layer_number(self):
        """Return the first cyclic layer created by this object."""
        return self._start_layer_number

    @start_layer_number.setter
    def start_layer_number(self, below_layer):
        if self.layer_behavior == "ignore":
            below_layer = -1
        layer_order, order = _cyclic_layer_order(self._layer_ids, below_layer)
        self._start_layer_number = layer_order[0]
        self._set_layer_order(layer_order, order)
        self._basis_created = np.full_like(self.basis, np.nan)

    @property
    def layer_cycle(self):
        """Return the ordered local structural-layer cycle."""
        return LayerCycle(self._layer_ids)

    @property
    def layer_state(self):
        """Return the top structural-layer state of this object."""
        end = self.end_layer_number
        source = getattr(self, "uc_top", getattr(self, "unitcell", None))
        registry = None
        if source is not None and (
            source.stacking_translation != (0.0, 0.0, 1.0)
            or np.any(self._below_registry)
        ):
            if getattr(self, "underlying_film", None) is not None:
                source = self.underlying_film.unitcell
                advance = (self._make_profile().expected_height_change
                           / len(self._layer_ids))
                registry = tuple(np.asarray(self._below_registry) +
                                 advance * np.r_[source.repeat_cartesian[:2], 0])
            elif getattr(self, "_layers_to_create", None) == 0:
                registry = self._below_registry
            else:
                layers = getattr(self, "top_layers", getattr(self, "layer_ucs", []))
                layer = next(uc for uc in layers if uc.layers[0] == end)
                cycle = source.layer_cycle.layers
                index = cycle.index(end)
                origins = source._layer_positions_for_cycle(cycle)
                spacing = (origins[cycle[(index + 1) % len(cycle)]] - origins[end]) % 1
                boundary = origins[end] + (spacing or 1.0)
                registry = layer._registry_at_boundary(boundary)
        return LayerState(self.layer_cycle, end, registry)

    @property
    def stacking_height_absolute(self):
        """Return the nominal height passed to the object above."""
        return self.height_absolute

    @property
    def stacking_loc_absolute(self):
        """Return the nominal reference location passed upward."""
        return self.loc_absolute

    def _set_start_layer(self, start_layer):
        matches = np.flatnonzero(self._layer_ids == start_layer)
        if matches.size == 0:
            raise ValueError(
                f"Layer {start_layer} is not present in cyclic layer sequence {self._layer_ids.tolist()}."  # noqa: E501
            )
        start = matches[0]
        indices = np.roll(np.arange(len(self._layer_ids)), -start)
        layer_order = self._layer_ids[indices]
        self._start_layer_number = layer_order[0]
        self._set_layer_order(layer_order, indices)
        self._basis_created = np.full_like(self.basis, np.nan)

    def stack_on(
        self,
        below_loc,
        below_height,
        below_layer=-1,
        below_state=None,
        below_component=None,
    ):
        """Generate this object's layer order and height from the object below.

        :param float below_loc:
            Absolute reference location of the object below in Angstrom.
        :param float below_height:
            Absolute top height of the object below in Angstrom.
        :param float below_layer:
            Top cyclic layer identifier of the object below.
        :param LayerState below_state:
            Optional pre-built layer state for the object below. If given,
            it is used as-is instead of constructing a fresh
            ``LayerState(self.layer_cycle, below_layer)``.
        :param below_component:
            Optional underlying component (for example a :class:`Film`)
            passed to this object's ``_bind_underlying_component`` if it
            defines one, for subclasses (such as ``PoissonSurface``) that
            need direct access to the component below rather than just its
            scalar layer metadata. Ignored by subclasses without that
            method.
        """
        bind_underlying = getattr(self, "_bind_underlying_component", None)
        if bind_underlying is not None:
            bind_underlying(below_component)
        if below_state is None:
            below_state = LayerState(self.layer_cycle, below_layer)
        self._below_registry = below_state.registry_cartesian or (0.0, 0.0, 0.0)
        if self.layer_behavior == "ignore":
            self.start_layer_number = -1
        else:
            start_layer = resolve_upper_start(
                below_state, self.layer_cycle, self.layer_transition
            )
            self._set_start_layer(start_layer)
        self.set_below(below_loc, below_height)

    def _stacking_metadata_to_str(self):
        if self.layer_transition is None:
            return ""
        pairs = ", ".join(
            "{} = {}".format(*pair) for pair in self.layer_transition.mapping.items()
        )
        return f"layer_transition: {pairs}\n"


def _parse_layer_transition(string):
    for line in string.splitlines():
        if line.strip().lower().startswith("layer_transition:"):
            values = line.split(":", 1)[1]
            mapping = {}
            for pair in values.split(","):
                lower, upper = pair.split("=")
                mapping[float(lower)] = float(upper)
            return mapping
    return None


def _parse_float_metadata(string, name, default):
    prefix = name.lower() + ":"
    equals_prefix = name.lower() + "="
    for line in string.splitlines():
        normalized = line.strip().lower().replace(" ", "")
        if normalized.startswith(prefix):
            return float(normalized.split(":", 1)[1])
        if normalized.startswith(equals_prefix):
            return float(normalized.split("=", 1)[1])
    return default


class EpitaxyInterface(_LayerStackingMixin, LinearFitFunctions):
    """A distributed, strain-coupled interface between two lattices.

    The statistical profile controls the upper- and lower-material
    occupancies. ``strain_coupling`` controls the out-of-plane lattice
    transition: zero leaves both materials on their independent, unstrained
    lattices, while one linearly moves every generated position to the fully
    strain-coupled field. The strain-coupling-dependent coordinate is

    ``z = z_unstrained + strain_coupling * (z_coupled - z_unstrained)``.

    At zero strain coupling, ``offset`` is a rigid registry shift between the
    independent film and bulk lattices: the upper material moves and the lower
    material remains fixed. At full strain coupling, the offset is accommodated
    by a displacement field proportional to the statistical upper-material
    occupancy and shared by both material additions. Intermediate strain
    coupling linearly interpolates between those endpoint geometries.

    The underlying crystal remains on its original lattice. Generated
    lower-material domains add the distributed material at its
    strain-coupling-dependent positions and separately subtract the actual
    underlying domains. Neither their registry nor their membership is
    selected by the statistical mean or an occupancy threshold.

    Stacking continues the structural-layer cycle of the component below,
    including cyclic rotations and explicit ``layer_transition`` mappings.
    Both independent lattices register structural index zero to that stack;
    skew changes occupancies, not their independent lattice phases.
    The ideal upper anchor interpolates the actual ordered layer intervals;
    layer identifiers do not specify distances. The Film above measures its
    nominal width from :attr:`stacking_loc_absolute` and starts its remaining
    layers at :attr:`stacking_height_absolute`, both in Angstrom.

    New interfaces default to ``strain_coupling = 1`` and ``offset = 0``.
    Text models and HDF5 fit settings written by orGUI v1.5.0 contained only
    Width and Skew; loading them supplies those same defaults.

    :param UnitCell uc_top:
        Upper (film-side) interface unit cell.
    :param UnitCell uc_bottom:
        Lower (bulk-side) interface unit cell.
    :param str type:
        Statistical interface model. Currently only ``"skellam"``.
    """

    parameterOrder = (
        "Width/cells Skew/cells StrainCoupling Offset/bulk_frac"
    )
    legacyParameterOrder = "Width/cells Skew/cells"

    parameterLookup = {
        "W": 0,
        "S": 1,
        "strain_coupling": 2,
        "offset": 3,
    }

    avail_types = ["skellam"]

    parameterLookup_inv = {
        0: "W",
        1: "S",
        2: "strain_coupling",
        3: "offset",
    }

    def __init__(self, uc_top, uc_bottom, type="skellam", **kwargs):
        """Initialize an interface and its support policy.

        :param float sigma_calc:
            Legacy support radius in standard deviations, when no profile or
            fixed support is supplied.
        :param int fixed_ucs:
            Initial support half-width in structural intervals. Each side is
            rounded outward to complete layer cycles. Support also includes
            the sharp lower boundary, even when a large skew moves the initial
            window wholly to one side of it.
        """
        super().__init__()
        profile = kwargs.pop("profile", None)
        if isinstance(type, SkellamProfile):
            profile = type
            type = "skellam"
        if profile is not None and not isinstance(profile, SkellamProfile):
            raise TypeError("EpitaxyInterface profile must be SkellamProfile")
        self.type = type
        self.profile = profile
        self.sigma_calc = kwargs.get("sigma_calc", 3)
        self.fixed_ucs = kwargs.get("fixed_ucs", False)
        self.set_ucs(uc_top, uc_bottom, **kwargs)
        if profile is None:
            self.basis = np.array([0.0, 0.0, 1.0, 0.0])
        else:
            self.basis = np.array([profile.width, profile.asymmetry, 1.0, 0.0])
        self._basis_created = np.full(4, np.nan)
        self.basis_0 = self.basis.copy()
        self.errors = None
        if "name" in kwargs:
            self.name = kwargs["name"]
        else:
            self.name = "unnamed"

        self.below_loc = 0.0
        self.below_H = 0.0
        self.below_layer = -1.0
        self._strain_coupling_displacement = 0.0
        self._underlying_components = ()
        self._reference_layers = []
        self._initialize_layer_stacking(kwargs)

    def _owned_components(self):
        return [self.uc_top, self.uc_bottom, *self.crystallinity_profiles.values()]

    def domain_children(self):
        """Return the material templates for the two sides of this interface."""
        return {"top": self.uc_top, "bottom": self.uc_bottom}

    def _refresh_domain_sources(self):
        self.set_ucs(self.uc_top, self.uc_bottom)
        self._set_layer_order(self.layer_order, self._layer_order_indices)
        self._basis_created[:] = np.nan

    def _repeat_signature(self):
        # Saved generated domains used a mean-centered upper lattice before
        # this convention. Rebuild those caches without changing parameters.
        return ("fixed_structural_origin_v1", super()._repeat_signature())

    def _order_factor(self, side, offset, depth):
        profile = self.crystallinity_profiles.get(side)
        if profile is None:
            return 1.0

        def conditional():
            count = len(self.layers)
            tail = (self.profile.tail_probability if self.profile is not None
                    else DEFAULT_TAIL_PROBABILITY)
            distribution = SkellamProfile(self.basis[0], self.basis[1], tail)
            low, high = distribution.support(count)
            boundary = np.arange(low, high + 1)
            mass = (distribution.occupancy(boundary, count)
                    - distribution.occupancy(boundary - 1, count))
            local_depth = (offset - boundary if side == "top"
                           else boundary - 1 - offset)
            present = local_depth >= 0
            retained = mass[present].sum()
            if retained == 0:
                return 1.0
            return float(np.dot(
                mass[present], profile.evaluate(local_depth[present], count)
            ) / retained)

        return self._order_cached((side, offset), conditional)

    def _scattering_cells(self, cell, side):
        if side not in self.crystallinity_profiles:
            return [cell]
        self._validate_order_support(side)
        offsets = cell._crystallinity_domain_offsets
        result = []
        for index, (matrix, occupancy) in enumerate(zip(
                cell.coherentDomainMatrix, cell.coherentDomainOccupancy)):
            if index < len(offsets):
                bound = _bound_cell(cell, matrix, occupancy, self, side,
                                    offsets[index])
                marked = getattr(cell, "_optical_bookkeeping_domains", None)
                if marked is not None:
                    bound._optical_bookkeeping_domains = [marked[index]]
                result.append(bound)
            else:
                # Signed subtractions retain the underlying material's order.
                copied = copy.copy(cell)
                copied.coherentDomainMatrix = [matrix]
                copied.coherentDomainOccupancy = [occupancy]
                marked = getattr(cell, "_optical_bookkeeping_domains", None)
                if marked is not None:
                    copied._optical_bookkeeping_domains = [marked[index]]
                result.append(copied)
            shifts = getattr(cell, "_optical_anchor_shift", None)
            if shifts is not None:
                result[-1]._optical_anchor_shift = shifts[index:index + 1]
        return result

    def _ensure_optical_bookkeeping(self):
        """Reconstruct generated-slot provenance for older saved interfaces."""
        if self.top_layers and not hasattr(self.top_layers[0], "_optical_anchor_shift"):
            self.createInterfaceCells()
        for cell in self.bottom_layers:
            if hasattr(cell, "_optical_bookkeeping_domains"):
                continue
            count = len(getattr(cell, "_crystallinity_domain_offsets", ()))
            total = len(cell.coherentDomainOccupancy)
            if count and total >= 2 * count:
                cell._optical_bookkeeping_domains = (
                    [False] * count + [True] * count
                    + [False] * (total - 2 * count)
                )

    def _validate_order_support(self, side):
        """Reject disorder extending beyond the explicitly represented interface."""
        cells = self.top_layers if side == "top" else self.bottom_layers
        offsets = np.concatenate([cell._crystallinity_domain_offsets for cell in cells])
        edge = int(offsets.max() if side == "top" else offsets.min())
        profile = self.crystallinity_profiles[side]
        tolerance = max(profile.tail_probability, DEFAULT_TAIL_PROBABILITY) * 2
        if 1 - self._order_factor(side, edge, 0) > tolerance:
            raise ValueError(
                f"The {side} crystallinity profile has not recovered at the "
                "interface support edge; increase EpitaxyInterface fixed_ucs "
                "before preparing or fitting the model.")

    def set_ucs(self, uc_top, uc_bottom, **kwargs):
        if not np.all(uc_top.layers == uc_bottom.layers):
            raise ValueError(
                "Top and bottom layer numbers must be equal. "
                f"Is Top: {uc_top.layers}, Bottom: {uc_bottom.layers}"
            )
        self.uc_top = uc_top
        self.uc_bottom = uc_bottom
        self.reference_uc = self.uc_bottom

        self.uc_top.setReferenceUnitCell(
            self.uc_bottom, kwargs.get("rot", np.identity(3))
        )

        self.uc_layers_top = self.uc_top.split_in_layers()
        self.uc_layers_bottom = self.uc_bottom.split_in_layers()
        _carry_motif(uc_top, self.uc_layers_top.values(), film_geometry=False)
        _carry_motif(uc_bottom, self.uc_layers_bottom.values(), film_geometry=False)

        self._layer_ids = np.array(list(self.uc_layers_top))
        self._top_layers_base = [self.uc_layers_top[uc] for uc in self._layer_ids]
        self._bottom_layers_base = [self.uc_layers_bottom[uc] for uc in self._layer_ids]
        self._layerpos_base = np.array(
            [self.uc_top.layerpos[i] for i in self._layer_ids]
        )
        self.top_layers = [self.uc_layers_top[uc] for uc in self.uc_layers_top]
        self.bottom_layers = [self.uc_layers_bottom[uc] for uc in self.uc_layers_bottom]
        self.layerpos = np.copy(self._layerpos_base)

    @property
    def layers(self):
        """Return the cyclic layer identifiers."""
        return np.copy(self._layer_ids)

    @property
    def structural_support_end(self):
        """Exclusive upper index in structural layers, including empty slots."""
        if (not hasattr(self, "_structural_support_end")
                or np.any(self._basis_created != self.basis)
                or self._repeat_state_changed()):
            self.createInterfaceCells()
        return self._structural_support_end

    @property
    def uc_area(self):
        """Return the lower interface unit-cell area in Angstrom squared.

        The lower unit cell defines the canonical lateral cell of the
        interface structure factor.
        """
        return self.uc_bottom.uc_area

    def _set_layer_order(self, layer_order, order):
        self.layer_order = np.asarray(layer_order)
        self._layer_order_indices = np.asarray(order)
        self.top_layers = [self._top_layers_base[i] for i in order]
        self.bottom_layers = [self._bottom_layers_base[i] for i in order]
        self.layerpos = _unwrapped_layer_positions(self._layerpos_base, order)

    def setReferenceUnitCell(self, uc, rotMatrix=np.identity(3)):
        """Set the reference frame on the interface and generated layers.

        :param UnitCell uc:
            Unit cell defining input reciprocal lattice units.
        :param numpy.ndarray rotMatrix:
            Optional 3-by-3 rotation from the reference frame into the
            interface crystal frame.
        """
        self.uc_top.setReferenceUnitCell(uc, rotMatrix)
        self.uc_bottom.setReferenceUnitCell(uc, rotMatrix)
        for layer in self._top_layers_base:
            layer.setReferenceUnitCell(uc, rotMatrix)
        for layer in self._bottom_layers_base:
            layer.setReferenceUnitCell(uc, rotMatrix)
        self.reference_uc = uc
        self._basis_created[:] = np.nan

    def setEnergy(self, E):
        """Set X-ray energy for the source and generated unit cells.

        :param float E:
            X-ray energy in eV.
        """
        self.E = E
        self.uc_top.setEnergy(E)
        self.uc_bottom.setEnergy(E)
        for layer in self._top_layers_base:
            layer.setEnergy(E)
        for layer in self._bottom_layers_base:
            layer.setEnergy(E)
        self._basis_created[:] = np.nan

    def set_below(self, loc, height):
        """Place the interface above lower support, with locations in Angstrom.

        Crystal stacking binds the actual underlying components first. For a
        standalone interface, ``height`` defines structural boundary zero of
        a sharp lower lattice occupying all negative structural indices.
        """
        self.below_loc = loc
        self.below_H = height
        self.createInterfaceCells()

    def _bind_underlying_components(self, components, *, layer_correspondence=None):
        """Bind live (component, weight) pairs, bulk first, before stacking.

        This derived context is rebuilt by SXRDCrystal, not persisted in model
        files. Standalone interfaces use a sharp lower lattice ending at the
        structural boundary zero supplied by ``set_below``.
        """
        self._underlying_components = tuple(components)
        # Strict stacking proves correspondence by physical native positions.
        # Keys are interface-bottom IDs, values are underlying material IDs.
        # Legacy stacking retains its established label lookup when unset.
        self._lower_layer_correspondence = layer_correspondence
        self._basis_created[:] = np.nan

    def _lower_reference_origin(self):
        """Return the fixed lower cycle origin relative to below_H, in Angstrom.

        A direct bulk sum includes native repeat zero. Continue its selected
        layer cycle above that repeat, rather than assuming its native layer
        coordinates end at zero. Finite components already pass their actual
        upper boundary and next cyclic layer through the stacking protocol.
        An explicit transition can select a later layer of that same lattice;
        include its forward phase offset, rather than moving the lattice.
        """
        first = self.layer_order[0]
        correspondence = getattr(self, "_lower_layer_correspondence", None)
        lower_first = first if correspondence is None else correspondence[first]
        if not self._underlying_components:
            return 0.0
        if len(self._underlying_components) > 1:
            component = self._underlying_components[-1][0]
            if isinstance(component, Film):
                source = component.unitcell
                next_index = component._layers_to_create % len(component.layer_order)
                next_layer = component.layer_order[next_index]
                first_position = source.layerpos.get(
                    lower_first, self.uc_bottom.layerpos[first],
                )
                phase = (first_position - source.layerpos[next_layer]) % 1.0
                return phase * source.a[2] * source.coherentDomainMatrix[0][2, 2]
            if isinstance(component, EpitaxyInterface):
                source = component.uc_top
                first_position = source.layerpos.get(
                    lower_first, self.uc_bottom.layerpos[first],
                )
                next_layer = component.layer_order[0]
                return ((first_position - source.layerpos[next_layer]) % 1.0
                        * source.a[2])
            if isinstance(component, UnitCell):
                matrix = component.coherentDomainMatrix[-1]
                native = component.layerpos.get(
                    lower_first, self.uc_bottom.layerpos[first])
                origin = (matrix[2, 2] * native + matrix[2, 3]) * component.a[2]
                phase = (origin - self.below_H) / component.a[2]
                if np.isclose(phase, round(phase), rtol=0, atol=1e-12):
                    return 0.0
                return (phase % 1.0) * component.a[2]
            return 0.0
        bulk = self._underlying_components[0][0]
        # Explicit transitions can rename the lower cycle. Native lower-cell
        # coordinates still define its registry; labels are not distances.
        origin = (bulk.layerpos[lower_first] if lower_first in bulk.layers
                  else self.uc_bottom.layerpos[first])
        last = max(bulk.layerpos[layer] for layer in bulk.layers)
        origin += np.floor(last - origin) + 1.0
        matrix = bulk.coherentDomainMatrix[0]
        return (matrix[2, 2] * origin + matrix[2, 3]) * bulk.a[2] - self.below_H

    def _create_reference_layers(self, low, high):
        """Subtract actual underlying domains in the half-open support window.

        ``low`` and ``high`` are absolute layer-boundary heights in Angstrom.
        Copy the source material and affine matrices so the correction removes
        the same atoms, occupancies, and in-plane registry supplied below.
        The bulk is enumerated only over repeats intersecting this window;
        its native repeat zero is included, as in UnitCell.F_bulk.
        """
        self._reference_layers = []
        # Provenance only: these entries distinguish physical lower material
        # from algebraic replacement records for finite-owner dissolution.
        for layer in self.bottom_layers:
            layer._dissolution_reference_owners = [None] * len(
                layer.coherentDomainMatrix)
        for component_index, (component, weight) in enumerate(
            self._underlying_components
        ):
            if isinstance(component, UnitCell):
                sources = list(component.split_in_layers().values())
                if component.layer_behavior == "select":
                    selected = component.build_selected_basis()[0]
                    selected_layers = set(selected[:, 7])
                    sources = [source for source in sources
                               if source.layers[0] in selected_layers]
                for source in sources:
                    source.layerpos = component.layerpos
                    source.coherentDomainMatrix = component.coherentDomainMatrix
                    source.coherentDomainOccupancy = component.coherentDomainOccupancy
                    source.R_mat = component.R_mat
                    source.R_mat_inv = component.R_mat_inv
            elif isinstance(component, Film):
                sources = [copy.copy(layer) for layer in component.layer_ucs]
                for source in sources:
                    source.layerpos = component.unitcell.layerpos
            elif isinstance(component, EpitaxyInterface):
                sources = []
                for layers, parent in ((component.top_layers, component.uc_top),
                                       (component.bottom_layers, component.uc_bottom)):
                    for layer in layers:
                        source = copy.copy(layer)
                        source.layerpos = parent.layerpos
                        sources.append(source)
                sources.extend(component._reference_layers)
            else:
                raise ValueError(
                    "EpitaxyInterface lower reference requires UnitCell, Film, "
                    "or EpitaxyInterface components"
                )
            for source in sources:
                layer_id = source.layers[0]
                native_origin = source.layerpos[layer_id]
                matrices, occupancies = [], []
                for matrix, occupancy in zip(
                    source.coherentDomainMatrix, source.coherentDomainOccupancy
                ):
                    origin = (matrix[2, 2] * native_origin
                              + matrix[2, 3]) * source.a[2]
                    if component_index == 0:
                        # The bulk lattice sum repeats along native z, after
                        # the coherent-domain transform, in whole unit cells.
                        start = max(0, int(np.floor((origin - high) / source.a[2])))
                        stop = max(0, int(np.ceil((origin - low) / source.a[2])))
                        repeats = range(start, stop + 1)
                    else:
                        repeats = (0,)
                    for repeat in repeats:
                        z = origin - repeat * source.a[2]
                        # Roundoff at a geometrically identical boundary must
                        # not add/remove an entire occupied layer.
                        tolerance = 1e-10 * source.a[2]
                        if z < low - tolerance or z >= high - tolerance:
                            continue
                        fixed = np.copy(matrix)
                        fixed[:, 3] -= repeat * np.asarray(source.stacking_translation)
                        matrices.append(fixed)
                        occupancies.append(-weight * occupancy)
                if matrices:
                    # Merge only a shared order source, not merely equal
                    # current crystallinities: independent fits may diverge.
                    # DWBA can then cancel their atomic and optical reference
                    # terms within the same signed record at a sharp interface.
                    matching = next((layer for layer in self.bottom_layers
                                     if (layer._crystallinity_owner()
                                         is source._crystallinity_owner())
                                     and all(np.array_equal(getattr(layer, attr, None),
                                                           getattr(source, attr, None))
                                            for attr in ("basis", "names", "a",
                                                         "_crystallinity_atom_layers",
                                                         "alpha", "refHKLTransform",
                                                         "R_mat", "f"))), None)
                    if matching is not None:
                        matching.coherentDomainMatrix.extend(matrices)
                        matching._optical_bookkeeping_domains.extend(
                            [False] * len(matrices))
                        matching._dissolution_reference_owners.extend(
                            [("bulk" if component_index == 0 else "film",
                              component.name)] * len(matrices))
                        matching.coherentDomainOccupancy = np.concatenate((
                            matching.coherentDomainOccupancy, occupancies,
                        ))
                        continue
                    correction = copy.copy(source)
                    correction.coherentDomainMatrix = matrices
                    correction.coherentDomainOccupancy = np.asarray(occupancies)
                    correction._dissolution_reference_owners = [
                        ("bulk" if component_index == 0 else "film",
                         component.name)] * len(matrices)
                    self._reference_layers.append(correction)

    @property
    def loc_absolute(self):
        if np.any(self._basis_created != self.basis) or self._repeat_state_changed():
            self.createInterfaceCells()
        return self._loc_absolute

    @property
    def height_absolute(self):
        if np.any(self._basis_created != self.basis) or self._repeat_state_changed():
            self.createInterfaceCells()
        upper_layer = self.top_layers[-1]
        pos = upper_layer.coherentDomainMatrix[-1][2, 3]
        strain = upper_layer.coherentDomainMatrix[-1][2, 2]
        layer_id = self.layer_order[-1]
        layer_space = np.diff(self.layerpos, append=self.layerpos[0] + 1)
        H = (
            pos + strain * (self.uc_top.layerpos[layer_id] + layer_space[-1])
        ) * upper_layer.a[2]
        return H

    @property
    def pos_absolute(self):
        if np.any(self._basis_created != self.basis) or self._repeat_state_changed():
            self.createInterfaceCells()
        lower_layer = self.top_layers[0]
        matrix = lower_layer.coherentDomainMatrix[0]
        layer_id = self.layer_order[0]
        H = (
            matrix[2, 3] + matrix[2, 2] * self.uc_top.layerpos[layer_id]
        ) * lower_layer.a[2]
        return H

    @pos_absolute.setter
    def pos_absolute(self, pos):
        if np.any(self._basis_created != self.basis) or self._repeat_state_changed():
            self.createInterfaceCells()
        delta_height = pos - self.pos_absolute
        _move_domains(self.top_layers, delta_height)
        _move_domains(self.bottom_layers, delta_height)
        _move_domains(self._reference_layers, delta_height)
        # Older pickles have no derived support metadata. Their legacy
        # translation still works; strict stacking regenerates the metadata.
        for attribute in ("_support_bounds", "_replacement_bounds"):
            if hasattr(self, attribute):
                setattr(self, attribute, tuple(
                    z + delta_height for z in getattr(self, attribute)))
        self.below_H = pos
        self._loc_absolute = self._loc_absolute_ref + self.below_H

    @property
    def end_layer_number(self):
        if np.any(self._basis_created != self.basis) or self._repeat_state_changed():
            self.createInterfaceCells()
        return self._end_layer_number

    @property
    def stacking_height_absolute(self):
        """Return the physical upper support height in Angstrom.

        Components stacked above this interface start at this height, so the
        interface alone owns every layer in its generated support.
        """
        return self.height_absolute

    @property
    def stacking_loc_absolute(self):
        """Return the translated film-side boundary in Angstrom.

        Both lattices register to the underlying stack. The shift from the
        upper statistical width reference to that fixed structural reference
        preserves the requested Film inventory. That shift, the displacement
        accumulated upward from
        the fixed bulk and the explicit film offset translate the film-side
        boundary. A Film uses this location as the origin of its requested
        total width, while
        :attr:`stacking_height_absolute` supplies the physical support it must
        not duplicate.
        """
        if np.any(self._basis_created != self.basis) or self._repeat_state_changed():
            self.createInterfaceCells()
        return (
            self.loc_absolute
            + self._interface_reference_shift
            + self._strain_coupling_displacement
            + self._offset_absolute
        )

    @property
    def _offset_absolute(self):
        """Return the coupling-independent upper-material offset in Angstrom."""
        return self.basis[3] * self.uc_bottom.a[2]

    @property
    def layer_state(self):
        """Return the terminal layer state of the physical upper support."""
        return super().layer_state

    def _ideal_top_anchor(self, coordinate, domains, layer_space):
        """Interpolate the ideal upper boundary in Angstrom from support start.

        ``coordinate`` counts structural-layer intervals, while native layer
        origins, ``layer_space``, and the affine domains use upper fractional
        repeat coordinates. Intervals are half-open; the final support endpoint
        is evaluated using the last interval's upper boundary. Coordinates
        outside the generated support are rejected, never clipped or wrapped.
        ``layer_space`` is the validated, positive ordered interval geometry
        used to generate ``domains``.
        """
        n_layers = len(self.layer_order)
        if (len(domains) != n_layers or not domains[0]
                or any(len(layer) != len(domains[0]) for layer in domains)):
            raise ValueError("Upper anchor requires complete support cycles")
        interval_count = n_layers * len(domains[0])
        if not np.isfinite(coordinate) or not 0 <= coordinate <= interval_count:
            raise ValueError("Upper anchor is outside the generated support")
        if coordinate == interval_count:
            structural_index = interval_count - 1
            fraction = 1.0
        else:
            structural_index = int(np.floor(coordinate))
            fraction = coordinate - structural_index
        cycle_index, order_index = divmod(structural_index, n_layers)
        matrix = domains[order_index][cycle_index]
        native_z = self.uc_top.layerpos[self.layer_order[order_index]]
        return self.top_layers[0].a[2] * (
            matrix[2, 3]
            + matrix[2, 2] * (native_z + fraction * layer_space[order_index])
        )

    def createInterfaceCells(self):
        """Generate interface domains and absolute boundaries in Angstrom.

        Both independent lattices use the fixed lower-stack structural origin.
        Physical cyclic intervals also locate the statistical Film-width
        reference, which is separate from lattice registration.

        :raises ValueError:
            If upper layer intervals are invalid or the statistical anchor
            lies outside the generated support.
        """
        # `uc_layers_top`/`uc_layers_bottom` hold, per structural layer, a
        # numpy *view* into `uc_top.basis`/`uc_bottom.basis`, built once in
        # `set_ucs` via `UnitCell.split_in_layers`. `copy.deepcopy` -- used
        # once per fit by `CTROptimizer.__init__` -- and pickling -- used by
        # multiprocessing-based optimizers -- both materialize a view as an
        # independent array, silently freezing these layers at whatever the
        # unit cells held at copy time. Fit-parameter updates to
        # `uc_top`/`uc_bottom` (Debye-Waller factors, Wyckoff `u`, strain,
        # ...) would then never reach the generated interface cells, so the
        # interface would keep scattering like the unfitted template while
        # the neighbouring Film used the fitted values -- a density step at
        # the top of the interface support and a wrong interface plane at
        # the nominal boundary. Re-synchronize explicitly rather than rely
        # on aliasing that copying may have broken. Same reasoning as
        # `Film.createLayers`.
        self._order_cache_signature = None
        for layer_id, uc in self.uc_layers_top.items():
            uc.basis[:] = self.uc_top.basis[self.uc_top.basis[:, 7] == layer_id]
            uc.stacking_translation = self.uc_top.stacking_translation
            if hasattr(self.uc_top, '_sublattice_site_ids'):
                uc._sublattice_site_ids = self.uc_top._sublattice_site_ids[
                    self.uc_top.basis[:, 7] == layer_id].copy()
        for layer_id, uc in self.uc_layers_bottom.items():
            uc.basis[:] = self.uc_bottom.basis[self.uc_bottom.basis[:, 7] == layer_id]
            uc.stacking_translation = self.uc_bottom.stacking_translation

        n_layers = len(self.uc_top.layers)
        if self.type == "skellam":
            tail_probability = (
                self.profile.tail_probability
                if self.profile is not None
                else DEFAULT_TAIL_PROBABILITY
            )
            profile = SkellamProfile(self.basis[0], self.basis[1], tail_probability)
            mu1, mu2 = profile.parameters(n_layers)

            loc = mu1 - mu2
            loc_int = int(round(loc / n_layers, 0)) * n_layers

            if self.fixed_ucs:
                uc_number = self.fixed_ucs
                first = (-uc_number // n_layers) * n_layers + loc_int
                stop = -(-uc_number // n_layers) * n_layers + loc_int
                unitcells = np.arange(first, stop)
            elif self.profile is not None:
                support_low, support_high = profile.support(n_layers)
                first = (support_low // n_layers) * n_layers
                stop = (support_high // n_layers + 1) * n_layers
                unitcells = np.arange(first, stop)
                uc_number = -first
            else:
                sigma = self.basis[0] * n_layers
                uc_number = (
                    int(np.ceil((self.sigma_calc * sigma) / n_layers)) + 1
                ) * n_layers
                uc_number = int(uc_number)
                unitcells = np.arange(-uc_number, uc_number) + loc_int
            # Replace the union of statistical support and the sharp boundary.
            # A large skew can move the entire statistical window above/below
            # zero; the intervening fully occupied material still belongs to
            # the interface correction, even though it is not a profile tail.
            first = min(int(unitcells[0]), 0)
            stop = max(int(unitcells[-1]) + 1, n_layers)
            unitcells = np.arange(first, stop)
            assert unitcells.size % len(self.top_layers) == 0

            probability_top = profile.occupancy(unitcells, n_layers).reshape(
                (-1, n_layers)
            )
            probability_bottom = 1.0 - probability_top
            # A standalone interface replaces a sharp lattice below structural
            # boundary zero. In a crystal, subtract the actual underlying
            # domains separately; statistical occupancy never selects them.
            sharp_bottom = (unitcells < 0).astype(float).reshape((-1, n_layers))
            if self._underlying_components:
                sharp_bottom = np.zeros_like(probability_top)
            strain_coupling = self.basis[2]
            if (
                not np.isfinite(strain_coupling)
                or not 0.0 <= strain_coupling <= 1.0
            ):
                raise ValueError(
                    "EpitaxyInterface strain_coupling must be between 0 and 1"
                )
            offset = self.basis[3]
            if not np.isfinite(offset):
                raise ValueError("EpitaxyInterface offset must be finite")

            # The upper material owns the complete generated support because
            # Film starts only above ``stacking_height_absolute``. The lower
            # material is represented by an addition at its potentially
            # strained position and a separate subtraction at the unstrained
            # position already occupied by the semi-infinite bulk.
            occupancy_top = probability_top
            occupancy_bottom = np.concatenate(
                (probability_bottom, -sharp_bottom),
                axis=0,
            )

            a3_top = self.top_layers[0].a[2]
            a3_bottom = self.bottom_layers[0].a[2]

            for i, (uc_t, uc_b) in enumerate(zip(self.top_layers, self.bottom_layers)):
                uc_t._crystallinity_domain_offsets = unitcells.reshape(
                    -1, n_layers)[:, i]
                uc_b._crystallinity_domain_offsets = uc_t._crystallinity_domain_offsets
                uc_t.coherentDomainMatrix = []
                uc_t.coherentDomainOccupancy = np.ascontiguousarray(occupancy_top.T[i])
                uc_b.coherentDomainMatrix = []
                uc_b.coherentDomainOccupancy = np.ascontiguousarray(
                    occupancy_bottom.T[i]
                )
                # The appended sharp-subtraction slots are algebraic records;
                # a zero slot has no optical medium of its own.
                uc_b._optical_bookkeeping_domains = (
                    [False] * len(probability_top) + [True] * len(probability_top)
                )

            mat_0 = np.vstack((np.identity(3).T, np.array([0, 0, 0]))).T

            coupled_top = [[] for _ in self.top_layers]
            coupled_bottom = [[] for _ in self.bottom_layers]
            ideal_top = [[] for _ in self.top_layers]
            ideal_bottom = [[] for _ in self.bottom_layers]
            coupled_height = 0.0
            top_layer_space = np.diff(
                self.layerpos,
                append=self.layerpos[0] + 1.0,
            )
            if (not np.all(np.isfinite(top_layer_space))
                    or np.any(top_layer_space <= 0.0)):
                raise ValueError(
                    "EpitaxyInterface upper layer intervals must be finite "
                    "and positive within one repeat"
                )
            bottom_layerpos = _unwrapped_layer_positions(
                np.array(
                    [
                        self.uc_bottom.layerpos[layer_id]
                        for layer_id in self._layer_ids
                    ]
                ),
                self._layer_order_indices,
            )
            bottom_layer_space = np.diff(
                bottom_layerpos,
                append=bottom_layerpos[0] + 1.0,
            )
            if (not np.all(np.isfinite(bottom_layer_space))
                    or np.any(bottom_layer_space <= 0.0)):
                raise ValueError(
                    "EpitaxyInterface lower layer intervals must be finite "
                    "and positive within one repeat"
                )

            for cycle_index, (p_t, p_b) in enumerate(
                zip(probability_top, probability_bottom)
            ):
                # Accumulate the coherent height one structural layer at a
                # time. Using a single layer's strain for the whole unit-cell
                # cycle creates a displacement modulation with the layer-cycle
                # period and leaks intensity into systematic extinctions.
                physical_layer_heights = (
                    p_t * a3_top * top_layer_space
                    + p_b * a3_bottom * bottom_layer_space
                )
                top_strains = physical_layer_heights / (
                    a3_top * top_layer_space
                )
                bottom_strains = physical_layer_heights / (
                    a3_bottom * bottom_layer_space
                )

                for i, (uc_t, uc_b) in enumerate(
                    zip(self.top_layers, self.bottom_layers)
                ):
                    mat_top_i = np.copy(mat_0)
                    top_strain_and_h = top_strains[i]
                    mat_top_i[2, 2] = top_strain_and_h
                    relative_top_position = (
                        self.layerpos[i] - self.layerpos[0]
                    )
                    top_layer_offset = (
                        relative_top_position
                        - (self.uc_top.layerpos[self.layer_order[i]])
                    )
                    mat_top_i[2, 3] = (
                        coupled_height / a3_top
                        - top_strain_and_h
                        * self.uc_top.layerpos[self.layer_order[i]]
                    )
                    mat_top_i[:2, 3] = ((cycle_index + top_layer_offset)
                        * np.asarray(uc_t.stacking_translation[:2]))
                    coupled_top[i].append(mat_top_i)

                    mat_bottom_i = np.copy(mat_0)
                    bottom_strain_and_h = bottom_strains[i]
                    mat_bottom_i[2, 2] = bottom_strain_and_h
                    relative_bottom_position = (
                        bottom_layerpos[i] - bottom_layerpos[0]
                    )
                    bottom_layer_offset = (
                        relative_bottom_position
                        - (self.uc_bottom.layerpos[self.layer_order[i]])
                    )
                    mat_bottom_i[2, 3] = (
                        coupled_height / a3_bottom
                        - bottom_strain_and_h
                        * self.uc_bottom.layerpos[self.layer_order[i]]
                    )
                    mat_bottom_i[:2, 3] = ((cycle_index + bottom_layer_offset)
                        * np.asarray(uc_b.stacking_translation[:2]))
                    coupled_bottom[i].append(mat_bottom_i)

                    ideal_top_i = np.copy(mat_0)
                    ideal_top_i[:, 3] = ((cycle_index + top_layer_offset)
                        * np.asarray(uc_t.stacking_translation))
                    ideal_top[i].append(ideal_top_i)

                    ideal_bottom_i = np.copy(mat_0)
                    ideal_bottom_i[:, 3] = ((cycle_index + bottom_layer_offset)
                        * np.asarray(uc_b.stacking_translation))
                    ideal_bottom[i].append(ideal_bottom_i)
                    coupled_height += physical_layer_heights[i]

            loc_rescaled = loc - unitcells[0]
            # A domain translation already includes its layer-dependent
            # registry offset. Transform a native point within that layer,
            # not the whole-cycle remainder, to avoid counting it twice.
            statistical_top_loc = self._ideal_top_anchor(
                loc_rescaled, ideal_top, top_layer_space,
            )
            # Support indices are absolute structural indices on a fixed
            # lower lattice. Moving the support start by a complete cycle
            # therefore only changes the local origin, never the registry.
            lower_origin = self._lower_reference_origin()
            # Complementary occupancies belong to the same structural index.
            # Register index zero on both independent lattices, rather than
            # anchoring only the upper lattice at the statistical mean. The
            # latter separates the materials whenever skew and partial strain
            # coupling coexist, even for an identical-material interface.
            ideal_top_loc = self._ideal_top_anchor(
                -unitcells[0], ideal_top, top_layer_space,
            ) - lower_origin
            self._interface_reference_shift = statistical_top_loc - ideal_top_loc
            ideal_bottom_loc = -unitcells[0] / n_layers * a3_bottom - lower_origin

            offset_absolute = self._offset_absolute
            occupancy_low = np.min(probability_top)
            occupancy_span = np.max(probability_top) - occupancy_low
            if occupancy_span == 0.0:
                if offset_absolute != 0.0:
                    raise ValueError(
                        "EpitaxyInterface offset requires an occupancy profile "
                        "that spans the film-bulk transition"
                    )
                offset_profile = np.zeros_like(probability_top)
            else:
                # Normalize the represented occupancy profile so truncating
                # its statistical tails does not leave a displacement jump at
                # either stacking boundary.
                offset_profile = (
                    offset_absolute
                    * (probability_top - occupancy_low)
                    / occupancy_span
                )
            # The lower support boundary is the physical anchor shared by the
            # strain-coupled field and the unstrained semi-infinite bulk.
            # Translate
            # both using the ideal lower-lattice boundary location. The
            # coupled statistical boundary is then free to move by the
            # displacement accumulated through the strain field. The
            # displacement at the upper support boundary is passed to every
            # subsequently stacked component.
            upper_layer_id = self.layer_order[-1]
            upper_layer_space = np.diff(
                self.layerpos,
                append=self.layerpos[0] + 1,
            )[-1]
            upper_boundary = (
                self.uc_top.layerpos[upper_layer_id] + upper_layer_space
            )
            coupled_upper_mat = coupled_top[-1][-1]
            ideal_upper_mat = ideal_top[-1][-1]
            coupled_upper = (
                coupled_upper_mat[2, 3]
                - ideal_bottom_loc / a3_top
                + coupled_upper_mat[2, 2] * upper_boundary
            ) * a3_top
            ideal_upper = (
                ideal_upper_mat[2, 3]
                - ideal_top_loc / a3_top
                + ideal_upper_mat[2, 2] * upper_boundary
            ) * a3_top
            self._strain_coupling_displacement = strain_coupling * (
                coupled_upper - ideal_upper
            )
            for i, (uc_t, uc_b) in enumerate(zip(self.top_layers, self.bottom_layers)):
                for coupled_mat, ideal_mat, profile_offset in zip(
                    coupled_top[i],
                    ideal_top[i],
                    offset_profile[:, i],
                ):
                    coupled_mat = np.copy(coupled_mat)
                    ideal_mat = np.copy(ideal_mat)
                    coupled_mat[2, 3] -= ideal_bottom_loc / a3_top
                    ideal_mat[2, 3] -= ideal_top_loc / a3_top
                    lateral = (ideal_top_loc / a3_top
                               * np.asarray(uc_t.stacking_translation[:2]))
                    coupled_mat[:2, 3] -= lateral
                    ideal_mat[:2, 3] -= lateral
                    interpolated = ideal_mat + strain_coupling * (
                        coupled_mat - ideal_mat
                    )
                    top_offset = (
                        (1.0 - strain_coupling) * offset_absolute
                        + strain_coupling * profile_offset
                    )
                    interpolated[2, 3] += top_offset / a3_top
                    uc_t.coherentDomainMatrix.append(interpolated)

                for coupled_mat, ideal_mat, profile_offset in zip(
                    coupled_bottom[i],
                    ideal_bottom[i],
                    offset_profile[:, i],
                ):
                    coupled_mat = np.copy(coupled_mat)
                    ideal_mat = np.copy(ideal_mat)
                    coupled_mat[2, 3] -= ideal_bottom_loc / a3_bottom
                    ideal_mat[2, 3] -= ideal_bottom_loc / a3_bottom
                    lateral = (ideal_bottom_loc / a3_bottom
                               * np.asarray(uc_b.stacking_translation[:2]))
                    coupled_mat[:2, 3] -= lateral
                    ideal_mat[:2, 3] -= lateral
                    interpolated = ideal_mat + strain_coupling * (
                        coupled_mat - ideal_mat
                    )
                    interpolated[2, 3] += (
                        strain_coupling * profile_offset / a3_bottom
                    )
                    uc_b.coherentDomainMatrix.append(interpolated)

                # These domains remove the fixed semi-infinite bulk at the
                # same unstrained coordinates used by UnitCell.F_bulk.
                for ideal_mat in ideal_bottom[i]:
                    fixed_bulk_mat = np.copy(ideal_mat)
                    fixed_bulk_mat[:, 3] -= (ideal_bottom_loc / a3_bottom
                        * np.asarray(uc_b.stacking_translation))
                    uc_b.coherentDomainMatrix.append(fixed_bulk_mat)

            self._loc_absolute_ref = 0.0
            self._loc_absolute = self.below_H
            _translate_domains(self.top_layers, self.below_H, self._below_registry)
            _translate_domains(self.bottom_layers, self.below_H, self._below_registry)
            self._replacement_bounds = (
                self.below_H - ideal_bottom_loc,
                self.below_H - ideal_bottom_loc
                + len(unitcells) / n_layers * a3_bottom,
            )
            # Conservative support is the union of BOTH generated material
            # fields and the exact replacement window. Endpoints are structural
            # layer boundaries in Angstrom, not atomic positions or occupancy
            # thresholds. Exclude appended sharp-reference subtraction domains.
            bounds = list(self._replacement_bounds)
            plane_origins = []
            for layers, parent, spacings in (
                (self.top_layers, self.uc_top, top_layer_space),
                (self.bottom_layers, self.uc_bottom, bottom_layer_space),
            ):
                for layer, layer_id, spacing in zip(layers, self.layer_order, spacings):
                    matrices = np.asarray(
                        layer.coherentDomainMatrix[:len(probability_top)])
                    start = parent.layerpos[layer_id]
                    endpoints = (matrices[:, 2, 3, None]
                                 + matrices[:, 2, 2, None]
                                 * np.array([start, start + spacing])) * parent.a[2]
                    bounds.extend((float(endpoints.min()), float(endpoints.max())))
                    plane_origins.append(endpoints[:, 0])
            self._support_bounds = min(bounds), max(bounds)
            self._create_reference_layers(*self._replacement_bounds)
            # One optical grid point per structural index. Translate each
            # material's physical slab back from this occupancy-weighted
            # origin during optical assembly. Atomic coordinates stay intact.
            self._separate_optical_planes = False
            pairs = zip(self.top_layers, self.bottom_layers)
            for i, (upper, lower) in enumerate(pairs):
                dz = plane_origins[n_layers + i] - plane_origins[i]
                # Suppress coordinate roundoff in Å for coincident planes.
                # The omitted translation and its integrated correction both
                # tend to zero at registration.
                dz[np.abs(dz) < 1e-12] = 0.
                active = np.any(dz)
                self._separate_optical_planes |= bool(active)
                upper._optical_anchor_shift = (
                    probability_bottom[:, i] * dz if active else None
                )
                lower._optical_anchor_shift = (
                    # Exact lower-reference domains appended by closure already
                    # use their original absolute optical placement. Only the
                    # generated interface populations need an anchor shift.
                    np.r_[-probability_top[:, i] * dz,
                          np.zeros(len(lower.coherentDomainMatrix) - len(dz))]
                    if active else None
                )
            self._end_layer_number = self.layer_order[-1]
            self._structural_support_end = stop
            self._basis_created = np.copy(self.basis)
            self._repeat_created = self._repeat_signature()
        else:
            raise NotImplementedError(f"{self.type} is not a valid interface model")

    def F_uc(self, h, k, l):  # noqa: E741
        """Return the interface structure factor in electrons.

        Upper- and lower-material amplitudes are first converted to area
        densities using their own :attr:`UnitCell.uc_area`, added, and then
        multiplied by the lower unit-cell area. The returned amplitude
        therefore corresponds to one lower lateral unit cell.

        :param numpy.ndarray h:
            Reference-frame reciprocal coordinate in r.l.u.
        :param numpy.ndarray k:
            Reference-frame reciprocal coordinate in r.l.u.
        :param numpy.ndarray l:
            Reference-frame reciprocal coordinate in r.l.u.
        :returns:
            Complex interface amplitude in electrons.
        :rtype: numpy.ndarray
        """
        if np.any(self._basis_created != self.basis) or self._repeat_state_changed():
            self.createInterfaceCells()
        if ctr_accel_enabled():
            h, k, l = _ensure_contiguous(h, k, l, testOnly=False, astype=np.float64)  # noqa: E741
        return _material_factor(self, self._interface_scattering_cells(), h, k, l,
                                EpitaxyInterface._sum_interface)

    def _interface_scattering_cells(self):
        for uc_t, uc_b in zip(self.top_layers, self.bottom_layers):
            yield from self._scattering_cells(uc_t, "top")
            yield from self._scattering_cells(uc_b, "bottom")
        yield from self._reference_layers

    def _sum_interface(self, cells, h, k, ell, states=None):
        result = _batch_amplitude(self, cells, h, k, ell, states, self.uc_area)
        if result is not None:
            return result
        F = np.zeros_like(ell, dtype=np.complex128)
        for cell in cells:
            F += self.uc_area * cell.F_uc(h, k, ell) / cell.uc_area
        return F

    def zDensity_G(self, z, h, k):
        if np.any(self._basis_created != self.basis) or self._repeat_state_changed():
            self.createInterfaceCells()
        rho = np.zeros_like(z, dtype=np.complex128)
        for uc_t, uc_b in zip(self.top_layers, self.bottom_layers):
            rho += uc_t.zDensity_G(z, h, k)
            rho += uc_b.zDensity_G(z, h, k)
        for layer in self._reference_layers:
            rho += layer.zDensity_G(z, h, k)
        return rho

    def optical_profile(self):
        """Return the combined homogeneous optical profile of the interface.

        :returns:
            C-contiguous ``(N, 3)`` array with columns ``z``, ``delta``, and
            ``beta``.
        :rtype: numpy.ndarray
        """
        if np.any(self._basis_created != self.basis) or self._repeat_state_changed():
            self.createInterfaceCells()
        self._ensure_optical_bookkeeping()
        profiles = [uc.optical_profile() for uc in self.top_layers]
        profiles.extend(_without_empty_bookkeeping(uc, uc.optical_profile())
                        for uc in self.bottom_layers)
        profiles.extend(uc.optical_profile() for uc in self._reference_layers)
        return combine_profiles(*profiles)

    def addFitParameter(self, indexarray, limits=(-np.inf, np.inf), **kwarg):
        """to assign multiple unitcells with the same fitparameter, provide list of
        unitcell names as kwarg `unitcell`
        """
        if len(np.array(indexarray).shape) < 2:
            return super().addFitParameter(indexarray, limits, **kwarg)
        if "unitcell" not in kwarg:
            raise ValueError(
                "Missing unit cell name. Provide unit cell name as kwarg 'unitcell'"
            )
        if isinstance(kwarg["unitcell"], list):
            fp = []
            for ucn in kwarg["unitcell"]:
                fp.append(self[ucn].addFitParameter(indexarray, limits, **kwarg))
            return fp
        else:
            return self[kwarg["unitcell"]].addFitParameter(indexarray, limits, **kwarg)

    def addRelParameter(self, indexarray, factors, limits=(-np.inf, np.inf), **kwarg):
        """to assign multiple unitcells with the same fitparameter, provide list of
        unitcell names as kwarg `unitcell`
        """
        if len(np.array(indexarray).shape) < 2:
            return super().addRelParameter(indexarray, factors, limits, **kwarg)
        if "unitcell" not in kwarg:
            raise ValueError(
                "Missing unit cell name. Provide unit cell name as kwarg 'unitcell'"
            )
        if isinstance(kwarg["unitcell"], list):
            fp = []
            for ucn in kwarg["unitcell"]:
                fp.append(
                    self[ucn].addRelParameter(indexarray, factors, limits, **kwarg)
                )
            return fp
        else:
            return self[kwarg["unitcell"]].addRelParameter(
                indexarray, factors, limits, **kwarg
            )

    def getStartParamAndLimits(self, force_recalculate=False):
        """Return interface, material and independent order fit values and limits."""
        values = [super().getStartParamAndLimits(force_recalculate)]
        values.extend(child.getStartParamAndLimits(force_recalculate)
                      for child in self._owned_components())
        return tuple(np.concatenate([value[i] for value in values]) for i in range(3))

    def setFitParameters(self, x):
        """Apply interface, material and independent order parameters."""
        count = len(self.parameters["absolute"]) + len(self.parameters["relative"])
        super().setFitParameters(x[:count])
        if self.profile is not None:
            self.profile = SkellamProfile(
                *self.basis[:2], self.profile.tail_probability)
        for child in self._owned_components():
            stop = count + len(child.fitparnames)
            child.setFitParameters(x[count:stop])
            count = stop

    def setLimits(self, limits):
        """Set limits in the same order as the combined fit vector."""
        count = len(self.parameters["absolute"]) + len(self.parameters["relative"])
        super().setLimits(limits[:count])
        for child in self._owned_components():
            stop = count + len(child.fitparnames)
            child.setLimits(limits[count:stop])
            count = stop

    def setFitErrors(self, errors):
        """Propagate errors to the interface, material and order parameters."""
        count = len(self.parameters["absolute"]) + len(self.parameters["relative"])
        super().setFitErrors(None if errors is None else errors[:count])
        for child in self._owned_components():
            stop = count + len(child.fitparnames)
            child.setFitErrors(None if errors is None else errors[count:stop])
            count = stop

    def getFitErrors(self):
        """Return errors for the combined fit vector."""
        return np.concatenate([
            super().getFitErrors(),
            *(child.getFitErrors() for child in self._owned_components())])

    @property
    def fitparnames(self):
        """Return names of interface, material and independent order parameters."""
        return super().fitparnames + [name for child in self._owned_components()
                                      for name in child.fitparnames]

    @property
    def priors(self):
        """Return priors for the combined fit vector."""
        return super().priors + [prior for child in self._owned_components()
                                for prior in child.priors]

    def parametersToDict(self):
        """Save interface, material and independent order fit settings."""
        result = super().parametersToDict()
        result["unitcells"] = {"top": self.uc_top.parametersToDict(),
                               "bottom": self.uc_bottom.parametersToDict()}
        result["crystallinity_profiles"] = self._order_settings(include_fit=True)
        return result

    def clearParameters(self):
        """Clear fit definitions while retaining the current physical model."""
        super().clearParameters()
        for child in self._owned_components():
            child.clearParameters()

    def parametersFromDict(self, d, override_values=True):
        """Restore fit settings, including v1.5.0 HDF5 companions.

        Two-element legacy baselines are expanded from ``[Width, Skew]`` to
        ``[Width, Skew, 1, 0]`` before applying the stored fit parameters.

        :param dict d:
            Interface fit settings decoded from the companion HDF5 file.
        :param bool override_values:
            Apply stored fit-parameter values to the interface basis.
        """
        self._restore_order_settings(d.get("crystallinity_profiles", {}))
        self.uc_top.parametersFromDict(d["unitcells"]["top"], override_values)
        self.uc_bottom.parametersFromDict(d["unitcells"]["bottom"], override_values)
        interface_parameters = dict(d)
        basis_0 = np.asarray(interface_parameters["basis_0"], dtype=np.float64)
        if basis_0.size == 2:
            # orGUI v1.5.0 HDF5 companions stored only Width and Skew.
            # Preserve their fully strain-coupled, zero-offset behavior.
            basis_0 = np.concatenate((basis_0, [1.0, 0.0]))
        elif basis_0.size != 4:
            raise ValueError(
                "EpitaxyInterface fit settings require either the v1.5.0 "
                "Width/Skew basis or the current four-parameter basis"
            )
        interface_parameters["basis_0"] = basis_0
        super().parametersFromDict(interface_parameters, override_values)

    def updateFromParameters(self):
        """Update basis from the values stored in the Parameters"""
        for child in self._owned_components():
            child.updateFromParameters()
        super().updateFromParameters()
        if self.profile is not None:
            self.profile = SkellamProfile(
                self.basis[0],
                self.basis[1],
                self.profile.tail_probability,
            )

    def __getitem__(self, uc_name_or_index):
        if isinstance(uc_name_or_index, str):
            if uc_name_or_index.lower() in ["top", "t", "upper", self.uc_top.name]:
                return self.uc_top
            elif uc_name_or_index.lower() in [
                "bottom",
                "b",
                "lower",
                self.uc_bottom.name,
            ]:
                return self.uc_bottom
            else:
                raise KeyError(
                    f"No unit cell {uc_name_or_index} in EpitaxyInterface {self.name}"
                )
        else:
            raise ValueError(f"must be str, not {type(uc_name_or_index)}")

    def parameter_list(self):
        """Return all interface, material and independent order fit parameters."""
        return super().parameter_list() + [
            parameter for child in self._owned_components()
            for parameter in child.parameter_list()
        ]

    @classmethod
    def fromStr(cls, string):
        """Deserialize a current or v1.5.0 text interface.

        The v1.5.0 two-parameter representation is upgraded to a fully
        strain-coupled, zero-offset interface.

        :param str string:
            Serialized EpitaxyInterface section from an ``.xtal`` or ``.xpr``
            model.
        :returns:
            Reconstructed interface.
        :rtype: EpitaxyInterface
        """
        with util.StringIO(string) as f:
            # parse header
            line = next_skip_comment(f).split()
            if line[0].lower() != "type":
                raise ValueError(
                    "You must specify a epitaxy type in line 1."
                    f" Available are {EpitaxyInterface.avail_types}"
                )
            if line[1].lower() not in EpitaxyInterface.avail_types:
                raise ValueError(
                    f"Expitaxy type {line[1]} is not valid."
                    f" Must be one of {EpitaxyInterface.avail_types}"
                )
            ep_type = line[1].lower()

            statistics = dict()
            parameter_header = None
            line = next_skip_comment(f)
            while "Width" in line or "=" in line:  # parameter header or statistics line
                if "Width" in line:
                    parameter_header = line.strip()
                elif "=" in line:
                    try:
                        splitted = [n.split(",") for n in line.split("=")]
                        splitted = [item for sublist in splitted for item in sublist]
                        for i in range(0, len(splitted), 2):
                            statistics[splitted[i].strip()] = float(splitted[i + 1])
                    except Exception:
                        print(f"Cannot read statistics string: {line}")
                line = next_skip_comment(f)
            if parameter_header not in (
                cls.parameterOrder,
                cls.legacyParameterOrder,
            ):
                raise ValueError(
                    "EpitaxyInterface parameter header must be either "
                    f"'{cls.parameterOrder}' or the v1.5.0 header "
                    f"'{cls.legacyParameterOrder}'"
                )
            # epitaxy parameters
            sline = line.split()
            if "+-" in sline:
                params = re.findall(r"\(([^)]+)", line)
                params_array = np.array(
                    [np.array(p.split("+-"), dtype=np.float64) for p in params]
                ).T
                basis = params_array[0]
                errors = params_array[1]
            else:
                basis = np.array(sline, dtype=np.float64)
                errors = None
            expected_size = (
                2 if parameter_header == cls.legacyParameterOrder else 4
            )
            if basis.size != expected_size:
                raise ValueError(
                    f"EpitaxyInterface header '{parameter_header}' requires "
                    f"{expected_size} parameter values"
                )
            if expected_size == 2:
                basis = np.concatenate((basis, [1.0, 0.0]))
                if errors is not None:
                    errors = np.concatenate((errors, [np.nan, np.nan]))

        sp_str = string.splitlines()
        top_pos = -1
        bottom_pos = -1
        for i, line in enumerate(sp_str):
            header = line.split(maxsplit=1)
            if header[:1] == ["TopUnitCell"] and top_pos < 0:
                top_pos = i
            if header[:1] == ["BottomUnitCell"] and bottom_pos < 0:
                bottom_pos = i
            if top_pos != -1 and bottom_pos != -1:
                break
        else:
            msg = "Cannot create EpitaxyInterface. "
            if top_pos < 0:
                msg += "No TopUnitCell provided. "
            if bottom_pos < 0:
                msg += "No BottomUnitCell provided."
            raise ValueError(msg)

        classname_top, top_name = sp_str[top_pos].split(maxsplit=1)
        classname_bottom, bottom_name = sp_str[bottom_pos].split(maxsplit=1)

        assert classname_top == "TopUnitCell"
        assert classname_bottom == "BottomUnitCell"

        if top_pos < bottom_pos:
            top_uc_str = "\n".join(sp_str[top_pos + 1 : bottom_pos])
            bottom_uc_str = "\n".join(sp_str[bottom_pos + 1 :])
        else:
            top_uc_str = "\n".join(sp_str[top_pos + 1 :])
            bottom_uc_str = "\n".join(sp_str[bottom_pos + 1 : top_pos])

        uc_top = UnitCell.fromStr(top_uc_str)
        uc_bottom = UnitCell.fromStr(bottom_uc_str)

        uc_top.name = top_name
        uc_bottom.name = bottom_name

        tail_probability = _parse_float_metadata(
            string, "tail_probability", DEFAULT_TAIL_PROBABILITY
        )
        profile = SkellamProfile(basis[0], basis[1], tail_probability)
        epit = cls(
            uc_top,
            uc_bottom,
            ep_type,
            profile=profile,
            fixed_ucs=int(_parse_float_metadata(string, "fixed_ucs", 0)),
            layer_transition=_parse_layer_transition(string),
        )
        epit.statistics = statistics
        epit.basis = basis
        epit.basis_0 = np.copy(basis)
        epit.errors = errors
        epit._order_from_str(string)
        return epit

    def toStr(self, showErrors=True):
        """Serialize the interface as plain text.

        :param bool showErrors:
            Include propagated interface and nested unit-cell errors.
        :returns:
            Plain-text interface representation.
        :rtype: str
        """
        s = f"type {self.type}"
        s += (
            "\n"
            + EpitaxyInterface.parameterOrder
            + "\n"
            + self.epitToStr(showErrors=showErrors)
        )
        if (
            self.profile is not None
            and self.profile.tail_probability != DEFAULT_TAIL_PROBABILITY
        ):
            s += f"\ntail_probability: {self.profile.tail_probability:.17g}"
        s += self._order_to_str()
        if self.fixed_ucs:
            s += f"\nfixed_ucs: {self.fixed_ucs}"
        metadata = self._stacking_metadata_to_str()
        if metadata:
            s += "\n" + metadata.rstrip()
        s += "\n\n"
        s += f"TopUnitCell {self.uc_top.name}\n"
        s += self.uc_top.toStr(showErrors=showErrors) + "\n\n"
        s += f"BottomUnitCell {self.uc_bottom.name}\n"
        s += self.uc_bottom.toStr(showErrors=showErrors) + "\n"
        return s

    def __repr__(self):
        return self.toStr()

    def epitToStr(self, showErrors=True):
        """Serialize the interface basis and optional propagated uncertainties."""
        return self._basis_to_str(showErrors)


class Film(_LayerStackingMixin, LinearFitFunctions):
    _endpoint_layers = None  # Also the default for pre-endpoint pickles.
    _support_end = None
    parameterOrder = "Width/layers"

    parameterLookup = {"W": 0}

    parameterLookup_inv = dict(map(reversed, parameterLookup.items()))

    def __init__(self, unitcell, **kwargs):
        """Create a Film with a nominal width or fixed structural endpoint.

        :param UnitCell unitcell: Repeating film material.
        :param float width_layers: Nonnegative nominal W; defaults to zero.
            Fractional values retain the existing layer-rounding convention.
            W is not an exact physical thickness in Angstrom.
        :param int endpoint_layers: Exclusive boundary counted in structural
            layers from the preceding epitaxial interface's structural zero.
            Mutually exclusive with width_layers. This discrete choice has
            no continuous Film width fit parameter.
        :raises ValueError: For invalid or conflicting widths and endpoints.
        """
        super().__init__()
        endpoint = kwargs.pop("endpoint_layers", None)
        if endpoint is not None and "width_layers" in kwargs:
            raise ValueError("Specify only one of width_layers and endpoint_layers")
        width = float(kwargs.pop("width_layers", 0.0))
        if not np.isfinite(width) or width < 0:
            raise ValueError("Film width_layers must be finite and nonnegative")
        self.type = type
        self.set_ucs(unitcell, **kwargs)
        self.basis = np.array([width])
        self._basis_created = np.array([np.nan])
        self.basis_0 = np.array([width])
        self.errors = None
        if "name" in kwargs:
            self.name = kwargs["name"]
        else:
            self.name = "unnamed"

        self.below_loc = 0.0
        self.below_H = 0.0
        self.below_layer = -1.0
        if endpoint is not None:
            self._fix_endpoint(endpoint)
        self._initialize_layer_stacking(kwargs)

    @property
    def endpoint_layers(self):
        """Fixed exclusive structural index, or None for nominal width."""
        return self._endpoint_layers

    def _fix_endpoint(self, endpoint):
        if (isinstance(endpoint, bool)
                or not isinstance(endpoint, (int, np.integer)) or endpoint < 0):
            raise ValueError("Film endpoint_layers must be a nonnegative integer")
        self._endpoint_layers = int(endpoint)
        # Retain the nested motif's fit parameters, never a continuous W.
        LinearFitFunctions.__init__(self)
        self.parameterLookup = {}
        self.parameterLookup_inv = {}
        self.parameterOrder = ""
        self._basis_created = np.array([])
        self._repeat_created = None

    def _bind_underlying_component(self, component):
        if self.endpoint_layers is None:
            return
        if not isinstance(component, EpitaxyInterface):
            raise ValueError("Fixed film endpoint requires an epitaxial interface")
        if len(component.top_layers) != len(self.layer_order):
            raise ValueError("Film and interface require equal cycle lengths")
        self._support_end = component.structural_support_end

    def domain_children(self):
        """Return the film's source motif before stacking and layer generation."""
        return {"unitcell": self.unitcell}

    def _refresh_domain_sources(self):
        self.set_ucs(self.unitcell)
        self._set_layer_order(self.layer_order, self._layer_order_indices)
        self._basis_created[:] = np.nan

    def set_ucs(self, unitcell, **kwargs):
        if isinstance(unitcell, Sublattice):
            self._sublattice_selection = unitcell
            unitcell = unitcell.parent
        self.unitcell = unitcell
        self.uc_layers = self.unitcell.split_in_layers()
        _carry_motif(unitcell, self.uc_layers.values(), film_geometry=True)
        self._layer_ids = np.array(list(self.uc_layers))
        self._layer_ucs_base = [self.uc_layers[uc] for uc in self._layer_ids]
        self._layerpos_base = np.array(
            [self.unitcell.layerpos[i] for i in self._layer_ids]
        )
        self.layer_ucs = list(self._layer_ucs_base)
        self.layerpos = np.copy(self._layerpos_base)

    @property
    def layers(self):
        """Return the cyclic layer identifiers."""
        return np.copy(self._layer_ids)

    @property
    def uc_area(self):
        """Return the Film lateral unit-cell area in Angstrom squared."""
        return self.unitcell.uc_area

    def _set_layer_order(self, layer_order, order):
        self.layer_order = np.asarray(layer_order)
        self._layer_order_indices = np.asarray(order)
        self.layer_ucs = [self._layer_ucs_base[i] for i in order]
        self.layerpos = _unwrapped_layer_positions(self._layerpos_base, order)
        # A fixed Film has an empty fit basis, so NaN basis sentinels alone
        # cannot invalidate its geometry after a change of layer order.
        self._repeat_created = None

    def setReferenceUnitCell(self, uc, rotMatrix=np.identity(3)):
        """Set the reference frame on the Film and every generated layer.

        :param UnitCell uc:
            Unit cell defining input reciprocal lattice units.
        :param numpy.ndarray rotMatrix:
            Optional 3-by-3 rotation from the reference frame into the Film
            crystal frame.
        """
        self.unitcell.setReferenceUnitCell(uc, rotMatrix)
        for layer in self._layer_ucs_base:
            layer.setReferenceUnitCell(uc, rotMatrix)

    def setEnergy(self, E):
        """Set X-ray energy for the Film and generated layers.

        :param float E:
            X-ray energy in eV.
        """
        self.E = E
        self.unitcell.setEnergy(E)
        for layer in self._layer_ucs_base:
            layer.setEnergy(E)

    @property
    def loc_absolute(self):
        return self.pos_absolute

    def set_below(self, loc, height):
        """Place Film above support while retaining its nominal width origin.

        :param float loc:
            Nominal lower boundary in Angstrom, used as the origin of
            :attr:`basis` width.
        :param float height:
            Physical upper support height in Angstrom. Generated unstrained
            Film layers begin here.
        """
        self.below_loc = loc
        self.below_H = height
        self.createLayers()

    @property
    def height_absolute(self):
        if np.any(self._basis_created != self.basis) or self._repeat_state_changed():
            self.createLayers()
        if self._layers_to_create == 0:
            return self.below_H
        upper_layer_id = self.end_layer_number
        upper_layer = self.uc_layers[upper_layer_id]
        idx = self.layer_ucs.index(upper_layer)
        pos = upper_layer.coherentDomainMatrix[-1][2, 3] * upper_layer.a[2]
        strain = upper_layer.coherentDomainMatrix[-1][2, 2]
        layerpos = self.unitcell.layerpos[upper_layer_id]
        layer_space = np.diff(self.layerpos, append=self.layerpos[0] + 1)
        H = pos + strain * (layerpos + layer_space[idx]) * upper_layer.a[2]
        return H

    @property
    def pos_absolute(self):
        if np.any(self._basis_created != self.basis) or self._repeat_state_changed():
            self.createLayers()
        if self._layers_to_create == 0:
            return self.below_H
        lower_layer = self.layer_ucs[0]
        matrix = lower_layer.coherentDomainMatrix[0]
        layer_id = self.layer_order[0]
        H = (
            matrix[2, 3] + matrix[2, 2] * self.unitcell.layerpos[layer_id]
        ) * lower_layer.a[2]
        return H

    @pos_absolute.setter
    def pos_absolute(self, pos):
        if np.any(self._basis_created != self.basis) or self._repeat_state_changed():
            self.createLayers()
        delta_height = pos - self.pos_absolute
        _move_domains(self.layer_ucs, delta_height)
        self.below_H = pos

    @property
    def end_layer_number(self):
        if np.any(self._basis_created != self.basis) or self._repeat_state_changed():
            self.createLayers()
        return self._end_layer_number

    def createLayers(self):
        """Create unstrained Film layers above lower-component support.

        The Film width in :attr:`basis` is measured from ``below_loc``. When
        the component below has already generated support up to ``below_H``,
        only the remaining width is represented by Film layers.

        Width remains nominal structural layers: consumed support in Angstrom
        is converted using the average spacing ``a[2] / n_layers``, and the
        remainder is rounded to an integer layer count. Unequally spaced
        cycles therefore do not interpret width as an exact physical height.

        For a fixed endpoint, subtract the interface's current exclusive
        support index in structural layers. Placement still starts at the
        physical support height in Angstrom.
        """
        # `self.layer_ucs[i].basis` is built once, in `set_ucs`, as a numpy
        # *view* into `self.unitcell.basis` (via `UnitCell.split_in_layers`).
        # `copy.deepcopy` -- used once per fit by `CTROptimizer.__init__` --
        # and pickling -- used by multiprocessing-based optimizers -- both
        # materialize a numpy view as an independent, disconnected array,
        # silently freezing every layer's atoms at whatever values
        # `self.unitcell.basis` held at copy time, permanently, for the life
        # of that copy: later fit-parameter updates to `self.unitcell.basis`
        # (Debye-Waller factors, Wyckoff `u`, strain, ...) would then have no
        # effect on the atoms actually summed in `F_uc`. Re-synchronize every
        # layer's atom rows from the live `self.unitcell.basis` explicitly on
        # every call instead of relying on aliasing that copying may have
        # silently broken.
        for layer_id, uc in zip(self._layer_ids, self._layer_ucs_base):
            uc.basis[:] = self.unitcell.basis[self.unitcell.basis[:, 7] == layer_id]
            uc.stacking_translation = self.unitcell.stacking_translation
            if hasattr(self.unitcell, '_sublattice_site_ids'):
                uc._sublattice_site_ids = self.unitcell._sublattice_site_ids[
                    self.unitcell.basis[:, 7] == layer_id].copy()

        n_layers_in_uc = len(self.unitcell.layers)
        if self.endpoint_layers is not None:
            if self._support_end is None:
                raise ValueError("Stack the fixed Film on its interface first")
            layers_to_create = self.endpoint_layers - self._support_end
            if layers_to_create < 0:
                raise ValueError(
                    f"Film endpoint {self.endpoint_layers} is below interface "
                    f"support end {self._support_end}"
                )
        else:
            scaled_width = self.basis[0] - n_layers_in_uc * (
                (self.below_H - self.below_loc) / self.unitcell.a[2]
            )
            if scaled_width < 0 and not np.isclose(scaled_width, 0.0):
                raise ValueError(
                    "Effective film width is shorter than lower-component support"
                )
            layers_to_create = int(round(scaled_width, 0))
        for i, uc in enumerate(self.layer_ucs):
            uc.coherentDomainMatrix = []
            uc.coherentDomainOccupancy = []

        self._layers_to_create = layers_to_create
        if layers_to_create == 0:
            self._end_layer_number = self.layer_order[-1]
            self._basis_created = np.copy(self.basis)
            self._repeat_created = self._repeat_signature()
            return

        mat_0 = np.vstack((np.identity(3).T, np.array([0, 0, 0]))).T
        strain = self.unitcell.coherentDomainMatrix[0][2, 2]
        occup = _motif_population(self.unitcell)

        for layer_index in range(layers_to_create):
            order_index = layer_index % n_layers_in_uc
            cycle_index = layer_index // n_layers_in_uc
            uc = self.layer_ucs[order_index]
            mat_i = np.copy(mat_0)
            layer_id = self.layer_order[order_index]
            relative_layer_position = (
                cycle_index + self.layerpos[order_index] - self.layerpos[0]
            )
            layer_offset = relative_layer_position - self.unitcell.layerpos[layer_id]

            mat_i[2, 2] = strain
            mat_i[2, 3] = layer_offset * strain
            mat_i[:2, 3] = layer_offset * np.asarray(uc.stacking_translation[:2])

            uc.coherentDomainMatrix.append(mat_i)
            uc.coherentDomainOccupancy.append(occup)

        upper_layer = uc.basis[0, 7]
        self._end_layer_number = upper_layer
        _translate_domains(self.layer_ucs, self.below_H, self._below_registry)

        self._basis_created = np.copy(self.basis)
        self._repeat_created = self._repeat_signature()

    def _scattering_cells(self, cell):
        selection = getattr(self, '_sublattice_selection', None)
        if selection is not None:
            cell = _select_cell(cell, selection)
            if cell is None:
                return []
        surface = getattr(self, "_crystallinity_surface", None)
        return ([cell] if surface is None else
                surface._scattering_cells(cell, "film"))

    def F_uc(self, h, k, l):  # noqa: E741
        """Return the Film structure factor in electrons.

        The result is the unnormalized sum over all generated Film layers and
        corresponds to one lateral Film unit cell.

        :param numpy.ndarray h:
            Reference-frame reciprocal coordinate in r.l.u.
        :param numpy.ndarray k:
            Reference-frame reciprocal coordinate in r.l.u.
        :param numpy.ndarray l:
            Reference-frame reciprocal coordinate in r.l.u.
        :returns:
            Complex Film amplitude in electrons.
        :rtype: numpy.ndarray
        """
        if np.any(self._basis_created != self.basis) or self._repeat_state_changed():
            self.createLayers()
        if ctr_accel_enabled():
            h, k, l = _ensure_contiguous(h, k, l, testOnly=False, astype=np.float64)  # noqa: E741
        cells = (cell for uc in self.layer_ucs for cell in self._scattering_cells(uc))
        return _material_factor(self, cells, h, k, l, _layer_sum)

    def zDensity_G(self, z, h, k):
        if np.any(self._basis_created != self.basis) or self._repeat_state_changed():
            self.createLayers()
        rho = np.zeros_like(z, dtype=np.complex128)
        for uc in self.layer_ucs:
            selection = getattr(self, '_sublattice_selection', None)
            if selection is not None:
                uc = _select_cell(uc, selection)
                if uc is None:
                    continue
            rho += uc.zDensity_G(z, h, k)
        return rho

    def optical_profile(self):
        """Return the combined homogeneous optical profile of the Film.

        :returns:
            C-contiguous ``(N, 3)`` array with columns ``z``, ``delta``, and
            ``beta``.
        :rtype: numpy.ndarray
        """
        if np.any(self._basis_created != self.basis) or self._repeat_state_changed():
            self.createLayers()
        selection = getattr(self, '_sublattice_selection', None)
        cells = self.layer_ucs
        if selection is not None:
            cells = [_select_cell(cell, selection, keep_geometry=True)
                     for cell in cells]
        return combine_profiles(*(uc.optical_profile() for uc in cells))

    def addFitParameter(self, indexarray, limits=(-np.inf, np.inf), **kwarg):
        """to assign multiple unitcells with the same fitparameter, provide list of
        unitcell names as kwarg `unitcell`
        """
        if len(np.array(indexarray).shape) < 2:
            if self.endpoint_layers is not None:
                raise ValueError("A fixed film endpoint cannot be fitted as a width")
            return super().addFitParameter(indexarray, limits, **kwarg)

        source = getattr(self, '_sublattice_selection', self.unitcell)
        return source.addFitParameter(indexarray, limits, **kwarg)

    def addRelParameter(self, indexarray, factors, limits=(-np.inf, np.inf), **kwarg):
        """to assign multiple unitcells with the same fitparameter, provide list of
        unitcell names as kwarg `unitcell`
        """
        if len(np.array(indexarray).shape) < 2:
            if self.endpoint_layers is not None:
                raise ValueError("A fixed film endpoint cannot be fitted as a width")
            return super().addRelParameter(indexarray, factors, limits, **kwarg)
        source = getattr(self, '_sublattice_selection', self.unitcell)
        return source.addRelParameter(indexarray, factors, limits, **kwarg)

    def getStartParamAndLimits(self, force_recalculate=False):
        # if self.basis_0 is None:
        #    self.basis_0 = np.copy(self.basis)
        x0, lower, upper = super().getStartParamAndLimits(
            force_recalculate
        )  # absolute and relative
        uc_x0, uc_lower, uc_upper = self.unitcell.getStartParamAndLimits(
            force_recalculate
        )
        return (
            np.concatenate([x0, uc_x0]),
            np.concatenate([lower, uc_lower]),
            np.concatenate([upper, uc_upper]),
        )

    def setFitParameters(self, x):
        abs_rel_no = len(self.parameters["absolute"]) + len(self.parameters["relative"])
        fp_no = len(self.unitcell.fitparnames)
        super().setFitParameters(x[:abs_rel_no])
        self.unitcell.setFitParameters(x[abs_rel_no : abs_rel_no + fp_no])

    def setLimits(self, lim):
        abs_rel_no = len(self.parameters["absolute"]) + len(self.parameters["relative"])
        fp_no = len(self.unitcell.fitparnames)
        super().setLimits(lim[:abs_rel_no])
        self.unitcell.setLimits(lim[abs_rel_no : abs_rel_no + fp_no])

    def setFitErrors(self, errors):
        if errors is None:
            super().setFitErrors(None)
            self.unitcell.setFitErrors(None)
            return
        abs_rel_no = len(self.parameters["absolute"]) + len(self.parameters["relative"])
        fp_no = len(self.unitcell.fitparnames)
        super().setFitErrors(errors[:abs_rel_no])
        self.unitcell.setFitErrors(errors[abs_rel_no : abs_rel_no + fp_no])

    def getFitErrors(self):
        err = super().getFitErrors()
        err_uc = self.unitcell.getFitErrors()
        return np.concatenate([err, err_uc])

    @property
    def fitparnames(self):
        return super().fitparnames + self.unitcell.fitparnames

    @property
    def priors(self):
        return super().priors + self.unitcell.priors

    def parametersToDict(self):
        d = super().parametersToDict()
        if self.endpoint_layers is not None:
            d["endpoint_layers"] = self.endpoint_layers
        d["unitcells"] = {}
        d["unitcells"]["unitcell"] = self.unitcell.parametersToDict()
        return d

    def clearParameters(self):
        super().clearParameters()
        self.unitcell.clearParameters()

    def parametersFromDict(self, d, override_values=True):
        if (d.get("endpoint_layers") != self.endpoint_layers
                or self.endpoint_layers is not None and (
                    type(d["endpoint_layers"]) is not int or d["absolute"]
                    or d["relative"] or np.size(d["basis_0"])
                )):
            raise ValueError("Fit settings conflict with Film endpoint")
        self.unitcell.parametersFromDict(d["unitcells"]["unitcell"], override_values)
        super().parametersFromDict(d, override_values)

    def updateFromParameters(self):
        """Update basis from the values stored in the Parameters"""
        self.unitcell.updateFromParameters()
        super().updateFromParameters()

    def __getitem__(self, uc_name_or_index):
        if isinstance(uc_name_or_index, str):
            if uc_name_or_index.lower() in [
                    "uc", "unitcell", self.unitcell.name.lower()]:
                return getattr(self, '_sublattice_selection', self.unitcell)
            else:
                raise KeyError(
                    f"No unit cell {uc_name_or_index} in EpitaxyInterface {self.name}"
                )
        else:
            raise ValueError(f"must be str, not {type(uc_name_or_index)}")

    def parameter_list(self):
        return super().parameter_list() + self.unitcell.parameter_list()

    @classmethod
    def fromStr(cls, string, *, model_version=None):
        """Read a standalone Film or enforce the enclosing model's version."""
        with util.StringIO(string) as f:
            versioned = next_skip_comment(f) == "Termination/layers"
            if model_version is not None and versioned != (model_version == 2):
                raise ValueError("Film termination conflicts with model version")
            endpoint = None
            statistics = dict()
            line = next_skip_comment(f)
            if versioned:
                fields = line.split(maxsplit=1)
                if len(fields) != 2 or fields[0] not in ("fixed", "nominal"):
                    raise ValueError("Invalid Film termination record")
                policy, line = fields
                if policy == "fixed":
                    if not re.fullmatch(r"[0-9]+", line):
                        raise ValueError("Invalid Film endpoint")
                    endpoint = int(line)
                for extra in f:
                    extra = extra.split("//")[0].strip()
                    if extra.startswith("UnitCell "):
                        break
                    if extra and not extra.startswith("layer_transition:"):
                        raise ValueError("Unexpected or duplicate Film termination")
            while not versioned and ("Width" in line or "=" in line):
                if "=" in line:
                    try:
                        splitted = [n.split(",") for n in line.split("=")]
                        splitted = [item for sublist in splitted for item in sublist]
                        for i in range(0, len(splitted), 2):
                            statistics[splitted[i].strip()] = float(splitted[i + 1])
                    except Exception:
                        print(f"Cannot read statistics string: {line}")
                line = next_skip_comment(f)
            sline = line.split()
            if endpoint is not None:
                basis = np.array([])
                errors = None
            elif "+-" in sline:
                params = re.findall(r"\(([^)]+)", line)
                params_array = np.array(
                    [np.array(p.split("+-"), dtype=np.float64) for p in params]
                ).T
                basis = params_array[0]
                errors = params_array[1]
            else:
                basis = np.array(sline, dtype=np.float64)
                errors = None

        sp_str = string.splitlines()
        uc_pos = -1
        for i, line in enumerate(sp_str):
            if line.split(maxsplit=1)[:1] == ["UnitCell"]:
                uc_pos = i
                break
        if uc_pos < 0:
            raise ValueError("Cannot create Film. No UnitCell provided.")

        uc_classname, uc_name = sp_str[uc_pos].split(maxsplit=1)
        assert uc_classname == "UnitCell"
        uc = UnitCell.fromStr("\n".join(sp_str[uc_pos + 1 :]))
        uc.name = uc_name

        film = cls(uc, layer_transition=_parse_layer_transition(string),
                   endpoint_layers=endpoint)
        if endpoint is not None:
            return film
        if versioned and (basis.shape != (1,) or not np.isfinite(basis[0])
                          or basis[0] < 0):
            raise ValueError("Invalid nominal Film width")
        film.statistics = statistics
        film.basis = basis
        film.basis_0 = np.copy(basis)
        film.errors = errors
        return film

    def toStr(self, showErrors=True, *, model_version=None):
        """Serialize the Film as plain text.

        :param bool showErrors:
            Include propagated Film and nested unit-cell errors.
        :returns:
            Plain-text Film representation.
        :rtype: str
        """
        if self.endpoint_layers is not None or model_version == 2:
            # A comment-skipping legacy reader must also reject the value.
            s = "\nTermination/layers\n" + (
                f"fixed {self.endpoint_layers}" if self.endpoint_layers is not None
                else "nominal " + self.filmToStr(showErrors=showErrors)
            )
        else:
            s = f"\n{Film.parameterOrder}\n" + self.filmToStr(showErrors=showErrors)
        metadata = self._stacking_metadata_to_str()
        if metadata:
            s += "\n" + metadata.rstrip()
        s += "\n\n"
        s += f"UnitCell {self.unitcell.name}\n"
        s += self.unitcell.toStr(showErrors=showErrors) + "\n"
        return s

    def __repr__(self):
        return self.toStr()

    def filmToStr(self, showErrors=True):
        """Serialize the Film width and optional propagated uncertainties."""
        return self._basis_to_str(showErrors)


@dataclass(frozen=True)
class LegacySurfaceBoundary:
    """Use legacy surface corrections, including Skellam's Film support limit.

    This policy preserves the interpretation of saved models that predate
    finite-film dissolution. It does not accumulate exhausted probability.
    """


@dataclass(frozen=True)
class FiniteFilmBoundary:
    """Material boundary on a native surface/Film stack.

    ``films=None`` selects all finite Films in the bound stack. An explicit
    sequence names a connected upper sequence of existing finite Films.
    Bulk protection retains the complete original substrate/interface profile,
    including substrate populations above the nominal interface. Its signed
    reference terms encode the initial structure, not dissolution. Substrate
    removal requires an explicit finite Film.
    Exhausted probability accumulates at the last remaining physical state.
    Interfaces retain their geometry and lose only selected material owners.
    """

    films: tuple[str, ...] | None = None
    boundary_policy: str = "accumulate_at_exhaustion"
    interface_closure: str = "frozen_material_selective"
    exposure_policy: str = "native_or_unreconstructed"
    upper_policy: str = "continue_top_film"
    schema_version: int = 1

    def __post_init__(self):
        for key in ("boundary_policy", "interface_closure", "exposure_policy",
                    "upper_policy", "schema_version"):
            value = np.asarray(getattr(self, key))
            if value.ndim != 0:
                raise ValueError(f"{key} must be scalar")
            object.__setattr__(self, key, value.item())
        if self.films is not None:
            if isinstance(self.films, str):
                raise TypeError("films must be a sequence of component names")
            object.__setattr__(self, "films", tuple(self.films))
            if (not self.films or len(set(self.films)) != len(self.films)
                    or any(not isinstance(name, str) or not name
                           for name in self.films)):
                raise ValueError("films must contain distinct finite Film names")
        if (self.schema_version != 1
                or self.boundary_policy != "accumulate_at_exhaustion"
                or self.interface_closure != "frozen_material_selective"
                or self.upper_policy != "continue_top_film"
                or self.exposure_policy not in {
                    "preserve", "native_or_unreconstructed"}):
            raise ValueError("Unsupported finite Film boundary policy")


def _boundary_from_metadata(metadata):
    if metadata is None:
        return LegacySurfaceBoundary()
    if metadata.get("kind") == "legacy":
        if set(metadata) != {"kind", "schema_version"}:
            raise ValueError("Invalid legacy boundary metadata")
        version = np.asarray(metadata["schema_version"])
        if version.ndim or version.item() != 1:
            raise ValueError("Unsupported legacy boundary version")
        return LegacySurfaceBoundary()
    return FiniteFilmBoundary(**metadata)


def _recover_termination_planes(cell, reference):
    """Recover omitted native-file plane metadata from an unambiguous film motif."""
    if not getattr(cell, "_missing_termination_planes", False):
        return
    geometry = getattr(reference, "_optical_plane_geometry", {})
    if len(geometry) <= 1:
        return

    # The legacy atom table stores fractional coordinates to five decimals.
    # Wrap only in-plane translations: distinct depths in a finite slab matter.
    # Keep the fitted atom rows, occupancies, and displacement parameters.
    positions = reference.basis[:, 1:4]
    species = np.asarray(reference.names)
    rows = []
    for name, position in zip(cell.names, cell.basis[:, 1:4]):
        delta = positions - position
        delta[:, :2] -= np.rint(delta[:, :2])
        matches = np.flatnonzero(
            (species == name) & (np.abs(delta) <= 1.01e-5).all(axis=1)
        )
        if len(matches) != 1:
            break
        rows.append(matches[0])
    if len(rows) == len(cell.basis) == len(reference.basis) == len(set(rows)):
        cell._crystallinity_atom_layers = reference._crystallinity_labels()[rows]
        cell._optical_plane_geometry = geometry.copy()
        cell._missing_termination_planes = False
    else:
        warnings.warn(
            f"Legacy termination {cell.name!r} has no internal plane metadata "
            "and its atoms do not uniquely match the film motif. The optical "
            "profile uses a single termination plane. Supply explicit plane "
            "assignments for a reconstructed multilayer termination.",
            UserWarning, stacklevel=3,
        )


class RoughSurface(_LayerStackingMixin, LinearFitFunctions):
    """Shared Film replacement and termination assembly for height profiles.

    Construct a :class:`PoissonSurface` or :class:`SkellamSurface`. Heights and
    profile parameters use structural layers, while stacking positions use
    Angstrom. Each subclass supplies its basis and profile construction.
    """

    _profile_type = None
    _numerical_defaults = {"tail_probability": DEFAULT_TAIL_PROBABILITY}
    _settings_format = ".17g"
    # Older native pickles retain their original surface-correction semantics.
    height_support = None

    @property
    def boundary(self):
        """Return the explicit physical policy, including for older pickles."""
        if "_boundary" in self.__dict__:
            return self._boundary
        # Historical pickles stored boundary=None (or no attribute) for legacy.
        old = self.__dict__.get("boundary")
        return LegacySurfaceBoundary() if old is None else old

    @boundary.setter
    def boundary(self, value):
        """Select a policy; ``None`` means all finite Films are removable."""
        value = FiniteFilmBoundary() if value is None else value
        if not isinstance(value, (FiniteFilmBoundary, LegacySurfaceBoundary)):
            raise TypeError(
                "boundary must be FiniteFilmBoundary, LegacySurfaceBoundary or None")
        self._boundary = value
        if isinstance(value, FiniteFilmBoundary) and self.height_support is None:
            profile = getattr(self, "profile", None)
            self.height_support = HeightSupport(
                tail_probability=getattr(profile, "tail_probability",
                                         DEFAULT_TAIL_PROBABILITY),
                moment_tolerance=getattr(profile, "moment_tolerance",
                                         DEFAULT_MOMENT_TOLERANCE))

    def __init__(self, unitcell, **kwargs):
        if self._profile_type is None:
            raise TypeError("Construct PoissonSurface or SkellamSurface")
        super().__init__()
        self.water = None
        water = kwargs.pop("water", None)
        profile = kwargs.pop("profile", None)
        self.boundary = kwargs.pop("boundary", None)
        self.height_support = kwargs.pop("height_support", None)
        if self._has_finite_boundary():
            if self.height_support is None:
                self.height_support = HeightSupport(
                    tail_probability=getattr(profile, "tail_probability",
                                             DEFAULT_TAIL_PROBABILITY),
                    moment_tolerance=getattr(profile, "moment_tolerance",
                                             DEFAULT_MOMENT_TOLERANCE))
        elif self.height_support is not None:
            raise ValueError("height_support requires a finite Film boundary")
        if (self.height_support is not None
                and not isinstance(self.height_support, HeightSupport)):
            raise TypeError("height_support must be HeightSupport")
        if profile is not None and not isinstance(profile, self._profile_type):
            raise TypeError(
                f"{type(self).__name__} profile must be "
                f"{self._profile_type.__name__}")
        self.profile = profile
        self.type = type
        self.set_ucs(unitcell, **kwargs)
        if profile is None:
            self.basis = np.array(self._default_basis, dtype=float)
        else:
            self.basis = np.array(
                [getattr(profile, key) for key in self._basis_fields]
            )
        self._basis_created = np.full_like(self.basis, np.nan)
        self.basis_0 = self.basis.copy()
        self.errors = None
        if "name" in kwargs:
            self.name = kwargs["name"]
        else:
            self.name = "unnamed"

        self.below_loc = 0.0
        self.below_H = 0.0
        self.below_layer = -1.0
        previous = getattr(self, "underlying_film", None)
        if getattr(previous, "_crystallinity_surface", None) is self:
            del previous._crystallinity_surface
        self.underlying_film = None
        self._reference_unitcell = None
        self._reference_rotation = np.identity(3)
        self._film_layer_ucs_base = []
        self.film_layer_ucs = []
        self._initialize_layer_stacking(kwargs)
        self.attach_water(water)

    @classmethod
    def _profile_from_basis(cls, basis, **settings):
        if np.shape(basis) != (len(cls._basis_fields),):
            raise ValueError(
                f"{cls.__name__} requires {len(cls._basis_fields)} parameters")
        return cls._profile_type(*basis, **settings)

    def _has_finite_boundary(self):
        return isinstance(self.boundary, FiniteFilmBoundary)

    def _profile_settings(self):
        source = self.height_support if self._has_finite_boundary() else self.profile
        return {name: getattr(source, name, default)
                for name, default in self._numerical_defaults.items()}

    def _make_profile(self):
        return self._profile_from_basis(self.basis, **self._profile_settings())

    def _repeat_signature(self):
        # Numerical profile settings also invalidate layer and optical caches.
        return (super()._repeat_signature(),
                tuple(self._profile_settings().items()),
                self.boundary, self.height_support)

    def set_ucs(self, unitcell, **kwargs):
        """Set a legacy source cell or explicit termination-cell mapping."""
        if isinstance(unitcell, Sublattice):
            self._sublattice_selection = unitcell
            unitcell = unitcell.parent
        # Replacing the cells invalidates any existing binding to a Film.
        # `_bind_underlying_component` returns early when it is already bound
        # to the same Film, so without this a re-stack would keep the layer
        # positions derived from the *previous* cells -- and those set the
        # layer-to-height ladder, so consecutive surface layers could end up a
        # whole unit cell apart instead of one structural layer, leaving W
        # unable to recede the film by a single layer.
        self.underlying_film = None
        self._source_unitcell = None
        self.termination_cells = {}
        if isinstance(unitcell, Mapping):
            if not unitcell:
                raise ValueError("PoissonSurface termination mapping cannot be empty")
            self.termination_cells = {
                float(layer): cell for layer, cell in unitcell.items()
            }
            self.unitcell = next(iter(self.termination_cells.values()))
            self._layer_ids = np.asarray(list(self.termination_cells))
        else:
            self._source_unitcell = unitcell
            self.unitcell = unitcell
            self._layer_ids = np.asarray(unitcell.layer_cycle.layers)

        self._layer_ucs_base = []
        self.layer_ucs = []
        if self.termination_cells:
            self._layerpos_base = np.asarray(
                [
                    self.termination_cells[float(layer)].layerpos[float(layer)]
                    for layer in self._layer_ids
                ]
            )
        else:
            self._layerpos_base = np.asarray(
                [self.unitcell.layerpos[layer] for layer in self._layer_ids]
            )
        self.layerpos = np.copy(self._layerpos_base)

    @property
    def layers(self):
        """Return the cyclic layer identifiers."""
        return np.copy(self._layer_ids)

    @property
    def uc_area(self):
        """Return the surface lateral unit-cell area in Angstrom squared."""
        return self.unitcell.uc_area

    def _set_layer_order(self, layer_order, order):
        self.layer_order = np.asarray(layer_order)
        self._layer_order_indices = np.asarray(order)
        if hasattr(self, "_termination_views"):
            self.layer_ucs = [self._termination_views[float(i)] for i in layer_order]
        elif self.termination_cells:
            self.layer_ucs = [self.termination_cells[float(i)] for i in layer_order]
        else:
            self.layer_ucs = []
        if self._film_layer_ucs_base:
            self.film_layer_ucs = [self._film_layer_ucs_base[i] for i in order]
        if self.underlying_film is not None:
            self.layerpos = _unwrapped_layer_positions(self._layerpos_base, order)

    def _owned_unitcells(self):
        if self._source_unitcell is not None:
            return [self._source_unitcell]
        return list(self.termination_cells.values())

    def _owned_components(self):
        return self._owned_unitcells() + (
            [self.water] if self.water is not None else []
        ) + list(self.crystallinity_profiles.values())

    def _order_factor(self, role, offset, depth):
        profile = self.crystallinity_profile
        if profile is None:
            return 1.0
        count = len(self._layer_ids)
        if role == "surface":
            return float(profile.evaluate(depth, count))
        if role == "flat_film":
            return float(profile.evaluate(offset + depth, count))
        layer_number = offset - depth

        def conditional():
            candidates = self._profile_candidates()
            heights = candidates.layer_numbers
            masses = candidates.exposed_probability
            thickness = np.array([
                len(self.termination_cells[float(self.layer_order[h % count])]
                    .crystallinity_layers) for h in heights
            ])
            depths = heights - layer_number
            # Film material remains only below the complete termination slab.
            covered = depths >= thickness
            total = masses[covered].sum()
            if total == 0:
                return 1.0  # no surviving film at this height
            return float(np.dot(masses[covered],
                                profile.evaluate(depths[covered], count)) / total)

        return self._order_cached(("film", layer_number), conditional)

    def _domain_layer_number(self, cell, matrix):
        layer_id = float(cell.basis[0, 7])
        index = int(np.flatnonzero(self.layer_order == layer_id)[0])
        origin = getattr(cell, "_optical_layer_origin", cell.layerpos.get(layer_id, 0.))
        z = (matrix[2, 2] * origin + matrix[2, 3]) * cell.a[2]
        film = self.underlying_film.unitcell
        period = film.a[2] * film.coherentDomainMatrix[0][2, 2]
        cycle = (z - self.below_H - self._below_registry[2]) / period
        cycle -= self.layerpos[index] - self.layerpos[0]
        return int(np.rint(cycle)) * len(self._layer_ids) + index

    def _scattering_cells(self, cell, role):
        if self.crystallinity_profile is None:
            return [cell]
        return [_bound_cell(cell, matrix, occupancy, self, role,
                            self._domain_layer_number(cell, matrix))
                for matrix, occupancy in zip(cell.coherentDomainMatrix,
                                             cell.coherentDomainOccupancy)]

    def attach_water(self, water):
        """Attach a continuous water model to every terrace, or detach with None.

        Water keeps its intrinsic fractional offset and width. Its absolute
        position is generated from the live surface geometry in Angstrom.
        """
        if water is not None and not isinstance(water, WaterModel):
            raise TypeError("Attached water must be a WaterModel or None.")
        if water is not None and getattr(water, "_surface_owner", self) is not self:
            raise ValueError("Water already belongs to another PoissonSurface.")
        previous = getattr(self, "water", None)
        if previous is not None:
            previous.__dict__.pop("_surface_owner", None)
            previous._placements = None
        self.water = water
        if water is not None:
            water._surface_owner = self
            water.pos_absolute = 0.
            if self._reference_unitcell is not None:
                water.setReferenceUnitCell(
                    self._reference_unitcell, self._reference_rotation
                )
            if hasattr(self, "E"):
                water.setEnergy(self.E)

    def terrace_distribution(self):
        """Return read-only top heights (Angstrom), probabilities, and tail mass.

        Retained water probabilities are normalized separately from historical
        solid coherent truncation. The omitted probability is reported.
        This surface-level distribution describes the parent growth/etch law.
        For finite-film exhaustion, inspect the complete crystal with
        ``surface_height_state(...).front_height_A`` or
        ``surface_height_statistics(...)`` to obtain the realized front.
        """
        if self.underlying_film is None:
            raise ValueError("Stack PoissonSurface on a Film before placing water.")
        if np.any(self._basis_created != self.basis) or self._repeat_state_changed():
            self.createLayers()
        candidates = self._profile_candidates()
        probabilities = np.asarray(candidates.exposed_probability, dtype=float).copy()
        heights = []
        for layer in candidates.layer_numbers:
            geometry = self._layer_domain_geometry(int(layer) + 1)
            cell = geometry.surface_uc
            matrix = self._with_below_translation(geometry.surface_matrix, cell)
            origin = cell.layerpos[geometry.layer_id]
            heights.append((matrix[2, 2]*origin + matrix[2, 3])*cell.R_mat[2, 2])
        heights = np.asarray(heights)
        active = probabilities > 0
        heights, probabilities = heights[active], probabilities[active]
        retained = probabilities.sum()
        if retained <= 0:
            raise ValueError("No water terrace probability retained.")
        probabilities /= retained
        heights.flags.writeable = probabilities.flags.writeable = False
        return heights, probabilities, max(0., 1.-retained)

    def _sync_water(self):
        if self.water is not None:
            heights, probabilities, _ = self.terrace_distribution()
            self.water.pos_absolute = 0.
            self.water._placements = heights, probabilities
        return self.water

    def domain_children(self):
        """Return source terminations and terrace water by stable material role."""
        if self._source_unitcell is not None:
            children = {"unitcell": self._source_unitcell}
        else:
            children = {f"termination_{k:.17g}": v
                        for k, v in self.termination_cells.items()}
        if self.water is not None:
            children["water"] = self.water
        return children

    def _refresh_domain_sources(self):
        film = self.underlying_film
        cells = (self._source_unitcell if self._source_unitcell is not None
                 else self.termination_cells)
        self.set_ucs(cells)
        if film is not None:
            self._bind_underlying_component(film)

    def _flat_water(self, layer_number):
        if self.water is None:
            return None
        geometry = self._layer_domain_geometry(layer_number + 1)
        cell = geometry.surface_uc
        matrix = self._with_below_translation(geometry.surface_matrix, cell)
        height = (
            matrix[2, 2] * cell.layerpos[geometry.layer_id] + matrix[2, 3]
        ) * cell.R_mat[2, 2]
        water = copy.copy(self.water)
        water._placements = None
        water.pos_absolute = height
        return water

    def _flat_water_amplitude(self, layer_number, h, k, l):  # noqa: E741
        water = self._flat_water(layer_number)
        if water is None:
            return 0.
        return water.F_uc(h, k, l) * self.uc_area / water.uc_area

    def _flat_height_material(self, layer_number):
        """Build native signed material corrections at one legacy terrace height."""
        geometry = self._layer_domain_geometry(layer_number)
        film = self.underlying_film
        occupancy = _motif_population(film.unitcell)
        cells = []

        def append(source, matrix, weight):
            cell = copy.copy(source)
            cell.coherentDomainMatrix = [self._with_below_translation(matrix, cell)]
            cell.coherentDomainOccupancy = [weight]
            cells.append(cell)

        if self.crystallinity_profile is None:
            sign = 1 if layer_number >= 0 else -1
            for n in range(min(0, layer_number+1), max(0, layer_number+1)):
                slab = self._layer_domain_geometry(n)
                append(slab.film_uc, slab.film_matrix, sign*occupancy)
            append(geometry.surface_uc, geometry.surface_matrix,
                   self._termination_domain_occupancy[geometry.layer_id])
            append(geometry.reference_uc, geometry.reference_matrix, -occupancy)
        else:
            surface = _bound_cell(
                geometry.surface_uc, self._with_below_translation(
                    geometry.surface_matrix, geometry.surface_uc),
                self._termination_domain_occupancy[geometry.layer_id],
                self, "surface", 0)
            cells.append(surface)
            lowest = min((self._domain_layer_number(layer, mat)
                          for layer in film.layer_ucs
                          for mat in layer.coherentDomainMatrix),
                         default=0)
            for n in range(lowest, layer_number - len(surface.crystallinity_layers)+1):
                slab = self._layer_domain_geometry(n)
                cells.append(_bound_cell(
                    slab.film_uc,
                    self._with_below_translation(slab.film_matrix, slab.film_uc),
                    occupancy, self, "flat_film", layer_number-n))
            for layer in film.layer_ucs:
                for source in film._scattering_cells(layer):
                    cell = copy.copy(source)
                    cell.coherentDomainOccupancy = [
                        -w for w in source.coherentDomainOccupancy]
                    cells.append(cell)
        water = self._flat_water(layer_number)
        if water is not None:
            cells.append(water)
        return cells

    def _refresh_legacy_terminations(self):
        if self._source_unitcell is None or self.underlying_film is None:
            return
        underlying_film = self.underlying_film
        self.underlying_film = None
        self._bind_underlying_component(underlying_film)

    def _wyckoff_target_unitcells(self, kwargs):
        target = kwargs.pop("unitcell", None)
        if target is None:
            return [self.unitcell]
        if isinstance(target, list | tuple):
            return [self[item] for item in target]
        return [self[target]]

    def _bind_underlying_component(self, component):
        """Bind the Film whose exposed structural layers are replaced."""
        if not isinstance(component, Film):
            raise ValueError(
                "PoissonSurface must be stacked immediately above a Film"
            )
        previous = self.underlying_film
        if previous is not component and getattr(
                previous, "_crystallinity_surface", None) is self:
            del previous._crystallinity_surface
        component._crystallinity_surface = self
        if self.underlying_film is component and hasattr(
            self, "_film_termination_ucs"
        ):
            return
        film_uc = component.unitcell
        film_layers = film_uc.split_in_layers()
        _carry_motif(film_uc, film_layers.values(), film_geometry=True)
        film_layer_ids = np.asarray(list(film_layers))

        tagged_terminations = None
        if self._source_unitcell is not None:
            source = self._source_unitcell
            self.termination_cells = generate_surface_termination_cells(
                source,
                film_layer_ids,
            )
            if source._inc_motif is not None or len(source.coherentDomainMatrix) > 1:
                tagged = copy.deepcopy(source)
                tagged.basis[:, 4] = np.arange(len(source.basis))
                tagged_terminations = generate_surface_termination_cells(
                    tagged, film_layer_ids)
            for cell in self.termination_cells.values():
                cell._crystallinity_source = source
                cell._layer_crystallinity = {}
        if set(self.termination_cells) != set(film_layer_ids):
            raise ValueError(
                "PoissonSurface requires exactly one surface unit cell for "
                "each layer in the underlying Film cycle"
            )

        self._layer_ids = film_layer_ids
        self._layerpos_base = np.asarray(
            [film_uc.layerpos[layer] for layer in film_layer_ids]
        )
        self._layer_ucs_base = [
            self.termination_cells[float(layer)] for layer in film_layer_ids
        ]
        # Keyed by structural layer rather than by `id()` of the termination
        # view: object identities do not survive `copy.deepcopy` (which
        # `CTROptimizer.__init__` performs once per fit) or pickling, so an
        # id-keyed lookup raises `KeyError` on the copy. A legacy source cell
        # hides this because `_refresh_legacy_terminations` rebuilds these
        # dicts on every `setFitParameters`; an explicit termination bank
        # never rebuilds them, so the copy is broken from the first call.
        self._termination_domain_strain = {
            float(layer): cell.coherentDomainMatrix[0][2, 2]
            for layer, cell in self.termination_cells.items()
        }
        self._termination_domain_occupancy = {
            float(layer): _motif_population(cell)
            for layer, cell in self.termination_cells.items()
        }
        self._film_termination_ucs = {}
        self._termination_views = {}
        # One generation returns every layer. Share the bank only within this
        # binding so later atom, domain and lattice edits always take effect.
        film_banks = {}
        for layer, surface_uc in self.termination_cells.items():
            atom_layers = set(np.asarray(surface_uc.basis[:, 7], dtype=float))
            if atom_layers != {float(layer)}:
                raise ValueError(
                    "Every atom in a surface termination cell must have its "
                    "termination key as the layer identifier; use "
                    "UnitCell.as_surface_termination"
                )
            if surface_uc.layer_behavior != "select":
                raise ValueError(
                    "Surface termination unit cells must use "
                    "layer_behavior='select'"
                )
            if not np.allclose(surface_uc.a[:2], film_uc.a[:2]) or not np.allclose(
                surface_uc.alpha, film_uc.alpha
            ):
                raise ValueError(
                    "PoissonSurface and underlying Film must have matching "
                    "lateral lattices and lattice angles"
                )
            repeats_z = surface_uc.a[2] / film_uc.a[2]
            if not np.isclose(repeats_z, np.rint(repeats_z)) or repeats_z < 1:
                raise ValueError(
                    "Each surface termination c axis must be a positive integer "
                    "multiple of the underlying Film c axis"
                )
            repeats_z = int(np.rint(repeats_z))
            if repeats_z not in film_banks:
                film_slab = film_uc.supercell((1, 1, repeats_z))
                if film_uc._inc_motif is not None:
                    # Convert the primitive fractional shift to slab coordinates.
                    transform, scale = film_uc._inc_motif
                    transform = transform.copy()
                    transform[:, 3] = (
                        film_slab.R_mat_inv @ film_uc.R_mat @ transform[:, 3]
                    )
                    film_slab._inc_motif = (transform, scale)
                film_banks[repeats_z] = generate_surface_termination_cells(
                    film_slab, film_layer_ids
                )
            reference_uc = film_banks[repeats_z][layer]
            _recover_termination_planes(surface_uc, reference_uc)
            view = surface_uc.split_in_layers()[float(layer)]
            _carry_motif(surface_uc, (view,), film_geometry=True)
            if tagged_terminations is not None:
                rows = tagged_terminations[layer].basis[:, 4].astype(np.intp)
                offsets = view.basis[:, 1:4] - source.basis[rows, 1:4]
                view = _rebase_termination(view, offsets)
            view.name = surface_uc.name
            view.layerpos = dict(surface_uc.layerpos)
            view.layer_behavior = "select"
            view._start_layer = float(layer)
            self._termination_views[layer] = view
            _carry_motif(reference_uc, (reference_uc,), film_geometry=True)
            reference_uc._crystallinity_source = film_uc
            reference_uc._layer_crystallinity = {}
            reference_uc.name = f"{film_uc.name}_reference_termination_{layer:g}"
            self._film_termination_ucs[layer] = reference_uc

        self.underlying_film = component
        self._film_layer_ucs_base = [film_layers[layer] for layer in film_layer_ids]
        # Film row feeding each reference-cell row, so the reference cells can
        # be re-synced from the live film basis later without regenerating
        # them (see createLayers). `UnitCell.supercell` and
        # `UnitCell.affine_layer_transform` both reorder rows, so reference
        # rows are not in Film row order: replay the generation on a copy whose
        # iDW column holds the Film row index, which both transforms carry
        # through unchanged.
        self._film_termination_sources = {}
        tagged_banks = {}
        for layer, ref in self._film_termination_ucs.items():
            repeats_z = int(np.rint(ref.a[2] / film_uc.a[2]))
            if repeats_z not in tagged_banks:
                probe = copy.deepcopy(film_uc)
                probe.basis[:, 4] = np.arange(probe.basis.shape[0])
                tagged_banks[repeats_z] = generate_surface_termination_cells(
                    probe.supercell((1, 1, repeats_z)), film_layer_ids
                )
            tagged = tagged_banks[repeats_z][layer]
            source_rows = np.rint(tagged.basis[:, 4]).astype(np.intp)
            # Fractional z: z_ref = z_film / repeats_z + (iz / repeats_z +
            # termination layer shift).
            offsets = ref.basis[:, 1:4] - (
                film_uc.basis[source_rows, 1:4] / [1, 1, repeats_z])
            self._film_termination_ucs[layer] = _rebase_termination(ref, offsets)
            self._film_termination_sources[layer] = (
                source_rows,
                repeats_z,
                offsets,
            )
        if self._reference_unitcell is not None:
            self.setReferenceUnitCell(
                self._reference_unitcell,
                self._reference_rotation,
            )
        self._set_layer_order(self.layer_order, self._layer_order_indices)
        self._basis_created = np.full_like(self.basis, np.nan)

    def setReferenceUnitCell(self, uc, rotMatrix=np.identity(3)):
        """Set the reference frame on the surface and generated layers.

        :param UnitCell uc:
            Unit cell defining input reciprocal lattice units.
        :param numpy.ndarray rotMatrix:
            Optional 3-by-3 rotation from the reference frame into the surface
            crystal frame.
        """
        self._reference_unitcell = uc
        self._reference_rotation = np.asarray(rotMatrix, dtype=np.float64)
        for cell in self._owned_components():
            if not isinstance(cell, CrystallinityProfile):
                cell.setReferenceUnitCell(uc, rotMatrix)
        for cell in getattr(self, "_termination_views", {}).values():
            cell.setReferenceUnitCell(uc, rotMatrix)
        for cell in getattr(self, "_film_termination_ucs", {}).values():
            cell.setReferenceUnitCell(uc, rotMatrix)

    def setEnergy(self, E):
        """Set X-ray energy for the surface and generated layers.

        :param float E:
            X-ray energy in eV.
        """
        self.E = E
        for cell in self._owned_components():
            if not isinstance(cell, CrystallinityProfile):
                cell.setEnergy(E)
        for cell in getattr(self, "_termination_views", {}).values():
            cell.setEnergy(E)
        for cell in getattr(self, "_film_termination_ucs", {}).values():
            cell.setEnergy(E)

    @property
    def loc_absolute(self):
        return self.pos_absolute

    def set_below(self, loc, height):
        self.below_loc = loc
        self.below_H = height
        self.createLayers()

    @property
    def height_absolute(self):
        if np.any(self._basis_created != self.basis) or self._repeat_state_changed():
            self.createLayers()
        return self._height_absolute

    @property
    def pos_absolute(self):
        if np.any(self._basis_created != self.basis) or self._repeat_state_changed():
            self.createLayers()
        return self.below_H

    @pos_absolute.setter
    def pos_absolute(self, pos):
        if np.any(self._basis_created != self.basis) or self._repeat_state_changed():
            self.createLayers()
        delta_height = pos - self.pos_absolute
        _move_domains(self.layer_ucs, delta_height)
        _move_domains(self.film_layer_ucs, delta_height)
        _move_domains(list(self._film_termination_ucs.values()), delta_height)
        self.below_H = pos

    @property
    def end_layer_number(self):
        if np.any(self._basis_created != self.basis) or self._repeat_state_changed():
            self.createLayers()
        return self._end_layer_number

    @property
    def stacking_height_absolute(self):
        """Return the expected surface height in Angstrom."""
        if self._has_finite_boundary():
            # Lower-material binding uses the nominal boundary. The complete
            # crystal resolves the realized mean separately for its overlayers.
            return self.below_H
        return self.mean_height_absolute

    @property
    def stacking_loc_absolute(self):
        """Return the nominal boundary location in Angstrom."""
        return self.stacking_height_absolute

    @property
    def mean_height_absolute(self):
        """Return the expected surface height in Angstrom."""
        if self._has_finite_boundary():
            raise ValueError(
                "Use crystal.surface_height_statistics for bounded heights")
        film_uc = (
            self.underlying_film.unitcell
            if self.underlying_film
            else self.unitcell
        )
        layer_height = film_uc.a[2] / len(self._layer_ids)
        return (self.below_H
                + layer_height * self._make_profile().expected_height_change)

    def _profile_candidates(self):
        """Return the unmasked profile arrays for the live basis.

        Applies no retention policy. The coherent assembly and the incoherent
        height-state ensemble select from the result separately.

        :returns:
            Candidate layer numbers, occupancies, and masses.
        :rtype: _PoissonCandidates
        """
        profile = self._make_profile()
        tail_probability = profile.tail_probability
        support_low, support_high = profile.support()
        layer_numbers = np.arange(support_low, support_high + 1)
        material_occupancy = profile.occupancy(layer_numbers)
        return _PoissonCandidates(
            profile=profile,
            layer_numbers=layer_numbers,
            material_occupancy=material_occupancy,
            surface_occupancy=profile.surface_occupancy(layer_numbers),
            # Layer n is the top filled layer when the height change is n + 1.
            exposed_probability=profile.probability(layer_numbers + 1),
            film_correction_occupancy=profile.correction(layer_numbers),
            tail_probability=tail_probability,
        )

    @staticmethod
    def _coherent_retention(candidates):
        """Return the coherent assembly's retention mask.

        Keeps every layer carrying either exposed surface or a Film
        correction, and never renormalizes. This is the historical policy and
        is deliberately not the height-state ensemble's.

        :param _PoissonCandidates candidates:
            Unmasked profile arrays.
        :returns:
            Boolean mask over ``candidates.layer_numbers``.
        :rtype: numpy.ndarray
        :raises ValueError:
            If the profile represents no material or no exposed surface.
        """
        tail_probability = candidates.tail_probability
        if not np.any(candidates.material_occupancy > tail_probability):
            raise ValueError("Poisson surface profile has no represented material")
        represented = (candidates.surface_occupancy > tail_probability) | (
            np.abs(candidates.film_correction_occupancy) > tail_probability
        )
        exposed = candidates.surface_occupancy[represented]
        if not np.any(exposed > tail_probability):
            raise ValueError("Poisson surface profile has no represented surface")
        return represented

    @staticmethod
    def _height_state_selection(candidates, exact_layer_count):
        """Return the retained height-state interval and its masses.

        Retains every candidate state when there are no more than
        ``exact_layer_count`` of them. For a wider support it keeps a
        contiguous interval containing the mode of the calculated masses,
        holding at least ``exact_layer_count`` states, and expands it toward
        the larger adjacent mass until the excluded mass meets the profile's
        cumulative tail target. Measured CTR values never enter this choice.

        The reported masses come from the profile's own cumulative
        distribution rather than from summing the candidate array, so the
        retained and two excluded masses add to one however the candidate
        support was truncated.

        :param _PoissonCandidates candidates:
            Unmasked profile arrays.
        :param int exact_layer_count:
            Positive state count below which every state is retained.
        :returns:
            Low and high indices into ``candidates.layer_numbers``, the
            normalized masses, and the raw retained, lower, and upper masses.
        :rtype: tuple
        :raises ValueError:
            If ``exact_layer_count`` is not a positive integer or the profile
            populates no height state.
        """
        if int(exact_layer_count) != exact_layer_count or exact_layer_count < 1:
            raise ValueError("exact_layer_count must be a positive integer")
        exact_layer_count = int(exact_layer_count)

        masses = candidates.exposed_probability
        populated = np.flatnonzero(masses > 0.0)
        if populated.size == 0:
            raise ValueError("Poisson surface profile has no populated height state")

        if populated.size <= exact_layer_count:
            low, high = int(populated[0]), int(populated[-1])
        else:
            # Ties resolve to the lower index. The maximum of the convolved
            # masses is not floor(rate): for alpha < 1 the distribution is a
            # two-point step mixture convolved with the Poisson.
            low = high = int(np.argmax(masses))
            first, last = int(populated[0]), int(populated[-1])
            target = candidates.tail_probability
            while low > first or high < last:
                wide_enough = (high - low + 1) >= exact_layer_count
                excluded = 1.0 - _retained_mass(candidates, low, high)
                if wide_enough and excluded <= target:
                    break
                below = masses[low - 1] if low > first else -1.0
                above = masses[high + 1] if high < last else -1.0
                if above >= below:
                    high += 1
                else:
                    low -= 1

        raw_retained = _retained_mass(candidates, low, high)
        if raw_retained <= 0.0:
            raise ValueError("Poisson surface profile has no retained height mass")
        layers = candidates.layer_numbers
        excluded_lower = float(
            1.0 - candidates.profile.occupancy([layers[low]])[0]
        )
        excluded_upper = float(
            candidates.profile.occupancy([layers[high] + 1])[0]
        )
        probabilities = masses[low : high + 1] / raw_retained
        return low, high, probabilities, raw_retained, excluded_lower, excluded_upper

    def _layer_domain_geometry(self, layer_number, mat_0=None):
        """Return the placement of one structural layer's three slabs.

        Shared by :meth:`createLayers` and :meth:`flat_domain_corrections` so
        that layer numbering, strain, and terrace placement are derived in one
        place. The matrices do not yet carry the ``below_H`` translation which
        ``_translate_domains`` applies to the stored domains.

        :param int layer_number:
            Structural layer offset relative to the sharp Film boundary.
        :param numpy.ndarray mat_0:
            Optional identity template, to avoid rebuilding it per layer.
        :returns:
            The three cells and their domain matrices.
        :rtype: _LayerGeometry
        """
        if mat_0 is None:
            mat_0 = np.vstack((np.identity(3).T, np.array([0, 0, 0]))).T
        n_layers_in_uc = len(self._layer_ids)
        order_index = layer_number % n_layers_in_uc
        cycle_index = layer_number // n_layers_in_uc
        surface_uc = self.layer_ucs[order_index]
        film_uc = self.film_layer_ucs[order_index]
        layer_id = self.layer_order[order_index]
        reference_uc = self._film_termination_ucs[float(layer_id)]

        relative_layer_position = (
            cycle_index + self.layerpos[order_index] - self.layerpos[0]
        )
        layer_offset = (
            relative_layer_position
            - self.underlying_film.unitcell.layerpos[layer_id]
        )
        film_strain = self.underlying_film.unitcell.coherentDomainMatrix[0][2, 2]

        film_matrix = np.copy(mat_0)
        film_matrix[2, 2] = film_strain
        film_matrix[2, 3] = layer_offset * film_strain
        film_matrix[:2, 3] = layer_offset * np.asarray(film_uc.stacking_translation[:2])

        terrace_height = (
            relative_layer_position * self.underlying_film.unitcell.a[2]
        )

        surface_matrix = np.copy(mat_0)
        surface_strain = self._termination_domain_strain[float(layer_id)]
        surface_origin = surface_uc.layerpos[float(layer_id)]
        surface_matrix[2, 2] = surface_strain
        surface_matrix[2, 3] = (
            terrace_height / surface_uc.a[2] - surface_strain * surface_origin
        )

        lateral = (relative_layer_position
                   * self.underlying_film.unitcell.repeat_cartesian)
        lateral[2] = 0
        surface_matrix[:2, 3] = ((surface_uc.R_mat_inv @ lateral)[:2]
            - surface_origin * np.asarray(surface_uc.stacking_translation[:2]))

        reference_matrix = np.copy(mat_0)
        reference_origin = reference_uc.layerpos[float(layer_id)]
        reference_matrix[2, 2] = film_strain
        reference_matrix[2, 3] = (
            terrace_height / reference_uc.a[2] - film_strain * reference_origin
        )
        reference_matrix[:2, 3] = ((reference_uc.R_mat_inv @ lateral)[:2]
            - reference_origin * np.asarray(reference_uc.stacking_translation[:2]))
        return _LayerGeometry(
            layer_number=int(layer_number),
            layer_id=float(layer_id),
            surface_uc=surface_uc,
            surface_matrix=surface_matrix,
            film_uc=film_uc,
            film_matrix=film_matrix,
            reference_uc=reference_uc,
            reference_matrix=reference_matrix,
        )

    def _with_below_translation(self, matrix, uc):
        """Return the matrix carrying the same shift ``_translate_domains`` adds."""
        translated = np.copy(matrix)
        translated[2, 3] += self.below_H / uc.a[2]
        translated[:, 3] += uc.R_mat_inv @ self._below_registry
        return translated

    @staticmethod
    def _amplitude_for_domain(uc, matrix, occupancy, h, k, l):  # noqa: E741
        """Evaluate one cell at one domain without disturbing stored domains.

        A detached placement view shares the read-only atomic data.
        """
        cell = copy.copy(uc)
        cell.coherentDomainMatrix = [matrix]
        cell.coherentDomainOccupancy = [occupancy]
        return cell.F_uc(h, k, l)

    def _iter_flat_state_amplitudes(self, layer_numbers, h, k, l):  # noqa: E741
        """Yield ``(layer_number, correction)`` outward from the boundary.

        The cumulative Film correction is anchored at the sharp boundary,
        where it is zero, and grown upward by adding layers and downward by
        removing them. Each structural layer between the boundary and the
        retained interval is evaluated exactly once, and only one amplitude
        array is in flight.
        """
        if self.crystallinity_profile is not None:
            yield from self._iter_ordered_flat_states(layer_numbers, h, k, l)
            return
        film_occupancy = _motif_population(self.underlying_film.unitcell)
        mat_0 = np.vstack((np.identity(3).T, np.array([0, 0, 0]))).T
        lowest = int(layer_numbers[0])
        highest = int(layer_numbers[-1])
        prefix = np.zeros_like(np.asarray(l, dtype=np.float64), dtype=np.complex128)

        running = prefix
        for layer_number in range(0, highest + 1):
            geometry = self._layer_domain_geometry(layer_number, mat_0)
            running = running + self._film_layer_amplitude(
                geometry, film_occupancy, h, k, l
            )
            if layer_number >= lowest:
                yield layer_number, running + self._termination_correction(
                    geometry, film_occupancy, h, k, l
                )

        running = prefix
        for layer_number in range(-1, lowest - 1, -1):
            geometry = self._layer_domain_geometry(layer_number, mat_0)
            # Layers between the boundary and the retained interval still
            # have to be walked through to build the correction, but they are
            # not states of the ensemble and must not be yielded.
            if layer_number <= highest:
                yield layer_number, running + self._termination_correction(
                    geometry, film_occupancy, h, k, l
                )
            if layer_number > lowest:
                running = running - self._film_layer_amplitude(
                    geometry, film_occupancy, h, k, l
                )

    def _iter_ordered_flat_states(self, layer_numbers, h, k, l):  # noqa: E741
        """Evaluate local order separately for every retained terrace height."""
        film = self.underlying_film
        baseline = film.F_uc(h, k, l)
        occupied = [self._domain_layer_number(cell, matrix)
                    for cell in film.layer_ucs
                    for matrix in cell.coherentDomainMatrix]
        lowest = min(occupied, default=0)
        occupancy = _motif_population(film.unitcell)
        for height in layer_numbers:
            geometry = self._layer_domain_geometry(int(height))
            surface = _bound_cell(
                geometry.surface_uc,
                self._with_below_translation(
                    geometry.surface_matrix, geometry.surface_uc),
                self._termination_domain_occupancy[geometry.layer_id],
                self, "surface", 0)
            amplitude = surface.F_uc(h, k, l) - baseline
            thickness = len(surface.crystallinity_layers)
            for layer in range(lowest, int(height) - thickness + 1):
                buried = self._layer_domain_geometry(layer)
                cell = _bound_cell(
                    buried.film_uc,
                    self._with_below_translation(
                        buried.film_matrix, buried.film_uc),
                    occupancy, self, "flat_film", int(height) - layer)
                amplitude += cell.F_uc(h, k, l)
            yield int(height), amplitude + self._flat_water_amplitude(
                int(height), h, k, l)

    def _film_layer_amplitude(self, geometry, film_occupancy, h, k, l):  # noqa: E741
        """Return one Film layer slab at occupancy one."""
        return self._amplitude_for_domain(
            geometry.film_uc,
            self._with_below_translation(geometry.film_matrix, geometry.film_uc),
            film_occupancy,
            h,
            k,
            l,
        )

    def _termination_correction(self, geometry, film_occupancy, h, k, l):  # noqa: E741
        """Return the exposed termination minus the Film material it replaces."""
        exposed = self._amplitude_for_domain(
            geometry.surface_uc,
            self._with_below_translation(
                geometry.surface_matrix, geometry.surface_uc
            ),
            self._termination_domain_occupancy[geometry.layer_id],
            h,
            k,
            l,
        )
        replaced = self._amplitude_for_domain(
            geometry.reference_uc,
            self._with_below_translation(
                geometry.reference_matrix, geometry.reference_uc
            ),
            -film_occupancy,
            h,
            k,
            l,
        )
        return (
            exposed
            + replaced
            + self._flat_water_amplitude(geometry.layer_number, h, k, l)
        )

    def flat_domain_corrections(self, h, k, l, *, exact_layer_count=10):  # noqa: E741
        """Return the retained flat-height states and their corrections.

        Each correction is the occupancy-one component amplitude for one flat
        surface height, relative to the same sharp Film boundary that
        :meth:`F_uc` corrects. The state probability is not folded into it.

        :param numpy.ndarray h:
            Reference-frame reciprocal coordinate in r.l.u.
        :param numpy.ndarray k:
            Reference-frame reciprocal coordinate in r.l.u.
        :param numpy.ndarray l:
            Reference-frame reciprocal coordinate in r.l.u.
        :param int exact_layer_count:
            Retain every state when the support holds no more than this many.
            A policy switch, not a cap: a wider support may still retain more.
        :returns:
            Retained states, their normalized masses, and the excluded tails.
        :rtype: FlatHeightCorrections
        :raises ValueError:
            If the surface is not stacked on a Film, or the profile populates
            no height state.
        """
        if self.underlying_film is None:
            raise ValueError(
                "PoissonSurface must be stacked immediately above a Film "
                "before flat-height corrections can be calculated"
            )
        # Pick up parameter changes through the same path as `F_uc`.
        if np.any(self._basis_created != self.basis) or self._repeat_state_changed():
            self.createLayers()
        if ctr_accel_enabled():
            h, k, l = _ensure_contiguous(  # noqa: E741
                h, k, l, testOnly=False, astype=np.float64
            )
        candidates = self._profile_candidates()
        (
            low,
            high,
            probabilities,
            raw_retained,
            excluded_lower,
            excluded_upper,
        ) = self._height_state_selection(candidates, exact_layer_count)
        layer_numbers = np.array(
            candidates.layer_numbers[low : high + 1], dtype=np.int64
        )
        return FlatHeightCorrections(
            layer_numbers=layer_numbers,
            probabilities=np.array(probabilities, dtype=np.float64),
            raw_retained_probability=float(raw_retained),
            excluded_lower_probability=excluded_lower,
            excluded_upper_probability=excluded_upper,
            amplitude_source=lambda: self._iter_flat_state_amplitudes(
                layer_numbers, h, k, l
            ),
        )

    def createLayers(self):
        """Create co-located surface and covered-Film layer domains."""
        self._order_cache_signature = None
        if self.underlying_film is None:
            raise ValueError(
                "PoissonSurface must be stacked immediately above a Film "
                "before layers can be created"
            )
        if (getattr(self, "_repeat_created", None) is not None
                and self._repeat_state_changed()):
            start = self.start_layer_number
            self._bind_underlying_component(self.underlying_film)
            self._set_start_layer(start)
        # Every cell here is generated from another cell's basis --
        # `split_in_layers` returns views, `generate_surface_termination_cells`
        # returns rotated copies -- and `copy.deepcopy` (which
        # `CTROptimizer.__init__` performs once per fit) and pickling both
        # disconnect them from their source. With an explicit termination bank
        # nothing rebuilds them, so they stay frozen at whatever the cells held
        # when the surface was bound. That silently made the exposed
        # terminations scatter like the unfitted template -- ignoring their own
        # fitted Debye-Waller, occupancy and relaxation -- and made the film
        # correction subtract atoms carrying the wrong Debye-Waller factor and
        # the wrong Wyckoff/strain z: the right number of electrons removed in
        # the wrong shape, leaving a layer-periodic residual density exactly
        # where the film should be fully dissolved. Re-synchronize explicitly.
        for layer, cell in self.termination_cells.items():
            view = self._termination_views.get(layer)
            if view is not None and view.basis.shape == cell.basis.shape:
                view.basis[:] = cell.basis
        film_basis = self.underlying_film.unitcell.basis
        for layer_id, uc in zip(self._layer_ids, self._film_layer_ucs_base):
            rows = film_basis[film_basis[:, 7] == layer_id]
            if uc.basis.shape == rows.shape:
                uc.basis[:] = rows
        sources = getattr(self, "_film_termination_sources", {})
        for layer, ref in self._film_termination_ucs.items():
            source = sources.get(layer)
            if source is None:
                continue
            source_rows, repeats_z, offsets = source
            if (
                source_rows.shape[0] != ref.basis.shape[0]
                or source_rows.max(initial=-1) >= film_basis.shape[0]
            ):
                continue
            ref.basis[:, 1:7] = film_basis[source_rows, 1:7]
            ref.basis[:, 1:4] = (film_basis[source_rows, 1:4]
                                  / [1, 1, repeats_z] + offsets)

        if self._has_finite_boundary():
            # Bind and synchronize geometry only. The complete stack owns the
            # material selection; do not fabricate a flat probability profile.
            for cell in (*self.layer_ucs, *self.film_layer_ucs,
                         *self._film_termination_ucs.values()):
                cell.coherentDomainMatrix = []
                cell.coherentDomainOccupancy = []
            self._end_layer_number = self.layer_order[-1]
            self._height_absolute = self.below_H
            self._basis_created = self.basis.copy()
            self._repeat_created = self._repeat_signature()
            return

        n_layers_in_uc = len(self._layer_ids)
        candidates = self._profile_candidates()
        tail_probability = candidates.tail_probability
        represented = self._coherent_retention(candidates)
        layer_numbers = candidates.layer_numbers[represented]
        surface_occupancy = candidates.surface_occupancy[represented]
        film_correction_occupancy = candidates.film_correction_occupancy[
            represented
        ]
        exposed_layers = layer_numbers[surface_occupancy > tail_probability]
        top_surface_layer = exposed_layers[-1]
        layers_to_create = len(layer_numbers)
        for uc in self.layer_ucs:
            uc.coherentDomainMatrix = []
            uc.coherentDomainOccupancy = []
        for uc in self.film_layer_ucs:
            uc.coherentDomainMatrix = []
            uc.coherentDomainOccupancy = []
        for uc in self._film_termination_ucs.values():
            uc.coherentDomainMatrix = []
            uc.coherentDomainOccupancy = []

        mat_0 = np.vstack((np.identity(3).T, np.array([0, 0, 0]))).T
        film_domain_occupancy = _motif_population(self.underlying_film.unitcell)

        for layer_index, layer_number in enumerate(layer_numbers):
            geometry = self._layer_domain_geometry(layer_number, mat_0)

            geometry.film_uc.coherentDomainMatrix.append(geometry.film_matrix)
            geometry.film_uc.coherentDomainOccupancy.append(
                film_domain_occupancy * film_correction_occupancy[layer_index]
            )

            geometry.surface_uc.coherentDomainMatrix.append(
                geometry.surface_matrix
            )
            geometry.surface_uc.coherentDomainOccupancy.append(
                self._termination_domain_occupancy[geometry.layer_id]
                * surface_occupancy[layer_index]
            )

            geometry.reference_uc.coherentDomainMatrix.append(
                geometry.reference_matrix
            )
            geometry.reference_uc.coherentDomainOccupancy.append(
                -film_domain_occupancy * surface_occupancy[layer_index]
            )

        if layers_to_create:
            self._end_layer_number = self.layer_order[
                int(top_surface_layer % n_layers_in_uc)
            ]
            top_relative = (
                top_surface_layer // n_layers_in_uc
                + self.layerpos[int(top_surface_layer % n_layers_in_uc)]
                - self.layerpos[0]
            )
            layer_spacing = self.underlying_film.unitcell.a[2] / n_layers_in_uc
            self._height_absolute = self.below_H + (
                top_relative * self.underlying_film.unitcell.a[2] + layer_spacing
            )
        else:
            self._end_layer_number = self.start_layer_number
            self._height_absolute = self.below_H
        _translate_domains(self.layer_ucs, self.below_H, self._below_registry)
        _translate_domains(self.film_layer_ucs, self.below_H, self._below_registry)
        _translate_domains(
            list(self._film_termination_ucs.values()), self.below_H,
            self._below_registry,
        )

        self._basis_created = np.copy(self.basis)
        self._repeat_created = self._repeat_signature()

    def F_uc(self, h, k, l):  # noqa: E741
        """Return the statistical surface correction in electrons.

        Positive occupancies add grown material and negative occupancies remove
        etched material relative to the sharp Film boundary. The amplitude
        corresponds to one lateral surface unit cell.

        :param numpy.ndarray h:
            Reference-frame reciprocal coordinate in r.l.u.
        :param numpy.ndarray k:
            Reference-frame reciprocal coordinate in r.l.u.
        :param numpy.ndarray l:
            Reference-frame reciprocal coordinate in r.l.u.
        :returns:
            Complex surface-correction amplitude in electrons.
        :rtype: numpy.ndarray
        """
        if self._has_finite_boundary():
            raise ValueError(
                "A bounded surface requires the complete SXRDCrystal evaluator")
        if np.any(self._basis_created != self.basis) or self._repeat_state_changed():
            self.createLayers()
        if ctr_accel_enabled():
            h, k, l = _ensure_contiguous(h, k, l, testOnly=False, astype=np.float64)  # noqa: E741
        F = _material_factor(self, self._surface_scattering_cells(), h, k, l,
                             _layer_sum)
        if self.water is not None:
            F += self._sync_water().F_uc(h, k, l) * self.uc_area / self.water.uc_area
        return F

    def _surface_scattering_cells(self):
        for surface_uc, film_uc in zip(self.layer_ucs, self.film_layer_ucs):
            if surface_uc.coherentDomainMatrix:
                yield from self._scattering_cells(surface_uc, "surface")
            if film_uc.coherentDomainMatrix:
                yield from self._scattering_cells(film_uc, "film")
        for film_uc in self._film_termination_ucs.values():
            if film_uc.coherentDomainMatrix:
                yield from self._scattering_cells(film_uc, "film")

    def zDensity_G(self, z, h, k):
        if self._has_finite_boundary():
            raise ValueError(
                "A bounded surface requires the complete SXRDCrystal evaluator")
        if np.any(self._basis_created != self.basis) or self._repeat_state_changed():
            self.createLayers()
        rho = np.zeros_like(z, dtype=np.complex128)
        for surface_uc, film_uc in zip(self.layer_ucs, self.film_layer_ucs):
            if surface_uc.coherentDomainMatrix:
                rho += surface_uc.zDensity_G(z, h, k)
            if film_uc.coherentDomainMatrix:
                rho += film_uc.zDensity_G(z, h, k)
        for film_uc in self._film_termination_ucs.values():
            if film_uc.coherentDomainMatrix:
                rho += film_uc.zDensity_G(z, h, k)
        if self.water is not None:
            rho += self._sync_water().zDensity_G(z, h, k)
        return rho

    def optical_profile(self):
        """Return the homogeneous optical profile of the Poisson surface.

        :returns:
            C-contiguous ``(N, 3)`` array with columns ``z``, ``delta``, and
            ``beta``.
        :rtype: numpy.ndarray
        """
        if self._has_finite_boundary():
            raise ValueError(
                "A bounded surface requires the complete SXRDCrystal evaluator")
        if np.any(self._basis_created != self.basis) or self._repeat_state_changed():
            self.createLayers()
        profiles = []
        for surface_uc, film_uc in zip(self.layer_ucs, self.film_layer_ucs):
            if surface_uc.coherentDomainMatrix:
                profiles.append(surface_uc.optical_profile())
            if film_uc.coherentDomainMatrix:
                profiles.append(film_uc.optical_profile())
        for film_uc in self._film_termination_ucs.values():
            if film_uc.coherentDomainMatrix:
                profiles.append(film_uc.optical_profile())
        return combine_profiles(*profiles)

    def addFitParameter(self, indexarray, limits=(-np.inf, np.inf), **kwarg):
        """to assign multiple unitcells with the same fitparameter, provide list of
        unitcell names as kwarg `unitcell`
        """
        if len(np.array(indexarray).shape) < 2:
            return super().addFitParameter(indexarray, limits, **kwarg)

        target = kwarg.pop("unitcell", None)
        cell = self[target] if target is not None else self.unitcell
        return cell.addFitParameter(indexarray, limits, **kwarg)

    def addRelParameter(self, indexarray, factors, limits=(-np.inf, np.inf), **kwarg):
        """to assign multiple unitcells with the same fitparameter, provide list of
        unitcell names as kwarg `unitcell`
        """
        if len(np.array(indexarray).shape) < 2:
            return super().addRelParameter(indexarray, factors, limits, **kwarg)
        target = kwarg.pop("unitcell", None)
        cell = self[target] if target is not None else self.unitcell
        return cell.addRelParameter(indexarray, factors, limits, **kwarg)

    def getStartParamAndLimits(self, force_recalculate=False):
        # if self.basis_0 is None:
        #    self.basis_0 = np.copy(self.basis)
        x0, lower, upper = super().getStartParamAndLimits(
            force_recalculate
        )  # absolute and relative
        uc_values = [
            cell.getStartParamAndLimits(force_recalculate)
            for cell in self._owned_components()
        ]
        uc_x0 = np.concatenate([value[0] for value in uc_values])
        uc_lower = np.concatenate([value[1] for value in uc_values])
        uc_upper = np.concatenate([value[2] for value in uc_values])
        return (
            np.concatenate([x0, uc_x0]),
            np.concatenate([lower, uc_lower]),
            np.concatenate([upper, uc_upper]),
        )

    def setFitParameters(self, x):
        """Update the surface parameters and rebuild legacy termination cells."""
        self._set_surface_parameters(x)
        self._refresh_legacy_terminations()

    def _set_surface_parameters(self, x):
        """Update the source cells before a single surface geometry refresh."""
        abs_rel_no = len(self.parameters["absolute"]) + len(self.parameters["relative"])
        super().setFitParameters(x[:abs_rel_no])
        if self.profile is not None:
            self.profile = self._make_profile()
        cursor = abs_rel_no
        for cell in self._owned_components():
            fp_no = len(cell.fitparnames)
            cell.setFitParameters(x[cursor : cursor + fp_no])
            cursor += fp_no

    def setLimits(self, lim):
        abs_rel_no = len(self.parameters["absolute"]) + len(self.parameters["relative"])
        super().setLimits(lim[:abs_rel_no])
        cursor = abs_rel_no
        for cell in self._owned_components():
            fp_no = len(cell.fitparnames)
            cell.setLimits(lim[cursor : cursor + fp_no])
            cursor += fp_no

    def setFitErrors(self, errors):
        if errors is None:
            super().setFitErrors(None)
            for cell in self._owned_components():
                cell.setFitErrors(None)
            return
        abs_rel_no = len(self.parameters["absolute"]) + len(self.parameters["relative"])
        super().setFitErrors(errors[:abs_rel_no])
        cursor = abs_rel_no
        for cell in self._owned_components():
            fp_no = len(cell.fitparnames)
            cell.setFitErrors(errors[cursor : cursor + fp_no])
            cursor += fp_no

    def getFitErrors(self):
        err = super().getFitErrors()
        err_uc = np.concatenate(
            [cell.getFitErrors() for cell in self._owned_components()]
        )
        return np.concatenate([err, err_uc])

    @property
    def fitparnames(self):
        # Report the parameters of every owned termination cell under their
        # own names, as `Film` and `EpitaxyInterface` do for their internal
        # cells. Qualifying them with the cell name instead made a parameter
        # of a termination bank impossible to reach from `SXRDCrystal`'s
        # coupled parameters, which match strictly on the reported name: a
        # value that is physically one quantity per exposed depth -- the
        # Debye-Waller factor of the topmost layer, say -- occupies a
        # different structural layer in each termination, so it can only be
        # expressed as one fit parameter shared by all terminations. Repeated
        # names without a matching coupled parameter stay independent, so
        # nothing else changes. Serialization is unaffected: it keys on the
        # cell name, not on this list.
        return super().fitparnames + [
            name for cell in self._owned_components() for name in cell.fitparnames
        ]

    @property
    def priors(self):
        return super().priors + [
            prior for cell in self._owned_components() for prior in cell.priors
        ]

    def parametersToDict(self):
        d = super().parametersToDict()
        d["unitcells"] = {
            cell.name: cell.parametersToDict() for cell in self._owned_unitcells()
        }
        d["crystallinity_profiles"] = self._order_settings(include_fit=True)
        if self._has_finite_boundary():
            d["height_boundary"] = asdict(self.boundary)
            d["height_support"] = asdict(self.height_support)
        else:
            d["height_boundary"] = {"kind": "legacy", "schema_version": 1}
        if self.water is not None:
            d["water"] = self.water.parametersToDict()
        return d

    def clearParameters(self):
        super().clearParameters()
        for cell in self._owned_components():
            cell.clearParameters()

    def parametersFromDict(self, d, override_values=True):
        boundary = _boundary_from_metadata(d.get("height_boundary"))
        support = d.get("height_support")
        if isinstance(boundary, FiniteFilmBoundary) != (support is not None):
            raise ValueError(
                "height_boundary and height_support must be stored together")
        self.boundary = boundary
        self.height_support = None if support is None else HeightSupport(**support)
        self._restore_order_settings(d.get("crystallinity_profiles", {}))
        cells = self._owned_unitcells()
        if self.water is not None and "water" in d:
            self.water.parametersFromDict(d["water"], override_values)
        stored = d["unitcells"]
        if "unitcell" in stored and len(cells) == 1:
            cells[0].parametersFromDict(stored["unitcell"], override_values)
        else:
            for cell in cells:
                cell.parametersFromDict(stored[cell.name], override_values)
        super().parametersFromDict(d, override_values)

    def updateFromParameters(self):
        """Update basis from the values stored in the Parameters"""
        for cell in self._owned_components():
            cell.updateFromParameters()
        super().updateFromParameters()
        if self.profile is not None:
            self.profile = self._make_profile()
        self._refresh_legacy_terminations()

    def __getitem__(self, uc_name_or_index):
        if isinstance(uc_name_or_index, str):
            if self.water is not None and uc_name_or_index in {
                "water",
                self.water.name,
            }:
                return self.water
            for layer, cell in self.termination_cells.items():
                if uc_name_or_index.lower() in {
                    cell.name.lower(),
                    f"termination_{layer:g}",
                }:
                    return cell
            if uc_name_or_index.lower() in [
                "uc",
                "unitcell",
                self.unitcell.name.lower(),
            ]:
                return self.unitcell
            else:
                raise KeyError(
                    f"No unit cell {uc_name_or_index} in PoissonSurface {self.name}"
                )
        elif isinstance(uc_name_or_index, int | float | np.integer | np.floating):
            try:
                return self.termination_cells[float(uc_name_or_index)]
            except KeyError as exc:
                raise KeyError(
                    f"No termination {uc_name_or_index} in PoissonSurface {self.name}"
                ) from exc
        else:
            raise ValueError(f"must be str, not {type(uc_name_or_index)}")

    def parameter_list(self):
        return super().parameter_list() + [
            parameter
            for cell in self._owned_components()
            for parameter in cell.parameter_list()
        ]

    @classmethod
    def fromStr(cls, string):
        boundary = LegacySurfaceBoundary()
        support = None
        if string.startswith("LegacySurfaceBoundaryV1 "):
            header, string = string.split("\n", 1)
            boundary = _boundary_from_metadata(json.loads(header.split(" ", 1)[1]))
            if not isinstance(boundary, LegacySurfaceBoundary):
                raise ValueError("Invalid legacy boundary header")
        if string.startswith("FiniteFilmBoundaryV1 "):
            header, string = string.split("\n", 1)
            guard, string = string.split("\n", 1)
            if guard.strip() != "RequiresFiniteFilmBoundary":
                raise ValueError("Missing finite-boundary format guard")
            metadata = json.loads(header.split(" ", 1)[1])
            boundary = FiniteFilmBoundary(**metadata["height_boundary"])
            support = HeightSupport(**metadata["height_support"])
        water = None
        if "\nAttachedWater " in string:
            string, water_text = string.split("\nAttachedWater ", 1)
            name, body = water_text.split("\n", 1)
            water = WaterModel.fromStr(body.removeprefix("return\n"))
            water.name = name
        with util.StringIO(string) as f:
            # parse header
            line = next_skip_comment(f).split()
            # if line[0].lower() != 'type':
            #    raise ValueError("You must specify a epitaxy type in line 1."
            #    " Available are %s" % EpitaxyInterface.avail_types)
            # if line[1].lower() not in EpitaxyInterface.avail_types:
            #    raise ValueError("Expitaxy type %s is not valid."
            #    " Must be one of %s" % (line[1], EpitaxyInterface.avail_types))
            # ep_type = line[1].lower()

            statistics = dict()
            line = next_skip_comment(f)
            while "Width" in line or "=" in line:  # parameter header or statistics line
                if "=" in line:
                    try:
                        splitted = [n.split(",") for n in line.split("=")]
                        splitted = [item for sublist in splitted for item in sublist]
                        for i in range(0, len(splitted), 2):
                            statistics[splitted[i].strip()] = float(splitted[i + 1])
                    except Exception:
                        print(f"Cannot read statistics string: {line}")
                line = next_skip_comment(f)
            # epitaxy parameters
            sline = line.split()
            if "+-" in sline:
                params = re.findall(r"\(([^)]+)", line)
                params_array = np.array(
                    [np.array(p.split("+-"), dtype=np.float64) for p in params]
                ).T
                basis = params_array[0]
                errors = params_array[1]
            else:
                basis = np.array(sline, dtype=np.float64)
                errors = None

        sp_str = string.splitlines()
        cell_headers = [
            i
            for i, line in enumerate(sp_str)
            if line.strip().startswith(("UnitCell ", "TerminationUnitCell "))
        ]
        if not cell_headers:
            raise ValueError("Cannot create PoissonSurface. No UnitCell provided.")
        cells = {}
        legacy_uc = None
        for header_index, end_index in zip(
            cell_headers, cell_headers[1:] + [len(sp_str)]
        ):
            header = sp_str[header_index].split(maxsplit=2)
            cell = UnitCell.fromStr(
                "\n".join(sp_str[header_index + 1 : end_index])
            )
            if header[0] == "TerminationUnitCell":
                if len(header) != 3:
                    raise ValueError(
                        "TerminationUnitCell requires a layer identifier and name"
                    )
                layer = float(header[1])
                cell.name = header[2]
                if not (hasattr(cell, "_crystallinity_atom_layers")
                        or hasattr(cell, "_optical_plane_geometry")
                        or cell.layer_crystallinity):
                    cell._missing_termination_planes = True
                cells[layer] = cell
            else:
                cell.name = " ".join(header[1:])
                legacy_uc = cell
        if cells and legacy_uc is not None:
            raise ValueError(
                "PoissonSurface cannot mix UnitCell and TerminationUnitCell sections"
            )
        unitcells = cells if cells else legacy_uc

        settings = {key: _parse_float_metadata(string, key, default)
                    for key, default in cls._numerical_defaults.items()}
        if support is not None:
            settings = {key: getattr(support, key) for key in cls._numerical_defaults}
        profile = cls._profile_from_basis(basis, **settings)
        film = cls(
            unitcells,
            profile=profile,
            boundary=boundary,
            height_support=support,
            water=water,
            layer_transition=_parse_layer_transition(string),
        )
        film.statistics = statistics
        film.basis = basis
        film.basis_0 = np.copy(basis)
        film.errors = errors
        film._order_from_str(string)
        return film

    def toStr(self, showErrors=True):
        """Serialize the statistical surface as plain text.

        :param bool showErrors:
            Include propagated surface and nested unit-cell errors.
        :returns:
            Plain-text surface representation.
        :rtype: str
        """
        # s = "type %s" % self.type
        s = "\n" + self.parameterOrder + "\n" + self.filmToStr(showErrors=showErrors)
        if self._has_finite_boundary():
            s = "FiniteFilmBoundaryV1 " + json.dumps({
                "height_boundary": asdict(self.boundary),
                "height_support": asdict(self.height_support)}) + (
                    "\nRequiresFiniteFilmBoundary\n" + s)
        else:
            s = 'LegacySurfaceBoundaryV1 {"kind": "legacy", "schema_version": 1}\n' + s
        settings = self._profile_settings() if not self._has_finite_boundary() else {}
        for key, value in settings.items():
            if value != self._numerical_defaults[key]:
                s += f"\n{key} = {value:{self._settings_format}}"
        s += self._order_to_str()
        metadata = self._stacking_metadata_to_str()
        if metadata:
            s += "\n" + metadata.rstrip()
        s += "\n\n"
        if self._source_unitcell is not None:
            s += f"UnitCell {self._source_unitcell.name}\n"
            s += self._source_unitcell.toStr(showErrors=showErrors) + "\n"
        else:
            for layer, cell in self.termination_cells.items():
                s += f"TerminationUnitCell {layer:.17g} {cell.name}\n"
                s += cell.toStr(showErrors=showErrors) + "\n\n"
        if self.water is not None:
            s += f"\nAttachedWater {self.water.name}\n" + self.water.toStr(showErrors)
        return s

    def __repr__(self):
        return self.toStr()

    def filmToStr(self, showErrors=True):
        """Serialize the height-profile parameters and optional uncertainties."""
        return self._basis_to_str(showErrors)


class PoissonSurface(RoughSurface):
    """Signed step--Poisson growth or etching at a Film boundary.

    :param boundary:
        Complete-stack material-removal policy. Omission or ``None`` selects all finite
        Films; an explicit policy can restrict removal to named Films.
        ``LegacySurfaceBoundary()`` preserves legacy surface corrections.
        Bulk remains protected.
    :param HeightSupport height_support:
        Numerical state budgets for finite-film dissolution.

    ``W`` is the signed process mean in structural layers. ``alpha`` assigns
    a fraction of its magnitude to Poisson roughening and the remainder to
    ideal layer-by-layer progression. ``offset`` is an independent,
    deterministic structural height shift. Positive ``W`` models growth and
    negative ``W`` models dissolution or etching. Files saved without boundary
    metadata retain legacy surface-correction behavior when loaded.
    """

    parameterOrder = "W/layers alpha offset/layers"
    parameterLookup = {"W": 0, "alpha": 1, "offset": 2}
    parameterLookup_inv = {0: "W", 1: "alpha", 2: "offset"}
    _profile_type = PoissonProfile
    _basis_fields = ("mean_change", "alpha", "offset")
    _default_basis = (0.0, 1.0, 0.0)


class _FrozenMaterial:
    """Evaluation-only native cells retaining their original optical grouping."""

    def __init__(self, cells, name, area):
        self.cells = tuple(cells)
        self.name = name
        self.uc_area = area

    def setReferenceUnitCell(self, reference, rotMatrix=np.identity(3)):
        """Set reciprocal reference without changing material placement."""
        for cell in self.cells:
            cell.setReferenceUnitCell(reference, rotMatrix)

    def setEnergy(self, energy):
        """Set native scattering factors at energy in eV."""
        for cell in self.cells:
            cell.setEnergy(energy)

    def F_uc(self, h, k, l):  # noqa: E741
        """Return native cell amplitudes per this component's lateral area."""
        return _material_factor(self, self.cells, h, k, l, _FrozenMaterial._sum_cells)

    def _sum_cells(self, cells, h, k, ell, states=None):
        return sum(self.uc_area/cell.uc_area*self._cell_amplitude(cell, h, k, ell)
                   for cell in cells)

    @staticmethod
    def _cell_amplitude(cell, h, k, ell):
        return cell.F_uc(h, k, ell)

    def zDensity_G(self, z, h, k):
        """Return the native physical density of the retained cells."""
        return sum(cell.zDensity_G(z, h, k) for cell in self.cells)

    def optical_profile(self):
        """Combine native optical records using their original component grouping."""
        return combine_profiles(*(_without_empty_bookkeeping(
            cell, cell.optical_profile()) for cell in self.cells))


class SkellamSurface(RoughSurface):
    """Recentered integer-layer roughness at a Film boundary.

    :param unitcell: Surface source cell or a mapping of termination cells.
    :param RecenteredSkellamProfile profile:
        Optional profile specifying time in seconds, rates in inverse seconds,
        and a mean displacement in structural layers. The default is flat.
    :param boundary:
        Complete-stack material-removal policy. Omission or ``None`` selects all finite
        Films; an explicit policy can restrict removal to named Films.
        ``LegacySurfaceBoundary()`` retains the legacy finite-support rejection.
    :param HeightSupport height_support:
        Numerical state budgets, separate from the physical boundary law.

    The basis is ``[t, k_up, k_down, offset]``. At zero offset this conserves
    layer coverage, and mass when transported layers have equal inventories.
    Fractional recentering mixes adjacent integer heights, adding at most
    0.25 layers squared to the raw Skellam variance. Fix time when fitting rates
    to a single snapshot. By default, exhausted probability accumulates at
    the exposed protected bulk. With ``boundary=LegacySurfaceBoundary()``,
    etching support must stay inside the underlying Film. Files without metadata
    retain that legacy behavior when loaded.
    """

    parameterOrder = "t/s k_up/s^-1 k_down/s^-1 offset/layers"
    parameterLookup = {"t": 0, "k_up": 1, "k_down": 2, "offset": 3}
    parameterLookup_inv = {0: "t", 1: "k_up", 2: "k_down", 3: "offset"}
    _profile_type = RecenteredSkellamProfile
    _basis_fields = ("t", "k_up", "k_down", "offset")
    _default_basis = (0.0, 0.0, 0.0, 0.0)
    _settings_format = ".17g"
    _numerical_defaults = {
        "tail_probability": DEFAULT_TAIL_PROBABILITY,
        "moment_tolerance": DEFAULT_MOMENT_TOLERANCE,
    }

    def _profile_candidates(self):
        candidates = super()._profile_candidates()
        # Finite boundaries resolve exhaustion across the complete crystal.
        if self.underlying_film is not None and not self._has_finite_boundary():
            available = self.underlying_film._layers_to_create
            if candidates.layer_numbers[0] + 1 < -available:
                raise ValueError(
                    "SkellamSurface etching support extends below the "
                    "underlying Film; increase Film width or reduce roughness")
        return candidates

    @staticmethod
    def _coherent_retention(candidates):
        # The profile's support controls omitted material, not per-bin mass.
        # Dropping individually small corrections would lose that bound.
        return np.ones(candidates.layer_numbers.size, dtype=bool)

    @staticmethod
    def _height_state_selection(candidates, exact_layer_count):
        if int(exact_layer_count) != exact_layer_count or exact_layer_count < 1:
            raise ValueError("exact_layer_count must be a positive integer")
        masses = candidates.exposed_probability
        total = float(np.sum(masses))
        if total <= 0 or not np.isfinite(total):
            raise ValueError("Skellam surface has no retained height mass")
        heights = candidates.layer_numbers + 1
        profile = candidates.profile
        mean = float(masses @ heights / total)
        if abs(mean - profile.mean) > profile.moment_tolerance:
            raise ValueError("Retained Skellam states exceed moment_tolerance")
        # Keep the complete support chosen by both tail and moment bounds.
        lower = float(profile._height_cdf(heights[0] - 1))
        upper = float(profile.occupancy(heights[-1]))
        return 0, len(masses) - 1, masses / total, total, lower, upper

    def parametersToDict(self):
        """Return fit settings including numerical profile tolerances."""
        result = super().parametersToDict()
        if not self._has_finite_boundary():
            result["profile_settings"] = self._profile_settings()
        return result

    def parametersFromDict(self, d, override_values=True):
        """Restore fit settings and numerical profile tolerances."""
        settings = d.get("profile_settings", self._profile_settings())
        if isinstance(_boundary_from_metadata(d.get("height_boundary")),
                      FiniteFilmBoundary):
            if "profile_settings" in d:
                raise ValueError(
                    "A bounded surface stores budgets only in height_support")
            settings = {key: d["height_support"][key]
                        for key in self._numerical_defaults}
        if set(settings) != set(self._numerical_defaults):
            raise ValueError("Invalid SkellamSurface profile_settings")
        self.profile = self._profile_from_basis(self.basis, **settings)
        super().parametersFromDict(d, override_values)

    def filmToStr(self, showErrors=True):
        """Serialize rates and time without rounding their product or shift."""
        if self.errors is not None and showErrors:
            return "   ".join(f"({p:.17g} +- {err:.17g})"
                              for p, err in zip(self.basis, self.errors))
        return "   ".join(f"{p:.17g}" for p in self.basis)
