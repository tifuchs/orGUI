# /*##########################################################################
#
# Copyright (c) 2020-2025 Timo Fuchs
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
__copyright__ = "Copyright 2020-2025 Timo Fuchs"
__license__ = "MIT License"
__version__ = "1.3.0"
__maintainer__ = "Timo Fuchs"
__email__ = "tfuchs@cornell.edu"

import copy

import numpy as np
from .. import util
import warnings
import os
import json
import hashlib
import re
import tempfile
from itertools import count
from pathlib import Path
from dataclasses import dataclass

# random.seed(45)

from .CTRutil import (
    ParameterType, Parameter, _file_sha256, _model_number, _parameter_sort_key,
    _portable_source, next_skip_comment,
)

from .CTRuc import WaterModel, UnitCell
from ._CTRfit_cache import _rod_preparations
from ._CTRdomain_cache import DomainAmplitudeProvider, DomainContext, _bulk_amplitude  # noqa: F401
from ._CTRdomains import (
    _IncCrystal, DomainEvent as DomainEvent, _domain_keyword, _domain_line,
    _json_default,
    _json_object, _name_domain_lines, _parse_domain_line, _walk_sources,
)
from .CTRfilm import (
    EpitaxyInterface, Film, FiniteFilmBoundary, PoissonSurface, RoughSurface,
    SkellamSurface, SublatticeFilm, _FrozenMaterial,
)
from .CTRoptics import (
    add_structural_to_sampled_profile,
    combine_profiles,
    homogeneous_bulk_profile,
    simplify_profile,
    solve_electric_field,
    stratify_profile,
    top_layer_spacing,
)
from .CTRdistributions import (  # noqa: F401
    PoissonProfile, RecenteredSkellamProfile, SkellamProfile,
)
from .CTRcrystallinity import CrystallinityProfile  # noqa: F401
from .CTRstacking import (  # noqa: F401
    LayerCycle,
    LayerState,
    LayerTransition,
    StackValidationError,
)


def _broadcast_kinematic_hkl(h, k, l):  # noqa: E741
    """Return contiguous, flattened hkl arrays and their broadcast shape."""
    arrays = np.broadcast_arrays(
        np.asarray(h, dtype=np.float64),
        np.asarray(k, dtype=np.float64),
        np.asarray(l, dtype=np.float64),
    )
    shape = arrays[0].shape or (1,)
    return (
        tuple(np.ascontiguousarray(array).reshape(-1) for array in arrays),
        shape,
    )


@dataclass(frozen=True)
class KinematicComponentAmplitude:
    """One top-level component's scaled contribution to ``SXRDCrystal.F``.

    :param int index:
        Position in ``SXRDCrystal.uc_surface_list``.
    :param str name:
        Stable component name. Component selection uses this rather than
        object identity, which does not survive ``copy.deepcopy``.
    :param amplitude:
        Complex amplitude in electrons per reference lateral cell, already
        carrying the reference-area scaling, the component weight, and every
        outer coherent-domain transform and occupancy.
    """

    index: int
    name: str
    amplitude: object


@dataclass(frozen=True)
class KinematicAmplitudeResult:
    """Immutable decomposition of one kinematical ``SXRDCrystal`` evaluation.

    ``total`` is accumulated contribution by contribution in crystal order, so
    it reproduces ``SXRDCrystal.F`` bitwise. It therefore agrees with
    ``bulk + sum(part.amplitude for part in components)`` to floating-point
    rounding rather than exactly.

    The arrays are caller-owned: mutating one does not affect the crystal.
    When the crystal has no surface components, ``total`` and ``bulk`` are the
    same array.

    :param bulk:
        Semi-infinite bulk amplitude including reference-area scaling and
        attenuation, in electrons per reference lateral cell.
    :param tuple components:
        One :class:`KinematicComponentAmplitude` per top-level component, in
        ``SXRDCrystal.uc_surface_list`` order.
    :param total:
        Complete crystal amplitude, identical to ``SXRDCrystal.F``.
    """

    bulk: object
    components: tuple
    total: object

    def component(self, name):
        """Return the amplitude record of the component with this name.

        :param str name:
            Stable component name.
        :returns:
            The matching component record.
        :rtype: KinematicComponentAmplitude
        :raises KeyError:
            If no component carries that name.
        :raises ValueError:
            If more than one does, which would make selection by name
            ambiguous.
        """
        matches = [part for part in self.components if part.name == name]
        if not matches:
            available = ", ".join(part.name for part in self.components)
            raise KeyError(
                f"No component named {name!r}. Available: {available}"
            )
        if len(matches) > 1:
            raise ValueError(
                f"{len(matches)} components are named {name!r}; component "
                "names must be unique to select one"
            )
        return matches[0]


class SXRDCrystal(_IncCrystal):
    """Compose bulk and surface amplitudes on one reference lateral cell.

    Every component ``F_uc`` method returns an unnormalized structure factor
    in electrons for that component's own lateral unit cell. This class
    converts each amplitude to the selected reference area using
    ``reference_uc.uc_area / component.uc_area`` before adding it.

    The bulk unit cell is the default reciprocal-coordinate and area reference.
    No illuminated sample area, detector response, or experimental scale
    factor is included.
    """

    # Old pickles have no instance policy; they retain legacy semantics.
    _stack_policy = None

    def __init__(self, uc_bulk, *uc_surface, **keyargs):
        """Create a surface X-ray diffraction crystal model.

        :param UnitCell uc_bulk:
            Semi-infinite bulk unit cell. It is also the default reciprocal
            coordinate and lateral-area reference.
        :param uc_surface:
            Ordered surface, interface, Film, or water components.
        :param UnitCell reference_uc:
            Optional reference unit cell. Defaults to ``uc_bulk``.
        :param numpy.ndarray reference_rotation:
            Optional 3-by-3 rotation from the reference crystal frame into each
            component's frame. Defaults to the identity matrix.
        :param numpy.ndarray stacking:
            Integer stacking levels for the surface components.
        :param float atten:
            Dimensionless bulk attenuation exponent per reference-cell
            out-of-plane repeat.
        """
        self.uc_bulk = uc_bulk
        self._stack_policy = None
        self.uc_surface_list = list(uc_surface)
        if any(getattr(c, '_sublattice_selection', None) is not None
               for c in self.uc_surface_list):
            raise ValueError('Selected Film/surface branches must be owned by '
                             'a terminal SublatticeFilm')
        owned_water = [c.water for c in self.uc_surface_list
                       if isinstance(c, RoughSurface) and c.water is not None]
        if any(w in self.uc_surface_list for w in owned_water):
            raise ValueError("Owned water cannot also be a top-level component.")
        self.enable_uc_stacking = keyargs.get("enable_stacking", False)
        if not self.enable_uc_stacking:
            for uc in self.uc_surface_list:
                stackable = (Film | RoughSurface | EpitaxyInterface | WaterModel
                             | SublatticeFilm)
                if isinstance(uc, stackable):
                    self.enable_uc_stacking = True
                    break

        self.uc_stacking = keyargs.get(
            "stacking", np.arange(len(self.uc_surface_list))[::-1]
        )
        order = np.argsort(self.uc_stacking)
        self.uc_surface_list_ordered = np.array(self.uc_surface_list)[order]
        self.uc_stacking_ordered = self.uc_stacking[order]
        self.domains = [
            [(np.identity(3, dtype=np.float64), 1)] for i in self.uc_surface_list
        ]
        self.atten = keyargs.get("atten", 0.01)
        self.specularRes = keyargs.get("spec_res", 0.0)
        self.name = keyargs.get("name", "xtal")

        if not self.uc_surface_list:
            self.weights = np.array([], dtype=np.float64)
        elif self.enable_uc_stacking:
            # Stacked objects are additive material slices, not alternative
            # surface domains. Their complete occupancies must therefore be
            # included unless an explicit crystal weight is later assigned.
            self.weights = np.ones(len(self.uc_surface_list), dtype=np.float64)
        else:
            self.weights = np.ones(len(self.uc_surface_list), dtype=np.float64) / len(
                self.uc_surface_list
            )
        self.weights_0 = np.copy(self.weights)
        self._weights_parvalues = None
        self.werrors = None
        self._werrors_parvalues = None
        self.parameters = {"coupled": [], "weight": [], "domain": []}
        self._parIdNo = 0
        self._init_inc_crystal()
        self.fit_metadata_cache = None
        reference_uc = keyargs.get("reference_uc", self.uc_bulk)
        reference_rotation = keyargs.get("reference_rotation", np.identity(3))
        self.setGlobalReferenceUnitCell(reference_uc, reference_rotation)

    @classmethod
    def from_stack(cls, uc_bulk, components, *, overlap="error", **kwargs):
        """Create a validated bottom-to-top stack of interface/Film pairs.

        Supplied objects are retained, as with the legacy constructor. Each
        interface takes its upper cell first and its lower cell second.
        Terminal surfaces, overlapping transition supports, nonunit crystal
        weights, and outer domains are not supported by this strict API.
        Material templates require one unit-occupancy identity domain;
        interface strain coupling and explicit lattice geometry are supported.
        Explicit ``layer_transition`` selectors may connect differently named
        adjacent cycles with the same native layer positions and cyclic order.

        :param UnitCell uc_bulk: Semi-infinite substrate.
        :param components: Nonempty iterable of EpitaxyInterface, Film pairs.
        :param str overlap: Only ``"error"`` is supported.
        :param kwargs: Existing crystal options, except stacking overrides.
        :returns: A crystal that revalidates support on each evaluation.
        :rtype: SXRDCrystal
        :raises StackValidationError: For unsupported topology or geometry.
        """
        policy = cls._parse_stack_policy({"version": 1, "overlap": overlap})
        components = list(components)
        cls._validate_stack_components(uc_bulk, components)
        if "stacking" in kwargs or not kwargs.get("enable_stacking", True):
            raise StackValidationError("from_stack assigns ascending stacking levels")
        kwargs["enable_stacking"] = True
        crystal = cls(uc_bulk, *components,
                      stacking=np.arange(1, len(components) + 1), **kwargs)
        crystal._stack_policy = policy
        crystal.apply_stacking()
        return crystal

    @staticmethod
    def _parse_stack_policy(policy):
        if not isinstance(policy, dict) or set(policy) != {"version", "overlap"}:
            raise StackValidationError("Invalid stack policy metadata")
        if policy["version"] != 1 or policy["overlap"] != "error":
            raise StackValidationError(f"Unsupported stack policy: {policy!r}")
        return {"version": 1, "overlap": "error"}

    @staticmethod
    def _validate_stack_components(bulk, components):
        if not isinstance(bulk, UnitCell):
            raise StackValidationError("Strict stacks require a UnitCell substrate")
        if not components or len(components) % 2:
            raise StackValidationError(
                "Strict stacks require nonempty (EpitaxyInterface, Film) pairs; "
                "terminal surfaces are not supported")
        names = set()
        identities = {id(bulk)}
        for index, component in enumerate(components):
            expected = EpitaxyInterface if index % 2 == 0 else Film
            if not isinstance(component, expected):
                raise StackValidationError(
                    f"Component {index} must be {expected.__name__}")
            name = component.name
            if (not isinstance(name, str) or not name.strip() or name == "bulk"
                    or name != name.strip() or "//" in name
                    or name in names or any(c in name for c in "\n\r#")):
                raise StackValidationError(
                    f"Invalid or duplicate component name {name!r}")
            if id(component) in identities:
                raise StackValidationError(f"Component {name!r} is reused")
            identities.add(id(component))
            names.add(name)

    @staticmethod
    def _validate_stack_cells(source, target, description, transition=None):
        # Atomic coordinates, scattering factors, occupancies and disorder may
        # differ deliberately. Geometry must describe the same adjacent lattice.
        for attr in ("a", "alpha", "refHKLTransform", "R_mat",
                     "stacking_translation"):
            if not np.allclose(getattr(source, attr), getattr(target, attr),
                               rtol=1e-10, atol=1e-12):
                raise StackValidationError(f"{description}: incompatible {attr}")
        source_cycle = source.layer_cycle
        target_cycle = target.layer_cycle
        if transition is not None:
            if len(source_cycle.layers) != len(target_cycle.layers):
                raise StackValidationError(
                    f"{description}: unequal layer counts are not supported")
            # A transition selects an upper START after a lower TERMINATION;
            # it is not a same-plane label correspondence. Establish that
            # correspondence independently using native fractional positions.
            # Adjacent templates have the same lattice, checked above, so this
            # preserves absolute registry as well as physical layer spacings.
            for lower, upper in transition.mapping.items():
                if lower not in source_cycle.layers or upper not in target_cycle.layers:
                    raise StackValidationError(
                        f"{description}: transition {lower!r} -> {upper!r} "
                        "references a layer outside the adjacent cycles")
            correspondence = {}
            for upper in target_cycle.layers:
                matches = [lower for lower in source_cycle.layers
                           if np.isclose(source.layerpos[lower], target.layerpos[upper],
                                         rtol=0, atol=1e-12)]
                if len(matches) != 1:
                    raise StackValidationError(
                        f"{description}: transition requires matching physical "
                        "layer positions; labels alone cannot change geometry")
                correspondence[upper] = matches[0]
            if len(set(correspondence.values())) != len(correspondence):
                raise StackValidationError(
                    f"{description}: ambiguous physical layer correspondence")
            renamed_cycle = LayerCycle(
                [correspondence[layer] for layer in target_cycle.layers])
            if not source_cycle.is_rotation_of(renamed_cycle):
                raise StackValidationError(
                    f"{description}: transition requires a one-to-one cyclic "
                    "layer geometry; unequal layer counts are not supported")
            return correspondence
        if (not source_cycle.is_rotation_of(target_cycle)
                or source.layerpos.keys() != target.layerpos.keys()
                or any(not np.isclose(source.layerpos[key], target.layerpos[key],
                                      rtol=0, atol=1e-12)
                       for key in source.layerpos)):
            raise StackValidationError(f"{description}: incompatible layer geometry")
        return {layer: layer for layer in target_cycle.layers}

    def _validate_stack_definition(self):
        self._parse_stack_policy(self._stack_policy)
        components = self.uc_surface_list
        self._validate_stack_components(self.uc_bulk, components)
        levels = np.asarray(self.uc_stacking)
        if (levels.shape != (len(components),) or not np.isfinite(levels).all()
                or not np.equal(levels, np.floor(levels)).all()
                or np.any(np.diff(levels) <= 0)):
            raise StackValidationError(
                "Strict stacking levels must increase bottom to top")
        if not self.enable_uc_stacking:
            raise StackValidationError("Strict stacks cannot disable stacking")
        if (np.shape(self.weights) != (len(components),)
                or not np.all(np.asarray(self.weights) == 1)):
            raise StackValidationError("Strict stacks require unit component weights")
        if len(self.domains) != len(components):
            raise StackValidationError("Strict stacks require one domain per component")
        for component, domains in zip(components, self.domains):
            if (len(domains) != 1 or domains[0][1] != 1
                    or not np.array_equal(domains[0][0], np.eye(3))):
                raise StackValidationError(
                    f"{component.name}: strict stacks require identity outer domains")
        below = self.uc_bulk
        lower_layer_maps = {}
        for interface, film in zip(components[::2], components[1::2]):
            for cell in (below, interface.uc_bottom, interface.uc_top, film.unitcell):
                # Interface generation builds its own domains; Film generation
                # only uses selected template-domain entries. Neither defines
                # a general multi-domain lattice transition. Require explicit
                # lattice/atomic geometry and the interface's strain parameter.
                identity = np.column_stack((np.eye(3), np.zeros(3)))
                matrices = np.asarray(cell.coherentDomainMatrix)
                if (matrices.shape != (1, 3, 4)
                        or not np.array_equal(matrices[0], identity)
                        or not np.array_equal(cell.coherentDomainOccupancy, [1.])):
                    raise StackValidationError(
                        f"{interface.name}: material template {cell.name!r} must "
                        "have one unit-occupancy identity coherent domain")
            lower_layer_maps[id(interface)] = self._validate_stack_cells(
                below, interface.uc_bottom, f"Below {interface.name}",
                interface.layer_transition if interface.layer_behavior == "select"
                else None)
            self._validate_stack_cells(interface.uc_top, film.unitcell,
                                       f"{interface.name} / {film.name}",
                                       film.layer_transition
                                       if film.layer_behavior == "select" else None)
            if not np.array_equal(interface.uc_top.layers, interface.uc_bottom.layers):
                raise StackValidationError(
                    f"{interface.name}: top/bottom layer identifiers must match")
            if film.endpoint_layers is None and (
                    not np.isfinite(film.basis[0]) or film.basis[0] < 0):
                raise StackValidationError(
                    f"{film.name}: W must be finite and nonnegative")
            below = film.unitcell
        # Public lists may have changed since construction. Never use stale
        # constructor-derived ordering to validate or generate a strict stack.
        self.uc_surface_list_ordered = np.array(components)
        self.uc_stacking_ordered = levels.copy()
        return lower_layer_maps

    def _validate_stack_support(self):
        previous = None
        for interface in self.uc_surface_list_ordered:
            if not isinstance(interface, EpitaxyInterface):
                continue
            low, high = interface._support_bounds
            if not np.isfinite([low, high]).all() or low >= high:
                raise StackValidationError(f"{interface.name}: invalid support bounds")
            if previous is not None:
                prior, prior_low, prior_high = previous
                # Relative roundoff in absolute heights plus the existing
                # layer-boundary tolerance, expressed in Angstrom.
                tolerance = (1e-10 * max(interface.uc_bottom.a[2], prior.uc_top.a[2])
                             + 32 * np.finfo(float).eps
                             * max(abs(low), abs(prior_high), 1.))
                if low < prior_high - tolerance:
                    raise StackValidationError(
                        f"{prior.name} support [{prior_low:.12g}, {prior_high:.12g}) "
                        f"overlaps {interface.name} support [{low:.12g}, {high:.12g}) "
                        "Angstrom; increase Film W or reduce interface support "
                        f"(W={interface.basis[0]:g}, S={interface.basis[1]:g})")
            previous = interface, low, high

    def _has_fixed_films(self):
        return any(isinstance(film, Film) and film.endpoint_layers is not None
                   for film in self.uc_surface_list)

    def _film_terminations(self):
        if not self._has_fixed_films():
            return None
        names = self.getUcNames()
        if len(set(names)) != len(names):
            raise ValueError("Fixed termination requires unique component names")
        return {film.name: film.endpoint_layers for film in self.uc_surface_list
                if isinstance(film, Film)}

    def _check_endpoint_pairs(self, *, preview=False):
        ordered = self.uc_surface_list_ordered
        levels = self.uc_stacking_ordered
        for i, film in enumerate(ordered):
            if not isinstance(film, Film):
                continue
            paired = i > 0 and isinstance(ordered[i - 1], EpitaxyInterface)
            if film.endpoint_layers is None and not (preview and paired):
                continue
            if (not paired or levels[i - 1] == levels[i]
                    or i > 1 and levels[i - 2] == levels[i - 1]
                    or i + 1 < len(levels) and levels[i + 1] == levels[i]):
                raise StackValidationError(
                    f"{film.name}: fixed endpoint requires an unambiguous "
                    "interface and Film on consecutive stacking levels"
                )

    def preview_fixed_terminations(self):
        """Report the active legacy snapshot's convertible interface/Film pairs.

        Rows give domain IDs, component names, the current fit vector, width,
        support end, generated count and endpoint in structural layers, and
        affected fit parameter names. Unpaired and already fixed films are
        omitted. The input crystal and its parameter vector are preserved.
        """
        source = copy.deepcopy(self)
        names = source.getUcNames()
        if len(set(names)) != len(names):
            raise ValueError("Conversion requires unique component names")
        vector = tuple(source.getInitialParameters())
        selections = (source.iter_inc_domains(include_zero=True)
                      if source._has_inc_domains() else [(None, 1.)])
        rows = []
        for selection, _ in selections:
            model = (source if selection is None
                     else source._materialize_inc(selection))
            model._check_endpoint_pairs(preview=True)
            model.apply_stacking()
            ordered = model.uc_surface_list_ordered
            for interface, film in zip(ordered, ordered[1:]):
                if not (isinstance(interface, EpitaxyInterface)
                        and isinstance(film, Film) and film.endpoint_layers is None):
                    continue
                if type(interface) is not EpitaxyInterface or type(film) is not Film:
                    raise ValueError("Cannot migrate custom interface or Film classes")
                end = interface.structural_support_end
                rows.append(dict(
                    domain=selection, fit_vector=vector, interface=interface.name,
                    film=film.name, width_layers=float(film.basis[0]),
                    support_end=end, generated_layers=film._layers_to_create,
                    endpoint_layers=end + film._layers_to_create,
                    width_parameters=tuple(p.name for group in film.parameters.values()
                                           for p in group),
                ))
        return rows

    def with_fixed_terminations(self, *, drop_width_parameters=False):
        """Return a detached crystal preserving the current layer counts.

        Run :meth:`preview_fixed_terminations` first to inspect the mapping.
        Unpaired films retain nominal width. Fit uncertainties are cleared.
        A single fixed endpoint cannot replay trials with other terminations.

        :param bool drop_width_parameters: Explicitly discard independent
            nominal width parameters on converted films. Resolve coupled
            parameters in the source first.
        :raises ValueError: For ambiguous pairs, incompatible domains or
            unresolved width parameters.
        """
        rows = self.preview_fixed_terminations()
        if not rows:
            raise ValueError("No nominal interface/Film pair to convert")
        result = copy.deepcopy(self)
        coupled = {p.name for p in result.parameters["coupled"]}
        endpoints = {}
        for row in rows:
            name, endpoint = row["film"], row["endpoint_layers"]
            if endpoints.setdefault(name, endpoint) != endpoint:
                raise ValueError(f"{name}: conflicting domain endpoints")
            widths = row["width_parameters"]
            if coupled.intersection(widths):
                raise ValueError(f"{name}: resolve coupled width parameters {widths}")
            if widths and not drop_width_parameters:
                raise ValueError(f"{name}: review width parameters {widths} before "
                                 "using drop_width_parameters=True")
        for name, endpoint in endpoints.items():
            result[name]._fix_endpoint(endpoint)
        result.fit_metadata_cache = None
        result.setFitErrors(None)
        result.apply_stacking()
        if result._has_height_boundary():
            result._surface_state_plan()._snapshot()
        return result

    def parametersToDict(self):
        d = dict()
        if terminations := self._film_terminations():
            d["film_terminations"] = terminations
        if self._stack_policy is not None:
            d["stack_policy"] = dict(self._stack_policy)
        d["weights_0"] = self.weights_0
        d["_parIdNo"] = self._parIdNo
        if self._inc_table:
            d["inc_domain_keys"] = json.dumps(list(self._inc_table))
            d["inc_domain_fractions"] = self._inc_fractions.copy()

        for p in self.parameters:
            d[p] = dict()
            for i, param in enumerate(self.parameters[p]):
                d[p][f"{i}_{param.name}"] = param.asdict()

        d["unitcells"] = dict()
        for uc in self.uc_surface_list:
            d["unitcells"][uc.name] = uc.parametersToDict()
        d["unitcells"]["bulk"] = self.uc_bulk.parametersToDict()
        if modifiers := getattr(self, "_optical_modifiers", None):
            d["optical_modifiers"] = {
                name: modifier.parametersToDict()
                for name, modifier in modifiers.items()
            }
        return d

    def clearParameters(self):
        for p in self.parameters:
            self.parameters[p] = []
        self._parIdNo = 0
        self.fit_metadata_cache = None
        self._weights_parvalues = None
        self._werrors_parvalues = None
        for uc in self.uc_surface_list:
            uc.clearParameters()
        self.uc_bulk.clearParameters()
        for modifier in getattr(self, "_optical_modifiers", {}).values():
            modifier.clearParameters()

    def parametersFromDict(self, d, override_values=True):
        if d.get("film_terminations") != self._film_terminations():
            raise ValueError("Fit settings refer to different Film terminations")
        if self._has_fixed_films() and set(d["unitcells"]) != set(self.getUcNames()):
            raise ValueError("Fit settings refer to different components")
        if "inc_domain_keys" in d:
            keys = [tuple(key) for key in json.loads(d["inc_domain_keys"])]
            if keys != list(self._inc_table):
                raise ValueError(
                    "Crystal domain fit settings refer to different targets or ordering"
                )
            if override_values:
                self._set_inc_fractions(d["inc_domain_fractions"])
        if "stack_policy" in d:
            policy = self._parse_stack_policy(d["stack_policy"])
            if self._stack_policy is not None and policy != self._stack_policy:
                raise StackValidationError("Conflicting model and fit stack policies")
            self._stack_policy = policy
        for p in self.parameters:
            self.parameters[p] = []

        self.weights_0 = d["weights_0"].astype(np.float64)
        self._parIdNo = int(d["_parIdNo"])

        for p in self.parameters:
            if p in d:
                for dkey in sorted(d[p], key=_parameter_sort_key):
                    self.parameters[p].append(Parameter(**d[p][dkey]))

        for uc in d["unitcells"]:
            self[uc].parametersFromDict(d["unitcells"][uc], override_values)
        if "optical_modifiers" in d:
            modifiers = getattr(self, "_optical_modifiers", {})
            if modifiers.keys() != d["optical_modifiers"].keys():
                raise ValueError("Optical fit settings refer to different modifiers")
            for name, values in d["optical_modifiers"].items():
                modifiers[name].parametersFromDict(values, override_values)
                modifiers[name]._validate(modifiers[name].basis)
        self.fit_metadata_cache = None
        for par in self.parameters["domain"]:
            i = int(par.indices[0])
            if (
                i >= len(self._inc_fractions)
                or tuple(par.settings["incoherent_domain"]) != tuple(self._inc_table)[i]
            ):
                raise ValueError(
                    "Crystal domain fit target does not match its stored index"
                )

        if override_values:
            try:
                self.updateFromParameters()
            except Exception as e:
                warnings.warn(
                    f"Can not apply weight fit parameter values to this SXRDCrystal: {e}"  # noqa: E501
                )
        else:
            warnings.warn(
                "Weight values not updated from Parameter values. This can cause a mismatch between weight and fitparameter values!"  # noqa: E501
            )
        if self._stack_policy is not None or self._has_fixed_films():
            self.apply_stacking()
        if self._has_height_boundary():
            plan = self._surface_state_plan()
            if any(isinstance(c, SublatticeFilm) for c in self.uc_surface_list):
                plan._average()
            else:
                plan._snapshot()

    def updateFromParameters(self):
        if self.parameters["domain"]:
            fractions = self._inc_fractions.copy()
            for parameter in self.parameters["domain"]:
                self._check_inc_coordinate(parameter.value, parameter.limits)
                fractions[parameter.indices[0]] = parameter.value
            self._set_inc_fractions(fractions)
        unset = [(p.indices, self.weights[p.indices].copy())
                 for p in self.parameters["weight"] if p.value is None]
        self.weights = np.copy(self.weights_0)
        self.werrors = np.full_like(self.weights, np.nan)
        no_errors = False
        for par in self.parameters["weight"]:
            if par.value is None:
                continue
            self.weights[par.indices] += par.factors * par.value
            self.werrors[par.indices] = np.nan_to_num(
                self.werrors[par.indices], nan=0.0
            )
            if par.error is not None:
                self.werrors[par.indices] += par.factors * par.error
            else:
                no_errors = True
        for indices, values in unset:
            self.weights[indices] = values
            self.werrors[indices] = np.nan
        self._weights_parvalues = np.copy(self.weights)
        self._werrors_parvalues = None if unset or no_errors else self.werrors.copy()

    def setGlobalReferenceUnitCell(self, uc_reference, rotMatrix=np.identity(3)):
        """Set the crystal-wide coordinate and lateral-area reference.

        Reciprocal coordinates supplied to structure-factor methods are
        interpreted in ``uc_reference`` reciprocal lattice units. The same
        unit cell supplies the reference area used by :meth:`F`.

        This method propagates the coordinate transform to bulk, source unit
        cells, and all generated Film, interface, and surface layer cells.

        :param UnitCell uc_reference:
            Unit cell defining reciprocal lattice units and ``uc_area``.
        :param numpy.ndarray rotMatrix:
            Optional 3-by-3 rotation from the reference crystal frame into the
            component crystal frames.
        """
        self.reference_uc = uc_reference
        self.reference_area = uc_reference.uc_area
        self.reference_rotation = np.asarray(rotMatrix, dtype=np.float64)
        self.uc_bulk.setReferenceUnitCell(uc_reference, rotMatrix)
        for uc in self.uc_surface_list:
            uc.setReferenceUnitCell(uc_reference, rotMatrix)

    def F_surf(self, harray, karray, Larray, *, domain_id=None):
        """Return the combined surface amplitude in electrons.

        Each component amplitude is converted from its own lateral unit cell to
        the configured reference lateral cell. The bulk contribution is not
        included.

        :param numpy.ndarray harray:
            Reference-frame reciprocal coordinate in r.l.u.
        :param numpy.ndarray karray:
            Reference-frame reciprocal coordinate in r.l.u.
        :param numpy.ndarray Larray:
            Reference-frame reciprocal coordinate in r.l.u.
        :returns:
            Complex surface amplitude in electrons per reference lateral cell.
        :rtype: numpy.ndarray
        """
        if domain_id is not None or self._has_inc_domains():
            resolved = self.materialize_domain_state(domain_id)
            result = resolved.evaluate_kinematic(harray, karray, Larray)
            return result.total - result.bulk
        if self._has_height_boundary():
            result = self.evaluate_kinematic(harray, karray, Larray)
            return result.total - result.bulk
        if self._stack_policy is not None:
            self.apply_stacking()
        F = np.zeros_like(Larray, dtype=np.complex128)
        for uc, weight in zip(self.uc_surface_list, self.weights):
            area_scale = self.reference_area / uc.uc_area
            F += area_scale * weight * uc.F_uc(harray, karray, Larray)
        return F

    def apply_stacking(self, *, _surface_heights=None):
        """Generate positions in Angstrom and cyclic layers from bottom to top.

        Components above a finite-boundary surface share its realized mean
        front height. The private override lets its material planner bind
        nominal geometry before computing that mean, without recursive planning.
        """
        if _surface_heights is None:
            _surface_heights = {}
            if any(isinstance(getattr(c, "boundary", None), FiniteFilmBoundary)
                   for c in self.uc_surface_list_ordered[:-1]):
                plan = self._surface_state_plan()
                _surface_heights[plan.surface.name] = plan.overlayer_anchor_A
        groups = [c for c in self.uc_surface_list if isinstance(c, SublatticeFilm)]
        if groups:
            if (len(groups) != 1 or not len(self.uc_surface_list_ordered)
                    or self.uc_surface_list_ordered[-1] is not groups[0]
                    or len(set(self.uc_stacking)) != len(self.uc_stacking)
                    or any(isinstance(c, RoughSurface) for c in self.uc_surface_list)):
                raise ValueError('SublatticeFilm requires a unique terminal stacking '
                                 'level and an ordinary lower Film/interface stack')
        component_ids = {id(c) for c in self.uc_surface_list}
        if any(
            id(getattr(c, "water", None)) in component_ids
            for c in self.uc_surface_list if isinstance(c, RoughSurface)
        ):
            raise ValueError("Owned water cannot also be a top-level component.")
        lower_layer_maps = {}
        if self._stack_policy is not None:
            lower_layer_maps = self._validate_stack_definition()
        fixed = self._has_fixed_films()
        if fixed:
            self._check_endpoint_pairs()
        self.enable_uc_stacking = True
        height_new = 0.0
        i = 0
        layer_state_new = getattr(self.uc_bulk, "layer_state", None)
        if (layer_state_new is not None
                and self.uc_bulk.stacking_translation != (0.0, 0.0, 1.0)):
            # Stack layout starts at the bulk phase origin z=0. Interfaces
            # separately account for any native repeat extending above it.
            layer_state_new = LayerState(
                layer_state_new.cycle, layer_state_new.layer,
                self.uc_bulk._registry_at_boundary(0),
            )
        layer_number_new = layer_state_new.layer if layer_state_new is not None else -1
        loc_new = 0.0
        component_new = self.uc_bulk
        lower_components = [(self.uc_bulk, 1.0)]
        for stacking_level in np.unique(self.uc_stacking_ordered):
            below_height = height_new
            below_layer = layer_number_new
            below_loc = loc_new
            below_component = component_new
            completed_components = []
            while self.uc_stacking_ordered[i] == stacking_level:
                uc = self.uc_surface_list_ordered[i]
                if isinstance(uc, EpitaxyInterface):
                    uc._bind_underlying_components(
                        lower_components,
                        layer_correspondence=lower_layer_maps.get(id(uc)))
                if hasattr(uc, "stack_on"):
                    stack_kwargs = {"below_state": layer_state_new}
                    if isinstance(uc, (RoughSurface, SublatticeFilm)) or (
                            isinstance(uc, Film) and uc.endpoint_layers is not None):
                        stack_kwargs["below_component"] = below_component
                    try:
                        uc.stack_on(below_loc, below_height, below_layer,
                                    **stack_kwargs)
                    except ValueError as exc:
                        if self._stack_policy is None:
                            raise
                        raise StackValidationError(
                            f"{uc.name}: {exc}; lower origin={below_loc:.12g}, "
                            f"support height={below_height:.12g} Angstrom"
                        ) from exc
                else:
                    uc.start_layer_number = below_layer
                    uc.pos_absolute = below_height
                if isinstance(uc, SublatticeFilm):
                    # Parallel fronts have no unique outgoing lattice state.
                    return
                if hasattr(uc, "stacking_height_absolute"):
                    height_new = uc.stacking_height_absolute
                else:
                    height_new = uc.height_absolute
                if hasattr(uc, "stacking_loc_absolute"):
                    loc_new = uc.stacking_loc_absolute
                else:
                    loc_new = uc.loc_absolute
                if uc.name in _surface_heights:
                    height_new = loc_new = _surface_heights[uc.name]
                layer_number_new = uc.end_layer_number
                layer_state_new = getattr(uc, "layer_state", None)
                component_new = uc
                component_index = self.uc_surface_list.index(uc)
                completed_components.append((uc, self.weights[component_index]))
                i += 1
                if i == len(self.uc_stacking_ordered):
                    if self._stack_policy is not None or fixed:
                        self._validate_stack_support()
                    return
            lower_components.extend(completed_components)

    def F(self, harray, karray, Larray, *, domain_id=None):
        """Return the complete crystal structure factor in electrons.

        The returned amplitude corresponds to one lateral unit cell of
        :attr:`reference_uc`. For every component ``j``, the raw amplitude in
        electrons is scaled by

        ``reference_uc.uc_area / component.uc_area``.

        Component weights, coherent-domain occupancies, and attenuation are
        dimensionless. No illuminated footprint or experimental intensity
        scale is included; calculated intensity is proportional to
        ``abs(F)**2``.

        ``harray``, ``karray``, and ``Larray`` are broadcast together. Scalar
        coordinates produce a one-point array, preserving the array-valued
        structure-factor boundary.

        :param harray: Reference-frame reciprocal coordinate in r.l.u.
        :param karray: Reference-frame reciprocal coordinate in r.l.u.
        :param Larray: Reference-frame reciprocal coordinate in r.l.u.
        :returns:
            Complex crystal amplitude in electrons per reference lateral cell.
        :rtype: numpy.ndarray
        """
        return self.evaluate_kinematic(
            harray, karray, Larray, domain_id=domain_id
        ).total

    def F2(
        self, harray, karray, Larray, *, domain_id=None, cache_domains=True, trace=None
    ):
        """Return the squared crystal structure factor.

        This is ``abs(F) ** 2`` in the squared units of :meth:`F`, nominally
        electrons squared per reference lateral cell. It is not detector
        counts: incident flux, footprint, polarization and Lorentz factors,
        detector response, acquisition time, background, and any fitted
        experimental scale are all outside it. It is also not a reflectivity,
        which is a dimensionless intensity ratio formed from an optical
        reflection amplitude.

        ``harray``, ``karray``, and ``Larray`` are broadcast together. Scalar
        coordinates produce one-point arrays in every returned amplitude.

        :param harray: Reference-frame reciprocal coordinate in r.l.u.
        :param karray: Reference-frame reciprocal coordinate in r.l.u.
        :param Larray: Reference-frame reciprocal coordinate in r.l.u.
        :returns:
            Real, nonnegative squared structure factor.
        :rtype: numpy.ndarray
        """
        if domain_id is None and not self._has_inc_domains() and trace is None:
            return np.abs(self.F(harray, karray, Larray)) ** 2
        return self._reduce_domains(
            harray,
            karray,
            Larray,
            domain_id=domain_id,
            cache_domains=cache_domains,
            trace=trace,
            evaluate=self._coherent_inc_intensity,
        )

    @staticmethod
    def _component_F_uc(uc, harray, karray, Larray):
        """Evaluate one component's own amplitude at the given coordinates."""
        return uc.F_uc(harray, karray, Larray)

    def _iter_scaled_contributions(self, index, hkl, evaluator):
        """Yield one scaled contribution per outer coherent domain.

        Each domain matrix transforms the coordinates *before* ``evaluator``
        is called, so a caller evaluating something other than the component's
        own ``F_uc`` -- one flat height state, say -- still sees the
        coordinates that domain requires. The yielded values already carry the
        reference-area scaling, the component weight, and the domain
        occupancy.

        :param int index:
            Position in :attr:`uc_surface_list`.
        :param numpy.ndarray hkl:
            Stacked ``(3, N)`` reference-frame coordinates in r.l.u.
        :param callable evaluator:
            Called as ``evaluator(uc, h, k, l)`` and returning an amplitude in
            electrons per the component's own lateral cell.
        """
        uc = self.uc_surface_list[index]
        selected = self._selected_placements.get(uc.name)
        phase = 1.0
        if selected is not None:
            rotation, shift = selected
            if np.any(shift):
                phase = np.exp(2j * np.pi * (shift @ hkl))
            hkl = rotation @ hkl
        for matrix, scale in self._component_domain_factors(index):
            hkl_n = np.dot(matrix, hkl)
            yield (phase * scale) * evaluator(uc, hkl_n[0], hkl_n[1], hkl_n[2])

    def _component_domain_factors(self, index):
        """Yield the transform and combined scale of each outer domain.

        The scale is ``reference_area / component_area * occupancy * weight``.
        This is the single definition of that product: an incoherent model
        combining its own per-state amplitudes must use it rather than
        rebuild it, or the two paths can drift apart.

        :param int index:
            Position in :attr:`uc_surface_list`.
        :returns:
            Generator of ``(matrix, scale)`` pairs in domain order.
        """
        uc = self.uc_surface_list[index]
        area_scale = self.reference_area / uc.uc_area
        weight = self.weights[index]
        for matrix, occup in self.domains[index]:
            yield matrix, area_scale * occup * weight

    def _has_height_boundary(self):
        return any(isinstance(component, SublatticeFilm) or
                   isinstance(getattr(component, "boundary", None), FiniteFilmBoundary)
                   for component in self.uc_surface_list)

    def _surface_state_plan(self, surface=None):
        groups = [c for c in self.uc_surface_list if isinstance(c, SublatticeFilm)]
        if groups:
            from ._CTRsublattice import _SublatticeStatePlan
            if len(groups) != 1 or surface not in (None, groups[0].name):
                raise ValueError('surface must identify the terminal SublatticeFilm')
            return _SublatticeStatePlan(self, component=groups[0].name)
        from ._CTRsurface_states import _SurfaceStatePlan
        targets = [c for c in self.uc_surface_list
                   if isinstance(getattr(c, "boundary", None), FiniteFilmBoundary)]
        if len(targets) != 1 or (surface is not None and targets[0].name != surface):
            raise ValueError(
                "Exactly one named surface with a finite boundary is required")
        target = targets[0]
        return _SurfaceStatePlan(self, surface=target.name)

    def surface_height_statistics(self, *, surface):
        """Return realized front moments (Angstrom) and finite atom inventories.

        Inventories are per reference lateral area. Parent index moments and
        numerical tail certificates are reported separately from exhaustion.
        """
        return self._surface_state_plan(surface).statistics()

    def surface_height_state(self, *, surface, index):
        """Inspect one complete native crystal at a structural height index."""
        return self._surface_state_plan(surface).state(index)

    def sublattice_height_state(self, *, component, indices):
        """Return one native crystal for explicit per-branch structural indices.

        :param str component: Terminal SublatticeFilm name.
        :param dict indices: One signed parent-layer index for every branch.
        :returns: A detached crystal usable by every existing calculator.
        """
        return self._surface_state_plan(component).state(indices)

    def _can_share_fit_stack(self):
        """Only built-in evaluators leave the stack unchanged between rods."""
        if type(self) is not SXRDCrystal or "apply_stacking" in self.__dict__:
            return False
        for _, owner in _walk_sources(self):
            if type(owner) is UnitCell:
                if not owner._fit_cacheable():
                    return False
            elif (type(owner) not in (Film, EpitaxyInterface, PoissonSurface,
                                      SkellamSurface, WaterModel)
                  or any(name in owner.__dict__ for name in
                         ("F_uc", "stack_on", "set_below", "createLayers",
                          "createInterfaceCells", "_scattering_cells"))):
                return False
        return True

    def evaluate_kinematic(self, harray, karray, Larray, *, domain_id=None):
        """Return the decomposed kinematical evaluation behind :meth:`F`.

        Coordinates and units are exactly those of :meth:`F`. The bulk
        amplitude carries the reference-area scaling, and every component
        amplitude carries its own area scaling, weight, and outer
        coherent-domain transforms and occupancies.

        ``harray``, ``karray``, and ``Larray`` are broadcast together. Scalar
        coordinates produce one-point arrays in every returned amplitude.

        :param harray: Reference-frame reciprocal coordinate in r.l.u.
        :param karray: Reference-frame reciprocal coordinate in r.l.u.
        :param Larray: Reference-frame reciprocal coordinate in r.l.u.
        :returns:
            Bulk amplitude, per-component amplitudes in crystal order, and
            their total.
        :rtype: KinematicAmplitudeResult
        """
        if domain_id is not None or self._has_inc_domains():
            return self.materialize_domain_state(domain_id).evaluate_kinematic(
                harray, karray, Larray
            )
        if self._has_height_boundary():
            from ._CTRsurface_states import _bounded_kinematic
            result = _bounded_kinematic(self, harray, karray, Larray)
            amplitudes = {c.name: c.amplitude for c in result.components}
            components = tuple(KinematicComponentAmplitude(
                index, c.name, amplitudes.get(c.name, np.zeros_like(result.bulk)))
                for index, c in enumerate(self.uc_surface_list))
            return KinematicAmplitudeResult(result.bulk, components, result.total)
        (harray, karray, Larray), output_shape = _broadcast_kinematic_hkl(
            harray, karray, Larray
        )
        bulk_scale = self.reference_area / self.uc_bulk.uc_area
        occurrences = getattr(self, "_inc_occurrences", None)
        bulk = _bulk_amplitude(self, (harray, karray, Larray), bulk_scale, occurrences)
        hkl = np.vstack((harray, karray, Larray))
        if (
            (self.enable_uc_stacking or self._stack_policy is not None)
            and getattr(self, "_inc_ready_stack_id", None) != id(self)
        ):
            # The optimizer owns one synchronous rod loop for this parameter
            # vector. Never carry readiness on the mutable crystal itself.
            prepared = _rod_preparations(self)
            if prepared is None or not prepared.get("stacked"):
                self.apply_stacking()
                if prepared is not None and self._can_share_fit_stack():
                    prepared["stacked"] = True

        # `total` is accumulated contribution by contribution in the original
        # component-then-domain order, so it reproduces the pre-refactor `F`
        # bitwise rather than only to rounding.
        total = bulk
        components = []
        for index, uc in enumerate(self.uc_surface_list):
            amplitude = None
            contributions = (
                occurrences.contributions(self, index, hkl) if occurrences is not None
                else self._iter_scaled_contributions(index, hkl, self._component_F_uc)
            )
            for contribution in contributions:
                total = total + contribution
                amplitude = (
                    contribution
                    if amplitude is None
                    else amplitude + contribution
                )
            if amplitude is None:
                amplitude = np.zeros_like(
                    np.asarray(bulk), dtype=np.complex128
                )
            components.append(
                KinematicComponentAmplitude(
                    index,
                    getattr(uc, "name", f"component_{index}"),
                    np.asarray(amplitude).reshape(output_shape),
                )
            )
        total_is_bulk = total is bulk
        bulk = np.asarray(bulk).reshape(output_shape)
        if total_is_bulk:
            total = bulk
        else:
            total = np.asarray(total).reshape(output_shape)
        return KinematicAmplitudeResult(bulk, tuple(components), total)

    def setDomain(self, uc_no, domains):
        """
        should be a list of tuples with:
        (rotmatrix, occupancy)
        """
        self.domains[uc_no] = domains

    def addRelParameter(
        self,
        index0_or_name,
        indexneg_or_name=None,
        initial=None,
        limits=(-np.inf, np.inf),
        prior=None,
        **keyargs,
    ):
        """
        sets a new fit parameter for the weight w of a unit cell (Legacy API!, consider using addWeightParameter)

        F_xtal = w * F_uc1

        if indexneg_or_name is not None the structure factor will be calculated
        to

        F_xtal = w * F_uc1 +  (1 - w) * F_uc2

        Parameters
        ----------
        index0_or_name : str or int
            index or name of the unit cell 1 (with F_uc1)
        indexneg_or_name : default: None, str or int
            index or name of the unit cell 2 (with F_uc2)
        initial: float
            initial value of w
        limits: list
            fit limits of w
        """  # noqa: E501

        index0 = self.getUcIndex(index0_or_name)

        if initial is None:
            initial = self.weights[index0]

        self.weights_0[index0] = 0.0
        self.weights[index0] = initial
        if indexneg_or_name is not None:
            indexneg = self.getUcIndex(indexneg_or_name)
            self.weights_0[indexneg] = 1.0
            self.weights[indexneg] = 1.0 - initial
            names = np.array([index0, indexneg], dtype=np.intp)
            factors = np.array([1.0, -1.0])
        else:
            names = np.array([index0])
            factors = np.array([1.0])

        keyargs["limits"] = limits
        keyargs["prior"] = prior

        return self.addWeightParameter(names, factors, **keyargs)

    def addWeightParameter(self, indices_or_names, factors, **keyargs):
        """
        sets a new fit parameter for the weight w of a unit cell

        Parameters
        ----------
        index0_or_name : str or int
            index or name of the unit cell 1 (with F_uc1)
        indexneg_or_name : default: None, str or int
            index or name of the unit cell 2 (with F_uc2)
        initial: float
            initial value of w
        limits: list
            fit limits of w
        """

        prior = keyargs.get("prior", None)
        name = keyargs.get("name", f"{self.name}_weight_{self._parIdNo}")
        if any(par.name == name for par in self.parameters["domain"]):
            raise ValueError(f"Duplicate fit parameter name {name!r}")
        limits = keyargs.get("limits", (-np.inf, np.inf))
        initial = keyargs.get("initial", None)
        basis_init = keyargs.get("basis_init", None)

        indexarray = np.array(
            [self.getUcIndex(ucn) for ucn in indices_or_names], dtype=np.intp
        )

        factors = np.array(factors, dtype=np.float64)

        if basis_init is not None:
            self.weights_0[indexarray] = basis_init

        if initial is not None:
            self.weights[indexarray] = self.weights_0[indexarray] + factors * initial
        par = Parameter(
            name, indexarray, ParameterType.RELATIVE, limits, prior, keyargs, factors
        )
        self.parameters["weight"].append(par)

        self._parIdNo += 1

        self.fit_metadata_cache = None

        return par

    def addFitParameter(
        self, parameter=None, limits=None, *, incoherent_domain=None, **keyargs
    ):
        """Add a coupled fit parameter to crystal components.

        ``parameter`` maps component names to dictionaries containing
        ``atoms`` and ``par`` index selections. An optional ``factors`` entry
        creates a relative parameter, and ``settings`` is forwarded to the
        component fit-parameter constructor.

        Example::

            {
                "film": {
                    "atoms": (1, 2, 3),
                    "par": ("z", "oDW", "iDW"),
                    "factors": (1, -1, 1),
                    "settings": {"name": "film_relaxation"},
                }
            }

        :param dict parameter:
            Component-specific fit-parameter definitions.
        :param tuple limits:
            Lower and upper fit limits.
        :param keyargs:
            Additional coupled-parameter settings.
        :returns:
            The created coupled parameter.
        :rtype: Parameter
        """
        if incoherent_domain is not None:
            if parameter is not None:
                raise ValueError(
                    "Choose a crystal domain or component parameter target"
                )
            return self._add_inc_parameter(incoherent_domain, limits, keyargs)
        if parameter is None:
            raise ValueError("A fit parameter target is required")
        if limits is None:
            limits = (-np.inf, np.inf)
        prior = keyargs.get("prior", None)
        name = keyargs.get("name", f"{self.name}_par_{self._parIdNo}")
        if any(par.name == name for par in self.parameters["domain"]):
            raise ValueError(f"Duplicate fit parameter name {name!r}")
        keyargs["name"] = name
        keyargs["prior"] = prior

        if any(isinstance(spec, dict) and "lattice" in spec
               for spec in parameter.values()):
            return self._add_lattice_fit_parameter(parameter, limits, **keyargs)

        if any(isinstance(key, tuple) for key in parameter):
            # Numeric component indices remain weight/placement indices. Resolve
            # nested atomic/profile targets once at fit registration instead.
            targets = []
            partype = ParameterType(0)
            for path, spec in parameter.items():
                owner = self[path]
                settings = dict(spec.get('settings', {}), **keyargs)
                target = ((spec['atoms'], spec['par']) if 'atoms' in spec
                          else spec['par'])
                if 'factors' in spec:
                    owner.addRelParameter(target, spec['factors'], limits, **settings)
                    partype |= ParameterType.RELATIVE
                else:
                    owner.addFitParameter(target, limits, **settings)
                    partype |= ParameterType.ABSOLUTE
                targets.append(self.getUcIndex(path[0] if isinstance(path, tuple)
                                               else path))
            par = Parameter(name, np.asarray(targets), partype, limits, prior,
                            dict(keyargs, target_paths=[list(p) if isinstance(p, tuple)
                                                      else [p] for p in parameter]))
            self.parameters['coupled'].append(par)
            self._parIdNo += 1
            self.fit_metadata_cache = None
            return par

        ucnames = np.array(list(parameter.keys()))
        ucindices = np.array([self.getUcIndex(ucn) for ucn in ucnames])
        sidx = np.argsort(ucindices)

        ucindices = ucindices[sidx]
        ucnames = ucnames[sidx]

        if not isinstance(parameter[ucnames[0]], dict):  #  legacy API fix!
            for uc_identifier in ucnames:
                atoms, par = parameter[uc_identifier]
                parameter[uc_identifier] = {"atoms": atoms, "par": par}

        # children = []

        partype = ParameterType(0)
        for uc_identifier in ucnames:
            par = parameter[uc_identifier]
            settings = par.get("settings", dict())
            settings.update(keyargs)
            if "factors" in par:  # relative parameters
                partype |= ParameterType.RELATIVE
                self[uc_identifier].addRelParameter(
                    (par["atoms"], par["par"]), par["factors"], limits, **settings
                )
                # children.append(fp)
            else:
                partype |= ParameterType.ABSOLUTE
                self[uc_identifier].addFitParameter(
                    (par["atoms"], par["par"]), limits, **settings
                )
                # children.append(fp)

        par = Parameter(name, ucindices, partype, limits, prior, keyargs)
        # par.children = children

        self.parameters["coupled"].append(par)
        self._parIdNo += 1

        self.fit_metadata_cache = None

        return par

    def _add_lattice_fit_parameter(
        self, targets, limits, *, name, prior=None, initial=None
    ):
        """Register one absolute length across material templates, in Angstrom."""
        if name in self.fitparnames:
            raise ValueError(f"Duplicate coupled parameter name {name!r}")
        records = {}
        owners = []
        for owner, spec in targets.items():
            component = self[owner]
            if (
                not isinstance(spec, dict)
                or set(spec) - {"cell", "lattice"}
                or "lattice" not in spec
            ):
                raise ValueError(
                    "All linked lattice targets require a cell role and lattice axis"
                )
            role = spec.get("cell", "unitcell")
            children = (
                {"unitcell": component}
                if isinstance(component, UnitCell)
                else component.domain_children()
            )
            if isinstance(component, RoughSurface) and role == "terminations":
                cells = [
                    v
                    for k, v in children.items()
                    if k == "unitcell" or k.startswith("termination_")
                ]
            elif role in children and isinstance(children[role], UnitCell):
                cells = [children[role]]
            else:
                raise ValueError(f"Unknown lattice cell role {role!r} on {owner!r}")
            for cell in cells:
                axis = spec["lattice"]
                par = cell._lattice_parameter(
                    axis, limits, name=name, prior=prior, initial=initial
                )
                records[id(cell), axis] = (cell, par)
            owners.append(component)
        starts = [p.value for cell, p in records.values()]
        if not starts or not np.allclose(starts, starts[0], rtol=1e-12, atol=0):
            raise ValueError(
                    "Different linked lattice lengths require an explicit initial value"
            )
        if any(cell is self.reference_uc for cell, par in records.values()):
            self.reference_uc = copy.deepcopy(self.reference_uc)
        for cell, par in records.values():
            cell.parameters.setdefault("lattice", []).append(par)
            cell._apply_lattice_parameters(
                [p.value for p in cell.parameters["lattice"]]
            )
        indices = [self.getUcIndex(owner) for owner in targets]
        coupled = Parameter(
            name,
            indices,
            ParameterType.ABSOLUTE,
            limits,
            prior,
            {"lattice_targets": copy.deepcopy(targets)},
            value=starts[0],
        )
        self.parameters["coupled"].append(coupled)
        self._parIdNo += 1
        self.fit_metadata_cache = None
        self._refresh_lattice_geometry(owners)
        return coupled

    def _refresh_lattice_geometry(self, owners):
        for owner in owners:
            if hasattr(owner, "_refresh_domain_sources"):
                owner._refresh_domain_sources()
        self.setGlobalReferenceUnitCell(self.reference_uc, self.reference_rotation)
        if self.enable_uc_stacking or self._stack_policy is not None:
            self.apply_stacking()

    def addWyckoffParameter(self, parameter, limits=(-np.inf, np.inf), **keyargs):
        """Add a coupled symmetry-preserving Wyckoff parameter.

        ``parameter`` maps crystal component names to Wyckoff selections. A
        selection can be ``(site_id, variable)`` or a dictionary with
        ``site_id`` and ``variable`` entries. For ``EpitaxyInterface``
        components, either use a key ``(component, unitcell)`` or provide
        ``unitcell="top"``, ``unitcell="bottom"``, or a list in the selection
        dictionary.

        The coupled value and limits are absolute. This method distributes the
        request to :meth:`UnitCell.addWyckoffParameter` on each selected unit
        cell and links the resulting absolute parameters by name.

        :param dict parameter:
            Component-specific Wyckoff variable selections.
        :param tuple limits:
            Shared absolute limits in fractional units.
        :param keyargs:
            Additional coupled-parameter settings such as ``name`` or
            ``prior``.
        :returns:
            Created coupled parameter.
        :rtype:
            Parameter
        """
        return self._add_wyckoff_coupled_parameter(
            parameter,
            kind="coordinate",
            value_key="variable",
            limits=limits,
            **keyargs,
        )

    def addWyckoffShift(self, parameter, limits=(-np.inf, np.inf), **keyargs):
        """Add coupled relative shifts along parent-cell directions.

        ``parameter`` maps crystal component names to Wyckoff shift
        selections. A selection can be ``(site_id, axis)`` or a dictionary with
        ``site_id`` and ``axis`` entries. For ``EpitaxyInterface`` components,
        either use a key ``(component, unitcell)`` or provide
        ``unitcell="top"``, ``unitcell="bottom"``, or a list in the selection
        dictionary.

        :param dict parameter:
            Component-specific Wyckoff shift selections.
        :param tuple limits:
            Shared relative-shift limits in parent fractional units.
        :param keyargs:
            Additional coupled-parameter settings such as ``name`` or
            ``prior``.
        :returns:
            Created coupled parameter.
        :rtype:
            Parameter
        """
        return self._add_wyckoff_coupled_parameter(
            parameter,
            kind="site_displacement",
            value_key="axis",
            limits=limits,
            **keyargs,
        )

    def _add_wyckoff_coupled_parameter(
        self,
        parameter,
        kind,
        value_key,
        limits=(-np.inf, np.inf),
        **keyargs,
    ):
        if not parameter:
            raise ValueError("At least one Wyckoff target must be provided.")

        prior = keyargs.get("prior", None)
        name = keyargs.get("name", f"{self.name}_par_{self._parIdNo}")
        keyargs["name"] = name
        keyargs["prior"] = prior

        targets = []
        for component_key, selection in parameter.items():
            targets.extend(
                (component_key, *target)
                for target in self._wyckoff_targets(
                    component_key,
                    selection,
                    value_key,
                )
            )

        component_indices = []
        for component_key, component_index, unitcell, site_id, value in targets:
            settings = dict(keyargs)
            if kind == "coordinate":
                unitcell.addWyckoffParameter(
                    site_id,
                    value,
                    limits=limits,
                    **settings,
                )
            else:
                unitcell.addWyckoffShift(
                    site_id,
                    value,
                    limits=limits,
                    **settings,
                )
            component_indices.append(component_index)

        coupled_settings = dict(keyargs)
        coupled_settings["wyckoff"] = {
            "kind": kind,
            "value_kind": "absolute" if kind == "coordinate" else "delta",
        }

        par = Parameter(
            name,
            np.asarray(component_indices, dtype=np.intp),
            ParameterType.RELATIVE,
            limits,
            prior,
            coupled_settings,
        )
        self.parameters["coupled"].append(par)
        self._parIdNo += 1
        self.fit_metadata_cache = None
        return par

    def _wyckoff_targets(self, component_key, selection, value_key):
        internal = None
        if isinstance(component_key, tuple):
            if len(component_key) != 2:
                raise ValueError(
                    "Tuple Wyckoff component keys must be "
                    "(component, unitcell)."
                )
            component_key, internal = component_key

        if isinstance(selection, dict):
            site_id = selection["site_id"]
            value = selection[value_key]
            internal = selection.get("unitcell", internal)
        else:
            site_id, value = selection

        component = self[component_key]
        component_index = self.getUcIndex(component_key)
        if isinstance(internal, list | tuple):
            for internal_name in internal:
                yield (
                    component_index,
                    self._wyckoff_target_unitcell(component, internal_name),
                    site_id,
                    value,
                )
        else:
            yield (
                component_index,
                self._wyckoff_target_unitcell(component, internal),
                site_id,
                value,
            )

    @staticmethod
    def _wyckoff_target_unitcell(component, internal):
        if isinstance(component, UnitCell):
            if internal is not None:
                raise ValueError("UnitCell components do not use 'unitcell'.")
            return component
        if isinstance(component, Film | RoughSurface):
            if internal is not None:
                return component[internal]
            return component.unitcell
        if isinstance(component, EpitaxyInterface):
            if internal is None:
                raise ValueError(
                    "EpitaxyInterface Wyckoff parameters require "
                    "unitcell='top' or unitcell='bottom'."
                )
            return component[internal]
        if internal is not None and hasattr(component, "__getitem__"):
            return component[internal]
        if hasattr(component, "unitcell"):
            return component.unitcell
        raise TypeError(
            f"Component {component!r} does not expose Wyckoff-bearing unit cells."
        )

    def getSurfaceBasis(self):
        return np.concatenate([uc.basis for uc in self if isinstance(uc, UnitCell)])

    def getSurfaceDWConstraintEnable(self):
        return np.concatenate(
            [uc.dw_increase_constraint for uc in self if isinstance(uc, UnitCell)]
        )

    def fitparameterList(self, verbosity=2):
        s = "## Parameters\n"
        for ucn in self.getUcNames():
            uc = self[ucn]
            s += f"# {uc.__class__.__name__} {uc.name}\n"
            s += uc.fitparameterList(verbosity) + "\n"

        s += "## UnitCell Weights\n"
        s += "{:10} {:10} {:10} {:10} {:10}\n".format(
            "uc1", "occup", "uc2", "occup", "Limits"
        )
        for [index0, indexneg, value], lim in zip(
            self.weightparameters, self.weightparameterLimits
        ):
            uc1name = self.uc_surface_list[index0].name
            uc1value = value
            if indexneg is not None:
                uc2name = self.uc_surface_list[indexneg].name
                uc2value = 1.0 - value
            else:
                uc2name = ""
                uc2value = ""
            s += f"{str(uc1name):10} {str(uc1value):10} {str(uc2name):10} {str(uc2value):10} {str(lim):10}\n"  # noqa: E501

        return s

    def __uc_fitparnames(self):
        names = []
        names += self.uc_bulk.fitparnames
        for uc in self.uc_surface_list:
            names += uc.fitparnames
        return names

    @property
    def fitparnames(self):
        if self.fit_metadata_cache is None:
            self.getStartParamAndLimits()  # will generate metadata, if not yet done so.
        names = [
            par.name
            for par in self.parameters["coupled"]
            + self.parameters["weight"]
            + self.parameters["domain"]
        ]
        names += self.__uc_fitparnames()
        names = list(np.array(names)[self.fit_metadata_cache["par_mask"]])
        if getattr(self, "_optical_modifiers", None):
            names.extend(self._live_optical_profile().fitparnames)
        return names

    @property
    def priors(self):
        if self.fit_metadata_cache is None:
            self.getStartParamAndLimits()  # will generate metadata, if not yet done so.
        priorlist = []
        for par in (
            self.parameters["coupled"]
            + self.parameters["weight"]
            + self.parameters["domain"]
        ):
            if par.prior is None:
                if tuple(par.limits) == (-np.inf, np.inf):
                    raise Exception(
                        f"Infinite range given as prior for parameter {par.name}. You must provide an explicit prior."  # noqa: E501
                    )
                else:
                    priorlist.append(
                        tuple(par.limits)
                    )  # has to be converted to correct distribution in CTROptimizer
            else:
                priorlist.append(par.prior)  # real prior distribution

        priorlist += self.uc_bulk.priors
        for uc in self.uc_surface_list:
            priorlist += uc.priors
        priorlist = list(np.array(priorlist)[self.fit_metadata_cache["par_mask"]])
        if getattr(self, "_optical_modifiers", None):
            priorlist.extend(self._live_optical_profile().priors)
        return priorlist

    def parameter_list(self):
        if self.fit_metadata_cache is None:
            self.getStartParamAndLimits()  # will generate metadata, if not yet done so.
        l = (  # noqa: E741
            self.parameters["coupled"]
            + self.parameters["weight"]
            + self.parameters["domain"]
        )
        l += self.uc_bulk.parameter_list()  # noqa: E741
        for uc in self.uc_surface_list:
            l += uc.parameter_list()  # noqa: E741
        l = list(np.array(l)[self.fit_metadata_cache["par_mask"]])  # noqa: E741
        if getattr(self, "_optical_modifiers", None):
            l.extend(self._live_optical_profile().parameter_list())  # noqa: E741
        return l

    def getInitialParameters(self, force_recalculate=False):
        p, _, _ = self.getStartParamAndLimits(force_recalculate)
        return p

    def getStartParamAndLimits(self, force_recalculate=False):
        x0 = []
        lower = []
        higher = []
        try:
            mismatch = not np.allclose(
                self._weights_parvalues, self.weights, equal_nan=True
            )
        except Exception:
            mismatch = True
        recalculate = force_recalculate or mismatch

        number_xtalpar = sum(len(p) for p in self.parameters.values())

        par_names = []
        for par in self.parameters["weight"]:
            if recalculate or par.value is None:
                x0.append(
                    np.mean(
                        (self.weights[par.indices] - self.weights_0[par.indices])
                        / par.factors
                    )
                )
            else:
                x0.append(par.value)
            lower.append(par.limits[0])
            higher.append(par.limits[1])
            par_names.append(par.name)

        for par in self.parameters["domain"]:
            x0.append(float(self._inc_fractions[par.indices[0]]))
            lower.append(par.limits[0])
            higher.append(par.limits[1])
            par_names.append(par.name)

        uc_numberpars = []
        p, low, high = self.uc_bulk.getStartParamAndLimits()
        x0.extend(p)
        lower.extend(low)
        higher.extend(high)

        uc_numberpars.append(len(p))

        for uc in self.uc_surface_list:
            p, low, high = uc.getStartParamAndLimits()
            uc_numberpars.append(len(p))
            x0.extend(p)
            lower.extend(low)
            higher.extend(high)

        par_names += self.__uc_fitparnames()

        number_coupled = len(self.parameters["coupled"])

        par_names = np.array(par_names)
        uc_par_idx = np.arange(par_names.size) + number_coupled
        uc_par_mask = np.ones(par_names.size, dtype=np.bool_)

        x0_coupled = []
        lower_coupled = []
        higher_coupled = []
        idx = 0
        for par in self.parameters["coupled"]:
            paridx = par_names == par.name
            x0_coupled.append(np.mean(np.array(x0)[paridx]))
            uc_par_idx[paridx] = idx
            uc_par_mask[paridx] = False

            lower_coupled.append(par.limits[0])
            higher_coupled.append(par.limits[1])
            idx += 1

        shared_slots = {}
        if any(isinstance(c, SublatticeFilm) for c in self.uc_surface_list):
            parameters = [*self.parameters['weight'], *self.parameters['domain']]
            for owner in [self.uc_bulk, *self.uc_surface_list]:
                parameters.extend(owner.parameter_list())
            first_slot = {}
            for slot, parameter in enumerate(parameters):
                if not uc_par_mask[slot]:
                    continue
                previous = first_slot.get(id(parameter))
                if previous is not None:
                    uc_par_mask[slot] = False
                    shared_slots[slot] = previous
                else:
                    first_slot[id(parameter)] = slot
        uc_par_idx_trunc = uc_par_idx[uc_par_mask]
        uc_par_idx_trunc_idx = np.arange(uc_par_idx_trunc.size) + number_coupled
        uc_par_idx[uc_par_mask] = uc_par_idx_trunc_idx
        for slot, previous in shared_slots.items():
            uc_par_idx[slot] = uc_par_idx[previous]

        par_idx_sortarray = np.concatenate(
            (np.arange(number_coupled), uc_par_idx)
        ).astype(np.intp)

        self.fit_metadata_cache = {
            "par_idx_sortarray": par_idx_sortarray,
            "par_mask": np.concatenate(
                (np.ones(number_coupled, dtype=np.bool_), uc_par_mask)
            ),
            "number_xtalpar": number_xtalpar,
            "number_coupled": number_coupled,
            "uc_numberpars": uc_numberpars,
        }

        # Store the fit-vector indices of source lengths so ordinary atomic
        # refinements do not rebuild generated film and termination geometry.
        lattice = []
        offset = number_xtalpar
        for owner, npars in zip([self.uc_bulk, *self.uc_surface_list], uc_numberpars):
            if not npars:
                continue
            for i, par in enumerate(owner.parameter_list()):
                if "lattice" in par.settings:
                    sources = (
                        [owner] if isinstance(owner, UnitCell)
                        else owner.domain_children().values()
                    )
                    cell = next(
                        cell for cell in sources if isinstance(cell, UnitCell)
                        and any(p is par for p in cell.parameters.get("lattice", ()))
                    )
                    fit_index = par_idx_sortarray[offset + i]
                    lattice.append((owner, cell, par.indices[0], fit_index))
            offset += npars
        self.fit_metadata_cache["lattice"] = lattice

        x0 = np.array(x0)[uc_par_mask]
        lower = np.array(lower)[uc_par_mask]
        higher = np.array(higher)[uc_par_mask]

        structural = (
            np.concatenate((x0_coupled, x0)),
            np.concatenate((lower_coupled, lower)),
            np.concatenate((higher_coupled, higher)),
        )
        self.fit_metadata_cache["structural_count"] = len(structural[0])
        if getattr(self, "_optical_modifiers", None):
            profile = self._live_optical_profile()
            optical = profile.getStartParamAndLimits(force_recalculate)
            return tuple(np.concatenate(pair) for pair in zip(structural, optical))
        return structural

    """
    def _readFitparValues(self):

        updates fitp_values from fitparameters

        reads parameter values in self.fitparameters and writes
        the mean value to the corresponding entry in fitp_values

        Returns
        -------
        None.


        values = np.zeros(len(self.fitp_values))
        count = np.zeros(len(self.fitp_values))
        for uc_pars in self.fitparameters:
            for p in uc_pars:
                values[int(p[0])] += p[2]
                count[int(p[0])] += 1.

        self.fitp_values = values/count
    """

    def setParameters(self, x):
        """Validate and apply a joint structural and optical parameter vector."""
        self._set_fit_parameters(x)

    def _set_fit_parameters(self, x, *, kinematic=False):
        if self.fit_metadata_cache is None:
            self.getStartParamAndLimits()  # will generate metadata, if not yet done so.
        x = np.asarray(x)
        optical = None
        if getattr(self, "_optical_modifiers", None):
            optical = self._live_optical_profile()
            end = self.fit_metadata_cache["structural_count"]
            blocks = optical._validated_crystal_blocks(
                x[:end], x[end:], kinematic=kinematic
            )
            x = x[:end]
        self._set_structural_parameters(x)
        if optical is not None:
            optical._apply_parameter_blocks(blocks)

    def _set_structural_parameters(self, x):
        """Apply the structural block, including lattice and domain changes."""
        changed = []
        for owner, cell, axis, index in self.fit_metadata_cache.get("lattice", ()):
            value = x[index]
            if not np.isfinite(value) or value <= 0:
                raise ValueError("Lattice lengths must be finite and positive")
            if value != cell.a[axis] and owner not in changed:
                changed.append(owner)
        if any(owner is self.reference_uc for owner in changed):
            self.reference_uc = copy.deepcopy(self.reference_uc)
        x_r = x[
            self.fit_metadata_cache["par_idx_sortarray"]
        ]  # reorder fitpars, including coupled absolute Wyckoff parameters
        x_ucs = x_r[self.fit_metadata_cache["number_xtalpar"] :]
        domains = self.parameters["domain"]
        if domains:
            offset = self.fit_metadata_cache["number_coupled"] + len(
                self.parameters["weight"]
            )
            fractions = self._inc_fractions.copy()
            for par, value in zip(domains, x_r[offset:]):
                self._check_inc_coordinate(value, par.limits)
                fractions[par.indices[0]] = value
        uc_numberpars = self.fit_metadata_cache["uc_numberpars"]

        lower = 0
        for uc, noparam in zip([self.uc_bulk] + self.uc_surface_list, uc_numberpars):
            values = x_ucs[lower : noparam + lower]
            if (changed and type(uc) in (PoissonSurface, SkellamSurface)
                    and uc in changed and "setFitParameters" not in vars(uc)):
                # _refresh_lattice_geometry binds this surface after the linked
                # film and surface lattice lengths (angstroms) have both landed.
                uc._set_surface_parameters(values)
            else:
                uc.setFitParameters(values)
            lower = noparam + lower

        for i, par in enumerate(self.parameters["coupled"]):
            par.value = x[i]

        self.weights = np.copy(self.weights_0)
        idx = self.fit_metadata_cache["number_coupled"]
        for par in self.parameters["weight"]:
            self.weights[par.indices] += par.factors * x_r[idx]
            par.value = x_r[idx]
            idx += 1

        self._weights_parvalues = np.copy(self.weights)
        if domains:
            self._set_inc_fractions(fractions)
            for par in domains:
                par.value = float(fractions[par.indices[0]])
        if changed:
            self._refresh_lattice_geometry(changed)

    def setLimits(self, lim):
        """fit bounds.

        lim shape: (n, 2)

        """
        if self.fit_metadata_cache is None:
            self.getStartParamAndLimits()  # will generate metadata, if not yet done so.
        lim = np.asarray(lim)
        if getattr(self, "_optical_modifiers", None):
            end = self.fit_metadata_cache["structural_count"]
            self._live_optical_profile().setLimits(lim[end:])
            lim = lim[:end]
        x_r = lim[
            self.fit_metadata_cache["par_idx_sortarray"]
        ]  # reorder limits, including coupled absolute Wyckoff parameters
        x_ucs = x_r[self.fit_metadata_cache["number_xtalpar"] :]
        uc_numberpars = self.fit_metadata_cache["uc_numberpars"]

        lower = 0
        for uc, noparam in zip([self.uc_bulk] + self.uc_surface_list, uc_numberpars):
            uc.setLimits(x_ucs[lower : noparam + lower])
            lower = noparam + lower

        for i, par in enumerate(self.parameters["coupled"]):
            if lim[i][0] > lim[i][1]:
                raise ValueError(
                    "Upper fit bound of coupled par must be larger than the lower bound."  # noqa: E501
                )
            par.limits = (lim[i][0], lim[i][1])

        idx = self.fit_metadata_cache["number_coupled"]
        for par in self.parameters["weight"]:
            if x_r[idx][0] > x_r[idx][1]:
                raise ValueError(
                    "Upper fit bound of weight pars must be larger than the lower bound."  # noqa: E501
                )
            par.limits = (x_r[idx][0], x_r[idx][1])
            idx += 1

        for par in self.parameters["domain"]:
            self._check_inc_coordinate(par.value, x_r[idx])
            par.limits = tuple(x_r[idx])
            idx += 1

    def setFitErrors(self, errors):
        if errors is None:
            for uc in [self.uc_bulk] + self.uc_surface_list:
                uc.setFitErrors(None)
            for parameters in self.parameters.values():
                for par in parameters:
                    par.error = None
            self.werrors = None
            self._werrors_parvalues = None
            if getattr(self, "_optical_modifiers", None):
                self._live_optical_profile().setFitErrors(None)
            return
        if self.fit_metadata_cache is None:
            self.getStartParamAndLimits()  # will generate metadata, if not yet done so.
        errors = np.asarray(errors)
        if getattr(self, "_optical_modifiers", None):
            end = self.fit_metadata_cache["structural_count"]
            self._live_optical_profile().setFitErrors(errors[end:])
            errors = errors[:end]
        errors_r = errors[
            self.fit_metadata_cache["par_idx_sortarray"]
        ]  # reorder fitpars
        errors_ucs = errors_r[self.fit_metadata_cache["number_xtalpar"] :]
        uc_numberpars = self.fit_metadata_cache["uc_numberpars"]

        lower = 0
        for uc, noparam in zip([self.uc_bulk] + self.uc_surface_list, uc_numberpars):
            uc.setFitErrors(errors_ucs[lower : noparam + lower])
            lower = noparam + lower

        for i, par in enumerate(self.parameters["coupled"]):
            par.error = errors[i]

        self.werrors = np.full_like(self.weights, np.nan)
        # The weight block follows the coupled block in the reordered vector,
        # as in setFitParameters and setLimits.
        idx = self.fit_metadata_cache["number_coupled"]
        for par in self.parameters["weight"]:
            self.werrors[par.indices] = np.nan_to_num(
                self.werrors[par.indices], nan=0.0
            )
            self.werrors[par.indices] += par.factors * errors_r[idx]
            par.error = errors_r[idx]
            idx += 1
        for par in self.parameters["domain"]:
            par.error = float(errors_r[idx])
            idx += 1
        self._werrors_parvalues = np.copy(self.werrors)

    def getFitErrors(self):
        if self.fit_metadata_cache is None:
            self.getStartParamAndLimits()  # will generate metadata, if not yet done so.
        if self.werrors is None:
            raise ValueError(
                "No errors for SXRDCrystal UnitCell weights have been set."
            )
        try:
            mismatch = not np.allclose(
                self._werrors_parvalues, self.werrors, equal_nan=True
            )
        except Exception:
            mismatch = True
        err0 = []

        sum(len(p) for p in self.parameters.values())

        par_names = []
        for par in self.parameters["weight"]:
            if mismatch:
                err0.append(np.mean(self.werrors[par.indices] / np.abs(par.factors)))
            else:
                err0.append(par.error)
            par_names.append(par.name)

        for par in self.parameters["domain"]:
            err0.append(par.error)
            par_names.append(par.name)

        # uc_numberpars = []
        p = self.uc_bulk.getFitErrors()
        err0.extend(p)

        # uc_numberpars.append(len(p))

        for uc in self.uc_surface_list:
            p = uc.getFitErrors()
            # uc_numberpars.append(len(p))
            err0.extend(p)

        par_names += self.__uc_fitparnames()

        par_names = np.array(par_names)

        err0_coupled = []
        for par in self.parameters["coupled"]:
            paridx = par_names == par.name
            err0_coupled.append(np.mean(np.array(err0)[paridx]))

        err = np.concatenate((err0_coupled, err0))[self.fit_metadata_cache["par_mask"]]

        if getattr(self, "_optical_modifiers", None):
            return np.concatenate((err, self._live_optical_profile().getFitErrors()))
        return err

    def setEnergy(self, E):
        """Set every component energy and invalidate cached DWBA optics.

        :param float E:
            Photon energy in eV.
        """
        for uc in self.uc_surface_list:
            uc.setEnergy(E)
        self.uc_bulk.setEnergy(E)
        state = getattr(self, "_dwba_state", None)
        if state is not None:
            state._energy_changed()

    @property
    def dwba(self):
        """Return the lazily created DWBA experiment state.

        The state and its caches are runtime-only and are not serialized with
        the crystal model.

        :rtype: CTRdwba.DWBAState
        """
        state = getattr(self, "_dwba_state", None)
        if state is None:
            from .CTRdwba import DWBAState

            state = DWBAState(self)
            self._dwba_state = state
        return state

    def zDensity_G(self, z, h, k):
        if self._has_height_boundary():
            return self._surface_state_plan()._average().zDensity_G(z, h, k)
        if self.enable_uc_stacking or self._stack_policy is not None:
            self.apply_stacking()
        rho = self.uc_bulk.zDensity_G_asbulk(z, h, k)
        for uc, w in zip(self.uc_surface_list, self.weights):
            rho += uc.zDensity_G(z, h, k) * w
        return rho

    def _uses_optical_profile(self):
        if getattr(self, "_optical_modifiers", None):
            return True
        if getattr(self, "_optical_water_solver", "slab") == "native":
            return False
        return (
            getattr(self, "_optical_profile_enabled", False) or self._has_smooth_water()
        )

    def _has_smooth_water(self):
        """Whether the crystal has a liquid interface of nonzero optical width."""
        for component in self.uc_surface_list:
            water = (
                component
                if isinstance(component, WaterModel)
                else getattr(component, "water", None)
            )
            if (
                water is not None
                and water.optical_reference != "sharp"
                and water.basis[2]
            ):
                return True
        return False

    def _uses_fitted_optical_stack(self):
        """Whether a calculation needs film inventories or multiple optical states."""
        return (
            bool(getattr(self, "_optical_modifiers", None)) or self._has_inc_domains()
            or self._has_terrace_water()
        )

    def _has_terrace_water(self):
        """Resolve finite terraces before sampling their individual liquid columns."""
        return any(
            isinstance(getattr(c, "boundary", None), FiniteFilmBoundary)
            for c in self.uc_surface_list
        ) and any(
            isinstance(c, WaterModel) or getattr(c, "water", None) is not None
            for c in self.uc_surface_list
        )

    def _live_optical_profile(self):
        from .CTRopticalfit import CrystalOpticalProfile

        state = self.dwba
        if getattr(state, "_profile_view", None) is None:
            state._profile_view = CrystalOpticalProfile(self)
        return state._profile_view

    def optical_profile(self):
        """Return the combined homogeneous optical profile of this crystal.

        Crystal surface weights are applied directly to ``delta`` and ``beta``.
        Smooth water uses the configured propagation reference. Without water,
        one vacuum row is appended one top-layer spacing above the highest atomic
        layer.

        Bounded surfaces return samples of their averaged material on the
        all-state grid. Use :meth:`stratified_optical_profile` for its explicit
        interfaces; these must not be inferred from sample-center midpoints.

        :returns:
            C-contiguous ``(N, 3)`` array with columns ``z`` in Angstrom,
            ``delta``, and ``beta``.
        :rtype: numpy.ndarray
        :raises NotImplementedError:
            If a component does not expose an atomistic optical profile.
        """
        if (self._uses_optical_profile() or self._has_smooth_water()
                or self._has_terrace_water()):
            return self.stratified_optical_profile().values.copy()
        if self._has_height_boundary():
            return self.dwba._atomic_model_snapshot()[2].values.copy()
        if self.enable_uc_stacking or self._stack_policy is not None:
            self.apply_stacking()
        # Even fully registered layers need their areal inventory normalized
        # to the assembled midpoint widths at a film/substrate interface.
        # Keep the array-only path for external optical components.
        solids = [c for c in self.uc_surface_list if not isinstance(c, WaterModel)]
        shared_grid = (bool(solids) or len(self.uc_bulk.layers) > 1) and all(
            isinstance(c, (UnitCell, Film, EpitaxyInterface, RoughSurface,
                           _FrozenMaterial, SublatticeFilm)) for c in solids)
        profiles = [] if shared_grid else [self.uc_bulk.optical_profile_asbulk()]
        water_components = []
        for component, weight in zip(self.uc_surface_list, self.weights):
            if not hasattr(component, "optical_profile"):
                raise NotImplementedError(
                    f"{type(component).__name__} has no atomistic optical profile."
                )
            if isinstance(component, WaterModel):
                water_components.append((component, weight))
            else:
                if not shared_grid:
                    profile = component.optical_profile().copy()
                    profile[:, 1:] *= weight
                    profiles.append(profile)
                if (
                    isinstance(component, RoughSurface)
                    and component.water is not None
                ):
                    water_components.append((component._sync_water(), weight))
        if shared_grid:
            # Preserve the common slab grid and its physical ambient boundary.
            raw = self.dwba._atomic_model_snapshot(
                raw_structure=True, already_stacked=True)
            structural_profile = raw[:-1]
            dz = raw[-1, 0] - raw[-2, 0]
        else:
            structural_profile = combine_profiles(*profiles)
            dz = top_layer_spacing(structural_profile)
        if not water_components:
            vacuum = np.array(
                [[structural_profile[-1, 0] + dz, 0.0, 0.0]], dtype=np.float64
            )
            return np.ascontiguousarray(
                np.concatenate((structural_profile, vacuum), axis=0)
            )
        water_profiles = []
        z_origin = structural_profile[-1, 0]
        for component, weight in water_components:
            profile = component.optical_profile(
                z_step=dz, z_origin=z_origin
            ).copy()
            profile[:, 1:] *= weight
            water_profiles.append(profile)
        return add_structural_to_sampled_profile(
            structural_profile, *water_profiles
        )

    def simplified_optical_profile(
        self, delta_tolerance=1e-9, beta_tolerance=None
    ):
        """Return a thickness-conserving simplified optical profile.

        :param float delta_tolerance:
            Maximum delta range within a merged finite layer.
        :param float beta_tolerance:
            Maximum beta range within a merged finite layer. Defaults to the
            delta tolerance.
        :returns:
            Simplified ``(N, 3)`` optical profile.
        :rtype: numpy.ndarray
        """
        if self._uses_optical_profile() or self._has_height_boundary():
            return self.stratified_optical_profile(
                delta_tolerance, beta_tolerance).values
        return simplify_profile(
            self.optical_profile(), delta_tolerance, beta_tolerance
        )

    def stratified_optical_profile(
        self, delta_tolerance=1e-9, beta_tolerance=None
    ):
        """Return optical media and their physical interface positions.

        At the default tolerances this returns the DWBA optical reference.
        A continuous water model also carries its native interface convention.
        After configuring optical edits, the crystal's slab widths control
        the solver grid. Profile z coordinates are centers of media. Interfaces
        are centered between adjacent samples before optional simplification;
        merged media retain those original outer boundaries.

        :param float delta_tolerance:
            Maximum delta range within a merged finite layer. Pass ``None``
            to retain every sampled medium.
        :param float beta_tolerance:
            Maximum beta range within a merged finite layer. Defaults to the
            delta tolerance when simplification is requested.
        :returns:
            Layer-center optical constants and substrate-to-ambient edges.
        :rtype: CTRoptics.StratifiedProfile
        """
        if self._uses_fitted_optical_stack():
            return self._live_optical_profile().stratified_optical_profile()
        if self._uses_optical_profile() or self._has_smooth_water():
            return self._live_optical_profile()._native_reference()
        if delta_tolerance == 1e-9 and beta_tolerance in (None, 1e-9):
            if not self.uc_surface_list and len(self.uc_bulk.layers) == 1:
                return homogeneous_bulk_profile(self.uc_bulk)
            return self._live_optical_profile()._native_reference()
        if self._has_height_boundary():
            from .CTRoptics import _stratify_at_boundaries
            profile = self.dwba._atomic_model_snapshot()[2]
            return _stratify_at_boundaries(
                profile.values, profile.boundaries, delta_tolerance, beta_tolerance,
                periodic_layers=profile.periodic_layers)
        if len(self.uc_bulk.layers) > 1:
            return self.dwba._atomic_model_snapshot(
                tolerances=(delta_tolerance, beta_tolerance))[2]
        return stratify_profile(
            self.optical_profile(), delta_tolerance, beta_tolerance
        )

    def _optical_reference_profile(
        self, delta_tolerance=1e-9, beta_tolerance=None
    ):
        return self.stratified_optical_profile(
            delta_tolerance, beta_tolerance
        )

    def wavefield(
        self,
        alpha,
        polarization="s",
        delta_tolerance=1e-9,
        beta_tolerance=None,
    ):
        """Return the unperturbed layered electric field.

        The field follows the Renaud convention with downward and upward
        amplitudes ``A_plus`` and ``A_minus``. Slabs are ordered from the
        incident medium towards the substrate.

        :param float or numpy.ndarray alpha:
            Glancing incidence angle or angle array in radians inside the
            incident medium. For arrays, wavefield quantities have the layer
            axis first followed by the original angle-array shape.
        :param str polarization:
            ``"s"`` or ``"p"``.
        :param float delta_tolerance:
            Maximum delta range used to simplify adjacent layers. Pass
            ``None`` to disable simplification.
        :param float beta_tolerance:
            Optional beta simplification tolerance. Defaults to the delta
            tolerance when simplification is requested.
        :returns:
            Layer amplitudes and normal wavevectors, or a continuous field
            with a depth sampler for a native numerical water reference. Use
            :func:`CTRoptics.sample_electric_field` to sample ``E(z)``.
        :rtype: CTRoptics.LayeredElectricField
        """
        profile = self._optical_reference_profile(
            delta_tolerance, beta_tolerance
        )._for_polarization(polarization)
        if profile.continuous is not None:
            return profile.continuous.solve(alpha, polarization)
        return solve_electric_field(
            profile.values,
            self.uc_bulk._E,
            alpha,
            polarization,
            boundaries=profile.boundaries,
            periodic_layers=profile.periodic_layers,
        )

    def specular_reflectivity(
        self,
        alpha,
        polarization="s",
        delta_tolerance=1e-9,
        beta_tolerance=None,
    ):
        """Return scalar optical specular reflectivity.

        :param float or numpy.ndarray alpha:
            Glancing incidence angle or angles in radians inside the incident
            medium.
        :param str polarization:
            ``"s"``, ``"p"``, or ``"unpolarized"``. Unpolarized intensity
            is the equal incoherent average of s and p reflectivity.
        :param float delta_tolerance:
            Maximum delta range used to simplify adjacent layers. Pass
            ``None`` to disable simplification.
        :param float beta_tolerance:
            Optional beta simplification tolerance. Defaults to the delta
            tolerance when simplification is requested.
        :returns:
            Reflectivity with the same scalar/array shape as ``alpha``.
        :rtype: float or numpy.ndarray
        """
        if self._uses_fitted_optical_stack():
            return self._live_optical_profile()._evaluator().reflectivity(
                alpha, polarization)
        if polarization not in {"s", "p", "unpolarized"}:
            raise ValueError(
                "polarization must be 's', 'p', or 'unpolarized'."
            )
        alpha_array = np.asarray(alpha, dtype=np.float64)
        scalar = alpha_array.ndim == 0
        angles = np.atleast_1d(alpha_array).ravel()
        profile = self._optical_reference_profile(
            delta_tolerance, beta_tolerance
        )

        def reflectivity(pol):
            reflection = profile.reflection_amplitude(self.uc_bulk._E, angles, pol)
            return np.abs(reflection) ** 2

        if polarization == "unpolarized":
            result = 0.5 * (reflectivity("s") + reflectivity("p"))
        else:
            result = reflectivity(polarization)
        if scalar:
            return float(result[0])
        return result.reshape(alpha_array.shape)

    def toRODStr(self):
        if any(isinstance(c, SublatticeFilm) for c in self.uc_surface_list):
            raise NotImplementedError(
                'ROD text cannot represent parallel sublattice films')
        if self._has_inc_domains():
            raise ValueError("ROD text cannot represent incoherent domain ensembles")
        if self._has_height_boundary():
            self._surface_state_plan()._snapshot()
        s = f"E = {self.uc_bulk._E * 1e-3:.5f} keV\n"
        for i, w, uc in zip(self.uc_stacking, self.weights, self.uc_surface_list):
            s += f"# {uc.__class__.__name__} {uc.name}\n"
            s += f"{i:04d} {w:.5f}\n"
            s += uc.toRODStr() + "\n"

        s += "# UnitCell bulk\n" + self.uc_bulk.toRODStr()
        return s

    def toStr(self, showErrors=True):
        """Serialize the complete crystal model as plain text.

        :param bool showErrors:
            Include propagated component, atom, and weight errors.
        :returns:
            Plain-text crystal representation.
        :rtype: str
        """
        return self._model_to_str(showErrors)

    def _model_version(self):
        if any(isinstance(owner, SublatticeFilm)
               or isinstance(owner, UnitCell) and getattr(owner, '_sublattices', None)
               for _, owner in _walk_sources(self)):
            return 3
        return 2 if self._has_fixed_films() else 1

    def _model_to_str(self, showErrors=True, wrapper_config=None):
        self._domain_plan()
        version = self._model_version()
        s = f"E = {_model_number(self.uc_bulk._E / 1000.0, 5)} keV\n"
        reference = (
            None
            if self.reference_uc is self.uc_bulk
            else [
                self.reference_uc.a.tolist(),
                np.rad2deg(self.reference_uc.alpha).tolist(),
            ]
        )
        metadata = {
            "version": version,
            "attenuation": float(self.atten),
            "reference": reference,
            "rotation": self.reference_rotation.tolist(),
            "wrapper": wrapper_config,
            "occupancies": [[list(k), p] for k, p in self._inc_table.items()],
        }
        modifiers = getattr(self, "_optical_modifiers", {})
        size = getattr(self, "_optical_slab_size", None)
        solver = getattr(self, "_optical_water_solver", "slab")
        overrides = {name: getattr(self, "_optical_" + name)
                     for name in ("slice_width", "water_slice_width")
                     if hasattr(self, "_optical_" + name)}
        enabled = getattr(self, "_optical_profile_enabled", False)
        if enabled or modifiers or overrides or solver != "slab" or size is not None:
            from ._CTRoptical_modifiers import _modifier_to_config

            metadata["optical_profile"] = {
                "enabled": enabled,
                **({"slab_size": size} if size is not None else {}),
                "water_solver": solver,
                **overrides,
                "modifiers": [_modifier_to_config(mod) for mod in modifiers.values()],
            }
            if binding := getattr(self, "_optical_water_attachment", None):
                metadata["optical_profile"]["water_attachment"] = binding
        s += "// CTRModel " + json.dumps(metadata, default=_json_default) + "\n"
        if self._stack_policy is not None or version >= 2:
            self.apply_stacking()
        if self._stack_policy is not None:
            s += "// StackPolicy " + json.dumps(self._stack_policy) + "\n"
        for i, (no, w, uc) in enumerate(
            zip(self.uc_stacking, self.weights, self.uc_surface_list)
        ):
            s += f"# {uc.__class__.__name__} {uc.name}\n"
            if showErrors and self.werrors is not None:
                error = _model_number(self.werrors[i], 5)
                s += f"{no:04d} occupancy = {_model_number(w, 5)} +- {error}\n"
            else:
                s += f"{no:04d} occupancy = {_model_number(w, 5)}\n"
            rows = self._inc_placements.get(uc.name)
            if rows:
                for matrix, prob, name in zip(
                    rows.incoherentDomainMatrix,
                    rows.incoherentDomainOccupancy,
                    rows.incoherentDomainId,
                ):
                    s += _domain_line(
                        "IncoherentComponent", matrix, prob, name, pivot=rows.pivot
                    )
            if version >= 2 and isinstance(uc, Film):
                s += uc.toStr(showErrors=showErrors, model_version=2) + "\n"
            elif version == 3 and isinstance(uc, EpitaxyInterface):
                support = '// InterfaceSupportV1 ' + json.dumps({
                    'explicit_profile': uc.profile is not None,
                    'sigma_calc': uc.sigma_calc,
                    'fixed_ucs': uc.fixed_ucs}) + '\n'
                groups = [c for c in self.uc_surface_list
                          if isinstance(c, SublatticeFilm) and c.unitcell is uc.uc_top]
                if groups:
                    body = uc.toStr(showErrors=showErrors).split('\nTopUnitCell ', 1)[0]
                    s += support + body + '\nTopUnitCellRef ' + json.dumps(
                        [groups[0].name, 'unitcell']) + '\n'
                    if uc.uc_bottom is self.uc_bulk:
                        s += 'BottomUnitCellRef ["bulk"]\n\n'
                    else:
                        lower = [c for c in self.uc_surface_list if isinstance(c, Film)
                                 and c.unitcell is uc.uc_bottom]
                        if lower:
                            s += 'BottomUnitCellRef ' + json.dumps(
                                [lower[0].name, 'unitcell']) + '\n\n'
                        else:
                            s += 'BottomUnitCell ' + uc.uc_bottom.name + '\n'
                            s += uc.uc_bottom.toStr(showErrors) + '\n'
                else:
                    s += support + uc.toStr(showErrors=showErrors) + '\n'
            else:
                s += uc.toStr(showErrors=showErrors) + "\n"

        s += "# UnitCell bulk\n" + self.uc_bulk.toStr(showErrors=showErrors)
        return s

    @staticmethod
    def fromStr(string, atten=None, *, forward_model=False):
        """Read a crystal or restore its recorded wrapper with forward_model=True."""
        records = [
            line[len("// CTRModel ") :]
            for line in string.splitlines()
            if line.startswith("// CTRModel ")
        ]
        if len(records) > 1:
            raise ValueError("Duplicate CTR model metadata")
        metadata = json.loads(records[0], object_hook=_json_object) if records else {}
        version = metadata.get("version") if records else 1
        if type(version) is not int or version not in (1, 2, 3):
            raise ValueError("Unsupported CTR model version")
        if atten is None:
            atten = metadata.get("attenuation", 0.01)
        if "Incoherent" in string:
            seq = count()
            string = _name_domain_lines(string, lambda: f"xtal_domain_{next(seq)}")
        placements = []
        policies = [line.strip()[len("// StackPolicy"):].strip()
                    for line in string.splitlines()
                    if line.strip().startswith("// StackPolicy")]
        if len(policies) > 1:
            raise StackValidationError("Duplicate stack policy metadata")
        policy = None
        if policies:
            try:
                policy = SXRDCrystal._parse_stack_policy(json.loads(policies[0]))
            except (TypeError, ValueError) as exc:
                raise StackValidationError(
                    f"Invalid stack policy metadata: {exc}") from exc
        weights = []
        werrors = []
        uc_suface = []
        uc_stacking = []
        deferred_interfaces = []

        def restore_interface_support(uc, body):
            settings = [line[len('// InterfaceSupportV1 '):]
                        for line in body.splitlines()
                        if line.startswith('// InterfaceSupportV1 ')]
            if len(settings) > 1:
                raise ValueError('Duplicate interface support metadata')
            if settings:
                if version != 3:
                    raise ValueError('Interface support metadata requires model v3')
                state = json.loads(settings[0])
                if (set(state) != {'explicit_profile', 'sigma_calc', 'fixed_ucs'}
                        or type(state['explicit_profile']) is not bool
                        or not np.isfinite(state['sigma_calc'])
                        or state['sigma_calc'] <= 0):
                    raise ValueError('Invalid interface support metadata')
                if not state['explicit_profile']:
                    uc.profile = None
                uc.sigma_calc = state['sigma_calc']
                uc.fixed_ucs = state['fixed_ucs']
            return uc

        strio = util.StringIO(string)
        Estr = next_skip_comment(strio).split("=")[1].split("keV")[0]
        E = float(Estr) * 1e3
        string = strio.read()
        errors = False
        splstring = re.split(r"(?m)^[ \t]*#[ \t]*", string)
        unitCells = splstring[1:]

        for ucstr in unitCells[:-1]:
            strio = util.StringIO(ucstr)
            line1 = next_skip_comment(strio)
            classname, name = line1.split(maxsplit=1)
            name = name.strip()
            body = strio.read().splitlines()
            placement_rows = [
                _parse_domain_line(line)
                for line in body
                if _domain_keyword(line) == "IncoherentComponent"
            ]
            if placement_rows:
                placements.append((name, placement_rows))
                body = [
                    line
                    for line in body
                    if _domain_keyword(line) != "IncoherentComponent"
                ]
            strio = util.StringIO("\n".join(body))
            line2 = next_skip_comment(strio).split()
            uc_stacking.append(int(line2[0]))
            if "+-" in line2:
                errors = True
                weights.append(float(line2[line2.index("+-") - 1]))
                werrors.append(float(line2[line2.index("+-") + 1]))
            elif "=" in line2:
                weights.append(float(line2[line2.index("=") + 1]))
                werrors.append(float("nan"))
            else:
                weights.append(float(line2[1]))
                werrors.append(float("nan"))
            if classname == "UnitCell":
                uc = UnitCell.fromStr(strio.read())
            elif classname == "WaterModel":
                uc = WaterModel.fromStr(strio.read())
            elif classname == "EpitaxyInterface":
                interface_text = strio.read()
                if re.search(r'(?m)^(Top|Bottom)UnitCellRef ', interface_text):
                    if version != 3:
                        raise ValueError('UnitCell references require CTR model v3')
                    deferred_interfaces.append((len(uc_suface), name, interface_text))
                    uc = None
                else:
                    uc = restore_interface_support(
                        EpitaxyInterface.fromStr(interface_text), interface_text)
            elif classname == "Film":
                uc = Film.fromStr(strio.read(),
                                  model_version=2 if version == 3 else version)
            elif classname == "SublatticeFilm":
                if version != 3:
                    raise ValueError('SublatticeFilm requires CTR model v3')
                uc = SublatticeFilm.fromStr(strio.read())
            elif classname == "PoissonSurface":
                uc = PoissonSurface.fromStr(strio.read())
            elif classname == "SkellamSurface":
                uc = SkellamSurface.fromStr(strio.read())
            else:
                raise NotImplementedError(f"class name not understood: {classname}")
            if uc is not None:
                uc.name = name
                uc.setEnergy(E)
            uc_suface.append(uc)
        bulkstrio = util.StringIO(unitCells[-1])
        next_skip_comment(bulkstrio)
        uc_bulk = UnitCell.fromStr(bulkstrio.read())
        uc_bulk.setEnergy(E)
        for index, name, body in deferred_interfaces:
            targets = {'bulk': uc_bulk,
                       **{c.name: c for c in uc_suface if c is not None}}
            bound = {}

            def resolve(match):
                role, raw_path = match.groups()
                path = json.loads(raw_path)
                if (not isinstance(path, list) or not path
                        or any(not isinstance(key, str) for key in path)):
                    raise ValueError('Invalid UnitCell reference path')
                try:
                    cell = targets[path[0]]
                    for key in path[1:]:
                        cell = cell[key]
                except (KeyError, ValueError, TypeError) as exc:
                    raise ValueError(f'Unresolved UnitCell reference {path}') from exc
                if not isinstance(cell, UnitCell):
                    raise ValueError('Interface reference must resolve to a UnitCell')
                bound[role] = cell
                return role + 'UnitCell ' + cell.name + '\n' + cell.toStr()

            expanded = re.sub(r'(?m)^(Top|Bottom)UnitCellRef (.+)$', resolve, body)
            uc = restore_interface_support(EpitaxyInterface.fromStr(expanded), expanded)
            uc.set_ucs(bound.get('Top', uc.uc_top), bound.get('Bottom', uc.uc_bottom))
            uc.name = name
            uc.setEnergy(E)
            uc_suface[index] = uc
        uc_stacking = np.array(uc_stacking)
        xtal = SXRDCrystal(uc_bulk, *uc_suface, atten=atten, stacking=uc_stacking)
        xtal.weights = np.array(weights)
        xtal.weights_0 = np.copy(weights)
        xtal.werrors = np.array(werrors) if errors else None
        xtal._stack_policy = policy
        ref = metadata.get("reference")
        if records:
            xtal.setGlobalReferenceUnitCell(
                uc_bulk if ref is None else UnitCell(*ref), metadata["rotation"]
            )
        for target, rows in placements:
            mats, probs, names, _, pivots = zip(*rows)
            if any(not np.array_equal(p, pivots[0]) for p in pivots):
                raise ValueError(
                    "All placement rows on one component require the same pivot"
                )
            xtal.set_component_inc_domains(
                target, mats, probs, names=names, pivot_ref_frac=pivots[0]
            )
        if metadata.get("occupancies"):
            entries = metadata["occupancies"]
            table = {tuple(key): value for key, value in entries}
            if len(table) != len(entries):
                raise ValueError("Duplicate persisted crystal population")
            xtal.set_inc_domain_occupancies(table)
        xtal._domain_plan()
        if version == 2 and not xtal._film_terminations():
            raise ValueError("Missing fixed Film termination in v2 model")
        if policy is not None or version >= 2:
            xtal.apply_stacking()
        if xtal._has_height_boundary():
            plan = xtal._surface_state_plan()
            if any(isinstance(c, SublatticeFilm) for c in xtal.uc_surface_list):
                plan._average()
            else:
                plan._snapshot()
        if "optical_profile" in metadata:
            from ._CTRoptical_modifiers import _modifier_from_config

            optical = metadata["optical_profile"]
            profile = xtal.dwba.profile
            if "slab_size" in optical:
                profile.slab_size = optical["slab_size"]
            for key in ("slice_width", "water_slice_width"):
                if key in optical:
                    setattr(profile, key, optical[key])
            profile.water_solver = optical.get("water_solver", "slab")
            if not isinstance(optical["enabled"], bool):
                raise ValueError("Optical profile activation must be true or false")
            xtal._optical_profile_enabled = optical["enabled"]
            xtal._optical_modifiers = {}
            for entry in optical["modifiers"]:
                mod = _modifier_from_config(entry)
                if not isinstance(mod.name, str) or not mod.name.strip():
                    raise ValueError("Optical modifiers need a nonempty name")
                if mod.name in xtal._optical_modifiers:
                    raise ValueError(f"Duplicate optical modifier {mod.name!r}")
                xtal._optical_modifiers[mod.name] = mod
            from ._CTRoptical_stack import _links

            binding = optical.get("water_attachment")
            _links(xtal._optical_modifiers.values(), binding)
            if binding is not None:
                xtal._optical_water_attachment = binding
        if forward_model and metadata.get("wrapper") is not None:
            from .CTRincoherent import create_incoherent_model_from_config

            return create_incoherent_model_from_config(xtal, metadata["wrapper"])
        return xtal

    def __getitem__(self, uc_name_or_index):
        if isinstance(uc_name_or_index, tuple):
            if not uc_name_or_index:
                raise KeyError('Empty component path')
            current = self[uc_name_or_index[0]]
            for key in uc_name_or_index[1:]:
                current = current[key]
            return current
        if isinstance(uc_name_or_index, int):
            if uc_name_or_index == -1:
                return self.uc_bulk
            return self.uc_surface_list[uc_name_or_index]
        elif isinstance(uc_name_or_index, str):
            if uc_name_or_index == "bulk":
                return self.uc_bulk
            namelist = [uc.name for uc in self.uc_surface_list]
            idx = namelist.index(uc_name_or_index)
            return self.uc_surface_list[idx]
        else:
            raise ValueError(f"must be str or int, not {type(uc_name_or_index)}")

    def getUcIndex(self, uc_name_or_index):
        if isinstance(uc_name_or_index, int | np.integer):
            return int(uc_name_or_index)
        elif isinstance(uc_name_or_index, str):
            if uc_name_or_index == "bulk":
                return -1
            namelist = [uc.name for uc in self.uc_surface_list]
            idx = namelist.index(uc_name_or_index)
            return idx
        else:
            raise ValueError(f"must be str or int, not {type(uc_name_or_index)}")

    def plot3d(
        self,
        ucx=2,
        ucy=2,
        ucz=-3,
        dwon=False,
        occuon=False,
        figure=None,
        translate=np.array([0.0, 0.0, 0.0]),
        backend="auto",
        radius_scale=1.0,
        **keyargs,
    ):
        """Plot the bulk and surface unit cells in one 3D viewer.

        Coordinates and radii passed to either backend are in Angstrom.
        Assign the result or terminate an incremental call with a semicolon to
        prevent Jupyter from also rendering the returned view as a new output.

        :param int ucx: Number of cells along the first lattice direction.
        :param int ucy: Number of cells along the second lattice direction.
        :param int ucz: Number of bulk cells along the third lattice direction.
        :param bool dwon:
            Sample atom positions using the stored Debye-Waller disorder.
        :param bool occuon:
            Randomly omit atoms according to their occupancies.
        :param figure:
            Existing Mayavi figure or py3Dmol view to extend.
        :param numpy.ndarray translate:
            Fractional translation retained for API compatibility.
        :param str backend:
            ``"auto"``, ``"mayavi"``, or ``"py3dmol"``.
        :param float radius_scale:
            Positive dimensionless multiplier applied to covalent radii.
        :returns: The selected backend's shared figure or view.
        """
        keyargs["_defer_update"] = True

        for mat in self.uc_bulk.coherentDomainMatrix:
            figure = self.uc_bulk.plot3d(
                ucx,
                ucy,
                ucz,
                dwon,
                occuon,
                figure,
                mat,
                backend=backend,
                radius_scale=radius_scale,
                **keyargs,
            )

        for uc in self.uc_surface_list:
            for mat in uc.coherentDomainMatrix:
                figure = uc.plot3d(
                    ucx,
                    ucy,
                    1,
                    dwon,
                    occuon,
                    figure,
                    mat,
                    backend=backend,
                    radius_scale=radius_scale,
                    **keyargs,
                )

        if getattr(figure, "_orgui_plot3d_backend", None) == "py3dmol":
            figure.zoomTo()
            if getattr(figure, "uniqueid", None) is not None:
                figure.update()
        return figure

    def getUcNames(self):
        return [uc.name for uc in self.uc_surface_list] + ["bulk"]

    def _ipython_key_completions_(self):
        return self.getUcNames()

    def toFile(self, filename, *, fit_settings=False):
        """Write a crystal in .xtal/.xpr format and optionally its fit companion."""
        return self._model_to_file(filename, fit_settings=fit_settings)

    def _model_to_file(self, filename, *, fit_settings, wrapper=None, optimizer=None):
        import shutil

        path = Path(filename)
        ext = path.suffix.lower()
        if ext not in (".xtal", ".xpr"):
            raise ValueError("CTR model filename must end in .xtal or .xpr")
        config = wrapper.to_config() if wrapper is not None else None
        text = self._model_to_str(ext == ".xpr", config)
        version = self._model_version()
        companion = path.with_suffix(".h5")
        if version >= 2 or optimizer is not None:
            sibling = path.with_suffix(".xtal" if ext == ".xpr" else ".xpr")
            if sibling.exists() and (fit_settings or companion.exists()):
                raise ValueError("Use distinct basenames for separate fit companions")
        if version >= 2:
            if path.exists() and self.fromFile(path)._model_version() != version:
                raise ValueError("Save the converted model under a new basename")
            if companion.exists() and not fit_settings:
                raise ValueError("Use fit_settings=True or a new basename to avoid "
                                 "leaving a stale fit companion")
        with tempfile.TemporaryDirectory(dir=path.parent) as directory:
            staged = Path(directory) / path.name
            staged.write_bytes(text.encode("utf-8"))
            staged_fit = staged.with_suffix(".h5")
            if fit_settings:
                import h5py

                state = self if wrapper is None else wrapper
                payload = json.dumps(state.parametersToDict(), default=_json_default)
                digest = hashlib.sha256(text.encode("utf-8")).hexdigest()
                if companion.exists():
                    shutil.copyfile(companion, staged_fit)
                with h5py.File(staged_fit, "a") as h5:
                    if "ctr_model_fit" in h5:
                        old = h5["ctr_model_fit"].attrs.get("version")
                        if old != version and (version >= 2 or old >= 2):
                            raise ValueError("Use a new basename for a different "
                                             "CTR fit companion version")
                        del h5["ctr_model_fit"]
                    group = h5.create_group("ctr_model_fit")
                    group.attrs["version"] = version
                    if version >= 2:
                        group.attrs["model_version"] = version
                    group.attrs["sha256"] = digest
                    if getattr(self, "source", None):
                        # Relative to the companion: portable across drives.
                        group.attrs["source"] = json.dumps(
                            _portable_source(self.source, path.parent))
                    group.create_dataset(
                        "parameters", data=payload, dtype=h5py.string_dtype("utf-8")
                    )
                    # A model-only overwrite supersedes the old optimizer too.
                    if "ctr_optimizer" in h5:
                        del h5["ctr_optimizer"]
                    if optimizer is not None:
                        settings = h5.create_group("ctr_optimizer")
                        settings.attrs["version"] = 1
                        settings.create_dataset(
                            "settings",
                            data=json.dumps(optimizer, default=_json_default),
                            dtype=h5py.string_dtype("utf-8"),
                        )
            if version >= 2:
                restored = self.fromFile(staged, fit_settings=fit_settings,
                                         forward_model=wrapper is not None)
                other = getattr(restored, "coherent_model", restored)
                if version == 2:
                    self._verify_endpoint_snapshot(other)
                elif self._model_to_str(False) != other._model_to_str(False):
                    raise ValueError('Saved sublattice model changed on reload')
            # A failed second replace must not strand the original text
            # with a different fit. A crash is detected by the digest on load.
            backup = Path(directory) / "previous.h5"
            if fit_settings:
                if companion.exists():
                    shutil.copyfile(companion, backup)
                os.replace(staged_fit, companion)
            try:
                os.replace(staged, path)
            except OSError:
                if fit_settings:
                    if backup.exists():
                        os.replace(backup, companion)
                    else:
                        companion.unlink()
                raise

    def _verify_endpoint_snapshot(self, other):
        if (self._film_terminations() != other._film_terminations()
                or not np.allclose(self.weights, other.weights,
                                   rtol=1e-13, atol=1e-14)):
            raise ValueError("Saved Film termination or weights changed on reload")
        for (path, source), (key, loaded) in zip(
                _walk_sources(self), _walk_sources(other), strict=True):
            if path != key or not np.allclose(
                    source.basis, loaded.basis, rtol=1e-13, atol=1e-14, equal_nan=True):
                raise ValueError(f"Saved fit does not reproduce {path} on reload")

    def toRODFile(self, filename):
        """Write a crystal in the coherent ROD format."""
        text = self.toRODStr()
        with open(filename, "w") as f:
            f.write(text)

    @staticmethod
    def fromFile(filename, *, forward_model=False, fit_settings=None):
        """Read a model or basename and optionally restore its wrapper and fit.

        The crystal's ``source`` records the text path and SHA-256 digests of
        the input files read. A subsequent fit companion records this source
        with the path relative to the companion (file name and digests only
        when no relative path exists).
        """
        return SXRDCrystal._model_from_file(
            filename, forward_model=forward_model, fit_settings=fit_settings
        )

    @staticmethod
    def _model_from_file(filename, *, forward_model, fit_settings, optimizer=None):
        path = Path(filename)
        basename = not path.suffix
        if basename:
            for ext in (".xpr", ".xtal"):
                candidate = path.with_suffix(ext)
                if candidate.is_file():
                    path = candidate
                    break
            else:
                raise FileNotFoundError(f"No .xpr or .xtal model for {filename}")
        raw = path.read_bytes()
        try:
            text = raw.decode("utf-8-sig")
        except UnicodeDecodeError:
            import locale

            text = raw.decode(locale.getpreferredencoding(False))
        # Preserve read_text's universal newlines for the model/fit digest.
        text = text.replace("\r\n", "\n").replace("\r", "\n")
        model = SXRDCrystal.fromStr(text, forward_model=forward_model)
        crystal = getattr(model, "coherent_model", model)
        crystal.name = path.name
        crystal.source = {"path": str(path.resolve()),
                          "sha256": hashlib.sha256(raw).hexdigest()}
        version = crystal._model_version()
        companion = path.with_suffix(".h5")
        if fit_settings is False or (
            fit_settings is None and (not basename or not companion.exists())
        ):
            return model
        try:
            import h5py

            before = companion.stat()
            with h5py.File(companion, "r") as h5:
                if optimizer is not None:
                    if ("ctr_optimizer" not in h5 or "ctr_model_fit" not in h5
                            or h5["ctr_optimizer"].attrs.get("version") != 1):
                        raise ValueError(
                            "Missing or unsupported CTR optimizer settings"
                        )
                    payload = h5["ctr_optimizer/settings"].asstr()[()]
                    optimizer.update(json.loads(payload, object_hook=_json_object))
                if "ctr_model_fit" in h5:
                    group = h5["ctr_model_fit"]
                    digest = hashlib.sha256(text.encode("utf-8")).hexdigest()
                    if (group.attrs.get("version") != version
                            or group.attrs.get("sha256") != digest
                            or version >= 2
                            and group.attrs.get("model_version") != version):
                        raise ValueError(
                            f"Stale or unsupported CTR fit companion: {companion}"
                        )
                    state = json.loads(
                        group["parameters"].asstr()[()], object_hook=_json_object
                    )
                elif version >= 2:
                    raise ValueError("Missing versioned CTR fit companion group")
                else:
                    from silx.io import dictdump

                    state = dictdump.h5todict(str(companion))
            crystal.source["companion_sha256"] = _file_sha256(companion, before)
            if model is crystal:
                crystal.parametersFromDict(state.get("coherent", state))
            elif "coherent" in state:
                model.parametersFromDict(state)
            else:
                crystal.parametersFromDict(state)
        except Exception as exc:
            if (
                version >= 2 or fit_settings is not None
                or isinstance(exc, ValueError)
                and "Stale or unsupported" in str(exc)
            ):
                raise
            warnings.warn(f"Fit settings for {path.name} could not be loaded: {exc}")
        return model

    def __repr__(self):
        return self.toStr()
