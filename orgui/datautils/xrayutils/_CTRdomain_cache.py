"""Request-local coherent amplitudes for selected component occurrences."""

from collections.abc import Callable, Hashable
from typing import Protocol, TypeVar

import numpy as np

from ._CTRdomains import DomainEvent, _walk_sources


T = TypeVar("T")


class DomainContext:
    """One placed owner's evaluation at transformed reference HKL in r.l.u."""

    def __init__(self, coordinates, domain_id, cache=None, scope=()):
        self._coordinates = tuple(coordinates)
        self._domain_id = domain_id
        self._cache = cache
        self._scope = scope

    @property
    def coordinates(self):
        """Return the three evaluated reference reciprocal coordinates in r.l.u."""
        return self._coordinates

    @property
    def domain_id(self) -> str | None:
        """Return the scalar alternative selected on this owner, if any."""
        return self._domain_id

    @property
    def cache_domains(self) -> bool:
        """Return whether this request permits amplitude reuse."""
        return self._cache is not None

    def memoize(self, key: Hashable, compute: Callable[[], T]) -> T:
        """Reuse work within this owner, incoming stack, coordinates and bulk mode.

        Include any selected local state on which the computed value depends
        in ``key``. A failed computation never populates the cache.
        """
        if self._cache is None:
            return compute()
        entry = ("provider", self._scope, key)
        if entry not in self._cache:
            self._cache[entry] = compute()
        return self._cache[entry]


class DomainAmplitudeProvider(Protocol):
    """Optional coherent shortcut on an already placed, selected owner."""

    def amplitude_for_state(
        self, context: DomainContext, domain_id: str, *,
        bulk_attenuation: float | None = None,
    ) -> np.ndarray:
        """Return electrons per component lateral cell at the context coordinates.

        Include the selected motif scale. A numeric attenuation, including
        zero, requests a semi-infinite bulk amplitude.
        """
        ...


def _array_key(value):
    array = np.asarray(value)
    return array.shape, array.dtype.str, array.tobytes()


class _OccurrenceAmplitudes:
    """One selected realization, sharing a dictionary across one F2 request."""

    def __init__(self, source, selection, cache, trace):
        self._cache = cache
        self._selection = selection
        self._trace = trace
        self._local = {}
        self._children = {}
        self._incoming = {}
        selected = set(selection)
        affected = {}
        for path, owner in _walk_sources(source):
            matches = selected.intersection(getattr(owner, "incoherentDomainId", ()))
            if not matches:
                continue
            state, = matches
            if len(path) == 1:
                self._local[path[0]] = state
            else:
                self._children.setdefault(path[0], []).append((path[1:], state))
            effect = (owner.domain_effect(state) if hasattr(owner, "domain_effect")
                      else "unknown")
            if effect not in {"stack", "amplitude", "unknown"}:
                raise ValueError(f"Unknown domain effect {effect!r} at {path!r}")
            if effect != "amplitude":
                affected.setdefault(path[0], []).append((path, state))

        # A changed lower material or registry can matter at the same height.
        # Use stack order (including same-level siblings); the component array
        # itself is in the user's evaluation order.
        if source.enable_uc_stacking or source._stack_policy is not None:
            stack_inputs = list(affected.get("bulk", ()))
            material_inputs = self._material_choices("bulk")
            for owner in source.uc_surface_list_ordered:
                name = owner.name
                incoming = list(stack_inputs)
                if hasattr(owner, "_bind_underlying_components") or hasattr(
                    owner, "_bind_underlying_component"
                ):
                    incoming.extend(material_inputs)
                self._incoming[name] = tuple(incoming)
                stack_inputs.extend(affected.get(name, ()))
                material_inputs.extend(self._material_choices(name))

    def _material_choices(self, name):
        states = list(self._children.get(name, ()))
        if name in self._local:
            states.append(((), self._local[name]))
        return [((name, *path), state) for path, state in states]

    def __deepcopy__(self, memo):
        # Detached height/material carriers own a different component layout.
        return None

    def _event(self, name, action, reason):
        if self._trace is not None:
            self._trace(DomainEvent(self._selection, name, action, reason))

    def _evaluate(self, key, name, compute):
        if key in self._cache:
            self._event(name, "reuse", "unchanged occurrence, stack and coordinates")
            return self._cache[key]
        if self._incoming.get(name):
            self._event(name, "restack", "selected lower stack or bound material")
        self._event(name, "compute", "selected occurrence, stack and coordinates")
        value = compute()
        self._cache[key] = value
        return value

    def _scope(self, crystal, name, owner):
        # An active substrate can itself define the reference lattice.
        reference = crystal.reference_uc
        # below_H is the incoming support height for a composite. Leaf cells
        # instead store their assigned offset directly in pos_absolute.
        height = getattr(owner, "below_H", None)
        if height is None and len(getattr(owner, "coherentDomainMatrix", (1,))):
            height = getattr(owner, "pos_absolute", None)
        placement = (height, getattr(owner, "below_loc", None),
                     getattr(owner, "start_layer_number", None),
                     tuple(getattr(owner, "_below_registry", ())))
        return (name, self._incoming.get(name, ()),
                tuple(self._children.get(name, ())), placement,
                _array_key(crystal.reference_rotation),
                _array_key(reference.B_mat), _array_key(reference.R_mat))

    def _raw(self, scope, name, owner, coords, attenuation=None):
        state = self._local.get(name)
        if state is not None and hasattr(owner, "amplitude_for_state"):
            memo_scope = scope, attenuation, tuple(_array_key(v) for v in coords)
            context = DomainContext(coords, state, self._cache, memo_scope)
            return owner.amplitude_for_state(
                context, state, bulk_attenuation=attenuation)
        if attenuation is None:
            return owner.F_uc(*coords)
        return owner.F_bulk(*coords, attenuation)

    def selected_bulk_key(self):
        """Identify selected substrate material across native height carriers."""
        return self._local.get("bulk"), tuple(self._children.get("bulk", ()))

    def bulk(self, crystal, coords):
        """Evaluate this substrate in its existing semi-infinite convention."""
        scope = self._scope(crystal, "bulk", crystal.uc_bulk)
        return self._raw(scope, "bulk", crystal.uc_bulk, coords, crystal.atten)

    def contributions(self, crystal, index, hkl):
        """Return scaled finite amplitudes in existing coherent-domain order."""
        owner = crystal.uc_surface_list[index]
        name = owner.name
        scope = self._scope(crystal, name, owner)
        placement = crystal._selected_placements.get(name, ())
        outer = tuple((_array_key(matrix), scale)
                      for matrix, scale in crystal._component_domain_factors(index))
        key = ("occurrence", index, scope, self._local.get(name), _array_key(hkl),
               outer, tuple(_array_key(value) for value in placement))

        def compute():
            def evaluate(owner, *coords):
                return self._raw(scope, name, owner, coords)
            return tuple(crystal._iter_scaled_contributions(index, hkl, evaluate))

        return self._evaluate(key, name, compute)


def _bulk_amplitude(crystal, coords, scale, occurrences):
    cache = crystal._inc_eval_cache
    if cache is not None:
        # Native finite carriers preserve _inc_bulk_key when they replace
        # material above the same substrate. Use one key across both paths.
        key = ("bulk", crystal._inc_bulk_key, crystal.atten, scale,
               _array_key(crystal.reference_rotation),
               _array_key(crystal.reference_uc.B_mat),
               _array_key(crystal.reference_uc.R_mat),
               tuple(_array_key(v) for v in coords))
    reused = cache is not None and key in cache
    if reused:
        value = cache[key]
    else:
        raw = (occurrences.bulk(crystal, coords) if occurrences is not None
               else crystal.uc_bulk.F_bulk(*coords, crystal.atten))
        value = scale * raw
        if cache is not None:
            cache[key] = value
    if crystal._inc_trace:
        crystal._inc_trace(DomainEvent(
            crystal._inc_selection, "bulk", "reuse" if reused else "compute",
            "bulk state and evaluation coordinates"))
    return value
