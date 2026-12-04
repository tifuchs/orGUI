"""Incoherent domain declarations, probabilities, and crystal selection."""

from dataclasses import dataclass
from itertools import product
from types import MappingProxyType
import copy
import math

import numpy as np


def _canonical(names):
    if isinstance(names, str):
        names = (names,)
    if not isinstance(names, tuple) or any(
        not isinstance(name, str) or not name for name in names
    ):
        raise ValueError("Expected a domain name or tuple of nonempty domain names")
    return tuple(sorted(set(names)))


def _check_rows(matrices, occupancies, names, scales=None):
    if isinstance(names, str):
        raise ValueError("Pass one domain name per matrix")
    mats = [np.array(m, dtype=float, copy=True) for m in matrices]
    ids = list(names)
    weights = np.asarray(occupancies, dtype=float)
    amplitudes = np.ones(len(ids)) if scales is None else np.asarray(scales, dtype=float)
    if (len(mats) != len(ids) or weights.shape != (len(ids),)
            or amplitudes.shape != (len(ids),)):
        raise ValueError("Domain matrices, names, probabilities and scales must align")
    if any(not isinstance(name, str) or not name for name in ids) or len(set(ids)) != len(ids):
        raise ValueError("Domain names must be nonempty strings unique on each owner")
    if not np.isfinite(weights).all() or np.any(weights < 0) or (
        ids and not math.isclose(float(weights.sum()), 1.0, rel_tol=1e-10, abs_tol=1e-12)
    ):
        raise ValueError("Domain probabilities must be finite, nonnegative and sum to one")
    if not np.isfinite(amplitudes).all() or np.any((amplitudes < 0) | (amplitudes > 1)):
        raise ValueError("Domain amplitude scales must be within [0, 1]")
    for matrix in mats:
        if (matrix.shape != (3, 4) or not np.isfinite(matrix).all()
                or not np.allclose(matrix[:, :3].T @ matrix[:, :3], np.eye(3),
                                   rtol=0, atol=1e-9)):
            raise ValueError("Expected a finite orthogonal 3x3 operation and fractional translation")
    return mats, weights.tolist(), ids, amplitudes.tolist()


class DomainParticipant:
    """Local incoherent alternatives in the material cell's coordinates."""

    def _init_inc_domains(self):
        self.incoherentDomainMatrix = []
        self.incoherentDomainOccupancy = []
        self.incoherentDomainId = []
        self.incoherentDomainAmplitudeScale = []
        self._inc_motif = None

    def set_inc_domains(self, matrices, occupancies, *, names, amplitude_scales=None):
        """Set motif alternatives with Cartesian operations and fractional translations."""
        rows = _check_rows(matrices, occupancies, names, amplitude_scales)
        (self.incoherentDomainMatrix, self.incoherentDomainOccupancy,
         self.incoherentDomainId, self.incoherentDomainAmplitudeScale) = rows

    def domain_children(self):
        """Return the logical sources nested in this leaf."""
        return {}

    def domain_effect(self, domain_id):
        """Return the local effect of applying a declared motif."""
        if domain_id not in self.incoherentDomainId:
            raise KeyError(domain_id)
        return "amplitude"

    def apply_domain_state(self, domain_id):
        """Pin the selected motif on a detached cell and consume its declarations."""
        try:
            i = self.incoherentDomainId.index(domain_id)
        except ValueError as exc:
            raise KeyError(domain_id) from exc
        matrix, scale = self.incoherentDomainMatrix[i], self.incoherentDomainAmplitudeScale[i]
        self._init_inc_domains()
        self._inc_motif = (matrix.copy(), scale)


@dataclass
class _Placement:
    incoherentDomainMatrix: list
    incoherentDomainOccupancy: list
    incoherentDomainId: list
    pivot: np.ndarray


def _walk_sources(crystal):
    def walk(path, obj, ancestors):
        if id(obj) in ancestors:
            raise ValueError(f"Cycle in domain sources at {path!r}")
        yield path, obj
        if hasattr(obj, "domain_children"):
            for role, child in obj.domain_children().items():
                yield from walk(path + (role,), child, ancestors | {id(obj)})

    yield from walk(("bulk",), crystal.uc_bulk, set())
    for component in crystal.uc_surface_list:
        yield from walk((component.name,), component, set())


def _default_block(rows):
    """Resolve one connected set of owners sharing mutually exclusive alternatives."""
    weights = {}
    for row in rows:
        for name, weight in row.items():
            if name in weights and not math.isclose(weights[name], weight, rel_tol=1e-10, abs_tol=1e-12):
                raise ValueError(f"Conflicting local probabilities for {name!r}")
            weights[name] = weight
    common = set.intersection(*(set(row) for row in rows))
    result = [((name,), weights[name]) for name in rows[0] if name in common]
    remainder = [row.keys() - common for row in rows]
    if any(set(a) & set(b) for i, a in enumerate(remainder) for b in remainder[i+1:]):
        raise ValueError(f"Overlapping alternatives {sorted(weights)} require explicit crystal occupancies")
    residual = math.fsum(weights[n] for n in remainder[0])
    # Use declaration order for repeatability, including zero-population rows.
    choices = [[n for n in row if n not in common] for row in rows]
    for combination in product(*choices):
        prob = residual * math.prod(weights[n] / residual for n in combination) if residual else 0.0
        result.append((_canonical(combination), prob))
    return result


class _DomainPlan:
    def __init__(self, crystal, table):
        self.rows = []
        seen = set()
        for _, obj in _walk_sources(crystal):
            ids = getattr(obj, "incoherentDomainId", ())
            if id(obj) in seen or not (ids or getattr(obj, "incoherentDomainMatrix", ())):
                continue
            seen.add(id(obj))
            _check_rows(obj.incoherentDomainMatrix, obj.incoherentDomainOccupancy,
                        ids, obj.incoherentDomainAmplitudeScale)
            self.rows.append(dict(zip(ids, obj.incoherentDomainOccupancy)))
        for row in crystal._inc_placements.values():
            self.rows.append(dict(zip(row.incoherentDomainId, row.incoherentDomainOccupancy)))
        self.names = set().union(*self.rows)
        self.blocks = []
        remaining = list(self.rows)
        if table:
            assigned = {key for selection in table for key in selection}
            if assigned - self.names:
                raise KeyError(next(iter(sorted(assigned - self.names))))
            governed = [row for row in remaining if row.keys() & assigned]
            for selection in table:
                if any(len(row.keys() & set(selection)) != 1 for row in governed):
                    raise ValueError(f"Crystal selection {selection} does not cover the same owners")
            governed_ids = set().union(*(row.keys() for row in governed))
            remaining = [row for row in remaining if not row.keys() & assigned]
            if any(row.keys() & governed_ids for row in remaining):
                raise ValueError("Crystal table must cover all linked owners")
            self.blocks.append(list(table.items()))
        while remaining:
            group = [remaining.pop(0)]
            names = set(group[0])
            while True:
                linked = [row for row in remaining if row.keys() & names]
                if not linked:
                    break
                remaining = [row for row in remaining if not row.keys() & names]
                group.extend(linked)
                names.update(*(row.keys() for row in linked))
            self.blocks.append(_default_block(group))

    def states(self):
        for parts in product(*self.blocks):
            ids = tuple(sorted(n for names, _ in parts for n in names))
            yield ids, math.prod(p for _, p in parts)

    def select(self, selection):
        wanted = set(_canonical(selection)) if selection is not None else set()
        if wanted - self.names:
            raise KeyError(next(iter(sorted(wanted - self.names))))
        if not wanted:
            return [(s, p) for s, p in self.states() if p]
        matches = [(s, p) for s, p in self.states() if wanted.issubset(s)]
        if len(matches) == 1 and set(matches[0][0]) == wanted:
            return [(matches[0][0], 1.0)]
        mass = math.fsum(p for _, p in matches)
        if not mass:
            raise ValueError(f"Incompatible or zero-mass partial selection {selection!r}")
        return [(s, p / mass) for s, p in matches if p]


@dataclass(frozen=True)
class DomainEvent:
    """An immutable action for one owner and one joint realization."""

    domain_id: object
    owner: str
    action: str
    reason: str
    height: int | None = None
    termination: str | None = None
    coverage: float | None = None


class _IncCrystal:
    def _init_inc_crystal(self):
        self._inc_placements = {}
        self._selected_placements = {}
        self._inc_table = {}
        self._inc_next_id = 0
        self._inc_eval_cache = None
        self._inc_bulk_key = None
        self._inc_trace = None
        self._inc_selection = ()

    def newIncoherentDomainId(self):  # noqa: N802
        """Reserve a unique crystal-scoped name for an incoherent alternative."""
        used = {n for _, o in _walk_sources(self) for n in getattr(o, "incoherentDomainId", ())}
        used.update(n for row in self._inc_placements.values() for n in row.incoherentDomainId)
        while True:
            name = f"{self.name}_domain_{self._inc_next_id}"
            self._inc_next_id += 1
            if name not in used:
                return name

    @property
    def incoherentDomainOccupancy(self):  # noqa: N802
        """Read the explicit crystal population table in its fitting order."""
        return MappingProxyType(self._inc_table)

    def set_component_inc_domains(self, component, matrices, occupancies, *,
                                  names=None, pivot_ref_frac=(0., 0., 0.)):
        """Set joint placement alternatives on named top-level occurrences.

        The linear operations are active Cartesian transforms. The last
        column and common pivot use reference-cell fractional coordinates.
        """
        targets = [component] if isinstance(component, str) else list(component)
        available = [c.name for c in self.uc_surface_list]
        if not targets or len(set(targets)) != len(targets):
            raise ValueError("Expected distinct top-level component names")
        for target in targets:
            if available.count(target) != 1:
                raise KeyError(target)
        matrices = list(matrices)
        pivot = np.array(pivot_ref_frac, dtype=float, copy=True)
        if pivot.shape != (3,) or not np.isfinite(pivot).all():
            raise ValueError("Expected three finite reference-fractional pivot coordinates")
        if names is None:
            # Validate inputs before reserving names shared by the occurrences.
            _check_rows(matrices, occupancies, [str(i) for i in range(len(matrices))])
            names = [self.newIncoherentDomainId() for _ in matrices]
        mats, weights, ids, _ = _check_rows(matrices, occupancies, names)
        if self.enable_uc_stacking or self._stack_policy is not None or self._has_height_boundary():
            basis = self.reference_rotation @ self.reference_uc.B_mat
            normal = basis[:, 2] / np.linalg.norm(basis[:, 2])
            if any(not np.allclose(m[:, :3] @ normal, normal, rtol=0, atol=1e-9) for m in mats):
                raise ValueError("Dependent stack placements must preserve the surface normal")
        for target in targets:
            if ids:
                self._inc_placements[target] = _Placement(mats, weights, ids, pivot)
            else:
                self._inc_placements.pop(target, None)

    def set_inc_domain_occupancies(self, occupancies):
        """Replace physical joint probabilities, or clear the crystal override with None."""
        table = {}
        if occupancies is not None:
            for key, value in occupancies.items():
                ids = _canonical(key)
                if not ids or ids in table:
                    raise ValueError(f"Empty or repeated selection {ids}")
                if not math.isfinite(value) or value < 0:
                    raise ValueError("Crystal domain populations must be finite and nonnegative")
                table[ids] = float(value)
            if not math.isclose(math.fsum(table.values()), 1., rel_tol=1e-10, abs_tol=1e-12):
                raise ValueError("Crystal domain populations must sum to one")
        if self.parameters["domain"] and tuple(table) != tuple(self._inc_table):
            raise ValueError("Clear domain fits before replacing or reordering their targets")
        _DomainPlan(self, table)
        self._inc_table = table

    def _has_inc_domains(self):
        return bool(self._inc_table or self._inc_placements or any(
            getattr(o, "incoherentDomainId", ()) or getattr(o, "incoherentDomainMatrix", ())
            for _, o in _walk_sources(self)
        ))

    def _domain_plan(self):
        return _DomainPlan(self, self._inc_table)

    def iter_inc_domains(self, *, include_zero=False):
        """Yield canonical full selections and unconditional probabilities."""
        for state, probability in self._domain_plan().states():
            if probability or include_zero:
                yield state, probability

    @property
    def has_coherent_amplitude(self):
        """Whether the unselected crystal has one positive realization."""
        iterator = self.iter_inc_domains()
        first = next(iterator, None)
        return first is not None and next(iterator, None) is None

    def _single_inc_state(self, domain_id):
        matches = self._domain_plan().select(domain_id)
        if len(matches) != 1:
            raise ValueError("An unambiguous incoherent domain selection is required for a complex amplitude")
        return matches[0][0]

    def materialize_domain_state(self, domain_id):
        """Return a detached coherent crystal with the selected domains applied."""
        return self._materialize_inc(self._single_inc_state(domain_id))

    def _materialize_inc(self, selection):
        resolved = copy.deepcopy(self)
        selected = set(selection)
        touched = set()
        owners = list(_walk_sources(resolved))
        for path, owner in owners:
            ids = getattr(owner, "incoherentDomainId", ())
            match = selected.intersection(ids)
            if match:
                owner.apply_domain_state(match.pop())
                touched.add(path[0])
        if touched:
            for comp in resolved.uc_surface_list_ordered:
                if hasattr(comp, "_refresh_domain_sources"):
                    comp._refresh_domain_sources()
            resolved.setGlobalReferenceUnitCell(resolved.reference_uc, resolved.reference_rotation)
            if resolved.enable_uc_stacking or resolved._stack_policy is not None:
                resolved.apply_stacking()
        basis = self.reference_rotation @ self.reference_uc.B_mat
        real = self.reference_rotation @ self.reference_uc.R_mat
        for target, rows in self._inc_placements.items():
            name, = selected.intersection(rows.incoherentDomainId)
            matrix = rows.incoherentDomainMatrix[rows.incoherentDomainId.index(name)]
            linear = matrix[:, :3]
            transform = np.linalg.solve(basis, linear.T @ basis)
            displacement = np.linalg.solve(real, (np.eye(3) - linear) @ real @ rows.pivot) + matrix[:, 3]
            resolved._selected_placements[target] = (transform, displacement)
        resolved._inc_placements.clear()
        resolved._inc_table.clear()
        resolved.parameters["domain"].clear()
        resolved.fit_metadata_cache = None
        resolved._inc_selection = selection
        resolved._inc_bulk_key = tuple(selected.intersection(getattr(self.uc_bulk, "incoherentDomainId", ())))
        return resolved

    def _reduce_domains(self, h, k, l, *, domain_id, cache_domains, trace, evaluate):  # noqa: E741
        from .CTRincoherent import KinematicIncoherentContext
        result = None
        cache = {} if cache_domains else None
        for selection, probability in self._domain_plan().select(domain_id):
            resolved = self._materialize_inc(selection)
            resolved._inc_eval_cache = cache
            resolved._inc_trace = trace
            context = KinematicIncoherentContext(resolved, h, k, l)
            context.domain_id = selection
            context.cache_domains = cache_domains
            context.trace = trace
            context.source_crystal = self
            if trace:
                trace(DomainEvent(selection, "crystal", "complete" if cache is None else "compute",
                                  "selected domain realization"))
            weighted = probability * evaluate(context)
            result = weighted if result is None else result + weighted
        return result
