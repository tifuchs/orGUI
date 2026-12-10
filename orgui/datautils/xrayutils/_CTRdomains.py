"""Incoherent domain declarations, probabilities, and crystal selection."""

from dataclasses import dataclass
from itertools import product
from types import MappingProxyType
import copy
import base64
import json
import math
import re

import numpy as np

from .CTRutil import Parameter, ParameterType


def _canonical(names):
    if isinstance(names, str):
        names = (names,)
    if not isinstance(names, tuple) or any(
        not isinstance(name, str) or not name for name in names
    ):
        raise ValueError("Expected a domain name or tuple of nonempty domain names")
    return tuple(sorted(set(names)))


def _check_local_populations(names, occupancies):
    if isinstance(names, str):
        raise ValueError("Pass one domain name per occupancy")
    ids = list(names)
    weights = np.asarray(occupancies, dtype=float)
    if weights.shape != (len(ids),):
        raise ValueError("Domain names and probabilities must align")
    if any(not isinstance(name, str) or not name for name in ids) or len(
        set(ids)
    ) != len(ids):
        raise ValueError("Domain names must be nonempty strings unique on each owner")
    if (
        not np.isfinite(weights).all()
        or np.any(weights < 0)
        or (
            ids
            and not math.isclose(
                float(weights.sum()), 1.0, rel_tol=1e-10, abs_tol=1e-12
            )
        )
    ):
        raise ValueError(
            "Domain probabilities must be finite, nonnegative and sum to one"
        )
    return ids, weights.tolist()


def _check_rows(matrices, occupancies, names, scales=None):
    ids, weights = _check_local_populations(names, occupancies)
    mats = [np.array(m, dtype=float, copy=True) for m in matrices]
    amplitudes = (
        np.ones(len(ids)) if scales is None else np.asarray(scales, dtype=float)
    )
    if len(mats) != len(ids) or amplitudes.shape != (len(ids),):
        raise ValueError("Domain matrices, names, probabilities and scales must align")
    if not np.isfinite(amplitudes).all() or np.any((amplitudes < 0) | (amplitudes > 1)):
        raise ValueError("Domain amplitude scales must be within [0, 1]")
    for matrix in mats:
        if (
            matrix.shape != (3, 4)
            or not np.isfinite(matrix).all()
            or not np.allclose(
                matrix[:, :3].T @ matrix[:, :3], np.eye(3), rtol=0, atol=1e-9
            )
        ):
            raise ValueError(
                "Expected a finite orthogonal 3x3 operation and fractional translation"
            )
    return mats, weights, ids, amplitudes.tolist()


class DomainParticipant:
    """Local incoherent alternatives in the material cell's coordinates."""

    def _init_inc_domains(self):
        self.incoherentDomainMatrix = []
        self.incoherentDomainOccupancy = []
        self.incoherentDomainId = []
        self.incoherentDomainAmplitudeScale = []
        self._inc_motif = None

    def __setstate__(self, state):
        if "incoherentDomainId" not in state:
            self._init_inc_domains()
        self.__dict__.update(state)

    def set_inc_domains(self, matrices, occupancies, *, names, amplitude_scales=None):
        """Set motif alternatives in Cartesian axes with fractional translations."""
        rows = _check_rows(matrices, occupancies, names, amplitude_scales)
        (
            self.incoherentDomainMatrix,
            self.incoherentDomainOccupancy,
            self.incoherentDomainId,
            self.incoherentDomainAmplitudeScale,
        ) = rows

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
        matrix, scale = (
            self.incoherentDomainMatrix[i],
            self.incoherentDomainAmplitudeScale[i],
        )
        self._init_inc_domains()
        self._inc_motif = (matrix.copy(), scale)

    def _inc_rows_to_text(self):
        if not self.incoherentDomainId and not self.incoherentDomainMatrix:
            return ""
        mats, pops, names, scales = _check_rows(
            self.incoherentDomainMatrix,
            self.incoherentDomainOccupancy,
            self.incoherentDomainId,
            self.incoherentDomainAmplitudeScale,
        )
        return "".join(
            _domain_line("Incoherent", matrix, prob, name, scale=scale)
            for matrix, prob, name, scale in zip(mats, pops, names, scales)
        )


def _domain_line(keyword, matrix, weight, name, *, scale=1.0, pivot=None):
    values = [weight, *matrix[:, :3].flat, *matrix[:, 3]]
    row = keyword + " " + " ".join(format(x, ".17g") for x in values)
    row += " id=" + (
        name
        if re.fullmatch(r"[A-Za-z0-9_.-]+", name)
        else json.dumps(name, ensure_ascii=True)
    )
    if scale != 1.0:
        row += f" scale={scale:.17g}"
    if pivot is not None:
        row += " pivot=" + ",".join(format(x, ".17g") for x in pivot)
    return row + "\n"


def _parse_domain_line(line):
    keyword, rest = line.strip().split(None, 1)
    numbers, options = [], {}
    decoder = json.JSONDecoder()
    while rest:
        rest = rest.lstrip()
        if not rest or rest.startswith("//"):
            break
        option = re.match(r"(id|scale|pivot)=", rest)
        if option:
            key = option[1]
            if key in options:
                raise ValueError(f"Duplicate {key} in domain row")
            rest = rest[option.end() :]
            if key == "id" and rest.startswith('"'):
                value, end = decoder.raw_decode(rest)
                if (
                    rest[end:]
                    and not rest[end:].startswith("//")
                    and not rest[end].isspace()
                ):
                    raise ValueError("Expected whitespace after quoted domain name")
                rest = rest[end:]
            else:
                match = re.match(r"\S+", rest)
                if not match:
                    raise ValueError(f"Empty domain {key}")
                value, rest = match[0], rest[match.end() :]
            options[key] = value
        else:
            match = re.match(r"\S+", rest)
            numbers.append(float(match[0]))
            rest = rest[match.end() :]
    if len(numbers) not in (10, 13):
        raise ValueError(
            "Incoherent rows need a probability, nine matrix entries "
            "and an optional translation"
        )
    m = np.column_stack((np.reshape(numbers[1:10], (3, 3)), numbers[10:] or [0.0] * 3))
    name = options.get("id")
    if name is not None and not name:
        raise ValueError("Empty domain name")
    if (
        keyword == "Incoherent"
        and "pivot" in options
        or keyword == "IncoherentComponent"
        and "scale" in options
    ):
        raise ValueError(f"Invalid {keyword} row options")
    pivot = np.array([float(v) for v in options.get("pivot", "0,0,0").split(",")])
    if pivot.shape != (3,) or not np.isfinite(pivot).all():
        raise ValueError(
            "A component pivot needs three finite reference-fractional coordinates"
        )
    return m, numbers[0], name, float(options.get("scale", 1.0)), pivot


def _domain_keyword(line):
    first = line.lstrip().split(None, 1)
    return (
        first[0]
        if first and first[0] in ("Incoherent", "IncoherentComponent")
        else None
    )


def _name_domain_lines(text, allocate):
    lines = text.splitlines()
    records = [
        (i, _domain_keyword(line), _parse_domain_line(line))
        for i, line in enumerate(lines)
        if _domain_keyword(line) is not None
    ]
    reserved = {record[2] for _, _, record in records if record[2] is not None}
    for i, keyword, (matrix, prob, name, scale, pivot) in records:
        if name is None:
            if allocate is None:
                raise ValueError(
                    "An unlabelled domain requires the destination crystal"
                )
            name = allocate()
            while name in reserved:
                name = allocate()
            reserved.add(name)
        lines[i] = _domain_line(
            keyword,
            matrix,
            prob,
            name,
            scale=scale,
            pivot=pivot if keyword == "IncoherentComponent" else None,
        ).rstrip()
    return "\n".join(lines) + "\n"


def _local_domain_rows(text, crystal):
    if "Incoherent" not in text:
        return text, []
    text = _name_domain_lines(
        text, crystal.newIncoherentDomainId if crystal is not None else None
    )
    rows, body = [], []
    for line in text.splitlines():
        if _domain_keyword(line) == "Incoherent":
            rows.append(_parse_domain_line(line))
        else:
            body.append(line)
    return "\n".join(body) + "\n", rows


def _attach_local_rows(owner, rows):
    if rows:
        mats, pops, names, scales, _ = zip(*rows)
        owner.set_inc_domains(mats, pops, names=names, amplitude_scales=scales)
    return owner


def _json_default(value):
    if isinstance(value, np.ndarray) and not value.dtype.hasobject:
        return {
            "__ctr_array__": base64.b64encode(value.tobytes()).decode("ascii"),
            "shape": value.shape,
            "dtype": value.dtype.str,
        }
    if isinstance(value, np.generic):
        return value.item()
    raise TypeError(f"Unsupported persisted model value {type(value).__name__}")


def _json_object(obj):
    if "__ctr_array__" in obj:
        dtype = np.dtype(obj["dtype"])
        if dtype.hasobject:
            raise ValueError("Invalid object-array payload")
        data = base64.b64decode(obj["__ctr_array__"], validate=True)
        return np.frombuffer(data, dtype=dtype).reshape(obj["shape"]).copy()
    return obj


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
            if name in weights and not math.isclose(
                weights[name], weight, rel_tol=1e-10, abs_tol=1e-12
            ):
                raise ValueError(f"Conflicting local probabilities for {name!r}")
            weights[name] = weight
    common = set.intersection(*(set(row) for row in rows))
    result = [((name,), weights[name]) for name in rows[0] if name in common]
    remainder = [row.keys() - common for row in rows]
    if any(
        set(a) & set(b) for i, a in enumerate(remainder) for b in remainder[i + 1 :]
    ):
        raise ValueError(
            f"Overlapping alternatives {sorted(weights)} "
            "require explicit crystal occupancies"
        )
    residual = math.fsum(weights[n] for n in remainder[0])
    # Use declaration order for repeatability, including zero-population rows.
    choices = [[n for n in row if n not in common] for row in rows]
    for combination in product(*choices):
        prob = (
            residual * math.prod(weights[n] / residual for n in combination)
            if residual
            else 0.0
        )
        result.append((_canonical(combination), prob))
    return result


class _DomainPlan:
    def __init__(self, crystal, table):
        self.rows = []
        self.owner_types = set()
        seen = set()
        owner_paths = set()
        ambiguous = None
        for path, obj in _walk_sources(crystal):
            self.owner_types.add(type(obj))
            if path in owner_paths:
                ambiguous = path
            owner_paths.add(path)
            ids = getattr(obj, "incoherentDomainId", ())
            weights = getattr(obj, "incoherentDomainOccupancy", ())
            matrices = getattr(obj, "incoherentDomainMatrix", ())
            scales = getattr(obj, "incoherentDomainAmplitudeScale", ())
            if id(obj) in seen or not (
                len(ids) or len(matrices) or len(weights) or len(scales)
            ):
                continue
            seen.add(id(obj))
            try:
                if hasattr(obj, "incoherentDomainMatrix"):
                    _check_rows(
                        matrices,
                        weights,
                        ids,
                        getattr(obj, "incoherentDomainAmplitudeScale", None),
                    )
                else:
                    # A non-affine participant (such as a termination selector)
                    # needs only named, normalized local probabilities.
                    _check_local_populations(ids, weights)
            except (TypeError, ValueError) as exc:
                raise ValueError(
                    f"Invalid domain declarations at {path!r}: {exc}"
                ) from exc
            self.rows.append(dict(zip(ids, weights)))
        self.has_local_states = bool(self.rows)
        checked = set()
        for row in crystal._inc_placements.values():
            token = id(row.incoherentDomainMatrix)
            if token not in checked:
                crystal._check_inc_placement_normal(row.incoherentDomainMatrix)
                checked.add(token)
            self.rows.append(
                dict(zip(row.incoherentDomainId, row.incoherentDomainOccupancy))
            )
        if self.rows and ambiguous is not None:
            raise ValueError(f"Ambiguous domain owner path {ambiguous!r}")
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
                    raise ValueError(
                        f"Crystal selection {selection} does not cover the same owners"
                    )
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
            raise ValueError(
                f"Incompatible or zero-mass partial selection {selection!r}"
            )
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
        self._inc_fractions = np.array([], dtype=float)
        self._inc_next_id = 0
        self._inc_eval_cache = None
        self._inc_bulk_key = None
        self._inc_trace = None
        self._inc_selection = ()

    def __setstate__(self, state):
        if "_inc_placements" not in state:
            self._init_inc_crystal()
        self.__dict__.update(state)

    def newIncoherentDomainId(self):  # noqa: N802
        """Reserve a unique crystal-scoped name for an incoherent alternative."""
        used = {
            n
            for _, o in _walk_sources(self)
            for n in getattr(o, "incoherentDomainId", ())
        }
        used.update(
            n for row in self._inc_placements.values() for n in row.incoherentDomainId
        )
        while True:
            name = f"{self.name}_domain_{self._inc_next_id}"
            self._inc_next_id += 1
            if name not in used:
                return name

    @property
    def incoherentDomainOccupancy(self):  # noqa: N802
        """Read the explicit crystal population table in its fitting order."""
        return MappingProxyType(self._inc_table)

    def set_component_inc_domains(
        self,
        component,
        matrices,
        occupancies,
        *,
        names=None,
        pivot_ref_frac=(0.0, 0.0, 0.0),
    ):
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
            raise ValueError(
                "Expected three finite reference-fractional pivot coordinates"
            )
        if names is None:
            # Validate inputs before reserving names shared by the occurrences.
            _check_rows(matrices, occupancies, [str(i) for i in range(len(matrices))])
            names = [self.newIncoherentDomainId() for _ in matrices]
        mats, weights, ids, _ = _check_rows(matrices, occupancies, names)
        self._check_inc_placement_normal(mats)
        for target in targets:
            if ids:
                self._inc_placements[target] = _Placement(mats, weights, ids, pivot)
            else:
                self._inc_placements.pop(target, None)

    def _check_inc_placement_normal(self, matrices):
        if (
            self.enable_uc_stacking
            or self._stack_policy is not None
            or self._has_height_boundary()
        ):
            basis = self.reference_rotation @ self.reference_uc.B_mat
            normal = basis[:, 2] / np.linalg.norm(basis[:, 2])
            if matrices and np.any(
                np.abs(np.asarray(matrices)[:, :, :3] @ normal - normal) > 1e-9
            ):
                raise ValueError(
                    "Dependent stack placements must preserve the surface normal"
                )

    def set_inc_domain_occupancies(self, occupancies):
        """Set physical joint probabilities, or clear the override with None."""
        table = {}
        if occupancies is not None:
            for key, value in occupancies.items():
                ids = _canonical(key)
                if not ids or ids in table:
                    raise ValueError(f"Empty or repeated selection {ids}")
                if not math.isfinite(value) or value < 0:
                    raise ValueError(
                        "Crystal domain populations must be finite and nonnegative"
                    )
                table[ids] = float(value)
            if not math.isclose(
                math.fsum(table.values()), 1.0, rel_tol=1e-10, abs_tol=1e-12
            ):
                raise ValueError("Crystal domain populations must sum to one")
        if self.parameters["domain"] and tuple(table) != tuple(self._inc_table):
            raise ValueError(
                "Clear domain fits before replacing or reordering their targets"
            )
        _DomainPlan(self, table)
        probabilities = list(table.values())
        fractions = []
        for i, value in enumerate(probabilities[:-1]):
            remaining = math.fsum(probabilities[i:])
            fractions.append(value / remaining if remaining else 0.0)
        for par in self.parameters["domain"]:
            i = int(par.indices[0])
            if not math.fsum(probabilities[i:]):
                fractions[i] = float(par.value)
            self._check_inc_coordinate(fractions[i], par.limits)
        self._inc_table = table
        self._inc_fractions = np.array(fractions)
        for par in self.parameters["domain"]:
            par.value = float(self._inc_fractions[par.indices[0]])

    @staticmethod
    def _check_inc_coordinate(value, limits):
        lo, hi = limits
        if not (0.0 <= lo <= hi <= 1.0 and lo <= value <= hi):
            raise ValueError(
                "Incoherent fractions require 0 <= lower <= value <= upper <= 1"
            )

    def _set_inc_fractions(self, fractions):
        fractions = np.asarray(fractions, dtype=float)
        if (
            fractions.shape != (max(0, len(self._inc_table) - 1),)
            or not np.isfinite(fractions).all()
            or np.any((fractions < 0) | (fractions > 1))
        ):
            raise ValueError("Invalid incoherent conditional fractions")
        self._inc_fractions = fractions.copy()
        remaining = 1.0
        for i, key in enumerate(self._inc_table):
            value = remaining * fractions[i] if i < len(fractions) else remaining
            self._inc_table[key] = float(value)
            remaining -= value

    def _add_inc_parameter(self, target, limits, options):
        self._domain_plan()
        key = _canonical(target)
        if key not in self._inc_table:
            raise KeyError(key)
        index = list(self._inc_table).index(key)
        if index == len(self._inc_table) - 1:
            raise ValueError(
                "The last crystal domain receives the remaining population"
            )
        if any(int(p.indices[0]) == index for p in self.parameters["domain"]):
            raise ValueError(f"Domain {key!r} already has a fit target")
        name = options.get("name", f"{self.name}_par_{self._parIdNo}")
        if name in self.fitparnames:
            raise ValueError(f"Duplicate fit parameter name {name!r}")
        limits = (0.0, 1.0) if limits is None else tuple(limits)
        value = float(options.get("initial", self._inc_fractions[index]))
        self._check_inc_coordinate(value, limits)
        options = dict(options, incoherent_domain=key, name=name)
        par = Parameter(
            name,
            [index],
            ParameterType.ABSOLUTE,
            limits,
            options.get("prior"),
            options,
            value=value,
        )
        fractions = self._inc_fractions.copy()
        fractions[index] = value
        self._set_inc_fractions(fractions)
        self.parameters["domain"].append(par)
        self._parIdNo += 1
        self.fit_metadata_cache = None
        return par

    def _has_inc_domains(self):
        if getattr(self, "_inc_request_placements_only", False):
            return False
        return bool(
            self._inc_table
            or self._inc_placements
            or any(
                len(getattr(o, "incoherentDomainId", ()))
                or len(getattr(o, "incoherentDomainMatrix", ()))
                or len(getattr(o, "incoherentDomainOccupancy", ()))
                or len(getattr(o, "incoherentDomainAmplitudeScale", ()))
                for _, o in _walk_sources(self)
            )
        )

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
            raise ValueError(
                "A complex amplitude requires an unambiguous incoherent selection"
            )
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
            resolved.setGlobalReferenceUnitCell(
                resolved.reference_uc, resolved.reference_rotation
            )
            if resolved.enable_uc_stacking or resolved._stack_policy is not None:
                resolved.apply_stacking()
        resolved._selected_placements.update(self._selection_placements(selected))
        resolved._inc_placements.clear()
        resolved._inc_table.clear()
        resolved.parameters["domain"].clear()
        resolved.fit_metadata_cache = None
        resolved._inc_selection = selection
        resolved._inc_bulk_key = tuple(
            selected.intersection(getattr(self.uc_bulk, "incoherentDomainId", ()))
        )
        return resolved

    def _selection_placements(self, selected, transforms=None):
        result = {}
        basis = self.reference_rotation @ self.reference_uc.B_mat
        real = self.reference_rotation @ self.reference_uc.R_mat
        if transforms is None:
            transforms = {}
        for target, rows in self._inc_placements.items():
            (name,) = selected.intersection(rows.incoherentDomainId)
            matrix = rows.incoherentDomainMatrix[rows.incoherentDomainId.index(name)]
            key = matrix.tobytes(), rows.pivot.tobytes()
            if key not in transforms:
                linear = matrix[:, :3]
                rotation = np.linalg.solve(basis, linear.T @ basis)
                shift = matrix[:, 3].copy()
                if np.any(rows.pivot):
                    shift += np.linalg.solve(
                        real, (np.eye(3) - linear) @ real @ rows.pivot
                    )
                transforms[key] = rotation, shift
            result[target] = transforms[key]
        return result

    @staticmethod
    def _coherent_inc_intensity(context):
        return np.abs(context.coherent.total) ** 2

    def _can_reuse_placement_geometry(self, plan, evaluate):
        from .CTRcalc import SXRDCrystal
        from .CTRfilm import EpitaxyInterface, Film, PoissonSurface, SkellamSurface
        from .CTRincoherent import PoissonHeightDomains, SurfaceHeightDomains
        from .CTRuc import UnitCell, WaterModel

        if (
            not self._inc_placements
            or plan.has_local_states
            or type(self) is not SXRDCrystal
        ):
            return False
        native_owners = {
            UnitCell,
            WaterModel,
            Film,
            EpitaxyInterface,
            PoissonSurface,
            SkellamSurface,
        }
        if not plan.owner_types.issubset(native_owners):
            return False
        return evaluate is self._coherent_inc_intensity or (
            type(getattr(evaluate, "__self__", None))
            in (SurfaceHeightDomains, PoissonHeightDomains)
            and evaluate.__func__ is SurfaceHeightDomains._conditional_F2
        )

    def _reduce_domains(self, h, k, l, *, domain_id, cache_domains, trace, evaluate):  # noqa: E741
        from .CTRincoherent import KinematicIncoherentContext
        from ._CTRdomain_cache import _OccurrenceAmplitudes
        from ._CTRfit_cache import _rod_preparations

        result = None
        cache = {} if cache_domains else None
        plan = self._domain_plan()
        reuse_geometry = cache_domains and self._can_reuse_placement_geometry(
            plan, evaluate
        )
        if (reuse_geometry and trace is None
                and evaluate is self._coherent_inc_intensity):
            preparations = _rod_preparations(self)
            if preparations is not None:
                cache["finite_rod_preparations"] = preparations
        resolved = None
        transforms = {}
        try:
            for selection, probability in plan.select(domain_id):
                if reuse_geometry:
                    if resolved is None:
                        # Pose changes only the enclosing reciprocal-space query. Keep
                        # lazy native layer/stack caches on one detached request copy.
                        resolved = copy.deepcopy(self)
                        resolved._inc_placements.clear()
                        resolved._inc_table.clear()
                        resolved.parameters["domain"].clear()
                        resolved.fit_metadata_cache = None
                        resolved._inc_request_placements_only = True
                        if (
                            resolved.enable_uc_stacking
                            or resolved._stack_policy is not None
                        ):
                            resolved.apply_stacking()
                            resolved._inc_ready_stack_id = id(resolved)
                    resolved._selected_placements = self._selection_placements(
                        set(selection), transforms
                    )
                    resolved._inc_selection = selection
                else:
                    resolved = self._materialize_inc(selection)
                resolved._inc_eval_cache = cache
                resolved._inc_trace = trace
                if cache is not None:
                    resolved._inc_occurrences = _OccurrenceAmplitudes(
                        self, selection, cache, trace
                    )
                    resolved._inc_bulk_key = (
                        resolved._inc_occurrences.selected_bulk_key()
                    )
                context = KinematicIncoherentContext(
                    resolved,
                    h,
                    k,
                    l,
                    domain_id=selection,
                    cache_domains=cache_domains,
                    trace=trace,
                )
                context.source_crystal = self
                if trace:
                    trace(
                        DomainEvent(
                            selection,
                            "crystal",
                            "complete" if cache is None else "compute",
                            "selected domain realization",
                        )
                    )
                weighted = probability * evaluate(context)
                result = weighted if result is None else result + weighted
            return result
        finally:
            if cache is not None:
                cache.clear()
