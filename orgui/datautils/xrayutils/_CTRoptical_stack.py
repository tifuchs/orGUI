"""Resolve optical layers in attachment order, locally on each terrace."""

from dataclasses import dataclass

from ._CTRoptical_modifiers import Layer


@dataclass(frozen=True)
class _PlacedLayer:
    layer: Layer
    result: object
    root: Layer
    shift: float
    state: object
    basis: object

    def anchors(self):
        """Yield absolute anchor (Å), local area and original terrace top (Å)."""
        for anchor, area, top in self.root._anchors(self.state):
            yield anchor + self.shift, area, top

    def occupied(self):
        """Yield profiles with the root's coverage, applied exactly once."""
        if not self.result.empty:
            for anchor, weight, top in self.anchors():
                yield self.result.shape(anchor), weight, top

    def fraction(self):
        """Return the nominal liquid exclusion fraction of this layer."""
        return self.layer.liquid_exclusion(self.state, self.basis, solution=self.result)

    def additions(self):
        """Yield density (e/Å³) contributions with their own optical factors."""
        density = self.basis[self.layer.parameterLookup["electron_density"]]
        if density:
            material = self.layer.material
            if isinstance(material, str):
                material = self.state.films[material].material_optics
            for shape, weight, _ in self.occupied():
                yield shape, weight * density, material


def _links(modifiers, attachment=None):
    """Validate a parent-first sequence. At most one child owns each boundary."""
    layers = {}
    shared = {}
    for layer in modifiers:
        if not isinstance(layer, Layer):
            continue
        if layer.attached:
            parent = layer.anchor[0]
            if parent not in layers:
                raise ValueError(f"Unknown or out-of-order parent layer {parent!r}")
            if layer.share_interface:
                if parent in shared:
                    raise ValueError(f"Layer {parent!r} already has a shared interface")
                shared[parent] = layer
        layers[layer.name] = layer
    if attachment is not None:
        if (
            not isinstance(attachment, dict)
            or not isinstance(attachment.get("layer"), str)
            or not isinstance(attachment.get("name"), str)
            or not isinstance(attachment.get("share_interface"), bool)
            or not isinstance(attachment.get("added"), bool)
            or attachment.get("interface") not in ("tanh", "erf")
        ):
            raise ValueError("Invalid optical water attachment")
        parent = attachment["layer"]
        if parent not in layers:
            raise ValueError(f"Unknown water anchor layer {parent!r}")
        if attachment["share_interface"] and parent in shared:
            raise ValueError(f"Layer {parent!r} already has a shared interface")
    return layers, shared


def _stack_groups(state, modifiers, attachment=None, proposed=None):
    """Yield groups sharing one occupancy mask, ordered from the substrate up."""
    layers, shared = _links(modifiers, attachment)
    water_top = (
        attachment["layer"] if attachment and attachment["share_interface"] else None
    )
    proposed = proposed or {}
    placed = {}
    for first in layers.values():
        if first.share_interface:
            continue
        root, shift = first, 0.0
        if first.attached:
            parent = placed[first.anchor[0]]
            if parent.result.empty or parent.result.outer_position is None:
                raise ValueError(
                    f"Parent layer {parent.layer.name!r} has no outer edge"
                )
            root = parent.root
            shift = parent.shift + parent.result.outer_position
        chain = [first]
        while chain[-1].name in shared:
            chain.append(shared[chain[-1].name])
        outer = attachment["interface"] if chain[-1].name == water_top else None
        bases = [proposed.get(m.name, m.basis) for m in chain]
        if len(chain) == 1 and not outer and not first.attached:
            solutions = (first._resolve(state, bases[0]),)
        else:
            from ._CTRoptical_stack_shapes import _resolve_stack

            fields = []
            for layer, basis in zip(chain, bases, strict=True):
                params = layer._fields(basis)
                if layer is not first:
                    params["share_interface"] = True
                fields.append(params)
            film_density = None
            if first.interface == "maxwell":
                film_density = state.films[first.anchor[0]].material_density
            solutions = _resolve_stack(fields, film_density, outer_interface=outer)
        group = []
        for layer, result, basis in zip(chain, solutions, bases, strict=True):
            if shift is None:
                raise ValueError(f"Parent layer {layer.anchor[0]!r} has no outer edge")
            item = _PlacedLayer(layer, result, root, shift, state, basis)
            placed[layer.name] = item
            group.append(item)
            height = result.outer_position
            shift = None if height is None else shift + height
        if outer and shift is None:
            raise ValueError(f"Water anchor layer {water_top!r} has no outer edge")
        yield tuple(group)
