"""Place the crystal's incident water half-space at an optical layer edge."""

import copy

import numpy as np

from .CTRfilm import RoughSurface, SublatticeFilm
from .CTRuc import WaterModel
from ._CTRfit_cache import _dwba_crystal_key, _dwba_work
from ._CTRoptical_stack import _links, _stack_groups


def _anchor_rows(crystal, attachment):
    """Resolve absolute outer heights in Å without recursing into water placement."""
    from ._CTRoptical_snapshot import freeze_model

    # freeze_model materializes detached copies before stacking. The probe
    # reuses the ordinary solid/reference plane projection, including the
    # difference between crystallographic and optical terrace tops.
    probe = copy.copy(crystal)
    probe._optical_water_attachment = None
    probe._dwba_state = None
    probe.dwba.set_orientation(crystal.dwba.orientation)
    snapshot = freeze_model(probe)
    for group in snapshot.groups:
        for state in group.states:
            for stack in _stack_groups(
                state, crystal._optical_modifiers.values(), attachment
            ):
                for item in stack:
                    if item.layer.name != attachment["layer"]:
                        continue
                    edge = item.result.outer_position
                    if edge is None:
                        raise ValueError("The water anchor has no outer edge")
                    rows = [(anchor + edge, area) for anchor, area, _ in item.anchors()]
                    if state.state_id is not None and not rows:
                        # The selected film is exhausted on this terrace.
                        rows = [(state.surface_z, 1.0)]
                    weight = group.probability * state.probability
                    yield state.state_id, weight, tuple(rows)


def _placements(crystal, attachment, water, state_index):
    """Conditional water placements and probabilities for one optical stack."""
    profile = crystal.dwba.profile
    key = profile._input_key()
    cached = getattr(profile, "_water_placements", None)
    if key is not None and cached is not None and key == cached[0]:
        states = cached[1]
    else:
        # Detached copies of the same conditional parent resolve identical
        # absolute anchors. Cache them before selecting or normalizing a height.
        work = _dwba_work.get()
        token = _dwba_crystal_key(crystal) if work is not None else None
        shared = ("water_anchors", token)
        states = work.get(shared) if token is not None else None
        if states is None:
            states = tuple(_anchor_rows(crystal, attachment))
            if token is not None:
                size = sum(128 + 128 * len(row) for _, _, row in states)
                work.put(shared, states, size)
        profile._water_placements = key, states
    rows = []
    for index, probability, anchors in states:
        if state_index is not None:
            if index != state_index:
                continue
            probability = 1.0
        rows.extend((z, probability * area) for z, area in anchors)
    area = sum(weight for _, weight in rows)
    if area > 1 + 1e-10:
        raise ValueError("Water anchor coverage exceeds one")
    if area < 1 - 1e-10:
        # Keep the original incident water above unoccupied portions.
        original = getattr(water, "_placements", None) or ([0.0], [1.0])
        rows.extend(
            (water.pos_absolute + h, (1 - area) * p)
            for h, p in zip(*original, strict=True)
        )
    heights, probabilities = np.array(rows, dtype=float).T
    probabilities /= probabilities.sum()
    return heights, probabilities


def _water_models(crystal):
    return [
        c.water if isinstance(c, RoughSurface) else c
        for c in crystal.uc_surface_list
        if isinstance(c, WaterModel)
        or (isinstance(c, RoughSurface) and c.water is not None)
    ]


def _validate_water_width(crystal, attachment, modifiers, proposed=None):
    """Check the inherited RMS width in Å before committing a fit proposal."""
    water, = _water_models(crystal)
    parent = modifiers[attachment["layer"]]
    basis = (proposed or {}).get(parent.name, parent.basis)
    width = basis[parent.parameterLookup["roughness"]]
    if water.optical_reference == "sharp" and width:
        raise ValueError(
            "Sharp water requires zero parent roughness or share_interface=False"
        )
    return width


def _placed_water(crystal, source, state_index=None):
    """Return a local water record for the current model, preserving fit inputs."""
    attachment = crystal._optical_water_attachment
    if source.name != attachment["name"]:
        raise ValueError("Water attachment does not match the crystal's water")
    water = copy.copy(source)
    water.basis = source.basis.copy()
    if attachment["share_interface"]:
        _links(crystal._optical_modifiers.values(), attachment)
        width = _validate_water_width(crystal, attachment, crystal._optical_modifiers)
        if water.optical_reference not in (attachment["interface"], "sharp"):
            raise ValueError("Reattach water after changing its optical reference")
        if any(np.isin(p.indices, [0, 2]).any() for p in water.parameter_list()):
            raise ValueError(
                "Shared water inherits z and sigma_0. Use share_interface=False "
                "to fit them independently."
            )
        # The boundary is the equimolar reference plane. Adsorption and
        # molecular layering shift the physical onset relative to this plane.
        water.basis[0] = 0.0
        water.basis[2] = width * water.uc_area / water.volume
    water._placements = _placements(crystal, attachment, source, state_index)
    water.pos_absolute = 0.0
    if attachment["share_interface"]:
        water.pos_absolute = -water.reference_position
    return water


def _component(crystal, water, *, remove=False):
    """Append or undo the final WaterModel while keeping component indices stable."""
    if remove:
        if crystal.uc_surface_list[-1] is not water:
            raise ValueError("The added water no longer ends the component list")
        crystal.uc_surface_list = crystal.uc_surface_list[:-1]
        crystal.domains = crystal.domains[:-1]
        crystal.uc_stacking = crystal.uc_stacking[:-1]
    else:
        water.setReferenceUnitCell(crystal.reference_uc, crystal.reference_rotation)
        water.setEnergy(crystal.uc_bulk._E)
        crystal.uc_surface_list = [*crystal.uc_surface_list, water]
        crystal.domains = [*crystal.domains, [(np.eye(3), 1.0)]]
        level = max(crystal.uc_stacking, default=0) + 1
        crystal.uc_stacking = np.r_[crystal.uc_stacking, level]
    order = np.argsort(crystal.uc_stacking)
    crystal.uc_surface_list_ordered = np.array(crystal.uc_surface_list)[order]
    crystal.uc_stacking_ordered = crystal.uc_stacking[order]
    for attr in ("weights", "weights_0", "werrors"):
        values = getattr(crystal, attr)
        if values is not None:
            value = np.nan if attr == "werrors" else 1.0
            setattr(crystal, attr, values[:-1] if remove else np.r_[values, value])
    crystal._weights_parvalues = None
    crystal._werrors_parvalues = None


def attach_water(profile, water, *, anchor=None, share_interface=True):
    """Register or move the incident water at a layer's local outer edge in Å.

    Supply a new WaterModel or the same instance already owned by the crystal.
    Shared water follows the layer's roughness in Å. Independent water keeps
    the model's intrinsic fractional z and sigma_0. None detaches the link,
    removing only a component previously appended by this method.
    """
    crystal = profile._crystal
    previous = getattr(crystal, "_optical_water_attachment", None)
    existing = _water_models(crystal)
    if water is None:
        if not previous:
            return None
        if previous["added"]:
            _component(crystal, existing[0], remove=True)
        del crystal._optical_water_attachment
    else:
        if not isinstance(water, WaterModel):
            raise TypeError("Expected a WaterModel or None")
        if not (isinstance(anchor, tuple) and len(anchor) == 2 and anchor[1] == "top"):
            raise ValueError("Expected anchor=(layer_name, 'top')")
        if not isinstance(share_interface, bool):
            raise TypeError("share_interface must be a boolean")
        if crystal._stack_policy is not None or any(
            isinstance(c, SublatticeFilm) for c in crystal.uc_surface_list
        ):
            raise ValueError(
                "Optical water attachment requires an ordinary film or terrace stack"
            )
        if existing and (len(existing) != 1 or existing[0] is not water):
            raise ValueError("Use the existing water model on this crystal")
        if not existing:
            if getattr(water, "_surface_owner", None) is not None:
                raise ValueError("Water already belongs to a surface")
            if any(c.name == water.name for c in crystal.uc_surface_list):
                raise ValueError("Water needs a unique component name")
        attachment = dict(
            name=water.name,
            layer=anchor[0],
            share_interface=share_interface,
            added=not existing or bool(previous and previous["added"]),
            interface="erf" if water.optical_reference == "erf" else "tanh",
        )
        _links(profile.modifiers.values(), attachment)
        # Preflight the complete registration including water masks on a
        # detached copy. Invalid fits leave both the live list and water intact.
        probe = copy.deepcopy(crystal)
        if not existing:
            _component(probe, copy.deepcopy(water))
        probe._optical_water_attachment = attachment
        probe.dwba.profile.freeze().state_profiles()
        if not existing:
            _component(crystal, water)
        crystal._optical_water_attachment = attachment
    crystal.fit_metadata_cache = None
    crystal.dwba.clear_cache()
    return water
