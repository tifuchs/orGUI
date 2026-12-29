"""Named atomic selections and terminal parallel films.

Selections retain their parent's geometry. Sparse atomic records are assembled
only after structural placement, so an unoccupied plane still counts as a
structural layer. Lengths are Angstrom and profile indices are parent layers.
"""

import copy
import hashlib
import json
import pickle
import re
from collections.abc import Mapping
from dataclasses import replace
from dataclasses import asdict

import numpy as np

from .CTRutil import LinearFitFunctions


def _name(name, reserved=()):
    if (not isinstance(name, str) or not name or name != name.strip()
            or name in reserved or any(c in name for c in '\n\r#')
            or name.startswith('End') or '//' in name):
        raise ValueError(f'Invalid sublattice name {name!r}')


class Sublattice:
    """An indexed view of canonical atom sites with full parent geometry.

    Use :meth:`UnitCell.define_sublattices` to construct selections. Atom arrays
    are read-only snapshots; fit parameters and :meth:`set_atom_values` write
    through to the parent. Atomic indices in these methods are selection-local.
    """

    def __init__(self, parent, name, indices):
        self.parent = parent
        self.name = name
        self._set_indices(indices)
        self._topology = tuple(parent.names)
        self._registered = False

    def __setstate__(self, state):
        self.__dict__.update(state)
        self._indices.flags.writeable = False

    def _set_indices(self, indices):
        self._indices = np.asarray(indices, dtype=np.intp).copy()
        self._indices.flags.writeable = False

    @property
    def indices(self):
        """Return immutable canonical row indices; redefine to change membership."""
        return self._indices

    def __getattr__(self, key):
        if key.startswith('__') or 'parent' not in self.__dict__:
            raise AttributeError(key)
        return getattr(self.parent, key)

    def _validate(self):
        if (tuple(self.parent.names) != self._topology
                or len(self.parent.basis) != len(self._topology)):
            raise ValueError('Sublattice topology changed; redefine the partition')
        if (self._registered
                and getattr(self.parent, '_sublattices', {}).get(self.name)
                is not self):
            raise ValueError('Sublattice partition was replaced; '
                             'rebuild its Film branches')

    def _rows(self, atoms):
        self._validate()
        rows = np.atleast_1d(atoms)
        if (not np.issubdtype(rows.dtype, np.integer)
                or np.any(rows < 0) or np.any(rows >= len(self.indices))):
            raise ValueError('Invalid local sublattice atom indices')
        return self.indices[rows]

    @property
    def basis(self):
        """Return a read-only snapshot of the selected canonical atom rows."""
        self._validate()
        values = self.parent.basis[self.indices].copy()
        values.flags.writeable = False
        return values

    @property
    def names(self):
        """Return selected chemical species in local atom order."""
        self._validate()
        return [self.parent.names[i] for i in self.indices]

    def set_atom_values(self, atoms, parameters, values):
        """Write selected atomic fields through to the canonical parent.

        :param atoms: Local atom indices.
        :param parameters: Existing UnitCell field names, such as z or oDW.
        :param values: Values in the parent cell's established field units.
        """
        columns = [self.parent.parameterLookup[p] if isinstance(p, str) else p
                   for p in np.atleast_1d(parameters)]
        if any(p not in (1, 2, 3, 4, 5, 6) for p in columns):
            raise ValueError('Sublattice edits require atomic coordinates, '
                             'DW or occupancy')
        self.parent.basis[self._rows(atoms), columns] = values

    def addFitParameter(self, indexarray, limits=(-np.inf, np.inf), **kwargs):
        """Register an atomic parameter on canonical sites using local indices."""
        if isinstance(indexarray, dict):
            raise ValueError('Fit shared lattice geometry on the parent UnitCell')
        atoms, fields = indexarray
        return self.parent.addFitParameter(
            (self._rows(atoms), fields), limits, **kwargs)

    def addRelParameter(self, indexarray, factors, limits=(-np.inf, np.inf), **kwargs):
        """Register a relative atomic parameter using local atom indices."""
        atoms, fields = indexarray
        return self.parent.addRelParameter(
            (self._rows(atoms), fields), factors, limits, **kwargs)

    def domain_children(self):
        """Expose the canonical owner once to source traversal."""
        return {'parent': self.parent}

    def F_uc(self, h, k, ell):
        """Return selected-site amplitude in electrons at reference HKL (r.l.u.)."""
        cell = _select_cell(self.parent, self)
        return cell.F_uc(h, k, ell)

    def F_bulk(self, h, k, ell, atten=0):
        """Return the selected bulk amplitude in electrons at reference HKL."""
        return _select_cell(self.parent, self).F_bulk(h, k, ell, atten)

    def F_uc_bulk(self, h, k, ell, atten=0):
        """Return the selected bulk motif using the parent's attenuation units."""
        return _select_cell(self.parent, self).F_uc_bulk(h, k, ell, atten)

    def zDensity_G(self, z, h, k):
        """Return selected finite material density in electrons/Angstrom cubed."""
        return _select_cell(self.parent, self).zDensity_G(z, h, k)

    def zDensity_G_asbulk(self, z, h, k, noUC=30):
        """Return selected repeated bulk density; z is in Angstrom."""
        return _select_cell(self.parent, self).zDensity_G_asbulk(z, h, k, noUC)

    def optical_profile(self):
        """Return selected optical constants retaining all parent plane slots."""
        return _select_cell(self.parent, self, keep_geometry=True).optical_profile()

    def optical_profile_asbulk(self, noUC=30):
        """Return selected repeated bulk optics with parent plane geometry."""
        cell = _select_cell(self.parent, self, keep_geometry=True)
        return cell.optical_profile_asbulk(noUC)


def _define_sublattices(parent, definitions):
    if not isinstance(definitions, Mapping) or not definitions:
        raise ValueError('Sublattices require a nonempty name-to-indices mapping')
    count = len(parent.basis)
    parts = {}
    all_rows = []
    for name, rows in definitions.items():
        _name(name, ('bulk', 'film', 'surface', 'unitcell', 'uc'))
        rows = np.asarray(rows)
        if (rows.ndim != 1 or not len(rows)
                or not np.issubdtype(rows.dtype, np.integer)
                or np.any(rows < 0) or np.any(rows >= count)):
            raise ValueError(f'Invalid atom selection for {name!r}')
        parts[name] = Sublattice(parent, name, rows)
        all_rows.extend(rows.tolist())
    if sorted(all_rows) != list(range(count)):
        raise ValueError('Sublattices must form a disjoint, exhaustive atom partition')
    parent._sublattice_site_ids = np.arange(count)
    parent._sublattices = parts
    for part in parts.values():
        part._registered = True
    return parts.copy()


def _select_cell(cell, selection, *, keep_geometry=False):
    """Select provenance-tagged atoms after computing complete plane geometry."""
    selection._validate()
    tags = getattr(cell, '_sublattice_site_ids', None)
    if tags is None or len(tags) != len(cell.basis):
        raise ValueError('Generated material is missing sublattice site provenance')
    selected = selection.parent._sublattice_site_ids[selection.indices]
    rows = np.flatnonzero(np.isin(tags, selected))
    if not len(rows) and not keep_geometry:
        return None
    result = copy.copy(cell)
    if keep_geometry:
        # Empty structural planes are real optical intervals. Preserve their
        # actual template sites at zero occupancy, rather than manufacture
        # dummy atoms or infer slab edges from the remaining occupied planes.
        # Native DWBA packing omits these zero population atoms afterwards.
        result.basis = cell.basis.copy()
        omitted = np.ones(len(cell.basis), dtype=bool)
        omitted[rows] = False
        result.basis[omitted, 6] = 0.
        result._sublattice_optical_geometry = True
        return result
    for attr in ('basis', 'basis_0', '_basis_parvalues', 'errors',
                 '_errors_parvalues', 'f', 'dw_increase_constraint',
                 '_crystallinity_atom_layers', '_sublattice_site_ids'):
        values = getattr(cell, attr, None)
        if values is not None and len(values) == len(cell.basis):
            setattr(result, attr, np.asarray(values)[rows].copy())
    result.names = [cell.names[i] for i in rows]
    if hasattr(result, '_optical_plane_geometry'):
        labels = set(result._crystallinity_labels())
        result._optical_plane_geometry = {
            key: value for key, value in cell._optical_plane_geometry.items()
            if key in labels}
    for attr in ('_prepared_fit_basis', '_prepared_fit_states'):
        result.__dict__.pop(attr, None)
    # Retain structural plane thickness/origin metadata from the full source.
    # It cannot be inferred from a sparse branch's atom extrema.
    result._test_special_formfactors()
    return result


class _SublatticeBranch:
    def __init__(self, selection, film, surface):
        self.unitcell = selection
        self.film = film
        self.surface = surface
        self.name = selection.name

    def __getitem__(self, role):
        if role not in ('film', 'surface', 'unitcell'):
            raise KeyError(role)
        return getattr(self, role)

    def addFitParameter(self, indexarray, limits=(-np.inf, np.inf), **kwargs):
        """Fit a branch width or selected atomic field using Film syntax."""
        return self.film.addFitParameter(indexarray, limits, **kwargs)

    def addRelParameter(self, indexarray, factors, limits=(-np.inf, np.inf), **kwargs):
        """Fit a relative width or atomic field using Film syntax."""
        return self.film.addRelParameter(indexarray, factors, limits, **kwargs)

    def domain_children(self):
        """Return branch owners without another copy of the canonical parent."""
        return {'film': self.film, **({'surface': self.surface}
                                    if self.surface is not None else {})}


class SublatticeFilm:
    """Terminal parallel Film/surface branches sharing one epitaxial interface.

    :param branches: Ordered mapping of names to ``(Film, surface)`` pairs.
        Each Film must use a selection returned by ``define_sublattices``.
        Surface is None, PoissonSurface, or SkellamSurface with finite boundary.
    :param str name: Crystal component name.
    """

    def __init__(self, branches, *, name='film'):
        from .CTRfilm import Film, RoughSurface

        _name(name, ('bulk',))
        if not isinstance(branches, Mapping) or not branches:
            raise ValueError('SublatticeFilm requires named branches')
        self.name = name
        self.branches = {}
        self._parent = None
        for key, pair in branches.items():
            _name(key, ('film', 'surface', 'unitcell', 'uc'))
            film, surface = pair
            selection = getattr(film, '_sublattice_selection', None)
            if not isinstance(film, Film) or not isinstance(selection, Sublattice):
                raise TypeError('Each branch Film requires a named '
                                'sublattice selection')
            if key != selection.name:
                raise ValueError('Branch name must match its sublattice selection')
            if self._parent is None:
                self._parent = selection.parent
            if selection.parent is not self._parent:
                raise ValueError('All branches must share one parent UnitCell')
            if surface is not None:
                if (not isinstance(surface, RoughSurface)
                        or getattr(surface, '_sublattice_selection', None)
                        is not selection
                        or not surface._has_finite_boundary()
                        or surface.water is not None):
                    raise ValueError(
                        'Branch surface requires the same selection, '
                        'a finite boundary, and no attached water')
                if surface.crystallinity_profiles:
                    raise ValueError('Branch depth-dependent order is not supported')
            self.branches[key] = _SublatticeBranch(selection, film, surface)
        if set(self.branches) != set(self._parent._sublattices):
            raise ValueError('Every parent sublattice requires exactly one branch')
        self._validate()
        self._geometry_created = self._geometry_signature()

    def _validate(self):
        from .CTRfilm import Film, PoissonSurface, SkellamSurface, RoughSurface
        from .CTRuc import UnitCell

        if type(self._parent) is not UnitCell:
            raise TypeError('SublatticeFilm requires native atomic UnitCell sources')

        if set(self.branches) != set(getattr(self._parent, '_sublattices', {})):
            raise ValueError('Every parent sublattice requires exactly one branch')
        for name, branch in self.branches.items():
            selection, film, surface = branch.unitcell, branch.film, branch.surface
            if type(film) is not Film or (surface is not None and type(surface)
                                         not in (PoissonSurface, SkellamSurface)):
                raise TypeError('SublatticeFilm requires native Film '
                                'and surface models')
            for owner in (self._parent, film, surface):
                if owner is not None and any(method in vars(owner) for method in (
                        'F_uc', 'F_bulk', 'F_uc_bulk', 'F_uc_bulk_direct',
                        'split_in_layers', 'createLayers', 'stack_on', 'set_below')):
                    raise TypeError('Custom evaluators cannot be assembled as native '
                                    'sublattice material')
            selection._validate()
            if (name != selection.name or selection.parent is not self._parent
                    or film.unitcell is not self._parent
                    or getattr(film, '_sublattice_selection', None) is not selection):
                raise ValueError('Branch material must retain its canonical parent')
            if film.crystallinity_profiles:
                raise ValueError('Branch depth-dependent order is not supported')
            if surface is not None:
                if (not isinstance(surface, RoughSurface)
                        or getattr(surface, '_sublattice_selection', None)
                        is not selection
                        or surface._source_unitcell is not self._parent
                        or not surface._has_finite_boundary()
                        or surface.water is not None):
                    raise ValueError('Branch surface requires its canonical selection, '
                                     'a finite boundary, and no attached water')
                if surface.crystallinity_profiles:
                    raise ValueError('Branch depth-dependent order is not supported')

    def _geometry_signature(self):
        parent = self._parent
        return (parent.a.tobytes(), parent.alpha.tobytes(),
                tuple(parent.layerpos.items()), parent._explicit_layer_cycle,
                parent.basis[:, 7].tobytes(), parent.stacking_translation,
                np.asarray(parent.coherentDomainMatrix).tobytes(),
                np.asarray(parent.coherentDomainOccupancy).tobytes())

    def _refresh_domain_sources(self):
        for branch in self.branches.values():
            branch.film.set_ucs(self._parent)
            if branch.surface is not None:
                branch.surface.set_ucs(self._parent)
        self._geometry_created = self._geometry_signature()

    @property
    def unitcell(self):
        """Return the complete canonical parent material."""
        return self._parent

    @property
    def uc_area(self):
        """Return the common lateral cell area in Angstrom squared."""
        return self._parent.uc_area

    def __getitem__(self, key):
        if key in ('unitcell', 'uc'):
            return self._parent
        return self.branches[key]

    def _ipython_key_completions_(self):
        return list(self.branches)

    def domain_children(self):
        """Return canonical material and branch source owners."""
        return {'unitcell': self._parent, **self.branches}

    def setReferenceUnitCell(self, cell, rotMatrix=np.identity(3)):
        """Set the common reciprocal coordinate reference in r.l.u."""
        self._parent.setReferenceUnitCell(cell, rotMatrix)
        for branch in self.branches.values():
            branch.film.setReferenceUnitCell(cell, rotMatrix)
            if branch.surface is not None:
                branch.surface.setReferenceUnitCell(cell, rotMatrix)

    def setEnergy(self, energy):
        """Set the photon energy in eV on every source and generated cell."""
        self._parent.setEnergy(energy)
        for branch in self.branches.values():
            branch.film.setEnergy(energy)
            if branch.surface is not None:
                branch.surface.setEnergy(energy)

    def stack_on(self, below_loc, below_height, below_layer=-1,
                 below_state=None, below_component=None):
        """Bind the common incoming interface, with positions in Angstrom."""
        from .CTRfilm import EpitaxyInterface

        if not isinstance(below_component, EpitaxyInterface):
            raise ValueError('SublatticeFilm requires one incoming EpitaxyInterface')
        if below_component.uc_top is not self._parent:
            raise ValueError('Interface top must be the canonical sublattice parent')
        self._validate()
        if self._geometry_created != self._geometry_signature():
            self._refresh_domain_sources()
        self._incoming = (below_loc, below_height, below_layer, below_state,
                          below_component)

    def _parameter_owners(self):
        yield self._parent, False
        for branch in self.branches.values():
            yield branch.film, True
            if branch.surface is not None:
                yield branch.surface, True

    def getStartParamAndLimits(self, force_recalculate=False):
        """Return canonical atom and per-branch profile/width parameters once."""
        blocks = [LinearFitFunctions.getStartParamAndLimits(owner, force_recalculate)
                  if own else owner.getStartParamAndLimits(force_recalculate)
                  for owner, own in self._parameter_owners()]
        return tuple(np.concatenate(items) for items in zip(*blocks))

    @property
    def fitparnames(self):
        """Return parameter names in canonical-then-branch order."""
        return [p.name for p in self.parameter_list()]

    @property
    def priors(self):
        """Return priors in the same order as the fit vector."""
        return [prior for owner, own in self._parameter_owners()
                for prior in (LinearFitFunctions.priors.fget(owner) if own
                              else owner.priors)]

    def parameter_list(self):
        """Return canonical atom and branch-owned parameter objects."""
        return [p for owner, own in self._parameter_owners()
                for p in (LinearFitFunctions.parameter_list(owner) if own
                          else owner.parameter_list())]

    def _set_blocks(self, method, values):
        offset = 0
        for owner, own in self._parameter_owners():
            count = len(LinearFitFunctions.parameter_list(owner) if own
                        else owner.parameter_list())
            block = None if values is None else values[offset:offset+count]
            if own:
                getattr(LinearFitFunctions, method)(owner, block)
            else:
                getattr(owner, method)(block)
            offset += count
        if values is not None and offset != len(values):
            raise ValueError('Incorrect sublattice parameter vector length')

    def setFitParameters(self, values):
        """Apply canonical atom, width and surface parameters."""
        self._set_blocks('setFitParameters', values)

    def setLimits(self, values):
        """Set limits in canonical-then-branch order."""
        self._set_blocks('setLimits', values)

    def setFitErrors(self, values):
        """Set parameter errors, or clear all errors with None."""
        self._set_blocks('setFitErrors', values)

    def getFitErrors(self):
        """Return canonical and branch-owned parameter errors."""
        return np.concatenate([LinearFitFunctions.getFitErrors(owner) if own
                               else owner.getFitErrors()
                               for owner, own in self._parameter_owners()])

    def clearParameters(self):
        """Clear fit definitions without altering atomic membership."""
        for owner, own in self._parameter_owners():
            if own:
                LinearFitFunctions.clearParameters(owner)
            else:
                owner.clearParameters()

    def updateFromParameters(self):
        """Apply stored parameter values to their canonical owners."""
        for owner, own in self._parameter_owners():
            if own:
                LinearFitFunctions.updateFromParameters(owner)
            else:
                owner.updateFromParameters()

    def parametersToDict(self):
        """Serialize fit definitions and validate their structural ownership."""
        return {'parent': self._parent.parametersToDict(),
                'branches': {name: {
                    'atoms': branch.unitcell.indices.copy(),
                    'endpoint_layers': branch.film.endpoint_layers,
                    'surface_type': (None if branch.surface is None else
                                     type(branch.surface).__name__),
                    'height_boundary': (None if branch.surface is None else
                                        asdict(branch.surface.boundary)),
                    'height_support': (None if branch.surface is None else
                                       asdict(branch.surface.height_support)),
                    'film': LinearFitFunctions.parametersToDict(branch.film),
                    'surface': (None if branch.surface is None else
                                LinearFitFunctions.parametersToDict(branch.surface))}
                    for name, branch in self.branches.items()}}

    def parametersFromDict(self, values, override_values=True):
        """Restore fit definitions only onto the same branch partition."""
        if list(values['branches']) != list(self.branches):
            raise ValueError('Fit settings refer to different sublattice branches')
        current = self.parametersToDict()['branches']
        for name, branch in self.branches.items():
            spec = values['branches'][name]
            if not np.array_equal(spec['atoms'], branch.unitcell.indices):
                raise ValueError('Fit settings refer to different atom memberships')
            if (spec['surface'] is None) != (branch.surface is None):
                raise ValueError('Fit settings refer to a different surface topology')
            expected = current[name]
            for key in ('endpoint_layers', 'surface_type', 'height_boundary',
                        'height_support'):
                if spec.get(key) != expected[key]:
                    raise ValueError('Fit settings refer to a different branch ' + key)
        self._parent.parametersFromDict(values['parent'], override_values)
        for name, branch in self.branches.items():
            spec = values['branches'][name]
            LinearFitFunctions.parametersFromDict(
                branch.film, spec['film'], override_values)
            if branch.surface is not None:
                LinearFitFunctions.parametersFromDict(
                    branch.surface, spec['surface'], override_values)

    def toStr(self, showErrors=True):
        """Serialize one parent atom table and nested branch definitions."""
        self._validate()
        from dataclasses import asdict

        lines = ['SublatticeFilmV1', 'ParentUnitCell ' + self._parent.name,
                 self._parent.toStr(showErrors), 'EndParentUnitCell']
        for name, branch in self.branches.items():
            film, surface = branch.film, branch.surface
            lines.extend(['Sublattice ' + name,
                          'atoms: ' + ' '.join(map(str, branch.unitcell.indices)),
                          'Film', 'Termination/layers',
                          ('nominal ' + film._basis_to_str(showErrors)
                           if film.endpoint_layers is None else
                           f'fixed {film.endpoint_layers}'),
                          'layer_behavior: ' + film.layer_behavior,
                          film._stacking_metadata_to_str().rstrip(), 'EndFilm'])
            if surface is not None:
                lines.extend(['Surface ' + type(surface).__name__,
                              'boundary: ' + json.dumps(asdict(surface.boundary)),
                              'height_support: ' + json.dumps(
                                  asdict(surface.height_support)),
                              surface.parameterOrder, surface._basis_to_str(showErrors),
                              'layer_behavior: ' + surface.layer_behavior,
                              surface._stacking_metadata_to_str().rstrip(),
                              'EndSurface'])
            lines.append('EndSublattice')
        lines.append('EndSublatticeFilm')
        return '\n'.join(lines) + '\n'

    @classmethod
    def fromStr(cls, text):
        """Read a versioned nested sublattice component (without its header)."""
        from .CTRuc import UnitCell
        from .CTRfilm import (
            Film, FiniteFilmBoundary, PoissonSurface, SkellamSurface,
            _parse_layer_transition,
        )
        from .CTRdistributions import HeightSupport

        lines = [line for line in text.strip().splitlines() if line.strip()]
        if lines.pop(0) != 'SublatticeFilmV1':
            raise ValueError('Unsupported sublattice component version')
        header = lines.pop(0)
        if not header.startswith('ParentUnitCell '):
            raise ValueError('Missing sublattice parent cell')
        end = lines.index('EndParentUnitCell')
        parent = UnitCell.fromStr('\n'.join(lines[:end]))
        parent.name = header.split(' ', 1)[1]
        lines = lines[end+1:]
        specs = {}
        while lines and lines[0] != 'EndSublatticeFilm':
            header = lines.pop(0)
            if not header.startswith('Sublattice '):
                raise ValueError('Expected a sublattice definition')
            name = header.split(' ', 1)[1]
            if name in specs:
                raise ValueError('Duplicate sublattice definition')
            end = lines.index('EndSublattice')
            specs[name] = lines[:end]
            lines = lines[end+1:]
        if lines != ['EndSublatticeFilm']:
            raise ValueError('Missing sublattice film terminator or trailing data')
        memberships = {name: [int(v) for v in spec[0].removeprefix('atoms: ').split()]
                       for name, spec in specs.items()}
        stored = getattr(parent, '_sublattices', {})
        if (set(stored) != set(memberships) or any(
                not np.array_equal(stored[name].indices, rows)
                for name, rows in memberships.items())):
            raise ValueError('Branch memberships conflict with parent metadata')
        parts = parent.define_sublattices(memberships)
        branches = {}
        for name, spec in specs.items():
            if len(spec) < 3 or not spec[0].startswith('atoms: ') or spec[1] != 'Film':
                raise ValueError('Malformed sublattice branch definition')
            film_end = spec.index('EndFilm')
            # Reuse the native Film parser for width, endpoint and transitions.
            body_lines = spec[2:film_end]
            behavior = [line.split(': ', 1)[1] for line in body_lines
                        if line.startswith('layer_behavior: ')]
            body = '\n'.join(line for line in body_lines
                             if not line.startswith('layer_behavior: '))
            film = Film.fromStr(body + '\nUnitCell parent\n' + parent.toStr(),
                                model_version=2)
            film._sublattice_selection = parts[name]
            film.set_ucs(parent)
            film._initialize_layer_stacking({
                'layer_behavior': behavior[0] if behavior else 'select',
                'layer_transition': _parse_layer_transition(body)})
            surface = None
            remainder = spec[film_end+1:]
            if remainder:
                surface_end = remainder.index('EndSurface')
                kind = remainder[0].removeprefix('Surface ')
                kinds = {'SkellamSurface': SkellamSurface,
                         'PoissonSurface': PoissonSurface}
                if kind not in kinds or not remainder[1].startswith('boundary: '):
                    raise ValueError('Unsupported sublattice surface model or boundary')
                raw_boundary = remainder[1].removeprefix('boundary: ')
                boundary = (FiniteFilmBoundary() if raw_boundary == 'finite' else
                            FiniteFilmBoundary(**json.loads(raw_boundary)))
                support = HeightSupport(**json.loads(
                    remainder[2].removeprefix('height_support: ')))
                surface = kinds[kind](
                    parts[name], height_support=support,
                    boundary=boundary,
                    layer_transition=_parse_layer_transition('\n'.join(remainder)))
                behavior = [line.split(': ', 1)[1] for line in remainder[5:surface_end]
                            if line.startswith('layer_behavior: ')]
                if behavior:
                    surface.layer_behavior = behavior[0]
                # Native standalone serializers use .17g with optional errors.
                value_line = remainder[4]
                if '+-' in value_line:
                    pairs = [list(map(float, pair.split('+-')))
                             for pair in re.findall(r'\(([^)]+)\)', value_line)]
                    basis, errors = np.asarray(pairs).T
                else:
                    basis, errors = list(map(float, value_line.split())), None
                surface.basis = np.asarray(basis)
                surface.basis_0 = surface.basis.copy()
                surface.errors = errors
                surface._make_profile()  # Validate field count and domain.
                if surface_end != len(remainder)-1:
                    raise ValueError('Trailing surface data')
            branches[name] = film, surface
        return cls(branches)


class _SublatticeStatePlan:
    """Compile parallel marginal fronts into a single native atomic material.

    Common geometry and lower reference closure are generated once. Full
    structural inventories establish front indices before sparse site selection.
    No scattering or optical formula is implemented here.
    """

    _prepared_material = True
    _parallel_material = True

    def __init__(self, crystal, *, component):
        from .CTRfilm import SkellamSurface
        from ._CTRsurface_states import _SurfaceStatePlan, _copy_geometry

        memo = {id(crystal.dwba): None}
        self.source = copy.deepcopy(crystal, memo)
        _copy_geometry(crystal, self.source)
        source = self.source
        source.apply_stacking(_surface_heights={})
        self.component = source[component]
        self._prepared_material = self.component.unitcell._fit_cacheable()
        # Reusing a rod snapshot requires the same native-source certificate
        # for the lower material as for the selected parent. An arbitrary
        # callback is not a calculator-independent atomic descriptor.
        from .CTRfilm import Film, EpitaxyInterface, PoissonSurface
        from .CTRuc import UnitCell
        from ._CTRdomains import _walk_sources

        seen = set()
        for _, owner in _walk_sources(source):
            if id(owner) in seen:
                continue
            seen.add(id(owner))
            if (type(owner) not in (UnitCell, Film, EpitaxyInterface, PoissonSurface,
                                    SkellamSurface, SublatticeFilm, _SublatticeBranch)
                    or any(method in vars(owner) for method in (
                        'F_uc', 'F_bulk', 'F_uc_bulk', 'F_uc_bulk_direct',
                        'split_in_layers', 'createLayers', 'createInterfaceCells',
                        'stack_on', 'set_below'))):
                raise TypeError('SublatticeFilm requires a native atomic lower stack')
            if type(owner) is UnitCell and not owner._fit_cacheable():
                self._prepared_material = False
        ordered = list(source.uc_surface_list_ordered)
        prefix = ordered[:-1]
        group = self.component
        self.plans = {}
        self._selected_cells = {}
        geometries = {}
        profiles = {}
        for name, branch in group.branches.items():
            film = branch.film
            surface = branch.surface
            film.name = group.name
            if surface is None:
                # The deterministic zero-change profile is the exact sharp limit.
                surface = SkellamSurface(group.unitcell)
            surface.name = group.name + '.surface'
            if surface.boundary.films not in (None, (group.name,), [group.name]):
                raise ValueError('A branch may remove only its own terminal material')
            surface.boundary = replace(surface.boundary, films=(group.name,))
            geometry_key = (tuple(film.basis), film.endpoint_layers,
                            film.layer_behavior, film._stacking_metadata_to_str(),
                            surface.layer_behavior, surface._stacking_metadata_to_str())
            profile_key = (geometry_key, type(surface), tuple(surface.basis),
                           repr(surface.boundary), repr(surface.height_support),
                           repr(surface._profile_settings()))
            if profile_key in profiles:
                self.plans[name] = profiles[profile_key]
                continue
            if geometry_key in geometries:
                # Front distributions do not change the incoming geometry,
                # finite inventory or the generated native termination bank.
                # Share those immutable arrays, retaining each profile's class,
                # parameters and support controls on a separate surface object.
                template = geometries[geometry_key]
                bound_surface = object.__new__(type(surface))
                bound_surface.__dict__ = template.surface.__dict__.copy()
                for attr in ('basis', 'basis_0', 'errors', 'profile', 'height_support',
                             '_boundary', 'parameters'):
                    setattr(bound_surface, attr, getattr(surface, attr))
                bound_surface._basis_created = surface.basis.copy()
                plan = copy.copy(template)
                plan.surface = bound_surface
                plan.profile = bound_surface._make_profile()
                plan.exposure_policy = bound_surface.boundary.exposure_policy
                self.plans[name] = profiles[profile_key] = plan
                continue
            film.stack_on(*group._incoming[:3], below_state=group._incoming[3],
                          below_component=group._incoming[4])
            surface.stack_on(film.stacking_loc_absolute, film.stacking_height_absolute,
                             film.end_layer_number, below_state=film.layer_state,
                             below_component=film)
            surface.setReferenceUnitCell(source.reference_uc, source.reference_rotation)
            surface.setEnergy(source.uc_bulk._E)
            # Share placed immutable prefix geometry, not another substrate copy.
            shadow = copy.copy(source)
            shadow.uc_surface_list = [*prefix, film, surface]
            shadow.uc_surface_list_ordered = np.array(shadow.uc_surface_list)
            shadow.uc_stacking = np.arange(len(prefix)+2)
            shadow.uc_stacking_ordered = shadow.uc_stacking.copy()
            shadow._stack_policy = None
            indices = [source.uc_surface_list.index(c) for c in prefix]
            index = source.uc_surface_list.index(group)
            shadow.weights = np.r_[source.weights[indices], source.weights[index],
                                   source.weights[index]]
            shadow.weights_0 = shadow.weights.copy()
            shadow.domains = [source.domains[i] for i in [*indices, index, index]]
            shadow._selected_placements = source._selected_placements.copy()
            if group.name in shadow._selected_placements:
                shadow._selected_placements[surface.name] = (
                    shadow._selected_placements[group.name])
            shadow._inc_ready_stack_id = None
            shadow._dwba_state = None
            # Copy only the DWBA experiment geometry, not its snapshots.
            _copy_geometry(source, shadow)
            plan = _SurfaceStatePlan(shadow, surface=surface.name, _source=shadow,
                                     _already_stacked=True)
            self.plans[name] = plan
            geometries[geometry_key] = plan
            profiles[profile_key] = plan
        self._compiled = {}

    def _select(self, record, selection, *, optical=False):
        key = id(record.cell), selection.name, optical
        if key not in self._selected_cells:
            self._selected_cells[key] = _select_cell(
                record.cell, selection, keep_geometry=optical)
        cell = self._selected_cells[key]
        if cell is None:
            return None
        # The atomic source owns the geometry, while the component retains the
        # existing interface/film decomposition. Surface terms belong to film.
        surface_term = record.role in {'growth', 'termination', 'termination_reference'}
        return replace(record, cell=cell,
                       owner=(self.component.name, selection.name),
                       role='sublattice_surface' if surface_term else record.role,
                       interval=((self.component.name, *record.interval)
                                 if surface_term else record.interval))

    def _branch_groups(self):
        """Group sites with identical geometry and height distributions."""
        combined = {}
        for name, plan in self.plans.items():
            combined.setdefault(id(plan), (plan, []))[1].append(name)
        for plan, names in combined.values():
            if len(names) == len(self.plans):
                selection = None
            elif len(names) == 1:
                selection = self.component.branches[names[0]].unitcell
            else:
                rows = sorted(i for name in names
                              for i in self.component.branches[name].unitcell.indices)
                selection = Sublattice(self.component.unitcell, repr(names), rows)
            yield plan, selection, len(names) / len(self.plans)

    def _records(self, *, optical=False):
        first = next(iter(self.plans.values()))
        yield from first._protected
        for plan, selection, _ in self._branch_groups():
            _, indices, probabilities, _ = plan._snapshot()
            for record in plan._weighted_kinematic_records(indices, probabilities):
                if record.owner not in plan.films:
                    continue
                if selection is None:
                    surface_term = record.role in {
                        'growth', 'termination', 'termination_reference'}
                    selected = replace(
                        record, owner=self.component.name,
                        role='sublattice_surface' if surface_term else record.role,
                        interval=((self.component.name, *record.interval)
                                  if surface_term else record.interval))
                else:
                    selected = self._select(record, selection, optical=optical)
                if selected is not None:
                    yield selected

    def _average(self, *, combine_placements=False, optical=False):
        key = bool(combine_placements), optical
        if key not in self._compiled:
            template = next(iter(self.plans.values()))
            self._compiled[key] = template._crystal(
                self._records(optical=optical), combine_placements=combine_placements)
        return self._compiled[key]

    def _source_components(self, result):
        from .CTRcalc import KinematicAmplitudeResult, KinematicComponentAmplitude

        values = {c.name: c.amplitude for c in result.components}
        components = tuple(KinematicComponentAmplitude(
            i, c.name, values.get(c.name, np.zeros_like(result.bulk)))
            for i, c in enumerate(self.source.uc_surface_list))
        return KinematicAmplitudeResult(result.bulk, components, result.total)

    def _evaluate_kinematic(self, h, k, ell, *, prepared=None):
        average = self._average(combine_placements=True)
        if prepared is not None:
            prepared[self.source._inc_selection] = self, average
        return self._source_components(average.evaluate_kinematic(h, k, ell))

    def _profile_key(self, plan, selection, indices, fraction):
        """Identify the unweighted native material for a branch's height bank."""
        if not self._prepared_material:
            return None
        # The protected prefix, retained ranks, growth and terminal
        # replacements determine the physical states. Their probabilities
        # are intentionally absent so rate fits can reweight the same bank.
        source = plan.source
        material = (
            source.uc_bulk, source.reference_uc, source.reference_rotation,
            source.dwba.orientation, source._selected_placements, plan.domains,
            plan._protected, plan._scattering_records, plan._scattering_ranks,
            plan.minimum, indices, fraction,
            None if selection is None else (
                selection.indices, selection.parent._sublattice_site_ids),
            tuple(plan._growth_record(i) for i in range(int(max(indices)))),
            tuple(tuple(plan._termination_records(int(i))) for i in indices),
        )
        try:
            return hashlib.blake2b(pickle.dumps(material, protocol=5),
                                   digest_size=32).digest()
        except (pickle.PicklingError, AttributeError, TypeError):
            return None

    def _branch_profiles(self, plan, selection, fraction, indices):
        from .CTRopticalfit import _profile

        # Reuse common cells during the first construction of this bank.
        cells = {}
        for index in indices:
            if selection is None:
                crystal = plan.state(int(index)).crystal
            else:
                _, retained, extra, _ = plan._selected_material(index)
                selected = [self._select(r, selection, optical=True)
                            for r in (*retained, *extra)]
                crystal = plan._crystal([*plan._protected, *selected])
            # Merging dilute slabs of a partial selection can erase
            # boundaries needed by the other sites on the same plane.
            tolerances = None if selection is None else (None, None)
            with crystal.dwba.batch() as state:
                state._batch_profiles = cells
                atoms, atomic, grid = state._atomic_model_snapshot(
                    tolerances=tolerances)
            if selection is not None:
                # Sum selected sites and average the common lower material
                # on this grid. Omitting the film would shift the last
                # protected interface.
                mask = [getattr(r.cell, '_sublattice_optical_geometry', False)
                        for r in atoms]
                sites = atomic.reference_shares[mask, ::-1].sum(axis=0)
                values = grid.values[:, 1:] + (1 / fraction - 1) * sites
                grid = _profile(grid.z, values, grid.boundaries, grid.periodic_layers)
            yield grid

    def _optical_snapshot(self, cache=None):
        from ._CTRincoherent_dwba import _regrid_model
        from .CTRopticalfit import _average_terraces

        # Sum the marginal mean profiles, without assuming joint heights.
        # Each branch includes the same substrate and protected material.
        average = self._average(optical=True)
        records, model, parent = average.dwba._atomic_model_snapshot()
        profiles = []
        updated = {}
        for plan, selection, fraction in self._branch_groups():
            _, indices, masses, _ = plan._snapshot()
            active = masses > 0
            indices = indices[active]
            key = self._profile_key(plan, selection, indices, fraction)
            bank = cache.get(key) if cache is not None else None
            if bank is None:
                bank = tuple(self._branch_profiles(plan, selection, fraction, indices))
            if key is not None:
                updated[key] = bank
            probabilities = masses[active] / np.sum(masses)
            profiles.extend(zip(fraction * probabilities, bank, strict=True))
        if cache is not None:
            # Bound memory to the last set of populated branches.
            cache.clear()
            cache.update(updated)
        grid = _average_terraces(parent, profiles)
        return records, _regrid_model(model, parent, grid.z), grid

    def _snapshot(self):
        raise ValueError('Parallel sublattices require an explicit joint height '
                         'model; no single surface-height distribution exists')

    def state(self, indices):
        """Materialize a complete configuration from an explicit branch map."""
        if not isinstance(indices, Mapping) or set(indices) != set(self.plans):
            raise ValueError('Supply one explicit height index for every sublattice')
        template = next(iter(self.plans.values()))
        records = list(template._protected)
        for name, plan in self.plans.items():
            _, retained, extra, _ = plan._selected_material(indices[name])
            for record in [*retained, *extra]:
                selected = self._select(record, self.component.branches[name].unitcell,
                                        optical=True)
                if selected is not None:
                    records.append(selected)
        return template._crystal(records)

    def statistics(self):
        from ._CTRsurface_states import _inventory

        result = {}
        for name, plan in self.plans.items():
            # Geometry moments use the complete parent ladder. Inventories use
            # selected atomic populations, not the parent chemical formula.
            stats = plan.statistics()
            selection = self.component.branches[name].unitcell

            def inventory(records):
                chosen = [self._select(r, selection) for r in records
                          if r.owner in plan.films]
                return _inventory((r for r in chosen if r is not None),
                                  self.source.reference_area).get(
                                      (self.component.name, name), {})

            stats['initial_inventory'] = inventory(plan._removable)
            _, indices, probabilities, _ = plan._snapshot()
            remaining = {}
            for index, probability in zip(indices, probabilities):
                _, records, extra, _ = plan._selected_material(index)
                for species, value in inventory([*records, *extra]).items():
                    remaining[species] = remaining.get(species, 0.) + probability*value
            stats['remaining_inventory'] = remaining
            # Full-parent inventory diagnostics do not describe a selected branch.
            for key in ('added_inventory', 'removed_inventory',
                        'exposed_owner_probabilities'):
                stats.pop(key, None)
            result[name] = stats
        return result
