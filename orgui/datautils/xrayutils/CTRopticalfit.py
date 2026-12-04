"""Fit additive, laterally averaged material on a frozen CTR optical model."""

from __future__ import annotations

import copy
from dataclasses import dataclass

import numpy as np

from . import CTRoptics
from ._CTRoptical_modifiers import FilmGain, Layer
from ._CTRoptical_snapshot import freeze_model


@dataclass(frozen=True)
class RenderedState:
    """Optics of one physical state, with its joint footprint probability."""

    domain_id: tuple
    state_id: object
    probability: float
    baseline: CTRoptics.StratifiedProfile
    total: CTRoptics.StratifiedProfile
    extra_rho: np.ndarray
    extra_optics: np.ndarray
    phase_origin: float


def _grid(edges, original=()):
    """Keep the frozen interfaces when two edges have no useful intervening slab."""
    base = np.asarray(original, dtype=float)
    all_edges = np.unique(np.concatenate([base, *edges]))
    # Independent state assembly can put nominally coincident interfaces one
    # ulp apart. A native slab needs a representable center strictly inside.
    if len(all_edges) > 1:
        close = np.diff(all_edges) <= 8 * np.spacing(
            np.maximum(1.0, np.maximum(np.abs(all_edges[:-1]), np.abs(all_edges[1:])))
        )
        if np.any(close):
            starts = np.r_[0, np.flatnonzero(~close) + 1]
            ends = np.r_[starts[1:], len(all_edges)]
            picked = []
            for start, end in zip(starts, ends):
                block = all_edges[start:end]
                old = base[(base >= block[0]) & (base <= block[-1])]
                picked.extend(old if len(old) else block[:1])
            all_edges = np.asarray(picked)
    z = np.r_[
        all_edges[0] - max(1.0, abs(all_edges[0]) * 1e-12),
        all_edges[:-1] + 0.5 * np.diff(all_edges),
        all_edges[-1] + max(1.0, abs(all_edges[-1]) * 1e-12),
    ]
    return all_edges, z


def _readonly(array):
    array.setflags(write=False)
    return array


def _profile(z, optics, edges):
    return CTRoptics.StratifiedProfile(
        _readonly(np.column_stack([z, optics])), _readonly(edges)
    )


def _identity(profile):
    # Solver and phase depend on the true boundaries and optical constants.
    return profile.boundaries.tobytes(), profile.values[:, 1:].tobytes()


def _state_key(state):
    films = tuple(
        (
            name,
            film.rho.tobytes(),
            film.delta_beta.tobytes(),
            tuple(film.material_optics),
            film.material_density,
            film.top,
            film.bottom,
            tuple(film.growth_heights),
            tuple(film.growth_weights),
        )
        for name, film in sorted(state.films.items())
    )
    return _identity(state.profile), state.surface_z, films


def _render_state(state, modifiers, step):
    baseline = state.profile
    pieces = [piece for mod in modifiers for piece in mod.additions(state)]
    gains = [
        (state.films[m.name], m.basis[0])
        for m in modifiers
        if isinstance(m, FilmGain) and m.basis[0] and np.any(state.films[m.name].rho)
    ]
    if not pieces and not gains:
        return (
            baseline,
            _readonly(np.zeros(len(baseline.z))),
            _readonly(np.zeros_like(baseline.values[:, 1:])),
        )
    edges, z = _grid([shape.edges(step) for shape, _, _ in pieces], baseline.boundaries)
    row = np.searchsorted(baseline.boundaries, z)
    rho = np.zeros(len(z))
    optical = np.zeros((len(z), 2))
    for film, gain in gains:
        rho += gain * film.rho[row]
        optical += gain * film.delta_beta[row]
    for shape, density, optics in pieces:
        added = density * shape.averages(edges)
        rho[1:-1] += added
        optical[1:-1] += added[:, None] * optics
    return (
        _profile(z, baseline.values[row, 1:] + optical, edges),
        _readonly(rho),
        _readonly(optical),
    )


def _common_profile(group, states):
    if group.optical_reference == "single":
        return states[0].total
    edited = [
        (s, st.probability)
        for s, st in zip(states, group.states)
        if s.total is not s.baseline and np.any(s.extra_optics)
    ]
    if not edited:
        return group.common
    edges, z = _grid([s.total.boundaries for s, _ in edited], group.common.boundaries)
    optical = group.common.values[
        np.searchsorted(group.common.boundaries, z), 1:
    ].copy()
    for state, weight in edited:
        optical += (
            weight * state.extra_optics[np.searchsorted(state.total.boundaries, z)]
        )
    return _profile(z, optical, edges)


class OpticalProfileModel:
    """Frozen crystal optics plus directly fitted excess electron density.

    Use :meth:`from_model` to preserve the fitted crystal's domain and height
    populations. Lengths in the modifier API are Angstrom, density is e/Å³.
    """

    has_coherent_amplitude = False

    def __init__(self, snapshot, *, slice_width=0.5):
        self.snapshot = snapshot
        self.domain_id = None
        self.slice_width = slice_width
        self.modifiers = {}
        self._render_key = None
        self._groups = ()
        self._amplitudes = {}
        self._stack_keys = {}
        # Numeric fingerprints are computed once. Keep only compact IDs when
        # distinct domain labels share the same profile and material state.
        keys = {}
        self._state_ids = []
        for group in snapshot.groups:
            ids = []
            for state in group.states:
                ids.append(keys.setdefault(_state_key(state), len(keys)))
            self._state_ids.append(ids)

    @classmethod
    def from_model(cls, model, *, domain_id=None, slice_width=0.5):
        """Snapshot the selected fitted domain ensemble; maximum smooth slice in Å."""
        optical = cls(freeze_model(model, domain_id=domain_id), slice_width=slice_width)
        optical.domain_id = copy.deepcopy(domain_id)
        return optical

    @classmethod
    def from_crystal(cls, crystal, **options):
        """Snapshot a bare coherent crystal using its declared domain populations."""
        return cls.from_model(crystal, **options)

    def __deepcopy__(self, memo):
        other = copy.copy(self)
        memo[id(self)] = other
        other.modifiers = copy.deepcopy(self.modifiers, memo)
        other._groups, other._render_key = (), None
        other._amplitudes, other._stack_keys = {}, {}
        return other

    @property
    def slice_width(self):
        """Return the target smooth-slab thickness in Å of fully occupied material."""
        return self._slice_width

    @slice_width.setter
    def slice_width(self, value):
        width = float(value)
        if not np.isfinite(width) or width <= 0.0:
            raise ValueError("slice_width must be positive and finite (Å)")
        self._slice_width = width

    @property
    def energy_eV(self):
        """Return frozen X-ray photon energy in eV."""
        return self.snapshot.energy_eV

    @property
    def reference_001(self):
        """Return the reference (001) wavevector in the laboratory, in Å⁻¹."""
        return self.snapshot.reference_001

    @property
    def has_water(self):
        """Return whether the frozen CTR model includes water."""
        return self.snapshot.has_water

    @property
    def ambient_wave_number(self):
        """Return the ambient real wave number in Å⁻¹ for the fit geometry."""
        k0 = 2 * np.pi * self.energy_eV / (1000.0 * CTRoptics.HC_KEV_ANGSTROM)
        return k0 * (1.0 - self.snapshot.groups[0].common.delta[-1])

    def _register(self, modifier):
        if not isinstance(modifier.name, str) or not modifier.name.strip():
            raise ValueError("Optical modifiers need a nonempty name")
        if modifier.name in self.modifiers:
            raise ValueError(f"Duplicate optical modifier {modifier.name!r}")
        self.modifiers[modifier.name] = modifier
        self._render_key = None
        return modifier

    def _check_film(self, name):
        if any(name not in s.films for g in self.snapshot.groups for s in g.states):
            raise ValueError(f"No unique frozen film source named {name!r}")

    def augment_film(
        self, name, *, density_gain=0.0, extension=0.0, extension_roughness=0.0
    ):
        """Increase film density by a fraction and add outward growth in Å.

        Extension and its roughness are the mean and standard deviation of
        local added thickness over surviving film. Zero mean disables growth.
        """
        self._check_film(name)
        return self._register(
            FilmGain(name, density_gain, extension, extension_roughness)
        )

    def add_layer(
        self,
        name,
        *,
        anchor,
        thickness,
        electron_density,
        material,
        offset=0.0,
        roughness=0.0,
    ):
        """Add a Gaussian-smoothed slab of density in e/Å³ and lengths in Å.

        Use ``(film_name, 'top'|'bottom')`` for a film-linked cap or
        ``'surface'`` for a blanket cap at each state's exposed solid surface.
        Material is a frozen film name or a pair of optical factors
        (delta,beta) per e/Å³ for the snapshot energy.
        """
        if anchor == "surface":
            if any(s.surface_z is None for g in self.snapshot.groups for s in g.states):
                raise ValueError(
                    "Blanket cap requires a defined physical surface in every state"
                )
        else:
            if (
                not isinstance(anchor, tuple)
                or len(anchor) != 2
                or anchor[1] not in ("top", "bottom")
            ):
                raise ValueError(
                    "anchor must be 'surface' or a (film, 'top'/'bottom') pair"
                )
            self._check_film(anchor[0])
        if isinstance(material, str):
            self._check_film(material)
        else:
            material = np.array(material, dtype=float)
            if (
                material.shape != (2,)
                or not np.all(np.isfinite(material))
                or material[1] < 0.0
            ):
                raise ValueError(
                    "material must specify finite (delta,beta) per e/Å³ and beta >= 0"
                )
        return self._register(
            Layer(
                name, anchor, material, offset, thickness, electron_density, roughness
            )
        )

    def getStartParamAndLimits(self, force_recalculate=False):  # noqa: N802
        """Collect start, lower and upper values in modifier registration order."""
        blocks = [
            m.getStartParamAndLimits(force_recalculate) for m in self.modifiers.values()
        ]
        if not blocks:
            return (np.empty(0), np.empty(0), np.empty(0))
        return tuple(np.concatenate(column) for column in zip(*blocks))

    def getInitialParameters(self, force_recalculate=False):  # noqa: N802
        """Return the current registered optical parameter vector."""
        return self.getStartParamAndLimits(force_recalculate)[0]

    @property
    def fitparnames(self):
        """Return modifier fit parameter names in vector order."""
        return [name for m in self.modifiers.values() for name in m.fitparnames]

    @property
    def priors(self):
        """Return the fitted modifiers' priors in vector order."""
        return [prior for m in self.modifiers.values() for prior in m.priors]

    def parameter_list(self):
        """Return the registered fit parameters in vector order."""
        return [param for m in self.modifiers.values() for param in m.parameter_list()]

    def _split(self, values):
        values = np.asarray(values, dtype=float)
        sizes = [len(m.parameter_list()) for m in self.modifiers.values()]
        if values.shape != (sum(sizes),):
            raise ValueError("Optical fit parameter vector has incorrect length")
        return np.split(values, np.cumsum(sizes)[:-1])

    def setParameters(self, values):  # noqa: N802
        """Validate a full parameter proposal before applying it to modifiers."""
        blocks = self._split(values)
        for mod, x in zip(self.modifiers.values(), blocks):
            # Relative parameters may link multiple fields. Validate their
            # resulting physical basis as well as the registered bounds.
            if not np.all(np.isfinite(x)):
                raise ValueError("Fit parameters must be finite")
            basis = mod.basis_0.copy()
            for par, value in zip(mod.parameter_list(), x):
                if not par.limits[0] <= value <= par.limits[1]:
                    raise ValueError(f"Parameter {par.name} lies outside its limits")
                if par.factors is None:
                    basis[par.indices] = value
                else:
                    basis[par.indices] += par.factors * value
            mod._validate(basis)
        for mod, x in zip(self.modifiers.values(), blocks):
            if len(x):
                mod.setFitParameters(x)

    def setFitErrors(self, errors):  # noqa: N802
        """Store fitted standard errors on their owning modifiers."""
        blocks = [None] * len(self.modifiers) if errors is None else self._split(errors)
        for mod, part in zip(self.modifiers.values(), blocks):
            mod.setFitErrors(part)

    def getFitErrors(self):  # noqa: N802
        """Return stored standard errors in vector order."""
        blocks = [
            m.getFitErrors() for m in self.modifiers.values() if m.parameter_list()
        ]
        return np.concatenate(blocks) if blocks else np.empty(0)

    def _rendered_groups(self):
        key = (
            self.slice_width,
            tuple((m.name, tuple(m.basis), id(m)) for m in self.modifiers.values()),
        )
        if key == self._render_key:
            return self._groups
        for modifier in self.modifiers.values():
            modifier._validate(modifier.basis)
        rendered = {}
        groups = []
        for group, ids in zip(self.snapshot.groups, self._state_ids):
            states = []
            for state, idx in zip(group.states, ids):
                if idx not in rendered:
                    rendered[idx] = _render_state(
                        state, self.modifiers.values(), self.slice_width
                    )
                total, rho, optics = rendered[idx]
                states.append(
                    RenderedState(
                        group.domain_id,
                        state.state_id,
                        state.probability * group.probability,
                        state.profile,
                        total,
                        rho,
                        optics,
                        total.boundaries[-1],
                    )
                )
            states = tuple(states)
            groups.append((group, _common_profile(group, states), states))
        self._groups = tuple(groups)
        self._amplitudes = {}
        self._stack_keys = {}
        self._render_key = key
        return self._groups

    def state_profiles(self):
        """Return physical states with frozen/edited slabs and joint area weights."""
        return tuple(s for _, _, states in self._rendered_groups() for s in states)

    def stratified_optical_profile(self):
        """Return the sole edited solver stack; use state_profiles for ensembles."""
        groups = self._rendered_groups()
        if len(groups) != 1 or (
            groups[0][0].optical_reference == "state_specific" and len(groups[0][2]) > 1
        ):
            raise ValueError("Multiple optical stacks; inspect state_profiles()")
        group, common, states = groups[0]
        return (
            states[0].total if group.optical_reference == "state_specific" else common
        )

    def added_electron_density(self, z=None):
        """Return z (Å) and physical area-weighted excess density (e/Å³)."""
        states = self.state_profiles()
        if z is None:
            _, z = _grid([s.total.boundaries for s in states])
        z = np.asarray(z, dtype=float)
        rho = sum(
            s.probability
            * s.extra_rho[np.searchsorted(s.total.boundaries, z, side="right")]
            for s in states
        )
        return z, rho

    def added_areal_density(self):
        """Return the physical area-weighted excess inventory in electrons/Å²."""
        return float(
            sum(
                s.probability * (np.diff(s.total.boundaries) @ s.extra_rho[1:-1])
                for s in self.state_profiles()
            )
        )

    def _amplitude(self, profile, angles, angle_key, pol):
        ident = id(profile)
        if ident not in self._stack_keys:
            self._stack_keys[ident] = _identity(profile)
        key = self._stack_keys[ident], angle_key, pol
        if key not in self._amplitudes:
            # Bound memory for ad-hoc scans over arbitrarily many angle grids.
            if len(self._amplitudes) >= max(64, 8 * len(self._stack_keys)):
                self._amplitudes.clear()
            self._amplitudes[key] = CTRoptics.solve_electric_field(
                profile.values,
                self.energy_eV,
                angles,
                pol,
                boundaries=profile.boundaries,
            ).r_S
        return self._amplitudes[key]

    def reflectivity(self, alpha, polarization="s"):
        """Return specular R at glancing angles in radians, s, p or unpolarized."""
        if polarization == "unpolarized":
            return 0.5 * (self.reflectivity(alpha, "s") + self.reflectivity(alpha, "p"))
        if polarization not in ("s", "p"):
            raise ValueError("polarization must be s, p or unpolarized")
        angles = np.asarray(alpha, dtype=float)
        angle_key = angles.shape, angles.tobytes()
        intensity = np.zeros_like(angles)
        for group, common, states in self._rendered_groups():
            if group.optical_reference != "state_specific":
                value = (
                    abs(self._amplitude(common, angles, angle_key, polarization)) ** 2
                )
            else:
                mean, square = 0j, 0.0
                n = 1.0 - common.delta[-1] - 1j * common.beta[-1]
                k0 = 2.0 * np.pi * self.energy_eV / (1000.0 * CTRoptics.HC_KEV_ANGSTROM)
                for state, physical in zip(states, group.states):
                    r = self._amplitude(state.total, angles, angle_key, polarization)
                    dz = state.phase_origin - common.boundaries[-1]
                    aligned = r * np.exp(2j * k0 * n * np.sin(angles) * dz)
                    mean += physical.probability * aligned
                    square += physical.probability * abs(aligned) ** 2
                kappa = group.incoherent_fraction
                value = (1.0 - kappa) * abs(mean) ** 2 + kappa * square
            intensity += group.probability * value
        return float(intensity) if angles.ndim == 0 else intensity

    def validate_dwba(self, source, *args, **kwargs):
        """Compare the edited reference against an independent full DWBA evaluation."""
        from ._CTRoptical_validation import validate_dwba

        return validate_dwba(self, source, *args, **kwargs)
