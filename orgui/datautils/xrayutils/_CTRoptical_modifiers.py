"""Conservative slab integrals for add-only optical-profile components."""

from functools import lru_cache

import numpy as np
from scipy.optimize import brentq
from scipy.special import erfcx, log_ndtr, ndtr, ndtri_exp

from .CTRutil import LinearFitFunctions


_LOG_SQRT_2PI = 0.5 * np.log(2 * np.pi)


def _log_loss(k):
    """Log E[(k+Z)_+] for standard normal Z, including rare growth tails."""
    k = np.asarray(k, dtype=float)
    pos = np.maximum(k, 0.0)
    log_positive = np.log(np.exp(-0.5 * pos**2 - _LOG_SQRT_2PI) + pos * ndtr(pos))
    neg = np.clip(k, -12.0, 0.0)
    mills = erfcx(-neg / np.sqrt(2.0)) * np.sqrt(np.pi / 2.0)
    log_negative = -0.5 * neg**2 - _LOG_SQRT_2PI + np.log1p(neg * mills)
    # The Mills expression loses precision when |k| is large. The Gaussian
    # integral's asymptotic series starts k^-2 - 3*k^-4 + 15*k^-6.
    tail = np.minimum(k, -12.0)
    inv2 = (1.0 / tail) ** 2
    series = 1.0 + inv2 * (
        -3.0 + inv2 * (15.0 + inv2 * (-105.0 + inv2 * (945.0 - 10395.0 * inv2)))
    )
    log_tail = -0.5 * tail**2 - _LOG_SQRT_2PI - 2.0 * np.log(-tail) + np.log(series)
    return np.where(
        k >= 0.0, log_positive, np.where(k >= -12.0, log_negative, log_tail)
    )


@lru_cache(maxsize=32)
def _growth_shape(mean, width):
    """Location and scale of max(0, mu+tau*Z) with given positive moments."""
    if width < mean / 10.0:
        # At ten Gaussian widths the rectification is below double precision.
        return mean / width, width
    target = np.logaddexp(0.0, 2.0 * (np.log(width) - np.log(mean)))

    def residual(k):
        # E[(k+Z)_+²] = k E[(k+Z)_+] + Phi(k).
        lm1 = _log_loss(k)
        lp = log_ndtr(k)
        if k < 0.0:
            lm2 = lp + np.log1p(k * np.exp(lm1 - lp))
        else:
            lm2 = np.logaddexp(np.log(k) + lm1, lp) if k else lp
        return lm2 - 2.0 * lm1 - target

    low = -2.0
    while residual(low) < 0.0:
        low *= 2.0
    k = brentq(residual, low, 12.0)
    tau = np.exp(np.log(mean) - _log_loss(k))
    if not np.isfinite(tau):
        raise ValueError("Growth moments exceed the representable Gaussian scale")
    return k, tau


def _mesh(lo, hi, step):
    if not np.isfinite(hi - lo):
        raise ValueError("Optical profile extent must be finite")
    # Interior slices follow one physical z grid. Using linspace(lo, hi, N)
    # would move *all* interfaces when an infinitesimal parameter change
    # changes N, corrupting finite-difference Jacobians in least_squares.
    start = int(np.floor(lo / step)) + 1
    stop = int(np.ceil(hi / step))
    count = max(0, stop - start)
    if count > 100_000:
        raise ValueError(
            "Optical transition exceeds 100000 slices; increase slice_width"
        )
    inside = np.arange(start, stop, dtype=float) * step
    return np.r_[lo, inside[(inside > lo) & (inside < hi)], hi]


class _Box:
    """Gaussian-convolved unit-density box, evaluated as slab averages."""

    def __init__(self, a, thickness, sigma):
        self.a, self.t, self.sigma = a, thickness, sigma

    def edges(self, step):
        a, t, s = self.a, self.t, self.sigma
        if not s:
            return np.array([a, a + t])
        step = min(step, s / 3.0)
        return np.r_[
            _mesh(a - 9 * s, a + 9 * s, step), _mesh(a + t - 9 * s, a + t + 9 * s, step)
        ]

    def averages(self, edges):
        x = edges - self.a
        if not self.sigma:
            area = np.clip(x, 0.0, self.t)
        else:
            # Integrate from the nearer edge to avoid loss of significance in
            # a thin box far out on the positive normal tail.
            left = np.minimum(x, self.t - x) / self.sigma
            lm1 = _log_loss(left)
            lm2 = _log_loss(left - self.t / self.sigma)
            near = self.sigma * np.exp(lm1) * -np.expm1(np.minimum(lm2 - lm1, 0.0))
            area = np.where(x <= self.t / 2.0, near, self.t - near)
        return np.clip(np.diff(area) / np.diff(edges), 0.0, 1.0)


class _Growth:
    """Extra occupied fraction above one frozen film top."""

    def __init__(self, top, mean, width):
        self.top, self.mean, self.width = top, mean, width
        if width:
            self.k, self.tau = _growth_shape(mean, width)

    def edges(self, step):
        top = self.top
        if not self.width:
            return np.array([top, top + self.mean])
        k, tau = self.k, self.tau
        # Bound the remaining areal inventory relative to its first moment.
        lo = max(0.0, (k - 9.0) * tau)
        hi = (
            (max(k, 0.0) + 9.0) * tau
            if k >= -1.0
            else tau * (81.0 / (np.hypot(-k, 9.0) - k))
        )
        # At small mean and finite RMS height, very few patches grow, by a
        # large distance. Bound a slab's *occupied* thickness by the target
        # step, using the largest possible occupation in this entire region.
        # Cap the normalized spacing as well to resolve the smooth transition;
        # integrals below are exact on this mesh. This keeps the zero-growth
        # limit regular even for the small positive starts used by solvers.
        peak_coverage = ndtr(k)
        step = min(step / peak_coverage if peak_coverage else np.inf, (hi - lo) / 48.0)
        return np.r_[top, _mesh(top + lo, top + hi, step)]

    def averages(self, edges):
        x = np.maximum(edges - self.top, 0.0)
        if self.width:
            # stop-loss expectation / mean, expressed in log space
            relative = _log_loss(self.k - x / self.tau) - _log_loss(self.k)
            area = -self.mean * np.expm1(np.minimum(relative, 0.0))
        else:
            area = np.minimum(x, self.mean)
        return np.clip(np.diff(area) / np.diff(edges), 0.0, 1.0)

    def quadrature(self, bins=64):
        """Conditionally averaged positive heights plus the zero-growth atom."""
        if not self.width:
            return np.array([self.mean]), np.ones(1)
        # Each interval has the same *conditional* probability. Integrate
        # the normal density analytically in it to preserve mean thickness.
        logp = log_ndtr(self.k)
        positive = np.exp(logp)
        logsurvival = logp + np.log(np.arange(bins, 0, -1) / bins)
        bounds = np.r_[-ndtri_exp(logsurvival), np.inf]
        weights = np.full(bins, positive / bins)
        ratio = np.exp(-0.5 * bounds**2 - _LOG_SQRT_2PI - logp) * bins
        heights = self.tau * np.maximum(0.0, self.k + ratio[:-1] - ratio[1:])
        heights *= self.mean / (heights @ weights)
        return np.r_[0.0, heights], np.r_[1.0 - positive, weights]


class OpticalModifierParameters:
    """Fit-vector operations shared by live and frozen optical modifiers."""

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

    def _split_modifiers(self, values):
        values = np.asarray(values, dtype=float)
        sizes = [len(m.parameter_list()) for m in self.modifiers.values()]
        if values.shape != (sum(sizes),):
            raise ValueError("Optical fit parameter vector has incorrect length")
        return np.split(values, np.cumsum(sizes)[:-1])

    def _has_coupled_layers(self):
        return bool(self._water_attachment) or any(
            isinstance(m, Layer) and (m.attached or m.interface == "maxwell")
            for m in self.modifiers.values()
        )

    def _validated_parameter_blocks(self, values, *, structure_changed=False,
                                    layer_validator=None):
        blocks = self._split_modifiers(values)
        proposed = {}
        for mod, x in zip(self.modifiers.values(), blocks):
            # Relative parameters may link multiple fields. Validate their
            # resulting physical basis as well as the registered bounds.
            if not np.all(np.isfinite(x)):
                raise ValueError("Fit parameters must be finite")
            basis = mod.basis_0.copy() if len(x) else mod.basis
            for par, value in zip(mod.parameter_list(), x):
                if not par.limits[0] <= value <= par.limits[1]:
                    raise ValueError(f"Parameter {par.name} lies outside its limits")
                if par.factors is None:
                    basis[par.indices] = value
                else:
                    basis[par.indices] += par.factors * value
            mod._validate(basis)
            if isinstance(mod, Layer):
                proposed[mod.name] = basis
        # A child can move or become infeasible when *only* its parent changes.
        if (len(values) or structure_changed) and self._has_coupled_layers():
            if layer_validator is None:
                layer_validator = self._validate_layers
            layer_validator(self.modifiers, proposed)
        return blocks

    def _apply_parameter_blocks(self, blocks):
        for mod, x in zip(self.modifiers.values(), blocks):
            if len(x):
                mod.setFitParameters(x)

    def setParameters(self, values):  # noqa: N802
        """Validate a full parameter proposal before applying it to modifiers."""
        self._apply_parameter_blocks(self._validated_parameter_blocks(values))

    def setLimits(self, limits):  # noqa: N802
        """Set lower and upper fit bounds for the registered optical parameters."""
        params = self.parameter_list()
        bounds = np.asarray(limits, dtype=float)
        if not params and not bounds.size:
            return
        if bounds.shape != (len(params), 2) or not np.all(bounds[:, 0] <= bounds[:, 1]):
            raise ValueError("Expected ordered lower and upper bounds per parameter")
        offset = 0
        for mod in self.modifiers.values():
            count = len(mod.parameter_list())
            mod.setLimits(bounds[offset : offset + count])
            offset += count

    def setFitErrors(self, errors):  # noqa: N802
        """Store fitted standard errors on their owning modifiers."""
        blocks = (
            [None] * len(self.modifiers) if errors is None
            else self._split_modifiers(errors)
        )
        for mod, part in zip(self.modifiers.values(), blocks):
            mod.setFitErrors(part)

    def getFitErrors(self):  # noqa: N802
        """Return stored standard errors in vector order."""
        blocks = [
            m.getFitErrors() for m in self.modifiers.values() if m.parameter_list()
        ]
        return np.concatenate(blocks) if blocks else np.empty(0)


class Modifier(LinearFitFunctions):
    """Named optical parameters using orGUI's absolute/relative fit machinery."""

    _signed_fields = frozenset({"offset"})

    def __init__(self, name, **values):
        super().__init__()
        self.name = name
        self.parameterLookup = {k: i for i, k in enumerate(values)}
        self.parameterLookup_inv = dict(enumerate(values))
        self.basis = np.array(list(values.values()), dtype=float)
        self.basis_0 = self.basis.copy()
        self._validate(self.basis)

    def _validate(self, values):
        for name, value in zip(self.parameterLookup, values):
            if not np.isfinite(value) or (
                name not in self._signed_fields and value < 0.0
            ):
                raise ValueError(f"{self.name}.{name} is outside its physical range")

    def addFitParameter(self, indexarray, limits=None, **kwargs):  # noqa: N802
        """Fit selected values with physical bounds (length parameters in Å)."""
        try:
            fields = [
                key if isinstance(key, str) else self.parameterLookup_inv[int(key)]
                for key in np.atleast_1d(indexarray)
            ]
        except KeyError as exc:
            raise ValueError(f"Invalid parameter index {exc}") from exc
        nonnegative = any(key not in self._signed_fields for key in fields)
        if limits is None:
            limits = (0.0 if nonnegative else -np.inf, np.inf)
        if limits[0] > limits[1] or (nonnegative and limits[0] < 0):
            raise ValueError("Bounds must respect the nonnegative optical parameter")
        return super().addFitParameter(indexarray, limits=limits, **kwargs)


_ORIGINAL_LAYER_LAYOUT = "erf|offset|thickness|electron_density|roughness"


class Layer(Modifier):
    """Anchored layer with one independent geometric or inventory coordinate."""

    def __init__(
        self,
        name,
        anchor,
        material,
        offset,
        thickness,
        electron_density,
        roughness,
        volume_fraction=None,
        *,
        interface="erf",
        interface_width=None,
        equivalent_thickness=None,
        areal_density=None,
        outer_position=None,
        share_interface=None,
    ):
        self._sharing = share_interface
        if self.attached:
            if not isinstance(share_interface, bool):
                raise ValueError("share_interface must be a boolean")
            if anchor == "surface" or anchor[1] != "top":
                raise ValueError("A layer can attach only to a parent layer's top")
            if interface not in ("erf", "tanh"):
                raise ValueError("An attached interface must be 'tanh' or 'erf'")
            if share_interface and (offset != 0 or interface_width is not None):
                raise ValueError(
                    "A shared contact inherits its position and width. "
                    "Set share_interface=False for offset or interface_width."
                )
        elif interface not in ("erf", "maxwell"):
            raise ValueError("interface must be 'erf' or 'maxwell'")
        if interface == "maxwell":
            if anchor == "surface" or anchor[1] != "top":
                raise ValueError("Maxwell interface requires a (film, 'top') anchor")
        elif not self.share_interface:
            self._signed_fields = self._signed_fields | {"outer_position"}
        self._interface = interface
        self._anchor = anchor
        self._material = material if isinstance(material, str) else tuple(material)
        if volume_fraction is not None:
            volume_fraction = float(volume_fraction)
            if not np.isfinite(volume_fraction) or not 0.0 <= volume_fraction <= 1.0:
                raise ValueError("volume_fraction must be finite and in [0, 1]")
        self._volume_fraction = volume_fraction
        sizes = dict(
            thickness=thickness, outer_position=outer_position,
            equivalent_thickness=equivalent_thickness, areal_density=areal_density,
        )
        chosen = {key: value for key, value in sizes.items() if value is not None}
        if len(chosen) != 1:
            raise ValueError("Specify exactly one of " + ", ".join(sizes))
        self._size_parameter = next(iter(chosen))
        # Preserve the original four basis indices. A linked width follows
        # roughness throughout a fit, including after a file round trip.
        values = dict(
            offset=offset, **chosen, electron_density=electron_density,
            roughness=roughness,
        )
        if self.share_interface:
            del values["offset"]
        if interface_width is not None:
            values["interface_width"] = interface_width
        super().__init__(name, **values)

    @property
    def interface(self):
        """Return the inner interface model, erf, maxwell or tanh."""
        return self._interface

    @property
    def attached(self):
        """Whether the anchor is another optical layer."""
        return self._sharing is not None

    @property
    def share_interface(self):
        """Whether this layer shares its parent's falling edge."""
        return self._sharing is True

    @property
    def size_parameter(self):
        """Return the active geometry (Å) or amount (Å or e/Å²) fit key."""
        return self._size_parameter

    def _validate(self, values):
        super()._validate(values)
        index = self.parameterLookup
        size = values[index[self.size_parameter]]
        if self.size_parameter == "areal_density" and size > 0:
            if values[index["electron_density"]] == 0:
                raise ValueError(
                    "Positive areal_density requires positive electron_density"
                )
        if (
            self.interface == "erf"
            and not self.attached
            and self.size_parameter == "outer_position"
            and "interface_width" not in index
            and size < values[index["offset"]]
        ):
            raise ValueError("Linked erf outer_position must be at least offset")

    def _fit_layout(self):
        prefix = ""
        if self.attached:
            prefix = f"parent={self.anchor[0]}|shared={self.share_interface}|"
        return prefix + "|".join((self.interface, *self.parameterLookup))

    def parametersToDict(self):  # noqa: N802
        """Record the meaning of indexed fit targets for extended layer fits."""
        result = super().parametersToDict()
        if self._fit_layout() != _ORIGINAL_LAYER_LAYOUT:
            result["layer_layout"] = self._fit_layout()
        return result

    def parametersFromDict(self, d, override_values=True):  # noqa: N802
        """Require the fit companion to use the model's interface and basis."""
        if (
            d.get("layer_layout", _ORIGINAL_LAYER_LAYOUT) != self._fit_layout()
            or np.shape(d["basis_0"]) != self.basis.shape
        ):
            raise ValueError(f"Optical layer {self.name!r} has a different fit layout")
        super().parametersFromDict(d, override_values)

    def _fields(self, basis=None):
        values = self.basis if basis is None else basis
        fields = dict(zip(self.parameterLookup, values, strict=True))
        fields.setdefault("offset", 0.0)
        fields.setdefault("interface_width", None)
        return dict(interface=self.interface, **fields)

    def _resolve(self, state, basis=None):
        from ._CTRoptical_layer_shapes import _resolve_layer

        film_density = None
        if self.interface == "maxwell":
            film_density = state.films[self.anchor[0]].material_density
        return _resolve_layer(film_density=film_density, **self._fields(basis))

    @property
    def anchor(self):
        """Return the frozen interface selector for this added layer."""
        return self._anchor

    @property
    def material(self):
        """Return the source film name or optical factors at the snapshot energy."""
        return self._material

    @property
    def volume_fraction(self):
        """Return the explicit cap occupancy, or None to use named-material density."""
        return self._volume_fraction

    def liquid_exclusion(self, state, basis=None, *, solution=None):
        """Return the fraction of liquid replaced on this cap's local footprint."""
        fraction = self._nominal_fraction(state, basis)
        if fraction and self.interface == "maxwell":
            values = self.basis if basis is None else basis
            if values[self.parameterLookup["electron_density"]] == 0:
                raise ValueError(
                    "Maxwell volume_fraction > 0 requires positive electron_density"
                )
            # A transition can start above the cap's nominal density. Validate
            # packing before terrace averaging or mesh-dependent clipping.
            if solution is None:
                solution = self._resolve(state, basis)
            if not solution.empty and fraction * solution.maximum_fraction > 1 + 1e-12:
                raise ValueError(
                    "Maxwell volume_fraction can exceed full occupancy at contact. "
                    "Reduce volume_fraction or use zero for additive excess."
                )
        return fraction

    def _nominal_fraction(self, state, basis):
        if self.volume_fraction is not None:
            return self.volume_fraction
        if not isinstance(self.material, str):
            raise ValueError(
                "Wet cap with optical factors needs explicit volume_fraction"
            )
        bulk = state.films[self.material].material_density
        values = self.basis if basis is None else basis
        density = values[self.parameterLookup["electron_density"]]
        if bulk <= 0.0 or density > bulk * (1.0 + 1e-12):
            raise ValueError(
                "Wet cap density exceeds named material density; "
                "provide explicit volume_fraction for a different packing"
            )
        return min(1.0, density / bulk)

    def _anchors(self, state):
        """Yield anchor height, conditional weight and physical terrace top."""
        if self.anchor == "surface":
            yield state.surface_z, 1.0, None
        else:
            name, edge = self.anchor
            film = state.films[name]
            for height, weight in zip(film.growth_heights, film.growth_weights):
                if weight:
                    start = height if edge == "top" else film.bottom
                    yield start, weight, height


class FilmGain(Modifier):
    """Densification of an occupied film and growth outside its original top."""

    def __init__(self, name, density_gain, extension, extension_roughness):
        super().__init__(
            name,
            density_gain=density_gain,
            extension=extension,
            extension_roughness=extension_roughness,
        )

    def additions(self, state):
        gain, extension, width = self.basis
        if not extension:
            return
        film = state.films[self.name]
        for z, weight in zip(film.growth_heights, film.growth_weights):
            if weight:
                yield (
                    _Growth(z, extension, width),
                    weight * (1.0 + gain) * film.material_density,
                    film.material_optics,
                )


def _modifier_to_config(modifier):
    """Store the current physical values separately from optional fit settings."""
    config = {
        "name": modifier.name,
        **{k: float(modifier.basis[i]) for k, i in modifier.parameterLookup.items()},
    }
    if isinstance(modifier, Layer):
        if modifier.attached:
            config["share_interface"] = modifier.share_interface
        if modifier.attached or modifier.interface != "erf":
            config["interface"] = modifier.interface
        return dict(
            config, kind="layer", anchor=modifier.anchor, material=modifier.material,
            volume_fraction=modifier.volume_fraction,
        )
    if isinstance(modifier, FilmGain):
        return dict(config, kind="film_gain")
    raise TypeError(f"Unknown optical modifier {type(modifier).__name__}")


def _modifier_from_config(entry):
    """Recreate a fitted optical component from its physical model record."""
    config = dict(entry)
    kind = config.pop("kind")
    if kind == "film_gain":
        return FilmGain(**config)
    if kind == "layer":
        anchor = config["anchor"]
        if anchor != "surface":
            if not (isinstance(anchor, (list, tuple)) and len(anchor) == 2
                    and isinstance(anchor[0], str) and anchor[1] in ("top", "bottom")):
                raise ValueError("Invalid persisted optical layer anchor")
            config["anchor"] = tuple(anchor)
        if not isinstance(config["material"], str):
            material = np.asarray(config["material"], dtype=float)
            if (material.shape != (2,) or not np.all(np.isfinite(material))
                    or material[1] < 0):
                raise ValueError("Invalid persisted optical material coefficients")
            config["material"] = tuple(material)
        config.setdefault("thickness", None)
        if config.get("share_interface") is True:
            config.setdefault("offset", 0.0)
        return Layer(**config)
    raise ValueError(f"Unknown optical modifier kind {kind!r}")
