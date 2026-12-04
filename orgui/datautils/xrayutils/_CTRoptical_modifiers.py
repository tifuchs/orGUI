"""Conservative slab integrals for add-only optical-profile components."""

from functools import lru_cache

import numpy as np
from scipy.optimize import brentq
from scipy.special import erfcx, log_ndtr, ndtr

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


class Modifier(LinearFitFunctions):
    """Named optical parameters using orGUI's absolute/relative fit machinery."""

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
            if not np.isfinite(value) or (name != "offset" and value < 0.0):
                raise ValueError(f"{self.name}.{name} is outside its physical range")

    def addFitParameter(self, indexarray, limits=None, **kwargs):  # noqa: N802
        """Fit selected values with physical bounds (length parameters in Å)."""
        idx = [
            self.parameterLookup[key] if isinstance(key, str) else int(key)
            for key in np.atleast_1d(indexarray)
        ]
        nonnegative = any(self.parameterLookup_inv[i] != "offset" for i in idx)
        if limits is None:
            limits = (0.0 if nonnegative else -np.inf, np.inf)
        if limits[0] > limits[1] or (nonnegative and limits[0] < 0):
            raise ValueError("Bounds must respect the nonnegative optical parameter")
        return super().addFitParameter(indexarray, limits=limits, **kwargs)


class Layer(Modifier):
    """Anchored cap; material is a named film or (delta,beta) per electron/Å³."""

    def __init__(
        self, name, anchor, material, offset, thickness, electron_density, roughness
    ):
        self._anchor = anchor
        self._material = material if isinstance(material, str) else tuple(material)
        super().__init__(
            name,
            offset=offset,
            thickness=thickness,
            electron_density=electron_density,
            roughness=roughness,
        )

    @property
    def anchor(self):
        """Return the frozen interface selector for this added layer."""
        return self._anchor

    @property
    def material(self):
        """Return the source film name or optical factors at the snapshot energy."""
        return self._material

    def additions(self, state):
        offset, thickness, density, sigma = self.basis
        if thickness == 0.0 or density == 0.0:
            return
        if self.anchor == "surface":
            positions = [(state.surface_z, 1.0)]
        else:
            source, edge = self.anchor
            film = state.films[source]
            if edge == "top":
                positions = zip(film.growth_heights, film.growth_weights)
            else:
                positions = [(film.bottom, np.sum(film.growth_weights))]
        optics = (
            state.films[self.material].material_optics
            if isinstance(self.material, str)
            else self.material
        )
        for z, weight in positions:
            if weight:
                yield _Box(z + offset, thickness, sigma), density * weight, optics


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
