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
import hashlib
import json
import os
import warnings
from collections import OrderedDict
from collections.abc import Callable, Mapping
from contextlib import ExitStack, contextmanager
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np
from scipy import stats

# from functools import partial
from .. import util

from .CTRcalc import SXRDCrystal
from .CTRincoherent import IncoherentModel, PoissonHeightDomains, SurfaceHeightDomains
from .CTRopticalfit import OpticalProfileModel, _angle_key
from .CTRutil import _file_sha256, _portable_path
from ._CTRdomains import _json_default
from ._CTRfit_cache import (
    _dwba_crystal_key, _dwba_work, _fingerprint, _kinematic_rod_batch,
)
from . import CTRplotutil, CTRresolution

@dataclass(frozen=True)
class _CTRCalculation:
    """Unscaled values for one measured CTR."""

    ctr: object
    prediction: np.ndarray
    observation: np.ndarray
    uncertainty: np.ndarray
    angle_correction: object


@dataclass(frozen=True)
class _ScaledCalculation:
    """Prediction and fitted analytical scale for one measured CTR."""

    values: _CTRCalculation
    scale: float

    @property
    def scaled_prediction(self):
        """Return the analytical scale multiplied by the prediction."""
        return self.values.prediction * self.scale

    @property
    def residual(self):
        """Return observation minus scaled prediction."""
        return self.values.observation - self.scaled_prediction


class _ScaleEstimationError(ValueError):
    """Raised when a fitted analytical scale is invalid."""


_SCALE_POLICIES = frozenset({"fixed", "scaled", "global"})
_SCALE_QUANTITIES = {
    "F": "structure_factor",
    "R": "reflectivity",
}
_SCALE_QUANTITY_KEYS = {value: key for key, value in _SCALE_QUANTITIES.items()}
_DWBA_ANGLE_NAMES = ("alpha", "delta", "gamma", "omega", "chi", "phi")
# Bound both tiny scan keys and large displaced grids (six angles per point).
_DWBA_ANGLE_CACHE_ENTRIES = 64
_DWBA_ANGLE_CACHE_BYTES = 16 * 1024**2
# Eight million cached CSR entries occupy about 96 MB across all rods.
_RESOLUTION_CACHE_ENTRIES = 8_000_000


@dataclass(frozen=True)
class _NamedConstraint:
    names: tuple
    coefficients: tuple | None
    function: Callable | None
    lower: float | None
    upper: float | None

    def __post_init__(self):
        if (
            not self.names
            or any(not isinstance(p, str) or not p for p in self.names)
            or len(set(self.names)) != len(self.names)
        ):
            raise ValueError("Constraint parameter names must be nonempty and unique")
        if self.lower is None and self.upper is None:
            raise ValueError("A constraint requires a lower or upper bound")
        for bound in (self.lower, self.upper):
            if bound is not None and (
                np.ndim(bound) != 0 or np.asarray(bound).dtype.kind not in "uif"
                or not np.isfinite(bound)
            ):
                raise ValueError("Constraint bounds must be finite")
        if (
            self.lower is not None
            and self.upper is not None
            and self.lower > self.upper
        ):
            raise ValueError("Constraint lower bound exceeds its upper bound")
        if self.coefficients is None:
            if not callable(self.function):
                raise ValueError("Callable constraints require a bound function")
        elif (
            len(self.coefficients) != len(self.names)
            or not np.isfinite(self.coefficients).all()
        ):
            raise ValueError(
                "Constraint coefficients must be finite and aligned with the names"
            )

    def residuals(self, parameters):
        """Yield lower then upper residuals for this scalar constraint."""
        values = {name: parameters[name] for name in self.names}
        if self.function is None:
            value = np.dot(self.coefficients, list(values.values()))
        else:
            value = self.function(values)
        if np.ndim(value) != 0 or not np.isrealobj(value) or not np.isfinite(value):
            raise ValueError("Constraint function must return one finite real value")
        if self.lower is not None:
            yield self.lower - value
        if self.upper is not None:
            yield value - self.upper


_RESOLUTION_TYPES = {
    "box": CTRresolution.BoxResolution,
    "gaussian": CTRresolution.GaussianResolution,
}


def _resolution_record(model):
    """Encode only known kernels, with all three L widths in r.l.u."""
    for kind, cls in _RESOLUTION_TYPES.items():
        if type(model) is cls:
            return [kind, model.delta_l_0, model.delta_l_1, model.delta_l_2]
    raise TypeError("Only box and Gaussian resolution models can be saved")


def _restore_resolution(record):
    kind, *widths = record
    if kind not in _RESOLUTION_TYPES or len(widths) != 3:
        raise ValueError("Invalid saved resolution model")
    return _RESOLUTION_TYPES[kind](*widths)


def _rod_digest(rod):
    """Identify ordered measurements independently of process-local CTR IDs."""
    metadata = (
        asdict(rod.reduction), rod.resolution_labels,
        asdict(rod.scan_geometry) if rod.scan_geometry else None,
    )
    digest = hashlib.sha256(json.dumps(metadata, default=_json_default).encode())
    angles = getattr(rod, "angles", None)
    if angles is not None:
        for field in sorted(angles.dtype.names):
            digest.update(field.encode())
            digest.update(np.asarray(angles[field], dtype="<f8").tobytes())
    for values in (rod.hk, rod.harr, rod.karr, rod.l, rod.sfI, rod.err, rod.weight):
        array = np.asarray(values, dtype="<f8")
        digest.update(str(array.shape).encode())
        digest.update(array.tobytes())
    return digest.hexdigest()


class CTROptimizer:
    def __init__(self, xtal, CTRs, *, scale_policy=None, calculation=None):
        """Fit one forward model against a CTR collection.

        :param xtal:
            A coherent crystal, an incoherent wrapper, or a frozen optical
            profile model for specular reflectivity. The model is deep-copied once,
            so later changes to the caller's object do not reach the fit.
        :param CTRplotutil.CTRCollection CTRs:
            Measured CTRs.
        :param scale_policy:
            Optional initial scale policy mapping. Reflectivity defaults to
            absolute units. For relative intensities, use ``{"R": "scaled"}``
            to minimize weighted chi-square per rod or ``{"R": "global"}``
            to fit one multiplier across the rods.
        :param calculation:
            Select ``"xrr"`` to fit optical specular reflectivity on the copied
            crystal. Optical-only trials reuse its frozen structural reference.
            After manually changing fixed crystal inputs, call ``prepareFit()``
            again. The default retains the supplied model's calculation.
        """
        self.CTRs = copy.deepcopy(CTRs)
        self.CTRs.sort(key=lambda x: abs(x.hk[0]) + abs(x.hk[1]))
        # `self.model` is the fitted forward model and `self.xtal` stays the
        # primary coherent crystal, so registered callbacks, displacement
        # constraints, and public `optimizer.xtal` access keep receiving an
        # SXRDCrystal whether or not the fit is wrapped.
        self.model = copy.deepcopy(xtal)
        if calculation not in (None, "xrr"):
            raise ValueError("calculation must be None or 'xrr'")
        frozen_input = isinstance(self.model, OpticalProfileModel)
        self._optical_fit = frozen_input or calculation == "xrr"
        self._optical_model = self.model if frozen_input else None
        self._optical_angles = ()
        self._optical_grids = ()
        self._optical_structure = None
        if frozen_input:
            self.xtal = None  # The fitted snapshot has no mutable source crystal.
        elif isinstance(self.model, IncoherentModel):
            self.xtal = self.model.coherent_model
        else:
            self.xtal = self.model
        self.n_parameters = None
        self._prepared_signature = None
        self._scale_policy_defaults = {
            "structure_factor": "scaled",
            "reflectivity": "fixed",
        }
        self._scale_policy_overrides = {}
        self.scaling = util.get_scale_chi2
        self.resolution = None
        self._resolution_grid = None
        self._gaussian_cutoff = CTRresolution._DEFAULT_GAUSSIAN_CUTOFF
        self._resolution_cache_entries = _RESOLUTION_CACHE_ENTRIES
        self._quadrature_order = 25
        self._measured_kernels = {}
        self._pointwise_plans = ()
        self._pointwise_key = None
        self.resolution_calculation = "sample"
        self._fit_resolution = False
        self._resolution_bounds = None
        self.resolution_errors = None
        self.calculated_CTRs = None
        self._resolution_calculated_ctrs = None
        self._dwba_enabled = False
        self._dwba_bulk_attenuation = 0.0
        self._dwba_angle_cache = OrderedDict()
        self._prepared = False
        self._dw_zconstraints = False
        self._named_constraints = {}
        self.nic = 0
        self.callbacks = []
        self.errors = None
        if scale_policy is not None:
            self.set_scale_policies(scale_policy)

    def toFile(self, filename, *, data_file=None):
        """Save a crystal and a versioned optimizer companion together.

        :param filename: Basename (defaults to ``.xtal``), .xtal or .xpr path.
        :param data_file: Optional source file for externally imported data.
            CTRCollection file readers already capture the file hash at load.
        :raises TypeError: For frozen profiles, callbacks, custom resolution
            functions or optimizer subclasses with additional state.
        """
        if type(self) is not CTROptimizer or self.xtal is None or self.callbacks:
            raise TypeError("Saving requires a crystal CTROptimizer without callbacks")
        path = Path(filename)
        if not path.suffix:
            path = path.with_suffix(".xtal")
        source = None
        if data_file is not None:
            source = (
                os.path.abspath(data_file), _file_sha256(data_file, os.stat(data_file))
            )
        data = []
        policies = self.get_scale_policy()
        for rod in self.CTRs:
            record = {"measurements": _rod_digest(rod)}
            origin = getattr(rod, "_data_source", None) or source
            if origin is not None:
                # Never an absolute path: relative to the companion, or only
                # the file name and hash when none exists (another drive).
                name = origin[2] if len(origin) > 2 else os.path.basename(origin[0])
                relative = (_portable_path(origin[0], path.parent, "CTR data file")
                            if origin[0] is not None else None)
                if relative is not None:
                    record["path"] = relative
                record["name"] = name
                record["sha256"] = origin[1]
            if rod.ctr_id in policies:
                record["scale_policy"] = policies[rod.ctr_id]
            if self._resolution_grid is not None:
                record["grid"] = self._resolution_grid[rod.ctr_id]
            data.append(record)

        resolution = {
            "calculation": self.resolution_calculation,
            "quadrature_order": self._quadrature_order,
            "gaussian_cutoff": self._gaussian_cutoff,
            "cache_entries": self._resolution_cache_entries,
        }
        if isinstance(self.resolution, Mapping):
            resolution["models"] = {
                name: _resolution_record(model)
                for name, model in self.resolution.items()
            }
        elif self.resolution is not None:
            resolution["model"] = _resolution_record(self.resolution)
        if self._fit_resolution:
            resolution["bounds"] = self._resolution_bounds
        settings = {
            "constraints": self.constraintsToDict(),
            "dw_zconstraints": self.dw_zconstraints,
            "scale_policies": {key: policies[key] for key in ("F", "R")},
            "forward_model": {
                "dwba": self.get_dwba(),
                "orientation": self.xtal.dwba.orientation,
                "calculation": "xrr" if self._optical_fit else None,
            },
            "resolution": resolution,
            "errors": self.errors,
            "data": data,
        }
        self.xtal._model_to_file(
            path, fit_settings=True, optimizer=settings,
            wrapper=self.model if isinstance(self.model, IncoherentModel) else None,
        )

    @staticmethod
    def fromFile(filename, ctrs, functions=None):
        """Restore and prepare a saved optimizer against supplied measurements.

        :param filename: Crystal basename, .xtal or .xpr path.
        :param ctrs: Original CTRs including geometry, reduction and weights.
        :param functions: Callable constraints keyed by their registered names.
        :returns: A prepared :class:`CTROptimizer`.
        :raises ValueError: If the settings or measurement records do not match.
        """
        settings = {}
        model = SXRDCrystal._model_from_file(
            filename, forward_model=True, fit_settings=True, optimizer=settings
        )
        forward = settings["forward_model"]
        opt = CTROptimizer(model, ctrs, calculation=forward["calculation"])
        opt.xtal.dwba.set_orientation(forward["orientation"])
        opt.set_dwba(**forward["dwba"])
        policies = settings["scale_policies"]
        grid = {}
        if len(opt.CTRs) != len(settings["data"]):
            raise ValueError("CTR count differs from the saved fit")
        for rod, record in zip(opt.CTRs, settings["data"], strict=True):
            source = getattr(rod, "_data_source", None)
            label = record.get("path", record.get("name", rod.ctr_id))
            if source and "sha256" in record and source[1] != record["sha256"]:
                raise ValueError(f"CTR data file hash mismatch for {label}")
            if _rod_digest(rod) != record["measurements"]:
                raise ValueError(f"CTR measurements differ for {rod.ctr_id}")
            if source is None and "path" in record:
                # Carry provenance through a second save without opening a
                # file named by the companion. Relative paths resolve against
                # the companion; legacy absolute paths are read unchanged.
                origin = Path(filename).parent / record["path"]
                if not origin.is_file():
                    warnings.warn(f"Recorded CTR data file {label} not found "
                                  f"next to {Path(filename).name}; provenance "
                                  "keeps its name and SHA-256", UserWarning)
                rod._data_source = (os.path.abspath(origin), record["sha256"])
            elif source is None and "sha256" in record:
                rod._data_source = (None, record["sha256"], record.get("name"))
            if "scale_policy" in record:
                policies[rod.ctr_id] = record["scale_policy"]
            if "grid" in record:
                grid[rod.ctr_id] = record["grid"]
        opt.set_scale_policies(policies)
        resolution = settings["resolution"]
        kernel = None
        if "models" in resolution:
            kernel = {
                name: _restore_resolution(record)
                for name, record in resolution.pop("models").items()
            }
        elif "model" in resolution:
            kernel = _restore_resolution(resolution.pop("model"))
        if "bounds" in resolution:
            opt.fit_resolution(kernel, *resolution.pop("bounds"), **resolution)
        else:
            opt.set_resolution(kernel, grid=grid or None, **resolution)
        opt.dw_zconstraints = settings["dw_zconstraints"]
        opt.constraintsFromDict(settings["constraints"], functions=functions)
        opt.prepareFit()
        if settings["errors"] is not None:
            opt.set_errors(settings["errors"])
        return opt

    @staticmethod
    def _validate_scale_policy_value(policy):
        """Return a validated scale-policy value."""
        if not isinstance(policy, str) or policy not in _SCALE_POLICIES:
            raise ValueError(
                "scale policy must be 'fixed', 'scaled', or 'global'"
            )
        return policy

    @staticmethod
    def _scale_quantity(quantity):
        """Translate a public scale quantity selector to stored metadata."""
        try:
            return _SCALE_QUANTITIES[quantity]
        except (KeyError, TypeError) as error:
            raise ValueError("scale quantity must be 'F' or 'R'") from error

    def _resolve_scale_rod_id(self, rodid):
        """Resolve one full or unique shorthand rod identifier."""
        full_matches = [ctr for ctr in self.CTRs if ctr.ctr_id == rodid]
        if len(full_matches) == 1:
            return full_matches[0].ctr_id
        if len(full_matches) > 1:
            raise ValueError(f"Ambiguous CTR identifier {rodid!r}")

        is_hk = (
            isinstance(rodid, tuple)
            and len(rodid) == 2
            and all(np.isscalar(value) for value in rodid)
        )
        if is_hk:
            hk_matches = [ctr for ctr in self.CTRs if ctr.hk == rodid]
            if len(hk_matches) == 1:
                return hk_matches[0].ctr_id
            if len(hk_matches) > 1:
                raise ValueError(
                    f"Ambiguous CTR shorthand {rodid!r}; use the full ctr_id"
                )
        raise ValueError(f"Unknown CTR identifier {rodid!r}")

    def _resolved_scale_policy(
        self, ctr, *, defaults=None, overrides=None
    ):
        """Return one CTR's resolved policy from candidate configuration."""
        if defaults is None:
            defaults = self._scale_policy_defaults
        if overrides is None:
            overrides = self._scale_policy_overrides
        return overrides.get(ctr.ctr_id, defaults[ctr.reduction.quantity])

    def _validate_scale_configuration(self, defaults, overrides):
        """Reject a global group containing unlike stored quantities."""
        global_quantities = {
            ctr.reduction.quantity
            for ctr in self.CTRs
            if self._resolved_scale_policy(
                ctr, defaults=defaults, overrides=overrides
            )
            == "global"
        }
        if len(global_quantities) > 1:
            raise ValueError(
                "The global scale group cannot mix structure-factor (F) and "
                "reflectivity (R) CTRs"
            )

    def set_scale_policies(self, policies):
        """Partially update quantity defaults and per-rod scale policies.

        :param dict policies:
            Mapping with optional ``"F"`` and ``"R"`` defaults plus CTR
            identifiers. Policy values are ``"fixed"``, ``"scaled"``, or
            ``"global"``.
        :raises TypeError:
            If ``policies`` is not a dictionary.
        :raises ValueError:
            If a selector, rod identifier, policy, or resulting global group
            is invalid.
        """
        if not isinstance(policies, dict):
            raise TypeError("scale policies must be provided as a dictionary")
        defaults = self._scale_policy_defaults.copy()
        overrides = self._scale_policy_overrides.copy()
        for key, policy in policies.items():
            policy = self._validate_scale_policy_value(policy)
            if key in _SCALE_QUANTITIES:
                defaults[self._scale_quantity(key)] = policy
            else:
                overrides[self._resolve_scale_rod_id(key)] = policy
        self._validate_scale_configuration(defaults, overrides)
        self._scale_policy_defaults = defaults
        self._scale_policy_overrides = overrides
        self._invalidate_calculated_results()

    def set_scale_policy_default(self, quantity, policy):
        """Set the default scale policy for F or R datasets.

        :param str quantity: ``"F"`` or ``"R"``.
        :param str policy: ``"fixed"``, ``"scaled"``, or ``"global"``.
        """
        self._scale_quantity(quantity)
        self.set_scale_policies({quantity: policy})

    def set_scale_policy(self, rodid, policy):
        """Set an explicit scale policy for one CTR.

        :param rodid:
            A unique ``(h, k)`` shorthand or full ``ctr.ctr_id``.
        :param str policy: ``"fixed"``, ``"scaled"``, or ``"global"``.
        """
        policy = self._validate_scale_policy_value(policy)
        full_id = self._resolve_scale_rod_id(rodid)
        overrides = self._scale_policy_overrides.copy()
        overrides[full_id] = policy
        self._validate_scale_configuration(
            self._scale_policy_defaults, overrides
        )
        self._scale_policy_overrides = overrides
        self._invalidate_calculated_results()

    def get_scale_policy(self, rodid=None):
        """Return the scale configuration or one rod's resolved policy.

        :param rodid:
            Optional unique ``(h, k)`` shorthand or full ``ctr.ctr_id``.
        :returns:
            The complete restorable configuration when ``rodid`` is omitted,
            otherwise the selected rod's resolved policy.
        """
        if rodid is not None:
            full_id = self._resolve_scale_rod_id(rodid)
            ctr = next(ctr for ctr in self.CTRs if ctr.ctr_id == full_id)
            return self._resolved_scale_policy(ctr)
        policies = {
            _SCALE_QUANTITY_KEYS[quantity]: policy
            for quantity, policy in self._scale_policy_defaults.items()
        }
        policies.update(self._scale_policy_overrides)
        return policies

    @property
    def scaleindividual(self):
        """Reject reads of the write-only compatibility setting."""
        raise AttributeError(
            "scaleindividual is write-only; use get_scale_policy()"
        )

    @scaleindividual.setter
    def scaleindividual(self, individual):
        """Redirect legacy grouping assignments to both quantity defaults."""
        if not isinstance(individual, bool | np.bool_):
            raise TypeError("scaleindividual must be a boolean")
        policy = "scaled" if individual else "global"
        self.set_scale_policies({"F": policy, "R": policy})

    def set_dwba(self, enabled=True, *, bulk_attenuation=0.0):
        """Configure live semi-infinite DWBA predictions for fitting.

        The optimizer uses the copied crystal's existing DWBA orientation,
        energy, lattice, and reference transform. Experimental observations
        and uncertainties remain in each CTR's stored representation.
        Each prediction or residual evaluation automatically batches all
        rods and requested polarization channels after parameter updates.
        Use ``ctr_fitting()`` around the minimizer. An explicit DWBA batch
        would keep the atomic snapshot alive across parameter changes.

        :param bool enabled: Enable or disable DWBA prediction.
        :param float bulk_attenuation:
            Optional nonnegative empirical exponent per bulk repeat.
        :raises TypeError: If ``enabled`` is not boolean.
        :raises ValueError: If ``bulk_attenuation`` is invalid.
        """
        if not isinstance(enabled, bool | np.bool_):
            raise TypeError("enabled must be boolean")
        attenuation = np.asarray(bulk_attenuation)
        if attenuation.ndim != 0 or not np.isrealobj(attenuation):
            raise ValueError(
                "bulk_attenuation must be a finite nonnegative scalar"
            )
        attenuation = float(attenuation)
        if not np.isfinite(attenuation) or attenuation < 0.0:
            raise ValueError(
                "bulk_attenuation must be a finite nonnegative scalar"
            )
        enabled = bool(enabled)
        if enabled and self._optical_fit:
            raise ValueError("Optical profile fits evaluate slab reflectivity directly")
        if enabled and self._uses_pointwise_resolution():
            raise ValueError("Per-point resolution requires kinematical fitting")
        if (
            enabled != self._dwba_enabled
            or attenuation != self._dwba_bulk_attenuation
        ):
            self._dwba_enabled = enabled
            self._dwba_bulk_attenuation = attenuation
            self._require_reprepare()

    def get_dwba(self):
        """Return the current DWBA fitting configuration."""
        return {
            "enabled": self._dwba_enabled,
            "bulk_attenuation": self._dwba_bulk_attenuation,
        }

    def register_fit_callback(
        self,
        function: Callable,
        bounds_low: list,
        bounds_high: list,
        init: list,
        **kwargs,
    ):
        """Register an additional parameterized crystal callback."""
        if self.xtal is None:
            raise ValueError("Crystal callbacks cannot change a frozen optical profile")
        callback = FitCallback(function, bounds_low, bounds_high, init, **kwargs)
        self.callbacks.insert(0, callback)
        self._require_reprepare()
        return callback.name

    @property
    def callback_names(self):
        """Names of registered callbacks in parameter-vector order."""
        return [callback.name for callback in self.callbacks]

    def unregister_fit_callback(self, name: str):
        """Remove one registered callback by name."""
        try:
            idx = self.callback_names.index(name)
        except ValueError as error:
            raise ValueError("%s is not a registered callback") from error
        del self.callbacks[idx]
        self._require_reprepare()

    @property
    def dw_zconstraints(self):
        """Whether Debye-Waller displacement constraints are fitted."""
        return self._dw_zconstraints

    @dw_zconstraints.setter
    def dw_zconstraints(self, enabled):
        enabled = bool(enabled)
        if enabled and self.xtal is None:
            raise ValueError("Displacement constraints require a crystal fit")
        if enabled != self._dw_zconstraints:
            self._dw_zconstraints = enabled
            self._require_reprepare()

    def _validate_kinematical_input(self):
        """Reject stored quantities unsupported by the kinematical model."""
        for ctr in self.CTRs:
            if ctr.reduction.quantity != "structure_factor":
                raise ValueError(
                    f"{ctr!r}: kinematical CTR fitting supports "
                    "structure-factor data only."
                )
        if isinstance(self.model, IncoherentModel):
            if self.model.output_quantity != "F2":
                raise ValueError(
                    f"{self.model.model_type} returns "
                    f"{self.model.output_quantity!r}, which the kinematical "
                    "path cannot consume as a squared structure factor"
                )
            self.model.validate(forward_model="kinematical")

    def _kinematic_F2(self, h, k, l):  # noqa: N802,E741
        """Return the forward model's squared structure factor.

        Prefers ``F2``. Crystal-like objects and test doubles which implement
        only ``F`` keep working through the squared-modulus fallback.

        :returns:
            Real squared structure factor in the squared units of ``F``.
        """
        squared = getattr(self.model, "F2", None)
        if callable(squared):
            return np.asarray(squared(h, k, l), dtype=np.float64)
        return np.abs(self.model.F(h, k, l)) ** 2

    def _validate_measurement_input(self):
        """Require aligned finite real data and positive uncertainties."""
        for ctr in self.CTRs:
            arrays = {
                "H": np.asarray(ctr.harr),
                "K": np.asarray(ctr.karr),
                "L": np.asarray(ctr.l),
                "observations": np.asarray(ctr.sfI),
                "uncertainties": np.asarray(ctr.err),
            }
            shape = arrays["L"].shape
            if len(shape) != 1 or any(
                values.shape != shape for values in arrays.values()
            ):
                raise ValueError(
                    f"{ctr!r}: H, K, L, observations, and uncertainties "
                    "must be one-dimensional and point-aligned"
                )
            for name in ("H", "K", "L", "observations"):
                values = arrays[name]
                if not np.isrealobj(values) or not np.all(np.isfinite(values)):
                    raise ValueError(f"{ctr!r}: {name} must be finite real values")
            uncertainty = arrays["uncertainties"]
            if (
                not np.isrealobj(uncertainty)
                or not np.all(np.isfinite(uncertainty))
                or np.any(uncertainty <= 0.0)
            ):
                raise ValueError(
                    f"{ctr!r}: uncertainties must be finite and strictly positive"
                )

    def _validate_dwba_input(self):
        """Validate measurement metadata required by live DWBA prediction."""
        if isinstance(self.model, IncoherentModel):
            self.model.validate(forward_model="dwba")
        if not isinstance(self.xtal, SXRDCrystal):
            raise TypeError("DWBA fitting requires an SXRDCrystal model")
        if self._fit_resolution and self.resolution_calculation == "sample":
            raise ValueError(
                "DWBA fitting does not support fitted-width resolution sampling; "
                "use calculation='convolve' or fixed sampling widths"
            )
        for ctr in self.CTRs:
            if ctr.reduction.polarization is None:
                raise ValueError(
                    f"{ctr!r}: DWBA fitting requires polarization-reduction "
                    "metadata"
                )
            angles = getattr(ctr, "angles", None)
            if angles is None and ctr.scan_geometry is None:
                raise ValueError(
                    f"{ctr!r}: DWBA fitting requires central angle records "
                    "or CTRScanGeometry"
                )
            if (
                self.resolution is not None
                and self.resolution_calculation == "sample"
                and ctr.scan_geometry is None
            ):
                raise ValueError(
                    f"{ctr!r}: DWBA resolution sampling requires "
                    "CTRScanGeometry; use calculation='convolve' with central "
                    "angle records"
                )

    def set_resolution(
        self, resolution, calculation=None, *, grid=None,
        gaussian_cutoff=CTRresolution._DEFAULT_GAUSSIAN_CUTOFF,
        cache_entries=_RESOLUTION_CACHE_ENTRIES, quadrature_order=25,
    ):
        """Set the L-direction resolution model used for calculated CTRs.

        :param resolution:
            Resolution model evaluated in r.l.u. along each CTR, or a mapping
            from observation labels to fixed resolution models. Pass ``None``
            to use unbroadened structure factors. A mapping, an explicit grid
            or ``None`` disables fitted resolution parameters. Call
            :meth:`prepareFit` again before evaluating the new configuration.
        :param str calculation:
            Optional resolution calculation mode: ``"sample"`` evaluates
            structure factors at quadrature points, while ``"convolve"``
            convolves calculated values on the existing L grid.
        :param grid: Optional mapping of full rod IDs to source L nodes in
            reference r.l.u. for kinematic convolution. The integration nodes
            include the measured L centers as well as the supplied nodes.
        :param gaussian_cutoff: Positive Gaussian convolution half-width in
            standard deviations. Use ``None`` for the full grid.
        :param int cache_entries: Maximum number of stored convolution weights
            shared equally across rods. Zero streams every row.
        :param int quadrature_order: Positive odd sample count for ``"sample"``.
        :raises TypeError:
            If ``resolution`` is neither ``None`` nor a resolution model.
        """
        if isinstance(resolution, Mapping):
            resolution = dict(resolution)
            if not resolution or any(
                not isinstance(key, str)
                or not isinstance(model, CTRresolution.ResolutionFunction)
                for key, model in resolution.items()
            ):
                raise TypeError(
                    "resolution mapping must associate names with resolution functions"
                )
        elif resolution is not None and not isinstance(
            resolution, CTRresolution.ResolutionFunction
        ):
            raise TypeError("resolution must be a ResolutionFunction or None")
        calculation = (
            self.resolution_calculation if calculation is None else calculation
        )
        if calculation not in {"sample", "convolve"}:
            raise ValueError("calculation must be 'sample' or 'convolve'")
        if gaussian_cutoff is not None:
            if (not isinstance(gaussian_cutoff, (float, int, np.floating, np.integer))
                    or isinstance(gaussian_cutoff, bool)
                    or not np.isfinite(gaussian_cutoff) or gaussian_cutoff <= 0):
                raise ValueError("gaussian_cutoff must be finite and positive or None")
            gaussian_cutoff = float(gaussian_cutoff)
        if (not isinstance(cache_entries, (int, np.integer))
                or isinstance(cache_entries, bool) or cache_entries < 0):
            raise ValueError("cache_entries must be a nonnegative integer")
        quadrature_order = CTRresolution._validate_quadrature_order(quadrature_order)
        if (self._dwba_enabled or self._optical_fit) and (
            grid is not None or isinstance(resolution, Mapping)
        ):
            raise ValueError(
                "Per-point resolution and source grids require kinematical fitting"
            )
        if grid is not None:
            if calculation != "convolve" or resolution is None:
                raise ValueError(
                    "A resolution source grid requires calculation='convolve'"
                )
            if not isinstance(grid, Mapping) or set(grid) != {
                c.ctr_id for c in self.CTRs
            }:
                raise ValueError("Supply one resolution grid per full measured rod ID")
            grid = {
                key: np.array(nodes, dtype=float, copy=True)
                for key, nodes in grid.items()
            }
            for key, nodes in grid.items():
                if nodes.ndim != 1 or not nodes.size or not np.all(np.isfinite(nodes)):
                    raise ValueError(f"Rod {key!r}: expected a finite 1D L grid")
        self.resolution = resolution
        self.resolution_calculation = calculation
        self._resolution_grid = grid
        self._gaussian_cutoff = gaussian_cutoff
        self._resolution_cache_entries = int(cache_entries)
        self._quadrature_order = quadrature_order
        self._measured_kernels.clear()
        self._pointwise_key = None
        self._pointwise_plans = ()
        if self._fit_resolution and (
            resolution is None or self._uses_pointwise_resolution()
        ):
            self._fit_resolution = False
            self._resolution_bounds = self.resolution_errors = None
            self._require_reprepare()
        self._invalidate_resolution_cache()
        if self._optical_fit:
            self._require_reprepare()

    def set_resolution_calculation(self, calculation):
        """Set how resolution-broadened calculated CTRs are evaluated.

        :param str calculation:
            ``"sample"`` for quadrature sampling of ``crystal.F`` or
            ``"convolve"`` for fast convolution on the existing L grid.
        :raises ValueError:
            If ``calculation`` is not a supported mode.
        """
        if calculation not in {"sample", "convolve"}:
            raise ValueError("calculation must be 'sample' or 'convolve'")
        if calculation != "convolve" and self._resolution_grid is not None:
            raise ValueError("A resolution source grid requires calculation='convolve'")
        self.resolution_calculation = calculation
        self._measured_kernels.clear()
        self._pointwise_plans = ()
        self._pointwise_key = None
        self._invalidate_resolution_cache()
        if self._optical_fit:
            self._require_reprepare()

    def calc_resolution_angles_zmode(
        self, vliegangles, fixedangle=np.deg2rad(0.1), fixed="in", **keyargs
    ):
        """Calculate and cache Z-mode angles used by an angle-dependent model.

        The cached angle records are attached to the optimizer's CTR geometry.
        Their values are in rad and remain valid while the HKL coordinates and
        experimental geometry are unchanged.

        :param HKLVlieg.VliegAngles vliegangles:
            Angle calculator configured for the CTR reference lattice.
        :param float fixedangle:
            Fixed incidence or exit angle in rad.
        :param str fixed:
            Whether ``fixedangle`` fixes the incident (``"in"``) or exit
            (``"out"``) beam angle.
        :returns:
            Cached structured angle records, one per CTR.
        :rtype: list[numpy.recarray]
        """
        angles = self.CTRs.calcAnglesZmode(
            vliegangles, fixedangle=fixedangle, fixed=fixed, **keyargs
        )
        self._invalidate_resolution_cache()
        if self._optical_fit:
            self._require_reprepare()
        return angles

    def fit_resolution(
        self, resolution, lower_bounds, higher_bounds, calculation="sample", *,
        gaussian_cutoff=CTRresolution._DEFAULT_GAUSSIAN_CUTOFF,
        cache_entries=_RESOLUTION_CACHE_ENTRIES, quadrature_order=25,
    ):
        """Include all three resolution widths in the fit parameter array.

        Resolution parameters occupy the leading three entries of the
        optimizer parameter array in this order: ``delta_l_0``, ``delta_l_1``,
        and ``delta_l_2``. The widths and their bounds are in r.l.u.

        :param CTRresolution.ResolutionFunction resolution:
            Initial box or Gaussian resolution model.
        :param sequence lower_bounds:
            Three finite lower bounds for the resolution widths in r.l.u.
        :param sequence higher_bounds:
            Three finite upper bounds for the resolution widths in r.l.u.
        :param str calculation:
            ``"sample"`` for quadrature sampling or ``"convolve"`` for
            fast convolution on the measured L grid.
        :param gaussian_cutoff: Positive Gaussian convolution half-width in
            standard deviations. Use ``None`` for the full grid.
        :param int cache_entries: Maximum number of stored convolution weights
            shared equally across rods. Zero streams every row.
        :param int quadrature_order: Positive odd sample count for ``"sample"``.
        :raises TypeError:
            If ``resolution`` is not a resolution model.
        :raises ValueError:
            If either bound sequence does not contain three valid bounds.
        """
        if not isinstance(resolution, CTRresolution.ResolutionFunction):
            raise TypeError("Only a single resolution function can have fitted widths")
        lower_bounds = np.asarray(lower_bounds, dtype=np.float64)
        higher_bounds = np.asarray(higher_bounds, dtype=np.float64)
        if lower_bounds.shape != (3,) or higher_bounds.shape != (3,):
            raise ValueError("Resolution bounds must each contain three values")
        if (
            not np.all(np.isfinite(lower_bounds))
            or not np.all(np.isfinite(higher_bounds))
            or np.any(lower_bounds < 0.0)
            or np.any(lower_bounds > higher_bounds)
        ):
            raise ValueError("Resolution bounds must be finite and nonnegative")
        self.set_resolution(
            resolution, calculation=calculation, gaussian_cutoff=gaussian_cutoff,
            cache_entries=cache_entries, quadrature_order=quadrature_order,
        )
        self._fit_resolution = True
        self._resolution_bounds = (lower_bounds, higher_bounds)
        self._require_reprepare()

    def _resolution_parameters(self):
        """Return the resolution-width fit parameters in r.l.u."""
        return np.asarray(
            (
                self.resolution.delta_l_0,
                self.resolution.delta_l_1,
                self.resolution.delta_l_2,
            ),
            dtype=np.float64,
        )

    def _set_resolution_parameters(self, parameters):
        """Set the fitted resolution widths from a three-value parameter slice."""
        values = np.asarray(parameters, dtype=np.float64)
        if values.shape != (3,):
            raise ValueError("Resolution fit parameters must contain three values")
        self.resolution = type(self.resolution)(*values)
        self._invalidate_resolution_cache()

    def _invalidate_resolution_cache(self):
        """Discard calculated amplitudes after geometry or model changes."""
        self._resolution_calculated_ctrs = None
        self._invalidate_calculated_results()

    def _invalidate_calculated_results(self):
        """Discard the last complete public prediction collection."""
        self.calculated_CTRs = None

    def _require_reprepare(self):
        """Invalidate layout-dependent state after a fit-definition change."""
        if hasattr(self, "_prepared"):
            self._prepared = False
        self._invalidate_resolution_cache()

    def _convolve_measured(self, ctr, intensity, angles):
        """Apply the same measured-grid kernel to each new trial intensity."""
        intensity = CTRresolution._validate_intensity(intensity, ctr.l.shape)
        key = (CTRresolution._resolution_geometry_key(ctr, angles), self.resolution)
        cached = self._measured_kernels.get(ctr.ctr_id)
        if cached is None or cached[0] != key:
            h, k, ell = CTRresolution._validate_intensity_coordinates(
                ctr.harr, ctr.karr, ctr.l
            )
            widths = CTRresolution._validate_widths(
                self.resolution.width(h, k, ell, angles), ell.shape
            )
            # Built-in measured convolution depends only on the ordered
            # L centers (r.l.u.), widths and kernel family. Different H,K
            # or polarization records may still give exactly the same map.
            share = type(self.resolution) in (
                CTRresolution.GaussianResolution, CTRresolution.BoxResolution
            )
            signature = None
            if share and self._resolution_cache_entries:
                signature = (
                    type(self.resolution), ell.tobytes(), widths.tobytes(),
                    self._gaussian_cutoff,
                    self._resolution_cache_entries // len(self.CTRs),
                )
                other = next((entry for entry in self._measured_kernels.values()
                              if entry[3] == signature), None)
                if other is not None:
                    self._measured_kernels[ctr.ctr_id] = (key, *other[1:])
                    return other[2] @ intensity[other[1]]
            order = np.argsort(ell)
            _, kernel = CTRresolution._convolution_plan(
                ctr, ell[order], [(np.arange(ell.size), self.resolution, widths)],
                self._resolution_cache_entries // len(self.CTRs),
                self._gaussian_cutoff,
            )
            if share:
                # Streaming rows hold the originating rod's live centers.
                shared = signature if hasattr(kernel, "nnz") else None
                self._measured_kernels[ctr.ctr_id] = key, order, kernel, shared
        else:
            _, order, kernel, _ = cached
        return kernel @ intensity[order]

    def cache_info(self):
        """Report optimizer-owned reuse separately from fit-context caches.

        Counts generated Vlieg angle records by grid and array bytes,
        distinct measured-grid sparse convolution matrices and their
        nonzero weights, and XRR angle grids and cached reflection arrays.
        Streaming rows and explicit source-grid plans are excluded.
        See also ``ctr_fitting_info()`` and ``opt.xtal.dwba.cache_info()``.
        """
        matrices = {id(plan): plan.nnz for _, _, plan, _ in
                    self._measured_kernels.values() if hasattr(plan, "nnz")}
        amplitudes = (self._optical_model._amplitudes
                      if self._optical_model is not None else {})
        return {
            "dwba_angle_grids": len(self._dwba_angle_cache),
            "dwba_angle_bytes": sum(a.nbytes for a in self._dwba_angle_cache.values()),
            "resolution_matrices": len(matrices),
            "resolution_weights": sum(matrices.values()),
            "xrr_angle_grids": len({id(grid) for grid in self._optical_grids}),
            "xrr_amplitudes": len(amplitudes),
            "xrr_amplitude_bytes": sum(
                np.asarray(a).nbytes for a in amplitudes.values()
            ),
        }

    def _uses_pointwise_resolution(self):
        return self._resolution_grid is not None or isinstance(self.resolution, Mapping)

    def _resolution_geometry_changed(self):
        """Check for in-place geometry edits between parameter-free predictions."""
        if self._uses_pointwise_resolution():
            return self._pointwise_key != self._pointwise_geometry_key()
        if self.resolution_calculation == "convolve":
            for ctr in self.CTRs:
                cached = self._measured_kernels.get(ctr.ctr_id)
                geometry = CTRresolution._resolution_geometry_key(
                    ctr, getattr(ctr, "angles", None)
                )
                if cached is None or cached[0] != (geometry, self.resolution):
                    return True
        return False

    def _pointwise_geometry_key(self):
        models = (
            self.resolution.items()
            if isinstance(self.resolution, Mapping)
            else ((None, self.resolution),)
        )
        return (
            self.resolution_calculation,
            tuple((name, id(model)) for name, model in models),
            tuple(
                CTRresolution._resolution_geometry_key(
                    ctr, getattr(ctr, "angles", None)
                )
                for ctr in self.CTRs
            ),
        )

    def _pointwise_predictions(self):
        key = self._pointwise_geometry_key()
        if self._pointwise_key != key:
            plans = []
            cache_entries = self._resolution_cache_entries // len(self.CTRs)
            for ctr in self.CTRs:
                grid = (
                    None
                    if self._resolution_grid is None
                    else self._resolution_grid[ctr.ctr_id]
                )
                plans.append(
                    CTRresolution._pointwise_resolution_plan(
                        ctr,
                        self.resolution,
                        self.resolution_calculation,
                        grid,
                        cache_entries,
                        gaussian_cutoff=self._gaussian_cutoff,
                        quadrature_order=self._quadrature_order,
                    )
                )
            self._pointwise_plans = plans
            self._pointwise_key = key
        amplitudes = []
        for (h, k, ell), kernel in self._pointwise_plans:
            intensity = CTRresolution._validate_intensity(
                self._kinematic_F2(h, k, ell), ell.shape, "model F2"
            )
            amplitudes.append(np.sqrt(kernel @ intensity))
        return CTRresolution._new_collection(
            self.CTRs, amplitudes, preserve_measurement_metadata=True
        )

    def _update_resolution_cache(self):
        """Calculate and cache resolution-broadened amplitudes for all CTRs."""
        if self.resolution is None:
            self._resolution_calculated_ctrs = None
            return
        with _kinematic_rod_batch(self.model):
            self._calculate_resolution_rods()

    def _calculate_resolution_rods(self):
        if self._uses_pointwise_resolution():
            self._resolution_calculated_ctrs = self._pointwise_predictions()
            return
        if self.resolution_calculation == "sample":
            self._resolution_calculated_ctrs = CTRresolution.sample_structure_factor(
                self.CTRs, self.model, self.resolution, self._quadrature_order
            )
            return

        amplitudes = []
        for ctr in self.CTRs:
            intensity = self._kinematic_F2(ctr.harr, ctr.karr, ctr.l)
            broadened = self._convolve_measured(
                ctr, intensity, getattr(ctr, "angles", None)
            )
            amplitudes.append(np.sqrt(broadened))
        self._resolution_calculated_ctrs = CTRresolution._new_collection(
            self.CTRs, amplitudes, preserve_measurement_metadata=True
        )

    def _append_resolution_bounds(self, bounds):
        """Prefix native resolution bounds when resolution fitting is enabled."""
        if not self._fit_resolution:
            return bounds
        return (
            np.concatenate((self._resolution_bounds[0], bounds[0])),
            np.concatenate((self._resolution_bounds[1], bounds[1])),
        )

    def _split_resolution_parameters(self, parameters):
        """Split leading resolution parameters from an optimizer vector."""
        if not self._fit_resolution:
            return parameters
        self._set_resolution_parameters(parameters[:3])
        return parameters[3:]

    def _dwba_measured_angles(self, ctr):
        """Return validated point-aligned measured Vlieg records in rad."""
        angles = getattr(ctr, "angles", None)
        if angles is None:
            return None
        angles = np.asarray(angles)
        if angles.dtype.names != _DWBA_ANGLE_NAMES or angles.shape != ctr.l.shape:
            raise ValueError(
                f"{ctr!r}: central angle records must be point-aligned Vlieg "
                "records with alpha, delta, gamma, omega, chi, and phi"
            )
        if not all(np.all(np.isfinite(angles[name])) for name in _DWBA_ANGLE_NAMES):
            raise ValueError(f"{ctr!r}: central angle records must be finite")
        return angles

    def _dwba_generated_angles(self, ctr, h, k, l):  # noqa: E741
        """Return generated Vlieg records in rad for a reference grid in r.l.u."""
        geometry = ctr.scan_geometry
        if geometry is None:
            raise ValueError(f"{ctr!r}: CTRScanGeometry is required")
        fixed_angle = 0.0 if geometry.fixed == "eq" else geometry.angle
        state = self.xtal.dwba
        cache = self._dwba_angle_cache
        try:
            # Use the actual central or displaced grid. Resolution functions
            # still run on every trial, even when their sample nodes repeat.
            # The DWBA geometry key includes U, B, the reference transform,
            # energy and ambient index. The rod owns its rule and branch.
            key = (
                geometry.fixed, fixed_angle, geometry.mirrorx,
                state._geometry_key(h, k, l, 1e-7, 1e-8),
            )
            if key in cache:
                cache.move_to_end(key)
                return cache[key].copy()
            angles = CTRplotutil._calculate_angles_zmode(
                h,
                k,
                l,
                state._vlieg_angles(),
                fixed_angle,
                fixed=geometry.fixed,
                chi=0.0,
                phi=0.0,
                hkl_transform=self.xtal.uc_bulk.refHKLTransform,
                mirrorx=geometry.mirrorx,
            )
        except (TypeError, ValueError) as error:
            raise type(error)(f"{ctr!r}: {error}") from error
        if _DWBA_ANGLE_CACHE_ENTRIES and angles.nbytes <= _DWBA_ANGLE_CACHE_BYTES:
            size = sum(record.nbytes for record in cache.values())
            while (
                len(cache) >= _DWBA_ANGLE_CACHE_ENTRIES
                or size + angles.nbytes > _DWBA_ANGLE_CACHE_BYTES
            ):
                size -= cache.popitem(last=False)[1].nbytes
            # Custom resolution models may retain or edit the supplied records.
            cache[key] = angles.copy()
        return angles

    def _dwba_central_angles(self, ctr):
        """Return authoritative measured or generated central angle records."""
        measured = self._dwba_measured_angles(ctr)
        if measured is not None:
            return measured
        return self._dwba_generated_angles(ctr, ctr.harr, ctr.karr, ctr.l)

    def _validate_dwba_central_coordinates(self, ctr, angles):
        """Require every central Vlieg record to reconstruct the measured HKL."""
        geometry = self.xtal.dwba._fit_vlieg_geometry(
            *(angles[name] for name in _DWBA_ANGLE_NAMES),
            angles_in_ambient=getattr(ctr, "angles", None) is None,
        )
        expected_hkl = np.vstack((ctr.harr, ctr.karr, ctr.l))
        if not np.allclose(
            geometry.hkl_reference, expected_hkl, rtol=1e-7, atol=1e-8
        ):
            raise ValueError(
                f"{ctr!r}: central angle records do not reproduce every "
                "measured H, K, and L"
            )

    @staticmethod
    def _dwba_beam_directions(angles):
        """Return incident and outgoing unit directions in the sample frame."""
        alpha = angles["alpha"]
        delta = angles["delta"]
        gamma = angles["gamma"]
        omega = angles["omega"]
        cos_omega = np.cos(omega)
        sin_omega = np.sin(omega)

        incident_alpha = np.stack(
            (np.zeros_like(alpha), np.cos(alpha), -np.sin(alpha)), axis=-1
        )
        outgoing_alpha = np.stack(
            (
                np.sin(delta) * np.cos(gamma),
                np.cos(delta) * np.cos(gamma),
                np.sin(gamma),
            ),
            axis=-1,
        )

        def rotate_to_sample(vectors):
            rotated = np.empty_like(vectors)
            rotated[..., 0] = (
                cos_omega * vectors[..., 0] - sin_omega * vectors[..., 1]
            )
            rotated[..., 1] = (
                sin_omega * vectors[..., 0] + cos_omega * vectors[..., 1]
            )
            rotated[..., 2] = vectors[..., 2]
            return rotated

        return rotate_to_sample(incident_alpha), rotate_to_sample(outgoing_alpha)

    def _validate_dwba_sampling_geometry(self, ctr, central_angles):
        """Require a scan rule reproducing the central measured geometry."""
        if getattr(ctr, "angles", None) is None:
            return
        generated = self._dwba_generated_angles(
            ctr, ctr.harr, ctr.karr, ctr.l
        )
        central_directions = self._dwba_beam_directions(central_angles)
        generated_directions = self._dwba_beam_directions(generated)
        equivalent = all(
            np.allclose(central, solved, rtol=1e-7, atol=1e-8)
            for central, solved in zip(central_directions, generated_directions)
        )
        if not equivalent:
            raise ValueError(
                f"{ctr!r}: CTRScanGeometry does not reproduce the central "
                "measured geometry or scattering branch"
            )

    def _dwba_channel(self, observable, *angles, **options):
        result = self.model.dwba.evaluate_from_vlieg(*angles, **options)
        return getattr(result, observable), result.amplitude_prefactor

    @contextmanager
    def _dwba_channels(self):
        """Reuse matching domain intensities before resolution and reduction."""
        state = self.model.dwba
        cache = _dwba_work.get()
        structure = None
        model = self.model
        native = type(model) is SXRDCrystal
        if cache is not None and (
            type(model) in (SurfaceHeightDomains, PoissonHeightDomains)
            or (native and model._has_height_boundary()
                and (model._has_inc_domains() or state.profile._single_dry_fit()))
        ):
            structure = _dwba_crystal_key(self.xtal)
        if structure is None:
            with state.batch():
                yield self._dwba_channel
            return

        if native:
            base = ("domain_intensity", structure)
        else:
            fraction = model._validated_fraction()
            base = ("height_endpoints", structure, model.surface,
                    model.exact_layer_count, model.optical_reference)
        domains = self.xtal._has_inc_domains()
        active = False

        def _channel(observable, *angles, **options):
            nonlocal active
            # Use actual measured/generated Vlieg rays (radians), including
            # displaced resolution nodes, polarization and bulk attenuation.
            key = (*base, _fingerprint(*angles), tuple(options.items()))
            cached = cache.get(key)
            if cached is not None:
                if native:
                    return cached[observable], cached["prefactor"]
                endpoints, flux, prefactor = cached
                intensity = 0.
                for probability, coherent, incoherent in endpoints:
                    intensity += probability * (
                        (1 - fraction) * coherent + fraction * incoherent
                    )
                if observable == "reflectivity":
                    intensity *= flux
                return intensity, prefactor

            # A pure fraction step can serve every rod without constructing
            # the conditional crystals or freezing an optical stack.
            if not active:
                stack.enter_context(state.batch())
                active = True
            if native:
                result = state.evaluate_from_vlieg(*angles, **options)
                # Preserve the domain sum's original flux weighting for R.
                # Do not keep the large prepared waves alive via the result.
                values = dict(field_intensity=np.asarray(result.field_intensity),
                              reflectivity=np.asarray(result.reflectivity),
                              prefactor=np.asarray(result.amplitude_prefactor))
                for array in values.values():
                    array.setflags(write=False)
                cache.put(key, values, sum(a.nbytes for a in values.values()))
                return values[observable], values["prefactor"]
            endpoints = []
            if domains:
                options["_fit_endpoints"] = endpoints
            result = state.evaluate_from_vlieg(*angles, **options)
            if not domains:
                endpoints.append((1., result.coherent_intensity,
                                  result.incoherent_intensity))
            # At zero fraction the shared-field shortcut may omit the
            # incoherent endpoint entirely. Never infer it from the mixture.
            if endpoints and all(inc is not None for _, _, inc in endpoints):
                flux = np.asarray(result.flux_factor)
                flux.setflags(write=False)
                prefactor = np.asarray(result.amplitude_prefactor)
                prefactor.setflags(write=False)
                size = flux.nbytes + prefactor.nbytes
                size += sum(c.nbytes + i.nbytes for _, c, i in endpoints)
                cache.put(key, (tuple(endpoints), flux, prefactor), size)
            return getattr(result, observable), result.amplitude_prefactor

        with ExitStack() as stack:
            yield _channel

    def _dwba_intensity_and_prefactor(self, ctr, angles, evaluate):
        """Evaluate requested polarization pairs and return intensity and c.

        Reflectivity data get the flux reflectivity R (``reflectivity``,
        including the normal-flux factor off specular). Structure-factor data
        get the field intensity ``|r|^2``, which converts to an effective
        ``|F|`` through the amplitude prefactor c.
        """
        reduction = ctr.reduction.polarization
        observable = (
            "reflectivity"
            if ctr.reduction.quantity == "reflectivity"
            else "field_intensity"
        )
        intensity = None
        prefactor = None
        pairs = self.xtal.dwba._polarization_pairs(
            reduction.s_fraction, reduction.outgoing
        )
        for polarization_i, polarization_f, weight in pairs:
            values, channel_prefactor = evaluate(
                observable,
                *(angles[name] for name in _DWBA_ANGLE_NAMES),
                angles_in_ambient=getattr(ctr, "angles", None) is None,
                polarization_i=polarization_i,
                polarization_f=polarization_f,
                bulk_mode="semi_infinite",
                bulk_attenuation=self._dwba_bulk_attenuation,
            )
            contribution = weight * np.asarray(values)
            intensity = (
                contribution if intensity is None else intensity + contribution
            )
            if prefactor is None:
                prefactor = np.asarray(channel_prefactor)
        intensity = np.asarray(intensity, dtype=np.float64)
        if not np.all(np.isfinite(intensity)) or np.any(intensity < 0.0):
            raise ValueError(
                f"{ctr!r}: DWBA {observable} is not nonnegative finite"
            )
        return intensity, prefactor

    def _dwba_prediction(self, ctr, evaluate=None):
        """Return one live DWBA prediction in the CTR's stored quantity."""
        if evaluate is None:
            evaluate = self._dwba_channel
        central_angles = self._dwba_central_angles(ctr)
        self._validate_dwba_central_coordinates(ctr, central_angles)
        if self.resolution is None:
            intensity, prefactor = self._dwba_intensity_and_prefactor(
                ctr, central_angles, evaluate
            )
            broadened = intensity
        elif self.resolution_calculation == "convolve":
            intensity, prefactor = self._dwba_intensity_and_prefactor(
                ctr, central_angles, evaluate
            )
            broadened = self._convolve_measured(ctr, intensity, central_angles)
        else:
            self._validate_dwba_sampling_geometry(ctr, central_angles)
            sampled_prefactor = {}

            def intensity_at(h, k, l):  # noqa: E741
                angles = self._dwba_generated_angles(ctr, h, k, l)
                values, prefactors = self._dwba_intensity_and_prefactor(
                    ctr, angles, evaluate
                )
                points = ctr.l.size
                order = values.size // points
                sampled_prefactor["central"] = np.asarray(prefactors).reshape(
                    points, order
                )[:, order // 2]
                return values

            broadened = CTRresolution.sample_intensity(
                ctr.harr,
                ctr.karr,
                ctr.l,
                intensity_at,
                self.resolution,
                central_angles,
                self._quadrature_order,
            )
            prefactor = sampled_prefactor["central"]

        if ctr.reduction.quantity == "reflectivity":
            return np.ascontiguousarray(broadened)
        polarization_factor = ctr.reduction.polarization.polarization_factor
        if polarization_factor is None:
            polarization_factor = 1.0
        prediction = np.sqrt(broadened / polarization_factor) / np.abs(prefactor)
        return np.ascontiguousarray(prediction)

    def _calculated_value(self, ctr, index):
        """Return the calculated value for one CTR in its stored quantity."""
        if self._dwba_enabled:
            return self._dwba_prediction(ctr)
        if self.resolution is None:
            return np.sqrt(self._kinematic_F2(ctr.harr, ctr.karr, ctr.l))
        if self._resolution_calculated_ctrs is None:
            self._update_resolution_cache()
        return self._resolution_calculated_ctrs[index].sfI

    def _optical_alpha(self, l_values):
        """Convert specular reference L to the physical glancing angle in rad."""
        q001 = self._optical_model.reference_001
        if np.linalg.norm(q001[:2]) > 1e-8 * np.linalg.norm(q001):
            raise ValueError("The reference 00L rod is not normal to the surface")
        k = self._optical_model.ambient_wave_number
        sine = np.asarray(l_values) * q001[2] / (2 * k)
        if np.any(sine <= 0.0) or np.any(sine > 1.0):
            raise ValueError("Optical fit requires physical positive specular angles")
        return np.arcsin(sine)

    def _prepare_optical_angles(self, ctr):
        """Validate one specular R measurement and freeze its angle records."""
        if ctr.reduction.quantity != "reflectivity":
            raise ValueError("Optical profile fitting requires reflectivity data")
        if np.any(np.abs(ctr.harr) > 1e-8) or np.any(np.abs(ctr.karr) > 1e-8):
            raise ValueError("Optical profile fitting requires specular 00L data")
        if ctr.reduction.polarization is None:
            raise ValueError("Optical profile fitting requires polarization metadata")
        alpha = self._optical_alpha(ctr.l)
        angles = self._dwba_measured_angles(ctr)
        if angles is None:
            if ctr.scan_geometry is None or ctr.scan_geometry.fixed != "eq":
                raise ValueError(
                    "Specular 00L data require an equal-angle CTRScanGeometry"
                )
            # For specular z mode delta vanishes and the sample azimuth is free.
            angles = np.zeros(len(alpha), dtype=CTRplotutil._ANGLE_DTYPE)
            angles["alpha"] = angles["gamma"] = alpha
            return angles
        if self._optical_model.has_water:
            raise ValueError("External Vlieg angles require cell refraction geometry")
        if any(np.any(np.abs(angles[name]) > 1e-12) for name in ("chi", "phi")):
            raise ValueError("Optical Vlieg geometry requires chi=phi=0")
        incident, outgoing = self._dwba_beam_directions(angles)
        if not (
            np.allclose(incident[:, :2], outgoing[:, :2], rtol=0, atol=1e-8)
            and np.allclose(angles["alpha"], alpha, rtol=1e-7, atol=1e-8)
            and np.allclose(angles["gamma"], alpha, rtol=1e-7, atol=1e-8)
        ):
            raise ValueError(
                "Measured Vlieg angles do not reproduce the specular 00L points"
            )
        if (
            self.resolution is not None and self.resolution_calculation == "sample"
            and (ctr.scan_geometry is None or ctr.scan_geometry.fixed != "eq")
        ):
            raise ValueError("Specular sampling requires an equal-angle scan rule")
        return angles.copy()

    def _prepare_optical_grids(self):
        """Share exact, immutable central glancing-angle grids in radians."""
        angles = tuple(self._prepare_optical_angles(ctr) for ctr in self.CTRs)
        grids = {}
        prepared = []
        for records in angles:
            # The structured records are strided. Use one compact float64
            # buffer per distinct scan as both solver input and exact key.
            data = np.asarray(records["alpha"], dtype=float).tobytes()
            if data not in grids:
                grids[data] = np.frombuffer(data, dtype=float)
            prepared.append(grids[data])
        self._optical_angles = angles
        self._optical_grids = tuple(prepared)

    def _optical_predictions(self, channel_predictor=None):
        """Return reduced specular R, sharing equal grids across measurements."""
        if channel_predictor is None:
            channel_predictor = self._optical_model.reflectivity
        cache = {}
        predictions = []

        def intensity(alpha, reduction):
            values = np.zeros(alpha.shape, dtype=float)
            grid_key = _angle_key(alpha)
            channels = (("s", reduction.s_fraction), ("p", 1.0 - reduction.s_fraction))
            for pol, weight in channels:
                if not weight or reduction.outgoing not in (pol, "unanalysed"):
                    continue
                key = pol, grid_key
                if key not in cache:
                    cache[key] = channel_predictor(alpha, polarization=pol)
                values += weight * cache[key]
            return values

        for ctr, angles, alpha in zip(
            self.CTRs, self._optical_angles, self._optical_grids, strict=True
        ):
            reduction = ctr.reduction.polarization
            coords = (ctr.harr, ctr.karr, ctr.l)
            if self.resolution is not None and self.resolution_calculation == "sample":
                def sampled(h, k, l_values, reduction=reduction):
                    return intensity(self._optical_alpha(l_values), reduction)

                values = CTRresolution.sample_intensity(
                    *coords, sampled, self.resolution, angles, self._quadrature_order
                )
            else:
                values = intensity(alpha, reduction)
                if self.resolution is not None:
                    values = self._convolve_measured(ctr, values, angles)
            predictions.append(values)
        return predictions

    def _angle_correction(self, ctr):
        """Return the multiplicative legacy correction for one measured CTR."""
        return 1.0

    def _calculation_inputs(self, *, optical_channel=None):
        """Return model, observation, and uncertainty values per CTR."""
        if self._optical_fit:
            predictions = self._optical_predictions(optical_channel)
        elif self._dwba_enabled:
            with self._dwba_channels() as evaluate:
                predictions = [
                    self._dwba_prediction(ctr, evaluate) for ctr in self.CTRs
                ]
        else:
            with _kinematic_rod_batch(self.model):
                predictions = [
                    self._calculated_value(ctr, index)
                    for index, ctr in enumerate(self.CTRs)
                ]
        calculations = []
        for ctr, prediction in zip(self.CTRs, predictions):
            angle_correction = self._angle_correction(ctr)
            calculations.append(
                _CTRCalculation(
                    ctr=ctr,
                    prediction=prediction,
                    observation=ctr.sfI * angle_correction,
                    uncertainty=ctr.err * angle_correction,
                    angle_correction=angle_correction,
                )
            )
        return tuple(calculations)

    def _effective_objective_weight(self, ctr):
        """Return the scale estimator's effective per-point rod weight."""
        return ctr.weight

    def _scale_group_label(self, calculations, policy):
        """Describe a fitted scale group for an actionable error message."""
        if policy == "scaled":
            return f"rod {calculations[0].ctr.ctr_id!r}"
        identifiers = [calculation.ctr.ctr_id for calculation in calculations]
        return f"global group {identifiers!r}"

    def _estimate_scale(self, calculations, policy):
        """Estimate one positive prediction multiplier for a fitted group."""
        weighted_prediction_norm = 0.0
        weighted_overlap = 0.0
        for calculation in calculations:
            weight = self._effective_objective_weight(calculation.ctr)
            inverse_variance = calculation.uncertainty**-2
            weighted_prediction_norm += np.sum(
                weight * calculation.prediction**2 * inverse_variance
            )
            weighted_overlap += np.sum(
                weight
                * calculation.prediction
                * calculation.observation
                * inverse_variance
            )

        label = self._scale_group_label(calculations, policy)
        parameters = np.asarray(self.get_parameters()).tolist()
        if not np.isfinite(weighted_prediction_norm) or (
            weighted_prediction_norm <= 0.0
        ):
            if weighted_prediction_norm == 0.0:
                reason = "weighted prediction norm is zero"
            elif not np.isfinite(weighted_prediction_norm):
                reason = "weighted prediction norm is non-finite"
            else:
                reason = "weighted prediction norm is nonpositive"
            raise _ScaleEstimationError(
                f"Scale estimation failed for {label} at the current "
                f"parameters {parameters}: {reason}. Choose different "
                "starting parameters or use a fixed scale when appropriate."
            )

        scale = weighted_overlap / weighted_prediction_norm
        if not np.isfinite(scale) or scale <= 0.0:
            raise _ScaleEstimationError(
                f"Scale estimation failed for {label} at the current "
                f"parameters {parameters}: analytical scale is nonpositive "
                f"or non-finite (a={scale!r}). Choose different starting "
                "parameters or use a fixed scale when appropriate."
            )
        return scale

    def _scaled_calculations(self, *, optical_channel=None):
        """Return policy-grouped calculations with prediction-side scales."""
        self._validate_scale_configuration(
            self._scale_policy_defaults, self._scale_policy_overrides
        )
        calculations = self._calculation_inputs(optical_channel=optical_channel)
        scales = [None] * len(calculations)
        global_indices = []
        try:
            for index, calculation in enumerate(calculations):
                policy = self._resolved_scale_policy(calculation.ctr)
                if policy == "fixed":
                    scales[index] = 1.0
                elif policy == "scaled":
                    scales[index] = self._estimate_scale(
                        (calculation,), policy
                    )
                else:
                    global_indices.append(index)

            if global_indices:
                members = tuple(calculations[index] for index in global_indices)
                global_scale = self._estimate_scale(members, "global")
                for index in global_indices:
                    scales[index] = global_scale
        except _ScaleEstimationError:
            self._invalidate_resolution_cache()
            raise

        return tuple(
            _ScaledCalculation(calculation, scale)
            for calculation, scale in zip(calculations, scales)
        )

    def _require_prepared(self):
        """Reject evaluation before the current fit layout is prepared."""
        if not self._prepared:
            raise RuntimeError(
                "CTR fit evaluation requires prepareFit() after constructing "
                "or changing the fit definition"
            )

    def _publish_calculated_ctrs(self, calculations):
        """Publish final scaled predictions without observation errors."""
        predicted = copy.deepcopy(self.CTRs)
        coherent = not self._optical_fit and getattr(
            self.model,
            "has_coherent_amplitude",
            callable(getattr(self.model, "F", None)),
        )
        for ctr, calculation in zip(predicted, calculations):
            ctr.sfI = np.ascontiguousarray(calculation.scaled_prediction)
            ctr.err = None
            ctr.withErr = False
            if not coherent:
                ctr.phi = None
        name = getattr(self.CTRs, "name", "calculated CTRs")
        self.calculated_CTRs = CTRplotutil.CTRCollection(predicted, name=name)

    def _evaluate(self, x=None):
        """Evaluate and publish the common final-result pipeline."""
        self._require_prepared()
        self._invalidate_calculated_results()
        try:
            if x is not None:
                self.set_parameters(x)
            elif (
                not self._dwba_enabled
                and not self._optical_fit
                and self.resolution is not None
                and (
                    self._resolution_calculated_ctrs is None
                    or self._resolution_geometry_changed()
                )
            ):
                self._update_resolution_cache()
            calculations = self._scaled_calculations()
            self._publish_calculated_ctrs(calculations)
        except Exception:
            self._invalidate_calculated_results()
            raise
        return calculations

    def _model_parameters(self):
        """Return the model-owned tail of the fit parameter vector.

        For a wrapper this is its local block followed by the wrapped
        crystal's, which the wrapper splits internally.
        """
        return self.model.getInitialParameters()

    def _set_model_parameters(self, parameters):
        """Set parameters owned by the fitted forward model."""
        if (not self._dwba_enabled and not self._optical_fit
                and type(self.model) is SXRDCrystal
                and "setParameters" not in vars(self.model)
                and getattr(self.model, "_optical_modifiers", None)):
            self.model._set_fit_parameters(parameters, kinematic=True)
        else:
            self.model.setParameters(parameters)

    def _set_crystal_optical_parameters(self, parameters):
        """Update the modifier block alone when the fitted structure is unchanged."""
        if self._optical_structure is not None:
            count = len(self._optical_structure)
            if np.array_equal(parameters[:count], self._optical_structure):
                self._optical_model.setParameters(parameters[count:])
                if self.callbacks:
                    self._optical_structure = None
                return
        # Invalidate first so retries recover even after a structural error.
        self._optical_structure = None
        self.model.setParameters(parameters)

    def _refresh_crystal_optics(self):
        """Freeze crystalline optics and bind the fitted crystal's live modifiers."""
        profile = self.xtal.dwba.profile
        if self.model is self.xtal and (self.callbacks or profile._single_dry_fit()):
            # Callbacks can update arbitrary crystal arrays, even when their
            # numeric arguments repeat. A dry structural proposal may also
            # have frozen its validated stack already. Check live contents.
            optical = profile._evaluator()
        else:
            optical = profile.freeze(self.model)
        self._optical_model = optical
        current = self.model.getInitialParameters()
        n_structural = len(current) - len(optical.parameter_list())
        self._prepare_optical_grids()
        self._optical_structure = current[:n_structural].copy()

    def _prepend_model_bounds(self, bounds):
        """Add subclass-owned parameters ahead of the model bounds."""
        return bounds

    def _set_model_errors(self, errors):
        """Forward the model-owned error tail to the forward model."""
        self.model.setFitErrors(errors)

    def _model_parameter_names(self):
        """Return names for subclass and forward-model parameters."""
        return list(self.model.fitparnames)

    def _fit_parameter_names(self):
        """Build names in the same order as the fit parameter vector."""
        names = []
        if self._fit_resolution:
            names.extend(
                (
                    "resolution_delta_l_0",
                    "resolution_delta_l_1",
                    "resolution_delta_l_2",
                )
            )
        for callback in self.callbacks:
            names.extend(callback.parnames)
        names.extend(self._model_parameter_names())
        if len(names) != len(set(names)):
            duplicates = sorted(
                name for name in set(names) if names.count(name) > 1
            )
            raise ValueError(
                "Duplicate fit parameter names are not allowed: "
                + ", ".join(duplicates)
            )
        return names

    def prepareFit(self):
        """Prepare model, callback, constraint, and resolution fit state.

        This validates the data and parameter layout and publishes the initial
        final prediction in :attr:`calculated_CTRs`.
        """
        self._prepared = False
        self._dwba_angle_cache.clear()
        self._invalidate_resolution_cache()
        if not self.CTRs:
            raise ValueError("Cannot prepare a fit without CTR data")
        for ctr in self.CTRs:
            if ctr.l.size == 0 or ctr.sfI.size == 0:
                raise ValueError(f"Cannot prepare a fit with empty CTR {ctr!r}")
            if ctr.err is None:
                raise ValueError(f"Cannot prepare a fit without errors for {ctr!r}")
        try:
            self._validate_measurement_input()
            if self._optical_fit:
                if self.xtal is not None:
                    self._refresh_crystal_optics()
                else:
                    self._prepare_optical_grids()
            elif self._dwba_enabled:
                self._validate_dwba_input()
            else:
                self._validate_kinematical_input()
            # `startp`, `lower_bounds` and `higher_bounds` keep their existing
            # model-block scope. `self.bounds`, `fitparnames`,
            # `get_parameters()` and `n_parameters` describe the full vector.
            self.startp, self.lower_bounds, self.higher_bounds = (
                self.model.getStartParamAndLimits()
            )
            self.bounds = self._prepend_model_bounds(
                (self.lower_bounds, self.higher_bounds)
            )
            for ctr in self.CTRs:
                ctr.invrelerrsqrd_weight = ctr.weight * ctr.err**-2
            for callback in reversed(self.callbacks):
                self.bounds = (
                    np.concatenate((callback.bounds[0], self.bounds[0])),
                    np.concatenate((callback.bounds[1], self.bounds[1])),
                )
            self.bounds = self._append_resolution_bounds(self.bounds)
            self.fitparnames = self._fit_parameter_names()
            for name, constraint in self._named_constraints.items():
                missing = set(constraint.names).difference(self.fitparnames)
                if missing:
                    raise ValueError(
                        f"Constraint {name!r}: unknown fit parameters {sorted(missing)}"
                    )
            self.nic = self.get_inequalconstraints().size
            # Model-scoped, matching current behavior: resolution, callback
            # and angle-correction prefixes expose no prior API.
            self.priors = self.model.priors
            self._prepared = True
            self.n_parameters = len(self.get_parameters())
            if len(self.fitparnames) != self.n_parameters or len(
                self.bounds[0]
            ) != self.n_parameters:
                raise ValueError(
                    "Prepared fit vector is inconsistent: "
                    f"{self.n_parameters} values, {len(self.fitparnames)} "
                    f"names, {len(self.bounds[0])} bounds"
                )
            self._prepared_signature = self._model_signature()
            self._evaluate()
        except Exception:
            self._prepared = False
            self._invalidate_calculated_results()
            raise

    def _model_signature(self):
        """Return the structural layout of the model parameter block.

        Names, count, and bounds. A change to any of them means the prepared
        vector no longer describes the model, so slicing it would silently
        address the wrong parameters.
        """
        if self._optical_fit and self.model is self.xtal:
            # The fit layout depends on parameter declarations alone. Rebuilding
            # atomic basis values or coupling metadata on every XRR trial costs
            # more than the optical solve on short scans.
            structure = [
                par for block in self.xtal.parameters.values() for par in block
            ]
            for owner in (self.xtal.uc_bulk, *self.xtal.uc_surface_list):
                structure.extend(owner.parameter_list())
            structure.extend(self._optical_model.parameter_list())
            return tuple((par.name, tuple(par.limits)) for par in structure)
        start, lower, upper = self.model.getStartParamAndLimits()
        return (
            tuple(self.model.fitparnames),
            len(start),
            tuple(np.asarray(lower, dtype=np.float64).tolist()),
            tuple(np.asarray(upper, dtype=np.float64).tolist()),
        )

    def _require_current_signature(self):
        """Reject a stale layout after structural parameter changes."""
        if self._prepared_signature is None:
            return
        if self._model_signature() != self._prepared_signature:
            self._prepared = False
            raise ValueError(
                "Fit parameters were added, removed, renamed, or re-bounded "
                "on optimizer.model after prepareFit(). Call prepareFit() "
                "again before evaluating or setting parameters."
            )

    def get_bounds(self):
        return self.bounds

    def get_parameters(self):
        parameters = self._model_parameters()
        for callback in reversed(self.callbacks):
            parameters = np.concatenate(
                (callback.get_parameters(self.xtal), parameters)
            )
        if self._fit_resolution:
            parameters = np.concatenate((self._resolution_parameters(), parameters))
        return parameters

    def set_parameters(self, x):
        """Set resolution, callback, and model parameters in layout order."""
        self._require_current_signature()
        self._invalidate_calculated_results()
        x = self._split_resolution_parameters(x)
        live_xrr = self._optical_fit and self.xtal is not None
        if live_xrr:
            # Crystal setters restore basis_0 before applying fit parameters.
            # Apply them first, so a callback can then edit fixed crystal inputs.
            callback_size = sum(cb.n_pars for cb in self.callbacks)
            self._set_crystal_optical_parameters(x[callback_size:])
        counter = 0
        if self.callbacks and self._dwba_enabled:
            # A callback may replace geometry dependencies even on a retry.
            self._dwba_angle_cache.clear()
        for callback in self.callbacks:
            callback.set_parameters(
                self.xtal, x[counter : counter + callback.n_pars]
            )
            counter += callback.n_pars
        if live_xrr:
            if self._optical_structure is None and self._prepared:
                self._refresh_crystal_optics()
        else:
            self._set_model_parameters(x[counter:])
        if not self._dwba_enabled and not self._optical_fit:
            self._update_resolution_cache()

    def set_errors(self, xerror):
        """Split fitted errors across resolution, callbacks, and model."""
        self.errors = xerror
        if xerror is None:
            self.resolution_errors = None
            for callback in self.callbacks:
                callback.set_errors(None)
            self._set_model_errors(None)
            return
        xerror = np.asarray(xerror)
        if self._fit_resolution:
            self.resolution_errors = xerror[:3]
            xerror = xerror[3:]
        counter = 0
        for callback in self.callbacks:
            callback.set_errors(xerror[counter : counter + callback.n_pars])
            counter += callback.n_pars
        self._set_model_errors(xerror[counter:])

    def weighted_residues2(self, x=None):
        """Return squared weighted residuals in flattened CTR order."""
        return self.weighted_residues(x) ** 2

    def residues(self, x=None):
        """Return observation-minus-prediction values in flattened CTR order."""
        return np.concatenate(
            [calculation.residual for calculation in self._evaluate(x)]
        )

    def flat_data(self, specular=True):
        """Return stored observations and uncertainties in flattened CTR order."""
        dat = []
        err = []
        for i, ctr in enumerate(
            filter(lambda x: specular or x.hk != (0, 0), self.CTRs)
        ):
            dat.append(ctr.sfI)
            err.append(ctr.err)
        return np.concatenate(dat), np.concatenate(err)

    @property
    def nopoints(self):
        """Number of stored specular and nonspecular data points."""
        F, err = self.flat_data()
        return F.size

    def flat_prediction(self, x=None, *, specular=True):
        """Return final predictions in flattened CTR order.

        :param array-like x: Optional complete fitted parameter vector.
        :param bool specular: Include the ``(0, 0)`` rod when true.
        :returns: Final F or R predictions after analytical scaling.
        :rtype: numpy.ndarray
        """
        calculations = self._evaluate(x)
        selected = [
            calculation.scaled_prediction
            for calculation in calculations
            if specular or calculation.values.ctr.hk != (0, 0)
        ]
        if not selected:
            return np.empty(0, dtype=np.float64)
        return np.concatenate(selected)

    def flat_Fcalc(self, x=None):
        """Return final F predictions, rejecting collections containing R."""
        if any(
            ctr.reduction.quantity != "structure_factor" for ctr in self.CTRs
        ):
            raise ValueError(
                "flat_Fcalc only supports structure-factor data; use "
                "flat_prediction for reflectivity or mixed collections"
            )
        return self.flat_prediction(x)

    def _rfactor(self, calculations, quantity, label):
        """Return an R factor for one stored quantity selection."""
        selected = [
            calculation
            for calculation in calculations
            if calculation.values.ctr.reduction.quantity == quantity
        ]
        if not selected:
            return None
        denominator = sum(
            np.sum(np.abs(calculation.values.observation))
            for calculation in selected
        )
        if denominator == 0.0:
            warnings.warn(
                f"Cannot calculate {label}: the observed-value denominator is zero",
                RuntimeWarning,
            )
            return None
        numerator = sum(
            np.sum(np.abs(calculation.residual)) for calculation in selected
        )
        return numerator / denominator

    def Rfactor(self, x=None):
        """Return the structure-factor R diagnostic, or ``None`` without F."""
        return self._rfactor(
            self._evaluate(x), "structure_factor", "Rfactor"
        )

    def Rfactor_R(self, x=None):
        """Return the reflectivity R diagnostic, or ``None`` without R."""
        return self._rfactor(self._evaluate(x), "reflectivity", "Rfactor_R")

    def weighted_residues(self, x=None):
        """Return normalized residuals with linear per-rod objective weights."""
        return np.concatenate(
            [
                np.sqrt(calculation.values.ctr.weight)
                * calculation.residual
                / calculation.values.uncertainty
                for calculation in self._evaluate(x)
            ]
        )

    def weighted_residues_errors(self, x=None):
        """Return weighted residuals and raw supplied uncertainties."""
        calculations = self._evaluate(x)
        residues = [
            np.sqrt(calculation.values.ctr.weight)
            * calculation.residual
            / calculation.values.uncertainty
            for calculation in calculations
        ]
        errors = [calculation.values.ctr.err for calculation in calculations]
        return np.concatenate(residues), np.concatenate(errors)

    def log_prob(self, x):
        """Return the Gaussian log likelihood for a parameter vector."""
        try:
            resid, err = self.weighted_residues_errors(x)
        except _ScaleEstimationError:
            return -np.inf
        return -0.5 * np.sum(resid**2 + np.log(2 * np.pi * err**2))

    def _register_constraint(self, name, constraint):
        if not isinstance(name, str) or not name or name in self._named_constraints:
            raise ValueError("Constraint name must be a unique nonempty string")
        self._named_constraints[name] = constraint
        self._require_reprepare()

    def add_linear_constraint(self, name, coefficients, *, lower=None, upper=None):
        """Register bounds on a weighted sum of named fit coordinates."""
        if not isinstance(coefficients, Mapping):
            raise TypeError("coefficients must map parameter names to finite numbers")
        self._register_constraint(
            name,
            _NamedConstraint(
                tuple(coefficients),
                tuple(map(float, coefficients.values())),
                None,
                lower,
                upper,
            ),
        )

    def add_constraint(
        self, name, parameter_names, function, *, lower=None, upper=None
    ):
        """Register bounds on a scalar function of the named fit coordinates."""
        if isinstance(parameter_names, str):
            raise TypeError("parameter_names must be a sequence of names")
        self._register_constraint(
            name, _NamedConstraint(tuple(parameter_names), None, function, lower, upper)
        )

    def remove_constraint(self, name):
        """Remove a registered user constraint and invalidate fit preparation."""
        del self._named_constraints[name]
        self._require_reprepare()

    def constraintsToDict(self):
        """Export ordered constraint definitions for a fit companion."""
        result = {}
        for index, (name, constraint) in enumerate(self._named_constraints.items()):
            record = {
                "name": name,
                "parameters": np.asarray(
                    [p.encode("utf-8") for p in constraint.names], dtype="S"
                ),
            }
            if constraint.coefficients is not None:
                record["coefficients"] = np.asarray(constraint.coefficients)
            for side in ("lower", "upper"):
                value = getattr(constraint, side)
                if value is not None:
                    record[side] = float(value)
            result[str(index)] = record
        return result

    def constraintsFromDict(self, data, *, functions=None):
        """Restore definitions atomically and rebind functions by constraint name."""
        restored = {}
        records = {
            key: record for key, record in data.items() if not key.startswith("@")
        }
        for index in range(len(records)):
            record = records[str(index)]
            name = CTRplotutil._nx_text(record["name"])
            if not name or name in restored:
                raise ValueError(f"Invalid or duplicate constraint name {name!r}")
            parameters = tuple(CTRplotutil._nx_text(p) for p in record["parameters"])
            coefficients = record.get("coefficients")
            function = None
            if coefficients is None:
                if functions is None or name not in functions:
                    raise ValueError(f"Missing function for constraint {name!r}")
                function = functions[name]
            else:
                coefficients = tuple(map(float, coefficients))
            restored[name] = _NamedConstraint(
                parameters,
                coefficients,
                function,
                record.get("lower"),
                record.get("upper"),
            )
        self._named_constraints = restored
        self._require_reprepare()

    def _dw_constraints(self):
        if not self.dw_zconstraints:
            return np.array([], dtype=np.float64)
        dwc_enable = self.xtal.getSurfaceDWConstraintEnable()
        sur_basis = self.xtal.getSurfaceBasis()[dwc_enable]
        sur_basis = sur_basis[np.argsort(sur_basis[:, 3])]
        iDWconstr = np.diff(
            self.xtal.uc_bulk.basis[0, 4] - sur_basis[:, 4], prepend=0
        )
        oDWconstr = np.diff(
            self.xtal.uc_bulk.basis[0, 5] - sur_basis[:, 5], prepend=0
        )
        return np.concatenate((iDWconstr, oDWconstr))

    def _constraint_residuals(self, x):
        dw = self._dw_constraints()
        if not self._named_constraints:
            return dw
        parameters = dict(zip(self.fitparnames, x, strict=True))
        named = [
            residual
            for constraint in self._named_constraints.values()
            for residual in constraint.residuals(parameters)
        ]
        return np.concatenate((dw, named))

    def get_inequalconstraints(self):
        """Return DW and registered named residuals (each feasible at ≤ 0)."""
        x = self.get_parameters() if self._named_constraints else ()
        return self._constraint_residuals(x)

    def get_nic(self):
        """Return the number of active inequality constraints."""
        return self.nic

    def fitness(self, x):
        try:
            objective = np.sum(self.weighted_residues2(x))
        except _ScaleEstimationError:
            objective = np.inf
        if self.dw_zconstraints or self._named_constraints:
            return np.concatenate(
                ([objective], self._constraint_residuals(x))
            )
        return [objective]

    def _fitted_scale_count(self):
        """Return the number of independently fitted analytical scales."""
        scaled = sum(
            self._resolved_scale_policy(ctr) == "scaled" for ctr in self.CTRs
        )
        global_group = any(
            self._resolved_scale_policy(ctr) == "global" for ctr in self.CTRs
        )
        return scaled + int(global_group)

    def statistics(self, x=None):
        """Return fit diagnostics and scaled local covariance.

        Analytical scale parameters count toward the degrees of freedom even
        though they are eliminated from the numerical optimizer vector.
        Covariance and parameter errors are reported only when estimable.
        """
        if x is None:
            x = self.get_parameters()
        x = np.asarray(x, dtype=np.float64)
        calculations = self._evaluate(x)
        weighted = np.concatenate(
            [
                np.sqrt(calculation.values.ctr.weight)
                * calculation.residual
                / calculation.values.uncertainty
                for calculation in calculations
            ]
        )
        chi2_result = np.sum(weighted**2)
        noparameters = x.size + self._fitted_scale_count()
        nu = weighted.size - noparameters
        result = {
            "Chisqr": chi2_result,
            "nodatapoints": weighted.size,
            "Chisqr_red": None,
            "noparameters": noparameters,
            "pvalue": None,
            "Rfactor": self._rfactor(
                calculations, "structure_factor", "Rfactor"
            ),
            "Rfactor_R": self._rfactor(
                calculations, "reflectivity", "Rfactor_R"
            ),
            "covariance": None,
        }
        if nu <= 0:
            warnings.warn(
                "Reduced chi-square and covariance are unavailable because "
                "the fit has no positive degrees of freedom",
                RuntimeWarning,
            )
            self.set_errors(None)
            return result

        chi2_red = chi2_result / nu
        result["Chisqr_red"] = chi2_red
        result["pvalue"] = stats.chi2.sf(chi2_result, nu)

        if x.size == 0:
            result["covariance"] = np.empty((0, 0), dtype=np.float64)
            self.set_errors(np.empty(0, dtype=np.float64))
            return result

        try:
            local_covariance = np.asarray(
                util.leastsq_covariance(self.weighted_residues, x),
                dtype=np.float64,
            )
            if (
                local_covariance.shape != (x.size, x.size)
                or not np.all(np.isfinite(local_covariance))
                or np.linalg.matrix_rank(local_covariance) < x.size
            ):
                raise np.linalg.LinAlgError("rank-deficient covariance")
            reported_covariance = chi2_red * local_covariance
            diagonal = np.diag(reported_covariance)
            if np.any(diagonal < 0.0):
                raise np.linalg.LinAlgError("negative covariance diagonal")
            result["covariance"] = reported_covariance
            self.set_errors(np.sqrt(diagonal))
        except (ValueError, np.linalg.LinAlgError):
            warnings.warn(
                "Fit covariance and parameter errors are unavailable because "
                "the local weighted-residual Jacobian is rank deficient",
                RuntimeWarning,
            )
            self.set_errors(None)
        finally:
            self._evaluate(x)
        return result

    def set_archi_result(self, archi):
        """Convert an archipelago population to an ArviZ fit trace."""
        islandid = int(np.argmin([f[0] for f in archi.get_champions_f()]))
        minisland = archi[islandid]
        pop_min = minisland.get_population()

        res = pop_min.champion_x
        if len(self.fitparnames) != np.asarray(res).size:
            raise ValueError(
                "Fit parameter name count does not match the champion parameter "
                "vector length."
            )

        stat = self.statistics(res)
        popsize = archi[0].get_population().get_f().shape[0]
        params = {
            name: np.empty((len(archi), popsize))
            for name in self.fitparnames
        }
        params["chisqr"] = np.empty((len(archi), popsize))

        for i, island in enumerate(archi):
            population = island.get_population()
            for j, parameter in enumerate(self.fitparnames):
                params[parameter][i] = population.get_x()[:, j]
            params["chisqr"][i] = population.get_f()[:, 0]

        attrs = {
            key: value
            for key, value in stat.items()
            if key != "covariance" and value is not None
        }

        import arviz as az

        return az.from_dict(params, attrs=attrs)

    def evaluateStatistics(self, x):
        warnings.warn(
            "evaluateStatistics is deprecated and marked for removal; use "
            "CTROptimizer.statistics instead!",
            DeprecationWarning,
        )

        self.set_parameters(x)
        residues2 = self.weighted_residues2()

        # variance = np.concatenate([ctr.err**2 for ctr in self.CTRs])
        # varmat_i = np.diag(1/variance)

        chi2_result = np.sum(residues2)

        pvalue = 1 - stats.chi2.cdf(chi2_result, residues2.size - x.size)

        chi2_red = chi2_result / (residues2.size - x.size)

        pcov = util.leastsq_covariance(self.residues, x)

        errors = np.sqrt(np.diag(pcov) * chi2_red)
        # Splitting the vector here by hand hardcoded the three-entry
        # resolution prefix and skipped every registered callback, so with a
        # callback present the crystal was handed the callback's error slice.
        # `set_errors` is the same splitter `statistics` uses.
        self.set_errors(errors)
        self.set_parameters(x)

        return chi2_result, chi2_red, pvalue, residues2.size

    def printStatistics(self, x):
        """Print a compact summary of current fit diagnostics."""
        stat = self.statistics(x)
        display = {
            key: "n/a" if value is None else f"{value:.6g}"
            for key, value in stat.items()
            if key != "covariance"
        }
        print(
            f"Chisqr = {display['Chisqr']}, "
            f"Chisqr_red = {display['Chisqr_red']}, "
            f"R-factor(F) = {display['Rfactor']}, "
            f"R-factor(R) = {display['Rfactor_R']}, "
            f"p-value = {display['pvalue']}, "
            f"n_refl = {display['nodatapoints']}"
        )

    def get_name(self):
        return "CTR optimizer"

    def setCTRPlotSettings(self, lrange, plotsize, **settings):
        self.lrange = lrange
        self.plotsize = plotsize
        self.settings = settings


class FitCallback:
    global_counter = 1

    def __init__(
        self,
        function: Callable,
        bounds_low: list,
        bounds_high: list,
        init: list,
        **kwargs,
    ):
        """Wrap a callback that contributes parameters to a fit.

        :param Callable function:
            Function taking the :class:`SXRDCrystal` and an array of callback
            parameters.
        :param sequence bounds_low:
            Lower bounds for the callback parameters.
        :param sequence bounds_high:
            Upper bounds for the callback parameters.
        :param sequence init:
            Initial callback parameter values.
        :param str name:
            Optional callback name.
        :param sequence parnames:
            Optional parameter names. Defaults to the callback name for one
            parameter and ``<name>_<index>`` for multiple parameters.
        :raises ValueError:
            If a bound or parameter-name count does not match ``init``.
        """
        self.name = kwargs.get("name", f"default-{FitCallback.global_counter}")
        FitCallback.global_counter += 1

        self.inital = np.asarray(init)
        self.n_pars = self.inital.size
        parnames = kwargs.get("parnames")
        if parnames is None:
            if self.n_pars == 1:
                parnames = [self.name]
            else:
                parnames = [f"{self.name}_{i}" for i in range(self.n_pars)]
        self.parnames = list(parnames)
        if len(self.parnames) != self.n_pars:
            raise ValueError(
                "Number of parameter names does not match number of initial "
                "parameters."
            )

        self.current_values = np.copy(self.inital)

        low_bnds = np.asarray(bounds_low)
        if low_bnds.size != self.n_pars:
            raise ValueError(
                "Number of lower bounds does not match number of initial parameters."
            )
        high_bnds = np.asarray(bounds_high)
        if high_bnds.size != self.n_pars:
            raise ValueError(
                "Number of upper bounds does not match number of initial parameters."
            )

        # (lower, upper), matching the optimizer's own bounds convention:
        # prepareFit prepends bounds[0] to the lower and bounds[1] to the
        # upper array.
        self.bounds = (low_bnds, high_bnds)

        self.function = function

    def __call__(self, xtal: SXRDCrystal, x: list) -> None:
        self.current_values = np.copy(x)
        return self.function(xtal, x)

    def get_parameters(self, xtal: SXRDCrystal = None):
        return self.current_values

    def set_parameters(self, xtal: SXRDCrystal, x: list):
        self.current_values = np.copy(x)
        return self.function(xtal, x)

    def set_errors(self, xerror):
        self.errors = xerror

    def get_bounds(self):
        return self.bounds

    def __repr__(self):
        return f"<{type(self).__name__} : {self.name} ({self.n_pars} pars)>"


class CTROptAngleCorrection(CTROptimizer):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        if self._optical_fit:
            raise ValueError("Optical profile fitting requires CTROptimizer")
        self._use_anglecorr = False
        self.phasevelocity = 1.0
        self.phase_error = None
        self.amp_error = None

    def set_dwba(self, enabled=True, *, bulk_attenuation=0.0):
        """Reject the unsupported combination of DWBA and angle correction."""
        raise ValueError(
            "DWBA fitting is not supported by CTROptAngleCorrection; use "
            "CTROptimizer"
        )

    @property
    def useAnglecorr(self):
        """Whether empirical angle-correction parameters are fitted."""
        return self._use_anglecorr

    @useAnglecorr.setter
    def useAnglecorr(self, enabled):
        enabled = bool(enabled)
        if enabled != self._use_anglecorr:
            self._use_anglecorr = enabled
            self._require_reprepare()

    def prepareFit(self, phaselim=[0, 2 * np.pi], amplim=[0, 0.75], start=[0.0, 0.0]):
        """Prepare angle-correction and optional resolution fit state.

        Resolution setup validates cached angles and calculates the initial
        ``calculated_CTRs`` cache. Its three native parameters prefix all
        callback, angle-correction, and crystal parameters.
        """
        self.phaselim = phaselim
        self.amplim = amplim
        self.phase, self.amp = start
        super().prepareFit()

    def _model_parameters(self):
        """Prepend active angle-correction values to crystal parameters."""
        parameters = super()._model_parameters()
        if self.useAnglecorr:
            parameters = np.concatenate(([self.phase, self.amp], parameters))
        return parameters

    def _set_model_parameters(self, parameters):
        """Split active angle correction from crystal parameters."""
        if self.useAnglecorr:
            self.phase, self.amp = parameters[:2]
            parameters = parameters[2:]
        super()._set_model_parameters(parameters)

    def _prepend_model_bounds(self, bounds):
        """Prepend active angle-correction bounds to crystal bounds."""
        if not self.useAnglecorr:
            return bounds
        return (
            np.concatenate(([self.phaselim[0], self.amplim[0]], bounds[0])),
            np.concatenate(([self.phaselim[1], self.amplim[1]], bounds[1])),
        )

    def _set_model_errors(self, errors):
        """Split angle-correction errors from the crystal-owned tail."""
        if errors is None:
            self.phase_error = None
            self.amp_error = None
            super()._set_model_errors(None)
            return
        if self.useAnglecorr:
            self.phase_error, self.amp_error = errors[:2]
            errors = errors[2:]
        else:
            self.phase_error = None
            self.amp_error = None
        super()._set_model_errors(errors)

    def _model_parameter_names(self):
        """Return active angle-correction and crystal parameter names."""
        names = []
        if self.useAnglecorr:
            names.extend(
                (
                    "anglecorrection_phase",
                    "anglecorrection_amplitude",
                )
            )
        names.extend(super()._model_parameter_names())
        return names

    def _angle_correction(self, ctr):
        """Return the legacy empirical correction for one measured CTR."""
        if self.useAnglecorr and hasattr(ctr, "angles"):
            return self.get_anglecorrection(ctr.angles["omega"])
        return 1.0

    def applyCorrections(self):
        """Apply the fitted angle correction permanently to stored data."""
        if self.useAnglecorr:
            calculations = self._evaluate()
            for calculation in calculations:
                ctr = calculation.values.ctr
                ctr *= calculation.values.angle_correction / calculation.scale
                ctr.invrelerrsqrd_weight = ctr.weight * ctr.err**-2

            self.amp = 0.0
            self._require_reprepare()
        else:
            warnings.warn("Angle correction was not enabled. Skip applyCorrections.")

    def get_anglecorrection(
        self, omega, x=None
    ):  # improved the fit a bit, but not significantly...
        if self.useAnglecorr:
            if x is not None:
                self.phase, self.amp = x[:2]
            return np.sqrt(
                1 + self.amp * np.sin(self.phasevelocity * (omega + self.phase))
            )
        else:
            return 1.0
