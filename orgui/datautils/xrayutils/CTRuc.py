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


from .HKLVlieg import Lattice
import numpy as np
import numpy.linalg as LA
from .. import util
import warnings
import random
import math
import copy
import json
from functools import wraps
from ._CTRdomains import DomainParticipant, _attach_local_rows, _local_domain_rows
import dataclasses
from scipy.ndimage import gaussian_filter1d
import os
import re
import importlib

# random.seed(45)
from collections import OrderedDict
import errno
import glob

from .element_data import cov_radii_array, rgb_array

from .CTRutil import (
    _model_number,
    _parameter_sort_key,
    special_elementcolors,
    special_onset as _special_onset,
    ParameterType,
    Parameter,
    _ensure_contiguous,
    next_skip_comment,
    DWtoDisorder,
    readWaasmaier,
    readDispersion,
    atomic_number,
    LinearFitFunctions,
)
from .CTRstacking import (
    LayerCycle,
    LayerState,
    LayerTransition,
    resolve_upper_start,
)
from ._CTRnative import HAS_CPP_ACCEL, _CTRcalc_cpp
from ._CTRfit_cache import _fingerprint, _fit_cache, _grid_fingerprint
from ._CTRthreads import use_prepared_form_factors as use_prepared_form_factors
from .._accel_backend import (
    ACCEL_BACKEND_ENV_VAR as _ACCEL_BACKEND_ENV_VAR,  # noqa: F401
    ACCEL_BACKENDS as _ACCEL_BACKENDS,
    requested_accel_backend as _requested_accel_backend,
)


_PLOT3D_BACKENDS = ("mayavi", "py3dmol")


def _in_jupyter_kernel():
    """Return whether the current process is attached to an IPython kernel."""
    try:
        from IPython import get_ipython
    except ImportError:
        return False

    shell = get_ipython()
    return shell is not None and getattr(shell, "kernel", None) is not None


def _figure_plot3d_backend(figure):
    """Identify an existing plot figure without importing optional backends."""
    backend = getattr(figure, "_orgui_plot3d_backend", None)
    if backend in _PLOT3D_BACKENDS:
        return backend

    module = type(figure).__module__.lower()
    if "py3dmol" in module:
        return "py3dmol"
    if "mayavi" in module or "tvtk" in module:
        return "mayavi"
    return None


def _prepare_plot3d_figure(backend, figure):
    """Resolve a 3D plotting backend and return its figure and renderer."""
    backend = backend.lower()
    if backend not in (*_PLOT3D_BACKENDS, "auto"):
        raise ValueError(
            f"Unknown 3D plotting backend {backend!r}; expected 'auto', "
            "'mayavi', or 'py3dmol'."
        )

    figure_backend = None
    if figure is not None:
        figure_backend = _figure_plot3d_backend(figure)
        if backend != "auto" and figure_backend not in (None, backend):
            raise TypeError(
                f"The supplied figure uses {figure_backend}, not the requested "
                f"{backend} backend."
            )

    if backend == "auto":
        if figure_backend is not None:
            candidates = (figure_backend,)
        elif figure is not None:
            # Existing callers historically pass Mayavi scene objects.
            candidates = ("mayavi",)
        elif _in_jupyter_kernel():
            candidates = ("py3dmol", "mayavi")
        else:
            candidates = ("mayavi", "py3dmol")
    else:
        candidates = (backend,)

    errors = {}
    for candidate in candidates:
        try:
            if candidate == "py3dmol":
                if figure is None:
                    py3Dmol = importlib.import_module("py3Dmol")
                    figure = py3Dmol.view()
                renderer = None
            else:
                renderer = importlib.import_module("mayavi.mlab")
                if figure is None:
                    figure = renderer.figure()
        except ImportError as error:
            errors[candidate] = error
            continue

        try:
            figure._orgui_plot3d_backend = candidate
        except AttributeError:
            pass
        return candidate, figure, renderer

    if backend == "auto":
        message = (
            "No supported 3D plotting backend is installed. Install py3Dmol "
            "(included in orGUI[full]) for notebooks or Mayavi for desktop use."
        )
    elif backend == "py3dmol":
        message = (
            "The py3dmol backend requires py3Dmol. Install orGUI[full] or "
            "install py3Dmol separately."
        )
    else:
        message = "The mayavi backend requires Mayavi."
    raise ImportError(message) from next(iter(errors.values()), None)


def _rgb_to_hex(color):
    """Convert an RGB triple in the Mayavi range to a CSS hexadecimal color."""
    rgb = np.asarray(color, dtype=np.float64)
    if rgb.shape != (3,):
        raise ValueError("Atom colors must be RGB triples.")
    rgb = np.clip(np.rint(rgb * 255), 0, 255).astype(np.uint8)
    return "#" + "".join(f"{channel:02x}" for channel in rgb)


_CTRcalc_accel = None
_NUMBA_ACCEL_IMPORT_ATTEMPTED = False
_NUMBA_ACCEL_IMPORT_ERROR = None
HAS_NUMBA_ACCEL = False

if HAS_CPP_ACCEL:
    CTR_ACCEL_BACKEND = "cpp"
else:
    CTR_ACCEL_BACKEND = "numpy"


def _load_numba_accel():
    global _CTRcalc_accel
    global _NUMBA_ACCEL_IMPORT_ATTEMPTED
    global _NUMBA_ACCEL_IMPORT_ERROR
    global HAS_NUMBA_ACCEL

    if not _NUMBA_ACCEL_IMPORT_ATTEMPTED:
        _NUMBA_ACCEL_IMPORT_ATTEMPTED = True
        try:
            _CTRcalc_accel = importlib.import_module(
                "._CTRcalc_accel", package=__package__
            )
            _NUMBA_ACCEL_IMPORT_ERROR = None
            HAS_NUMBA_ACCEL = True
        except Exception as exc:
            _CTRcalc_accel = None
            _NUMBA_ACCEL_IMPORT_ERROR = exc
            HAS_NUMBA_ACCEL = False
    return _CTRcalc_accel


def ctr_numba_accel_available():
    """Return whether the optional CTR Numba backend can be loaded.

    Calling this function imports the optional Numba backend when it has not
    already been probed.

    :returns:
        ``True`` when the environment opt-in is set and the backend imports.
    :rtype: bool
    """
    return _load_numba_accel() is not None


def set_accel_backend(backend):
    """Select the CTR structure-factor acceleration backend.

    :param str backend:
        One of ``"cpp"``, ``"numba"``, or ``"numpy"``.
    :raises ValueError:
        If the requested backend is unknown or unavailable.
    """
    if backend not in _ACCEL_BACKENDS:
        raise ValueError("CTR acceleration backend must be 'cpp', 'numba', or 'numpy'")
    if backend == "cpp" and not HAS_CPP_ACCEL:
        raise ValueError("CTR C++ acceleration backend is not available")
    if backend == "numba" and _load_numba_accel() is None:
        message = (
            "CTR Numba acceleration backend is not available."
        )
        if _NUMBA_ACCEL_IMPORT_ERROR is not None:
            message += f" Import failed: {_NUMBA_ACCEL_IMPORT_ERROR}"
        raise ValueError(message)
    global CTR_ACCEL_BACKEND
    CTR_ACCEL_BACKEND = backend


_requested_backend = _requested_accel_backend()
if _requested_backend is not None:
    set_accel_backend(_requested_backend)


def ctr_accel_enabled():
    """Return whether CTR calculations use an accelerated backend."""
    return CTR_ACCEL_BACKEND != "numpy"


def form_factor_cache_stats():
    """Return process-global C++ Waasmaier form-factor cache statistics.

    Native bulk, finite-cell and DWBA kernels use this cache. Kinematic
    calls bypass it for species supplied by a prepared table or when its
    budget is zero. Its resident-byte count includes the retained float64
    grid and real form-factor vectors. Python-owned tables have a separate
    lifetime and do not consume this budget.
    Reuse requires bitwise-identical computed Q-squared arrays and complete
    13-value scattering rows; numerically near grids intentionally miss.

    :returns: Cache hits, misses, evictions, capacity, and residency details.
    :rtype: dict
    :raises RuntimeError: If the C++ acceleration module is unavailable.
    """
    if not HAS_CPP_ACCEL:
        raise RuntimeError("C++ form-factor cache is not available")
    return _CTRcalc_cpp.form_factor_cache_stats()


def clear_form_factor_cache():
    """Clear all process-global C++ Waasmaier form-factor cache entries."""
    if not HAS_CPP_ACCEL:
        raise RuntimeError("C++ form-factor cache is not available")
    _CTRcalc_cpp.clear_form_factor_cache()


def reset_form_factor_cache_stats():
    """Reset process-global C++ Waasmaier form-factor cache counters.

    Retained entries and the configured capacity are unchanged. Pair this
    with :func:`clear_form_factor_cache` to start a measurement from an empty
    cache and zero counters.
    """
    if not HAS_CPP_ACCEL:
        raise RuntimeError("C++ form-factor cache is not available")
    _CTRcalc_cpp.reset_form_factor_cache_stats()


def set_form_factor_cache_budget(bytes):
    """Set the process-global C++ form-factor cache capacity in bytes.

    :param int bytes: Non-negative cache residency limit in bytes.
    :raises RuntimeError: If the C++ acceleration module is unavailable.
    :raises ValueError: If ``bytes`` is negative.
    """
    if bytes < 0:
        raise ValueError("form-factor cache budget must be non-negative")
    if not HAS_CPP_ACCEL:
        raise RuntimeError("C++ form-factor cache is not available")
    _CTRcalc_cpp.set_form_factor_cache_budget(bytes)


def form_factor_cache_expected_bytes(points, species):
    """Return retained float64 bytes for one matching Q-squared grid.

    :param int points: Number of reflections in the Q-squared vector.
    :param int species: Number of distinct complete 13-value scattering rows.
    :returns: Q-grid plus one real form-factor vector per species.
    :rtype: int
    """
    if points < 0 or species < 0:
        raise ValueError("points and species must be non-negative")
    if not HAS_CPP_ACCEL:
        raise RuntimeError("C++ form-factor cache is not available")
    return _CTRcalc_cpp.form_factor_cache_expected_bytes(points, species)


def _ctr_accel_module():
    if CTR_ACCEL_BACKEND == "numpy":
        return None
    if CTR_ACCEL_BACKEND == "cpp":
        return _CTRcalc_cpp
    if CTR_ACCEL_BACKEND == "numba":
        return _load_numba_accel()
    raise ValueError(
        "CTR acceleration backend must be 'cpp', 'numba', or 'numpy'"
    )


def _coherent_domain_arrays(coherent_domain_matrix, coherent_domain_occupancy):
    """Return accel-ready coherent domain arrays, handling zero domains.

    ``np.asarray`` on an empty list collapses to shape ``(0,)`` instead of
    the ``(0, 3, 4)`` the accel bindings require, so the empty case is
    reshaped explicitly.
    """
    matrix = np.asarray(coherent_domain_matrix)
    if matrix.size == 0:
        matrix = matrix.reshape((0, 3, 4))
    occupancy = np.asarray(coherent_domain_occupancy)
    return matrix, occupancy


def _cache_atomic_factor(compute):
    """Memoize a native atom sum at its resolved basis, domains and HKL."""
    @wraps(compute)
    def evaluate(cell, h, k, ell, matrices, weights, selected, *extra):
        args = (h, k, ell, matrices, weights, selected, *extra)
        cache = _fit_cache.get()
        if cache is None or not cell._fit_cacheable():
            return compute(cell, *args)
        key = (compute, _grid_fingerprint(h, k, ell),
               _fingerprint(*extra) if extra else (), cell.stacking_translation,
               cell._fit_atomic_state(matrices, weights, selected))
        return cache.evaluate(key, compute, cell, *args)
    return evaluate


class WaterModel(Lattice, LinearFitFunctions, DomainParticipant):
    """Step or layered water with independent optical-reference selection.

    :param a: Lattice lengths in Angstrom.
    :param alpha: Lattice angles in degrees.
    :param str watertype: ``step`` (optional adsorption) or ``layered``.
    :param str optical_reference: Water shape: ``tanh`` (default for step),
        ``sharp`` (default for layered) or ``erf`` (step with adsorption).
        XRR and DWBA sample smooth water into slabs by default. Set
        ``crystal.dwba.profile.water_solver = "native"`` for analytic tanh/sharp
        interfaces or continuous numerical erf propagation.
    :param str form_factor: ``molecular`` selects independent O + 2H factors.
        Other conventions are retained for legacy import compatibility.

    Deprecated type aliases preserve their old density and factor conventions.
    Serialized settings distinguish these imports from newly constructed steps.
    """
    # path = os.path.split(__file__)[0]

    # f_water = np.loadtxt("%s/water_scattering.dat" % path).T
    # f_water[0] *= 4*np.pi/10.
    # f_water[1] *= np.sqrt(18.015)
    # f_water[2] *= np.sqrt(18.015)

    # 2 for measured bulk liquid water
    # 1 for calculated "free atom model"
    # f0_water_fun = interp1d(f_water[0],f_water[2])
    supportedTypes = ["step", "layered"]
    legacyTypes = ["tanh", "erf", "1layer", "1layer_O", "layered_O", "1layer_s_O"]

    parameterOrder = "zpos/frac layer_spacing/frac sigma_0/frac  sigma_bar/frac rho_0_r"

    parameterLookup = {"z": 0, "spacing": 1, "sigma_0": 2, "sigma_bar": 3, "rho_0": 4}

    parameterLookup_inv = dict(map(reversed, parameterLookup.items()))
    # Accept the physical name without changing legacy generated fit labels.
    parameterLookup["A0"] = 4

    def __init__(
        self, a, alpha, watertype="step", *, optical_reference=None,
        form_factor=None, **keyargs
    ):
        super().__init__(a, alpha)
        LinearFitFunctions.__init__(self)
        self._init_inc_domains()
        self.basis = np.array([0.0, 2.8, 0.5, 1.0, 0.0])
        self.pw = 0.0334
        self.fitparameters = []
        self.relfitparam = []
        self.fitparlimits = []
        self.fitparameters_name = []
        self.relfitparam_name = []
        self.relfitlimits = []
        self.relfitparam_prior = []
        self.fitparameter_prior = []
        self.parameters = {"absolute": [], "relative": []}
        self.basis_0 = None
        self._basis_parvalues = None
        self.errors = None
        self._errors_parvalues = None
        if "name" in keyargs:
            self.name = keyargs["name"]
        else:
            self.name = "unnamed water model"
        self.type = watertype
        if optical_reference is not None:
            self.optical_reference = optical_reference
        if form_factor is not None:
            self.form_factor = form_factor
        self._validate_settings()

        self.refHKLTransform = np.identity(3)
        self.refRealTransform = np.identity(3)
        self._pos_absolute = 0.0

    @property
    def type(self):
        """Return the physical family: ``step`` or ``layered``."""
        return self._water_type

    @type.setter
    def type(self, value):
        """Select a family, accepting deprecated names with their old physics."""
        self._set_type(value)

    def _set_type(self, value, *, legacy=False):
        value = np.asarray(value).item()
        if isinstance(value, bytes):
            value = value.decode("utf-8")
        if value not in self.supportedTypes + self.legacyTypes:
            raise ValueError(f"Unknown water model {value!r}; use step or layered.")
        if value in self.legacyTypes:
            warnings.warn(
                f"Water model {value!r} is deprecated; use step or layered with "
                "separate optical_reference and form_factor settings. Legacy "
                "density and scattering conventions are retained.",
                DeprecationWarning, stacklevel=3,
            )
        self._water_type = "layered" if value.startswith("layered") else "step"
        self.optical_reference = (
            value if value in {"tanh", "erf"}
            else "tanh" if value == "step" and not legacy else "sharp"
        )
        self.form_factor = {
            "tanh": "forward", "erf": "forward",
            "1layer_O": "scaled_oxygen", "layered_O": "oxygen",
            "1layer_s_O": "oxide",
        }.get(value, "molecular")
        # These settings retain imported density conventions. New step models
        # use an erf onset with optional adsorption and full molecular factors.
        self.density_profile = "tanh" if value == "tanh" else "erf"
        self.adsorption = value.startswith("1layer") or (
            value == "step" and not legacy
        )
        self.adsorption_position = "onset" if value == "1layer_s_O" else "offset"

    def _validate_settings(self):
        if not isinstance(self.adsorption, (bool, np.bool_)):
            raise ValueError("Water adsorption must be a boolean.")
        if self.optical_reference not in {"sharp", "tanh", "erf"}:
            raise ValueError("optical_reference must be sharp, tanh, or erf.")
        if self.type == "layered" and self.optical_reference == "erf":
            raise ValueError(
                "Layered water requires a sharp or tanh optical reference."
            )
        if self.form_factor not in {
            "molecular", "forward", "oxygen", "scaled_oxygen", "oxide"
        }:
            raise ValueError("Unknown water form_factor convention.")
        if self.density_profile not in {"erf", "tanh"}:
            raise ValueError("Water density_profile must be erf or tanh.")
        if self.density_profile == "tanh" and self.form_factor != "forward":
            raise ValueError("Legacy tanh density requires forward form factors.")
        if self.adsorption_position not in {"offset", "onset"}:
            raise ValueError("adsorption_position must be offset or onset.")

    def _settings(self):
        self._validate_settings()
        return dict(
            version=2, optical_reference=self.optical_reference,
            form_factor=self.form_factor, density_profile=self.density_profile,
            adsorption=bool(self.adsorption),
            adsorption_position=self.adsorption_position,
        )

    def _restore_settings(self, settings):
        if np.asarray(settings.get("version", 0)).item() != 2:
            raise ValueError("Unsupported water settings version.")
        for key in self._settings():
            if key != "version":
                value = np.asarray(settings[key]).item()
                if isinstance(value, bytes):
                    value = value.decode("utf-8")
                setattr(self, key, value)
        self._validate_settings()

    def _settings_text(self):
        import json

        return (
            "// water_settings = "
            + json.dumps(self._settings(), sort_keys=True) + "\n"
        )

    def _read_settings_text(self, string, original_type):
        import json

        match = re.search(r"water_settings\s*=\s*(\{[^\n]*\})", string)
        if match:
            self._restore_settings(json.loads(match.group(1)))
        elif original_type == "step":
            # Old files often contain A0=1 even though step ignored it. Keep
            # that unused parameter inert, including when restoring fit state.
            self._set_type("step", legacy=True)
        density = re.search(r"water_number_density\s*=\s*([0-9.eE+-]+)", string)
        if density:
            self.pw = float(density.group(1))

    def setReferenceUnitCell(self, uc, rotMatrix=np.identity(3)):
        """Set the reciprocal- and real-space reference coordinate system.

        Input ``h``, ``k``, and ``l`` values are expressed in reciprocal
        lattice units of ``uc`` and transformed into this object's lattice
        before its structure factor is evaluated.

        :param UnitCell uc:
            Reference unit cell.
        :param numpy.ndarray rotMatrix:
            Optional 3-by-3 rotation from the reference crystal frame into
            this object's crystal frame.
        """
        self.refRealTransform[:] = self.R_mat_inv @ rotMatrix @ uc.R_mat
        self.refHKLTransform[:] = self.B_mat_inv @ rotMatrix @ uc.B_mat

    @property
    def pos_absolute(self):
        return self._pos_absolute

    @pos_absolute.setter
    def pos_absolute(self, pos):
        self._pos_absolute = pos

    @property
    def height_absolute(self):
        """Return the water onset height in Angstrom.

        Water is continuous towards positive z and therefore does not advance
        the structural stacking cursor beyond its onset.
        """
        return self.pos_absolute

    @property
    def loc_absolute(self):
        """Return the water onset location in Angstrom."""
        return self.pos_absolute

    @property
    def stacking_height_absolute(self):
        """Return the height passed to components above the water model."""
        return self.pos_absolute

    @property
    def stacking_loc_absolute(self):
        """Return the location passed to components above the water model."""
        return self.pos_absolute

    @property
    def end_layer_number(self):
        """Preserve the structural layer number below continuous water."""
        return getattr(self, "start_layer_number", -1)

    def stack_on(self, below_loc, below_height, below_layer=-1, below_state=None):
        """Place the water onset at the top of the object below it.

        :param float below_loc:
            Reference location of the object below in Angstrom.
        :param float below_height:
            Top height of the object below in Angstrom.
        :param float below_layer:
            Top structural layer identifier of the object below.
        :param below_state:
            Accepted for compatibility with other stackable components.
        """
        self.start_layer_number = below_layer
        self.pos_absolute = below_height

    def F_uc(self, h, k, l):  # noqa: E741
        """Return the continuous-water amplitude in electrons per lateral cell.

        Coordinates are reference-cell r.l.u.; q is transformed to Cartesian
        inverse Angstrom. Only the specular Fourier component is nonzero.
        """
        cache = _fit_cache.get()
        if cache is not None and type(self) is WaterModel:
            key = ("water", _fingerprint(h, k, l), self._fit_water_state())
            return cache.evaluate(key, self._water_amplitude, h, k, l)
        return self._water_amplitude(h, k, l)

    def _fit_water_state(self):
        motif = self._inc_motif
        placements = getattr(self, "_placements", None)
        return (self.type, tuple(self._settings().items()),
                _fingerprint(self.basis, getattr(self, "f", ()), self.B_mat,
                             self.refHKLTransform, self.R_mat, self.uc_area,
                             self.volume, self.pw, self.pos_absolute),
                None if motif is None else _fingerprint(*motif),
                None if placements is None else _fingerprint(*placements))

    def _water_amplitude(self, h, k, l):  # noqa: E741
        from ._CTRwater import _fourier

        h, k, l = np.broadcast_arrays(h, k, l)  # noqa: E741
        shape = h.shape
        q = self.B_mat @ self.refHKLTransform @ np.vstack(
            (h.ravel(), k.ravel(), l.ravel())
        )
        stack_qz = q[2]
        multiplier = 1.0
        if self._inc_motif is not None:
            matrix, scale = self._inc_motif
            multiplier = scale * np.exp(1j * (self.R_mat @ matrix[:, 3]) @ q)
            q = matrix[:, :3].T @ q
        mask = np.isclose(q[0], 0., atol=1e-10) & np.isclose(q[1], 0., atol=1e-10)
        result = np.zeros(h.size, complex)
        if np.any(mask):
            qz = q[2, mask]
            result[mask] = _fourier(self, qz)
            if self._inc_motif is not None and self.pos_absolute:
                # Water rotates at its terrace anchor. The intrinsic profile
                # uses local qz, but stacking translates along the parent normal.
                result[mask] *= np.exp(1j * (stack_qz[mask] - qz) * self.pos_absolute)
            if getattr(self, "_placements", None) is not None:
                heights, probabilities = self._placements
                result[mask] *= sum(
                    p * np.exp(1j * stack_qz[mask] * z)
                    for z, p in zip(heights, probabilities)
                )
        return (result * multiplier).reshape(shape)

    @property
    def bulk_density(self):
        """Return complex bulk scattering density in electrons/Angstrom cubed."""
        from ._CTRwater import _bulk_density
        return _bulk_density(self)

    @property
    def reference_position(self):
        """Return the intrinsic equimolar reference boundary in Angstrom."""
        from ._CTRwater import _reference_position
        return _reference_position(self)

    def transition_extent(self, tolerance=1e-10):
        """Return the finite transition bounds in Angstrom, including terraces."""
        from ._CTRwater import _extent
        low, high = _extent(self, tolerance)
        if getattr(self, "_placements", None) is not None:
            heights, _ = self._placements
            low += min(heights)
            high += max(heights)
        return low, high

    def setWaterParameters(self, zpos, layer_spacing, sigma_0, sigma_bar, A0):
        """Set four fractional lengths and the dimensionless adsorption weight.

        Lengths multiply ``volume / uc_area`` to obtain Angstrom. For ``step``,
        ``A0`` counts excess molecules per lateral cell; for ``layered`` it is
        the first-layer weight relative to subsequent layers. Imported plain
        steps retain ``adsorption=False``; set it true to activate their A0.
        """
        self.basis = np.array([zpos, layer_spacing, sigma_0, sigma_bar, A0])
        self.basis_0 = self.basis.copy()
        self._basis_parvalues = None

    def getStartParamAndLimits(self, force_recalculate=False):
        """Prepare water fit values, retaining unfitted intrinsic parameters."""
        if self.basis_0 is None:
            self.basis_0 = self.basis.copy()
        return super().getStartParamAndLimits(force_recalculate)

    def parametersToDict(self):
        """Serialize fit parameters and the water material convention."""
        if self.basis_0 is None:
            self.basis_0 = self.basis.copy()
        result = super().parametersToDict()
        result["water_type"] = self.type
        result["water_number_density"] = self.pw
        result["water_settings"] = self._settings()
        return result

    def parametersFromDict(self, values, override_values=True):
        """Restore fit state, accepting legacy dictionaries without water metadata."""
        kind = values.get("water_type", self.type)
        if "water_settings" in values:
            self.type = kind
            self._restore_settings(values["water_settings"])
        elif "water_type" in values:
            self._set_type(kind, legacy=True)
        self.pw = float(values.get("water_number_density", self.pw))
        super().parametersFromDict(values, override_values)

    def setEnergy(self, E):
        self._E = E
        self.lookupScatteringFactors(E)

    def lookupScatteringFactors(self, E):
        self.f = np.empty((3, 13), dtype=np.float64)
        for i, name in enumerate(["O", "H", "O2-"]):
            self.f[i, :11] = readWaasmaier(name)
            self.f[i, 11:] = readDispersion(name, E)
        self.wat_dispersion = (
            self.f[0, 11]
            + 2.0 * self.f[1, 11]
            + 1j * (self.f[0, 12] + 2.0 * self.f[1, 12])
        )

    def optical_profile(self, noUC=30, z_step=None, z_origin=None):
        """Return continuous water optical constants sampled towards positive z.

        :param int noUC:
            Length of the sampled water region in water-model unit cells.
        :param float z_step:
            Uniform z sampling interval in Angstrom. Defaults to this model's
            lattice height.
        :param float z_origin:
            Optional atomistic-grid origin in Angstrom used to align samples.
        :returns:
            ``(N, 3)`` float64 array containing z in Angstrom, delta, and
            beta.
        :rtype: numpy.ndarray
        """
        from .CTRoptics import water_optical_profile

        return water_optical_profile(
            self, noUC=noUC, z_step=z_step, z_origin=z_origin
        )
        # f1,f2 = UnitCell.special_formfactors['H2O'][1](E)
        # self.wat_dispersion = f1 + 1j*f2

    def _1layer_firstGauss(self, biaswidth=0.2547):
        p = [0.85886939, 1.03841354, -1.35438352]
        zpos, d_layering, sigma_0, sigma_bar, A0 = self.basis
        # a,alpha,_,_ = self.getLatticeParameters()
        # uc_area = a[0]*a[1]*np.sin(alpha[2])

        rho_0 = A0 / (
            self.volume
            * np.sqrt(2 * np.pi * (sigma_0**2 + (biaswidth / self._a[2]) ** 2))
        )

        A = rho_0 / self.pw

        mu_rel = np.sqrt(2 * np.log(2)) + util.stepdown(np.log10(A), p[0], p[1], p[2])
        mu = mu_rel * np.sqrt(sigma_0**2 + (biaswidth / self._a[2]) ** 2)

        return rho_0 * (10.0 + self.wat_dispersion), mu

    def zDensity_G(self, z, h, k):
        """Return complex continuous density in electrons/Angstrom cubed.

        :param z: Physical normal coordinates in Angstrom, in any order.
        :param h: In-plane Fourier index; only h=k=0 contributes.
        :param k: In-plane Fourier index.
        """
        from ._CTRwater import _density
        z = np.asarray(z, dtype=float)
        if not (np.isclose(h, 0.) and np.isclose(k, 0.)):
            return np.zeros(z.shape, complex)
        if getattr(self, "_placements", None) is None:
            return _density(self, z)
        heights, probabilities = self._placements
        return sum(p * _density(self, z-height)
                   for height, p in zip(heights, probabilities))

    def __repr__(self):
        repr_super = super().__repr__()
        return f"{repr_super}\n water model"

    def waterModelToStr(self, showErrors=True):
        param = self.basis
        if (self.errors is not None) and showErrors:
            return "Water layer  " + "  ".join(
                f"({_model_number(v, 5)} +- {_model_number(e, 5)})"
                for v, e in zip(param, self.errors)
            )
        return "  ".join(_model_number(v, 5) for v in param)

    def latticeRODStr(self):
        a, alpha, _, _ = self.getLatticeParameters()
        return f"return\n{self.type}\n" + " ".join(
            _model_number(v, 4) for v in (*a, *np.rad2deg(alpha))
        )

    def parameterStr(self, showErrors=True):
        """Return water-model parameters as plain text.

        :param bool showErrors:
            Include propagated fit errors when available.
        :returns:
            Serialized parameter line.
        :rtype: str
        """
        return self.waterModelToStr(showErrors=showErrors) + "\n"

    def parameterStrRod(self):
        return self.waterModelToStr(False) + "\n"

    def __str__(self):
        st = repr(self) + "\n"
        st += "id  " + WaterModel.parameterOrder + "\n"
        return st + self.parameterStr()

    def writeWATfile(self, filename):
        with open(filename, "w") as f:
            st = self.toRODStr()
            f.write(st)

    def toRODStr(self):
        if self.incoherentDomainId:
            raise ValueError("ROD text cannot represent incoherent water domains")
        return (
            self.latticeRODStr() + "\n" + self.parameterStrRod()
            + self._settings_text()
            + f"// water_number_density = {self.pw:.17g}\n"
        )

    def toStr(self, showErrors=True):
        """Serialize the water model as plain text.

        :param bool showErrors:
            Include propagated fit errors when available.
        :returns:
            Plain-text water-model representation.
        :rtype: str
        """
        return (
            self._inc_rows_to_text()
            + self.latticeRODStr()
            + "\n"
            + WaterModel.parameterOrder
            + "\n"
            + self.parameterStr(showErrors=showErrors)
            + self._settings_text()
            + f"// water_number_density = {self.pw:.17g}\n"
        )

    def pos(self):
        return self.basis[0] * self._a[2]

    def pos_cart_error(self):
        z = self.pos()
        error_zeros = np.nan_to_num(self.errors, 0)
        z_error = error_zeros[0] * self._a[2]
        return z, z_error

    def width_error(self):
        ds0 = self.basis[2] * self._a[2]
        ds1 = self.basis[3] * self._a[2]
        errds0 = self.errors[2] * self._a[2]
        errds1 = self.errors[3] * self._a[2]
        return ds0, ds1, errds0, errds1

    @staticmethod
    def fromWATfile(watfile):
        """Read modern or legacy WAT files, preserving their water conventions."""
        with open(watfile) as f:
            return WaterModel.fromStr(f.read().strip().removeprefix("return\n"))

    @staticmethod
    def fromStr(string, *, crystal=None):
        string, rows = _local_domain_rows(string, crystal)
        with util.StringIO(string) as f:
            # next_skip_comment(f) # return line
            nline = next_skip_comment(f).split()
            try:
                latticeparams = np.array(nline, dtype=np.float64)
                watertype = "step"  # default behaviour
            except ValueError:
                watertype = nline[0]
                latticeparams = np.array(next_skip_comment(f).split(), dtype=np.float64)
            try:
                while True:
                    nline = next_skip_comment(f)
                    sline = nline.split()
                    if sline and "zpos/frac" not in sline:
                        if "+-" in sline:
                            params = re.findall(r"\(([^)]+)", nline)
                            params_array = np.array(
                                [
                                    np.array(p.split("+-"), dtype=np.float64)
                                    for p in params
                                ]
                            ).T
                            basis = params_array[0]
                            errors = params_array[1]
                        else:
                            basis = np.array(sline, dtype=np.float64)
                            errors = None
                        if basis.size < 5:  # compatibility to old versions
                            basis = np.concatenate((basis, [1.0]))
                            if errors is not None:
                                errors = np.concatenate((errors, [np.nan]))
            except StopIteration:
                pass
        uc = WaterModel(latticeparams[:3], latticeparams[3:], watertype)
        uc.basis = basis
        uc._read_settings_text(string, watertype)
        uc.errors = errors
        uc.basis_0 = np.copy(uc.basis)
        return _attach_local_rows(uc, rows)


class UnitCell(Lattice, DomainParticipant):
    _atom_column_names = (
        "Name",
        "x/frac",
        "y/frac",
        "z/frac",
        "iDW",
        "oDW",
        "occup",
        "layerIdx",
    )
    _atom_column_widths = (6, 12, 12, 12, 10, 10, 10, 10)
    _atom_error_column_widths = (6, 24, 24, 24, 22, 22, 22, 14)
    parameterOrder = "".join(
        f"{name:<{width}}" if index == 0 else f"{name:>{width}}"
        for index, (name, width) in enumerate(
            zip(_atom_column_names, _atom_column_widths)
        )
    ).rstrip()

    parameterLookup = {"x": 1, "y": 2, "z": 3, "iDW": 4, "oDW": 5, "occ": 6, "layer": 7}

    parameterLookup_inv = dict(map(reversed, parameterLookup.items()))

    # lookuptable for special materials
    # give two functions: 1. for f0 (Q) , 2. lookup for f1 and f2 (E)
    # special_formfactors = OrderedDict([('H2O' , (f0_water_fun, lambda E : estimateDispersionCompound('H2O', E) ) )])  # noqa: E501
    special_formfactors = OrderedDict()
    # special_eDensity = OrderedDict([('H2O' , eDens_water_fun )])
    special_eDensity = OrderedDict()
    special_onset = _special_onset

    special_numbers = OrderedDict(
        zip(
            special_formfactors.keys(),
            np.arange(len(special_formfactors)) + special_onset,
        )
    )

    def __init__(self, a, alpha, **keyargs):
        super().__init__(a, alpha)
        self._init_inc_domains()
        self.basis = np.array([])
        self.names = []

        """
        self.fitparameters = []
        self.fitparameters_name = []
        self.relfitparam = []
        self.relfitparam_name = []
        self.fitparlimits = []
        self.relfitlimits = []
        self.relfitparam_prior = []
        self.fitparameter_prior = []
        """

        self.parameters = {
            "absolute": [], "relative": [], "crystallinity": [], "lattice": []
        }
        self.crystallinity = keyargs.get("crystallinity", 1.0)
        self.layer_behaviour = keyargs.get(
            "layer_behavior",
            keyargs.get("layer_behaviour", "ignore"),
        )
        self._explicit_layer_cycle = keyargs.get("layer_cycle")
        transition = keyargs.get("layer_transition")
        if transition is not None and not isinstance(transition, LayerTransition):
            transition = LayerTransition(transition)
        self.layer_transition = transition
        self._start_layer = -1
        self.layerpos = {0.0: 0.0}
        self.basis_0 = np.array([])
        self._basis_parvalues = None
        self.errors = None
        self._errors_parvalues = None
        if "name" in keyargs:
            self.name = keyargs["name"]
        else:
            self.name = "unnamed"
        self.refHKLTransform = np.identity(3, dtype=np.float64)
        self.refRealTransform = np.identity(3, dtype=np.float64)
        self._reference_unit_cell_set = False
        self.coherentDomainMatrix = [
            np.vstack((np.identity(3).T, np.array([0, 0, 0]))).T
        ]
        self.coherentDomainOccupancy = [1.0]
        self.dw_increase_constraint = np.array([], dtype=np.bool_)
        self._special_formfactors_present = False
        self.symmetry_metadata = keyargs.get("symmetry_metadata", None)
        self.stacking_translation = keyargs.get("stacking_translation", (0, 0, 1))

    @property
    def crystallinity(self):
        """Coherent amplitude fraction in [0, 1], independent of optical density.

        Generated layers follow their source cell live. Assigning a value to
        a generated layer explicitly detaches that layer from its source.
        """
        source = getattr(self, "_crystallinity_source", None)
        return source.crystallinity if source is not None else self._crystallinity

    @crystallinity.setter
    def crystallinity(self, value):
        """Set a finite coherent amplitude fraction and detach any source link."""
        if np.ndim(value) != 0:
            raise ValueError("crystallinity must be a finite scalar in [0, 1].")
        value = float(value)
        if not np.isfinite(value) or not 0.0 <= value <= 1.0:
            raise ValueError("crystallinity must be a finite scalar in [0, 1].")
        self._crystallinity = value
        self._crystallinity_source = None

    def _crystallinity_owner(self):
        if getattr(self, "_layer_crystallinity", {}):
            return self
        source = getattr(self, "_crystallinity_source", None)
        return self if source is None else source._crystallinity_owner()

    def _crystallinity_labels(self):
        if not self.basis.size:
            return np.empty(0, dtype=np.float64)
        return getattr(self, "_crystallinity_atom_layers", self.basis[:, 7])

    @property
    def crystallinity_layers(self):
        """Structural order-group IDs, preserved inside collapsed terminations."""
        return tuple(float(v) for v in np.unique(self._crystallinity_labels()))

    @property
    def layer_crystallinity(self):
        """Return explicit dimensionless layer overrides, including inherited ones.

        Edit overrides with :meth:`setLayerCrystallinity`. Unspecified layers
        use :attr:`crystallinity`; overrides replace, rather than multiply, it.
        """
        source = getattr(self, "_crystallinity_source", None)
        values = {} if source is None else source.layer_crystallinity
        values.update(getattr(self, "_layer_crystallinity", {}))
        if not values:
            return {}
        return {layer: values[layer] for layer in self.crystallinity_layers
                if layer in values}

    def getLayerCrystallinity(self, layer):
        """Return the effective coherent amplitude fraction for a structural layer."""
        layer = float(layer)
        if layer not in self.crystallinity_layers:
            raise ValueError(f"Unknown crystallinity layer {layer:g}.")
        value = self.layer_crystallinity.get(layer, self.crystallinity)
        modifier = getattr(self, "_crystallinity_modifier", None)
        return value if modifier is None else value * modifier.factor(layer)

    def setLayerCrystallinity(self, layer, value):
        """Override a structural layer's coherent amplitude fraction in [0, 1].

        :param float layer: An ID in :attr:`crystallinity_layers`.
        :param value: Dimensionless amplitude fraction, or ``None`` to remove
            the local override and resume inheritance. Optical density stays fixed.
        """
        layer = float(layer)
        if layer not in self.crystallinity_layers:
            raise ValueError(f"Unknown crystallinity layer {layer:g}.")
        if value is not None:
            if np.ndim(value) != 0 or not np.isfinite(value) or not 0 <= value <= 1:
                raise ValueError("crystallinity must be a finite scalar in [0, 1].")
            value = float(value)
        overrides = dict(getattr(self, "_layer_crystallinity", {}))
        if value is None:
            overrides.pop(layer, None)
        else:
            overrides[layer] = value
        self._layer_crystallinity = overrides

    def _crystallinity_parameter_value(self, par):
        layer = par.settings.get("layer")
        return (self.crystallinity if layer is None
                else self.getLayerCrystallinity(layer))

    def _set_crystallinity_parameter(self, par, value):
        layer = par.settings.get("layer")
        if layer is None:
            self.crystallinity = value
        else:
            self.setLayerCrystallinity(layer, value)

    def _selected_crystallinity_labels(self):
        labels = self._crystallinity_labels()
        if self.layer_behavior == "select":
            layer = (self.layers[0] if self.start_layer_number == -1.0
                     else self.start_layer_number)
            labels = labels[self.basis[:, 7] == layer]
        return labels

    def _selected_crystallinity(self):
        overrides, default = self.layer_crystallinity, self.crystallinity
        if getattr(self, "_crystallinity_modifier", None) is not None:
            overrides = {layer: self.getLayerCrystallinity(layer)
                         for layer in self.crystallinity_layers}
        return np.asarray([overrides.get(v, default)
                           for v in self._selected_crystallinity_labels()])

    def _coherent_basis(self):
        basis, formf, names = self.build_selected_basis()
        if (not self.layer_crystallinity
                and getattr(self, "_crystallinity_modifier", None) is None):
            return basis, formf, names, self.crystallinity
        values = self._selected_crystallinity()
        if not len(values):
            return basis, formf, names, self.crystallinity
        if np.all(values == values[0]):
            return basis, formf, names, values[0]
        basis = basis.copy()
        basis[:, 6] *= values
        return basis, formf, names, 1.0

    @property
    def stacking_translation(self):
        """Physical upward repeat in cell fractions, with normal component one."""
        return getattr(self, "_stacking_translation", (0.0, 0.0, 1.0))

    @stacking_translation.setter
    def stacking_translation(self, value):
        value = np.asarray(value, dtype=np.float64)
        if (value.shape != (3,) or not np.all(np.isfinite(value))
                or not np.isclose(value[2], 1, rtol=0, atol=1e-10)):
            raise ValueError("stacking_translation must be finite (sx, sy, 1).")
        if np.any(np.abs(value[:2]) > 1e-12) and not np.allclose(
            self.alpha[:2], np.pi / 2, rtol=0, atol=1e-10
        ):
            raise ValueError("Lateral stacking requires c perpendicular to a and b.")
        value = np.where(np.abs(value) < 1e-14, 0.0, value)
        self._stacking_translation = (float(value[0]), float(value[1]), 1.0)

    @property
    def repeat_cartesian(self):
        """Return the upward crystal repeat in the cell Cartesian frame, Angstrom."""
        return self.R_mat @ self.stacking_translation

    def _registry_at_boundary(self, boundary, domain=-1):
        matrix = self.coherentDomainMatrix[domain]
        fractional = np.asarray(self.stacking_translation) * boundary
        cartesian = matrix[:, :3] @ (self.R_mat @ fractional)
        cartesian += self.R_mat @ matrix[:, 3]
        cartesian[2] = 0
        return tuple(cartesian)

    def parametersToDict(self):
        d = dict()
        d["crystallinity_value"] = self.crystallinity
        for par in self.parameters.get("lattice", ()):
            par.value = float(self.a[par.indices[0]])
        d["layer_crystallinity_values"] = {
            str(k): v for k, v in self.layer_crystallinity.items()
        }
        for par in self.parameters["crystallinity"]:
            par.value = self._crystallinity_parameter_value(par)
        d["basis_0"] = self.basis_0
        d["dw_increase_constraint"] = self.dw_increase_constraint
        for p in self.parameters:
            d[p] = dict()
            for i, param in enumerate(self.parameters[p]):
                d[p][f"{i}_{param.name}"] = param.asdict()
        return d

    def parametersFromDict(self, d, override_values=True):
        for p in self.parameters:
            self.parameters[p] = []
        basis_0 = d["basis_0"].astype(np.float64)
        if basis_0.shape[1] == 7:  # add layer parameter
            basis_0 = np.insert(basis_0, basis_0.shape[1], 0, axis=1)
        self.basis_0[:] = basis_0
        self.dw_increase_constraint = d["dw_increase_constraint"].astype(np.bool_)
        for p in self.parameters:
            for dkey in sorted(d.get(p, {}), key=_parameter_sort_key):
                self.parameters[p].append(Parameter(**d[p][dkey]))

        if override_values:
            self.crystallinity = d.get("crystallinity_value", 1.0)
            self._layer_crystallinity = {}
            for layer, value in d.get("layer_crystallinity_values", {}).items():
                self.setLayerCrystallinity(float(layer), value)
            try:
                self.updateFromParameters()
            except Exception as e:
                warnings.warn(
                    f"Can not apply fit parameter values to this unitcell: {e}"
                )
        else:
            warnings.warn(
                "Basis values not updated from Parameter values. This can cause a mismatch between basis and fitparameter values!"  # noqa: E501
            )

    def updateFromParameters(self):
        """Update basis from the values stored in the Parameters"""
        lattice = self.parameters.get("lattice", ())
        if lattice:
            self._apply_lattice_parameters([p.value for p in lattice])
        for par in self.parameters["crystallinity"]:
            if par.value is None:
                raise ValueError("Crystallinity parameter value is not set.")
            self._set_crystallinity_parameter(par, par.value)
        no_errors = False
        self.basis[:] = self.basis_0
        self.errors = np.full_like(self.basis, np.nan)
        for par in self.parameters["absolute"]:
            if par.value is not None:
                self.basis[par.indices] = par.value
            else:
                raise ValueError(
                    f"Can not set basis values from parameters. Value of Parameter {par.name} is None."  # noqa: E501
                )
            if par.error is not None:
                self.errors[par.indices] = par.error
            else:
                no_errors = True
        for par in self.parameters["relative"]:
            if par.value is not None:
                value = self._relative_internal_value(par, par.value)
                self.basis[par.indices] += par.factors * value
            else:
                raise ValueError(
                    f"Can not set basis values from parameters. Value of Parameter {par.name} is None."  # noqa: E501
                )
            if par.error is not None:
                self.errors[par.indices] = np.nan_to_num(
                    self.errors[par.indices], nan=0.0
                )
                self.errors[par.indices] += par.factors * par.error
            else:
                no_errors = True

        self._basis_parvalues = np.copy(self.basis)
        if not no_errors:
            self._errors_parvalues = np.copy(self.errors)

    @staticmethod
    def _relative_internal_value(parameter, value):
        """Convert an exposed parameter value to its internal relative delta."""
        wyckoff = parameter.settings.get("wyckoff", {})
        if wyckoff.get("value_kind") == "absolute":
            return value - wyckoff["reference_value"]
        return value

    def clearParameters(self):
        for p in self.parameters:
            self.parameters[p] = []
        self._basis_parvalues = None
        self._errors_parvalues = None

    def setReferenceUnitCell(self, uc, rotMatrix=np.identity(3)):
        """Set the reciprocal- and real-space reference coordinate system.

        :param UnitCell uc:
            Unit cell defining input reciprocal lattice units.
        :param numpy.ndarray rotMatrix:
            Optional 3-by-3 rotation from the reference crystal frame into
            this unit cell's crystal frame.
        """
        self.refRealTransform[:] = self.R_mat_inv @ rotMatrix @ uc.R_mat
        self.refHKLTransform[:] = self.B_mat_inv @ rotMatrix @ uc.B_mat
        self._reference_unit_cell_set = True

    def _test_special_formfactors(self):
        for name in self.names:
            if name in UnitCell.special_formfactors:
                self._special_formfactors_present = True
                return True
        else:
            self._special_formfactors_present = False
            return False

    def addAtom(
        self, element_or_param, xyz_rel=None, iDW=None, oDW=None, occu=None, layer=0
    ):
        if xyz_rel is not None:
            if not isinstance(element_or_param, str):
                raise ValueError(
                    f"You must provide a atom symbol. Got: {element_or_param}"
                )
            atom_no = atomic_number(element_or_param)

            parameters = np.array(
                [atom_no, *xyz_rel, iDW, oDW, occu, layer], dtype=np.float64
            )
            self.names.append(element_or_param)
        else:
            if not isinstance(element_or_param[0], str):
                raise ValueError(
                    f"You must provide a atom symbol. Got: {element_or_param[0]}"
                )
            self.names.append(element_or_param[0])
            atom_no = atomic_number(element_or_param[0])
            element_or_param[0] = atom_no
            parameters = np.array(element_or_param, dtype=np.float64)

        if self.basis.size > 0:
            self.basis = np.vstack([self.basis, parameters])
        else:
            self.basis = np.array([parameters])
        if hasattr(self, "_crystallinity_atom_layers"):
            self._crystallinity_atom_layers = np.append(
                self._crystallinity_atom_layers, parameters[7],
            )
        if self.basis_0.size > 0:
            self.basis_0 = np.vstack([self.basis_0, parameters])
        else:
            self.basis_0 = np.array([parameters])
        if float(layer) not in self.layerpos:
            self.layerpos[float(layer)] = 0.0  # default to 0.
        self.errors = None
        self.dw_increase_constraint = np.insert(
            self.dw_increase_constraint, len(self.dw_increase_constraint), True
        )
        self._test_special_formfactors()
        return

    def insertAtom(
        self,
        index,
        element_or_param,
        xyz_rel=None,
        iDW=None,
        oDW=None,
        occu=None,
        layer=0,
    ):
        if xyz_rel is not None:
            if not isinstance(element_or_param, str):
                raise ValueError(
                    f"You must provide a atom symbol. Got: {element_or_param}"
                )
            atom_no = atomic_number(element_or_param)

            parameters = np.array(
                [atom_no, *xyz_rel, iDW, oDW, occu, layer], dtype=np.float64
            )
            self.names.insert(element_or_param, index)
        else:
            if not isinstance(element_or_param[0], str):
                raise ValueError(
                    f"You must provide a atom symbol. Got: {element_or_param[0]}"
                )
            self.names.insert(element_or_param[0], index)
            atom_no = atomic_number(element_or_param[0])
            element_or_param[0] = atom_no
            parameters = np.array(element_or_param, dtype=np.float64)

        if self.basis.size > 0:
            self.basis = np.insert(self.basis, index, parameters, axis=0)
        else:
            self.basis = np.array([parameters])
        if hasattr(self, "_crystallinity_atom_layers"):
            self._crystallinity_atom_layers = np.insert(
                self._crystallinity_atom_layers, index, parameters[7],
            )
        if self.basis_0.size > 0:
            self.basis_0 = np.insert(self.basis_0, index, parameters, axis=0)
        else:
            self.basis_0 = np.array([parameters])
        if float(layer) not in self.layerpos:
            self.layerpos[float(layer)] = 0.0  # default to 0.
        self.dw_increase_constraint = np.insert(
            self.dw_increase_constraint, index, True
        )
        self.errors = None
        self._test_special_formfactors()
        # newfp = []
        """
        for atomindex, parindex in self.fitparameters:
            try:
                if atomindex >= index:
                    atomindex += 1
                newfp.append((atomindex,parindex))
            except TypeError:
                idxarray = []
                for idx in atomindex:
                    if idx >= index:
                        idx += 1
                    idxarray.append(idx)
                newfp.append((tuple(idxarray),parindex))
        self.fitparameters = newfp
        """

    def split_in_layers(self, ordered=True):
        """Return structural layers as views into a contiguously ordered basis.

        Layered ``UnitCell`` objects require atoms in each layer to occupy one
        contiguous basis block. Native CTR text models must already satisfy
        this invariant. CIF files imported through ASE are the sole exception:
        their atom-site order is not crystallographically significant, so their
        basis may be normalized here when necessary.
        """
        layer_numbers = np.sort(np.unique(self.basis[:, 7]))
        noncontiguous_layers = []
        for layer in layer_numbers:
            indices = np.flatnonzero(self.basis[:, 7] == layer)
            if indices.size > 1 and np.any(np.diff(indices) != 1):
                noncontiguous_layers.append(layer)
        if noncontiguous_layers:
            if not getattr(self, "_allow_layer_order_normalization", False):
                raise ValueError(
                    "UnitCell layers must occupy contiguous basis rows; "
                    f"noncontiguous layers: {noncontiguous_layers!r}. "
                    "Native .xtal/.xpr and manually constructed UnitCells "
                    "must be written in layer order."
                )
            self._reorder_atoms(np.argsort(self.basis[:, 7], kind="stable"))

        layers = OrderedDict()
        has_form_factors = (
            hasattr(self, "f") and self.f.shape == (self.basis.shape[0], 13)
        )

        for l in layer_numbers:  # noqa: E741
            where = (self.basis[:, 7] == l).nonzero()[0]
            idx_low = where[0]
            idx_high = where[-1] + 1
            uc = UnitCell(self.a, np.rad2deg(self.alpha), name=self.name + f"_layer{l}")
            uc._crystallinity_source = self
            uc._inc_motif = self._inc_motif
            uc._crystallinity_atom_layers = (
                self._crystallinity_labels()[idx_low:idx_high]
            )
            if hasattr(self, "_optical_plane_geometry"):
                labels = set(uc._crystallinity_atom_layers)
                uc._optical_plane_geometry = {
                    key: value for key, value in self._optical_plane_geometry.items()
                    if key in labels}
            uc.basis = self.basis[idx_low:idx_high]
            if self.errors is not None:
                uc.errors = self.errors[idx_low:idx_high]
            uc.names = self.names[idx_low:idx_high]
            if hasattr(self, '_sublattice_site_ids'):
                uc._sublattice_site_ids = self._sublattice_site_ids[
                    idx_low:idx_high].copy()
            uc.basis_0 = self.basis_0[idx_low:idx_high]
            uc.dw_increase_constraint = self.dw_increase_constraint[idx_low:idx_high]
            uc._test_special_formfactors()
            if has_form_factors:
                # Each layer owns its array: layer-level fitting must not alter
                # its parent or sibling form factors.
                uc.f = np.array(self.f[idx_low:idx_high], copy=True)
            if has_form_factors and hasattr(self, "_E"):
                uc._E = self._E
                uc._formfactor_state = uc._formfactor_state_token()
            uc.refRealTransform = self.refRealTransform
            uc.refHKLTransform = self.refHKLTransform
            uc._reference_unit_cell_set = getattr(
                self, "_reference_unit_cell_set", False
            )
            uc.stacking_translation = self.stacking_translation
            layers[l] = uc
        if self._explicit_layer_cycle is not None:
            cycle = tuple(self._explicit_layer_cycle)
            missing = set(layers) - set(cycle)
            if missing:
                raise ValueError(
                    f"layer_cycle omits unit-cell layers {sorted(missing)!r}"
                )
            layers = OrderedDict((n, layers[n]) for n in cycle)
        elif ordered and len(layer_numbers) > 1:
            avg_height = []
            uc_nms = []
            for uc_l in layers:
                avg_height.append(np.mean(layers[uc_l].basis[:, 3]))
                uc_nms.append(uc_l)
            avg_height = np.array(avg_height)

            sort_uc = np.argsort(avg_height)
            uc_nms = np.array(uc_nms)[sort_uc]

            layers = OrderedDict([(n, layers[n]) for n in uc_nms])

        ordered_layers = tuple(layers)
        origins = []
        for layer in ordered_layers:
            origin = self.layerpos.get(float(layer))
            if origin is None:
                atom_mask = self.basis[:, 7] == layer
                origin = float(np.mean(self.basis[atom_mask, 3]))
            origins.append(float(origin))
        for index, layer in enumerate(ordered_layers):
            spacing = origins[(index + 1) % len(ordered_layers)] - origins[index]
            while spacing <= 0.0:
                spacing += 1.0
            layers[layer]._optical_layer_origin = origins[index]
            layers[layer]._optical_layer_thickness_fraction = spacing

        return layers

    def optical_profile(self):
        """Return homogeneous optical constants for every layer and domain.

        The returned ``(N, 3)`` float64 array has columns ``z`` in Angstrom,
        ``delta``, and ``beta``. Each row is a domain-transformed layer
        contribution with coherent-domain occupancy already applied.

        :returns:
            One row for every structural layer and coherent domain.
        :rtype: numpy.ndarray
        :raises ValueError:
            If :meth:`setEnergy` has not populated the anomalous scattering
            factors.
        """
        from .CTRoptics import optical_profile

        return optical_profile(self)

    def _restore_optical_planes(self):
        """Validate native plane metadata, or recover older collapsed groups."""
        from .CTRoptics import _internal_plane_geometry
        geometry = _internal_plane_geometry(self)
        if geometry is not None:
            if set(geometry) != set(self._crystallinity_labels()):
                raise ValueError(
                    "Optical-plane geometry must cover every internal layer.")
            self._optical_plane_geometry = geometry

    def optical_profile_asbulk(self, noUC=30):
        """Return a finite representation of the semi-infinite bulk profile.

        The unit cell is repeated towards negative z exactly as in
        :meth:`zDensity_G_asbulk`.

        :param int noUC:
            Number of unit cells to represent below the termination.
        :returns:
            ``(N, 3)`` float64 array containing z in Angstrom, delta, and
            beta.
        :rtype: numpy.ndarray
        """
        from .CTRoptics import optical_profile_asbulk

        return optical_profile_asbulk(self, noUC=noUC)

    @property
    def layers(self):
        return np.sort(np.unique(self.basis[:, 7]))

    def define_sublattices(self, definitions):
        """Define an exhaustive disjoint partition of canonical atom indices.

        :param dict definitions: Names mapped to zero-based atom-index lists.
        :returns: Named selections retaining this cell's full layer geometry.
        :raises ValueError: For overlap, omitted sites or invalid indices.
        """
        from ._CTRsublattice import _define_sublattices
        return _define_sublattices(self, definitions)

    def __getitem__(self, name):
        return getattr(self, '_sublattices', {})[name]

    @property
    def layer_cycle(self):
        """Return the ordered local structural-layer cycle."""
        if self._explicit_layer_cycle is not None:
            return LayerCycle(self._explicit_layer_cycle)
        ordered_layers = self.split_in_layers(ordered=True)
        return LayerCycle(tuple(ordered_layers))

    @layer_cycle.setter
    def layer_cycle(self, layers):
        self._explicit_layer_cycle = tuple(layers)

    @staticmethod
    def _translation_from_affine_input(translation):
        translation = np.asarray(translation, dtype=np.float64)
        if translation.shape == (3,):
            return translation
        if translation.shape == (3, 4):
            linear = translation[:, :3]
            vector = translation[:, 3]
        elif translation.shape == (4, 4):
            if not np.allclose(translation[3], [0.0, 0.0, 0.0, 1.0]):
                raise ValueError(
                    "Homogeneous affine transforms must end with "
                    "[0, 0, 0, 1]."
                )
            linear = translation[:3, :3]
            vector = translation[:3, 3]
        else:
            raise ValueError(
                "translation must be a vector with shape (3,), "
                "a 3-by-4 matrix, or a homogeneous 4-by-4 matrix."
            )
        if not np.allclose(linear, np.identity(3)):
            raise ValueError(
                "UnitCell.translate_layered currently supports "
                "translations only; the affine linear part must be identity."
            )
        return vector

    @staticmethod
    def _remap_parameter_atom_indices(parameter, old_to_new):
        if not isinstance(parameter.indices, tuple):
            return
        atoms, parindexes = parameter.indices
        atoms = np.asarray(atoms, dtype=np.intp)
        parameter.indices = (old_to_new[atoms], parindexes)

    def _reorder_atoms(self, order):
        """Reorder atom-aligned state and remap atom-indexed metadata.

        :param numpy.ndarray order:
            Permutation mapping new basis rows to their old row indices.
        """
        order = np.asarray(order, dtype=np.intp)
        atom_count = self.basis.shape[0]
        if order.shape != (atom_count,) or not np.array_equal(
            np.sort(order), np.arange(atom_count, dtype=np.intp)
        ):
            raise ValueError("order must be a permutation of UnitCell atom indices.")

        old_to_new = np.empty(atom_count, dtype=np.intp)
        old_to_new[order] = np.arange(atom_count, dtype=np.intp)
        for attribute in (
            "basis",
            "basis_0",
            "_basis_parvalues",
            "errors",
            "_errors_parvalues",
            "f",
            "dw_increase_constraint",
            "_crystallinity_atom_layers",
            "_sublattice_site_ids",
        ):
            values = getattr(self, attribute, None)
            if values is not None and np.size(values):
                setattr(self, attribute, np.asarray(values)[order])
        self.names = [self.names[index] for index in order]
        for part in getattr(self, '_sublattices', {}).values():
            part._set_indices(old_to_new[part.indices])
            part._topology = tuple(self.names)

        for parameters in self.parameters.values():
            for parameter in parameters:
                self._remap_parameter_atom_indices(parameter, old_to_new)
        layer_map = {layer: layer for layer in np.unique(self.basis[:, 7])}
        self.symmetry_metadata = self._transform_symmetry_metadata(
            self.symmetry_metadata,
            old_to_new,
            layer_map,
            np.zeros(2, dtype=np.float64),
            {layer: 0.0 for layer in layer_map},
        )

    @staticmethod
    def _update_absolute_parameter_values_after_basis_transform(
        transformed,
        original_basis,
        old_to_new,
    ):
        new_to_old = np.empty_like(old_to_new)
        new_to_old[old_to_new] = np.arange(old_to_new.size, dtype=np.intp)
        for parameter in transformed.parameters["absolute"]:
            if parameter.value is None or not isinstance(parameter.indices, tuple):
                continue
            atoms, parindexes = parameter.indices
            atoms = np.asarray(atoms, dtype=np.intp)
            old_atoms = new_to_old[atoms]
            old_values = original_basis[(old_atoms, parindexes)]
            new_values = transformed.basis[(atoms, parindexes)]
            shifts = np.asarray(new_values - old_values, dtype=np.float64)
            if np.allclose(shifts, shifts.flat[0]):
                parameter.value += float(shifts.flat[0])
            else:
                parameter.value = None

    def _transform_symmetry_metadata(
        self,
        metadata,
        old_to_new,
        layer_map,
        xy_translation,
        z_shift_by_layer,
    ):
        if metadata is None:
            return None
        metadata = copy.deepcopy(metadata)
        coordinate_index = {"x": 0, "y": 1, "z": 2}
        atoms = []
        site_parent_shifts = {}
        for atom in metadata.atoms:
            z_shift = z_shift_by_layer[atom.layer]
            coordinate_shift = np.asarray(
                [xy_translation[0], xy_translation[1], z_shift],
                dtype=np.float64,
            )
            coordinate_shift[:2] += z_shift * np.asarray(self.stacking_translation[:2])
            couplings = []
            for coupling in atom.couplings:
                couplings.append(
                    dataclasses.replace(
                        coupling,
                        atom_index=int(old_to_new[coupling.atom_index]),
                        constant=(
                            coupling.constant
                            + coordinate_shift[coordinate_index[coupling.coordinate]]
                        ),
                    )
                )
            site_couplings = []
            for coupling in atom.site_couplings:
                site_couplings.append(
                    dataclasses.replace(
                        coupling,
                        atom_index=int(old_to_new[coupling.atom_index]),
                    )
                )
            parent_shift = metadata.surface_spec.transform @ coordinate_shift
            site_parent_shifts.setdefault(atom.site_id, parent_shift)
            atoms.append(
                dataclasses.replace(
                    atom,
                    atom_index=int(old_to_new[atom.atom_index]),
                    parent_fractional=(
                        np.asarray(atom.parent_fractional, dtype=np.float64)
                        + parent_shift
                    ),
                    surface_fractional=(
                        np.asarray(atom.surface_fractional, dtype=np.float64)
                        + coordinate_shift
                    ),
                    layer=layer_map[atom.layer],
                    couplings=tuple(couplings),
                    site_couplings=tuple(site_couplings),
                )
            )
        sites = []
        for site in metadata.sites:
            representative = site.representative_parent_fractional
            if representative is not None and site.site_id in site_parent_shifts:
                representative = tuple(
                    np.asarray(representative, dtype=np.float64)
                    + site_parent_shifts[site.site_id]
                )
            sites.append(
                dataclasses.replace(
                    site,
                    representative_parent_fractional=representative,
                )
            )
        metadata.sites = tuple(sites)
        metadata.atoms = sorted(atoms, key=lambda atom: atom.atom_index)
        return metadata

    def _layer_positions_for_cycle(self, cycle):
        layer_positions = {
            layer: float(self.layerpos.get(float(layer), np.nan)) for layer in cycle
        }
        for layer, position in layer_positions.items():
            if np.isnan(position):
                where = self.basis[:, 7] == layer
                layer_positions[layer] = float(np.mean(self.basis[where, 3]))
        return layer_positions

    def _validated_layered_translation(self, translation):
        translation = self._translation_from_affine_input(translation)
        xy_translation = translation[:2]
        if not np.allclose(xy_translation, np.rint(xy_translation)):
            raise ValueError("x and y affine translations must be integers.")
        if not np.isclose(translation[2], np.rint(translation[2])):
            raise ValueError("z affine translation must be an integer layer step.")
        return np.rint(xy_translation).astype(np.float64), int(
            np.rint(translation[2])
        )

    def _shift_layered_basis_values(
        self,
        values,
        cycle,
        xy_translation,
        z_shift_by_layer,
        layer_map=None,
    ):
        if values is None or values.size == 0:
            return values
        values_new = np.array(values, copy=True)
        values_new[:, 1:3] += xy_translation
        for layer in cycle:
            where = values[:, 7] == layer
            if not np.any(where):
                continue
            values_new[where, 3] += z_shift_by_layer[layer]
            values_new[where, 1:3] += (
                z_shift_by_layer[layer] * np.asarray(self.stacking_translation[:2])
            )
            if layer_map is not None:
                values_new[where, 7] = layer_map[layer]
        return values_new

    def _finish_layered_transform(
        self,
        transformed,
        old_to_new,
        layer_map,
        xy_translation,
        z_shift_by_layer,
        test_special_formfactors=False,
    ):
        new_to_old = np.argsort(old_to_new)
        transformed._crystallinity_atom_layers = (
            self._crystallinity_labels()[new_to_old].copy()
        )
        if hasattr(self, "_optical_plane_geometry"):
            labels = self._crystallinity_labels()
            transformed._optical_plane_geometry = {
                key: (origin + z_shift_by_layer[
                    self.basis[np.flatnonzero(labels == key)[0], 7]], width)
                for key, (origin, width) in self._optical_plane_geometry.items()}
        for parameters in transformed.parameters.values():
            for parameter in parameters:
                self._remap_parameter_atom_indices(parameter, old_to_new)
        self._update_absolute_parameter_values_after_basis_transform(
            transformed,
            self.basis,
            old_to_new,
        )
        transformed.symmetry_metadata = self._transform_symmetry_metadata(
            self.symmetry_metadata,
            old_to_new,
            layer_map,
            xy_translation,
            z_shift_by_layer,
        )
        if test_special_formfactors:
            transformed._test_special_formfactors()
        return transformed

    def _apply_reordered_layered_transform(
        self,
        transformed,
        cycle,
        xy_translation,
        layer_map,
        z_shift_by_layer,
    ):
        basis = self._shift_layered_basis_values(
            self.basis,
            cycle,
            xy_translation,
            z_shift_by_layer,
            layer_map,
        )
        basis_0 = self._shift_layered_basis_values(
            self.basis_0,
            cycle,
            xy_translation,
            z_shift_by_layer,
            layer_map,
        )
        basis_parvalues = self._shift_layered_basis_values(
            self._basis_parvalues,
            cycle,
            xy_translation,
            z_shift_by_layer,
            layer_map,
        )

        order_lookup = {layer: index for index, layer in enumerate(cycle)}
        row_order = np.array(
            sorted(range(basis.shape[0]), key=lambda i: (order_lookup[basis[i, 7]], i)),
            dtype=np.intp,
        )
        old_to_new = np.empty_like(row_order)
        old_to_new[row_order] = np.arange(row_order.size)

        transformed.basis = basis[row_order]
        transformed.basis_0 = basis_0[row_order]
        if basis_parvalues is not None:
            transformed._basis_parvalues = basis_parvalues[row_order]
        if self.errors is not None:
            transformed.errors = np.array(self.errors, copy=True)[row_order]
        if self._errors_parvalues is not None:
            transformed._errors_parvalues = np.array(
                self._errors_parvalues,
                copy=True,
            )[row_order]
        transformed.names = [self.names[i] for i in row_order]
        if hasattr(self, '_sublattice_site_ids'):
            transformed._sublattice_site_ids = self._sublattice_site_ids[
                row_order].copy()
            for part in getattr(transformed, '_sublattices', {}).values():
                part._set_indices(old_to_new[part.indices])
                part._topology = tuple(transformed.names)
        transformed.dw_increase_constraint = self.dw_increase_constraint[row_order]
        if hasattr(self, "f"):
            transformed.f = self.f[row_order]

        return self._finish_layered_transform(
            transformed,
            old_to_new,
            layer_map,
            xy_translation,
            z_shift_by_layer,
            test_special_formfactors=True,
        )

    def translate_layered(self, translation, name=None):
        """Return a translated copy with cyclic z-layer wrapping.

        The translation is expressed in unit-cell fractional coordinates. The
        ``x`` and ``y`` translations must be integer unit-cell offsets, and
        ``z`` is an integer number of structural-layer steps. Atom fractional
        z coordinates and layer origins are shifted by ``z / len(layer_cycle)``
        while layer identifiers are reassigned through the ordered
        :class:`CTRstacking.LayerCycle`. A positive z step moves lower layers
        upward and wraps the former top layer to the bottom.

        Symmetry metadata is updated by remapping atom indices, atom layers,
        surface coordinates, parent coordinates, and Wyckoff coupling
        constants.

        :param translation:
            Translation vector with shape ``(3,)``, affine matrix with shape
            ``(3, 4)``, or homogeneous affine matrix with shape ``(4, 4)``.
        :param str name:
            Optional name for the returned unit cell. Defaults to this unit
            cell's name.
        :returns:
            Transformed unit-cell copy.
        :rtype:
            UnitCell
        :raises ValueError:
            If the affine linear part is not identity or any requested
            translation is not an integer.
        """
        xy_translation, z_steps = self._validated_layered_translation(translation)
        transformed = copy.deepcopy(self)
        if name is not None:
            transformed.name = name

        if self.basis.size == 0:
            if z_steps:
                raise ValueError("Cannot cyclically shift layers in an empty UnitCell.")
            return transformed

        cycle = self.layer_cycle.layers
        layer_count = len(cycle)
        z_steps_effective = z_steps % layer_count
        z_translation = z_steps / layer_count

        if z_steps_effective == 0 and np.all(xy_translation == 0):
            if z_steps == 0:
                return transformed
        if z_steps_effective == 0:
            z_shift_by_layer = {layer: z_translation for layer in cycle}
            transformed.basis = self._shift_layered_basis_values(
                transformed.basis,
                cycle,
                xy_translation,
                z_shift_by_layer,
            )
            transformed.basis_0 = self._shift_layered_basis_values(
                transformed.basis_0,
                cycle,
                xy_translation,
                z_shift_by_layer,
            )
            transformed._basis_parvalues = self._shift_layered_basis_values(
                transformed._basis_parvalues,
                cycle,
                xy_translation,
                z_shift_by_layer,
            )
            for layer in cycle:
                layer_key = float(layer)
                if layer_key not in transformed.layerpos:
                    where = self.basis[:, 7] == layer
                    transformed.layerpos[layer_key] = float(
                        np.mean(self.basis[where, 3])
                    )
                transformed.layerpos[layer_key] += z_translation
            old_to_new = np.arange(self.basis.shape[0], dtype=np.intp)
            layer_map = {layer: layer for layer in cycle}
            return self._finish_layered_transform(
                transformed,
                old_to_new,
                layer_map,
                xy_translation,
                z_shift_by_layer,
            )

        layer_positions = self._layer_positions_for_cycle(cycle)
        layer_map = {
            layer: cycle[(index + z_steps_effective) % layer_count]
            for index, layer in enumerate(cycle)
        }
        z_shift_by_layer = {layer: z_translation for layer in cycle}
        transformed = self._apply_reordered_layered_transform(
            transformed,
            cycle,
            xy_translation,
            layer_map,
            z_shift_by_layer,
        )

        transformed.layerpos = copy.deepcopy(self.layerpos)
        for layer in cycle:
            new_layer = layer_map[layer]
            transformed.layerpos[float(new_layer)] = (
                layer_positions[layer] + z_translation
            )
        if transformed._explicit_layer_cycle is not None:
            transformed._explicit_layer_cycle = tuple(cycle)
        return transformed

    def affine_layer_transform(self, translation, name=None):
        """Return a canonical layered translation copy.

        The translation input follows :meth:`translate_layered`, but z layer
        steps are wrapped back into this unit cell's structural-layer
        positions. This preserves a ``0 <= z < 1`` unit-cell representation
        for cells whose layer origins are inside that interval.

        Symmetry metadata is updated by remapping atom indices, atom layers,
        surface coordinates, parent coordinates, and Wyckoff coupling
        constants.

        :param translation:
            Translation vector with shape ``(3,)``, affine matrix with shape
            ``(3, 4)``, or homogeneous affine matrix with shape ``(4, 4)``.
        :param str name:
            Optional name for the returned unit cell. Defaults to this unit
            cell's name.
        :returns:
            Transformed unit-cell copy with wrapped layer coordinates.
        :rtype:
            UnitCell
        :raises ValueError:
            If the affine linear part is not identity or any requested
            translation is not an integer.
        """
        xy_translation, z_steps = self._validated_layered_translation(translation)
        transformed = copy.deepcopy(self)
        if name is not None:
            transformed.name = name

        if self.basis.size == 0:
            if z_steps:
                raise ValueError("Cannot cyclically shift layers in an empty UnitCell.")
            return transformed

        cycle = self.layer_cycle.layers
        layer_count = len(cycle)
        z_steps_effective = z_steps % layer_count
        if z_steps_effective == 0:
            z_shift_by_layer = {layer: 0.0 for layer in cycle}
            transformed.basis = self._shift_layered_basis_values(
                transformed.basis,
                cycle,
                xy_translation,
                z_shift_by_layer,
            )
            transformed.basis_0 = self._shift_layered_basis_values(
                transformed.basis_0,
                cycle,
                xy_translation,
                z_shift_by_layer,
            )
            transformed._basis_parvalues = self._shift_layered_basis_values(
                transformed._basis_parvalues,
                cycle,
                xy_translation,
                z_shift_by_layer,
            )
            old_to_new = np.arange(self.basis.shape[0], dtype=np.intp)
            layer_map = {layer: layer for layer in cycle}
            return self._finish_layered_transform(
                transformed,
                old_to_new,
                layer_map,
                xy_translation,
                z_shift_by_layer,
            )

        layer_positions = self._layer_positions_for_cycle(cycle)
        layer_map = {
            layer: cycle[(index + z_steps_effective) % layer_count]
            for index, layer in enumerate(cycle)
        }
        z_shift_by_layer = {
            layer: layer_positions[layer_map[layer]] - layer_positions[layer]
            for layer in cycle
        }
        transformed = self._apply_reordered_layered_transform(
            transformed,
            cycle,
            xy_translation,
            layer_map,
            z_shift_by_layer,
        )

        transformed.layerpos = copy.deepcopy(self.layerpos)
        for layer in cycle:
            transformed.layerpos[float(layer)] = layer_positions[layer]
        if transformed._explicit_layer_cycle is not None:
            transformed._explicit_layer_cycle = tuple(cycle)
        return transformed

    def as_surface_termination(self, layer, name=None, origin=None):
        """Return a copy whose complete structure is one surface termination.

        The atomic ``layer`` column is used only as a stacking/termination
        selector in the returned cell.  All atoms therefore receive the same
        layer identifier, while their fractional coordinates and fit
        parameters remain unchanged.  This permits a multi-layer relaxed slab
        to be selected as one termination with ``layer_behavior='select'``.

        :param float layer:
            Layer identifier in the primitive Film stacking cycle.
        :param str name:
            Optional name for the returned unit cell.
        :param float origin:
            Fractional z coordinate in this cell that is placed at the exposed
            terrace height.  By default the highest structural-layer origin is
            used.
        :returns:
            Independent termination-cell copy.
        :rtype: UnitCell
        """
        transformed = copy.deepcopy(self)
        if name is not None:
            transformed.name = name
        layer = float(layer)
        if origin is None:
            origins = list(self.layerpos.values())
            if origins:
                origin = max(origins)
            elif self.basis.size:
                origin = float(np.max(self.basis[:, 3]))
            else:
                origin = 0.0
        origin = float(origin)

        transformed._crystallinity_atom_layers = self._crystallinity_labels().copy()
        # A termination selector is not a physical optical plane. Retain the
        # internal layer origins and fractional thicknesses before collapsing it.
        from .CTRoptics import _internal_plane_geometry
        geometry = _internal_plane_geometry(self)
        if geometry is not None:
            transformed._optical_plane_geometry = copy.deepcopy(geometry)
        else:
            transformed._optical_plane_geometry = {}
            for cell in self.split_in_layers(ordered=True).values():
                for label in cell.crystallinity_layers:
                    transformed._optical_plane_geometry[label] = (
                        cell._optical_layer_origin,
                        cell._optical_layer_thickness_fraction)
        for values in (
            transformed.basis,
            transformed.basis_0,
            transformed._basis_parvalues,
        ):
            if values is not None and values.size:
                values[:, 7] = layer
        if transformed.symmetry_metadata is not None:
            transformed.symmetry_metadata.atoms = tuple(
                dataclasses.replace(atom, layer=layer)
                for atom in transformed.symmetry_metadata.atoms
            )
        transformed.layerpos = {layer: origin}
        transformed._explicit_layer_cycle = (layer,)
        transformed.layer_behavior = "select"
        transformed._start_layer = layer
        return transformed

    def supercell(self, repeats, symmetry="preserve", name=None):
        """Return a repeated unit-cell copy.

        An explicitly assigned reference remains the input coordinate system;
        otherwise the returned cell uses its own fractional coordinates.

        :param repeats:
            Integer repeat counts along the ``a``, ``b``, and ``c`` lattice
            directions.
        :param str symmetry:
            ``"preserve"`` keeps generated atoms on the original Wyckoff
            sites, so a later Wyckoff fit parameter is shared across all
            repeated copies. ``"independent"`` creates one copied Wyckoff site
            per generated unit-cell repeat, so each copy can be fitted
            independently.
        :param str name:
            Optional name for the returned unit cell. Defaults to this unit
            cell's name.
        :returns:
            Repeated unit-cell copy.
        :rtype:
            UnitCell
        :raises ValueError:
            If repeat counts are not positive integers or ``symmetry`` is
            unknown.
        """
        repeat_values = np.asarray(repeats, dtype=np.float64)
        if (
            repeat_values.shape != (3,)
            or not np.all(np.isfinite(repeat_values))
            or np.any(repeat_values <= 0)
            or not np.all(repeat_values == np.rint(repeat_values))
        ):
            raise ValueError("repeats must contain three positive integers.")
        repeats = repeat_values.astype(np.intp)
        if symmetry not in {"preserve", "independent"}:
            raise ValueError("symmetry must be 'preserve' or 'independent'.")

        new_a = self.a * repeats
        transformed = UnitCell(
            new_a,
            np.rad2deg(self.alpha),
            name=self.name if name is None else name,
            layer_behavior=self.layer_behavior,
            crystallinity=self.crystallinity,
        )
        transformed.layer_transition = copy.deepcopy(self.layer_transition)
        has_reference = (
            getattr(self, "_reference_unit_cell_set", False)
            or not np.array_equal(self.refHKLTransform, np.eye(3))
            or not np.array_equal(self.refRealTransform, np.eye(3))
        )
        if has_reference:
            # Map reference fractional coordinates through Cartesian space
            # (Angstrom or Angstrom^-1) into the new fractional basis.
            transformed.refHKLTransform = (
                transformed.B_mat_inv @ self.B_mat @ self.refHKLTransform
            )
            transformed.refRealTransform = (
                transformed.R_mat_inv @ self.R_mat @ self.refRealTransform
            )
            transformed._reference_unit_cell_set = True
        transformed.stacking_translation = (
            np.asarray(self.stacking_translation) * repeats[2] / repeats
        )
        transformed.coherentDomainMatrix = []
        repeats_float = repeats.astype(np.float64)
        for matrix in self.coherentDomainMatrix:
            matrix_new = np.array(matrix, copy=True)
            matrix_new[:, -1] = matrix_new[:, -1] / repeats_float
            transformed.coherentDomainMatrix.append(matrix_new)
        transformed.coherentDomainOccupancy = copy.deepcopy(
            self.coherentDomainOccupancy
        )
        transformed._special_formfactors_present = self._special_formfactors_present
        if hasattr(self, "_E"):
            transformed._E = self._E

        if self.basis.size == 0:
            return transformed

        cycle = self.layer_cycle.layers
        layer_positions = self._layer_positions_for_cycle(cycle)
        layer_ids = self._supercell_layer_ids(cycle, int(repeats[2]))
        order_layer_ids = self._supercell_layer_ids(
            self.crystallinity_layers, int(repeats[2]),
        )
        order_labels = self._crystallinity_labels()
        if hasattr(self, "_optical_plane_geometry"):
            transformed._optical_plane_geometry = {
                order_layer_ids[(iz, key)]: (
                    (origin + iz) / repeats[2], width / repeats[2])
                for iz in range(int(repeats[2]))
                for key, (origin, width) in self._optical_plane_geometry.items()}

        rows = []
        for iz in range(int(repeats[2])):
            for iy in range(int(repeats[1])):
                for ix in range(int(repeats[0])):
                    cell_offset = np.asarray([ix, iy, iz], dtype=np.float64)
                    cell_offset[:2] += iz * np.asarray(self.stacking_translation[:2])
                    copy_index = (
                        iz * int(repeats[0]) * int(repeats[1])
                        + iy * int(repeats[0])
                        + ix
                    )
                    for atom_index, row in enumerate(self.basis):
                        layer = row[7]
                        layer_index = cycle.index(layer)
                        new_row = np.array(row, copy=True)
                        new_row[1:4] = (row[1:4] + cell_offset) / repeats
                        new_row[7] = layer_ids[(iz, layer)]
                        rows.append(
                            {
                                "basis": new_row,
                                "basis_0": np.array(
                                    self.basis_0[atom_index], copy=True
                                ),
                                "name": self.names[atom_index],
                                "constraint": self.dw_increase_constraint[atom_index],
                                "old_atom": atom_index,
                                "order_layer": order_layer_ids[
                                    (iz, order_labels[atom_index])
                                ],
                                "copy_index": copy_index,
                                "cell_offset": cell_offset,
                                "layer_order": iz * len(cycle) + layer_index,
                            }
                        )
                        rows[-1]["basis_0"][1:4] = (
                            self.basis_0[atom_index, 1:4] + cell_offset
                        ) / repeats
                        rows[-1]["basis_0"][7] = layer_ids[(iz, layer)]
                        if self.errors is not None:
                            rows[-1]["errors"] = np.array(
                                self.errors[atom_index], copy=True
                            )
                        if self._errors_parvalues is not None:
                            rows[-1]["errors_parvalues"] = np.array(
                                self._errors_parvalues[atom_index], copy=True
                            )
                        if self._basis_parvalues is not None:
                            rows[-1]["basis_parvalues"] = np.array(
                                self._basis_parvalues[atom_index], copy=True
                            )
                            rows[-1]["basis_parvalues"][1:4] = (
                                self._basis_parvalues[atom_index, 1:4] + cell_offset
                            ) / repeats
                            rows[-1]["basis_parvalues"][7] = layer_ids[(iz, layer)]
                        if hasattr(self, "f"):
                            rows[-1]["f"] = np.array(self.f[atom_index], copy=True)

        rows = sorted(
            enumerate(rows),
            key=lambda item: (item[1]["layer_order"], item[0]),
        )
        rows = [row for _, row in rows]

        transformed.basis = np.vstack([row["basis"] for row in rows])
        transformed._crystallinity_atom_layers = np.array(
            [row["order_layer"] for row in rows], dtype=np.float64,
        )
        overrides = self.layer_crystallinity
        for row in rows:
            source_layer = self._crystallinity_labels()[row["old_atom"]]
            if source_layer in overrides:
                transformed.setLayerCrystallinity(
                    row["order_layer"], overrides[source_layer],
                )
        transformed.basis_0 = np.vstack([row["basis_0"] for row in rows])
        transformed.names = [row["name"] for row in rows]
        if hasattr(self, '_sublattice_site_ids'):
            from ._CTRsublattice import Sublattice

            transformed._sublattice_site_ids = np.array([
                self._sublattice_site_ids[row['old_atom']] for row in rows])
            transformed._sublattices = {}
            for name, original in getattr(self, '_sublattices', {}).items():
                old = set(original.indices)
                indices = [i for i, row in enumerate(rows) if row['old_atom'] in old]
                transformed._sublattices[name] = Sublattice(transformed, name, indices)
                transformed._sublattices[name]._registered = True
        transformed.dw_increase_constraint = np.asarray(
            [row["constraint"] for row in rows],
            dtype=np.bool_,
        )
        if self.errors is not None:
            transformed.errors = np.vstack([row["errors"] for row in rows])
        if self._errors_parvalues is not None:
            transformed._errors_parvalues = np.vstack(
                [row["errors_parvalues"] for row in rows]
            )
        if self._basis_parvalues is not None:
            transformed._basis_parvalues = np.vstack(
                [row["basis_parvalues"] for row in rows]
            )
        if hasattr(self, "f"):
            transformed.f = np.vstack([row["f"] for row in rows])

        transformed.layerpos = {}
        for iz in range(int(repeats[2])):
            for layer in cycle:
                transformed.layerpos[float(layer_ids[(iz, layer)])] = (
                    layer_positions[layer] + iz
                ) / repeats[2]
        transformed._explicit_layer_cycle = tuple(
            layer_ids[(iz, layer)]
            for iz in range(int(repeats[2]))
            for layer in cycle
        )
        transformed.parameters = {"absolute": [], "relative": [], "crystallinity": []}
        transformed.basis_0 = np.copy(transformed.basis)
        transformed._basis_parvalues = np.copy(transformed.basis)
        transformed.symmetry_metadata = self._supercell_symmetry_metadata(
            rows,
            repeats.astype(np.float64),
            layer_ids,
            symmetry,
        )
        transformed._test_special_formfactors()
        return transformed

    def _supercell_layer_ids(self, cycle, z_repeats):
        if z_repeats == 1:
            return {(0, layer): layer for layer in cycle}
        numeric = np.asarray(cycle, dtype=np.float64)
        expected = np.arange(1, len(cycle) + 1, dtype=np.float64)
        if np.allclose(numeric, expected):
            return {
                (iz, layer): float(layer + iz * len(cycle))
                for iz in range(z_repeats)
                for layer in cycle
            }
        return {
            (iz, layer): float(iz * len(cycle) + index)
            for iz in range(z_repeats)
            for index, layer in enumerate(cycle)
        }

    def _supercell_symmetry_metadata(self, rows, repeats, layer_ids, symmetry):
        if self.symmetry_metadata is None:
            return None
        metadata = copy.deepcopy(self.symmetry_metadata)
        site_by_copy = {}
        if symmetry == "preserve":
            sites = tuple(copy.deepcopy(metadata.sites))
        else:
            sites = []
            for row in rows:
                atom = metadata.atom_wyckoff_metadata(row["old_atom"])
                if atom is None:
                    continue
                key = (row["copy_index"], atom.site_id)
                if key in site_by_copy:
                    continue
                site = next(
                    site for site in metadata.sites if site.site_id == atom.site_id
                )
                site_id = f"{site.site_id}_copy{row['copy_index']}"
                site_by_copy[key] = site_id
                representative = site.representative_parent_fractional
                if representative is not None:
                    representative = tuple(
                        np.asarray(representative, dtype=np.float64)
                        + metadata.surface_spec.transform @ row["cell_offset"]
                    )
                sites.append(
                    dataclasses.replace(
                        site,
                        site_id=site_id,
                        representative_parent_fractional=representative,
                    )
                )
            sites = tuple(sites)

        atoms = []
        coordinate_index = {"x": 0, "y": 1, "z": 2}
        for new_index, row in enumerate(rows):
            atom = metadata.atom_wyckoff_metadata(row["old_atom"])
            if atom is None:
                continue
            site_id = atom.site_id
            if symmetry == "independent":
                site_id = site_by_copy[(row["copy_index"], atom.site_id)]
            surface_fractional = (
                np.asarray(atom.surface_fractional, dtype=np.float64)
                + row["cell_offset"]
            ) / repeats
            parent_fractional = (
                np.asarray(atom.parent_fractional, dtype=np.float64)
                + metadata.surface_spec.transform @ row["cell_offset"]
            )
            couplings = []
            for coupling in atom.couplings:
                new_site_id = site_id
                couplings.append(
                    dataclasses.replace(
                        coupling,
                        atom_index=new_index,
                        site_id=new_site_id,
                        constant=(
                            coupling.constant
                            + row["cell_offset"][
                                coordinate_index[coupling.coordinate]
                            ]
                        )
                        / repeats[coordinate_index[coupling.coordinate]],
                        factor=(
                            coupling.factor
                            / repeats[coordinate_index[coupling.coordinate]]
                        ),
                    )
                )
            site_couplings = []
            for coupling in atom.site_couplings:
                site_couplings.append(
                    dataclasses.replace(
                        coupling,
                        atom_index=new_index,
                        site_id=site_id,
                        factor=(
                            coupling.factor
                            / repeats[coordinate_index[coupling.coordinate]]
                        ),
                    )
                )
            atoms.append(
                dataclasses.replace(
                    atom,
                    atom_index=new_index,
                    site_id=site_id,
                    parent_fractional=parent_fractional,
                    surface_fractional=surface_fractional,
                    layer=layer_ids[(int(row["cell_offset"][2]), atom.layer)],
                    couplings=tuple(couplings),
                    site_couplings=tuple(site_couplings),
                )
            )

        metadata.surface_spec = dataclasses.replace(
            metadata.surface_spec,
            transform=metadata.surface_spec.transform @ np.diag(repeats),
            bulk_transform=(
                metadata.surface_spec.bulk_transform @ np.diag(repeats)
                if metadata.surface_spec.bulk_transform is not None else None
            ),
            layer_origins=tuple(
                (self._layer_positions_for_cycle(self.layer_cycle.layers)[layer] + iz)
                / repeats[2]
                for iz in range(int(repeats[2]))
                for layer in self.layer_cycle.layers
            ),
        )
        metadata.sites = sites
        metadata.atoms = atoms
        return metadata

    @property
    def layer_behavior(self):
        """Return how layer selection is handled during crystal stacking."""
        return self.layer_behaviour

    @layer_behavior.setter
    def layer_behavior(self, behavior):
        self.layer_behaviour = behavior

    @property
    def height_absolute(self):
        H = (self.coherentDomainMatrix[-1][2, 3] + 1) * self.a[2]
        return H

    @property
    def end_layer_number(self):
        if self.layer_behavior == "select" and self.start_layer_number != -1:
            return self.start_layer_number
        idxmax = np.argmax(self.basis[:, 3])
        return self.basis[idxmax][7]

    @property
    def pos_absolute(self):
        return self.coherentDomainMatrix[0][2, 3] * self.a[2]

    @pos_absolute.setter
    def pos_absolute(self, pos):
        current_pos = self.pos_absolute
        for mat in self.coherentDomainMatrix:
            mat[2, 3] += (pos - current_pos) / self.a[2]

    @property
    def loc_absolute(self):
        return self.pos_absolute

    def stack_on(self, below_loc, below_height, below_layer=-1, below_state=None):
        """Place this unit cell on the object below it.

        :param float below_loc:
            Absolute reference location of the object below in Angstrom.
            Unit cells do not otherwise use this value.
        :param float below_height:
            Absolute top height of the object below in Angstrom.
        :param float below_layer:
            Top cyclic layer identifier of the object below.
        """
        if below_state is None:
            below_state = LayerState(self.layer_cycle, below_layer)
        if self.layer_behavior == "select":
            self._start_layer = resolve_upper_start(
                below_state, self.layer_cycle, self.layer_transition
            )
        else:
            self.start_layer_number = below_layer
        self.pos_absolute = below_height
        registry = below_state.registry_cartesian or (0, 0, 0)
        previous = np.asarray(getattr(self, "_below_registry", (0, 0, 0)))
        delta = self.R_mat_inv @ (np.asarray(registry) - previous)
        for matrix in self.coherentDomainMatrix:
            matrix[:, 3] += delta
        self._below_registry = tuple(registry)

    @property
    def layer_state(self):
        """Return the top structural-layer state of this unit cell."""
        registry = None
        if (self.stacking_translation != (0.0, 0.0, 1.0)
                or np.any(getattr(self, "_below_registry", (0, 0, 0)))):
            origins = self._layer_positions_for_cycle(self.layer_cycle.layers)
            boundary = min(origins.values()) + 1
            registry = self._registry_at_boundary(boundary)
        return LayerState(self.layer_cycle, self.end_layer_number, registry)

    @property
    def stacking_height_absolute(self):
        """Return the nominal height passed to the object above."""
        return self.height_absolute

    @property
    def stacking_loc_absolute(self):
        """Return the nominal reference location passed upward."""
        return self.loc_absolute

    @property
    def start_layer_number(self):
        return self._start_layer

    @start_layer_number.setter
    def start_layer_number(self, ln):
        if self.layer_behavior != "select":
            return
        if ln == -1:
            self._start_layer = self.layers[0]
            return
        matches = np.flatnonzero(self.layers == ln)
        if matches.size == 0:
            raise ValueError(f"Layer {ln} does not exist in UnitCell {self.name}.")
        self._start_layer = self.layers[(matches[0] + 1) % len(self.layers)]

    # in eV
    def setEnergy(self, E):
        """
        for dispersion and absorption correction
        in eV
        """
        shape = (self.basis.shape[0], 13)
        state = self._formfactor_state_token()
        if (
            getattr(self, "_E", None) == E
            and hasattr(self, "f")
            and self.f.shape == shape
            and getattr(self, "_formfactor_state", None) == state
        ):
            return
        self._E = E
        self.lookupScatteringFactors(E)

    def _formfactor_state_token(self):
        """Return the species and special-callback state used by ``self.f``."""
        special = tuple(
            (name, id(UnitCell.special_formfactors[name][0]),
             id(UnitCell.special_formfactors[name][1]))
            for name in self.names
            if name in UnitCell.special_formfactors
        )
        return tuple(self.names), special

    def addFitParameter(self, indexarray, limits=(-np.inf, np.inf), **keyargs):
        """Fit atom parameters or one absolute lattice length in Angstrom.

        :param indexarray: An (atoms, parameters) pair or a mapping with
            a lattice axis ("a", "b" or "c") under the key "lattice".
        :param limits: Lower and upper fit bounds.
        :returns: The registered fit parameter.
        """
        if isinstance(indexarray, dict) and "lattice" in indexarray:
            if set(indexarray) != {"lattice"}:
                raise ValueError("A lattice target accepts only the lattice axis")
            par = self._lattice_parameter(indexarray["lattice"], limits, **keyargs)
            self.parameters.setdefault("lattice", []).append(par)
            self._apply_lattice_parameters(
                [p.value for p in self.parameters["lattice"]]
            )
            return par

        atoms, par = indexarray
        try:
            parindexes = np.array(
                [
                    p
                    if isinstance(p, np.integer | int)
                    else UnitCell.parameterLookup[p]
                    for p in np.atleast_1d(par)
                ],
                dtype=np.intp,
            )
        except Exception as e:
            raise ValueError(f"Invalid atom parameter name {par}.") from e
        atoms = np.atleast_1d(atoms).astype(np.intp)

        if "name" in keyargs:
            name = keyargs["name"]
        else:
            parameternames = tuple(
                [UnitCell.parameterLookup_inv[n] for n in parindexes]
            )
            atomnames = tuple([f"{n}_{self.names[n]}" for n in atoms])
            name = (
                self.name
                + " "
                + " ".join(
                    ["_".join((n, p)) for p, n in zip(parameternames, atomnames)]
                )
            )

        if name in self.fitparnames:
            raise ValueError(f"Absolute fit parameter {name} already exists.")

        indexarray = atoms, parindexes
        try:
            curr_val = self.basis[indexarray]
        except IndexError as e:
            raise ValueError("Invalid parameter indices.") from e

        if not limits[0] <= np.mean(curr_val) <= limits[1]:
            raise ValueError(
                f"start parameter is not within limits! Is not: {limits[0]} <= {np.mean(self.basis[indexarray])} <= {limits[1]}"  # noqa: E501
            )
        prior = keyargs.get("prior", None)
        keyargs["name"] = name
        keyargs["prior"] = prior

        par = Parameter(
            name, indexarray, ParameterType.ABSOLUTE, limits, prior, keyargs
        )
        self.parameters["absolute"].append(par)
        return par

    def _lattice_parameter(self, axis, limits, *, name=None, initial=None, prior=None):
        if axis not in ("a", "b", "c"):
            raise ValueError("Lattice axis must be a, b or c")
        index = ("a", "b", "c").index(axis)
        name = name or f"{self.name} lattice {axis}"
        if name in self.fitparnames or any(
            p.indices[0] == index for p in self.parameters.get("lattice", ())
        ):
            raise ValueError(
                f"Duplicate lattice fit control for {self.name} {axis} or {name!r}"
            )
        value = float(self.a[index] if initial is None else initial)
        if (
            not np.isfinite(value)
            or value <= 0
            or len(limits) != 2
            or not limits[0] <= value <= limits[1]
        ):
            raise ValueError(
                "Initial lattice length must be finite, positive and within bounds"
            )
        return Parameter(
            name,
            [index],
            ParameterType.ABSOLUTE,
            limits,
            prior,
            {"lattice": axis},
            value=value,
        )

    def _apply_lattice_parameters(self, values):
        pars = self.parameters.get("lattice", ())
        values = np.asarray(values, dtype=float)
        if (
            values.shape != (len(pars),)
            or not np.isfinite(values).all()
            or np.any(values <= 0)
        ):
            raise ValueError("Lattice lengths must be finite and positive in Angstrom")
        lengths = np.array(self.a, dtype=float)
        for par, value in zip(pars, values):
            lengths[par.indices[0]] = par.value = float(value)
        if np.array_equal(lengths, self.a):
            return
        if self._reference_unit_cell_set:
            real = self.R_mat @ self.refRealTransform
            reciprocal = self.B_mat @ self.refHKLTransform
        self.setLattice(lengths, np.degrees(self.alpha))
        if self._reference_unit_cell_set:
            self.refRealTransform[:] = self.R_mat_inv @ real
            self.refHKLTransform[:] = self.B_mat_inv @ reciprocal

    def addCrystallinityParameter(
        self, limits=(0.0, 1.0), *, name=None, prior=None, layer=None,
    ):
        """Fit the dimensionless coherent amplitude fraction of this cell.

        :param tuple limits: Finite lower and upper bounds within [0, 1].
        :param str name: Optional unique fit-parameter name.
        :param prior: Optional prior accepted by the existing fit machinery.
        :param layer: Optional structural layer ID; omitted fits the cell default.
        :returns: The scalar crystallinity parameter.
        :rtype: Parameter
        """
        self._validate_crystallinity_limits(limits)
        value = (self.crystallinity if layer is None
                 else self.getLayerCrystallinity(layer))
        if not limits[0] <= value <= limits[1]:
            raise ValueError("Initial crystallinity is outside the fit limits.")
        suffix = "" if layer is None else f"_layer{float(layer):g}"
        name = name or f"{self.name}_crystallinity{suffix}"
        if (any(p.settings.get("layer") == layer
                for p in self.parameters["crystallinity"])
                or name in self.fitparnames):
            raise ValueError("A crystallinity parameter or its name already exists.")
        # Scalar cell parameters do not index the atomic basis.
        par = Parameter(
            name, np.empty((2, 0), dtype=np.intp), ParameterType.ABSOLUTE,
            tuple(limits), prior, {"cell_parameter": "crystallinity"},
            value=value,
        )
        if layer is not None:
            par.settings["layer"] = float(layer)
            self.setLayerCrystallinity(layer, value)
        self.parameters["crystallinity"].append(par)
        return par

    @staticmethod
    def _validate_crystallinity_limits(limits):
        if (np.shape(limits) != (2,) or not np.all(np.isfinite(limits))
                or not 0 <= limits[0] <= limits[1] <= 1):
            raise ValueError("Crystallinity limits must satisfy 0 <= low <= high <= 1.")

    def addRelParameter(self, indexarray, factors, limits=(-np.inf, np.inf), **keyargs):
        # if not limits[0] <= np.mean(self.basis[indexarray]) <= limits[1]:
        #    raise ValueError("start parameter is not within limits!")

        atoms, par = indexarray
        try:
            parindexes = np.array(
                [
                    p
                    if isinstance(p, np.integer | int)
                    else UnitCell.parameterLookup[p]
                    for p in np.atleast_1d(par)
                ],
                dtype=np.intp,
            )
        except Exception as e:
            raise ValueError(f"Invalid atom parameter name {par}.") from e
        atoms = np.atleast_1d(atoms).astype(np.intp)

        if "name" in keyargs:
            name = keyargs["name"]
        else:
            parameternames = tuple(
                [UnitCell.parameterLookup_inv[n] + "_r" for n in parindexes]
            )
            atomnames = tuple([f"{n}_{self.names[n]}" for n in atoms])
            name = (
                self.name
                + " "
                + " ".join(
                    ["_".join((n, p)) for p, n in zip(parameternames, atomnames)]
                )
            )

        if name in self.fitparnames:
            raise ValueError(f"Relative fit parameter {name} already exists.")

        prior = keyargs.get("prior", None)
        keyargs["name"] = name
        keyargs["prior"] = prior

        factors = np.atleast_1d(factors)
        try:
            curr_val = self.basis[(atoms, parindexes)]
        except IndexError as e:
            raise ValueError(
                f"UnitCell {self.name}: Invalid parameter indices ({atoms}, {parindexes}) ."  # noqa: E501
            ) from e

        if curr_val.shape != factors.shape:
            raise ValueError(
                "Number of basis parameters does not match number of factors."
            )

        par = Parameter(
            name,
            (atoms, parindexes),
            ParameterType.RELATIVE,
            limits,
            prior,
            keyargs,
            factors,
        )
        self.parameters["relative"].append(par)
        return par

    def wyckoff_sites(self):
        """Return Wyckoff site metadata for this unit cell.

        :returns:
            List of site dictionaries. The list is empty when no symmetry
            metadata is attached.
        :rtype:
            list
        """
        if self.symmetry_metadata is None:
            return []
        return self.symmetry_metadata.wyckoff_sites(self.parameters)

    def wyckoff(self, site_id):
        """Return metadata for one Wyckoff site.

        :param str site_id:
            Site identifier returned by :meth:`wyckoff_sites`.
        :returns:
            The matching site metadata dictionary.
        :rtype:
            dict
        :raises ValueError:
            If this unit cell has no symmetry metadata or the site is unknown.
        """
        return self._wyckoff_site(site_id)

    def set_wyckoff_atom_parameter(self, site_id, parameter, value):
        """Set one field on every generated atom in a Wyckoff site.

        Coordinates are fractional coordinates in the surface unit cell.
        Coordinate values may be a scalar, applied to every atom, or one value
        per atom in the order reported by
        ``wyckoff(site_id)["atom_indices"]``. The site-wide ``iDW``, ``oDW``,
        and ``occ`` fields require a scalar. Both the active basis and its
        unfitted baseline are updated.

        :param str site_id:
            Site identifier returned by :meth:`wyckoff_sites`.
        :param str parameter:
            One of ``"x"``, ``"y"``, ``"z"``, ``"iDW"``, ``"oDW"``,
            or ``"occ"``.
        :param value:
            Scalar value or one value per generated atom.
        :raises ValueError:
            If the parameter is invalid or the value cannot be broadcast to
            the atoms in the site.
        """
        allowed = {"x", "y", "z", "iDW", "oDW", "occ"}
        if parameter not in allowed:
            raise ValueError(
                "parameter must be one of 'x', 'y', 'z', 'iDW', 'oDW', or 'occ'."
            )
        site = self.wyckoff(site_id)
        atoms = np.asarray(site["atom_indices"], dtype=np.intp)
        if not len(atoms):
            raise ValueError(f"Wyckoff site {site_id} has no generated atoms.")
        value_array = np.asarray(value, dtype=np.float64)
        if parameter in {"iDW", "oDW", "occ"} and value_array.ndim:
            raise ValueError(f"{parameter} must be a scalar site-wide value.")
        try:
            values = np.broadcast_to(
                value_array,
                atoms.shape,
            )
        except ValueError as error:
            raise ValueError(
                f"value must be scalar or contain one value for each of the "
                f"{len(atoms)} atoms in Wyckoff site {site_id}."
            ) from error

        column = self.parameterLookup[parameter]
        self.basis_0[atoms, column] = values
        self.basis[atoms, column] = values
        self._update_wyckoff_metadata_from_atom_values(
            site_id,
            parameter,
            atoms,
            values,
        )
        self._refresh_after_baseline_change()

    def set_wyckoff_site_parameter(self, site_id, parameter, value):
        """Set one representative coordinate or site-wide physical parameter.

        An absolute parent conventional fractional coordinate is propagated to
        all generated surface-cell atoms through their stored space-group and
        surface-transform couplings. ``iDW``, ``oDW``, and ``occ`` are applied
        as scalar values to every atom in the site. Both the active basis and
        its unfitted baseline are updated.

        :param str site_id:
            Site identifier returned by :meth:`wyckoff_sites`.
        :param str parameter:
            Parent conventional fractional axis ``"x"``, ``"y"``, or
            ``"z"``; or site-wide ``"iDW"``, ``"oDW"``, or ``"occ"``.
        :param float value:
            New absolute coordinate in parent fractional units or scalar
            physical parameter value.
        :raises ValueError:
            If the parameter is invalid or required symmetry metadata is absent.
        """
        allowed = {"x", "y", "z", "iDW", "oDW", "occ"}
        if parameter not in allowed:
            raise ValueError(
                "parameter must be one of 'x', 'y', 'z', 'iDW', 'oDW', or 'occ'."
            )
        if parameter in {"iDW", "oDW", "occ"}:
            self.set_wyckoff_atom_parameter(site_id, parameter, value)
            return

        site = self.wyckoff(site_id)
        representative = site.get("representative_parent_fractional")
        if representative is None:
            raise ValueError(
                f"Wyckoff site {site_id} has no representative parent coordinate."
            )

        axis_index = {"x": 0, "y": 1, "z": 2}[parameter]
        value = float(value)
        delta = value - representative[axis_index]
        couplings = [
            coupling
            for coupling in self.wyckoff_site_couplings(site_id)
            if coupling.axis == parameter
        ]
        if not couplings:
            raise ValueError(
                f"No site-displacement couplings found for Wyckoff site "
                f"{site_id} and parent axis {parameter}."
            )

        surface_deltas = {}
        for coupling in couplings:
            column = self.parameterLookup[coupling.coordinate]
            change = delta * coupling.factor
            self.basis_0[coupling.atom_index, column] += change
            self.basis[coupling.atom_index, column] += change
            surface_deltas.setdefault(
                coupling.atom_index,
                np.zeros(3, dtype=np.float64),
            )[{"x": 0, "y": 1, "z": 2}[coupling.coordinate]] += change

        self._update_wyckoff_metadata_from_site_value(
            site_id,
            axis_index,
            value,
            surface_deltas,
        )
        self._refresh_after_baseline_change()

    def _refresh_after_baseline_change(self):
        self.errors = None
        self._basis_parvalues = None
        self._errors_parvalues = None

    def _update_wyckoff_metadata_from_atom_values(
        self,
        site_id,
        parameter,
        atoms,
        values,
    ):
        model = self.symmetry_metadata
        if parameter in {"iDW", "oDW", "occ"}:
            model.sites = tuple(
                dataclasses.replace(site, **{parameter: float(values[0])})
                if site.site_id == site_id
                else site
                for site in model.sites
            )
            return

        coordinate = {"x": 0, "y": 1, "z": 2}[parameter]
        values_by_atom = dict(zip(atoms.tolist(), values.tolist()))
        transform = model.surface_spec.transform
        updated_atoms = []
        for atom in model.atoms:
            if atom.atom_index not in values_by_atom:
                updated_atoms.append(atom)
                continue
            surface = np.array(atom.surface_fractional, copy=True)
            surface_delta = values_by_atom[atom.atom_index] - surface[coordinate]
            surface[coordinate] = values_by_atom[atom.atom_index]
            parent = np.array(atom.parent_fractional, copy=True)
            parent += transform[:, coordinate] * surface_delta
            updated_atoms.append(
                dataclasses.replace(
                    atom,
                    surface_fractional=surface,
                    parent_fractional=parent,
                )
            )
        model.atoms = updated_atoms

    def _update_wyckoff_metadata_from_site_value(
        self,
        site_id,
        axis_index,
        value,
        surface_deltas,
    ):
        model = self.symmetry_metadata
        site = model._site(site_id)
        parent_delta = np.zeros(3, dtype=np.float64)
        parent_delta[axis_index] = (
            value - site.representative_parent_fractional[axis_index]
        )
        # Keep the Wyckoff variables (reference values of absolute Wyckoff
        # parameters) consistent with the moved representative.
        variable_changes = model.variable_changes_for_representative_shift(
            site_id,
            parent_delta,
        )
        updated_site = dataclasses.replace(
            site,
            representative_parent_fractional=tuple(
                value if index == axis_index else coordinate
                for index, coordinate in enumerate(
                    site.representative_parent_fractional
                )
            ),
            variables={
                name: variable + variable_changes.get(name, 0.0)
                for name, variable in site.variables.items()
            },
        )
        model.sites = tuple(
            updated_site if other.site_id == site_id else other
            for other in model.sites
        )
        transform = model.surface_spec.transform
        model.atoms = [
            dataclasses.replace(
                atom,
                surface_fractional=np.asarray(atom.surface_fractional)
                + surface_deltas[atom.atom_index],
                parent_fractional=np.asarray(atom.parent_fractional)
                + transform @ surface_deltas[atom.atom_index],
            )
            if atom.atom_index in surface_deltas
            else atom
            for atom in model.atoms
        ]

    def wyckoff_couplings(self, site_id=None):
        """Return symmetry couplings for generated Wyckoff atom coordinates.

        :param str site_id:
            Optional site identifier. If omitted, all couplings are returned.
        :returns:
            List of coordinate coupling metadata objects.
        :rtype:
            list
        """
        if self.symmetry_metadata is None:
            return []
        return self.symmetry_metadata.wyckoff_couplings(site_id)

    def wyckoff_site_couplings(self, site_id=None):
        """Return couplings for representative Wyckoff-site displacement.

        :param str site_id:
            Optional site identifier. If omitted, all couplings are returned.
        :returns:
            List of site-displacement coupling metadata objects.
        :rtype:
            list
        """
        if self.symmetry_metadata is None:
            return []
        return self.symmetry_metadata.wyckoff_site_couplings(site_id)

    def atom_wyckoff_metadata(self, atom_index):
        """Return symmetry metadata for one atom.

        :param int atom_index:
            Index in ``basis``.
        :returns:
            Atom metadata or ``None`` when no metadata is available.
        :rtype:
            object or None
        """
        if self.symmetry_metadata is None:
            return None
        return self.symmetry_metadata.atom_wyckoff_metadata(atom_index)

    @staticmethod
    def _limit_for(limit_spec, parameter_name):
        if isinstance(limit_spec, dict):
            return limit_spec.get(parameter_name, (-np.inf, np.inf))
        return limit_spec

    @staticmethod
    def _delta_limits(limits, absolute_limits, reference_value):
        if absolute_limits is None:
            return limits
        if limits != (-np.inf, np.inf):
            raise ValueError("Use either limits or absolute_limits, not both.")
        return (
            absolute_limits[0] - reference_value,
            absolute_limits[1] - reference_value,
        )

    def _wyckoff_site(self, site_id):
        if self.symmetry_metadata is None:
            raise ValueError(f"UnitCell {self.name} has no symmetry metadata.")
        site = next(
            (
                site
                for site in self.wyckoff_sites()
                if site["site_id"] == site_id
            ),
            None,
        )
        if site is None:
            raise ValueError(f"Unknown Wyckoff site {site_id}.")
        return site

    @staticmethod
    def _coupling_parameter_arrays(couplings):
        atoms = np.asarray(
            [coupling.atom_index for coupling in couplings],
            dtype=np.intp,
        )
        coordinates = tuple(coupling.coordinate for coupling in couplings)
        factors = np.asarray(
            [coupling.factor for coupling in couplings],
            dtype=np.float64,
        )
        return atoms, coordinates, factors

    def _add_wyckoff_relative_parameter(
        self,
        site_id,
        selector_name,
        selector_value,
        kind,
        couplings,
        limits,
        default_name,
        empty_message,
        keyargs,
    ):
        if not couplings:
            raise ValueError(empty_message)
        atoms, coordinates, factors = self._coupling_parameter_arrays(couplings)
        keyargs.setdefault("name", default_name)
        settings = keyargs.setdefault("wyckoff", {})
        settings.update(
            {
                "site_id": site_id,
                "kind": kind,
                selector_name: selector_value,
                "value_kind": "delta",
            }
        )
        return self.addRelParameter(
            (atoms, coordinates),
            factors,
            limits=limits,
            **keyargs,
        )

    def addWyckoffParameter(
        self,
        site_id,
        variable,
        limits=(-np.inf, np.inf),
        absolute_limits=None,
        **keyargs,
    ):
        """Add an absolute symmetry-preserving Wyckoff variable parameter.

        The exposed fit value is the absolute Wyckoff variable. Internally,
        its difference from the site's reference value is propagated through
        every affine coupling, preserving symmetry-equivalent coordinates.

        :param str site_id:
            Site identifier returned by :meth:`wyckoff_sites`.
        :param str variable:
            Wyckoff variable name, for example ``"u"``.
        :param tuple limits:
            Absolute variable limits in parent fractional units.
        :param tuple absolute_limits:
            Deprecated alias for ``limits`` retained for compatibility.
        :returns:
            Parameter exposing the absolute Wyckoff variable value.
        :rtype:
            CTRutil.Parameter
        :raises ValueError:
            If no matching affine couplings exist.
        """
        site = self._wyckoff_site(site_id)
        if not site["variables"]:
            raise ValueError(
                f"Wyckoff site {site_id} has no positional coordinate variables."
            )
        if variable not in site["variables"]:
            raise ValueError(f"Wyckoff site {site_id} has no variable {variable}.")

        if absolute_limits is not None:
            if limits != (-np.inf, np.inf):
                raise ValueError("Use either limits or absolute_limits, not both.")
            limits = absolute_limits
        reference_value = site["variables"][variable]
        couplings = [
            coupling
            for coupling in self.wyckoff_couplings(site_id)
            if coupling.variable == variable
        ]
        parameter = self._add_wyckoff_relative_parameter(
            site_id,
            "variable",
            variable,
            "coordinate",
            couplings,
            limits,
            f"{self.name} {site_id}_{variable}_wyckoff_coordinate",
            (
                f"No affine couplings found for Wyckoff site {site_id} "
                f"and variable {variable}."
            ),
            keyargs,
        )
        parameter.settings["wyckoff"].update(
            {
                "value_kind": "absolute",
                "reference_value": reference_value,
            }
        )
        return parameter

    def addWyckoffParameters(
        self,
        site_id,
        variables=None,
        limits=(-np.inf, np.inf),
        absolute_limits=None,
        **keyargs,
    ):
        """Add absolute symmetry-preserving Wyckoff variable parameters.

        :param str site_id:
            Site identifier returned by :meth:`wyckoff_sites`.
        :param variables:
            Iterable of coordinate variables to fit. If ``None``, all free
            variables on the site are fitted.
        :type variables:
            iterable or None
        :param limits:
            One absolute ``(lower, upper)`` tuple for every variable or a
            dictionary mapping variable names to absolute limits.
        :param absolute_limits:
            Deprecated alias for absolute ``limits`` retained for compatibility.
        :returns:
            Created absolute variable parameters in variable order.
        :rtype:
            list
        :raises ValueError:
            If the site has no free coordinate variables.
        """
        site_variables = tuple(self._wyckoff_site(site_id)["variables"])
        if not site_variables:
            raise ValueError(
                f"Wyckoff site {site_id} has no positional coordinate variables."
            )
        if variables is None:
            variables = site_variables
        variables = tuple(variables)

        parameters = []
        for variable in variables:
            parameter_keyargs = copy.deepcopy(keyargs)
            parameter_limits = self._limit_for(limits, variable)
            parameter_absolute_limits = (
                None
                if absolute_limits is None
                else self._limit_for(absolute_limits, variable)
            )
            parameters.append(
                self.addWyckoffParameter(
                    site_id,
                    variable,
                    limits=parameter_limits,
                    absolute_limits=parameter_absolute_limits,
                    **parameter_keyargs,
                )
            )
        return parameters

    def addWyckoffShift(
        self,
        site_id,
        axis,
        limits=(-np.inf, np.inf),
        absolute_limits=None,
        **keyargs,
    ):
        """Add a relative shift from a symmetry site along a parent direction.

        ``axis`` is a parent conventional-cell direction. The exposed value is
        a relative displacement from the representative symmetry-site
        coordinate, not an absolute parent coordinate. Generated atoms move
        through the stored space-group operation and surface-cell transform.

        :param str site_id:
            Site identifier returned by :meth:`wyckoff_sites`.
        :param str axis:
            Parent representative coordinate, one of ``"x"``, ``"y"``, or
            ``"z"``.
        :param tuple limits:
            Fit limits for the coordinate change in parent fractional units.
        :param tuple absolute_limits:
            Optional absolute parent-coordinate bounds converted to relative
            shift bounds. The fitted value remains a relative displacement.
        :returns:
            Created relative fit parameter.
        :rtype:
            CTRutil.Parameter
        :raises ValueError:
            If no matching site-displacement couplings exist.
        """
        if axis not in {"x", "y", "z"}:
            raise ValueError("axis must be one of 'x', 'y', or 'z'.")
        site = self._wyckoff_site(site_id)
        representative = site.get("representative_parent_fractional")
        if representative is None:
            raise ValueError(
                f"Wyckoff site {site_id} has no representative parent coordinate."
            )
        axis_index = {"x": 0, "y": 1, "z": 2}[axis]
        limits = self._delta_limits(
            limits,
            absolute_limits,
            representative[axis_index],
        )

        couplings = [
            coupling
            for coupling in self.wyckoff_site_couplings(site_id)
            if coupling.axis == axis
        ]
        return self._add_wyckoff_relative_parameter(
            site_id,
            "axis",
            axis,
            "site_displacement",
            couplings,
            limits,
            f"{self.name} {site_id}_{axis}_wyckoff_site",
            (
                f"No site-displacement couplings found for Wyckoff site "
                f"{site_id} and parent axis {axis}."
            ),
            keyargs,
        )

    def addWyckoffShifts(
        self,
        site_id,
        axes=("x", "y", "z"),
        limits=(-np.inf, np.inf),
        absolute_limits=None,
        **keyargs,
    ):
        """Add relative symmetry-site shifts along parent-cell directions.

        Every exposed value is a displacement from the representative
        symmetry-site coordinate along the selected parent conventional-cell
        direction; it is not an absolute coordinate.

        :param str site_id:
            Site identifier returned by :meth:`wyckoff_sites`.
        :param axes:
            Parent representative coordinate axes to fit.
        :type axes:
            iterable
        :param limits:
            Either one ``(lower, upper)`` tuple applied to every axis or a
            dictionary mapping axis names to delta limits.
        :param absolute_limits:
            Optional absolute parent-coordinate bounds converted to relative
            shift bounds. The fitted values remain relative displacements.
        :returns:
            Created relative fit parameters in axis order.
        :rtype:
            list
        """

        parameters = []
        for axis in axes:
            parameter_keyargs = copy.deepcopy(keyargs)
            parameter_limits = self._limit_for(limits, axis)
            parameter_absolute_limits = (
                None
                if absolute_limits is None
                else self._limit_for(absolute_limits, axis)
            )
            parameters.append(
                self.addWyckoffShift(
                    site_id,
                    axis,
                    limits=parameter_limits,
                    absolute_limits=parameter_absolute_limits,
                    **parameter_keyargs,
                )
            )
        return parameters

    def showFitparameters(self):
        print(self.fitparameterList())

    def parameter_list(self):
        return (self.parameters["absolute"] + self.parameters["relative"]
                + self.parameters["crystallinity"] + self.parameters.get("lattice", []))

    @property
    def fitparnames(self):
        # pars = [self.fitparToStr(i,True) for i in range(len(self.fitparameters))] + [self.fitparToStr(i + len(self.fitparameters),True) for i in range(len(self.relfitparam))]  # noqa: E501
        # pars =
        return [p.name for p in self.parameter_list()]

    @property
    def priors(self):
        priorlist = []
        for par in self.parameter_list():
            if par.prior is None:
                if tuple(par.limits) == (-np.inf, np.inf):
                    raise Exception(
                        f"Infinite range given as prior for parameter {par.name}. You must provide an explicit prior."  # noqa: E501
                    )
                else:
                    priorlist.append(
                        tuple(par.limits)
                    )  # has to be converted to correct distribution in CTROptimizer
            else:
                priorlist.append(par.prior)  # real prior distribution
        return priorlist

    def fitparameterList(self, verbosity=3):
        if verbosity > 1:
            outstr = "{}".format("# Direct fit parameters:\n")
        else:
            outstr = ""

        if len(self.parameters["absolute"]) > 0:
            outstr += "{:10} {:15} {:20} {:10} {:10}".format(
                "Id", "atoms", "parameters", "Value", "Limits"
            )

            for par in self.parameters["absolute"]:
                outstr += "\n" + self.fitparToStr(par)
        elif verbosity > 2:
            outstr += "# No direct fit parameters"

        outstr += "\n{}".format("# Relative fit parameters:\n")
        if len(self.parameters["relative"]) > 0:
            outstr += "{:10} {:15} {:20} {:10} {:10} {:10}".format(
                "Id", "atoms", "parameters", "Value", "Factors", "Limits"
            )

            for par in self.parameters["relative"]:
                outstr += "\n" + self.fitparToStr(par)
        elif verbosity > 2:
            outstr += "# No rel. parameters"

        for par in self.parameters["crystallinity"]:
            outstr += "\n" + self.fitparToStr(par)
        for par in self.parameters.get("lattice", ()):
            outstr += "\n" + self.fitparToStr(par)
        return outstr

    def fitparToStr(self, par):
        if "lattice" in par.settings:
            length = self.a[par.indices[0]]
            return f"{par.name}: {par.settings['lattice']}={length:g} Angstrom"
        if par.settings.get("cell_parameter") == "crystallinity":
            value = self._crystallinity_parameter_value(par)
            return (f"{par.name}: crystallinity={value:g}, "
                    f"limits={par.limits}")
        if self.basis_0 is None:
            basis_0 = np.copy(self.basis)
        else:
            basis_0 = self.basis_0

        if par.kind & ParameterType.ABSOLUTE:
            val = np.mean(self.basis[par.indices])
            # if isinstance(par.indices[1], (np.integer,int)):
            #    parameternames = (UnitCell.parameterLookup_inv[par.indices[1]],)
            #    atoms = (f"{par.indices[0]}_{self.names[par.indices[0]]}",)
            # else:
            parameternames = tuple(
                [UnitCell.parameterLookup_inv[n] for n in par.indices[1]]
            )
            atoms = tuple([f"{n}_{self.names[n]}" for n in par.indices[0]])
            return f"{par.name:10} {str(atoms):15} {str(parameternames):20} {val:10} {str(par.limits):10}"  # noqa: E501

        elif par.kind & ParameterType.RELATIVE:
            val = np.mean(
                (self.basis[par.indices] - basis_0[par.indices]) / par.factors
            )
            wyckoff = par.settings.get("wyckoff", {})
            if wyckoff.get("value_kind") == "absolute":
                val += wyckoff["reference_value"]
            # if isinstance(par.indices[1], (np.integer,int)):
            #    parameternames = (UnitCell.parameterLookup_inv[par.indices[1]] + '_r',)
            #    atoms = (f"{par.indices[0]}_{self.names[par.indices[0]]}",)
            # else:
            parameternames = tuple(
                [UnitCell.parameterLookup_inv[n] + "_r" for n in par.indices[1]]
            )
            atoms = tuple([f"{n}_{self.names[n]}" for n in par.indices[0]])
            return f"{par.name:10} {str(atoms):15} {str(parameternames):20} {val:10} {str(par.factors):10} {str(par.limits):10}"  # noqa: E501

        else:
            raise ValueError(f"Unvalid parameter type {par.kind} for UnitCell")

    # def fixInitialBasis(self):
    #    self.basis_0 = np.copy(self.basis)

    def getInitialParameters(self, force_recalculate=False):
        x0, _, _ = self.getStartParamAndLimits(force_recalculate)
        return x0

    def getStartParamAndLimits(self, force_recalculate=False):
        # if self.basis_0 is None:
        #    self.basis_0 = np.copy(self.basis)
        try:
            mismatch = not np.allclose(
                self._basis_parvalues, self.basis, equal_nan=True
            )
        except Exception:
            mismatch = True
        recalculate = force_recalculate or mismatch
        abspar = self.parameters["absolute"]
        relpar = self.parameters["relative"]

        x0 = []
        lower = []
        upper = []
        for par in abspar:
            if recalculate or par.value is None:
                x0.append(np.mean(self.basis[par.indices]))
            else:
                x0.append(par.value)
            lower.append(par.limits[0])
            upper.append(par.limits[1])

        for par in relpar:
            if recalculate or par.value is None:
                value = np.mean(
                    (self.basis[par.indices] - self.basis_0[par.indices])
                    / par.factors
                )
                wyckoff = par.settings.get("wyckoff", {})
                if wyckoff.get("value_kind") == "absolute":
                    value += wyckoff["reference_value"]
                x0.append(value)
            else:
                x0.append(par.value)
            lower.append(par.limits[0])
            upper.append(par.limits[1])

        for par in self.parameters["crystallinity"]:
            x0.append(self._crystallinity_parameter_value(par))
            lower.append(par.limits[0])
            upper.append(par.limits[1])
        for par in self.parameters.get("lattice", ()):
            x0.append(float(self.a[par.indices[0]]))
            lower.append(par.limits[0])
            upper.append(par.limits[1])
        return np.array(x0), np.array(lower), np.array(upper)

    def setFitParameters(self, x):
        scalar_offset = (len(self.parameters["absolute"])
                         + len(self.parameters["relative"]))
        if self.parameters.get("lattice"):
            lattice_offset = scalar_offset + len(self.parameters["crystallinity"])
            self._apply_lattice_parameters(x[lattice_offset:])
        for val, par in zip(x[scalar_offset:], self.parameters["crystallinity"]):
            self._set_crystallinity_parameter(par, val)
            par.value = val
        x_0 = x[: len(self.parameters["absolute"])]
        x_r = x[len(self.parameters["absolute"]) :]
        self.basis[:] = self.basis_0
        for val, par in zip(x_0, self.parameters["absolute"]):
            self.basis[par.indices] = val
            par.value = val
        for val, par in zip(x_r, self.parameters["relative"]):
            internal_value = self._relative_internal_value(par, val)
            self.basis[par.indices] += par.factors * internal_value
            par.value = val
        self._basis_parvalues = np.copy(self.basis)

    def setLimits(self, lim):
        scalar_offset = (len(self.parameters["absolute"])
                         + len(self.parameters["relative"]))
        lattice_offset = scalar_offset + len(self.parameters["crystallinity"])
        lattice = self.parameters.get("lattice", ())
        for bounds, par in zip(lim[lattice_offset:], lattice):
            if len(bounds) != 2 or not bounds[0] <= self.a[par.indices[0]] <= bounds[1]:
                raise ValueError("Lattice limits must contain the current length")
            par.limits = tuple(bounds)
        for val, par in zip(lim[scalar_offset:], self.parameters["crystallinity"]):
            self._validate_crystallinity_limits(val)
            par.limits = tuple(val)
        x_0 = lim[: len(self.parameters["absolute"])]
        x_r = lim[len(self.parameters["absolute"]) :]
        for val, par in zip(x_0, self.parameters["absolute"]):
            if val[0] > val[1]:
                raise ValueError("Upper fit bound must be larger than the lower bound.")
            par.limits = (val[0], val[1])
        for val, par in zip(x_r, self.parameters["relative"]):
            if val[0] > val[1]:
                raise ValueError("Upper fit bound must be larger than the lower bound.")
            par.limits = (val[0], val[1])

    def setFitErrors(self, errors):
        if errors is None:
            self.errors = None
            self._errors_parvalues = None
            for par in self.parameter_list():
                par.error = None
            return
        self.errors = np.full_like(self.basis, np.nan)
        scalar_offset = (len(self.parameters["absolute"])
                         + len(self.parameters["relative"]))
        for val, par in zip(errors[scalar_offset:], self.parameters["crystallinity"]):
            par.error = val
        lattice_offset = scalar_offset + len(self.parameters["crystallinity"])
        lattice = self.parameters.get("lattice", ())
        for val, par in zip(errors[lattice_offset:], lattice):
            par.error = val
        err_0 = errors[: len(self.parameters["absolute"])]
        err_r = errors[len(self.parameters["absolute"]) :]
        for val, par in zip(err_0, self.parameters["absolute"]):
            self.errors[par.indices] = val
            par.error = val
        for val, par in zip(err_r, self.parameters["relative"]):
            self.errors[par.indices] = np.nan_to_num(self.errors[par.indices], nan=0.0)
            self.errors[par.indices] += np.abs(par.factors) * val
            par.error = val
        self._errors_parvalues = np.copy(self.errors)

    def getFitErrors(self):
        if self.errors is None:
            raise ValueError("No errors have been set.")
        try:
            mismatch = not np.allclose(
                self._errors_parvalues, self.errors, equal_nan=True
            )
        except Exception:
            mismatch = True
        abspar = self.parameters["absolute"]
        relpar = self.parameters["relative"]
        err0 = []
        for par in abspar:
            if mismatch:
                err0.append(np.mean(self.errors[par.indices]))
            else:
                err0.append(par.error)

        for par in relpar:
            if mismatch:
                err0.append(np.mean(self.errors[par.indices] / np.abs(par.factors)))
            else:
                err0.append(par.error)

        err0.extend(par.error for par in self.parameters["crystallinity"])
        err0.extend(par.error for par in self.parameters.get("lattice", ()))
        err0 = np.array(err0, dtype=np.float64)
        if np.any(~np.isfinite(err0)):
            raise ValueError("Some errors are non-finite or not set.")
        return err0

    def build_selected_basis(self):
        # Preserve the legacy default-energy behavior for callers that compute
        # a structure factor before selecting an energy, while allowing layer
        # construction itself to remain free of unnecessary database work.
        if not hasattr(self, "f") or self.f.shape != (self.basis.shape[0], 13):
            self.setEnergy(getattr(self, "_E", 10000.0))

        if self.layer_behaviour == "select":
            if self.start_layer_number == -1.0:
                warnings.warn(
                    "Layer behaviour is >select<, but start number is -1 "
                    "(undefined). Proceed with the first layer."
                )
                ln = self.layers[0]
            else:
                ln = self.start_layer_number

            mask_layer = self.basis[:, 7] == ln
            if not np.any(mask_layer):
                raise ValueError(f"Layer {ln} does not exist in UnitCell.")
            return (
                self.basis[mask_layer],
                self.f[mask_layer],
                np.asarray(self.names)[mask_layer],
            )

        elif self.layer_behaviour == "ignore":
            return self.basis, self.f, self.names
        else:
            warnings.warn(
                f"unknown layer behaviour {self.layer_behaviour}: proceed calculating F while ignoring layer behaviour."  # noqa: E501
            )
            return self.basis, self.f, self.names

    def prepare_form_factors(self, h, k, l):  # noqa: E741
        """Precompute immutable native form factors for a reference-frame scan.

        :param h: Reference-frame h coordinates in reciprocal lattice units.
        :param k: Reference-frame k coordinates in reciprocal lattice units.
        :param l: Reference-frame l coordinates in reciprocal lattice units.
        :returns: A table for use with :func:`use_prepared_form_factors`.
            Kinematic calls check the exact squared momentum transfers
            (inverse Angstrom squared) and scattering coefficients before reuse.
        """
        if not HAS_CPP_ACCEL:
            raise RuntimeError("Prepared form factors require the native CTR extension")
        hkl = [np.ascontiguousarray(a, dtype=np.float64).reshape(-1)
               for a in np.broadcast_arrays(h, k, l)]
        _, factors, _ = self.build_selected_basis()
        return _CTRcalc_cpp._prepare_kinematic_factors(
            *hkl, self.refHKLTransform, self.B_mat, factors
        )

    def _scattering_domains(self):
        """Compose selected scattering motifs separately from stack placement."""
        mats, weights = self.coherentDomainMatrix, self.coherentDomainOccupancy
        inner = getattr(self, "_inc_inner_domains", None)
        if inner is None and self._inc_motif is None:
            return mats, weights
        if inner is None:
            outer, scale = self._inc_motif
            layers = [(outer, scale)]
            inner = (mats, weights)
        else:
            layers = zip(mats, weights)
        results, occupancies = [], []
        for placement, scale in layers:
            linear = placement[:, :3]
            fractional = self.R_mat_inv @ linear @ self.R_mat
            for motif, weight in zip(*inner):
                results.append(
                    np.column_stack(
                        (
                            linear @ motif[:, :3],
                            fractional @ motif[:, 3] + placement[:, 3],
                        )
                    )
                )
                occupancies.append(scale * weight)
        return results, occupancies

    def _fit_cacheable(self):
        # External callbacks can change their result without changing any array.
        return (type(self) is UnitCell and not self._special_formfactors_present
                and not (UnitCell.special_formfactors.keys() & self.names)
                and not any(name in self.__dict__
                            for name in ("F_uc", "F_bulk", "F_uc_bulk",
                                         "F_uc_bulk_direct")))

    def _fit_atomic_state(self, matrices, weights, selected):
        basis_key = getattr(self, "_prepared_fit_basis", None)
        if basis_key is None:
            basis_key = self._fit_basis_key(selected)
        return CTR_ACCEL_BACKEND, basis_key, _fingerprint(matrices, weights)

    def _fit_basis_key(self, selected):
        basis, factors, _, order = selected
        return _fingerprint(basis, factors, order, self.refHKLTransform,
                            self.B_mat, self.R_mat, self.R_mat_inv, self.uc_area)

    def F_uc_bulk(self, h, k, l, atten=0):  # noqa: E741
        """Return one attenuated bulk unit-cell amplitude in electrons.

        Includes the cell's dimensionless :attr:`crystallinity` once.

        :param numpy.ndarray h:
            Reference-frame reciprocal coordinate in r.l.u.
        :param numpy.ndarray k:
            Reference-frame reciprocal coordinate in r.l.u.
        :param numpy.ndarray l:
            Reference-frame reciprocal coordinate in r.l.u.
        :param float atten:
            Dimensionless attenuation exponent per unit-cell translation.
        :returns:
            Complex structure-factor amplitude in electrons.
        :rtype: numpy.ndarray
        """
        return self._sum_bulk_cell(h, k, l, *self._scattering_domains(),
                                   self._coherent_basis(), atten)

    @_cache_atomic_factor
    def _sum_bulk_cell(self, h, k, l, matrices, occupancies, selected, atten):  # noqa: E741
        basis, formf, names, crystallinity = selected
        if ctr_accel_enabled():
            h, k, l = _ensure_contiguous(h, k, l, testOnly=False, astype=np.float64)  # noqa: E741
            accel = _ctr_accel_module()
            domain_matrix, domain_occupancy = _coherent_domain_arrays(
                matrices, occupancies
            )
            F = accel.unitcell_F_uc_bulk(
                h,
                k,
                l,
                atten,
                basis,
                formf,
                self.refHKLTransform,
                self.B_mat,
                self.R_mat,
                self.R_mat_inv,
                domain_matrix,
                domain_occupancy,
                self.uc_area,
            )
            return crystallinity * F
        else:
            F = np.zeros(h.size, dtype=np.complex128)
            f = np.zeros(h.size, dtype=np.complex128)
            hkl = self.refHKLTransform @ np.vstack((h, k, l))
            Q_cart2 = (self.B_mat @ hkl) ** 2
            Q_para2 = np.sum(Q_cart2[:2], axis=0)  # squared!!!
            Q_perp2 = Q_cart2[2]  # squared!!!
            Q2 = Q_para2 + Q_perp2  # squared!!!

            domainmatrix = [
                self.R_mat_inv @ mat[:, :-1] @ self.R_mat for mat in matrices
            ]

            for i in range(len(basis)):
                f[:] = formf[i][10] + formf[i][11] + 1j * formf[i][12]
                for j in range(5):
                    f += formf[i][j] * np.exp(-formf[i][j + 5] * Q2)
                f *= np.exp(
                    -(basis[i][4] * Q_para2 + basis[i][5] * Q_perp2) / (16 * np.pi**2)
                )
                f *= basis[i][6]
                for mat, weight, eff_mat in zip(
                    matrices,
                    occupancies,
                    domainmatrix,
                ):
                    xyz_rel = np.dot(eff_mat, basis[i][1:4]) + mat[:, -1]
                    F += (
                        weight
                        * f
                        * np.exp(2j * np.pi * np.sum(hkl.T * xyz_rel, axis=1))
                        * math.exp(atten * xyz_rel[2])
                    )
            return crystallinity * F

    # returns the structure factor of the unit cell
    # h,k,l have to be 1d arrays
    def F_uc_bulk_direct(self, h, k, l, atten=0):  # noqa: E741
        """Return one bulk-cell amplitude without reference conversion.

        The result is unnormalized and has units of electrons, including
        the cell's dimensionless :attr:`crystallinity` once.

        :param numpy.ndarray h:
            Reciprocal coordinate in this unit cell's r.l.u.
        :param numpy.ndarray k:
            Reciprocal coordinate in this unit cell's r.l.u.
        :param numpy.ndarray l:
            Reciprocal coordinate in this unit cell's r.l.u.
        :param float atten:
            Dimensionless attenuation exponent.
        :returns:
            Complex structure-factor amplitude in electrons.
        :rtype: numpy.ndarray
        """
        return self._sum_direct_bulk_cell(h, k, l, *self._scattering_domains(),
                                          self._coherent_basis(), atten)

    @_cache_atomic_factor
    def _sum_direct_bulk_cell(self, h, k, l, matrices, occupancies,  # noqa: E741
                              selected, atten):
        basis, formf, names, crystallinity = selected
        F = np.zeros(h.size, dtype=np.complex128)
        f = np.zeros(h.size, dtype=np.complex128)
        hkl = np.vstack((h, k, l))
        Q_cart2 = (self.B_mat @ hkl) ** 2
        Q_para2 = np.sum(Q_cart2[:2], axis=0)  # squared!!!
        Q_perp2 = Q_cart2[2]  # squared!!!
        Q2 = Q_para2 + Q_perp2  # squared!!!

        domainmatrix = [self.R_mat_inv @ mat[:, :-1] @ self.R_mat for mat in matrices]
        for i in range(len(basis)):
            f[:] = formf[i][10] + formf[i][11] + 1j * formf[i][12]
            for j in range(5):
                f += formf[i][j] * np.exp(-formf[i][j + 5] * Q2)
            f *= np.exp(
                -(basis[i][4] * Q_para2 + basis[i][5] * Q_perp2) / (16 * np.pi**2)
            )
            f *= basis[i][6]
            for mat, weight, eff_mat in zip(matrices, occupancies, domainmatrix):
                xyz_rel = np.dot(eff_mat, basis[i][1:4]) + mat[:, -1]
                F += (
                    weight
                    * f
                    * np.exp(2j * np.pi * np.sum(hkl.T * xyz_rel, axis=1))
                    * math.exp(atten * xyz_rel[2])
                )
        return crystallinity * F

    def F_uc(self, h, k, l):  # noqa: E741
        """Return the canonical unit-cell structure factor in electrons.

        Includes :attr:`crystallinity`; physical density helpers and optical
        profiles retain the full material density.

        No unit-cell area or volume normalization is applied. Input reciprocal
        coordinates are interpreted in the configured reference unit cell and
        transformed into this unit cell before evaluation.

        :param numpy.ndarray h:
            Reference-frame reciprocal coordinate in r.l.u.
        :param numpy.ndarray k:
            Reference-frame reciprocal coordinate in r.l.u.
        :param numpy.ndarray l:
            Reference-frame reciprocal coordinate in r.l.u.
        :returns:
            Complex structure-factor amplitude in electrons.
        :rtype: numpy.ndarray
        """
        matrices, occupancies = self._scattering_domains()
        return self._F_uc_domains(h, k, l, matrices, occupancies)

    def _F_uc_domains(self, h, k, l, matrices, occupancies):  # noqa: E741
        """Sum the selected basis for already-composed scattering domains."""
        return self._sum_finite_cell(h, k, l, matrices, occupancies,
                                     self._coherent_basis())

    @_cache_atomic_factor
    def _sum_finite_cell(self, h, k, l, matrices, occupancies, selected):  # noqa: E741
        basis, formf, names, crystallinity = selected
        if ctr_accel_enabled() and not self._special_formfactors_present:
            h, k, l = _ensure_contiguous(h, k, l, testOnly=False, astype=np.float64)  # noqa: E741
            accel = _ctr_accel_module()
            domain_matrix, domain_occupancy = _coherent_domain_arrays(
                matrices, occupancies
            )
            F = accel.unitcell_F_uc(
                h,
                k,
                l,
                basis,
                formf,
                self.refHKLTransform,
                self.B_mat,
                self.R_mat,
                self.R_mat_inv,
                domain_matrix,
                domain_occupancy,
                self.uc_area,
            )
            return crystallinity * F
        else:
            F = np.zeros(h.size, dtype=np.complex128)
            f = np.zeros(h.size, dtype=np.complex128)
            hkl = self.refHKLTransform @ np.vstack((h, k, l))
            Q_cart2 = (self.B_mat @ hkl) ** 2
            Q_para2 = np.sum(Q_cart2[:2], axis=0)  # squared!!!
            Q_perp2 = Q_cart2[2]  # squared!!!
            Q2 = Q_para2 + Q_perp2  # squared!!!

            domainmatrix = [
                self.R_mat_inv @ mat[:, :-1] @ self.R_mat for mat in matrices
            ]
            for i, name in zip(range(len(basis)), names):
                if name in UnitCell.special_formfactors:
                    f[:] = (
                        UnitCell.special_formfactors[name][0](np.sqrt(Q2))
                        + formf[i][11]
                        + 1j * formf[i][12]
                    )
                else:
                    f[:] = formf[i][10] + formf[i][11] + 1j * formf[i][12]
                    for j in range(5):
                        f += formf[i][j] * np.exp(-formf[i][j + 5] * Q2)
                f *= np.exp(
                    -(basis[i][4] * Q_para2 + basis[i][5] * Q_perp2) / (16 * np.pi**2)
                )
                f *= basis[i][6]
                for mat, weight, eff_mat in zip(
                    matrices,
                    occupancies,
                    domainmatrix,
                ):
                    xyz_rel = np.dot(eff_mat, basis[i][1:4]) + mat[:, -1]
                    F += (
                        weight
                        * f
                        * np.exp(2j * np.pi * np.sum(hkl.T * xyz_rel, axis=1))
                    )
            return crystallinity * F

    def F_bulk(self, h, k, l, atten=0):  # noqa: E741
        """Return the semi-infinite bulk structure factor in electrons.

        The amplitude represents one lateral bulk unit cell. The geometric
        lattice sum follows ``stacking_translation`` (default ``(0, 0, 1)``).
        Its phase uses reciprocal coordinates after conversion from the
        configured reference unit cell. With a lateral repeat, coherent
        domains must preserve that repeat; use separate bulk cells otherwise.
        Includes :attr:`crystallinity` once; zero order has zero amplitude
        even at a pole of the ideal, unattenuated lattice sum.

        :param numpy.ndarray h:
            Reference-frame reciprocal coordinate in r.l.u.
        :param numpy.ndarray k:
            Reference-frame reciprocal coordinate in r.l.u.
        :param numpy.ndarray l:
            Reference-frame reciprocal coordinate in r.l.u.
        :param float atten:
            Dimensionless attenuation exponent per reference-cell
            out-of-plane repeat.
        :returns:
            Complex bulk amplitude in electrons per lateral bulk cell.
        :rtype: numpy.ndarray
        """
        return self._sum_bulk(h, k, l, *self._scattering_domains(),
                              self._coherent_basis(), atten)

    @_cache_atomic_factor
    def _sum_bulk(self, h, k, l, matrices, occupancies, selected, atten):  # noqa: E741
        basis, formf, names, crystallinity = selected
        if crystallinity == 0.0:
            return np.zeros(np.asarray(h).size, dtype=np.complex128)
        # The reciprocal transform maps reference r.l.u. to bulk r.l.u.;
        # (2, 2) is the bulk/reference out-of-plane repeat ratio.
        repeat_atten = atten * abs(self.refHKLTransform[2, 2])
        if self.stacking_translation != (0.0, 0.0, 1.0):
            repeat = self.repeat_cartesian
            if any(
                not np.allclose(matrix[:, :3] @ repeat, repeat, rtol=1e-10, atol=1e-10)
                for matrix in matrices
            ):
                raise ValueError(
                    "Bulk coherent domains must preserve stacking_translation; "
                    "use separate bulk cells for different repeat vectors."
                )
            # Reuse the accelerated motif kernel; only the geometric series
            # depends on the repeat. This keeps all backends on one convention.
            hkl = self.refHKLTransform @ np.vstack((h, k, l))
            phase = np.asarray(self.stacking_translation) @ hkl
            return self.F_uc_bulk(h, k, l, repeat_atten) / (
                -np.expm1(-2j * np.pi * phase - repeat_atten)
            )
        if ctr_accel_enabled():
            h, k, l = _ensure_contiguous(h, k, l, testOnly=False, astype=np.float64)  # noqa: E741
            accel = _ctr_accel_module()
            domain_matrix, domain_occupancy = _coherent_domain_arrays(
                matrices, occupancies
            )
            F = accel.unitcell_F_bulk(
                h,
                k,
                l,
                repeat_atten,
                basis,
                formf,
                self.refHKLTransform,
                self.B_mat,
                self.R_mat,
                self.R_mat_inv,
                domain_matrix,
                domain_occupancy,
                self.uc_area,
            )
            return crystallinity * F
        else:
            hkl = self.refHKLTransform @ np.vstack((h, k, l))
            Fuc = self.F_uc_bulk_direct(*hkl, repeat_atten)
            return Fuc / (1 - np.exp(-2j * np.pi * hkl[2] - repeat_atten))

    SQRT2pi = np.sqrt(2 * np.pi)

    def zDensity_G(self, z, h, k):
        """
        calculates h,k-th Fourier component of the electron density of the unit cell
        i.e. 0,0-th component is the commonly used z-projected electron density

        The density is normalized to the surface area of the unit cell

        Parameters
        ----------
        z : 1-d array
            z coordinates in Angstrom, should be equidestant
            and monotonally increasing to avoid numerical issues with convolutions
        h : float
            h-th component index
        k : float
            k-th component index

        Returns
        -------
        1d- array complex128
            complex h,k-th Fourier component of the electron density
            in electrons/Angstrom**3
            calculate the absolute value to get the electron density

        """
        if len(self.coherentDomainOccupancy) == 0:
            return np.zeros_like(z, dtype=np.complex128)

        basis, formf, names = self.build_selected_basis()

        hkl = (self.refHKLTransform @ np.array([h, k, 0.0])).flatten()
        Qpara2 = np.sum(np.dot(self.B_mat, hkl) ** 2)
        a, alpha, _, _ = self.getLatticeParameters()
        # uc_area = a[0]*a[1]*np.sin(alpha[2])
        # dispersion = self.f[i][10] + self.f[i][11] + 1j*self.f[i][12]
        zstep = np.diff(z)
        zstep_mean = np.mean(zstep)
        if not np.allclose(zstep, zstep_mean):
            warnings.warn(
                "zDensity: z stepsize is not equal in given z array."
                "This will result in numerical errors in electron density calculation!"
            )

        # Special electron-density models are Python callbacks followed by a
        # SciPy convolution, so they deliberately retain the reference path.
        # The native kernel implements the standard atomic density expression.
        if CTR_ACCEL_BACKEND == "cpp" and not any(
            name in UnitCell.special_eDensity for name in names
        ):
            return _CTRcalc_cpp.unitcell_zdensity_g(
                np.ascontiguousarray(z, dtype=np.float64),
                h,
                k,
                Qpara2,
                self._a[2],
                basis,
                formf,
                self.R_mat,
                self.R_mat_inv,
                np.asarray(self.coherentDomainMatrix),
                np.asarray(self.coherentDomainOccupancy),
                self.uc_area,
            )

        rho = np.zeros_like(z, dtype=np.complex128)
        rho_i = np.empty_like(z, dtype=np.complex128)

        domainmatrix = [
            self.R_mat_inv @ mat[:, :-1] @ self.R_mat
            for mat in self.coherentDomainMatrix
        ]

        for i, name in zip(range(len(basis)), names):
            deltaZ2i = basis[i][5] / (8 * (np.pi) ** 2)
            deltaPara2i = basis[i][4] / (8 * (np.pi) ** 2)
            for mat, weight, eff_mat in zip(
                self.coherentDomainMatrix, self.coherentDomainOccupancy, domainmatrix
            ):
                xyz_rel = eff_mat @ basis[i][1:4] + mat[:, -1]
                z_i = xyz_rel[2] * self._a[2]
                y_i_frac = xyz_rel[1]
                x_i_frac = xyz_rel[0]
                if name in UnitCell.special_eDensity:
                    rho_i[:] = (formf[i][11] + 1j * formf[i][12]) / (
                        np.sqrt(2 * np.pi * deltaZ2i)
                    )
                    rho_i *= np.exp(
                        -0.5 * (deltaPara2i * Qpara2 + ((z - z_i) ** 2) / deltaZ2i)
                    )
                    rho_i += gaussian_filter1d(
                        UnitCell.special_eDensity[name](z - z_i)
                        * np.exp(-0.5 * (deltaPara2i * Qpara2)),
                        np.sqrt(deltaZ2i) / zstep_mean,
                    )
                else:
                    rho_i[:] = (formf[i][10] + formf[i][11] + 1j * formf[i][12]) / (
                        np.sqrt(2 * np.pi * deltaZ2i)
                    )
                    rho_i *= np.exp(
                        -0.5 * (deltaPara2i * Qpara2 + ((z - z_i) ** 2) / deltaZ2i)
                    )
                    for j in range(5):
                        exp_dpara = formf[i][j + 5] + 0.5 * deltaPara2i
                        exp_dz = formf[i][j + 5] + 0.5 * deltaZ2i
                        rho_i += (
                            formf[i][j] / (np.sqrt(4.0 * np.pi * exp_dz))
                        ) * np.exp(
                            -exp_dpara * Qpara2 - (((z - z_i) ** 2) / (4 * exp_dz))
                        )

                rho_i *= np.exp(-2j * np.pi * (h * x_i_frac + k * y_i_frac))
                rho += rho_i * basis[i][6] * weight

        return rho / self.uc_area

    def zDensity_G_asbulk(self, z, h, k, noUC=30):
        basis, formf, names = self.build_selected_basis()

        hkl = (self.refHKLTransform @ np.array([h, k, 0.0])).flatten()
        Qpara2 = np.sum(np.dot(self.B_mat, hkl) ** 2)
        a, alpha, _, _ = self.getLatticeParameters()
        # uc_area = a[0]*a[1]*np.sin(alpha[2])
        # dispersion = self.f[i][10] + self.f[i][11] + 1j*self.f[i][12]
        rho = np.zeros_like(z, dtype=np.complex128)
        rho_i = np.empty_like(z, dtype=np.complex128)
        for no in range(noUC):
            noA = no * self._a[2]
            for i in range(len(basis)):
                deltaZ2i = basis[i][5] / (8 * (np.pi) ** 2)
                deltaPara2i = basis[i][4] / (8 * (np.pi) ** 2)
                z_i = basis[i][3] * self._a[2]
                y_i_frac = basis[i][2] - no * self.stacking_translation[1]
                x_i_frac = basis[i][1] - no * self.stacking_translation[0]

                rho_i[:] = (formf[i][10] + formf[i][11] + 1j * formf[i][12]) / (
                    np.sqrt(2 * np.pi * deltaZ2i)
                )
                rho_i *= np.exp(
                    -0.5 * (deltaPara2i * Qpara2 + ((z - z_i + noA) ** 2) / deltaZ2i)
                )

                for j in range(5):
                    exp_dpara = formf[i][j + 5] + 0.5 * deltaPara2i
                    exp_dz = formf[i][j + 5] + 0.5 * deltaZ2i
                    rho_i += (formf[i][j] / (np.sqrt(4.0 * np.pi * exp_dz))) * np.exp(
                        -exp_dpara * Qpara2 - (((z - z_i + noA) ** 2) / (4 * exp_dz))
                    )

                rho_i *= np.exp(-2j * np.pi * (h * x_i_frac + k * y_i_frac))
                rho += rho_i * basis[i][6]

        return rho / self.uc_area

    def lookupScatteringFactors(self, E):
        if hasattr(self, "f"):
            if self.f.shape != (self.basis.shape[0], 13):
                self.f = np.empty((self.basis.shape[0], 13), dtype=np.float64)
        else:
            self.f = np.empty((self.basis.shape[0], 13), dtype=np.float64)

        species_indices = OrderedDict()
        for index, name in enumerate(self.names):
            species_indices.setdefault(name, []).append(index)

        for name, indices in species_indices.items():
            if name in UnitCell.special_formfactors:
                row = np.zeros(13, dtype=np.float64)
                row[11:] = UnitCell.special_formfactors[name][1](E)
            else:
                row = np.empty(13, dtype=np.float64)
                row[:11] = readWaasmaier(name)
                row[11:] = readDispersion(name, E)
            self.f[indices] = row
        self._formfactor_state = self._formfactor_state_token()
        return

    def plot3d(
        self,
        ucx=1,
        ucy=1,
        ucz=1,
        dwon=False,
        occuon=False,
        figure=None,
        translate=np.array([0.0, 0.0, 0.0]),
        domain=0,
        backend="auto",
        radius_scale=1.0,
        **keyargs,
    ):
        """Plot atoms as covalent-radius spheres in a 3D viewer.

        Coordinates and radii passed to either backend are in Angstrom.
        Reusing the returned figure adds atoms to the existing scene. In a
        notebook, an already displayed py3Dmol view is updated in place.
        Assign the result or terminate an incremental call with a semicolon to
        prevent Jupyter from also rendering the returned view as a new output.
        The ``resolution`` keyword controls Mayavi spheres only; py3Dmol uses
        its native sphere rendering.

        :param int ucx: Number of cells along the first lattice direction.
        :param int ucy: Number of cells along the second lattice direction.
        :param int ucz: Number of cells along the third lattice direction.
        :param bool dwon:
            Sample atom positions using the stored Debye-Waller disorder.
        :param bool occuon:
            Randomly omit atoms according to their occupancies.
        :param figure:
            Existing Mayavi figure or py3Dmol view to extend.
        :param numpy.ndarray translate:
            Fractional translation vector or coherent-domain transform.
        :param int domain: Index of the coherent-domain matrix.
        :param str backend:
            ``"auto"``, ``"mayavi"``, or ``"py3dmol"``. Automatic selection
            prefers py3Dmol in an IPython kernel and Mayavi otherwise.
        :param float radius_scale:
            Positive dimensionless multiplier applied to covalent radii.
        :returns: The selected backend's figure or view.
        :raises ValueError: If ``radius_scale`` is not positive and finite.
        """
        try:
            radius_scale = float(radius_scale)
        except (TypeError, ValueError) as error:
            raise ValueError("radius_scale must be positive and finite.") from error
        if not np.isfinite(radius_scale) or radius_scale <= 0:
            raise ValueError("radius_scale must be positive and finite.")

        backend, figure, mlab = _prepare_plot3d_figure(backend, figure)
        if keyargs.get("useSelected", True):
            basis, _formf, names = self.build_selected_basis()
        else:
            basis, _formf, names = self.basis, self.f, self.names
        if ucx == 0 or ucy == 0 or ucz == 0:
            raise ValueError(
                "One of ucx,ucy or ucz is zero. Must plot at least one unit cell."
            )

        def color_generator(name):
            return special_elementcolors.get(
                name, tuple(rgb_array[atomic_number(name) - 1])
            )

        elcolors = keyargs.get("color")
        if elcolors is None:
            elcolors = [color_generator(name) for name in names]
        elif isinstance(elcolors, tuple):
            elcolors = [elcolors for params in basis]

        resolution = keyargs.get("resolution")
        if resolution is None:
            resolution = 25

        mat = self.coherentDomainMatrix[domain]
        domainmatrix = self.R_mat_inv @ mat[:, :-1] @ self.R_mat
        for i, params in enumerate(basis):
            covalent_radius = float(
                cov_radii_array[atomic_number(names[i]) - 1][2]
            )
            sphere_radius = covalent_radius * radius_scale
            # elcolor_c = keyargs.get('color')
            # if elcolor_c is None:
            #    elcolor_c = elements.rgb(int(params[0]))
            if occuon:
                occup = params[6]
            else:
                occup = 1
            x, y, z = params[1:4]
            positions = np.empty((np.abs(ucx * ucy * ucz), 3))
            iDW, oDW = DWtoDisorder(params[4:6])
            signx = np.sign(ucx)
            signy = np.sign(ucy)
            signz = np.sign(ucz)
            no = 0
            for xno in range(1, abs(ucx) + 1):
                for yno in range(1, abs(ucy) + 1):
                    for zno in range(1, abs(ucz) + 1):
                        if len(translate.shape) > 1:
                            x_t, y_t, z_t = (
                                np.array([x, y, z]) + translate[:, -1].flatten()
                            )
                            positions[no] = np.array(
                                [
                                    x_t + signx * (xno - 1),
                                    y_t + signy * (yno - 1),
                                    z_t + signz * (zno - 1),
                                ]
                            )
                        else:
                            positions[no] = (
                                np.array(
                                    [
                                        x + signx * (xno - 1),
                                        y + signy * (yno - 1),
                                        z + signz * (zno - 1),
                                    ]
                                )
                                + translate
                            )
                        if random.random() > occup:
                            positions[no] = np.nan
                        positions[no, :2] += (signz * (zno - 1)
                            * np.asarray(self.stacking_translation[:2]))
                        no += 1
            position_cart = self.R_mat @ (
                domainmatrix @ positions.T + np.atleast_2d(mat[:, -1]).T
            )
            # position_cart = self.RealspaceMatrix @ positions.T
            if len(translate.shape) > 1:
                position_cart = np.asarray(translate[:, :-1] @ position_cart)

            sigmas = np.empty_like(position_cart)
            sigmas[:2] = iDW
            sigmas[2] = oDW

            if dwon:
                position_cart = np.random.default_rng().normal(position_cart, sigmas)
            if backend == "mayavi":
                mlab.points3d(
                    *position_cart,
                    scale_factor=2 * sphere_radius,
                    color=elcolors[i],
                    resolution=resolution,
                    figure=figure,
                )
            else:
                valid = np.all(np.isfinite(position_cart), axis=0)
                positions_valid = position_cart[:, valid].T
                if positions_valid.size == 0:
                    continue
                symbol = cov_radii_array[atomic_number(names[i]) - 1][1]
                xyz_lines = [
                    str(len(positions_valid)),
                    f"orGUI UnitCell {self.name}",
                ]
                xyz_lines.extend(
                    f"{symbol} {position[0]:.16g} {position[1]:.16g} "
                    f"{position[2]:.16g}"
                    for position in positions_valid
                )
                figure.addModel("\n".join(xyz_lines) + "\n", "xyz")
                figure.getModel().setStyle(
                    {},
                    {
                        "sphere": {
                            "color": _rgb_to_hex(elcolors[i]),
                            "radius": sphere_radius,
                        }
                    },
                )

        atomlist = keyargs.get("atomlist")
        if atomlist is not None:
            atomlist.append(self.pos_cart_all(ucx, ucy, ucz, translate))

        if backend == "py3dmol" and not keyargs.get("_defer_update", False):
            figure.zoomTo()
            if getattr(figure, "uniqueid", None) is not None:
                figure.update()

        return figure

    def pos_cart_all(
        self, ucx=1, ucy=1, ucz=1, translate=np.array([0.0, 0.0, 0.0]), domain=0
    ):
        dt = np.dtype(
            [("name", "U6"), ("x", np.float64), ("y", np.float64), ("z", np.float64)]
        )
        xyz_array = np.empty(np.abs(ucx * ucy * ucz) * len(self.names), dtype=dt)
        position_cart = []
        names = []
        mat = self.coherentDomainMatrix[domain]
        domainmatrix = self.R_mat_inv @ mat[:, :-1] @ self.R_mat

        for i, params in enumerate(self.basis):
            x, y, z = params[1:4]
            positions = np.empty((np.abs(ucx * ucy * ucz), 3))
            signx = np.sign(ucx)
            signy = np.sign(ucy)
            signz = np.sign(ucz)
            no = 0
            for xno in range(1, abs(ucx) + 1):
                for yno in range(1, abs(ucy) + 1):
                    for zno in range(1, abs(ucz) + 1):
                        if len(translate.shape) > 1:
                            x_t, y_t, z_t = (
                                np.array([x, y, z]) + translate[:, -1].flatten()
                            )
                            positions[no] = np.array(
                                [
                                    x_t + signx * (xno - 1),
                                    y_t + signy * (yno - 1),
                                    z_t + signz * (zno - 1),
                                ]
                            )
                        else:
                            positions[no] = (
                                np.array(
                                    [
                                        x + signx * (xno - 1),
                                        y + signy * (yno - 1),
                                        z + signz * (zno - 1),
                                    ]
                                )
                                + translate
                            )
                        positions[no, :2] += (signz * (zno - 1)
                            * np.asarray(self.stacking_translation[:2]))
                        no += 1
            positions_c = self.R_mat @ (
                domainmatrix @ positions.T + np.atleast_2d(mat[:, -1]).T
            )

            if len(translate.shape) > 1:
                positions_c = np.asarray(translate[:, :-1] @ positions_c)
            position_cart.append(positions_c)
            names.append([self.names[i] for k in range(no)])

        positions_all = np.concatenate(position_cart, axis=1)
        xyz_array["x"] = positions_all[0]
        xyz_array["y"] = positions_all[1]
        xyz_array["z"] = positions_all[2]
        xyz_array["name"] = np.concatenate(names)
        return xyz_array

    def pos_cart(self, atomNo, domain=0):
        mat = self.coherentDomainMatrix[domain]
        domainmatrix = self.R_mat_inv @ mat[:, :-1] @ self.R_mat
        xyz_rel = domainmatrix @ self.basis[atomNo][1:4] + mat[:, -1]
        return self.R_mat @ xyz_rel

    def pos_cart_error(self, atomNo, domain=0):
        xyz = self.pos_cart(atomNo, domain)
        realMatrix = self.RealspaceMatrix**2
        error_zeros = np.nan_to_num(self.errors, 0)
        xyz_error = np.sqrt(realMatrix @ (error_zeros[atomNo][1:4] ** 2).T)
        return xyz, xyz_error

    def distanceVectorAtom(self, atomNo1, atomNo2, domain=0):
        return self.pos_cart(atomNo1, domain) - self.pos_cart(atomNo2, domain)

    def bondingLength(self, xyz_atom, domain=0):
        pos_atom_cart = self.RealspaceMatrix @ xyz_atom.T
        blength = np.empty(self.basis.shape[0], dtype=np.float64)
        for i, params in enumerate(self.basis):
            # occup = params[6]
            xyz = params[1:4]
            pos_cart = self.RealspaceMatrix @ xyz
            # iDW, oDW = DWtoDisorder(params[4:6])
            blength[i] = LA.norm(pos_atom_cart - pos_cart)
        return blength

    def disorder_error(self, atomNo):
        dr = np.sqrt(self.basis[atomNo][4] / (8 * np.pi**2))
        dz = np.sqrt(self.basis[atomNo][5] / (8 * np.pi**2))
        errdr = 0.5 * dr * (self.errors[atomNo][4] / self.basis[atomNo][4])
        errdz = 0.5 * dz * (self.errors[atomNo][5] / self.basis[atomNo][5])
        return dr, dz, errdr, errdz

    def __repr__(self):
        repr_super = super().__repr__()
        return f"{repr_super}\n{len(self.names):d} atoms in unit cell"

    def atomToStr(self, no, showErrors=True):
        """Format the atom row with round-trip precision and legible column spacing."""
        values = self.basis[no][1:]
        digits = (5, 5, 5, 4, 4, 4, 0)
        widths = self._atom_column_widths
        if self.errors is not None and showErrors:
            widths = self._atom_error_column_widths
            fields = [
                f"({_model_number(v, n)} +- {_model_number(e, n)})"
                for v, e, n in zip(values, self.errors[no][1:], digits)
            ]
        else:
            fields = [_model_number(v, n) for v, n in zip(values, digits)]
        return self.names[no].ljust(widths[0]) + "".join(
            field.rjust(max(width, len(field) + 1))
            for field, width in zip(fields, widths[1:])
        )

    def _parameter_header(self, showErrors=True):
        widths = (
            self._atom_error_column_widths
            if self.errors is not None and showErrors
            else self._atom_column_widths
        )
        return "".join(
            f"{name:<{width}}" if index == 0 else f"{name:>{width}}"
            for index, (name, width) in enumerate(
                zip(self._atom_column_names, widths)
            )
        ).rstrip()

    def domainsToStr(self):
        s = self._inc_rows_to_text()
        for mat, occu in zip(self.coherentDomainMatrix, self.coherentDomainOccupancy):
            matT = np.vstack((mat[:, :-1], mat[:, -1]))
            if self.stacking_translation != (0.0, 0.0, 1.0) or any(
                float(f"{v:.5f}") != v for v in (*matT.flat, occu)
            ):
                values = " ".join(format(value, ".17g") for value in matT.flat)
                s += f"Coherent {occu:.17g} {values}\n"
                continue
            s += (
                (f"Coherent {occu:.5f}   ")
                + np.array2string(
                    np.array(matT).flatten(),
                    formatter={"float_kind": lambda x: f"{x:.5f}"},
                    max_line_width=100000,
                )[1:-1]
                + "\n"
            )
        return s

    def latticeRODStr(self):
        a, alpha, _, _ = self.getLatticeParameters()
        return " ".join(_model_number(v, 4) for v in (*a, *np.rad2deg(alpha)))

    def parameterStr(self, showErrors=True):
        """Return atom and layer parameters as plain text.

        :param bool showErrors:
            Include propagated fit errors when available.
        :returns:
            Serialized unit-cell parameter block.
        :rtype: str
        """
        st = ""
        for i in range(len(self.names)):
            st += str(i).zfill(2) + "  " + self.atomToStr(i, showErrors) + "\n"
        layer_positions = ", ".join(f"{p} = {self.layerpos[p]}" for p in self.layerpos)
        st += f"layerpos: {layer_positions}\n"
        st += f"layer_behaviour: {self.layer_behaviour}\n"
        if self.stacking_translation != (0.0, 0.0, 1.0):
            st += "stacking_translation: " + " ".join(
                format(value, ".17g") for value in self.stacking_translation
            ) + "\n"
        if self._explicit_layer_cycle is not None:
            st += "layer_cycle: {}\n".format(
                ", ".join(str(layer) for layer in self._explicit_layer_cycle)
            )
        if self.symmetry_metadata is not None:
            from .CTRsymmetry import symmetry_metadata_to_lines

            st += "\n".join(symmetry_metadata_to_lines(self.symmetry_metadata)) + "\n"
        return st

    def parameterStrRod(self):
        if self.stacking_translation != (0.0, 0.0, 1.0):
            raise ValueError(
                "ROD export cannot preserve lateral stacking translations."
            )
        st = ""
        for i in range(len(self.names)):
            st += self.atomToStr(i, False) + "\n"
        return st

    def __str__(self):
        st = repr(self) + "\n"
        st += "id  " + self._parameter_header() + "\n"
        return st + self.parameterStr()

    def writeSURfile(self, filename):
        st = self.toRODStr()
        with open(filename, "w") as f:
            f.write(st)

    def toRODStr(self):
        if self.incoherentDomainId:
            raise ValueError("ROD text cannot represent incoherent unit-cell domains")
        return (
            "return\n"
            + self.domainsToStr()
            + self.latticeRODStr()
            + "\n"
            + self.parameterStrRod()
        )

    def toStr(self, showErrors=True):
        """Serialize the unit cell as plain text.

        :param bool showErrors:
            Include propagated fit errors when available.
        :returns:
            Plain-text unit-cell representation.
        :rtype: str
        """
        return (
            "return\n"
            + self.domainsToStr()
            + self.latticeRODStr()
            + "\n"
            + self._parameter_header(showErrors)
            + "\n"
            + f"crystallinity: {self.crystallinity:.17g}\n"
            + "".join(f"layer_crystallinity: {k:.17g} {v:.17g}\n"
                      for k, v in self.layer_crystallinity.items())
            + ("crystallinity_layers: "
               + " ".join(f"{v:.17g}" for v in self._crystallinity_labels())
               + "\n" if hasattr(self, "_crystallinity_atom_layers") else "")
            + "".join(
                f"optical_plane: {key:.17g} {origin:.17g} {width:.17g}\n"
                for key, (origin, width) in getattr(
                    self, "_optical_plane_geometry", {}).items())
            + ("// Sublattices " + json.dumps({
                name: part.indices.tolist() for name, part in self._sublattices.items()
            }) + "\n" if getattr(self, '_sublattices', None) else "")
            + self.parameterStr(showErrors=showErrors)
        )

    def toXYZfile(
        self, xyzfile, ucx=1, ucy=1, ucz=1, translate=np.array([0.0, 0.0, 0.0])
    ):
        xyz_array = self.pos_cart_all(ucx, ucy, ucz, translate)
        with open(xyzfile, "w") as f:
            noatoms = len(xyz_array)
            f.write(f"{noatoms}\n")
            f.write(f"{self.latticeRODStr()}\n")
            np.savetxt(f, xyz_array, fmt=["%s", "%.6f", "%.6f", "%.6f"])

    @staticmethod
    def fromFile(filename):
        f, ext = os.path.splitext(filename)
        if ext == "":
            files = glob.glob(filename + ".*")
            if files:
                extensions = [os.path.splitext(fi)[1] for fi in files]
                for fext in extensions:
                    if fext in [".sur", ".bul"]:
                        ext = os.path.splitext(filename)[1]
                        break
                else:
                    if len(extensions) == 1:
                        ext = extensions[0]
                    else:
                        ext = extensions
            else:
                if os.path.isfile(filename):
                    raise OSError(f"File {filename} has no file extension.")
                else:
                    raise FileNotFoundError(
                        errno.ENOENT, os.strerror(errno.ENOENT), filename
                    )
        elif ext not in [".sur", ".bul"]:
            if not os.path.isfile(filename):
                raise FileNotFoundError(
                    errno.ENOENT, os.strerror(errno.ENOENT), filename
                )

        if ext == ".sur":
            return UnitCell.fromSURfile(f + ".sur")
        elif ext == ".bul":
            return UnitCell.fromBULfile(f + ".bul")
        else:
            try:
                import ase.io
            except ImportError:
                raise OSError(
                    f"File {filename} has no known file extension. Try to install ASE for more supported file types."  # noqa: E501
                )
            if isinstance(ext, list):
                for e in ext:
                    try:
                        atoms = ase.io.read(f + e)
                        break
                    except Exception:
                        pass
                else:
                    raise OSError(f"Cannot read file {filename}.")
            else:
                atoms = ase.io.read(f + ext)
            if not atoms.cell:
                raise OSError(
                    f"File {filename} contains no valid crystal lattice parameters"
                )
            uc = UnitCell(atoms.cell.lengths(), atoms.cell.angles())
            coord = np.mod(atoms.get_scaled_positions(), 1.0)
            symb = atoms.get_chemical_symbols()
            if ext.lower() == ".cif":
                order = sorted(
                    range(len(symb)),
                    key=lambda index: (
                        coord[index, 2],
                        coord[index, 1],
                        coord[index, 0],
                        symb[index],
                    ),
                )
                uc._allow_layer_order_normalization = True
            else:
                order = range(len(symb))
            for index in order:
                uc.addAtom(symb[index], coord[index], 0.0, 0.0, 1.0)
            return uc

    @classmethod
    def fromSURfile(cls, surfile):
        with open(surfile) as f:
            # next(f) # return line
            line = next_skip_comment(f).split()
            domainoccu = []
            domainmatrix = []
            while line[0] == "Coherent":
                domainoccu.append(float(line[1]))
                mat = np.array(line[2:], dtype=np.float64)
                if mat.size > 10:
                    domainmatrix.append(
                        np.ascontiguousarray(
                            np.vstack(
                                (mat[:-3].reshape((3, 3)).T, mat[-3:].T)
                            ).T.astype(np.float64)
                        )
                    )
                else:
                    domainmatrix.append(
                        np.ascontiguousarray(
                            np.vstack(
                                (mat.reshape((3, 3)).T, np.array([0, 0, 0]))
                            ).T.astype(np.float64)
                        )
                    )
                line = next_skip_comment(f).split()
            if not domainoccu:
                domainoccu.append(1.0)
                domainmatrix.append(
                    np.ascontiguousarray(
                        np.vstack((np.identity(3), np.array([0, 0, 0]))).T.astype(
                            np.float64
                        )
                    )
                )
            latticeparams = np.array(line, dtype=np.float64)
            names = []
            basis = []
            for l in f:  # noqa: E741
                line = l.split()
                if line:
                    names.append(line[0])
                    basis.append(
                        np.concatenate(
                            (
                                [atomic_number(line[0])],
                                np.array(line[1:], dtype=np.float64),
                            )
                        )
                    )
        uc = cls(latticeparams[:3], latticeparams[3:])
        uc.coherentDomainMatrix = domainmatrix
        uc.coherentDomainOccupancy = domainoccu
        if len(basis) >= 2:
            basis = np.vstack(basis)
            if basis.shape[1] == 7:
                basis = np.insert(basis, basis.shape[1], 0, axis=1)  # layer number
            elif basis.shape[1] == 8:
                pass  # all good, layer parameter provided
            else:
                raise ValueError(
                    f"wrong number of atomic parameters. read basis is: {basis}"
                )
            uc.basis = basis
            uc.basis_0 = np.copy(uc.basis)
            uc.names = names
            uc.dw_increase_constraint = np.ones(uc.basis.shape[0], dtype=np.bool_)
            uc._test_special_formfactors()
            return uc

        elif len(basis) == 1:
            if basis[0].size == 7:
                basis[0] = np.concatenate((basis[0], [0]))
            elif basis.shape[1] == 8:
                pass  # all good, layer parameter provided
            else:
                raise ValueError(
                    f"wrong number of atomic parameters. read basis is: {basis}"
                )
            uc.basis = np.array([basis])
            uc.dw_increase_constraint = np.ones(basis.shape[0], dtype=np.bool_)
            uc.names = names
            uc.basis_0 = np.copy(uc.basis)
            uc._test_special_formfactors()
            return uc
        else:
            return uc  # no atoms

    @classmethod
    def fromStr(cls, string, *, crystal=None):
        """Read a native cell including optional named atomic selections."""
        records = [line[len('// Sublattices '):] for line in string.splitlines()
                   if line.startswith('// Sublattices ')]
        if len(records) > 1:
            raise ValueError('Duplicate sublattice metadata')
        cell = cls._fromStr(string, crystal=crystal)
        if records:
            cell.define_sublattices(json.loads(records[0]))
        return cell

    @classmethod
    def _fromStr(cls, string, *, crystal=None):
        """Read a unit cell and allocate unlabelled IDs on the destination crystal."""
        string, rows = _local_domain_rows(string, crystal)
        return _attach_local_rows(cls._from_coherent_str(string), rows)

    @classmethod
    def _from_coherent_str(cls, string):
        xprfile = False
        with util.StringIO(string) as f:
            line = next_skip_comment(f).split()
            domainoccu = []
            domainmatrix = []
            while line[0] == "Coherent":
                domainoccu.append(float(line[1]))
                mat = np.array(line[2:], dtype=np.float64)
                if mat.size > 10:
                    domainmatrix.append(
                        np.ascontiguousarray(
                            np.vstack(
                                (mat[:-3].reshape((3, 3)).T, mat[-3:].T)
                            ).T.astype(np.float64)
                        )
                    )
                else:
                    domainmatrix.append(
                        np.ascontiguousarray(
                            np.vstack(
                                (mat.reshape((3, 3)).T, np.array([0, 0, 0]))
                            ).T.astype(np.float64)
                        )
                    )
                line = next_skip_comment(f).split()
            if not domainoccu:
                domainoccu.append(1.0)
                domainmatrix.append(
                    np.ascontiguousarray(
                        np.vstack((np.identity(3), np.array([0, 0, 0]))).T.astype(
                            np.float64
                        )
                    )
                )
            latticeparams = np.array(line, dtype=np.float64)
            names = []
            basis = []
            errors = []
            indices = []
            statistics = dict()
            layerpos = dict()
            layer_behaviour = "ignore"
            layer_cycle = None
            stacking_translation = (0, 0, 1)
            crystallinity = 1.0
            layer_crystallinity = {}
            crystallinity_labels = None
            optical_planes = {}
            symmetry_lines = []
            reading_symmetry = False
            for l in f:  # noqa: E741
                line = l.rsplit("//")[0]
                stripped = line.strip()
                if stripped.startswith("optical_plane:"):
                    key, origin, width = map(float, stripped.split(":", 1)[1].split())
                    if (not np.all(np.isfinite([key, origin, width]))
                            or width <= 0 or key in optical_planes):
                        raise ValueError("Invalid optical-plane geometry.")
                    optical_planes[key] = (origin, width)
                    continue
                if stripped.startswith("layer_crystallinity:"):
                    key, value = map(float, stripped.split(":", 1)[1].split())
                    layer_crystallinity[key] = value
                    continue
                if stripped.startswith("crystallinity_layers:"):
                    crystallinity_labels = np.array(
                        [float(v) for v in stripped.split(":", 1)[1].split()]
                    )
                    continue
                if stripped.startswith("crystallinity:"):
                    crystallinity = float(stripped.split(":", 1)[1])
                    continue
                if stripped.startswith("stacking_translation:"):
                    stacking_translation = tuple(
                        float(value) for value in stripped.split(":", 1)[1].split()
                    )
                    continue
                if reading_symmetry or stripped.startswith(
                    (
                        "spacegroup:",
                        "parent_a:",
                        "parent_alpha:",
                        "surface_transform:",
                        "surface_origin:",
                        "wyckoff_sites:",
                        "wyckoff_atoms:",
                        "wyckoff_couplings:",
                    )
                ):
                    reading_symmetry = True
                    if stripped:
                        symmetry_lines.append(stripped)
                    continue
                if line.startswith("layerpos:"):
                    if "=" in line:
                        try:
                            splitted = [
                                n.split(",")
                                for n in line[len("layerpos:") :].split("=")
                            ]
                            splitted = [
                                item for sublist in splitted for item in sublist
                            ]
                            for i in range(0, len(splitted), 2):
                                layerpos[float(splitted[i].strip())] = float(
                                    splitted[i + 1]
                                )
                        except Exception:
                            print(f"Cannot read layerpos string: {l}")
                    continue
                if line.startswith("layerbehaviour:"):
                    layer_behaviour = line[len("layerbehaviour:") :].strip()
                    continue
                if line.startswith("layer_behaviour:"):
                    layer_behaviour = line[len("layer_behaviour:") :].strip()
                    continue
                if line.startswith("layer_cycle:"):
                    layer_cycle = tuple(
                        float(value) for value in line.split(":", 1)[1].split(",")
                    )
                    continue

                try:
                    if line.strip():
                        if (
                            "Name" in line or "=" in line
                        ):  # parameter or statistics line
                            if "=" in line:
                                try:
                                    splitted = [n.split(",") for n in line.split("=")]
                                    splitted = [
                                        item for sublist in splitted for item in sublist
                                    ]
                                    for i in range(0, len(splitted), 2):
                                        statistics[splitted[i].strip()] = float(
                                            splitted[i + 1]
                                        )
                                except Exception:
                                    print(f"Cannot read statistics string: {l}")
                            continue
                        if "+-" in line:
                            line_sp = line.split()
                            xprfile = True
                            indices.append(int(line_sp[0]))
                            names.append(line_sp[1])
                            params = re.findall(r"\(([^)]+)", line)
                            params_array = np.array(
                                [
                                    np.array(p.split("+-"), dtype=np.float64)
                                    for p in params
                                ]
                            ).T
                            basis.append(
                                np.concatenate(([int(line_sp[0])], params_array[0]))
                            )
                            errors.append(
                                np.concatenate(([int(line_sp[0])], params_array[1]))
                            )
                        else:
                            line_sp = line.split()
                            if line_sp[0].isnumeric():
                                names.append(line_sp[1])
                                basis.append(
                                    np.concatenate(
                                        (
                                            [int(line_sp[0])],
                                            np.array(line_sp[2:], dtype=np.float64),
                                        )
                                    )
                                )
                                indices.append(int(line_sp[0]))
                            else:
                                names.append(line_sp[0])
                                indices.append(np.nan)
                                basis.append(
                                    np.concatenate(
                                        (
                                            [np.nan],
                                            np.array(line_sp[1:], dtype=np.float64),
                                        )
                                    )
                                )

                except Exception as e:
                    raise OSError(
                        f'Cannot read line "{line}" describing atom parameters of UnitCell'  # noqa: E501
                    ) from e
            basis_save = np.vstack(basis).astype(np.float64)
            basis = np.empty_like(basis_save)

            indices = np.array(indices)
            names_save = np.array(names)
            names = np.copy(names_save)

            mask_read = ~np.isnan(indices)  # atoms with explicitly given index
            indices = indices.astype(np.intp)  # convert to int to allow indexing.
            indices_explicit = indices[
                mask_read
            ]  # only the entries, where an index is given

            mask_write = np.zeros_like(mask_read, dtype=np.bool_)
            mask_write[indices_explicit] = (
                True  # mask where to store the atoms (if array is sorted!)
            )
            sortidx = np.argsort(
                indices_explicit
            )  # get order of atoms with explicit indices

            if indices_explicit.size != np.unique(indices_explicit).size:
                raise ValueError(
                    "Atom indices are not unique. This may be caused by assigning two atoms the same index."  # noqa: E501
                )

            basis[mask_write] = basis_save[mask_read][
                sortidx
            ]  # store atoms with explicit index
            names[mask_write] = names_save[mask_read][sortidx]

            basis[~mask_write] = basis_save[
                ~mask_read
            ]  # all other just retain the order of the file
            names[~mask_write] = names_save[~mask_read]

            names = list(names)

            if xprfile:
                errors_save = np.vstack(errors).astype(np.float64)
                errors = np.copy(errors_save)
                errors[mask_write] = errors_save[mask_read][sortidx]
                errors[~mask_write] = errors_save[~mask_read]

        uc = cls(latticeparams[:3], latticeparams[3:])
        uc.coherentDomainMatrix = domainmatrix
        uc.coherentDomainOccupancy = domainoccu
        uc.statistics = statistics
        uc.layerpos = layerpos
        uc.layer_behaviour = layer_behaviour
        uc._explicit_layer_cycle = layer_cycle
        uc.stacking_translation = stacking_translation
        if optical_planes:
            uc._optical_plane_geometry = optical_planes
        uc.crystallinity = crystallinity
        # uc.dw_increase_constraint = np.ones(uc.basis.shape[0],dtype=np.bool_)
        if len(basis) >= 2:
            basis = np.vstack(basis)
            if basis.shape[1] == 7:
                basis = np.insert(basis, basis.shape[1], 0, axis=1)  # layer number
                if xprfile:
                    errors = np.insert(errors, errors.shape[1], np.nan, axis=1)
            elif basis.shape[1] == 8:
                pass  # all good, layer parameter provided
            else:
                raise ValueError(
                    f"wrong number of atomic parameters. read basis is: {basis}"
                )
            if xprfile:
                uc.errors = errors
            uc.names = names
            uc.basis = basis
            uc.basis_0 = np.copy(uc.basis)
            uc.dw_increase_constraint = np.ones(uc.basis.shape[0], dtype=np.bool_)
            uc._test_special_formfactors()
            if crystallinity_labels is not None:
                if (crystallinity_labels.shape != (len(uc.basis),)
                        or not np.all(np.isfinite(crystallinity_labels))):
                    raise ValueError("Invalid crystallinity layer labels.")
                uc._crystallinity_atom_layers = crystallinity_labels
            uc._restore_optical_planes()
            for layer, value in layer_crystallinity.items():
                uc.setLayerCrystallinity(layer, value)
            if symmetry_lines:
                from .CTRsymmetry import symmetry_metadata_from_lines

                uc.symmetry_metadata = symmetry_metadata_from_lines(
                    symmetry_lines,
                    uc,
                )
            return uc
        elif len(basis) == 1:
            if (
                basis[0].size == 7
            ):  # basis is already ndarray with ndim=2 for some reason
                basis = np.insert(basis, basis.shape[1], 0, axis=1)
                if xprfile:
                    errors = np.insert(errors, errors.shape[1], np.nan, axis=1)
            elif basis.shape[1] == 8:
                pass  # all good, layer parameter provided
            else:
                raise ValueError(
                    f"wrong number of atomic parameters. read basis is: {basis}"
                )
            uc.basis = basis
            if xprfile:
                uc.errors = errors
            uc.names = names
            uc.basis_0 = np.copy(uc.basis)
            uc.dw_increase_constraint = np.ones(uc.basis.shape[0], dtype=np.bool_)
            uc._test_special_formfactors()
            if crystallinity_labels is not None:
                if (crystallinity_labels.shape != (len(uc.basis),)
                        or not np.all(np.isfinite(crystallinity_labels))):
                    raise ValueError("Invalid crystallinity layer labels.")
                uc._crystallinity_atom_layers = crystallinity_labels
            uc._restore_optical_planes()
            for layer, value in layer_crystallinity.items():
                uc.setLayerCrystallinity(layer, value)
            if symmetry_lines:
                from .CTRsymmetry import symmetry_metadata_from_lines

                uc.symmetry_metadata = symmetry_metadata_from_lines(
                    symmetry_lines,
                    uc,
                )
            return uc
        else:
            raise ValueError(
                f"wrong number of atomic parameters. read basis is: {basis}"
            )

    # ugly!!!! please redo this for faster file reads!
    @classmethod
    def fromBULfile(cls, bulfile, DW=0.0):
        with open(bulfile) as f:
            # next_skip_comment(f) # return line
            line = next_skip_comment(f).split()
            domainoccu = []
            domainmatrix = []
            while line[0] == "Coherent":
                domainoccu.append(float(line[1]))
                mat = np.matrix(line[2:], dtype=np.float64)
                if mat.size > 10:
                    domainmatrix.append(
                        np.ascontiguousarray(
                            np.vstack(
                                (mat[:-3].reshape((3, 3)).T, mat[-3:].T)
                            ).T.astype(np.float64)
                        )
                    )
                else:
                    domainmatrix.append(
                        np.ascontiguousarray(
                            np.vstack(
                                (mat.reshape((3, 3)).T, np.array([0, 0, 0]))
                            ).T.astype(np.float64)
                        )
                    )
                line = next_skip_comment(f).split()
            if not domainoccu:
                domainoccu.append(1.0)
                domainmatrix.append(
                    np.ascontiguousarray(
                        np.vstack((np.identity(3), np.array([0, 0, 0]))).T.astype(
                            np.float64
                        )
                    )
                )
            latticeparams = np.array(line, dtype=np.float64)
            # basis = np.loadtxt(f,converters={0 : lambda x :  atomic_number(x.decode("utf-8")) })  # noqa: E501
            # f.seek(basisstartline)
            names = []
            basis = []
            for l in f:  # noqa: E741
                line = l.split()
                if line:
                    names.append(line[0])
                    basis.append(
                        np.concatenate(
                            (
                                [atomic_number(line[0])],
                                np.array(line[1:], dtype=np.float64),
                            )
                        )
                    )
            basis = np.vstack(basis).astype(np.float64)
        uc = cls(latticeparams[:3], latticeparams[3:])
        uc.coherentDomainMatrix = domainmatrix
        uc.coherentDomainOccupancy = domainoccu
        if len(basis) >= 2:
            if basis.shape[1] < 7:
                for i, b in enumerate(basis):
                    uc.addAtom(names[i], b[1:4], DW, DW, 1)
                uc._test_special_formfactors()
                return uc
            elif basis.shape[1] == 7:
                basis = np.insert(basis, basis.shape[1], 0, axis=1)  # layer number
                uc.basis = basis
                uc.names = names
                uc.basis_0 = np.copy(uc.basis)
                uc.dw_increase_constraint = np.ones(uc.basis.shape[0], dtype=np.bool_)
                uc._test_special_formfactors()
                return uc
            elif basis.shape[1] == 8:
                uc.basis = basis
                uc.names = names
                uc.basis_0 = np.copy(uc.basis)
                uc.dw_increase_constraint = np.ones(uc.basis.shape[0], dtype=np.bool_)
                uc._test_special_formfactors()
                return uc
            else:
                raise ValueError(
                    f"wrong number of atomic parameters. read basis is: {basis}"
                )
        elif len(basis) == 1:
            if basis.shape[1] < 7:
                uc.addAtom(names[0], basis[0][1:4], DW, DW, 1)
                uc._test_special_formfactors()
                return uc
            elif basis.shape[1] == 7:
                basis = np.insert(basis, basis.shape[1], 0, axis=1)  # layer number
                uc.basis = basis
                uc.names = names
                uc.basis_0 = np.copy(uc.basis)
                uc.dw_increase_constraint = np.ones(uc.basis.shape[0], dtype=np.bool_)
                uc._test_special_formfactors()
                return uc
            elif basis.shape[1] == 8:
                uc.basis = basis
                uc.names = names
                uc.basis_0 = np.copy(uc.basis)
                uc.dw_increase_constraint = np.ones(uc.basis.shape[0], dtype=np.bool_)
                uc._test_special_formfactors()
                return uc
            else:
                raise ValueError(
                    f"wrong number of atomic parameters. read basis is: {basis}"
                )

        else:
            return uc
