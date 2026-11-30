"""Shared parsing of the ``ORGUI_ACCEL_BACKEND`` environment variable.

The ROI counters (:mod:`orgui.app._roi_sum_accel`) and the CTR structure
factors (:mod:`orgui.datautils.xrayutils.CTRuc`) choose their acceleration
backend from the same variable. Reading and validating it lives here so the
two cannot disagree on its spelling or on what a valid value is. Whether a
valid backend can actually be loaded is decided by each module.
"""

import os

ACCEL_BACKEND_ENV_VAR = "ORGUI_ACCEL_BACKEND"
ACCEL_BACKENDS = frozenset(("cpp", "numba", "numpy"))


def requested_accel_backend(environ=None):
    """Return the backend named by ``ORGUI_ACCEL_BACKEND``, or ``None``.

    The value is stripped and lower-cased.

    :param environ: Mapping to read instead of :data:`os.environ`.
    :returns: A member of :data:`ACCEL_BACKENDS`, or ``None`` when the variable
        is unset.
    :rtype: str or None
    :raises ValueError: If the variable names an unknown backend.
    """
    requested = (os.environ if environ is None else environ).get(
        ACCEL_BACKEND_ENV_VAR
    )
    if requested is None:
        return None
    backend = requested.strip().lower()
    if backend not in ACCEL_BACKENDS:
        raise ValueError(
            f"{ACCEL_BACKEND_ENV_VAR} must be 'cpp', 'numba', or 'numpy', "
            f"got {backend!r}"
        )
    return backend
