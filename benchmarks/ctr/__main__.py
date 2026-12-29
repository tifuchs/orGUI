"""Run the requested comparisons sequentially in a dedicated Python process."""

import os
import sys

# Set these before importing NumPy or any optional numerical backends.
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS",
            "OMP_NUM_THREADS", "NUMBA_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
            "NUMEXPR_NUM_THREADS", "ORGUI_CTR_THREADS"):
    os.environ[key] = "1"

from .runner import main  # noqa: E402

if __name__ == "__main__":
    # Redirected Windows output may otherwise fail on the table symbols.
    if not sys.stdout.isatty():
        sys.stdout.reconfigure(encoding="utf-8")
    main()
