"""Runtime safety guards shared by all PC-768 verification scripts.

Refuses optimized Python execution (``python3 -O`` / ``PYTHONOPTIMIZE>=1``)
so that assertion-based scientific and integrity checks can never be stripped.
"""

from __future__ import annotations

import os
import sys


def enforce_no_optimize() -> None:
    """Exit with status 2 if Python optimization is enabled."""
    opt_env = os.environ.get("PYTHONOPTIMIZE", "").strip()
    opt_flag = getattr(sys.flags, "optimize", 0)
    if (not __debug__) or (opt_flag > 0) or (opt_env not in ("", "0")):
        sys.stderr.write(
            "REFUSED: optimized Python execution (-O / PYTHONOPTIMIZE) is "
            "forbidden for PC-768 verification.\n"
        )
        raise SystemExit(2)


enforce_no_optimize()
