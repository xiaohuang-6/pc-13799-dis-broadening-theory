"""Runtime guard refusing Python optimize flags (-O, -OO, PYTHONOPTIMIZE)."""
import os
import sys


def refuse_optimize() -> None:
    if (not __debug__) or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
        sys.stderr.write(
            "REFUSED: verification must not run with -O or PYTHONOPTIMIZE!=0\n"
        )
        sys.exit(2)


refuse_optimize()
