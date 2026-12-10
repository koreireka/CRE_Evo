"""Where things live in the checkout (so that nothing in the code contains an absolute path)."""
import os
from pathlib import Path

# `simulator/` is two levels above this file (use `pip install -e simulator` or run from the checkout). If the package was installed
# somewhere else (plain `pip install simulator/`), set CREEVO_ROOT to the root of the checkout (the folder that holds simulator/ and figures/).
_ROOT = os.environ.get("CREEVO_ROOT")
SIMULATOR_DIR = Path(_ROOT) / "simulator" if _ROOT else Path(__file__).resolve().parents[2]

SRC_DIR = SIMULATOR_DIR / "src"            # C code and Makefile
BUILD_DIR = SRC_DIR / "build"              # executables (ignored by git)
RUNS_DIR = SIMULATOR_DIR / "runs"          # raw simulation output (ignored by git)
START_DIR = SIMULATOR_DIR / "start"        # start sequences (ignored by git)
