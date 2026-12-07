"""Rebuild everything from data/raw/: harmonised maps, derived tables, catalog, figures, validation.

    python scripts/build.py            # needs only the files already in data/raw/
    python scripts/build.py --no-plots # skip figures (no matplotlib needed)
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def run(script: str) -> None:
    print(f"== {script}")
    subprocess.run([sys.executable, str(HERE / script)], check=True)


if __name__ == "__main__":
    run("build_maps.py")
    run("build_derived.py")
    run("build_catalog.py")
    if "--no-plots" not in sys.argv:
        run("plot_landscape.py")
    run("validate.py")
