"""Reproduce Track 16A.

  python3 reproduce.py            pure-Python stages (seconds): geometry handoff, spectrum handoff,
                                  figures, Lean check with live mutations
  python3 reproduce.py --singular also re-run the Singular certificates through uv (about 20 minutes):
                                  smoothness/Yukawa (both primes + QQ), nodes, genus-10 h0 table, sections

Environment: OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 ELAN_OFFLINE=1
PYTHONDONTWRITEBYTECODE=1.  Local CPU only.
"""
from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ENV = dict(os.environ, OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2",
           TORCH_NUM_THREADS="4", ELAN_OFFLINE="1", PYTHONDONTWRITEBYTECODE="1")
UV = ["uv", "run", "--isolated", "--no-project", "--with", "passagemath-singular", "python"]


def run(cmd):
    print("+", " ".join(cmd), flush=True)
    subprocess.run(cmd, cwd=str(HERE), env=ENV, check=True)


def main(singular):
    if singular:
        for p in ("data/smoothness_certificates.json", "data/curve_cohomology_genus10.json"):
            f = HERE / p
            if f.exists():
                f.unlink()
        run(UV + ["smoothness_check.py", "p32003", "p1000003", "QQ"])
        run(UV + ["curve_singularities.py"])
        run(UV + ["curve_cohomology.py", "GF32003", "GF1000003"])
        run(UV + ["curve_sections.py"])
    py = sys.executable
    run([py, "make_geometry_handoff.py"])
    run([py, "p39_spectrum.py"])
    run([py, "make_figures.py"])
    run([py, "lean_check.py"])


if __name__ == "__main__":
    main("--singular" in sys.argv[1:])
