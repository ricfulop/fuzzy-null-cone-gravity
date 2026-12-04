"""Reproduce Track 21E (CONDITIONAL; no derived Gate 5 credit).

Environment (pinned): uv run --isolated --no-project --python 3.12 --with numpy==2.5.5 --with scipy==1.18.1
--with matplotlib --with pytest python -I -B reproduce.py [--full]
Thread caps: OMP/OPENBLAS/MKL 2, TORCH 4, VECLIB 1, ELAN_OFFLINE=1, PYTHONDONTWRITEBYTECODE=1.

Default (cheap, minutes): Lean compile and mutations, the summary, figures and handoff from the stored stage
outputs and cache, then the tests (which include a live DR2 emulator reproduction). No ledger entries are added.
--full (about 3 CPU core-hours, local CPU only): also the Monte Carlo stages in the frozen priority order
(central calibration and mode U, modes C and F, sensitivity) and the independent cross-check. Stages resume
from their JSON outputs; delete a stage's JSON (and its cache folder) to recompute it from the frozen seeds.
Inputs are read-only and sha256-pinned in emu21e.py (17F grids and fits) and crosscheck21e.py (DR2 BAO files).
"""
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAPS = {"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2", "TORCH_NUM_THREADS": "4",
        "VECLIB_MAXIMUM_THREADS": "1", "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1"}
CHEAP = [["lean_check.py"], ["summarize21e.py"], ["make_figures.py"], ["make_handoff.py"]]
FULL = [["power21e.py", "dr2"], ["power21e.py", "cells"], ["power21e.py", "joint"], ["power21e.py", "sens"],
        ["crosscheck21e.py"], ["lean_check.py"], ["summarize21e.py"], ["make_figures.py"], ["make_handoff.py"]]


def run(args):
    env = dict(os.environ, **CAPS)
    code = (f"import sys; sys.dont_write_bytecode = True; sys.path.insert(0, {str(HERE)!r}); "
            f"sys.argv = {args!r}; import runpy; runpy.run_path({str(HERE / args[0])!r}, run_name='__main__')")
    print(">>", " ".join(args), flush=True)
    subprocess.run([sys.executable, "-I", "-B", "-c", code], cwd=HERE, env=env, check=True)


def main():
    for step in (FULL if "--full" in sys.argv else CHEAP):
        run(step)
    env = dict(os.environ, **CAPS)
    subprocess.run([sys.executable, "-I", "-B", "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-v",
                    str(HERE / "test_21e.py")], cwd=HERE, env=env, check=True)


if __name__ == "__main__":
    main()
