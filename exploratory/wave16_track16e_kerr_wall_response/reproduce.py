"""Reproduce every Wave 16 Track 16E output from scratch, one heavy process at a time.

    python reproduce.py               # validation, wall checks, templates, scans, Lean, figures
    python reproduce.py --with-grid   # also recompute the exterior Teukolsky grids (slowest step)
    python reproduce.py --with-tests  # finish with the pytest suite

Order: [exterior_grid] -> validate_exterior -> run_wall_checks -> run_templates -> run_scans
-> lean_mutations -> make_figures [-> pytest].  Every step runs in this folder with the thread caps of
the wave contract; a step starts only when the 1-minute load average is at most 24.
Local CPU only: nothing here launches remote compute.
"""
from __future__ import annotations

import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ENV = dict(os.environ, OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2",
           TORCH_NUM_THREADS="4", ELAN_OFFLINE="1", PYTHONDONTWRITEBYTECODE="1")
MAX_LOAD = 24.0

STEPS = [
    ("validate_exterior", [sys.executable, "-W", "error", "validate_exterior.py"]),
    ("run_wall_checks", [sys.executable, "-W", "error", "run_wall_checks.py"]),
    ("run_templates", [sys.executable, "-W", "error", "run_templates.py"]),
    ("run_scans", [sys.executable, "-W", "error", "run_scans.py"]),
    ("lean_mutations", [sys.executable, "-W", "error", "lean_mutations.py"]),
    ("make_figures", [sys.executable, "-W", "error", "make_figures.py"]),
]


def wait_for_load():
    while os.getloadavg()[0] > MAX_LOAD:
        print(f"load {os.getloadavg()[0]:.1f} > {MAX_LOAD}: waiting", flush=True)
        time.sleep(30)


def run(name, cmd):
    wait_for_load()
    t0 = time.time()
    print(f"== {name}", flush=True)
    with open(os.path.join(HERE, "data", f"reproduce_{name}.log"), "w") as log:
        p = subprocess.run(cmd, cwd=HERE, env=ENV, stdout=log, stderr=subprocess.STDOUT)
    print(f"   {name}: exit {p.returncode}, {time.time() - t0:.0f} s", flush=True)
    if p.returncode != 0:
        raise SystemExit(f"{name} failed; see data/reproduce_{name}.log")


def main(argv):
    steps = list(STEPS)
    if "--with-grid" in argv:
        steps.insert(0, ("exterior_grid", [sys.executable, "-W", "error", "exterior_grid.py"]))
    if "--with-tests" in argv:
        steps.append(("pytest", [sys.executable, "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-v",
                                 "test_wave16_track16e.py"]))
    for name, cmd in steps:
        run(name, cmd)
    print("reproduce: all steps finished")


if __name__ == "__main__":
    main(sys.argv[1:])
