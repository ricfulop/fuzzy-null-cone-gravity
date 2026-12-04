"""Reproduce the X17D audit.

    python3 reproduce.py            # light: residues N<=4, anchors, comparison, hygiene, Lean, figure, handoff
    python3 reproduce.py --full     # also the trapezoid table (~11 CPU-min), mutation probe (~7 CPU-min),
                                    # 17D identity replay, N = 5/6 residues (<= 20 CPU-min cap), refinement
    python3 reproduce.py --rerun-17d <clone_root>   # 17D pytest/Lean replay and JSON mutations in a clean clone

Run with OMP/OPENBLAS/MKL_NUM_THREADS=2, TORCH_NUM_THREADS=4, ELAN_OFFLINE=1, PYTHONDONTWRITEBYTECODE=1.
Every step is a separate child process so one heavy computation runs at a time.
"""
from __future__ import annotations

import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SCRATCH_COPY = os.environ.get("X17D_TMP", "")


def step(*args):
    print(">>", " ".join(args), flush=True)
    subprocess.run([sys.executable, *args], cwd=HERE, check=True)


def main(argv):
    full = "--full" in argv
    if full:
        step("run_trapezoid.py")
        step("run_residues.py")
        step("run_residues_high.py")
        step("mutation_probe.py")
        if SCRATCH_COPY:
            step("-I", "identity_17d_child.py", SCRATCH_COPY, os.path.join("results", "identity_17d.json"))
        step("refine_omega8.py")
    if "--rerun-17d" in argv:
        clone = argv[argv.index("--rerun-17d") + 1]
        step("rerun_17d.py", clone)
        step("json_mutation_17d.py", clone)
    step("run_anchors_n2.py")
    step("compare_17d.py")
    step("hygiene_17d.py")
    step("make_lean.py")
    step("lean_checks_x17d.py")
    step("plot_audit.py")
    step("build_handoff.py")


if __name__ == "__main__":
    main(sys.argv[1:])
