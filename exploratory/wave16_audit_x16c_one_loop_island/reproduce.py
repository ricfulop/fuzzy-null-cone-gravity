"""Audit X16C driver: regenerate every result, witness, Lean file and figure, one process at a time.

Run from this folder with the binding environment:
  export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 \
         ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
  python3 reproduce.py [stage ...]

Stages (default: all, in this order). Wall-clock times are for one laptop process at
two BLAS threads; the long ones are marked.
  replay      probe2_replay primal, brackets, mutations, zero_extension   (~15 min)
  spin        probe1_spin_extension support, asymptotics, jtable          (~20 min)
  tail        probe1_notail tail_usage                                    (~3 min)
  refute      probe1_notail refute_outside 0 1200                         (~6 min)
  notail      probe1_notail notail <13 points>, g0range                   (~14 min)
  attack1     probe4_attack1 build, scan, tree, brackets                  (~30 min)
  tree1loop   probe4_tree                                                 (~10 min)
  matching    probe6_matching                                             (~2 min)
  lean        lean_build (generates lean/X16CAudit.lean, compiles, mutates)
  figures     figures
The Attack 1 cache (main's builder output) goes to X16C_CACHE or the system temp folder;
it is regenerable and never committed.
"""
from __future__ import annotations

import subprocess
import sys

NOTAIL = ["r10_8x_g0_10", "scan_8_2.5e-05_2", "scan_8_2.5e-05_16", "scan_10_2.5e-05_2", "scan_10_2.5e-05_16",
          "scan_8_0.0008_2", "scan_8_0.0008_16", "scan_10_0.0008_2", "scan_10_0.0008_16", "scan_8_0.0004_4",
          "scan_10_0.0001_3", "scan_8_0.00015_12", "scan_10_0.0003_6"]
LEAN_WITNESS = "witnesses/notail_scan_8_0.0008_2.json"

STAGES = {
    "replay": [["probe2_replay.py", s] for s in ("primal", "brackets", "mutations", "zero_extension")],
    "spin": [["probe1_spin_extension.py", s] for s in ("support", "asymptotics", "jtable")],
    "tail": [["probe1_notail.py", "tail_usage"]],
    "refute": [["probe1_notail.py", "refute_outside", "0", "1200"]],
    "notail": [["probe1_notail.py", "notail", *NOTAIL], ["probe1_notail.py", "g0range"]],
    "attack1": [["probe4_attack1.py", s] for s in ("build", "scan", "tree", "diagnose")] + [["probe4_attack1.py", "brackets", "16", "1"]],
    "tree1loop": [["probe4_tree.py"], ["probe4_tree.py", "full"]],
    "matching": [["probe6_matching.py"]],
    "lean": [["lean_build.py", "--witness", LEAN_WITNESS, "--rows", "36"]],
    "figures": [["figures.py"]],
}


def main(argv):
    for stage in argv or list(STAGES):
        for cmd in STAGES[stage]:
            print("==", stage, " ".join(cmd), flush=True)
            subprocess.run([sys.executable, *cmd], check=True)


if __name__ == "__main__":
    main(sys.argv[1:])
