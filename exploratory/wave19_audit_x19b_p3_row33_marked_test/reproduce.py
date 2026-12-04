"""Audit X19B: reproduce every result file in this folder, sequentially, under the load guard.

usage:
  python reproduce.py            exact algebra + Lean + handoff (keeps existing chart certificates)
  python reproduce.py --charts   also recompute the six smoothness certificates (hours on a shared host)
  python reproduce.py --replay CLONE_DIR [--full]
                                 also replay Track 19B from a clean clone detached at 89ed222
Each step runs `./guard.sh <script>` (waits while the 1-minute load exceeds 24; thread caps
OMP/OPENBLAS/MKL = 2, torch 4; passagemath-singular 10.8.15 and sympy 1.14.0 through uv).
Finish with:  pytest -p no:cacheprovider -W error -v   (pytest added through uv if absent).
"""
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent

ALGEBRA = [
    ["analysis33.py"],    # row33_intersections.json
    ["witness33.py"],     # second_witness33.json, witness_geometry.json
    ["analysis43.py"],    # row43_candidate.json
    ["scope_rows.py"],    # scope_rows.json
    ["row38.py"],         # row38_tuned.json, row38_geometry.json (needs scope_rows.json)
    ["controls33.py"],    # controls33.json
]
CHARTS = [
    ["run_smooth.py", "1,3,7,3", "inputs/witness33_19b.json", "32003", "certs/witness33_smooth_p32003.json"],
    ["run_smooth.py", "1,3,7,3", "second_witness33.json", "32003", "certs/second_witness33_smooth_p32003.json"],
    ["run_smooth.py", "3,1,5,1", "inputs/row43_tuned_19b.json", "32003", "certs/row43_tuned_smooth_p32003.json"],
    ["run_smooth.py", "1,2,5,3", "row38_tuned.json", "32003", "certs/row38_tuned_smooth_p32003.json"],
    ["run_smooth.py", "1,3,7,3", "inputs/reference33_x18b_trial33.json", "32003",
     "certs/reference33_smooth_p32003.json"],
    ["run_smooth.py", "3,1,5,1", "inputs/row43_reference_19b.json", "32003",
     "certs/row43_reference_smooth_p32003.json"],
]


def step(args):
    print("==>", " ".join(args), flush=True)
    p = subprocess.run(["./guard.sh", *args], cwd=HERE, capture_output=True, text=True)
    tail = p.stdout.strip().splitlines()[-1:] if p.stdout.strip() else []
    print("   ", *tail, flush=True)
    if p.returncode != 0 or (tail and tail[0] != "exit 0"):
        sys.stderr.write(p.stdout[-3000:] + p.stderr[-3000:])
        raise SystemExit(f"step failed: {args}")


def main():
    argv = sys.argv[1:]
    for args in ALGEBRA:
        step(args)
    if "--charts" in argv:
        for args in CHARTS:
            step(args)
    if "--replay" in argv:
        clone = argv[argv.index("--replay") + 1]
        step(["replay19b.py", clone])
        if "--full" in argv:
            step(["replay19b.py", clone, "--full"])
    step(["leancheck.py"])
    step(["make_handoff.py"])
    print("REPRODUCE_DONE", flush=True)


if __name__ == "__main__":
    main()
