"""Replay Audit X18A, or check the committed package.

    python3 reproduce.py --check                  # pytest on the committed outputs (about 1 minute)
    python3 reproduce.py --scratch <empty dir>    # full replay (about 5 minutes on local CPU)

The full replay recomputes every JSON output with exact arithmetic, the three
one-prime chart replays in an isolated passagemath-singular environment, and the
clean 18A replay in a shared clone under <scratch>.  It waits while the 1-minute
load average exceeds 24 and caps BLAS/OpenMP threads.  No network spend beyond
the uv package fetch; no GPU.
"""
import argparse
import os
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ENV = os.environ | {"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2",
                    "TORCH_NUM_THREADS": "4", "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1"}
UV = ["uv", "run", "--isolated", "--no-project", "--python", "3.12", "--with", "passagemath-singular==10.8.15", "python"]
SMOOTH = (("x18a_geometry_410_4_6_graph5.json", "u5", "smooth_410_4_6_graph5_p32003.json"),
          ("x18a_geometry_410_4_6_graph1.json", "u1", "smooth_410_4_6_graph1_p32003.json"),
          ("x18a_geometry_410_2_3_graph1.json", "u1", "smooth_410_2_3_graph1_p32003.json"))


def run(cmd):
    while os.getloadavg()[0] > 24:
        time.sleep(30)
    print("+", " ".join(map(str, cmd)), flush=True)
    r = subprocess.run([str(c) for c in cmd], cwd=HERE, env=ENV)
    print("exit", r.returncode, flush=True)
    if r.returncode:
        sys.exit(r.returncode)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--scratch", help="empty directory for the 18A shared clone (full replay)")
    opt = ap.parse_args()
    if not opt.check:
        if not opt.scratch:
            ap.error("--scratch is required for the full replay")
        for script in ("volumes.py", "flatness.py", "audit_flux.py", "lift.py", "topology.py", "fibral.py"):
            run([sys.executable, script])
        run([sys.executable, "tune.py", "e1,u1,y", "18"])
        for geom, ray, out in SMOOTH:
            run(UV + ["smooth_check.py", f"inputs/{geom}", "32003", ray, out])
        run(UV + ["smooth_check.py", "tuned_410_4_6_e1_u1_y.json", "32003", "toric:e1,u1,y",
                  "smooth_tuned_410_4_6_e1_u1_y_p32003.json"])
        run([sys.executable, "rerun_x18a.py", opt.scratch])
        run([sys.executable, "handoff.py"])
    run([sys.executable, "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-v", "test_x18a.py"])


if __name__ == "__main__":
    main()
