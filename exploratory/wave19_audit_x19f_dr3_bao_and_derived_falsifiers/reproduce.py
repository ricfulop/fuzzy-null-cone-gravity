"""Reproduce every Audit X19F output from this folder.

  python3 -I -B reproduce.py             # all stages (the 19F rerun takes about 2 minutes)
  python3 -I -B reproduce.py --skip-19f  # keep the committed hygiene_19f.json

Stages: CAMB path (uv, camb 2.0.5) -> prediction -> power -> addendum proposal -> blinding/inventory/echo audits
-> figures -> input manifest -> 19F hygiene rerun -> Lean -> handoff. The release-status check
(tools/release_titles.py) queries live services and is not rerun here; its output is release_status_audit.json.
"""
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
UV = ["uv", "run", "--isolated", "--no-project", "--with", "camb==2.0.5", "--with", "numpy==2.3.4",
      "--with", "scipy==1.16.2", "python", "-I", "-B"]
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"


def run(cmd):
    print(">>", " ".join(cmd[-2:]), flush=True)
    env = dict(os.environ)
    env.update({"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2",
                "TORCH_NUM_THREADS": "4", "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1"})
    subprocess.run(cmd, cwd=ROOT, check=True, env=env)


def main():
    py = [sys.executable, "-I", "-B"]
    run(UV + ["camb_path.py"])
    for script in ("prediction.py", "power.py", "addendum_spec.py", "audits.py", "figures.py", "manifest.py"):
        run(py + [script])
    if "--skip-19f" not in sys.argv:
        run(py + ["hygiene_19f.py"])
    run([LEAN, "X19F.lean"])
    run(py + ["handoff.py"])


if __name__ == "__main__":
    main()
