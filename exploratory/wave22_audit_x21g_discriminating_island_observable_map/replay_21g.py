"""Replay Track 21G at its commit in a throwaway shared clone, without caches.

Steps: clone --shared, detach at the audited commit, run 21G's reproduce.py (regenerates every
certificate), its handoff writer and observable.py, check that the tree stays byte-identical,
run its pytest suite and compile its Lean certificate. Writes results/replay.json (no timings).
Usage: python replay_21g.py [--workdir DIR]
"""
import argparse
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

from x21g_common import AUDITED, ROOT, TRACK, write_json

LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
UV = ["uv", "run", "--isolated", "--no-project", "--with", "python-flint", "--with", "numpy",
      "--with", "scipy", "--with", "sympy", "--with", "pytest"]


def env():
    e = dict(os.environ)
    e.update({"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2",
              "TORCH_NUM_THREADS": "4", "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1"})
    return e


def sh(cmd, cwd):
    r = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, env=env())
    return r.returncode, r.stdout + r.stderr


def run(workdir):
    common = subprocess.check_output(["git", "rev-parse", "--git-common-dir"], cwd=ROOT, text=True).strip()
    common = str((ROOT / common).resolve()) if not os.path.isabs(common) else common
    clone = Path(workdir) / "clone21g_replay"
    if clone.exists():
        shutil.rmtree(clone)
    subprocess.check_call(["git", "clone", "-q", "--no-checkout", "--shared", common, str(clone)])
    subprocess.check_call(["git", "checkout", "-q", "--detach", AUDITED], cwd=clone)
    track = clone / TRACK
    out = {"audited_commit": AUDITED}
    code, _ = sh(UV + ["python", "-B", "reproduce.py"], track)
    out["reproduce_exit"] = code
    code, _ = sh(UV + ["python", "-B", "reproduce.py", "--handoff"], track)
    out["handoff_exit"] = code
    code, _ = sh(["python3", "-B", "observable.py"], track)
    out["observable_exit"] = code
    _, status = sh(["git", "status", "--short"], clone)
    out["tree_byte_identical_after_regeneration"] = status.strip() == ""
    code, log = sh(UV + ["pytest", "-p", "no:cacheprovider", "-W", "error", "-q"], track)
    m = re.search(r"(\d+) passed", log)
    out["pytest_exit"] = code
    out["pytest_passed"] = int(m.group(1)) if m else 0
    out["pytest_failed_or_skipped"] = bool(re.search(r"\d+ (failed|skipped|error)", log))
    code, log = sh([LEAN, "lean/Certificate.lean"], track)
    out["lean_exit"] = code
    out["lean_theorems"] = len(re.findall(r"^theorem ", (track / "lean/Certificate.lean").read_text(), flags=re.M))
    axioms = set()
    for m in re.finditer(r"depends on axioms: \[([^\]]*)\]", log):
        axioms |= {a.strip() for a in m.group(1).split(",") if a.strip()}
    out["lean_axioms"] = sorted(axioms)
    out["lean_warnings"] = log.count("warning")
    shutil.rmtree(clone)
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--workdir", default=None)
    args = ap.parse_args()
    wd = args.workdir or tempfile.mkdtemp(prefix="x21g_replay_")
    res = run(wd)
    write_json("results/replay.json", res)
    print(res)
