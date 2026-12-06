"""Reproduce X24M's outputs without touching this folder.

Default (read-only, ~25 core-seconds): copy this folder to a temporary directory, rerun every cheap
deterministic generator there, and byte-compare each output with the committed file.
  python3 -B reproduce.py                 all cheap steps (git steps need this folder inside the repo)
  python3 -B reproduce.py --no-git        skip the steps that read pinned commits with `git show`
  python3 -B reproduce.py --mirror PATH   first `diff -r` this folder against a mirror copy
  python3 -B reproduce.py --full          also recompute the 16 arb enclosures (uv + python-flint,
                                          ~80 core-seconds) and the C5 audit (git clone + archive)
Probe 5 (rerunning 24M's own suite) needs a scratch clone: python3 -B probe5_hygiene.py --clone DIR.
"""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
PY = [sys.executable, "-B"]
THREADS = {"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2",
           "TORCH_NUM_THREADS": "4", "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1"}
# (command, outputs compared byte for byte, needs git)
STEPS = [
    (["dressed_exact.py", "--write"], ["results/dressed_exact.json"], False),
    (["dressed_float.py", "--write"], ["results/dressed_float.json"], False),
    (["dressed_summary.py", "--write"], ["results/probe2_summary.json"], False),
    (["controls_x24m.py", "--write"], ["results/controls.json"], True),
    (["c5_adversaries.py"], ["results/c5_cases.json"], True),
    (["prereg_f09.py"], ["results/prereg_f09.json"], True),
    (["unknown_count.py"], ["results/unknown_count.json"], False),
    (["literature.py"], ["results/literature.json"], False),
    (["inputs_24m.py"], ["results/inputs_24m.json"], True),
    (["verdict_x24m.py"], ["results/verdict.json", "findings.tsv", "wave24_handoff.json"], False),
    (["figures/dressing_columns.py"], ["figures/dressing_columns.png", "figures/dressing_columns.pdf"], False),
    (["lean_x24m.py"], [], False),
]
CERT = ["X2", "XY", "X3", "Y2", "X2Y", "X4", "XY2", "Y"]
FLINT = ["uv", "run", "--isolated", "--no-project", "--with", "python-flint==0.9.0", "python", "-I", "-B"]


def wait_load(limit=16.0):
    import time
    while os.getloadavg()[0] > limit:
        time.sleep(10)


def run(cmd, cwd, env):
    wait_load()
    r = subprocess.run(cmd, cwd=cwd, env=env, capture_output=True, text=True)
    if r.returncode != 0:
        raise SystemExit(f"step failed: {' '.join(cmd)}\n{r.stdout[-2000:]}\n{r.stderr[-2000:]}")


def ignore(_d, names):
    return [n for n in names if n in ("__pycache__",) or n.endswith(".pyc")]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mirror", type=Path)
    ap.add_argument("--no-git", action="store_true")
    ap.add_argument("--full", action="store_true")
    args = ap.parse_args()
    if args.mirror:
        subprocess.run(["diff", "-r", str(ROOT), str(args.mirror)], check=True)
        print("mirror byte comparison passed")
    env = dict(os.environ, **THREADS)
    if not args.no_git:
        top = subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=ROOT, capture_output=True,
                             text=True, check=True).stdout.strip()
        env["X24M_REPO"] = top
    mismatches, ran = [], 0
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp) / "x24m"
        shutil.copytree(ROOT, work, ignore=ignore)
        steps = list(STEPS)
        if args.full:
            for name in CERT:
                for part in ("A", "B"):
                    steps.insert(0, (["@flint", "dressed_certified.py", "--name", name, "--part", part],
                                     [f"results/certified/{name}_{part}.json"], False))
            if not args.no_git:
                steps.append((["c5_audit.py", "--workdir", str(Path(tmp) / "c5env")],
                              ["results/c5_audit.json"], True))
        for cmd, outputs, needs_git in steps:
            if needs_git and args.no_git:
                continue
            full = FLINT + cmd[1:] if cmd[0] == "@flint" else PY + cmd
            run(full, work, env)
            ran += 1
            for rel in outputs:
                if (work / rel).read_bytes() != (ROOT / rel).read_bytes():
                    mismatches.append(rel)
    if args.full:
        print("note: certified enclosure files record process CPU seconds, which vary run to run")
    if mismatches:
        print("MISMATCH:", ", ".join(mismatches))
        if not (args.full and all(m.startswith("results/certified/") for m in mismatches)):
            raise SystemExit(1)
    print(f"X24M reproduced: {ran} steps, outputs byte-identical" + (" (git steps skipped)" if args.no_git else ""))


if __name__ == "__main__":
    main()
