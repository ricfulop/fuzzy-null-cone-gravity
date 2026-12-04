"""Reproduce every number of Track 22B from scratch, in order, then check the hash manifest.

  python3 -I -B reproduce.py                 rerun all stages, then verify against results/manifest.json
  python3 -I -B reproduce.py --verify-only   only verify the current files against the manifest
  python3 -I -B reproduce.py --write-manifest   (author only) record the manifest after a clean run

Stages run one at a time (one heavy process), with the thread caps of the brief.  Timing fields
("seconds") are removed before hashing JSON, so the manifest is byte-stable across reruns.
Total wall time on the author's machine: see report.md (a few minutes; the Singular step dominates).
"""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
UV = ["uv", "run", "--isolated", "--no-project"]
SYMPY = ["--with", "sympy==1.13.3"]
PY = ["python", "-I", "-B"]
STAGES = [
    ("reachability (erratum 33)", ["python3", "-I", "-B", "reachability.py"]),
    ("Task 1 geometry (Singular)", UV + ["--with", "passagemath-singular==10.8.15"] + PY + ["geometry_checks.py"]),
    ("Task 3 cohomology, exact over QQ", ["python3", "-I", "-B", "cohomology_tables.py", "exact"]),
    ("Task 3 cohomology, rank stability", ["python3", "-I", "-B", "cohomology_tables.py", "stability"]),
    ("independent cross-check (erratum 20)", UV + ["--with", "python-flint==0.7.1"] + PY + ["xcheck_independent.py"]),
    ("Tasks 1-2 topology and bundle checks", UV + SYMPY + PY + ["tasks12.py"]),
    ("Task 3 C2 scan", ["python3", "-I", "-B", "scan.py"]),
    ("Task 4 frozen selection rules", ["python3", "-I", "-B", "task4.py"]),
    ("Task 4 amendment A02 (BCL-NA, pair bound)", UV + SYMPY + PY + ["task4b.py"]),
    ("Task 4 amendment A02 (vacuum scan)", UV + ["--with", "scipy==1.14.1"] + SYMPY + PY + ["vacuum_scan.py"]),
    ("Task 5 and amendment A03", UV + SYMPY + PY + ["task5.py"]),
    ("paper comparison (after all frozen work)", ["python3", "-I", "-B", "paper_comparison.py"]),
    ("Lean certificates", UV + SYMPY + PY + ["lean_certs.py"]),
    ("figures", UV + ["--with", "matplotlib==3.9.2", "--with", "numpy==2.1.3"] + PY + ["figures.py"]),
    ("handoff", ["python3", "-I", "-B", "handoff.py"]),
]
ENV = {"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2", "TORCH_NUM_THREADS": "4",
       "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1"}
TIMING_KEYS = {"seconds"}


def strip(o):
    if isinstance(o, dict):
        return {k: strip(v) for k, v in o.items() if k not in TIMING_KEYS}
    if isinstance(o, list):
        return [strip(v) for v in o]
    return o


def digest(rel):
    path = os.path.join(HERE, rel)
    with open(path, "rb") as fh:
        raw = fh.read()
    if rel.endswith(".json"):
        obj = strip(json.loads(raw))
        raw = json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
    return hashlib.sha256(raw).hexdigest()


def tracked_outputs():
    out = sorted("results/" + f for f in os.listdir(os.path.join(HERE, "results"))
                 if f.endswith(".json") and f != "manifest.json")
    out += sorted("figures/" + f for f in os.listdir(os.path.join(HERE, "figures")))
    out += ["lean/TQ22B.lean", "handoff_22b.json"]
    return out


def run_all():
    env = dict(os.environ, **ENV)
    for name, argv in STAGES:
        print(f"[stage] {name}: {' '.join(argv)}", flush=True)
        proc = subprocess.run(argv, cwd=HERE, env=env)
        print(f"[exit {proc.returncode}] {name}", flush=True)
        if proc.returncode != 0:
            raise SystemExit(f"stage failed: {name}")


def verify():
    with open(os.path.join(HERE, "results", "manifest.json")) as fh:
        man = json.load(fh)
    bad = [rel for rel, h in man["sha256"].items() if digest(rel) != h]
    missing = [rel for rel in tracked_outputs() if rel not in man["sha256"]]
    print("manifest entries", len(man["sha256"]), "mismatches", bad, "unlisted", missing)
    return not bad and not missing


def write_manifest():
    man = {"note": "sha256 of each output; JSON canonicalised (sorted keys, no whitespace) without timing keys "
                   + ", ".join(sorted(TIMING_KEYS)),
           "sha256": {rel: digest(rel) for rel in tracked_outputs()}}
    with open(os.path.join(HERE, "results", "manifest.json"), "w") as fh:
        json.dump(man, fh, indent=1, sort_keys=True, allow_nan=False)
    print("manifest written:", len(man["sha256"]), "files")


def main(argv):
    if "--write-manifest" in argv:
        write_manifest()
        return
    if "--verify-only" not in argv:
        run_all()
    ok = verify()
    print("REPRODUCED" if ok else "MISMATCH")
    if not ok:
        raise SystemExit(1)


if __name__ == "__main__":
    main(sys.argv[1:])
