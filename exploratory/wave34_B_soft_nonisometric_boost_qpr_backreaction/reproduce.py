#!/usr/bin/env python3
"""Rebuild every artifact and compare complete output directories byte for byte."""

import argparse
import hashlib
from importlib.metadata import version
import json
import os
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

from boost import SOURCE, run_boost
from corridor import pinned_source, run_corridor
from entropy import run_entropy
from figures import render
from lean_verify import run_lean
from qpr import run_qpr
from verdict import DESIGN, reduce

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SLUG = "wave34-B-soft-nonisometric-boost-qpr-backreaction-2026-12-06"
REPO_ARTIFACTS = ROOT/"artifacts"/SLUG
DURABLE_ARTIFACTS = Path.home()/".local/share/openresearch/files/scratch-db17dab4"/SLUG
TASK0 = "dfe99f379757c24d5d6d53c3d3fdbfcd8da3f4b3"
LOCKED = ["design_gate.json", "verdict.py", "test_gate.py"]
QUARANTINE = [
    "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
    "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
    "417c8bef2b3726c30a28f50eb7ae417347029945",
]


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT)


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def provenance():
    relative = HERE.relative_to(ROOT)
    assert git("rev-parse", f"{TASK0}^").decode().strip() == DESIGN["baseline"]
    assert git("rev-parse", "origin/main").decode().strip() == DESIGN["baseline"]
    assert git("merge-base", "HEAD", DESIGN["baseline"]).decode().strip() == DESIGN["baseline"]
    freeze_diff = git("diff", TASK0, "--", *(str(relative/f) for f in LOCKED))
    assert freeze_diff == b""
    frozen = {}
    for name in LOCKED:
        raw = git("show", f"{TASK0}:{relative/name}")
        frozen[name] = sha(raw)
        assert raw == (HERE/name).read_bytes()
    exits = {commit: subprocess.run(["git", "merge-base", "--is-ancestor", commit, "HEAD"],
                                     cwd=ROOT, capture_output=True).returncode for commit in QUARANTINE}
    assert all(code == 1 for code in exits.values())
    spin2 = {}
    for name, digest in (
        (SOURCE, "4cf44e41162895cf7cfb631ada0179efb670cd1d007eadadf372ee2dfa4478f5"),
        ("paper2/verification/fuzzy_scaling_resolution.py",
         "2d05f4b80491c41b9a7caa8cddfe5da72e575d8d191118bb65ee6264b5bf56ea"),
    ):
        assert (ROOT/name).read_bytes() == pinned_source(ROOT, name, digest)
        spin2[name] = digest
    return {"baseline": DESIGN["baseline"], "quarantine_ancestry_exit": exits,
            "task0_commit": TASK0, "task0_diff_bytes": len(freeze_diff), "task0_sha256": frozen,
            "pinned_spin2": spin2, "local_only": True, "remote_spend_usd": 0, "tracked_cloud_runs": 0,
            "dependencies": {k: version(k) for k in ("numpy", "scipy", "sympy", "python-flint", "matplotlib", "pillow")}}


def write_json(path, data):
    path.write_text(json.dumps(data, sort_keys=True, indent=2, allow_nan=False) + "\n")


def manifest(folder):
    return {str(p.relative_to(folder)): sha(p.read_bytes()) for p in sorted(folder.rglob("*"))
            if p.is_file()}


def stage(output):
    p = provenance()
    boost = run_boost(ROOT)
    qpr = run_qpr()
    entropy = run_entropy()
    corridor = run_corridor(ROOT)
    lean = run_lean()
    checks = dict(baseline_verified=True, boost_diagnostics_verified=boost["diagnostics_verified"],
                  qpr_controls_verified=qpr["controls_verified"],
                  entropy_controls_verified=entropy["controls_verified"],
                  link1_provenance_verified=corridor["pins_verified"], lean_verified=lean["verified"],
                  joint_threshold_verified=boost["joint_pass"],
                  analytic_joint_limit_verified=False,
                  positive_sandwich_floor_certified=boost["floor_certified"],
                  sandwich_scope_verified=boost["sandwich_scope_verified"])
    verdict = {"verdict": reduce(checks).value, "gate_inputs": checks, **DESIGN["credit"]}
    results = {"boost": boost, "qpr": qpr, "entropy": entropy, "corridor": corridor, "lean": lean,
               "provenance": p}
    assert set(verdict["gate_inputs"]) == set(DESIGN["common"] + DESIGN["obstruction"] + DESIGN["viable"])
    write_json(output/"results.json", results)
    write_json(output/"verdict.json", verdict)
    write_json(output/"figure_audit.json", render(results, output/"figures"))
    shutil.copyfile(HERE/"sources.json", output/"sources.json")
    shutil.copyfile(HERE/"report.md", output/"report.md")
    write_json(output/"sha256.json", manifest(output))
    return verdict["verdict"]


def compare(want, have):
    mismatch = [path for path in sorted(want.keys() | have.keys()) if want.get(path) != have.get(path)]
    if mismatch:
        raise SystemExit(f"Byte mismatch: {', '.join(mismatch)}")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--check", action="store_true")
    options = cli.parse_args()
    assert os.getpriority(os.PRIO_PROCESS, 0) == 19
    assert all(os.environ.get(k) == "1" for k in
               ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"))
    assert os.environ.get("PYTHONDONTWRITEBYTECODE") == "1" or os.sys.dont_write_bytecode
    with TemporaryDirectory(prefix="w34b-artifacts-") as temp:
        generated = Path(temp)
        outcome = stage(generated)
        expected = manifest(generated)
        for dest in (REPO_ARTIFACTS, DURABLE_ARTIFACTS):
            if not options.check:
                dest.mkdir(parents=True, exist_ok=True)
                if set(manifest(dest)) - set(expected):
                    raise SystemExit(f"Unexpected stale files in {dest}")
                shutil.copytree(generated, dest, dirs_exist_ok=True)
            compare(expected, manifest(dest))
    print(f"{outcome}\n{len(expected)} files match in both artifact directories.")


if __name__ == "__main__":
    main()
