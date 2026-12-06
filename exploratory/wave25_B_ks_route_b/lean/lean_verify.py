"""Compile FiCapArithmetic.lean with the pinned Lean 4.36.0 and kill live mutants.

Writes lean_status.json (RFC-8259). The mutants are written to a scratch
directory outside the repository and must each fail to compile.
"""

from __future__ import annotations

import json
import os
import re
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
SOURCE = os.path.join(HERE, "FiCapArithmetic.lean")
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}

MUTANTS = [
    ("M1_cap_bound_too_loose", "(n + 3) / 2 ≥ n + 1 ↔ n ≤ 1", "(n + 3) / 2 ≥ n + 1 ↔ n ≤ 2"),
    ("M2_dP1_rank_inflated", "(1 + 3) / 2 ≥ 1 + 1", "(1 + 3) / 2 ≥ 1 + 2"),
    ("M3_dP2_negation_dropped", "¬ ((2 + 3) / 2 ≥ 2 + 1)", "((2 + 3) / 2 ≥ 2 + 1)"),
]


def run_lean(path: str) -> subprocess.CompletedProcess:
    env = dict(os.environ, ELAN_OFFLINE="1")
    return subprocess.run([LEAN, path], capture_output=True, text=True, env=env, check=False)


def main() -> int:
    with open(SOURCE, "r", encoding="utf-8") as handle:
        text = handle.read()
    result = run_lean(SOURCE)
    output = result.stdout + result.stderr
    axioms = {}
    for name, body in re.findall(r"'([^']+)' depends on axioms: \[([^\]]*)\]", output):
        axioms[name] = sorted(a.strip() for a in body.split(",") if a.strip())
    for name in re.findall(r"'([^']+)' does not depend on any axioms", output):
        axioms[name] = []
    theorems = re.findall(r"^theorem\s+(\w+)", text, flags=re.MULTILINE)
    checks = {
        "compiles": result.returncode == 0,
        "no_error_text": "error" not in output.lower(),
        "no_warning_text": "warning" not in output.lower(),
        "no_sorry": "sorry" not in text.lower(),
        "no_native_decide": "native_decide" not in text,
        "axioms_subset": all(set(v) <= ALLOWED_AXIOMS for v in axioms.values()),
        "axioms_cover_all_theorems": sorted(axioms) == sorted(theorems),
        "theorem_count": len(theorems),
    }
    killed = []
    with tempfile.TemporaryDirectory(prefix="laneB_mutants_") as scratch:
        for label, old, new in MUTANTS:
            if text.count(old) != 1:
                raise SystemExit("mutant %s anchor not unique" % label)
            path = os.path.join(scratch, label + ".lean")
            with open(path, "w", encoding="utf-8") as handle:
                handle.write(text.replace(old, new))
            mutant = run_lean(path)
            killed.append({"mutant": label, "killed": mutant.returncode != 0})
    status = {
        "schema": "wave25_B_lean_status/1",
        "lean_version_expected": "4.36.0",
        "lean_binary": LEAN,
        "source": "FiCapArithmetic.lean",
        "covers": "Arithmetic of the audited FI cap floor((n+3)/2) against r = n+1 only. Does not cover the trace 1 - n or the projection (PLAUSIBLE in report.md).",
        "theorems": theorems,
        "axioms": axioms,
        "checks": checks,
        "mutants": killed,
        "mutants_killed": sum(1 for m in killed if m["killed"]),
        "compile_stdout_stderr": output.strip(),
    }
    with open(os.path.join(HERE, "lean_status.json"), "w", encoding="utf-8") as handle:
        json.dump(status, handle, indent=1, allow_nan=False, ensure_ascii=False)
        handle.write("\n")
    ok = (checks["compiles"] and checks["no_error_text"] and checks["no_warning_text"] and checks["no_sorry"]
          and checks["no_native_decide"] and checks["axioms_subset"] and checks["axioms_cover_all_theorems"]
          and status["mutants_killed"] == len(MUTANTS))
    print("lean compiles", checks["compiles"], "axioms subset", checks["axioms_subset"],
          "mutants killed %d/%d" % (status["mutants_killed"], len(MUTANTS)))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
