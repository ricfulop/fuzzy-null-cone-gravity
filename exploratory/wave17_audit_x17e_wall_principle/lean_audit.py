"""Compile X17EAudit.lean (Lean 4.36.0, pure Init) and run six live mutations via stdin."""

import json
import os
from pathlib import Path
import re
import subprocess

HERE = Path(__file__).resolve().parent
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
SOURCE = HERE / "X17EAudit.lean"
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}
MUTATIONS = [
    ("critical_spin_lower_lambda", "1785723 / 1000000", "1775000 / 1000000", "reD_pos_0748"),
    ("critical_spin_upper_lambda", "1774697 / 1000000", "1790000 / 1000000", "reD_neg_07495"),
    ("recurrence_upper", "4 * pi * 8192 < 102944", "4 * pi * 8192 < 1029435 / 10", "recurrence_bounds"),
    ("port_flip_nonzero_phase", "(h3 : phi ≠ 0)", "", "port_flip_swaps_count"),
    ("rayleigh_079_bound", "< 151 / 100 ∧ 89 / 100", "< 149 / 100 ∧ 89 / 100", "rayleigh_bound_079"),
    ("schur_069_margin", "v ^ 2 < 3 / 10 * (6 - v)", "v ^ 2 < 29 / 100 * (6 - v)", "schur_numeric_069"),
]
ENV = dict(os.environ, ELAN_OFFLINE="1")


def run_lean(text):
    return subprocess.run([LEAN, "--stdin"], input=text, capture_output=True, text=True, env=ENV)


def check():
    content = SOURCE.read_text()
    assert not re.search(r"\b(sorry|native_decide|admit)\b", content)
    base = subprocess.run([LEAN, str(SOURCE)], capture_output=True, text=True, env=ENV)
    version = subprocess.check_output([LEAN, "--version"], text=True, env=ENV).strip()
    assert base.returncode == 0 and "version 4.36.0" in version
    assert "warning" not in base.stdout.lower() and "error" not in base.stdout.lower() and not base.stderr
    axioms = {a.strip() for line in base.stdout.splitlines()
              for group in re.findall(r"\[([^\]]+)\]", line) for a in group.split(",")}
    assert axioms <= ALLOWED
    theorems = re.findall(r"^'([^']+)' (?:depends on|does not depend on)", base.stdout, re.MULTILINE)
    declared = re.findall(r"^theorem (\w+)", content, re.MULTILINE)
    assert sorted(theorems) == sorted(declared)
    mutations = {}
    for name, old, new, target in MUTATIONS:
        assert content.count(old) >= 1
        altered = run_lean(content.replace(old, new))
        rejected = altered.returncode != 0 and "error" in altered.stdout
        assert rejected, name
        mutations[name] = {"rejected": rejected, "target_theorem": target, "occurrences_replaced": content.count(old)}
    return {"version": version, "theorems": len(declared), "theorem_names": declared,
            "warnings": 0, "sorry": 0, "axioms": sorted(axioms), "mutations": mutations}


if __name__ == "__main__":
    result = check()
    (HERE / "lean_audit_results.json").write_text(json.dumps(result, indent=1, allow_nan=False) + "\n")
    print(json.dumps(result, indent=1))
