"""Compile lean/Track16A.lean, check axioms, and run live mutations (each must fail).

Writes data/lean_check.json.  Pure Init; Lean 4.36.0; ELAN_OFFLINE=1.
"""
from __future__ import annotations

import json
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
SRC = HERE / "lean" / "Track16A.lean"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}

# (label, old, new): every mutated file must be rejected by Lean
MUTATIONS = [
    ("tadpole 22 -> 23", "theorem tadpole_qsm : fourND3 5 = 4 * 22", "theorem tadpole_qsm : fourND3 5 = 4 * 23"),
    ("genus 82 -> 83", "theorem genus_82 : genus 1 3 = 82", "theorem genus_82 : genus 1 3 = 83"),
    ("e^c chirality 3 -> 4", "⟨0, 1, 1, 6, n⟩ ]", "⟨0, 1, 1, 6, n + 1⟩ ]"),
    ("drop lambda = -3 branch", "    k = 0 ∨ k = -1 := by", "    k = 0 := by"),
    ("Higgs degree 84 -> 85", "theorem chi_genus82 : chiRR 84 (genus 1 3) = 3", "theorem chi_genus82 : chiRR 85 (genus 1 3) = 3"),
    ("discriminant +1", "prodNat smithNonUnit = 46656000", "prodNat smithNonUnit = 46656001"),
    ("Euler 558 -> 564", "def eulerY : Int := 558", "def eulerY : Int := 564"),
]


def run_lean(path):
    env = dict(os.environ, ELAN_OFFLINE="1")
    p = subprocess.run([LEAN, str(path)], capture_output=True, text=True, env=env, cwd=str(path.parent))
    return p.returncode, p.stdout + p.stderr


def check():
    text = SRC.read_text()
    code, out = run_lean(SRC)
    axioms = set()
    for m in re.finditer(r"depends on axioms: \[([^\]]*)\]", out):
        axioms |= {a.strip() for a in m.group(1).split(",") if a.strip()}
    warnings = [ln for ln in out.splitlines() if "warning" in ln.lower()]
    errors = [ln for ln in out.splitlines() if "error" in ln.lower()]
    res = {
        "lean": LEAN,
        "file": "lean/Track16A.lean",
        "exit_code": code,
        "n_theorems": len(re.findall(r"^theorem ", text, flags=re.M)),
        "warnings": warnings,
        "errors": errors,
        "sorry_in_source": "sorry" in text,
        "native_decide_in_source": "native_decide" in text,
        "axioms": sorted(axioms),
        "axioms_ok": axioms <= ALLOWED_AXIOMS,
        "mutations": [],
    }
    with tempfile.TemporaryDirectory() as td:
        for label, old, new in MUTATIONS:
            assert text.count(old) == 1, label
            mpath = Path(td) / "Mutant.lean"
            mpath.write_text(text.replace(old, new))
            mc, mout = run_lean(mpath)
            res["mutations"].append({"label": label, "rejected": mc != 0})
            mpath.unlink()
    res["live_mutations"] = sum(1 for m in res["mutations"] if m["rejected"])
    res["pass"] = (code == 0 and not warnings and not errors and not res["sorry_in_source"]
                   and not res["native_decide_in_source"] and res["axioms_ok"]
                   and res["live_mutations"] == len(MUTATIONS))
    return res


if __name__ == "__main__":
    r = check()
    (HERE / "data" / "lean_check.json").write_text(json.dumps(r, indent=1, allow_nan=False) + "\n")
    print(json.dumps({k: v for k, v in r.items() if k != "mutations"}, indent=1))
    print("mutations:", [(m["label"], m["rejected"]) for m in r["mutations"]])
    sys.exit(0 if r["pass"] else 1)
