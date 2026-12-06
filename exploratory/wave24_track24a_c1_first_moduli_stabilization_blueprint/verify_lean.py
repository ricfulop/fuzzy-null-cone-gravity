"""Compile lean/W24A_exact.lean (pure Init, Lean 4.36.0) and run live mutations through `lean --stdin`.

Checks: exit code 0, no 'warning' or 'error' in the output, no sorry / native_decide outside comments,
every #print axioms line within {propext, Classical.choice, Quot.sound}; each mutation must fail to compile.
Writes results/lean_check.json (no timings, so the record is reproducible).
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
SRC = HERE / "lean" / "W24A_exact.lean"
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}

# (name, old, new): each old string occurs exactly once, inside a theorem statement
MUTATIONS = [
    ("k1_nD3_off_by_one", "theorem k1_nD3 : nD3 51 7 M751 K751 = 5", "theorem k1_nD3 : nD3 51 7 M751 K751 = 6"),
    ("k2_nD3_nonnegative", "((2 + 93 + 5) - (-(dot Maule Kaule))) / 2 = -1", "((2 + 93 + 5) - (-(dot Maule Kaule))) / 2 = 0"),
    ("bhop_fivebrane_phi", "c2HB d) = [144, 90, 0]", "c2HB d) = [144, 90, 9]"),
    ("dgkt_70", "= [88, 70, 10, 18, 0, -2]", "= [88, 71, 10, 18, 0, -2]"),
    ("b22_m4_slope", "[[0, 0, 0, 0, 0], [0, 0, 0, 0, 0], [0, 0, 0, 0, 0], [-24, 24, 0, 0, 0]",
     "[[0, 0, 0, 0, 0], [0, 0, 0, 0, 0], [0, 0, 0, 0, 0], [0, 0, 0, 0, 0]"),
    ("k2_flip_reversed", "verdict [P, C, C, C, O, O, C, O] = .hold", "verdict [P, C, C, C, O, O, C, O] = .nogo"),
    ("k2_window_high", "(3239 : Rat) / 100000000000 < 1 / 2435000", "(3239 : Rat) / 1000000000 < 1 / 2435000"),
    ("b22_margin_m1", "= [0, 4, 0, 10, 8, 10, 6]", "= [0, 5, 0, 10, 8, 10, 6]"),
]


def strip_comments(text: str) -> str:
    text = re.sub(r"/-.*?-/", "", text, flags=re.S)
    return re.sub(r"--[^\n]*", "", text)


def run_lean(stdin_text: str | None = None, path: Path | None = None):
    env = {**os.environ, "ELAN_OFFLINE": "1"}
    if path is not None:
        p = subprocess.run([LEAN, str(path)], capture_output=True, text=True, env=env, cwd=HERE)
    else:
        p = subprocess.run([LEAN, "--stdin"], input=stdin_text, capture_output=True, text=True, env=env, cwd=HERE)
    return p.returncode, p.stdout + p.stderr


def check():
    text = SRC.read_text()
    code, out = run_lean(path=SRC)
    body = strip_comments(text)
    axioms = {}
    for m in re.finditer(r"'([\w.]+)' (?:depends on axioms: \[([^\]]*)\]|does not depend on any axioms)", out):
        axioms[m.group(1)] = sorted(a.strip() for a in (m.group(2) or "").split(",") if a.strip())
    base = {
        "file": "lean/W24A_exact.lean",
        "sha256": hashlib.sha256(text.encode()).hexdigest(),
        "exit_code": code,
        "warnings": out.lower().count("warning"),
        "errors": out.lower().count("error"),
        "sorry": len(re.findall(r"\bsorry\b", body)),
        "native_decide": body.count("native_decide"),
        "n_theorems": len(re.findall(r"^theorem ", text, flags=re.M)),
        "axioms": axioms,
        "axioms_ok": bool(axioms) and all(set(v) <= ALLOWED for v in axioms.values()),
    }
    muts = []
    for name, old, new in MUTATIONS:
        n = text.count(old)
        if n != 1:
            muts.append({"name": name, "occurrences": n, "killed": False})
            continue
        mc, mo = run_lean(stdin_text=text.replace(old, new))
        muts.append({"name": name, "occurrences": 1, "exit_code": mc,
                     "killed": mc != 0 and "error" in mo.lower()})
    base["mutations"] = muts
    base["n_mutations_killed"] = sum(m["killed"] for m in muts)
    base["ok"] = (code == 0 and base["warnings"] == 0 and base["errors"] == 0 and base["sorry"] == 0
                  and base["native_decide"] == 0 and base["axioms_ok"]
                  and all(m["killed"] for m in muts) and len(muts) >= 3)
    return base


if __name__ == "__main__":
    res = check()
    (HERE / "results" / "lean_check.json").write_text(json.dumps(res, indent=1, allow_nan=False) + "\n")
    print("lean ok" if res["ok"] else "LEAN CHECK FAILED", res["n_theorems"], "theorems,",
          res["n_mutations_killed"], "of", len(res["mutations"]), "mutations killed")
