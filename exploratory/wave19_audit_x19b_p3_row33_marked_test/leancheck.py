"""Audit X19B: compile AuditPointFibre.lean (Lean 4.36.0, pure Init) and its live mutations.

usage: python leancheck.py   (writes lean_check.json)
Each mutation replaces one exact substring (which must occur once) and must make
compilation fail.  The source file itself is never modified: mutated text is
passed to `lean --stdin`.
"""
import json
import os
import re
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
SOURCE = HERE / "AuditPointFibre.lean"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
MUTATIONS = [
    ("c_TY_on_S", "= ⟨1, 0, 0, -1⟩ := by decide", "= ⟨1, 0, 0, -2⟩ := by decide",
     "c2 . S changed from -1 to -2"),
    ("row43_norms", "(9 * 10 - 2 - 6 : Int) = 82", "(9 * 10 - 2 - 6 : Int) = 83",
     "9 U^2 changed from 82 to 83"),
    ("witness_not_integral", "4 * k ≠ -1 := by omega", "4 * k ≠ -4 := by omega",
     "non-integrality claimed for -4 (which is divisible by 4)"),
    ("invNYX", "def invNYX : Tr := ⟨1, 0, -1, 0⟩", "def invNYX : Tr := ⟨1, 0, 1, 0⟩",
     "sign of P|S in 1/c(N_{Y/X}) flipped"),
    ("six_family_on_S", "(2 * 1 + 2 * (-1) : Int) = 0", "(2 * 1 + 2 * 1 : Int) = 0",
     "six-family c2 . S sign flipped"),
]


def compile_text(text):
    env = dict(os.environ, ELAN_OFFLINE="1")
    p = subprocess.run([LEAN, "--stdin"], input=text, capture_output=True, text=True, env=env,
                       cwd=HERE)
    return p.returncode, p.stdout + p.stderr


def axioms_by_theorem(output):
    out = {}
    for m in re.finditer(r"'(\w+)' (?:depends on axioms: \[([^\]]*)\]|does not depend on any axioms)",
                         output):
        out[m.group(1)] = sorted(a.strip() for a in m.group(2).split(",")) if m.group(2) else []
    return out


def lean_report():
    text = SOURCE.read_text()
    code, output = compile_text(text)
    theorems = re.findall(r"^theorem (\w+)", text, re.M)
    axioms = axioms_by_theorem(output)
    used = sorted({a for v in axioms.values() for a in v})
    muts = []
    for name, old, new, meaning in MUTATIONS:
        assert text.count(old) == 1, name
        mcode, mout = compile_text(text.replace(old, new))
        muts.append({"target": name, "meaning": meaning, "rejected": mcode != 0,
                     "first_error": next((ln for ln in mout.splitlines() if "error" in ln), "")[:200]})
    return {
        "lean": LEAN.split("/toolchains/")[1].split("/")[0],
        "file": SOURCE.name,
        "compiles": code == 0,
        "warnings": output.count("warning"),
        "errors": output.count("error"),
        "sorry": len(re.findall(r"\bsorry\b", text)),
        "native_decide": "native_decide" in text,
        "imports": re.findall(r"^import (\S+)", text, re.M),
        "theorems": theorems,
        "theorem_count": len(theorems),
        "axioms_by_theorem": axioms,
        "axioms_used": used,
        "axioms_allowed": set(used) <= ALLOWED_AXIOMS and set(axioms) == set(theorems),
        "mutations": muts,
        "mutations_rejected": sum(m["rejected"] for m in muts),
    }


def main():
    rep = lean_report()
    (HERE / "lean_check.json").write_text(json.dumps(rep, indent=1, ensure_ascii=False,
                                                     allow_nan=False) + "\n")
    print(json.dumps({k: v for k, v in rep.items() if k not in ("axioms_by_theorem", "mutations")}))
    print([(m["target"], m["rejected"]) for m in rep["mutations"]])


if __name__ == "__main__":
    main()
