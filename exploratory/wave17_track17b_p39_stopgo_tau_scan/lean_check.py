"""Compile lean/Track17B.lean, record status and axioms, and run live mutations that must break it.

Pattern of the Wave 16 X16B lean_check.py (commit dd4807d), rewritten: mutated sources are
piped to `lean --stdin`, so the committed file is never modified.
Writes results/lean_check.json.
"""
from __future__ import annotations

import json
import os
import re
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
SRC = HERE / "lean" / "Track17B.lean"
ENV = dict(os.environ, ELAN_OFFLINE="1", OMP_NUM_THREADS="2")
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}


def mutations(text):
    out = []
    out.append(("P39 tau_* 84 -> 85 in the headline lower bound",
                "    (84 : Rat) / 1 ≤ q_P39", "    (85 : Rat) / 1 ≤ q_P39", "P39_tau_lower"))
    m = re.search(r"def J_P39 : List Int := \[(\d+),", text)
    out.append(("P39 J_* first entry +1", f"def J_P39 : List Int := [{m.group(1)},",
                f"def J_P39 : List Int := [{int(m.group(1)) + 1},", "P39_value"))
    m = re.search(r"refine ⟨(\d+) \* L0", text)
    out.append(("P39 certificate mu_0 + 1", f"refine ⟨{m.group(1)} * L0", f"refine ⟨{int(m.group(1)) + 1} * L0",
                "P39_certificate"))
    out.append(("x.x = 148 -> 149", "dot tx3 (matVec GL tx3) = 9 * 148", "dot tx3 (matVec GL tx3) = 9 * 149",
                "x_square"))
    m = re.search(r"def tx3 : List Int := \[(-?\d+),", text)
    out.append(("tx3 first entry + 1", f"def tx3 : List Int := [{m.group(1)},",
                f"def tx3 : List Int := [{int(m.group(1)) + 1},", "x_minus_SQ_third / x_in_Ldual"))
    for tau, tag in re.findall(r"    \((\d+) : Rat\) / 1 ≤ q_(KS\w+) ", text):
        out.append((f"{tag} tau_* {tau} -> {int(tau) + 1}", f"    ({tau} : Rat) / 1 ≤ q_{tag}",
                    f"    ({int(tau) + 1} : Rat) / 1 ≤ q_{tag}", f"{tag}_tau_lower"))
    return out


def run_lean(src_text=None):
    if src_text is None:
        r = subprocess.run([LEAN, "-DwarningAsError=true", str(SRC)], cwd=SRC.parent, env=ENV,
                           capture_output=True, text=True)
    else:
        r = subprocess.run([LEAN, "-DwarningAsError=true", "--stdin"], cwd=SRC.parent, env=ENV,
                           input=src_text, capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def main():
    text = SRC.read_text()
    rc, out = run_lean()
    axioms = {}
    for m in re.finditer(r"'Track17B\.(\w+)' depends on axioms: \[(.*?)\]", out):
        axioms[m.group(1)] = sorted(a.strip() for a in m.group(2).split(","))
    for m in re.finditer(r"'Track17B\.(\w+)' does not depend on any axioms", out):
        axioms[m.group(1)] = []
    theorems = re.findall(r"^theorem (\w+)", text, re.M)
    union = sorted(set(a for v in axioms.values() for a in v))
    base = dict(exit=rc, errors=len(re.findall(r"error:", out)), warnings=len(re.findall(r"warning:", out)),
                theorem_count=len(theorems), theorems=theorems,
                sorry=len(re.findall(r"\bsorry\b", text)), native_decide=text.count("native_decide"),
                imports=re.findall(r"^import .*", text, re.M), axioms=axioms, axioms_union=union,
                axioms_ok=set(union) <= ALLOWED, printed_axioms_for_all=set(axioms) == set(theorems),
                version=subprocess.check_output([LEAN, "--version"], text=True).strip())
    muts = []
    for label, old, new, target in mutations(text):
        assert text.count(old) == 1, (label, text.count(old))
        mrc, mout = run_lean(text.replace(old, new, 1))
        muts.append(dict(mutation=label, target=target, exit=mrc, broke=(mrc != 0 and "error" in mout)))
    res = dict(file="lean/Track17B.lean", base=base, mutations=muts,
               live_mutations=sum(m["broke"] for m in muts), total_mutations=len(muts))
    os.makedirs(HERE / "results", exist_ok=True)
    (HERE / "results" / "lean_check.json").write_text(json.dumps(res, indent=1, allow_nan=False) + "\n")
    print(json.dumps(dict(exit=rc, errors=base["errors"], warnings=base["warnings"], theorems=len(theorems),
                          sorry=base["sorry"], axioms=union, axioms_ok=base["axioms_ok"],
                          all_printed=base["printed_axioms_for_all"],
                          live=f"{res['live_mutations']}/{res['total_mutations']}"), indent=1))


if __name__ == "__main__":
    main()
