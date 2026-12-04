"""Compile X16BAudit.lean, record its status and axioms, and run live mutations that must break it.

Usage: python3 lean_check.py      (writes lean_check.json in this folder)
Each mutation is compiled from a copy in a temporary directory; the folder copy is never modified.
"""
from __future__ import annotations

import json
import os
import re
import subprocess
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
SRC = HERE / "X16BAudit.lean"
ENV = dict(os.environ, ELAN_OFFLINE="1", OMP_NUM_THREADS="2")
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}

MUTATIONS = [
    ("J_* last entry 6 -> 5", "def jStar : List Int := [1, 1, 3, 1, 3, 3, 4, 6]",
     "def jStar : List Int := [1, 1, 3, 1, 3, 3, 4, 5]", "jStar_tight"),
    ("Mori-interior weight mu_0 25 -> 24", "def mu : List Int := [25, 17,", "def mu : List Int := [24, 17,",
     "kbar_jStar_interior"),
    ("Q coefficient of x7^2: -2 -> -3", "    - 12 * x6 * x6 + 12 * x6 * x7 - 2 * x7 * x7\n\n/-!",
     "    - 12 * x6 * x6 + 12 * x6 * x7 - 3 * x7 * x7\n\n/-!", "certificate"),
    ("unit-stretch threshold 26 -> 85", "(h8 : 1 ≤ j1) (h9 : 1 ≤ j0) : ¬ (Q j0 j2 j4 j6 j7 / 2 ≤ 26)",
     "(h8 : 1 ≤ j1) (h9 : 1 ≤ j0) : ¬ (Q j0 j2 j4 j6 j7 / 2 ≤ 85)", "unit_stretch_excluded"),
    ("copositive term 8 L0^2 -> 7 L0^2 in certificate", "      + 4 * (L8 * L9), by grind, psum_nonneg",
     "      + 4 * (L8 * L9) - L0 * L0, by grind, psum_nonneg", "certificate"),
    ("tadpole N_D3 22 -> 21", "(93 : Int) - 5 = 4 * 22", "(93 : Int) - 5 = 4 * 21", "tadpole"),
    ("hypercharge 6Y of Q 1 -> 2", "[(1, 1, 1, 1, 0), (2, 0, -4", "[(1, 1, 2, 1, 0), (2, 0, -4", "z6_rule_fields"),
    ("window decimal 5564 -> 5563", "13 * 10 ^ 8 < 5564 * 5564 * 42", "13 * 10 ^ 8 < 5563 * 5563 * 42",
     "window_decimal"),
]


def compile_file(path: Path):
    r = subprocess.run([LEAN, "-DwarningAsError=true", str(path)], cwd=path.parent, env=ENV,
                       capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def main():
    text = SRC.read_text()
    rc, out = compile_file(SRC)
    axioms = {}
    for m in re.finditer(r"'X16B\.(\w+)' depends on axioms: \[(.*?)\]", out):
        axioms[m.group(1)] = sorted(a.strip() for a in m.group(2).split(","))
    for m in re.finditer(r"'X16B\.(\w+)' does not depend on any axioms", out):
        axioms[m.group(1)] = []
    theorems = re.findall(r"^theorem (\w+)", text, re.M)
    union = sorted(set(a for v in axioms.values() for a in v))
    base = dict(exit=rc, errors=out.count("error:"), warnings=out.count("warning:"),
                theorem_count=len(theorems), theorems=theorems,
                sorry=len(re.findall(r"\bsorry\b", text)), native_decide=text.count("native_decide"),
                imports=re.findall(r"^import .*", text, re.M), axioms=axioms, axioms_union=union,
                axioms_ok=set(union) <= ALLOWED_AXIOMS, printed_axioms_for_all=set(axioms) == set(theorems),
                version=subprocess.check_output([LEAN, "--version"], text=True).strip())
    muts = []
    with tempfile.TemporaryDirectory() as td:
        for label, old, new, target in MUTATIONS:
            assert text.count(old) == 1, (label, text.count(old))
            p = Path(td) / "X16BAudit.lean"
            p.write_text(text.replace(old, new, 1))
            mrc, mout = compile_file(p)
            first = re.search(r"X16BAudit\.lean:(\d+):\d+: error", mout)
            muts.append(dict(mutation=label, target_theorem=target, exit=mrc, broke=mrc != 0,
                             first_error_line=int(first.group(1)) if first else None))
            p.unlink()
    res = dict(file=SRC.name, base=base, mutations=muts, live_mutations=sum(m["broke"] for m in muts))
    (HERE / "lean_check.json").write_text(json.dumps(res, indent=1, allow_nan=False) + "\n")
    print(json.dumps(dict(base={k: base[k] for k in ("exit", "errors", "warnings", "theorem_count", "sorry",
                                                     "axioms_union", "axioms_ok", "printed_axioms_for_all")},
                          live=res["live_mutations"], muts=[(m["mutation"], m["broke"]) for m in muts]), indent=1))


if __name__ == "__main__":
    main()
