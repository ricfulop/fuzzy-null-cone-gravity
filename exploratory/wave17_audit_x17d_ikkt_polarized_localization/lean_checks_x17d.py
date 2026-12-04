"""Compile X17DAudit.lean (Lean 4.36.0, pure Init, ELAN_OFFLINE=1), collect #print axioms, and run live
mutations through `lean --stdin` (no temp files).  Each mutation must make the compiler fail with an
error located inside the mutated theorem.  Writes results/lean_results.json.
"""
from __future__ import annotations

import json
import os
import re
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}
SOURCE = os.path.join(HERE, "X17DAudit.lean")
MUTATIONS = [
    ("sum5", "(7166694567605131511, 139810594315392000000)", "(7166694567605131512, 139810594315392000000)"),
    ("h_values", "qeq (hBlock 5) (10648, 10985)", "qeq (hBlock 5) (10649, 10985)"),
    ("divisor_targets", "qeq (divisorTarget 6) (25, 18)", "qeq (divisorTarget 6) (25, 17)"),
    ("partition_counts", "= (2, 3, 5, 7, 11)", "= (2, 3, 5, 7, 12)"),
    ("eq_4_53_constants", "qeq (49, 3) (49, 4) = false", "qeq (49, 3) (49, 4) = true"),
]


def theorem_span(src, name):
    start = src.index(f"theorem {name} ")
    nxt = src.find("\ntheorem ", start + 1)
    end = nxt if nxt >= 0 else src.index("#print axioms")
    return src[:start].count("\n") + 1, src[:end].count("\n") + 1


def run():
    env = dict(os.environ, ELAN_OFFLINE="1")
    version = subprocess.run([LEAN, "--version"], capture_output=True, text=True, env=env, check=True).stdout.strip()
    with open(SOURCE) as fh:
        src = fh.read()
    clean = subprocess.run([LEAN, SOURCE], capture_output=True, text=True, env=env)
    out = clean.stdout + clean.stderr
    theorems = re.findall(r"^theorem (\w+)", src, flags=re.M)
    axioms = sorted({a.strip() for line in re.findall(r"depends on axioms: \[(.*?)\]", out) for a in line.split(",")})
    no_axiom = re.findall(r"'X17DAudit\.(\w+)' does not depend on any axioms", out)
    reported = set(re.findall(r"'X17DAudit\.(\w+)'", out))
    muts = []
    for thm, old, new in MUTATIONS:
        assert src.count(old) == 1, old
        lo, hi = theorem_span(src, thm)
        r = subprocess.run([LEAN, "--stdin"], input=src.replace(old, new), capture_output=True, text=True, env=env)
        log = r.stdout + r.stderr
        lines = [int(m) for m in re.findall(r"<stdin>:(\d+):\d+: error", log)]
        muts.append({"theorem": thm, "replaced": old, "replacement": new, "compiler_exit": r.returncode,
                     "error_lines": lines, "theorem_lines": [lo, hi],
                     "rejected_inside_theorem": r.returncode != 0 and any(lo <= ln <= hi for ln in lines),
                     "compiler_output": log.strip()[:600]})
    return {"lean": LEAN, "version": version, "compiler_exit": clean.returncode, "theorems": theorems,
            "axioms": axioms, "theorems_without_axioms": no_axiom,
            "all_theorems_axiom_checked": reported == set(theorems),
            "axioms_allowed": set(axioms) <= ALLOWED,
            "warnings": out.count("warning:"), "errors": out.count("error:"),
            "sorry": len(re.findall(r"\bsorry\b", src)), "native_decide": len(re.findall(r"native_decide", src)),
            "imports": re.findall(r"^import (.+)$", src, flags=re.M),
            "mutations": muts, "compiler_output": out}


if __name__ == "__main__":
    res = run()
    with open(os.path.join(HERE, "results", "lean_results.json"), "w") as fh:
        json.dump(res, fh, indent=1, allow_nan=False)
    print(json.dumps({k: v for k, v in res.items() if k not in ("compiler_output", "mutations")}, indent=1))
    for m in res["mutations"]:
        print(m["theorem"], m["compiler_exit"], m["error_lines"], m["theorem_lines"], m["rejected_inside_theorem"])
