"""Compile Audit.lean with pure-Init Lean 4.36.0, list axioms, and check live mutations.

    python3 lean_verify.py         # writes results/lean_status.json

A mutation is live when the mutated copy fails to compile.  Copies are written to a
temporary directory outside this folder and deleted afterwards.
"""
from __future__ import annotations

import json
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
SRC = HERE / "Audit.lean"
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}
MUTATIONS = [
    ("ward target 432 -> 431", "theorem ward_target : 18 * 24 = 432", "theorem ward_target : 18 * 24 = 431"),
    ("scaling FAIL forced BENIGN", "dynamics rev .fail sg rp = .real", "dynamics rev .fail sg rp = .benign"),
    ("measured radial -> COMBINED", "theorem measured_radial : radial true .robust .pass true = .tail",
     "theorem measured_radial : radial true .robust .pass true = .combined"),
    ("real dynamics does not force HOLD", "strategy s l f c p .real q = .d", "strategy s l f c p .real q = .b"),
    ("procedural neutral read as clean", "theorem measured_procedural : procedural true .neutral .clean = .neutral",
     "theorem measured_procedural : procedural true .neutral .clean = .clean"),
    ("reducer: drop REAL clause from dynamics", "if rev = .fail ∨ sc = .fail ∨ sg = .fail then .real",
     "if rev = .fail ∨ sg = .fail then .real"),
]


def run(path):
    env = dict(os.environ, ELAN_OFFLINE="1")
    p = subprocess.run([LEAN, str(path)], capture_output=True, text=True, env=env)
    return p.returncode, p.stdout + p.stderr


def main():
    text = SRC.read_text()
    names = re.findall(r"^theorem (\w+)", text, flags=re.M)
    with tempfile.TemporaryDirectory() as tmp:
        probe = Path(tmp) / "AuditAxioms.lean"
        probe.write_text(text + "\n" + "\n".join(f"#print axioms {n}" for n in names) + "\n")
        code, out = run(probe)
        axioms = set()
        for line in out.splitlines():
            m = re.search(r"depends on axioms: \[(.*)\]", line)
            if m:
                axioms |= {a.strip() for a in m.group(1).split(",") if a.strip()}
        no_axiom_lines = out.count("does not depend on any axioms")
        rc, plain = run(SRC)
        mutations = []
        for label, old, new in MUTATIONS:
            assert text.count(old) == 1, label
            mp = Path(tmp) / "AuditMutant.lean"
            mp.write_text(text.replace(old, new))
            mcode, mout = run(mp)
            mutations.append({"mutation": label, "compiles": mcode == 0,
                              "first_error": next((ln.split("error: ", 1)[-1] for ln in mout.splitlines()
                                                   if "error" in ln), "")[:120]})
    status = {
        "lean": "4.36.0", "file": "Audit.lean", "returncode": rc, "theorems": len(names),
        "warnings": plain.count("warning"), "errors": plain.count("error"),
        "sorry": text.count("sorry"), "native_decide": text.count("native_decide"),
        "imports": re.findall(r"^import .*", text, flags=re.M),
        "axioms": sorted(axioms), "axioms_allowed": axioms <= ALLOWED,
        "theorems_without_axioms": no_axiom_lines,
        "mutations": mutations, "live_mutations": sum(not m["compiles"] for m in mutations),
    }
    status["pass"] = (rc == 0 and status["warnings"] == 0 and status["sorry"] == 0 and status["native_decide"] == 0
                      and not status["imports"] and status["axioms_allowed"] and status["live_mutations"] >= 3)
    (HERE / "results" / "lean_status.json").write_text(json.dumps(status, indent=1, sort_keys=True, allow_nan=False) + "\n")
    print(json.dumps({k: status[k] for k in ("pass", "theorems", "warnings", "axioms", "live_mutations")}))
    return 0 if status["pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
