"""Compile lean/AuditX23C.lean, check axioms/warnings/sorry, and run live mutations.

Each mutation alters one certified number; the mutated source is piped to `lean --stdin`
and must fail with an error. Writes outputs/lean_validation.json (no timings, so reruns are
byte-identical).
"""

import json
import os
from pathlib import Path
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
SOURCE = HERE / "lean" / "AuditX23C.lean"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
THEOREMS = ["topologyChecks", "lefschetzSplit", "so8Tadpole", "sp1Tadpole", "visibleAndBudget",
            "extChecks", "oddLatticeChecks"]

# (name, old, new): each 'old' occurs exactly once in the source
MUTATIONS = [
    ("D5_cube_20_to_21", "cube D5 = 20 ∧", "cube D5 = 21 ∧"),
    ("bare_E3_ext_claimed_to_vanish", "= [0, 8, 8, 0]", "= [0, 8, 0, 0]"),
    ("odd_root_count_24_to_23", "roots.length = 24", "roots.length = 23"),
    ("so8_tadpole_48_to_47", "-24 * (48 + 16 * n2", "-24 * (47 + 16 * n2"),
    ("net_budget_40_to_41", "= -24 * 40 :=", "= -24 * 41 :="),
    ("sp1_ext_20_to_19", "= [0, 20, 20, 0]", "= [0, 19, 20, 0]"),
]


def env():
    return {**os.environ, "ELAN_OFFLINE": "1"}


def strip_comments(text):
    text = re.sub(r"/-.*?-/", "", text, flags=re.S)
    return re.sub(r"--[^\n]*", "", text)


def compile_text(text):
    proc = subprocess.run([LEAN, "--stdin"], input=text, capture_output=True, text=True,
                          env=env(), cwd=SOURCE.parent)
    return proc.returncode, proc.stdout + proc.stderr


def run():
    if os.getloadavg()[0] > 16:
        raise RuntimeError("load above 16; retry later")
    text = SOURCE.read_text()
    code_only = strip_comments(text)
    rc, out = compile_text(text)
    axioms = {}
    for name in THEOREMS:
        m = re.search(r"'AuditX23C\.%s' (?:depends on axioms: \[([^\]]*)\]|does not depend on any axioms)"
                      % name, out)
        axioms[name] = sorted(a.strip() for a in m.group(1).split(",")) if (m and m.group(1)) else []
        if m is None:
            axioms[name] = None
    mutations = []
    for name, old, new in MUTATIONS:
        if text.count(old) != 1:
            raise ValueError("mutation anchor not unique: %s" % name)
        mrc, mout = compile_text(text.replace(old, new))
        mutations.append({"name": name, "old": old, "new": new, "exit_code_nonzero": mrc != 0,
                          "error_reported": "error" in mout})
    return {
        "lean_binary": LEAN, "file": "lean/AuditX23C.lean",
        "compile_exit_code": rc,
        "errors": out.count("error"), "warnings": out.count("warning"),
        "sorry_in_code": "sorry" in code_only, "native_decide_in_code": "native_decide" in code_only,
        "theorems": THEOREMS, "axioms": axioms,
        "axioms_within_standard_set": all(v is not None and set(v) <= ALLOWED_AXIOMS
                                          for v in axioms.values()),
        "mutations": mutations,
        "live_mutations": sum(1 for m in mutations if m["exit_code_nonzero"] and m["error_reported"]),
        "covers": ["Model I topology from the diagonal kappa and c2 (D5^3, c2.D5, chi(D5), dP5, L, h21, h11)",
                   "Lefschetz split (h21+, h21-) = (7, 45)",
                   "SO(8) covering tadpole closed form for nb in {0,1}, all n2, n3, n4",
                   "Sp(1) covering tadpole closed form for all mb, m2",
                   "visible fractional-brane sum (rank 0, c1, K.c1 = 0, ch2 = 8) and net budget 40",
                   "Ext dimensions (0,8,8,0) bare E3 and (0,20,20,0) Sp(1) E3 from the cohomology table",
                   "24 odd roots of D4(-1) in the box [-1,1]^6, chi(O(f)) = 0, Gram det 4"],
        "not_covered": ["toric intersection numbers and line-bundle cohomology (Python, exact)",
                        "h^0(T_S(1)) = 10 (mod-p rank, Python)",
                        "box completeness of the root list (Cauchy-Schwarz, report)",
                        "every floating-point statement"],
    }


def main():
    out = run()
    (HERE / "outputs" / "lean_validation.json").write_text(
        json.dumps(out, indent=1, sort_keys=True, allow_nan=False, ensure_ascii=False) + "\n")
    return out


if __name__ == "__main__":
    res = main()
    print(json.dumps({k: res[k] for k in ("compile_exit_code", "errors", "warnings", "sorry_in_code",
                                          "axioms_within_standard_set", "live_mutations")}))
    sys.exit(0 if res["compile_exit_code"] == 0 and res["live_mutations"] >= 3 else 1)
