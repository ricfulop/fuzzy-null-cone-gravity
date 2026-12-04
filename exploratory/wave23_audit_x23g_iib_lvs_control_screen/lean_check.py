"""Compile X23GAudit.lean, collect axioms, and run live mutations (each must fail to compile).

python3 -I -B lean_check.py     writes outputs/lean_verification.json
Mutations are piped to `lean --stdin`; no temporary files are written.
"""
import json
import os
import re
import subprocess
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}
ENV = dict(os.environ, ELAN_OFFLINE="1")

# (theorem, old text, new text): each replacement makes a true statement false
MUTATIONS = [
    ("dP5_pair_pass_at_1101", "lowerOK 4 2 1101 1 8 1 = true", "lowerOK 4 2 1100 1 8 1 = true"),
    ("appA_u_gt_2_1887", "lowerOK 9 1 420 1 (21887 ^ 3)", "lowerOK 9 1 420 1 (21889 ^ 3)"),
    ("ks_low_charge_chi_hat", "2 * (0 + 0)) = -960", "2 * (0 + 0)) = -959"),
    ("ks_refined_shortfall_factor_7", "3 * 24 * 7 = 2 * 252 ∧ 3 * 24 < 2 * 252",
     "3 * 24 * 7 = 2 * 252 ∧ 3 * 169 < 2 * 252"),
    ("appA_cover_budget", "36 / 6 + 4 / 2 + 36 / 3 = 20", "36 / 6 + 4 / 2 + 36 / 3 = 19"),
]


def run(text):
    r = subprocess.run([LEAN, "--stdin"], input=text, capture_output=True, text=True, env=ENV)
    return r.returncode, r.stdout + r.stderr


def check():
    src = (HERE / "X23GAudit.lean").read_text()
    rc, out = run(src)
    names = re.findall(r"^theorem (\S+)", src, flags=re.M)
    axioms = set()
    for m in re.finditer(r"'X23G\.(\S+)' depends on axioms: \[([^\]]*)\]", out):
        axioms |= {a.strip() for a in m.group(2).split(",") if a.strip()}
    no_ax = len(re.findall(r"does not depend on any axioms", out))
    muts = []
    for thm, old, new in MUTATIONS:
        if src.count(old) != 1:
            raise SystemExit(f"mutation anchor not unique for {thm}")
        mrc, mout = run(src.replace(old, new))
        muts.append({"theorem": thm, "replace": old, "with": new, "returncode": mrc,
                     "error_reported": "error" in mout})
    version = subprocess.check_output([LEAN, "--version"], text=True, env=ENV).strip()
    return {
        "lean_version": version, "file": "X23GAudit.lean", "returncode": rc,
        "theorems": len(names), "theorems_without_axioms": no_ax,
        "axioms": sorted(axioms), "axioms_allowed": axioms <= ALLOWED,
        "warnings": out.count("warning"), "errors": out.count("error"),
        "sorry": src.count("sorry"), "native_decide": src.count("native_decide"),
        "mutations": muts,
        "mutations_live": sum(m["returncode"] != 0 and m["error_reported"] for m in muts),
    }


if __name__ == "__main__":
    res = check()
    (HERE / "outputs").mkdir(exist_ok=True)
    (HERE / "outputs" / "lean_verification.json").write_text(
        json.dumps(res, indent=1, sort_keys=True, allow_nan=False) + "\n")
    print(json.dumps({k: v for k, v in res.items() if k != "mutations"}, sort_keys=True))
