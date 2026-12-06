"""Compile lean/W26D_Cert.lean (Lean 4.36.0, pure Init), audit axioms and sorry, and run the
live mutation sweep. Mutated sources go to `lean --stdin`; no temporary files are written.

Usage: python3 -B lean_check.py [--write]   (--write stores results/lean_certificate.json)
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import subprocess
import sys
from pathlib import Path

LANE_DIR = Path(__file__).resolve().parent
LEAN_FILE = LANE_DIR / "lean" / "W26D_Cert.lean"
OUT = LANE_DIR / "results" / "lean_certificate.json"
LEAN_REL = Path(".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
STANDARD_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}

# (id, old text, new text): each mutation must make the file fail to compile.
MUTATIONS = [
    ("L01_runaway_threshold", "(hx : 0 < x) (hc : -1 ≤ c) : N c x < 0", "(hx : 0 < x) (hc : -2 ≤ c) : N c x < 0"),
    ("L02_strong_coupling_bound", "x * x ≤ 2 := by\n  rw [thm_N_factor] at hN", "x * x ≤ 1 := by\n  rw [thm_N_factor] at hN"),
    ("L03_gs_bound", "s < 1 / 50 := by", "s < 1 / 100 := by"),
    ("L04_extra_exponent", "List.replicate 8 (1, 2)", "(1, 3) :: List.replicate 7 (1, 2)"),
    ("L05_dof_26", "2 * (6 + 1) = 14 ∧", "2 * (6 + 1) = 26 ∧"),
    ("L06_N_sign", "def N (c x : Rat) : Rat := -(x * x * x + x * x + (1 + c) * x + (1 + c))",
     "def N (c x : Rat) : Rat := -(x * x * x + x * x + (1 - c) * x + (1 + c))"),
    ("L07_ds_value", "P c x = 2 * x ∧ 0 < P c x", "P c x = 3 * x ∧ 0 < P c x"),
    ("L08_tadpole_hyp", "(h2 : 0 < s2) (hne : s1 ≠ s2)", "(h2 : 0 < s2)"),
    ("L09_flux_threshold", "E * (1 + 2 * a) < 1 / 10 ^ 15", "E * (1 + 2 * a) < 1 / 10 ^ 16"),
    ("L10_max_second_sign", "(hr : x * x = -(1 + c)) : Nd c x < 0", "(hr : x * x = -(1 + c)) : 0 < Nd c x"),
    ("L11_classA_AT", "(hb : AT ≤ 3 / 10)", "(hb : AT ≤ 3)"),
    ("L12_bf_coefficient", "3 / 4 * V0 < lam", "3 / 4 * V0 < lam / 2 + V0"),
]


def lean_bin() -> Path:
    env = os.environ.get("W26D_LEAN")
    if env:
        return Path(env)
    return Path.home() / LEAN_REL


def run_lean(src: str):
    env = dict(os.environ, ELAN_OFFLINE="1")
    p = subprocess.run([str(lean_bin()), "--stdin"], input=src, capture_output=True, text=True,
                       env=env, cwd=str(LANE_DIR))
    return p.returncode, p.stdout + p.stderr


def strip_comments(src: str) -> str:
    src = re.sub(r"/-.*?-/", "", src, flags=re.S)
    return re.sub(r"--[^\n]*", "", src)


def theorem_names(src: str):
    return re.findall(r"^theorem\s+(\S+)", strip_comments(src), flags=re.M)


def audit(full_mutations: bool = True):
    with open(LEAN_FILE, "r", encoding="utf-8") as fh:
        src = fh.read()
    code = strip_comments(src)
    names = theorem_names(src)
    rc, out = run_lean(src)
    warnings = out.count("warning")
    lines = src.rstrip("\n").split("\n")
    assert lines[-1].strip() == "end W26D"
    body = "\n".join(lines[:-1]) + "\n" + "".join(f"#print axioms {n}\n" for n in names) + "end W26D\n"
    rc_ax, out_ax = run_lean(body)
    axioms = {}
    for n in names:
        m = re.search(rf"'W26D\.{re.escape(n)}' (does not depend on any axioms|depends on axioms: \[([^\]]*)\])", out_ax)
        if m is None:
            axioms[n] = None
        elif m.group(2) is None:
            axioms[n] = []
        else:
            axioms[n] = sorted(a.strip() for a in m.group(2).split(","))
    nonstandard = sorted({a for v in axioms.values() if v for a in v} - STANDARD_AXIOMS)
    muts = []
    if full_mutations:
        for mid, old, new in MUTATIONS:
            assert src.count(old) == 1, mid
            mrc, mout = run_lean(src.replace(old, new))
            muts.append({"id": mid, "rc": mrc, "killed": mrc != 0 and "error" in mout})
    res = {
        "lean_file": "lean/W26D_Cert.lean",
        "lean_sha256": hashlib.sha256(src.encode("utf-8")).hexdigest(),
        "lean_version": "4.36.0",
        "imports": len(re.findall(r"^import\s", code, flags=re.M)),
        "compile_rc": rc,
        "warnings": warnings,
        "sorry_count": len(re.findall(r"\bsorry\b", code)),
        "custom_axiom_declarations": len(re.findall(r"^axiom\s", code, flags=re.M)),
        "theorem_count": len(names),
        "theorems": names,
        "axiom_print_rc": rc_ax,
        "axioms_by_theorem": axioms,
        "nonstandard_axioms": nonstandard,
        "sorryAx_present": "sorryAx" in out_ax,
        "mutations": muts,
        "mutations_killed": sum(1 for m in muts if m["killed"]),
        "mutations_total": len(muts),
    }
    res["verified_pass"] = bool(
        rc == 0 and warnings == 0 and res["imports"] == 0 and res["sorry_count"] == 0
        and res["custom_axiom_declarations"] == 0 and rc_ax == 0 and not nonstandard
        and not res["sorryAx_present"] and all(v is not None for v in axioms.values())
        and len(names) >= 12 and (not full_mutations or (len(muts) >= 8 and res["mutations_killed"] == len(muts))))
    return res


def main(argv):
    res = audit(full_mutations=True)
    print(json.dumps({k: v for k, v in res.items() if k not in ("axioms_by_theorem",)}, indent=1))
    if "--write" in argv:
        OUT.parent.mkdir(exist_ok=True)
        with open(OUT, "w", encoding="utf-8") as fh:
            fh.write(json.dumps(res, indent=1, allow_nan=False, sort_keys=True) + "\n")
    return 0 if res["verified_pass"] else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
