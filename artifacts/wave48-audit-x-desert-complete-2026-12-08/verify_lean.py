"""Compile lean/XDesertSelection.lean (pure Init, Lean 4.36.0), record axioms, run mutants.

Usage:
  python3 -B verify_lean.py          # compile, mutate, write results/lean_status.json
  python3 -B verify_lean.py --check  # recompute and compare exactly with the JSON

The Lean binary is taken from $XDESERT_LEAN, else ~/.elan/toolchains/leanprover--lean4---v4.36.0,
else ~/.elan/bin/lean, else PATH. Each mutant is piped to `lean -j1 --stdin`; it counts as
killed when the exit code is nonzero and "error" appears in the output.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEAN_FILE = HERE / "lean" / "XDesertSelection.lean"
OUT = HERE / "results" / "lean_status.json"
NAMESPACE = "XDesertSelection"

# (label, old, new): each old string must occur exactly once in the source.
MUTATIONS = [
    ("T1_6_to_4",
     "theorem t1_z6z3_dB_mod3 (b l : Int) (h6 : 6 ∣ b - l)",
     "theorem t1_z6z3_dB_mod3 (b l : Int) (h6 : 4 ∣ b - l)"),
    ("T1_z3_to_z2",
     "(h6 : 6 ∣ b - l) (h3 : 3 ∣ l) : 3 ∣ b := by",
     "(h6 : 6 ∣ b - l) (h3 : 2 ∣ l) : 3 ∣ b := by"),
    ("T1_conclusion_3_to_6",
     "(h3 : 3 ∣ l) : 3 ∣ b := by\n  omega\n\n/-- T1 corollary",
     "(h3 : 3 ∣ l) : 6 ∣ b := by\n  omega\n\n/-- T1 corollary"),
    ("T1_drop_z3_hypothesis",
     "theorem t1_z6z3_dB_not_pm1_pm2 (b l : Int) (h6 : 6 ∣ b - l) (h3 : 3 ∣ l) :",
     "theorem t1_z6z3_dB_not_pm1_pm2 (b l : Int) (h6 : 6 ∣ b - l) :"),
    ("T1_cor_2_to_3",
     "b ≠ 1 ∧ b ≠ -1 ∧ b ≠ 2 ∧ b ≠ -2 := by\n  omega\n\n/-- T1 sharpness",
     "b ≠ 1 ∧ b ≠ -1 ∧ b ≠ 3 ∧ b ≠ -2 := by\n  omega\n\n/-- T1 sharpness"),
    ("T1_sharp_6_divides",
     "b = -3 ∧ ¬ (6 ∣ b) ∧ b - l ≠ 0",
     "b = -3 ∧ ¬ (3 ∣ b) ∧ b - l ≠ 0"),
    ("T2_bl_shift",
     "theorem t2_u1z3_dB_mod3 (b l : Int) (hBL : b = l)",
     "theorem t2_u1z3_dB_mod3 (b l : Int) (hBL : b = l + 1)"),
    ("T3_uv_32_to_34",
     "(hpar : (q + nl) % 2 = 0) :\n    32 ≤ 3 * q + 3 * nl + 2 * ns ∧ 30 ≤ 3 * q + 3 * nl := by\n  omega\n\n/-- T3 for U(1)",
     "(hpar : (q + nl) % 2 = 0) :\n    34 ≤ 3 * q + 3 * nl + 2 * ns ∧ 30 ≤ 3 * q + 3 * nl := by\n  omega\n\n/-- T3 for U(1)"),
    ("T3_postvev_30_to_31",
     "32 ≤ 3 * q + 3 * nl + 2 * ns ∧ 30 ≤ 3 * q + 3 * nl := by\n  omega\n\n/-- T3 sharpness",
     "32 ≤ 3 * q + 3 * nl + 2 * ns ∧ 31 ≤ 3 * q + 3 * nl := by\n  omega\n\n/-- T3 sharpness"),
    ("T3_drop_parity",
     "(hl1 : l ≤ nl + 2 * ns) (hl2 : -l ≤ nl + 2 * ns)\n    (hpar : (q + nl) % 2 = 0) :\n    32 ≤ 3 * q + 3 * nl + 2 * ns ∧ 30 ≤ 3 * q + 3 * nl := by\n  omega\n\n/-- T3 for U(1)",
     "(hl1 : l ≤ nl + 2 * ns) (hl2 : -l ≤ nl + 2 * ns) :\n    32 ≤ 3 * q + 3 * nl + 2 * ns ∧ 30 ≤ 3 * q + 3 * nl := by\n  omega\n\n/-- T3 for U(1)"),
    ("T3_flip_quark_bound",
     "(h6 : 6 ∣ b - l)\n    (hq1 : 3 * b ≤ q) (hq2 : -(3 * b) ≤ q)",
     "(h6 : 6 ∣ b - l)\n    (hq1 : 3 * b ≤ q) (hq2 : -(3 * b) ≥ q)"),
    ("T3_sharp_32_to_30",
     "3 * q + 3 * nl + 2 * ns = 32 ∧ 3 * q + 3 * nl = 30 :=",
     "3 * q + 3 * nl + 2 * ns = 30 ∧ 3 * q + 3 * nl = 30 :="),
    ("T4_w16_dc_6_to_5",
     "def w16 : List Int := [0, 3, 6, 0, 0, 1, 0, -1]",
     "def w16 : List Int := [0, 3, 5, 0, 0, 1, 0, -1]"),
    ("T4_w16_sigma_sign",
     "def w16 : List Int := [0, 3, 6, 0, 0, 1, 0, -1]",
     "def w16 : List Int := [0, 3, 6, 0, 0, 1, 0, 1]"),
    ("T4_w16_twodim_32_to_30",
     "twoDim w16 = 32 ∧",
     "twoDim w16 = 30 ∧"),
    ("T4_hypercharge_uc",
     "def y6 : List Int := [1, -4, 2, -3, 6, 0, 3, 0]",
     "def y6 : List Int := [1, -3, 2, -3, 6, 0, 3, 0]"),
    ("T4_sigma_lepton_number",
     "def lt : List Int := [0, 0, 0, 1, -1, -1, 0, 2]",
     "def lt : List Int := [0, 0, 0, 1, -1, -1, 0, 1]"),
    ("T4b_w17_no_derivative",
     "nL w17 = 9 ∧ nR w17 = 1 ∧ twoDim w17 = 36",
     "nL w17 = 9 ∧ nR w17 = 1 ∧ twoDim w17 = 34"),
    ("T4b_derivative_rule_removed",
     "(if nL c % 2 = 1 ∧ nR c % 2 = 1 then 2 else 0)",
     "(if nL c % 2 = 1 ∧ nR c % 2 = 1 then 0 else 0)"),
    ("T4c_wsm_ec_to_nuc",
     "def wsm : List Int := [0, 4, 5, 0, 1, 0, 0, -1]",
     "def wsm : List Int := [0, 4, 5, 0, 0, 1, 0, -1]"),
    ("T5_ratio_digit",
     "(3000000000000 : Nat) * 3000000000000 = 100",
     "(4000000000000 : Nat) * 3000000000000 = 100"),
    ("T5_values_50_to_51",
     "(k2 = 2 ∧ y2 = 50)",
     "(k2 = 2 ∧ y2 = 51)"),
    ("T5_pi_bound_176_over_7",
     "(hpi : 7 * pn < 22 * pd)",
     "(hpi : 7 * pn < 176 * pd)"),
    ("T5_y2_100_to_40",
     "(k2 y2 : Nat) (hk : k2 = 1 ∨ k2 = 2 ∨ k2 = 4) (hy : y2 * k2 = 100) :\n    4 * pn < y2 * pd",
     "(k2 y2 : Nat) (hk : k2 = 1 ∨ k2 = 2 ∨ k2 = 4) (hy : y2 * k2 = 40) :\n    4 * pn < y2 * pd"),
    ("T5_flip_inequality",
     "    4 * pn < y2 * pd := by",
     "    y2 * pd < 4 * pn := by"),
    ("T5_pi_22_over_7_to_3",
     "0 < pd ∧ 7 * pn < 22 * pd ∧ 314 * pd ≤ 100 * pn",
     "0 < pd ∧ 7 * pn < 21 * pd ∧ 314 * pd ≤ 100 * pn"),
    ("T5_margin_87_to_88",
     "25 * 7 - 88 * 1 = (87 : Int)",
     "25 * 7 - 88 * 1 = (88 : Int)"),
]


def find_lean() -> str:
    env = os.environ.get("XDESERT_LEAN")
    if env:
        return env
    pinned = Path.home() / ".elan" / "toolchains" / "leanprover--lean4---v4.36.0" / "bin" / "lean"
    if pinned.is_file():
        return str(pinned)
    elan = Path.home() / ".elan" / "bin" / "lean"
    if elan.is_file():
        return str(elan)
    found = shutil.which("lean")
    if found:
        return found
    raise RuntimeError("Lean 4.36.0 binary not found")


def run_lean(binary: str, source: str) -> subprocess.CompletedProcess:
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    cmd = ["nice", "-n", "10", binary, "-j1", "--stdin"] if shutil.which("nice") else [binary, "-j1", "--stdin"]
    return subprocess.run(cmd, input=source, text=True, capture_output=True, env=env, timeout=600)


def strip_comments(src: str) -> str:
    src = re.sub(r"/-.*?-/", "", src, flags=re.S)
    return re.sub(r"--[^\n]*", "", src)


def theorem_names(src: str) -> list[str]:
    return re.findall(r"^theorem\s+([A-Za-z0-9_']+)", strip_comments(src), flags=re.M)


def build() -> dict:
    binary = find_lean()
    with open(LEAN_FILE, encoding="utf-8") as fh:
        src = fh.read()
    code = strip_comments(src)
    names = theorem_names(src)
    ver = subprocess.run([binary, "--version"], text=True, capture_output=True).stdout.strip()
    m = re.search(r"version (\d+\.\d+\.\d+)", ver)
    lean_version = m.group(1) if m else ver

    base = run_lean(binary, src)
    out = base.stdout + base.stderr
    warnings = len(re.findall(r"\bwarning\b", out))
    errors = len(re.findall(r"\berror\b", out))

    lines = src.rstrip("\n").split("\n")
    assert lines[-1].strip() == f"end {NAMESPACE}"
    driver = "\n".join(lines[:-1]) + "\n" + "".join(f"#print axioms {n}\n" for n in names) + f"end {NAMESPACE}\n"
    ax = run_lean(binary, driver)
    axioms = {}
    for n in names:
        mm = re.search(rf"'{NAMESPACE}\.{n}' depends on axioms: \[([^\]]*)\]", ax.stdout)
        if mm:
            axioms[n] = sorted(a.strip() for a in mm.group(1).split(","))
        elif f"'{NAMESPACE}.{n}' does not depend on any axioms" in ax.stdout:
            axioms[n] = []
        else:
            axioms[n] = ["UNRESOLVED"]
    all_axioms = sorted({a for v in axioms.values() for a in v})

    muts = []
    for label, old, new in MUTATIONS:
        occ = src.count(old)
        if occ != 1:
            muts.append({"label": label, "applied": False, "occurrences": occ, "killed": False})
            continue
        r = run_lean(binary, src.replace(old, new))
        text = r.stdout + r.stderr
        killed = bool(r.returncode != 0 and "error" in text)
        muts.append({"label": label, "applied": True, "occurrences": 1, "killed": killed})
    killed = sum(1 for x in muts if x["killed"])

    with open(LEAN_FILE, "rb") as fh:
        sha = hashlib.sha256(fh.read()).hexdigest()
    return {
        "file": "lean/XDesertSelection.lean",
        "file_sha256": sha,
        "lean_version": lean_version,
        "compile_returncode": base.returncode,
        "compile_errors": errors,
        "theorems": len(names),
        "theorem_names": names,
        "sorry": len(re.findall(r"\bsorry\b", code)),
        "admit": len(re.findall(r"\badmit\b", code)),
        "warnings": warnings,
        "import_statements": len(re.findall(r"^\s*import\b", code, flags=re.M)),
        "axiom_declarations": len(re.findall(r"^\s*axiom\b", code, flags=re.M)),
        "axioms": axioms,
        "axioms_union": all_axioms,
        "axioms_within_standard": set(all_axioms) <= {"propext", "Classical.choice", "Quot.sound"},
        "mutations": muts,
        "mutations_total": len(muts),
        "mutations_killed": killed,
        "all_mutations_rejected": bool(killed == len(muts) and all(x["applied"] for x in muts)),
        "pi_hypothesis": "t5_exceeds_four_pi assumes pi < 22/7 as 7 pn < 22 pd (not proved)",
    }


def dumps(obj) -> str:
    return json.dumps(obj, sort_keys=True, indent=1, allow_nan=False) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args(argv)
    rec = build()
    text = dumps(rec)
    ok = (rec["compile_returncode"] == 0 and rec["theorems"] > 0 and rec["sorry"] == 0
          and rec["warnings"] == 0 and rec["import_statements"] == 0 and rec["all_mutations_rejected"]
          and rec["axioms_within_standard"])
    if args.check:
        if not OUT.is_file():
            print("missing", OUT.name)
            return 1
        with open(OUT, encoding="utf-8") as fh:
            old = fh.read()
        if old != text:
            print("MISMATCH lean_status.json")
            return 1
        print("verify_lean --check OK" if ok else "verify_lean --check: record matches but gate fails")
        return 0 if ok else 1
    OUT.parent.mkdir(exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as fh:
        fh.write(text)
    print(f"theorems={rec['theorems']} warnings={rec['warnings']} sorry={rec['sorry']} "
          f"mutants={rec['mutations_killed']}/{rec['mutations_total']}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.dont_write_bytecode = True
    raise SystemExit(main())
