"""Compile the 21E Lean files (pure Init, Lean 4.36.0), collect theorems and axioms, run the live mutations.

Writes lean_check.json. A mutation is live when the mutated source fails to compile (exit code != 0 and an
error message), fed through `lean --stdin` so no temporary files are written.
"""
import json
import os
import re
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}
FILES = ("Prereg21E.lean", "Bridge21E.lean")

# (file, id, what it breaks, old, new); each old string occurs exactly once in its file.
MUTATIONS = [
    ("Bridge21E.lean", "M1_expansion_weakened", "H > 0 weakened to H >= 0 (H = 0 decouples the sign)",
     "    (hH : 0 < H)\n    (hRho : 0 < rhoD)\n    (hEos : pD = wD * rhoD)\n    (hCons :",
     "    (hH : 0 ≤ H)\n    (hRho : 0 < rhoD)\n    (hEos : pD = wD * rhoD)\n    (hCons :"),
    ("Bridge21E.lean", "M2_second_law_flipped", "B3 entropy production sign flipped",
     "    (hS : 0 ≤ SDot)\n", "    (hS : SDot ≤ 0)\n"),
    ("Bridge21E.lean", "M3_strict_conclusion", "conclusion made strict (false at Lambda)",
     "    0 ≤ rhoD + pD ∧ 0 ≤ 1 + wD := by", "    0 ≤ rhoD + pD ∧ 0 < 1 + wD := by"),
    ("Bridge21E.lean", "M4_template_mismatch", "template no longer equals the true standard density",
     "    (hTmpl : rhoTmpl = rhoS)\n", "    (hTmpl : rhoTmpl = 2 * rhoS)\n"),
    ("Bridge21E.lean", "M5_cpl_endpoint", "CPL endpoint condition w0 + wa replaced by w0 + 2 wa",
     "(-1 ≤ w0 ∧ -1 ≤ w0 + wa) := by\n  constructor\n  · intro h\n    have h1 : -1 ≤ w0 := by",
     "(-1 ≤ w0 ∧ -1 ≤ w0 + 2 * wa) := by\n  constructor\n  · intro h\n    have h1 : -1 ≤ w0 := by"),
    ("Bridge21E.lean", "M6_witness_expansion", "dropExpansion witness with H = +1",
     "  ⟨-1, 1, -2, -2, -3, 1, 3, by decide +kernel⟩", "  ⟨1, 1, -2, -2, -3, 1, 3, by decide +kernel⟩"),
    ("Bridge21E.lean", "M7_exchange_witness", "exchange witness with the template matched (Q cancels)",
     "  ⟨1, 1, -1, -1, -1, -1, 1/2, 0, -1/2, 1, -3, 1/2, 3/2, -2, by decide +kernel⟩",
     "  ⟨1, 1, -1, -1, -1, -1, 1, 0, -2, 1, -3, 1, 0, -2, by decide +kernel⟩"),
    ("Prereg21E.lean", "P1_threshold_edge", "per-cell edge 2.25e-5 replaced by 2.26e-5",
     "meets 225 10000000 ∧ ¬ meets 226 10000000", "meets 226 10000000 ∧ ¬ meets 227 10000000"),
    ("Prereg21E.lean", "P2_program_count", "program multiplicity K = 4 instead of 8",
     "def K : Nat := 8", "def K : Nat := 4"),
    ("Prereg21E.lean", "P3_closed_testing", "kill without Lambda rejection",
     "    adjudicate true true true true false false = .notRejected := by rfl",
     "    adjudicate true true true true false false = .killBridge := by rfl"),
]


def run(source):
    env = dict(os.environ, ELAN_OFFLINE="1")
    p = subprocess.run([LEAN, "--stdin"], input=source, capture_output=True, text=True, env=env, cwd=HERE)
    return p.returncode, p.stdout + p.stderr


def strip_comments(text):
    text = re.sub(r"/-.*?-/", "", text, flags=re.S)
    return re.sub(r"--[^\n]*", "", text)


def check_file(name):
    with (HERE / name).open(encoding="utf-8") as handle:
        src = handle.read()
    code, out = run(src)
    axioms = {}
    for m in re.finditer(r"'([\w.]+)' depends on axioms: \[([^\]]*)\]", out):
        axioms[m.group(1)] = [a.strip() for a in m.group(2).split(",") if a.strip()]
    for m in re.finditer(r"'([\w.]+)' does not depend on any axioms", out):
        axioms[m.group(1)] = []
    body = strip_comments(src)
    theorems = re.findall(r"^(?:private )?theorem (\w+)", body, flags=re.M)
    return {"file": name, "exit_code": code, "warnings": out.count("warning:"), "errors": out.count("error:"),
            "theorems": theorems, "n_theorems": len(theorems),
            "n_public_theorems": len(re.findall(r"^theorem (\w+)", body, flags=re.M)),
            "axioms": axioms, "axioms_ok": all(set(v) <= ALLOWED for v in axioms.values()),
            "printed_axioms_for": len(axioms),
            "sorry": "sorry" in body, "native_decide": "native_decide" in body, "imports": re.findall(r"^import (\S+)", src, flags=re.M)}


def check_mutations():
    rows = []
    for name, mid, what, old, new in MUTATIONS:
        with (HERE / name).open(encoding="utf-8") as handle:
            src = handle.read()
        if src.count(old) != 1:
            raise ValueError(f"{mid}: target occurs {src.count(old)} times")
        code, out = run(src.replace(old, new))
        rows.append({"id": mid, "file": name, "breaks": what, "exit_code": code,
                     "live": bool(code != 0 and "error" in out)})
    return rows


def main():
    res = {"lean": LEAN, "files": [check_file(n) for n in FILES], "mutations": check_mutations()}
    res["n_live_mutations"] = sum(r["live"] for r in res["mutations"])
    res["all_ok"] = all(f["exit_code"] == 0 and f["warnings"] == 0 and f["errors"] == 0 and f["axioms_ok"]
                        and not f["sorry"] and not f["native_decide"] and f["imports"] == ["Init"]
                        for f in res["files"]) and res["n_live_mutations"] == len(MUTATIONS)
    (HERE / "lean_check.json").write_text(json.dumps(res, indent=1, allow_nan=False) + "\n")
    print(json.dumps({"all_ok": res["all_ok"], "live": res["n_live_mutations"],
                      "theorems": [f["n_theorems"] for f in res["files"]]}))


if __name__ == "__main__":
    main()
