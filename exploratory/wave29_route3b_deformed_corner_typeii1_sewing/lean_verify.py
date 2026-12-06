"""Compile the W29-R3B Lean core, audit axioms and sorry, and run mutation kill tests.

Writes results/lean_status.json. Mutated sources are piped to `lean --stdin`; no temporary files.
"""
from __future__ import annotations

import os
import re
import subprocess
from pathlib import Path

import common as C  # noqa: E402

LEAN_BIN = Path.home() / ".elan" / "toolchains" / "leanprover--lean4---v4.36.0" / "bin" / "lean"
LEAN_FILE = C.HERE / "lean" / "Wave29Route3B.lean"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}

MUTATIONS = [
    ("floor_exponent", "≤ rpow x D * wsum x g M := by", "≤ rpow x (D + 1) * wsum x g M := by"),
    ("trace_identity_sign", "tr (l * d) = tr (b * b) + tr (l * l) := by\n  have hd", "tr (l * d) = tr (b * b) - tr (l * l) := by\n  have hd"),
    ("ghost_vector", "[-3, 2, 2, -3, 2] = -36 / 25", "[-3, 2, 2, -3, 3] = -36 / 25"),
    ("ising_count", "verl 2 (2 * (m + 1)) == 2 ^ m", "verl 2 (2 * (m + 1)) == 2 ^ (m + 1)"),
    ("lock_scaling", "3 * p / (g * (s * L)) * s = 3 * p / (g * L) := by", "3 * p / (g * (s * L)) * (s + 1) = 3 * p / (g * L) := by"),
    ("probe_pinned_value", "(7457 / 1000 : Rat) * (7457 / 1000) < (p0", "(7458 / 1000 : Rat) * (7458 / 1000) < (p0"),
    ("classical_cutoff", "gluedCap 40 10 10 4 < verl 40 20", "gluedCap 40 10 10 20 < verl 40 20"),
    ("ldl_pivot", "def ldlD : List Rat := [8, 6, 6, 9/2, 4]", "def ldlD : List Rat := [8, 6, 6, 9/2, 5]"),
    ("trace_nogo_strictness", "(hb : tr (b * b) ≤ 0) (hl : tr (l * l) < 0) : d ≠ 0", "(hb : tr (b * b) ≤ 0) (hl : tr (l * l) ≤ 0) : d ≠ 0"),
]


def lean_env() -> dict:
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    return env


def run_lean(source: str) -> tuple:
    proc = subprocess.run([str(LEAN_BIN), "--stdin"], input=source, capture_output=True, text=True,
                          env=lean_env(), cwd=str(C.HERE))
    return proc.returncode, proc.stdout + proc.stderr


def strip_comments(text: str) -> str:
    text = re.sub(r"/-.*?-/", "", text, flags=re.S)
    return re.sub(r"--[^\n]*", "", text)


def main() -> dict:
    with open(LEAN_FILE, "r", encoding="utf-8") as handle:
        source = handle.read()
    code, output = run_lean(source)
    body = strip_comments(source)
    theorems = re.findall(r"^theorem\s+(\S+)", body, flags=re.M)
    status = {
        "lean_version": "4.36.0",
        "file": "lean/Wave29Route3B.lean",
        "exit_code": code,
        "errors": output.count("error"),
        "warnings": output.count("warning"),
        "theorem_count": len(theorems),
        "theorems": theorems,
        "sorry_count": len(re.findall(r"\bsorry\b", body)),
        "axiom_declarations": len(re.findall(r"^\s*axiom\s", body, flags=re.M)),
        "native_decide_count": len(re.findall(r"native_decide", body)),
        "imports": len(re.findall(r"^\s*import\s", body, flags=re.M)),
    }
    driver = source.rstrip("\n") + "\n\n" + "\n".join(f"#print axioms W29R3B.{t}" for t in theorems) + "\n"
    dcode, dout = run_lean(driver)
    axioms = {}
    for t in theorems:
        m = re.search(rf"'W29R3B\.{re.escape(t)}' depends on axioms: \[([^\]]*)\]", dout)
        if m:
            axioms[t] = sorted(a.strip() for a in m.group(1).split(",") if a.strip())
        elif re.search(rf"'W29R3B\.{re.escape(t)}' does not depend on any axioms", dout):
            axioms[t] = []
        else:
            axioms[t] = ["UNPARSED"]
    status["axioms_driver_exit"] = dcode
    status["axioms"] = axioms
    status["axioms_clean"] = all(set(v) <= ALLOWED_AXIOMS for v in axioms.values())
    kills = []
    for name, old, new in MUTATIONS:
        if source.count(old) != 1:
            kills.append({"mutation": name, "applied": False, "killed": False})
            continue
        mcode, mout = run_lean(source.replace(old, new))
        kills.append({"mutation": name, "applied": True, "killed": mcode != 0 and "error" in mout})
    status["mutations"] = kills
    status["all_mutations_killed"] = all(k["applied"] and k["killed"] for k in kills)
    status["pass"] = (code == 0 and status["errors"] == 0 and status["warnings"] == 0 and status["sorry_count"] == 0
                      and status["axiom_declarations"] == 0 and status["native_decide_count"] == 0
                      and status["imports"] == 0 and status["axioms_clean"] and status["all_mutations_killed"])
    C.write_json(C.RESULTS / "lean_status.json", status)
    return status


if __name__ == "__main__":
    res = main()
    print({k: v for k, v in res.items() if k not in ("axioms", "theorems")})
    print(res["axioms"])
