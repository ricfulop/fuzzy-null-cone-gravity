"""Verify Pure-Init Lean 4.36.0 certificate and reject 1 semantic mutation per theorem."""
from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEAN_FILE = HERE / "lean" / "DesertComplete.lean"

# Exactly one targeted semantic mutation per theorem (22 theorems -> 22 live mutations)
MUTATIONS = [
    ("(2 * yQ + yU + yD : Int) = 0", "(2 * yQ + yU + yD : Int) = 1"),
    ("(bQ - 3 * 0) % 2 = 1", "(bQ - 3 * 0) % 2 = 0"),
    ("(-lL + (-lN) : Int) = 0", "(-lL + (-lN) : Int) = 1"),
    ("¬ ((3 : Int) ∣ (2 * lN))", "((3 : Int) ∣ (2 * lN))"),
    ("(lSig + 2 * lN : Int) = 0", "(lSig + 2 * lN : Int) = 1"),
    ("(((Qp - Qm) - (up - um) - (dp - dm)) / 3) % 3 = 0 ∧",
     "(((Qp - Qm) - (up - um) - (dp - dm)) / 3) % 3 = 1 ∧"),
    ("(Qp - Qm) - (up - um) - (dp - dm) ≠ 3 ∧",
     "(Qp - Qm) - (up - um) - (dp - dm) = 3 ∧"),
    ("(Qp - Qm) - (up - um) - (dp - dm) ≠ 6 ∧",
     "(Qp - Qm) - (up - um) - (dp - dm) = 6 ∧"),
    ("9 ≤ Qp + Qm + up + um + dp + dm ∧",
     "12 ≤ Qp + Qm + up + um + dp + dm ∧"),
    ("(2 * lL - lSig : Int) = 0 ∧", "(2 * lL - lSig : Int) = 1 ∧"),
    ("((lL + lSig) % 3 : Int) = 0 ∧", "((lL + lSig) % 3 : Int) = 1 ∧"),
    ("(3 * lSig : Int) = 6 ∧", "(3 * lSig : Int) = 5 ∧"),
    ("(-(7 : Rat) + 4 = -3)", "(-(7 : Rat) + 4 = -2)"),
    ("(41 : Rat) / 10 + 4 / 5 + 2 * (1 / 10) = 51 / 10",
     "(41 : Rat) / 10 + 4 / 5 + 2 * (1 / 10) = 50 / 10"),
    ("-(44 : Rat) / 3 + 4 + (32 + 18) / 6 = -7 / 3",
     "-(44 : Rat) / 3 + 4 + (32 + 18) / 6 = -8 / 3"),
    ("(189 : Rat) / 200 + 2 * (1293 / 800) = 1671 / 400",
     "(189 : Rat) / 200 + 2 * (1293 / 800) = 1670 / 400"),
    ("(5 : Rat) / 3 * (1 / 12) - 1 * (3 / 20) = -1 / 90",
     "(5 : Rat) / 3 * (1 / 12) - 1 * (3 / 20) = 1 / 90"),
    ("(402 + 8 : Nat) = 410", "(402 + 8 : Nat) = 411"),
    ("l2sq ≤ l1sq := by", "l1sq ≤ l2sq := by"),
    ("410 * ((1448 : Rat) / 1000) ^ 2 < 292 * ((473256 : Rat) / 100000) ^ 2",
     "292 * ((473256 : Rat) / 100000) ^ 2 < 410 * ((1448 : Rat) / 1000) ^ 2"),
    ("0 < lHS * lHS / (4 * lS) := by", "lHS * lHS / (4 * lS) < 0 := by"),
    ("((11 : Rat) - 3) / 11 = 8 / 11", "((11 : Rat) - 3) / 11 = 7 / 11"),
]


def _find_lean() -> str:
    env = os.environ.get("DESERT_LEAN")
    if env:
        return env
    pinned = Path.home() / ".elan" / "toolchains" / "leanprover--lean4---v4.36.0" / "bin" / "lean"
    if pinned.is_file():
        return str(pinned)
    elan_bin = Path.home() / ".elan" / "bin" / "lean"
    if elan_bin.is_file():
        return str(elan_bin)
    found = shutil.which("lean")
    if found:
        return found
    raise RuntimeError("Lean 4.36.0 binary not found")


def _run_lean(binary: str, contents: str) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    for _ in range(3):
        try:
            return subprocess.run(
                [binary, "-j1", "--stdin"],
                input=contents,
                text=True,
                capture_output=True,
                timeout=30,
                env=env,
            )
        except subprocess.TimeoutExpired:
            continue
    raise RuntimeError("Lean compilation timed out after 3 retries")


def verify() -> dict:
    binary = _find_lean()
    ver = subprocess.run([binary, "--version"], check=True, capture_output=True, text=True).stdout.strip()
    if not ver.startswith("Lean (version 4.36.0,"):
        raise RuntimeError(f"Expected Lean 4.36.0, got: {ver}")

    source = LEAN_FILE.read_text(encoding="utf-8")
    # Strip block comments before scanning for forbidden keywords
    code_only = re.sub(r"/-.*?-/", "", source, flags=re.S)
    code_only = re.sub(r"--.*", "", code_only)
    forbidden = re.search(r"\b(?:import|sorry|admit|axiom|native_decide)\b", code_only)
    if forbidden is not None:
        raise RuntimeError(f"Forbidden token in Lean proof: {forbidden.group(0)}")

    names = re.findall(r"^theorem\s+(\w+)", source, re.M)
    assert len(names) == len(MUTATIONS), f"Expected 1 mutation per theorem ({len(names)} vs {len(MUTATIONS)})"

    audit_src = source + "\n" + "\n".join(f"#print axioms W47.{n}" for n in names) + "\n"
    compiled = _run_lean(binary, audit_src)
    if compiled.returncode != 0 or "warning:" in compiled.stdout + compiled.stderr:
        raise RuntimeError(f"Lean check failed:\n{compiled.stdout}\n{compiled.stderr}")

    axiom_lines = [ln.strip() for ln in compiled.stdout.strip().splitlines() if ln.strip()]
    if len(axiom_lines) != len(names):
        raise RuntimeError(f"Unexpected #print axioms output ({len(axiom_lines)} vs {len(names)}):\n{compiled.stdout}")
    if any("sorryAx" in ln for ln in axiom_lines):
        raise RuntimeError(f"sorryAx detected in axioms: {axiom_lines}")

    killed = []
    for before, after in MUTATIONS:
        if source.count(before) != 1:
            raise RuntimeError(f"Mutation target not unique ({source.count(before)}): {before}")
        res = _run_lean(binary, source.replace(before, after, 1))
        if res.returncode == 0 or "error:" not in res.stdout + res.stderr:
            raise RuntimeError(f"Mutation survived Lean check: {after}")
        killed.append(after)

    return {
        "version": "4.36.0",
        "theorems": len(names),
        "theorem_names": names,
        "import_statements": 0,
        "sorry": 0,
        "warnings": 0,
        "axioms_by_theorem": axiom_lines,
        "mutations_killed": len(killed),
        "mutations_total": len(MUTATIONS),
        "all_mutations_rejected": len(killed) == len(MUTATIONS),
        "rejected_mutation_statements": killed,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    status_path = HERE / "lean_status.json"
    rendered = json.dumps(verify(), indent=2, sort_keys=True) + "\n"
    if args.check:
        if status_path.read_text(encoding="utf-8") != rendered:
            raise SystemExit("lean_status.json mismatch")
    else:
        status_path.write_text(rendered, encoding="utf-8")
    print("Lean 4.36.0 certificate (22 theorems, 22/22 mutations killed) verified")
