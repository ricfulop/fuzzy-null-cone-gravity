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
LEAN_FILE = HERE / "lean" / "CosmoDMInflationCC.lean"

# Exactly one targeted semantic mutation per theorem (20 theorems -> 20 live mutations)
MUTATIONS = [
    ("eAnom / (twoN / 2) = 2 / 3 ∧", "eAnom / (twoN / 2) = 1 / 3 ∧"),
    ("eTot / (twoN / 2) = 8 / 3", "eTot / (twoN / 2) = 2 / 3"),
    ("eAllVL / ((nAllVL : Rat) / 2) = 4 / 3", "eAllVL / ((nAllVL : Rat) / 2) = 2 / 3"),
    ("(bQ + bU : Int) = 0", "(bQ + bU : Int) = 1"),
    ("(1 : Rat) / 32 + 1 / 64 + 1 / 64 = 1 / 16", "(1 : Rat) / 32 + 1 / 64 + 1 / 64 = 1 / 32"),
    ("(3 : Rat) / 64 + 1 / 64 = 1 / 16", "(3 : Rat) / 64 + 1 / 64 = 1 / 8"),
    ("lHS * lHS * vSsq / (8 * mS) = dLam * mS / 4", "lHS * lHS * vSsq / (8 * mS) = dLam * mS / 2"),
    ("0 < 1 + xH * (1 + 6 * xH) * (h * h) + xS * (1 + 6 * xS) * (s * s)",
     "1 + xH * (1 + 6 * xH) * (h * h) + xS * (1 + 6 * xS) * (s * s) < 0"),
    ("0 < lHS * xS - 2 * lS * xH", "lHS * xS - 2 * lS * xH < 0"),
    ("((1 : Rat) / 10000000) / (4 * (5 / 10000000)) = 1 / 20",
     "((1 : Rat) / 10000000) / (4 * (5 / 10000000)) = 1 / 10"),
    ("(12 : Rat) / (55 * 55) < 36 / 1000", "(36 : Rat) / 1000 < 12 / (55 * 55)"),
    ("100 * (mp16 / xiH) < ceilN1", "ceilN1 < 100 * (mp16 / xiH)"),
    ("292 * anchor16 ^ 2 < 410 * (mp16 / xiS) ^ 2", "410 * (mp16 / xiS) ^ 2 < 292 * anchor16 ^ 2"),
    ("c_hh_uv + d_chh = 0 ∧ c_R2_uv + d_cR2 = 0", "c_hh_uv + d_chh = 1 ∧ c_R2_uv + d_cR2 = 0"),
    ("(4 + 2 * 12 - 2 * 48 : Int) = -68", "(4 + 2 * 12 - 2 * 48 : Int) = 0"),
    ("((nsN1 + 2 * nVec : Int) - (2 * nWeyl : Int)) = -130",
     "((nsN1 + 2 * nVec : Int) - (2 * nWeyl : Int)) = 0"),
    ("((-130 : Int) < 0) ∧", "((0 : Int) < -130) ∧"),
    ("(410 + 130 : Nat) = 540", "(410 + 130 : Nat) = 500"),
    ("- 72 * mVLsq < 0", "- 72 * mVLsq > 0"),
    ("(-(4 : Rat) * 24 + 12 * 8 = 0)", "(-(4 : Rat) * 24 + 12 * 8 = 1)"),
]


def _find_lean() -> str:
    env = os.environ.get("W48_LEAN")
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
    code_only = re.sub(r"/-.*?-/", "", source, flags=re.S)
    code_only = re.sub(r"--.*", "", code_only)
    forbidden = re.search(r"\b(?:import|sorry|admit|axiom|native_decide)\b", code_only)
    if forbidden is not None:
        raise RuntimeError(f"Forbidden token in Lean proof: {forbidden.group(0)}")

    names = re.findall(r"^theorem\s+(\w+)", source, re.M)
    assert len(names) == len(MUTATIONS), f"Expected 1 mutation per theorem ({len(names)} vs {len(MUTATIONS)})"

    audit_src = source + "\n" + "\n".join(f"#print axioms W48.{n}" for n in names) + "\n"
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
    status_path = HERE / "results" / "lean_status.json"
    rendered = json.dumps(verify(), indent=2, sort_keys=True) + "\n"
    if args.check:
        if status_path.read_text(encoding="utf-8") != rendered:
            raise SystemExit("results/lean_status.json mismatch")
    else:
        status_path.parent.mkdir(parents=True, exist_ok=True)
        status_path.write_text(rendered, encoding="utf-8")
    print("Lean 4.36.0 certificate (20 theorems, 20/20 mutations killed) verified")
