"""Compile the pure-Init Lean 4.36 certificate and reject one semantic mutation per theorem.

    python3 -B lean_check.py            write results/lean.json
    python3 -B lean_check.py --check    fail unless results/lean.json equals a fresh verification

Checks: Lean 4.36.0, no import/sorry/admit/axiom/native_decide, exit 0 with zero warnings, every theorem's
axioms within {propext, Classical.choice, Quot.sound}, and every mutation fails to compile.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEAN_FILE = HERE / "lean" / "W49CCDynamical.lean"
STATUS = HERE / "results" / "lean.json"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}

# (theorem, target text, mutated text): exactly one semantic mutation per theorem.
MUTATIONS = [
    ("c_SM48", "* 30 = 73 * 120", "* 30 = 74 * 120"),
    ("a_SM48", "* 90 = 253 * 360", "* 90 = 252 * 360"),
    ("c_UV", "* 40 = 137 * 120", "* 40 = 136 * 120"),
    ("a_UV", "* 120 = 407 * 360", "* 120 = 406 * 360"),
    ("a_max_is_UV", "theorem a_max_is_UV : 253 * 120 < 407 * 90", "theorem a_max_is_UV : 407 * 90 < 253 * 120"),
    ("gstar_185", "= 8 * 185 := by decide", "= 8 * 186 := by decide"),
    ("gstar_split", "427 + 313 = 4 * 185", "427 + 314 = 4 * 185"),
    ("kin_on_identity", "+ (4 * ga - 2 * be) * k i * k j", "+ (4 * ga - be) * k i * k j"),
    ("weyl_zero_mode", "kin 1 (1/2) (3/8) k kron i j = 0", "kin 1 (1/2) (1/2) k kron i j = 0"),
    ("delta_blind", "= kin 1 (1/2) (3/8) k h i j", "= kin 1 (1/2) (1/2) k h i j"),
    ("traceless_pairing", "(ht : tr t = 0)", "(ht : tr t = 1)"),
    ("wrong_delta_breaks_weyl", "kin 1 (1/2) (1/2) e0 kron 0 0 = -1/2", "kin 1 (1/2) (1/2) e0 kron 0 0 = 0"),
    ("fp_breaks_weyl", "kin 1 1 1 e0 kron 1 1 = -2", "kin 1 1 1 e0 kron 1 1 = 0"),
    ("breaking_control_breaks_weyl", "kin 1 (3/5) (3/8) e0 kron 1 1 = 1/10", "kin 1 (3/5) (3/8) e0 kron 1 1 = 0"),
    ("leak_window", "(-leak) < 10 ^ 93 * rhoL", "(-leak) < 10 ^ 92 * rhoL"),
    ("radiative_window", "radiative < 10 ^ 90 * rhoL", "radiative < 10 ^ 89 * rhoL"),
    ("decades_decoupled_ge_10", "10 ≤ overshoot - 93", "27 ≤ overshoot - 93"),
    ("ssb_rungs_post_inflation", "2 * pi * 1e12 < Hinf := by", "2 * pi * 3e12 < Hinf := by"),
    ("singlet_vev_sq", "= (1e10) ^ 2 := by decide +kernel", "= (1e11) ^ 2 := by decide +kernel"),
    ("graviton_loop_fires", "10 ^ 110 * rhoL * (64 * pi2)", "10 ^ 111 * rhoL * (64 * pi2)"),
    ("sq_mono", "a * a ≤ b * b := by", "a * a < b * b := by"),
    ("eternal_inflation_fires", "def uMax : Rat := 1e-35", "def uMax : Rat := 1e-5"),
    ("retrocausal_quiet", "theorem retrocausal_quiet : 0 < lHmin", "theorem retrocausal_quiet : lHmin < 0"),
    ("kds_unobservable", "1 < 3 * kdS * l4 * 1e-123", "1 < 3 * kdS * l4 * 1e-124"),
    ("q_shape_three_poles", "10 < 4 * pi := by", "10 < 3 * pi := by"),
    ("q_shape_two_ghosts", "residueSign n < 0)).length = 2", "residueSign n < 0)).length = 3"),
    ("gauss_growth_fails", "l10 < 100 - 4 * l10", "l10 < 10 - 4 * l10"),
    ("sequestered", "def seqMargin : Rat := 1\n", "def seqMargin : Rat := 1e-17\n"),
    ("non_circularity_fires", "mtLast < rhoL / 10 ", "mtLast < rhoL / 1e7 "),
    ("desi_accelerating_pass", "bestDChi2 ≤ 5.991", "bestDChi2 ≤ 3.0"),
]


def find_lean() -> str:
    env = os.environ.get("W49_LEAN")
    if env:
        return env
    pinned = Path.home() / ".elan" / "toolchains" / "leanprover--lean4---v4.36.0" / "bin" / "lean"
    if pinned.is_file():
        return str(pinned)
    found = shutil.which("lean")
    if found:
        return found
    raise RuntimeError("Lean 4.36.0 binary not found")


def run_lean(binary: str, contents: str) -> subprocess.CompletedProcess:
    env = dict(os.environ, ELAN_OFFLINE="1")
    return subprocess.run([binary, "--stdin"], input=contents, text=True, capture_output=True, timeout=900, env=env)


def verify(lean_file: Path = LEAN_FILE) -> dict:
    binary = find_lean()
    ver = subprocess.run([binary, "--version"], check=True, capture_output=True, text=True).stdout.strip()
    if not ver.startswith("Lean (version 4.36.0,"):
        raise RuntimeError(f"expected Lean 4.36.0, got {ver}")
    source = lean_file.read_text(encoding="utf-8")
    code = re.sub(r"--.*", "", re.sub(r"/-.*?-/", "", source, flags=re.S))
    bad = re.search(r"\b(?:import|sorry|admit|axiom|native_decide)\b", code)
    if bad:
        raise RuntimeError(f"forbidden token in the Lean source: {bad.group(0)}")
    names = re.findall(r"^theorem\s+(\w+)", source, re.M)
    if sorted(names) != sorted(m[0] for m in MUTATIONS) or len(set(names)) != len(names):
        raise RuntimeError(f"theorem list differs from the mutation list: {sorted(set(names) ^ {m[0] for m in MUTATIONS})}")
    audit = source + "\n" + "\n".join(f"#print axioms W49.{n}" for n in names) + "\n"
    out = run_lean(binary, audit)
    text = out.stdout + out.stderr
    if out.returncode != 0 or "warning" in text or "error" in text:
        raise RuntimeError(f"Lean check failed:\n{text}")
    axiom_lines = [ln.strip() for ln in out.stdout.splitlines() if ln.strip()]
    if len(axiom_lines) != len(names):
        raise RuntimeError(f"unexpected #print axioms output:\n{out.stdout}")
    axioms = {}
    for n, ln in zip(names, axiom_lines):
        m = re.match(rf"'W49\.{n}' (?:depends on axioms: \[(.*)\]|does not depend on any axioms)", ln)
        if not m:
            raise RuntimeError(f"cannot parse axioms line: {ln}")
        used = sorted(a.strip() for a in (m.group(1) or "").split(",") if a.strip())
        if not set(used) <= ALLOWED_AXIOMS:
            raise RuntimeError(f"{n} uses non-standard axioms {used}")
        axioms[n] = used
    killed = []
    for name, before, after in MUTATIONS:
        if source.count(before) != 1:
            raise RuntimeError(f"mutation target for {name} is not unique ({source.count(before)})")
        res = run_lean(binary, source.replace(before, after, 1))
        if res.returncode == 0 or "error" not in res.stdout + res.stderr:
            raise RuntimeError(f"mutation of {name} survived: {after}")
        killed.append(name)
    return {"lean_version": "4.36.0", "file": "lean/" + lean_file.name, "imports": 0, "sorry": 0, "warnings": 0,
            "theorems": len(names), "theorem_names": names, "axioms_by_theorem": axioms,
            "allowed_axioms": sorted(ALLOWED_AXIOMS), "mutations_total": len(MUTATIONS),
            "mutations_killed": len(killed), "all_mutations_killed": len(killed) == len(MUTATIONS),
            "mutations": [{"theorem": n, "mutated_to": a} for n, _, a in MUTATIONS]}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args(argv)
    rendered = json.dumps(verify(), indent=2, sort_keys=True, ensure_ascii=False) + "\n"
    if args.check:
        same = STATUS.is_file() and STATUS.read_text(encoding="utf-8") == rendered
        print(f"lean check {'PASS' if same else 'FAIL'}")
        return 0 if same else 1
    STATUS.parent.mkdir(parents=True, exist_ok=True)
    STATUS.write_text(rendered, encoding="utf-8")
    status = json.loads(rendered)
    print(f"Lean 4.36.0: {status['theorems']} theorems, {status['mutations_killed']}/{status['mutations_total']} "
          f"mutations killed, 0 sorry, 0 warnings")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
