"""Lean 4.36.0 compiler & 7-mutation live breaking harness for X-U2-T1."""
from __future__ import annotations

import hashlib
import re
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any

from verdict import ALLOWED_AXIOMS, dump_strict_json

ROOT = Path(__file__).resolve().parent
LEAN_BIN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
LEAN_FILE = ROOT / "lean" / "PhotonControlAudit.lean"

MUTATIONS: list[tuple[str, str, str]] = [
    (
        "M1_corrupt_helicity_average_factor",
        "numPP B D + numPM B C D = 2 * numUnpol B C D :=",
        "numPP B D + numPM B C D = 4 * numUnpol B C D :=",
    ),
    (
        "M2_corrupt_textbook_bracket_sign",
        "numTextbook B C D = numUnpol B C D :=",
        "numTextbook B C D = 2 * numUnpol B C D :=",
    ),
    (
        "M3_corrupt_linear_xx_eq_yy",
        "numXX 1 0 3 ≠ numYY 1 0 3 :=",
        "numXX 1 0 3 = numYY 1 0 3 :=",
    ),
    (
        "M4_corrupt_collinear_pm_nonzero",
        "numPM B D D = 0 ∧ numPM B (-D) D = 0 :=",
        "numPM B D D = 1 ∧ numPM B (-D) D = 0 :=",
    ),
    (
        "M5_corrupt_threshold_unpol_coeff",
        "numUnpol 0 C D = 4 * D ^ 8 ∧ numPP 0 D = 8 * D ^ 8 ∧ numPM 0 C D = 0 :=",
        "numUnpol 0 C D = 2 * D ^ 8 ∧ numPP 0 D = 8 * D ^ 8 ∧ numPM 0 C D = 0 :=",
    ),
    (
        "M6_corrupt_integrated_bw_coeff",
        "((1 - b ^ 4) + (5 - b ^ 4) = 2 * (3 - b ^ 4)) ∧",
        "((1 - b ^ 4) + (5 - b ^ 4) = 4 * (3 - b ^ 4)) ∧",
    ),
    (
        "M7_corrupt_optical_flux_prefactor",
        "(fluxDen * polAvgDen = 8) :=",
        "(fluxDen * polAvgDen = 4) :=",
    ),
]


def _parse_axioms(stdout: str) -> dict[str, list[str]]:
    out: dict[str, list[str]] = {}
    for m in re.finditer(r"'(\S+)' depends on axioms:\s*\[([^\]]*)\]", stdout, flags=re.DOTALL):
        ax = [a.strip() for a in m.group(2).split(",") if a.strip()]
        out[m.group(1)] = ax
    for m0 in re.finditer(r"'(\S+)' does not depend on any axioms", stdout):
        out[m0.group(1)] = []
    return out


def verify_lean() -> dict[str, Any]:
    if not LEAN_BIN.exists():
        raise FileNotFoundError(f"Lean 4.36.0 binary missing at {LEAN_BIN}")
    src = LEAN_FILE.read_text(encoding="utf-8")
    lean_sha = hashlib.sha256(LEAN_FILE.read_bytes()).hexdigest()

    ver_proc = subprocess.run([str(LEAN_BIN), "--version"], check=True, capture_output=True, text=True)
    lean_version = ver_proc.stdout.strip().splitlines()[0]

    proc = subprocess.run([str(LEAN_BIN), str(LEAN_FILE)], capture_output=True, text=True)
    combined = proc.stdout + "\n" + proc.stderr
    warning_count = sum(1 for ln in combined.splitlines() if "warning:" in ln.lower())
    clean_src = re.sub(r"/-.*?-/", "", src, flags=re.DOTALL)
    sorry_count = len(re.findall(r"\bsorry\b", clean_src))
    native_decide_count = len(re.findall(r"\bnative_decide\b", clean_src))
    theorem_names = re.findall(r"^theorem\s+(thm\d+_\w+)\b", src, flags=re.MULTILINE)
    axioms_map = _parse_axioms(proc.stdout)
    all_axioms = sorted({ax for lst in axioms_map.values() for ax in lst})

    if proc.returncode != 0:
        raise RuntimeError(f"Lean compilation failed (rc={proc.returncode}):\n{combined}")

    mut_results: list[dict[str, Any]] = []
    tmp_dir = Path(tempfile.mkdtemp(prefix="lean_mut_u2t1_"))
    try:
        for mid, target, replacement in MUTATIONS:
            count = src.count(target)
            if count != 1:
                raise RuntimeError(f"Mutation {mid} target matched {count} times (expected 1)")
            mut_src = src.replace(target, replacement, 1)
            mut_file = tmp_dir / f"{mid}.lean"
            mut_file.write_text(mut_src, encoding="utf-8")
            mp = subprocess.run([str(LEAN_BIN), str(mut_file)], capture_output=True, text=True)
            mut_results.append(
                {
                    "mutation_id": mid,
                    "killed": mp.returncode != 0,
                    "exit_code": mp.returncode,
                }
            )
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)

    return {
        "schema_version": "wave25-x-u2-t1-lean-status-v1",
        "lean_version": lean_version,
        "lean_file": "lean/PhotonControlAudit.lean",
        "lean_sha256": lean_sha,
        "compiled_clean": proc.returncode == 0 and warning_count == 0 and sorry_count == 0 and native_decide_count == 0,
        "theorem_count": len(theorem_names),
        "theorem_names": theorem_names,
        "warning_count": warning_count,
        "sorry_count": sorry_count,
        "native_decide_count": native_decide_count,
        "axioms_used": all_axioms,
        "axioms_within_allowed": set(all_axioms).issubset(ALLOWED_AXIOMS),
        "mutations_killed": sum(1 for m in mut_results if m["killed"]),
        "mutations_total": len(mut_results),
        "mutations": mut_results,
    }


if __name__ == "__main__":
    st = verify_lean()
    (ROOT / "lean_status.json").write_text(dump_strict_json(st), encoding="utf-8")
    print(
        f"Lean verified: {st['theorem_count']} theorems, "
        f"{st['mutations_killed']}/{st['mutations_total']} mutations killed, "
        f"warnings={st['warning_count']}, axioms={st['axioms_used']}"
    )
