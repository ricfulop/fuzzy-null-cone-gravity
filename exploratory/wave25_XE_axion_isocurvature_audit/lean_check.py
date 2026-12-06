"""Compile-check pure-Init Lean 4.36.0 audit proofs and live failing mutations."""

from __future__ import annotations

import json
import os
import re
import subprocess
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEAN_BIN = Path(
    "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
)
LEAN_FILE = HERE / "lean" / "AxionIsoAudit.lean"
RESULTS_DIR = HERE / "results"
STATUS_PATH = RESULTS_DIR / "lean_status.json"

ALLOWED_AXIOMS = frozenset({"propext", "Classical.choice", "Quot.sound"})
EXPECTED_THEOREMS = (
    "AxionIsoAudit.beta_iso_lt_one",
    "AxionIsoAudit.beta_iso_monotone",
    "AxionIsoAudit.beta_iso_inversion_iff",
    "AxionIsoAudit.beta_iso_strict_inversion_iff",
    "AxionIsoAudit.harmonic_exact_saturation_le_two",
    "AxionIsoAudit.harmonic_exact_saturation_lt_two",
    "AxionIsoAudit.linearized_exceeds_exact_ceiling",
    "AxionIsoAudit.h_r_enclosure_lo",
    "AxionIsoAudit.h_r_enclosure_hi",
    "AxionIsoAudit.h_ceil_enclosure_lo",
    "AxionIsoAudit.h_ceil_enclosure_hi",
    "AxionIsoAudit.strict_boundary_eq_is_undecided",
    "AxionIsoAudit.strict_interval_classifier_sound",
    "AxionIsoAudit.strict_interval_classifier_monotone",
    "AxionIsoAudit.critical_dominates",
    "AxionIsoAudit.audit_verdict_reachable",
)


def _lean_env() -> dict[str, str]:
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    return env


def _run_lean(path: Path) -> subprocess.CompletedProcess[str]:
    if not LEAN_BIN.is_file():
        raise FileNotFoundError(f"Lean 4.36.0 binary not found at {LEAN_BIN}")
    return subprocess.run(
        [str(LEAN_BIN), str(path)],
        capture_output=True,
        text=True,
        env=_lean_env(),
        check=False,
    )


def _parse_axioms(stdout: str) -> dict[str, list[str]]:
    parsed: dict[str, list[str]] = {}
    pat_used = re.compile(r"^'([^']+)' depends on axioms: \[(.*)\]$")
    pat_none = re.compile(r"^'([^']+)' does not depend on any axioms$")
    for raw_line in stdout.splitlines():
        line = raw_line.strip()
        m1 = pat_used.match(line)
        if m1:
            thm = m1.group(1)
            axs = [a.strip() for a in m1.group(2).split(",") if a.strip()]
            parsed[thm] = axs
            continue
        m2 = pat_none.match(line)
        if m2:
            parsed[m2.group(1)] = []
    return parsed


def _run_mutations(source: str) -> list[dict]:
    mutations = [
        (
            "M1_beta_gt_one",
            "Ai < As + Ai := by",
            "As + Ai < Ai := by",
            "Flip beta_iso < 1 inequality direction",
        ),
        (
            "M2_hr_lo_overshoot",
            "(47032139 : Nat) ^ 2 * (10 : Nat) ^ 11 < piLo ^ 2 * 2435 ^ 2 * 378",
            "(47032140 : Nat) ^ 2 * (10 : Nat) ^ 11 < piLo ^ 2 * 2435 ^ 2 * 378",
            "Tighten lower enclosure of H_*(r=0.036) past exact value",
        ),
        (
            "M3_hceil_hi_undershoot",
            "piHi ^ 2 * 1029 < (22815445 : Nat) ^ 2 * 1951 * 100",
            "piHi ^ 2 * 1029 < (22815444 : Nat) ^ 2 * 1951 * 100",
            "Tighten upper enclosure of H_ceil below exact value",
        ),
        (
            "M4_harmonic_saturation_to_one",
            "2 * (s * s) * (2 * (t * t) + s * s) ≤ 2 * (t * t + s * s) * (t * t + s * s)",
            "2 * (s * s) * (2 * (t * t) + s * s) ≤ 1 * (t * t + s * s) * (t * t + s * s)",
            "Lower exact non-Gaussian harmonic saturation ceiling from 2 to 1",
        ),
        (
            "M5_boundary_eq_survives",
            "classifyStrict lo thr thr = StrictClass.undecided",
            "classifyStrict lo thr thr = StrictClass.survives",
            "Claim boundary equality classifies as survives instead of undecided",
        ),
    ]
    out = []
    with tempfile.TemporaryDirectory() as tmp:
        for mid, target, replacement, desc in mutations:
            assert target in source, f"Mutation anchor missing for {mid}"
            mut_text = source.replace(target, replacement, 1)
            mut_path = Path(tmp) / f"{mid}.lean"
            mut_path.write_text(mut_text, encoding="utf-8")
            proc = _run_lean(mut_path)
            out.append(
                {
                    "id": mid,
                    "description": desc,
                    "failed_as_expected": proc.returncode != 0,
                    "returncode": proc.returncode,
                }
            )
    return out


def run_lean_check(write_output: bool = True) -> dict:
    source = LEAN_FILE.read_text(encoding="utf-8")
    has_sorry = bool(re.search(r"\bsorry\b", source))
    has_native_decide = bool(re.search(r"\bnative_decide\b", source))
    has_mathlib = "Mathlib" in source

    proc = _run_lean(LEAN_FILE)
    combined = (proc.stdout + "\n" + proc.stderr).splitlines()
    warnings = [line for line in combined if "warning:" in line.lower()]
    axioms_map = _parse_axioms(proc.stdout)
    all_axioms = sorted({ax for axs in axioms_map.values() for ax in axs})
    axioms_valid = (
        set(axioms_map.keys()) == set(EXPECTED_THEOREMS)
        and set(all_axioms).issubset(ALLOWED_AXIOMS)
    )

    mutations = _run_mutations(source)
    mutations_killed = sum(1 for m in mutations if m["failed_as_expected"])

    version_proc = subprocess.run(
        [str(LEAN_BIN), "--version"],
        capture_output=True,
        text=True,
        env=_lean_env(),
        check=True,
    )

    status = {
        "lean_version": version_proc.stdout.strip(),
        "pure_init_only": not has_mathlib,
        "exit_code": proc.returncode,
        "warning_count": len(warnings),
        "warnings": warnings,
        "has_sorry": has_sorry,
        "has_native_decide": has_native_decide,
        "theorem_count": len(EXPECTED_THEOREMS),
        "axioms_by_theorem": axioms_map,
        "unique_axioms": all_axioms,
        "axioms_valid": axioms_valid,
        "mutations": mutations,
        "mutations_total": len(mutations),
        "mutations_killed": mutations_killed,
        "stdout": proc.stdout,
        "stderr": proc.stderr,
        "passed": (
            proc.returncode == 0
            and len(warnings) == 0
            and not has_sorry
            and not has_native_decide
            and not has_mathlib
            and axioms_valid
            and mutations_killed == len(mutations)
            and mutations_killed >= 4
        ),
    }
    if write_output:
        RESULTS_DIR.mkdir(parents=True, exist_ok=True)
        STATUS_PATH.write_text(
            json.dumps(status, indent=2, sort_keys=True, allow_nan=False) + "\n",
            encoding="utf-8",
        )
    return status


if __name__ == "__main__":
    res = run_lean_check(write_output=True)
    print(
        json.dumps(
            {
                "passed": res["passed"],
                "exit_code": res["exit_code"],
                "warning_count": res["warning_count"],
                "theorem_count": res["theorem_count"],
                "unique_axioms": res["unique_axioms"],
                "mutations_killed": f"{res['mutations_killed']}/{res['mutations_total']}",
            },
            sort_keys=True,
        )
    )
    if not res["passed"]:
        raise SystemExit(1)
