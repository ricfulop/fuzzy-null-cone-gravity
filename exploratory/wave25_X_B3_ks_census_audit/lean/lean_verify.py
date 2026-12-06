"""Verify AuditXB3.lean under Lean 4.36.0 (pure Init, 0 sorry/warnings) and kill 5 live mutants."""

from __future__ import annotations

import json
import os
import pathlib
import re
import subprocess
import sys
import tempfile

HERE = pathlib.Path(__file__).resolve().parent
AUDIT_DIR = HERE.parent
RESULTS_DIR = AUDIT_DIR / "results"
LEAN_BIN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
SOURCE = HERE / "AuditXB3.lean"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}

MUTANTS = [
    (
        "M1_dp_cap_too_loose",
        "theorem dp_fi_cap_iff_constructive (n : Nat) : (n + 3) / 2 ≥ n + 1 ↔ n ≤ 1 := by",
        "theorem dp_fi_cap_iff_constructive (n : Nat) : (n + 3) / 2 ≥ n + 1 ↔ n ≤ 2 := by",
    ),
    (
        "M2_f0_picard_rank_inflated",
        "def f0PicardRank : Nat := 2",
        "def f0PicardRank : Nat := 3",
    ),
    (
        "M3_f0_even_intersection_corrupted",
        "theorem f0_intersection_always_even (a b : Int) : f0SelfInt a b % 2 = 0 := by",
        "theorem f0_intersection_always_even (a b : Int) : f0SelfInt a b % 2 = 1 := by",
    ),
    (
        "M4_lefschetz_wrong_sign",
        "(2 + h11 + h21 : Int) - 2 * (h21p : Int)",
        "(2 + h11 + h21 : Int) + 2 * (h21p : Int)",
    ),
    (
        "M5_all_even_pfv_factor_wrong",
        "4 * dot4 a1 a2 a3 a4 b1 b2 b3 b4 := by",
        "2 * dot4 a1 a2 a3 a4 b1 b2 b3 b4 := by",
    ),
]


def _run_lean(path: pathlib.Path) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ, ELAN_OFFLINE="1")
    return subprocess.run(
        [LEAN_BIN, str(path)],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )


def verify_lean() -> dict[str, object]:
    text = SOURCE.read_text(encoding="utf-8")
    res = _run_lean(SOURCE)
    out = res.stdout + res.stderr

    axioms: dict[str, list[str]] = {}
    for name, body in re.findall(r"'([^']+)' depends on axioms: \[([^\]]*)\]", out):
        short = name.split(".")[-1]
        axioms[short] = sorted(a.strip() for a in body.split(",") if a.strip())
    for name in re.findall(r"'([^']+)' does not depend on any axioms", out):
        short = name.split(".")[-1]
        axioms[short] = []

    theorems = re.findall(r"^theorem\s+(\w+)", text, flags=re.MULTILINE)
    checks = {
        "compiles": res.returncode == 0,
        "no_error_text": "error" not in out.lower(),
        "no_warning_text": "warning" not in out.lower(),
        "no_sorry": "sorry" not in text.lower(),
        "no_native_decide": "native_decide" not in text,
        "axioms_subset": all(set(v) <= ALLOWED_AXIOMS for v in axioms.values()),
        "axioms_cover_all_theorems": sorted(axioms) == sorted(theorems),
        "theorem_count": len(theorems),
    }

    mutants_report = []
    with tempfile.TemporaryDirectory(prefix="xb3_lean_mut_") as scratch:
        for label, old, new in MUTANTS:
            if text.count(old) != 1:
                raise RuntimeError(f"Mutant anchor not unique: {label}")
            mut_path = pathlib.Path(scratch) / f"{label}.lean"
            mut_path.write_text(text.replace(old, new, 1), encoding="utf-8")
            mres = _run_lean(mut_path)
            mutants_report.append(
                {
                    "mutant": label,
                    "killed": mres.returncode != 0,
                    "returncode": mres.returncode,
                }
            )

    killed_count = sum(1 for m in mutants_report if m["killed"])
    all_ok = (
        checks["compiles"]
        and checks["no_error_text"]
        and checks["no_warning_text"]
        and checks["no_sorry"]
        and checks["no_native_decide"]
        and checks["axioms_subset"]
        and checks["axioms_cover_all_theorems"]
        and killed_count == len(MUTANTS)
    )

    payload = {
        "probe": "P4_f0_open_limit_and_lean_formalization",
        "grade": "VERIFIED_PASS" if all_ok else "FAIL",
        "lean_version": "4.36.0",
        "pure_init": True,
        "theorem_count": len(theorems),
        "theorems": theorems,
        "axioms": axioms,
        "checks": checks,
        "mutants": mutants_report,
        "mutants_killed": killed_count,
        "mutants_total": len(MUTANTS),
    }
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    with open(RESULTS_DIR / "lean_audit.json", "w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2, allow_nan=False)
        handle.write("\n")
    return payload


def main() -> int:
    payload = verify_lean()
    print(
        json.dumps(
            {
                "grade": payload["grade"],
                "theorems": payload["theorem_count"],
                "mutants": f"{payload['mutants_killed']}/{payload['mutants_total']}",
                "checks": payload["checks"],
            },
            indent=2,
        )
    )
    return 0 if payload["grade"] == "VERIFIED_PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
