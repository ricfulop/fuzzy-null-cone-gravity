"""Task M4 verifier: compiles MatchingA4.lean with pure-Init Lean 4.36.0 and runs live mutations."""
from __future__ import annotations

import json
import os
from pathlib import Path
import re
import subprocess
import tempfile
import time

ROOT = Path(__file__).resolve().parent.parent
LEAN_FILE = ROOT / "lean" / "MatchingA4.lean"
LEAN_BIN = Path(
    os.environ.get(
        "LEAN4_BIN",
        "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean",
    )
)
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}

MUTATIONS = [
    (
        "M1_allow_power_8_contact",
        "p = 0 ∨ p = 6 ∨ p = 10 ∨ p = 12 ∨ p = 14",
        "p = 0 ∨ p = 6 ∨ p = 8 ∨ p = 10 ∨ p = 12 ∨ p = 14",
        "Adding forbidden degree-1 (power-8) contact must break no_one_loop_shift_g2",
    ),
    (
        "M2_corrupt_deg3_logL_coeff",
        "theorem deg3_logL_cancel : (5 : Int) + (6 + 1 + (-8) + (-4)) = 0 := by decide",
        "theorem deg3_logL_cancel : (4 : Int) + (6 + 1 + (-8) + (-4)) = 0 := by decide",
        "Corrupting M_L log-L coefficient from 5 to 4 must fail exact cancellation",
    ),
    (
        "M3_omit_g0_squared_50_50_channel",
        "theorem deg4_logL_50_50_cancel : (2 : Int) + ((-1) + (-1)) = 0 := by decide",
        "theorem deg4_logL_50_50_cancel : (2 : Int) + ((-1) + 0) = 0 := by decide",
        "Dropping the 50% g0^2 bubble contribution must fail Degree-4 log-L cancellation",
    ),
    (
        "M4_corrupt_interval_add_hi",
        "  hi := Rat.add a.hi b.hi",
        "  hi := Rat.add a.lo b.lo",
        "Corrupting RatBox.add upper bound must break box_add_sound / conversion_enclosure_sound",
    ),
    (
        "M5_corrupt_verdict_fail_dominance",
        "  if m1 = Grade.FAIL ∨ m2 = Grade.FAIL ∨ m3 = Grade.FAIL ∨ m4 = Grade.FAIL then\n    OverallVerdict.L1D_FAIL_OBSTRUCTED",
        "  if m1 = Grade.FAIL ∨ m2 = Grade.FAIL ∨ m3 = Grade.FAIL ∨ m4 = Grade.FAIL then\n    OverallVerdict.L1D_OPEN_GAP",
        "Weakening FAIL dominance to OPEN_GAP must break fail_dominates",
    ),
]


def _run_lean(path: Path) -> subprocess.CompletedProcess:
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    return subprocess.run(
        [str(LEAN_BIN), str(path)],
        capture_output=True,
        text=True,
        env=env,
        timeout=120,
        check=False,
    )


def _parse_axioms(stdout: str) -> dict[str, list[str]]:
    axioms: dict[str, list[str]] = {}
    for line in stdout.splitlines():
        m = re.match(r"^'([^']+)' depends on axioms: \[([^\]]*)\]$", line.strip())
        if m:
            thm = m.group(1)
            raw = m.group(2).strip()
            axioms[thm] = [x.strip() for x in raw.split(",") if x.strip()] if raw else []
        else:
            m0 = re.match(r"^'([^']+)' does not depend on any axioms$", line.strip())
            if m0:
                axioms[m0.group(1)] = []
    return axioms


def run() -> dict:
    t0 = time.monotonic()
    src = LEAN_FILE.read_text(encoding="utf-8")

    # Static hygiene checks on Lean source (code outside comments)
    code_only = re.sub(r"/-.*?-/", "", src, flags=re.DOTALL)
    code_only = re.sub(r"--[^\n]*", "", code_only)
    has_sorry = bool(re.search(r"\bsorry\b", code_only))
    has_native_decide = bool(re.search(r"\bnative_decide\b", code_only))
    has_mathlib = bool(re.search(r"^\s*import\s+", code_only, flags=re.MULTILINE))
    declared_theorems = re.findall(r"^\s*theorem\s+([A-Za-z0-9_']+)", code_only, flags=re.MULTILINE)

    proc = _run_lean(LEAN_FILE)
    version_proc = subprocess.run(
        [str(LEAN_BIN), "--version"], capture_output=True, text=True, check=False
    )
    lean_version = version_proc.stdout.strip().splitlines()[0] if version_proc.stdout.strip() else "unknown"

    axiom_map = _parse_axioms(proc.stdout)
    all_axioms = sorted({ax for axs in axiom_map.values() for ax in axs})
    axioms_allowed = (
        len(axiom_map) == len(declared_theorems)
        and set(all_axioms).issubset(ALLOWED_AXIOMS)
    )
    warnings = [
        ln for ln in (proc.stdout + "\n" + proc.stderr).splitlines()
        if "warning:" in ln.lower() or "error:" in ln.lower()
    ]
    compiles_clean = (
        proc.returncode == 0
        and len(warnings) == 0
        and not proc.stderr.strip()
        and not has_native_decide
        and not has_mathlib
    )

    mutation_results = []
    with tempfile.TemporaryDirectory(prefix="a4_lean_mut_") as td:
        for mid, target, repl, desc in MUTATIONS:
            assert target in src, f"Mutation target missing for {mid}"
            mut_src = src.replace(target, repl, 1)
            assert mut_src != src, f"Mutation {mid} had no effect"
            mpath = Path(td) / f"{mid}.lean"
            mpath.write_text(mut_src, encoding="utf-8")
            mp = _run_lean(mpath)
            killed = mp.returncode != 0
            first_err = next(
                (ln for ln in (mp.stdout + "\n" + mp.stderr).splitlines() if "error:" in ln.lower()),
                (mp.stdout + mp.stderr).strip()[:200],
            )
            mutation_results.append({
                "id": mid,
                "description": desc,
                "returncode": mp.returncode,
                "killed": killed,
                "first_error": first_err,
            })

    killed_count = sum(1 for m in mutation_results if m["killed"])
    elapsed = round(time.monotonic() - t0, 3)

    out = {
        "task": "M4_lean_formalization",
        "lean_version": lean_version,
        "source_file": "lean/MatchingA4.lean",
        "wall_seconds": elapsed,
        "theorem_count": len(declared_theorems),
        "declared_theorems": declared_theorems,
        "pure_init_no_imports": not has_mathlib,
        "zero_sorry": not has_sorry,
        "zero_native_decide": not has_native_decide,
        "compiles_clean": compiles_clean,
        "returncode": proc.returncode,
        "warnings_or_errors": warnings,
        "axioms_by_theorem": axiom_map,
        "unique_axioms_used": all_axioms,
        "axioms_allowed": axioms_allowed,
        "mutations": mutation_results,
        "mutations_killed": killed_count,
        "mutations_total": len(mutation_results),
        "gate_booleans": {
            "compiles_clean": compiles_clean,
            "zero_sorry": not has_sorry,
            "axioms_allowed": axioms_allowed,
            "mutations_killed": killed_count,
        },
    }
    res_dir = ROOT / "results"
    res_dir.mkdir(parents=True, exist_ok=True)
    (res_dir / "lean_status.json").write_text(
        json.dumps(out, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8"
    )
    return out


if __name__ == "__main__":
    r = run()
    print("Lean version:", r["lean_version"])
    print("Clean:", r["compiles_clean"], "Theorems:", r["theorem_count"], "Axioms:", r["unique_axioms_used"])
    print("Mutations killed:", f"{r['mutations_killed']}/{r['mutations_total']}")
    if not r["compiles_clean"]:
        print("Warnings/Errors:", r["warnings_or_errors"])
