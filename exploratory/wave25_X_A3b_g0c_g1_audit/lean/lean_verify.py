"""Compile A3bG0cG1Audit.lean with Lean 4.36.0 and verify 8 live mutation kills."""

from __future__ import annotations

import json
import re
import subprocess
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEAN_FILE = HERE / "A3bG0cG1Audit.lean"
LEAN_BIN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}

MUTATIONS = [
    (
        "M1_min_degree_13",
        "12 ≤ (a1 + b1) + (a2 + b2) + (a3 + b3) + (a4 + b4)",
        "13 ≤ (a1 + b1) + (a2 + b2) + (a3 + b3) + (a4 + b4)",
    ),
    (
        "M2_mhv_feasible",
        "¬ isLooplessGraphDeg 2 0 4 0 ∧",
        "isLooplessGraphDeg 2 0 4 0 ∧",
    ),
    (
        "M3_feasible_count_5",
        ").length = 4 ∧",
        ").length = 5 ∧",
    ),
    (
        "M4_basalt_wrong_coeff",
        "B * B + C * C = A * A + 2 * (B * C) := by",
        "B * B + C * C = A * A + 3 * (B * C) := by",
    ),
    (
        "M5_global_dim_7",
        "2 + 2 + 1 + 1 = 6 ∧",
        "2 + 2 + 1 + 1 = 7 ∧",
    ),
    (
        "M6_corrupt_op_matrix",
        "| 4 => [⟨2,0⟩, ⟨4,0⟩, ⟨2,0⟩, ⟨4,0⟩, ⟨0,0⟩, ⟨0,0⟩]",
        "| 4 => [⟨2,0⟩, ⟨5,0⟩, ⟨2,0⟩, ⟨4,0⟩, ⟨0,0⟩, ⟨0,0⟩]",
    ),
    (
        "M7_corrupt_schouten_op_rel",
        "let id2 := gScale 4 r7 == gAdd (gScale 2 r4) r3",
        "let id2 := gScale 4 r7 == gAdd (gScale 3 r4) r3",
    ),
    (
        "M8_corrupt_ka_window",
        "0 < (M2 + X) + a ∧ 0 < (M2 + X) + t - a",
        "0 < (M2 + X) + a ∧ 1 < (M2 + X) + t - a",
    ),
]


def run_lean(path: Path) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [str(LEAN_BIN), str(path)],
        capture_output=True,
        text=True,
        check=False,
    )


def verify_lean() -> dict:
    src = LEAN_FILE.read_text(encoding="utf-8")
    sorry_count = len(re.findall(r"\bsorry\b", src))
    native_decide_count = len(re.findall(r"\bnative_decide\b", src))
    theorem_names = re.findall(r"^theorem\s+(\w+)", src, re.MULTILINE)

    proc = run_lean(LEAN_FILE)
    combined = proc.stdout + "\n" + proc.stderr
    warnings = [ln for ln in combined.splitlines() if "warning:" in ln.lower()]

    axiom_blocks = re.findall(
        r"'([^']+)' depends on axioms: \[([^\]]*)\]", combined, re.DOTALL
    )
    no_axiom_lines = re.findall(
        r"'([^']+)' does not depend on any axioms", combined
    )
    axioms_seen: set[str] = set()
    for _, ax_list in axiom_blocks:
        for ax in ax_list.split(","):
            tok = ax.strip()
            if tok:
                axioms_seen.add(tok)

    checked_thms = {name.split(".")[-1] for name, _ in axiom_blocks} | {
        name.split(".")[-1] for name in no_axiom_lines
    }

    mutation_results = []
    with tempfile.TemporaryDirectory() as td:
        for mid, target, replacement in MUTATIONS:
            occurrences = src.count(target)
            if occurrences != 1:
                raise RuntimeError(f"Mutation {mid} matched {occurrences} times (expected 1)")
            mut_path = Path(td) / f"{mid}.lean"
            mut_path.write_text(src.replace(target, replacement, 1), encoding="utf-8")
            mproc = run_lean(mut_path)
            mutation_results.append({"id": mid, "killed": mproc.returncode != 0, "rc": mproc.returncode})

    killed = sum(1 for m in mutation_results if m["killed"])
    disallowed = sorted(axioms_seen - ALLOWED_AXIOMS)
    passed = (
        proc.returncode == 0
        and len(warnings) == 0
        and sorry_count == 0
        and native_decide_count == 0
        and len(disallowed) == 0
        and set(theorem_names) == checked_thms
        and killed == len(MUTATIONS)
    )
    return {
        "lean_version": subprocess.check_output([str(LEAN_BIN), "--version"], text=True).strip(),
        "returncode": proc.returncode,
        "theorem_count": len(theorem_names),
        "theorems": theorem_names,
        "axioms_printed_count": len(checked_thms),
        "axioms_used": sorted(axioms_seen),
        "disallowed_axioms": disallowed,
        "warnings": len(warnings),
        "sorry": sorry_count,
        "native_decide": native_decide_count,
        "mutations_killed": killed,
        "mutations_total": len(MUTATIONS),
        "mutations": mutation_results,
        "passed": passed,
    }


if __name__ == "__main__":
    res = verify_lean()
    print(json.dumps(res, indent=2))
    if not res["passed"]:
        raise SystemExit(1)
