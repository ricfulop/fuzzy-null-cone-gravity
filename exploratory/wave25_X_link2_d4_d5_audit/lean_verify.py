"""Verify AuditD5.lean and AuditD4.lean in Lean 4.36.0 pure Init + live mutations."""

from __future__ import annotations

import json
import os
import re
import subprocess
import tempfile
from pathlib import Path

from verdict import FOLDER, GATE_PATH, strict_loads

LEAN_BIN = Path(
    "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
)
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}

D5_MUTATIONS: list[tuple[str, str, str]] = [
    (
        "d5_mut_tighten_positive_lower_to_5_13",
        "4 * sumMass rs ≤ sumWeighted rs * 13",
        "5 * sumMass rs ≤ sumWeighted rs * 13",
    ),
    (
        "d5_mut_tighten_positive_upper_to_37_24",
        "sumWeighted rs * 24 ≤ 38 * sumMass rs",
        "sumWeighted rs * 24 ≤ 37 * sumMass rs",
    ),
    (
        "d5_mut_claim_omitted_T2_strictly_positive",
        "0 ≤ sumWeighted rs ∧ sumWeighted rs * 28 ≤ 46 * sumMass rs",
        "1 ≤ sumWeighted rs ∧ sumWeighted rs * 28 ≤ 46 * sumMass rs",
    ),
    (
        "d5_mut_wrong_threshold_bound_T_le_2D",
        "(hlt : T < 2 * D)",
        "(hlt : T ≤ 2 * D)",
    ),
]

D4_MUTATIONS: list[tuple[str, str, str]] = [
    (
        "d4_mut_wrong_isotropic_cov_1_11",
        "(2 * 1) * 12 = (3 * 8) * 1",
        "(2 * 1) * 11 = (3 * 8) * 1",
    ),
    (
        "d4_mut_wrong_original_freeze_4608_as_exact",
        "(54 * 16^2) = 13824",
        "(54 * 16^2) = 4608",
    ),
    (
        "d4_mut_claim_wrong_conj_equals_pooled",
        "gSub (gMul mScaled d) trUmUp = gMul ⟨1, 0⟩ d2",
        "gSub (gMul mScaled d) trUmUp = gMul ⟨0, 1⟩ d2",
    ),
    (
        "d4_mut_overtighten_psd_stf_bound_to_1_3",
        "≤ 2 * ((m1 + m2 + m3) * (m1 + m2 + m3))",
        "≤ 1 * ((m1 + m2 + m3) * (m1 + m2 + m3))",
    ),
]


def _run_lean(path: Path) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    return subprocess.run(
        [str(LEAN_BIN), str(path)],
        cwd=path.parent,
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )


def _parse_axioms(stdout: str) -> dict[str, list[str]]:
    axioms: dict[str, list[str]] = {}
    for line in stdout.splitlines():
        m_list = re.match(r"^'([^']+)' depends on axioms: \[([^\]]*)\]$", line.strip())
        if m_list:
            name = m_list.group(1)
            raw = m_list.group(2).strip()
            axioms[name] = [a.strip() for a in raw.split(",") if a.strip()]
            continue
        m_none = re.match(r"^'([^']+)' does not depend on any axioms$", line.strip())
        if m_none:
            axioms[m_none.group(1)] = []
    return axioms


def verify_lean_file(
    lean_file: Path,
    mutations: list[tuple[str, str, str]],
) -> dict[str, object]:
    src = lean_file.read_text(encoding="utf-8")
    # Check static prohibitions
    has_import = bool(re.search(r"^\s*import\s+", src, flags=re.MULTILINE))
    has_sorry = bool(re.search(r"\bsorry\b", src))
    has_native_decide = "native_decide" in src
    has_axiom_decl = bool(re.search(r"^\s*axiom\s+", src, flags=re.MULTILINE))

    proc = _run_lean(lean_file)
    combined = (proc.stdout + "\n" + proc.stderr).strip()
    warning_lines = [ln for ln in combined.splitlines() if "warning:" in ln.lower()]
    axioms = _parse_axioms(proc.stdout)
    disallowed_axioms = {
        thm: [a for a in ax_list if a not in ALLOWED_AXIOMS]
        for thm, ax_list in axioms.items()
        if any(a not in ALLOWED_AXIOMS for a in ax_list)
    }
    theorem_count = len(re.findall(r"^theorem\s+", src, flags=re.MULTILINE))

    mutation_results: list[dict[str, object]] = []
    with tempfile.TemporaryDirectory(prefix="lean_mut_") as tmp:
        tmp_dir = Path(tmp)
        for mut_id, old, new in mutations:
            if old not in src:
                raise RuntimeError(f"Mutation target not found in {lean_file.name}: {mut_id}")
            mutated_src = src.replace(old, new, 1)
            mut_path = tmp_dir / f"{mut_id}.lean"
            mut_path.write_text(mutated_src, encoding="utf-8")
            mproc = _run_lean(mut_path)
            mutation_results.append(
                {
                    "id": mut_id,
                    "exit_code": mproc.returncode,
                    "failed_as_expected": mproc.returncode != 0,
                }
            )

    all_mutations_failed = all(m["failed_as_expected"] for m in mutation_results)
    passed = (
        proc.returncode == 0
        and len(warning_lines) == 0
        and not has_import
        and not has_sorry
        and not has_native_decide
        and not has_axiom_decl
        and len(disallowed_axioms) == 0
        and len(axioms) == theorem_count
        and theorem_count > 0
        and all_mutations_failed
        and len(mutation_results) >= 3
    )

    return {
        "file": lean_file.name,
        "exit_code": proc.returncode,
        "pure_init_no_imports": not has_import,
        "has_sorry": has_sorry,
        "has_native_decide": has_native_decide,
        "has_custom_axiom": has_axiom_decl,
        "warning_count": len(warning_lines),
        "theorem_count": theorem_count,
        "axioms_by_theorem": axioms,
        "disallowed_axioms": disallowed_axioms,
        "mutations": mutation_results,
        "mutations_failed_count": sum(1 for m in mutation_results if m["failed_as_expected"]),
        "mutations_total": len(mutation_results),
        "grade": "PASS" if passed else "CRITICAL_FAIL",
    }


def run_all_lean_checks() -> dict[str, object]:
    version_proc = subprocess.run(
        [str(LEAN_BIN), "--version"],
        env={**os.environ, "ELAN_OFFLINE": "1"},
        capture_output=True,
        text=True,
        check=True,
    )
    d5_res = verify_lean_file(FOLDER / "AuditD5.lean", D5_MUTATIONS)
    d4_res = verify_lean_file(FOLDER / "AuditD4.lean", D4_MUTATIONS)
    return {
        "lean_version": version_proc.stdout.strip(),
        "D5": d5_res,
        "D4": d4_res,
    }


if __name__ == "__main__":
    print(json.dumps(run_all_lean_checks(), indent=2, allow_nan=False))
