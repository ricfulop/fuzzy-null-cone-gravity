"""Verify AuditC3.lean in Lean 4.36.0 pure Init + 5 live failing mutations."""

from __future__ import annotations

import json
import os
import re
import subprocess
import tempfile
from pathlib import Path

from verdict import FOLDER

LEAN_BIN = Path(
    "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
)
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}

C3_MUTATIONS: list[tuple[str, str, str]] = [
    (
        "c3_mut_claim_no_su5_z3_witnesses",
        "((a.val = 1 ∧ b.val = 0 ∧ c.val = 1 ∧ d.val = 2) ∨\n         (a.val = 2 ∧ b.val = 0 ∧ c.val = 2 ∧ d.val = 1))",
        "False",
    ),
    (
        "c3_mut_claim_su5_z4_no_dim5_safe_witness",
        "((a.val = 1 ∧ b.val = 3 ∧ c.val = 2 ∧ d.val = 0) ∨\n         (a.val = 3 ∧ b.val = 1 ∧ c.val = 2 ∧ d.val = 0))",
        "False",
    ),
    (
        "c3_mut_wrong_z4_dim5_residue_zero",
        "(3 * q10 + q5m) % 4 = 2",
        "(3 * q10 + q5m) % 4 = 0",
    ),
    (
        "c3_mut_wrong_s2_protection_even_charge",
        "(2 * n + 3) % 4 ≠ 0",
        "(2 * n + 2) % 4 ≠ 0",
    ),
    (
        "c3_mut_wrong_b3_qqql_allowed",
        "(3 * qQ + qL) % 3 ≠ 0",
        "(3 * qQ + qL) % 3 = 0",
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
            raw = m_list.group(2).strip()
            axioms[m_list.group(1)] = [a.strip() for a in raw.split(",") if a.strip()]
            continue
        m_none = re.match(r"^'([^']+)' does not depend on any axioms$", line.strip())
        if m_none:
            axioms[m_none.group(1)] = []
    return axioms


def run_lean_verification() -> dict[str, object]:
    lean_file = FOLDER / "AuditC3.lean"
    src = lean_file.read_text(encoding="utf-8")

    has_import = bool(re.search(r"^\s*import\s+", src, flags=re.MULTILINE))
    has_sorry = bool(re.search(r"\bsorry\b", src))
    has_native_decide = "native_decide" in src
    has_custom_axiom = bool(re.search(r"^\s*axiom\s+", src, flags=re.MULTILINE))

    version_proc = subprocess.run(
        [str(LEAN_BIN), "--version"],
        env={**os.environ, "ELAN_OFFLINE": "1"},
        capture_output=True,
        text=True,
        check=True,
    )
    proc = _run_lean(lean_file)
    combined = (proc.stdout + "\n" + proc.stderr).strip()
    warning_lines = [ln for ln in combined.splitlines() if "warning:" in ln.lower()]
    axioms = _parse_axioms(proc.stdout)
    disallowed = {
        thm: [a for a in ax if a not in ALLOWED_AXIOMS]
        for thm, ax in axioms.items()
        if any(a not in ALLOWED_AXIOMS for a in ax)
    }
    theorem_count = len(re.findall(r"^theorem\s+", src, flags=re.MULTILINE))

    mutations = []
    with tempfile.TemporaryDirectory(prefix="xc3_lean_mut_") as tmp:
        tmp_dir = Path(tmp)
        for mut_id, old, new in C3_MUTATIONS:
            if old not in src:
                raise RuntimeError(f"Mutation target not found: {mut_id}")
            mut_path = tmp_dir / f"{mut_id}.lean"
            mut_path.write_text(src.replace(old, new, 1), encoding="utf-8")
            mproc = _run_lean(mut_path)
            mutations.append(
                {
                    "id": mut_id,
                    "exit_code": mproc.returncode,
                    "failed_as_expected": mproc.returncode != 0,
                }
            )

    all_mut_failed = all(m["failed_as_expected"] for m in mutations)
    passed = (
        proc.returncode == 0
        and len(warning_lines) == 0
        and not has_import
        and not has_sorry
        and not has_native_decide
        and not has_custom_axiom
        and len(disallowed) == 0
        and len(axioms) == theorem_count
        and theorem_count > 0
        and all_mut_failed
        and len(mutations) >= 4
    )

    return {
        "lean_version": version_proc.stdout.strip(),
        "file": lean_file.name,
        "exit_code": proc.returncode,
        "pure_init_no_imports": not has_import,
        "has_sorry": has_sorry,
        "has_native_decide": has_native_decide,
        "has_custom_axiom": has_custom_axiom,
        "warning_count": len(warning_lines),
        "theorem_count": theorem_count,
        "axioms_by_theorem": axioms,
        "disallowed_axioms": disallowed,
        "mutations": mutations,
        "mutations_failed_count": sum(1 for m in mutations if m["failed_as_expected"]),
        "mutations_total": len(mutations),
        "grade": "PASS" if passed else "CRITICAL_FAIL",
    }


if __name__ == "__main__":
    print(json.dumps(run_lean_verification(), indent=2, allow_nan=False))
