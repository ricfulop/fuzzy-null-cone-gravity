#!/usr/bin/env python3
"""Wave 35 Track W35-C2 -- Lean 4.36.0 Verification & Live Adversarial Mutation Harness.

Verifies lean/Wave35C2Audit.lean with Lean 4.36.0:
  - Pure Init (0 external imports)
  - 0 sorry, 0 admit, 0 axiom, 0 Classical.choice, 0 native_decide, 0 warnings
  - Audits #print axioms output across all 17 theorems
  - Executes 8 live adversarial mutations in a temporary directory and proves
    8/8 fail Lean compilation (returncode != 0)
  - Writes results/lean_status.json
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any

TRACK_DIR = Path(__file__).resolve().parent
LEAN_FILE = TRACK_DIR / "lean" / "Wave35C2Audit.lean"
RESULTS_DIR = TRACK_DIR / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)


def find_lean_binary() -> str:
    found = shutil.which("lean")
    if found:
        return found
    elan_lean = Path.home() / ".elan" / "bin" / "lean"
    if elan_lean.is_file():
        return str(elan_lean)
    raise FileNotFoundError("Lean 4 binary not found in PATH or ~/.elan/bin/lean")


MUTATIONS: list[tuple[str, str, str, str]] = [
    (
        "M01_forge_45weyl_BL_zero",
        "sum3BL_45 = -9",
        "sum3BL_45 = 0",
        "Claiming 45-Weyl (no nu_R) has vanishing 3(B-L) mixed gravitational anomaly must fail.",
    ),
    (
        "M02_forge_45weyl_CP2_index_even",
        "cp2Index45 % 2 = 1",
        "cp2Index45 % 2 = 0",
        "Claiming 45-Weyl CP^2 Spin^c Dirac index is even must fail.",
    ),
    (
        "M03_forge_45weyl_RP5_mod16_zero",
        "nWeyl45 % 16 = 13",
        "nWeyl45 % 16 = 0",
        "Claiming 45-Weyl cancels RP^5 Spin-Z_4 anomaly must fail.",
    ),
    (
        "M04_forge_c_Weyl_wrong_71_over_30",
        "292 * 30 = 73 * 120",
        "292 * 30 = 71 * 120",
        "Corrupting c_Weyl = 73/30 to 71/30 must fail.",
    ),
    (
        "M05_forge_G_ind_positive_at_xi_gt_1_6",
        "sixStrK1_48 sixXi < 0",
        "sixStrK1_48 sixXi > 0",
        "Claiming positive induced Newton constant for xi > 1/6 must fail.",
    ),
    (
        "M06_forge_A_ind_above_inv_e",
        "10 * 272 < 73 * 100",
        "10 * 272 > 73 * 100",
        "Reversing pure-induced xi=0 tachyon inequality A_ind < 1/e must fail.",
    ),
    (
        "M07_forge_str_a0_positive_dS",
        "strA0_matter_48 < 0",
        "strA0_matter_48 > 0",
        "Flipping quartic vacuum energy sign from AdS (str[a_0] = -68 < 0) to dS must fail.",
    ),
    (
        "M08_forge_constructive_option2_verdict",
        "Verdict.SCOPED_OBSTRUCTION_CURVED_SLAB_GRAVITY,\n       OptionClass.OPTION_3_MATTER_REGULATOR_NEEDING_INDEPENDENT_UV_GRAVITY_HOST",
        "Verdict.CONSTRUCTIVE_CURVED_CHIRAL_SM_GRAVITY_VIABLE,\n       OptionClass.OPTION_2_STANDALONE_4D_TOE_VIABLE",
        "Forging CONSTRUCTIVE / Option 2 verdict from observed W35-C2 flags must fail.",
    ),
]


def main() -> None:
    lean_bin = find_lean_binary()
    version_out = subprocess.check_output([lean_bin, "--version"], text=True).strip()
    assert "4.36.0" in version_out, f"Expected Lean 4.36.0, got: {version_out}"

    src = LEAN_FILE.read_text(encoding="utf-8")
    # Static hygiene checks on Lean source
    forbidden_patterns = {
        "import": re.compile(r"^\s*import\b", re.MULTILINE),
        "sorry": re.compile(r"\bsorry\b"),
        "admit": re.compile(r"\badmit\b"),
        "axiom_decl": re.compile(r"^\s*axiom\b", re.MULTILINE),
        "Classical.choice": re.compile(r"\bClassical\.choice\b"),
        "native_decide": re.compile(r"\bnative_decide\b"),
    }
    # Strip comments before checking keywords
    src_no_comments = re.sub(r"/-.*?-/", "", src, flags=re.DOTALL)
    src_no_comments = re.sub(r"--[^\n]*", "", src_no_comments)
    for label, pat in forbidden_patterns.items():
        assert pat.search(src_no_comments) is None, f"Forbidden Lean construct {label!r} found in {LEAN_FILE}"

    # Compile original file
    proc = subprocess.run(
        [lean_bin, str(LEAN_FILE)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, f"Lean check failed:\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
    assert "warning:" not in proc.stdout.lower() and "warning:" not in proc.stderr.lower(), (
        f"Lean emitted warnings:\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
    )

    # Parse #print axioms output
    axiom_lines = [ln.strip() for ln in proc.stdout.splitlines() if "depend" in ln and "axiom" in ln]
    assert len(axiom_lines) == 17, f"Expected 17 #print axioms lines, got {len(axiom_lines)}: {axiom_lines}"
    zero_axiom_theorems = [ln for ln in axiom_lines if "does not depend on any axioms" in ln]
    forbidden_axioms_used = [
        ln for ln in axiom_lines if any(bad in ln for bad in ("Classical.choice", "sorryAx", "Lean.ofReduceBool"))
    ]
    assert not forbidden_axioms_used, f"Forbidden axioms used: {forbidden_axioms_used}"

    # Execute 8 live adversarial mutations
    mutation_results: list[dict[str, Any]] = []
    with tempfile.TemporaryDirectory(prefix="w35c2_lean_mut_") as tmpdir:
        tmp_path = Path(tmpdir)
        for mut_id, target, repl, desc in MUTATIONS:
            assert target in src, f"Mutation target not found in Lean file for {mut_id}"
            mutated_src = src.replace(target, repl, 1)
            mut_file = tmp_path / f"{mut_id}.lean"
            mut_file.write_text(mutated_src, encoding="utf-8")
            mproc = subprocess.run(
                [lean_bin, str(mut_file)],
                capture_output=True,
                text=True,
                check=False,
            )
            rejected = mproc.returncode != 0
            assert rejected, f"Adversarial mutation {mut_id} UNEXPECTEDLY PASSED Lean!"
            first_err = next(
                (ln.strip() for ln in (mproc.stdout + "\n" + mproc.stderr).splitlines() if "error:" in ln.lower()),
                "compilation failed",
            )
            # Sanitize temp path out of error message
            first_err = re.sub(r"/[^\s:]+/", "", first_err)
            mutation_results.append({
                "id": mut_id,
                "description": desc,
                "rejected": True,
                "returncode": int(mproc.returncode),
                "error_excerpt": first_err[:180],
            })

    payload = {
        "lean_version": version_out,
        "file": "lean/Wave35C2Audit.lean",
        "file_sha256": hashlib.sha256(LEAN_FILE.read_bytes()).hexdigest(),
        "pure_init_only": True,
        "external_imports_count": 0,
        "sorry_count": 0,
        "admit_count": 0,
        "axiom_decl_count": 0,
        "classical_choice_used": False,
        "native_decide_used": False,
        "warnings_count": 0,
        "compiled_cleanly": True,
        "theorems_total": len(axiom_lines),
        "zero_axiom_theorems_count": len(zero_axiom_theorems),
        "axiom_audit_lines": axiom_lines,
        "live_mutations_total": len(mutation_results),
        "live_mutations_rejected": sum(1 for m in mutation_results if m["rejected"]),
        "mutations": mutation_results,
        "honest_bounded_scope": (
            "Certifies the exact finite/algebraic core (SM 45 vs 48 Weyl anomaly traces, CP^2 Spin^c "
            "index parity & I_6, RP^5 mod-16, S^4 instanton parity, SU(5) q^5, finite-H integer eta "
            "parity, Berger Pontryagin rational coefficient, Seeley-DeWitt c_Weyl=73/30 & a_Euler=253/90, "
            "exact fermion-vector G_ind^{-1} cancellation, minimal-xi tachyon bound A_ind < 100/272 < 1/e, "
            "Stelle A1c breach interval, str[a_0]=-68, and 3-way verdict classifier soundness). "
            "Continuum Galerkin spectral convergence and transcendental root finding are verified separately in Python."
        ),
    }

    out_path = RESULTS_DIR / "lean_status.json"
    out_path.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"Wrote {out_path}")
    print(f"  Lean {version_out}")
    print(f"  {payload['theorems_total']} theorems verified ({payload['zero_axiom_theorems_count']} zero-axiom), 0 warnings, {payload['live_mutations_rejected']}/{payload['live_mutations_total']} live adversarial mutations rejected.")


if __name__ == "__main__":
    main()
