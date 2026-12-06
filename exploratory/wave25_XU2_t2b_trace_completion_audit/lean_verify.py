"""Pure-Init Lean 4.36.0 compiler and live-mutation verifier for X-U2-T2b."""

from __future__ import annotations

import hashlib
import os
import re
import subprocess
import tempfile
from pathlib import Path
from typing import Any

from verdict import dumps_json_strict

HERE = Path(__file__).resolve().parent
LEAN_FILE = HERE / "AuditU2T2b.lean"
STATUS_JSON = HERE / "lean_status.json"
LEAN_BIN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")

ALLOWED_AXIOMS = frozenset({"propext", "Classical.choice", "Quot.sound"})
FORBIDDEN_TOKENS = ("sorry", "admit", "native_decide", "axiom ", "implemented_by")

MUTATIONS: list[tuple[str, str, str, str]] = [
    (
        "M1_pure_gauge_wrong_factor",
        "Corrupt pure-gauge trace factor 2 to 4 in pure_gauge_trace_identity",
        "2 * (k0 * x0 - k1 * x1 - k2 * x2 - k3 * x3)",
        "4 * (k0 * x0 - k1 * x1 - k2 * x2 - k3 * x3)",
    ),
    (
        "M2_em_traceless_wrong_cg",
        "Claim cG = 2 instead of cG = 1 in em_stress_tensor_4d_traceless",
        "(cg = 1 → 4 * f2 - 4 * (cg * f2) = 0)",
        "(cg = 2 → 4 * f2 - 4 * (cg * f2) = 0)",
    ),
    (
        "M3_fermion_contact_sum_instead_of_diff",
        "Claim cf * rf + cc * (-rf) = (cf + cc) * rf instead of (cf - cc) * rf",
        "theorem fermion_contact_onshell_cancellation (cf cc rf : Int) :\n    cf * rf + cc * (-rf) = (cf - cc) * rf",
        "theorem fermion_contact_onshell_cancellation (cf cc rf : Int) :\n    cf * rf + cc * (-rf) = (cf + cc) * rf",
    ),
    (
        "M4_graviton_collinearity_wrong_coeff",
        "Corrupt 2*d + cg - 1 to d + cg - 1 in graviton_only_collinearity",
        "(-rg) + d * (2 * rg) + cg * rg = (2 * d + cg - 1) * rg",
        "(-rg) + d * (2 * rg) + cg * rg = (d + cg - 1) * rg",
    ),
    (
        "M5_cramer_sym_wrong_det",
        "Corrupt archived sym determinant -3456 to -1728 in exact_row_cramer_sym",
        "det = -3456 ∧ det ≠ 0 ∧ numD = 0 ∧ numG = det",
        "det = -1728 ∧ det ≠ 0 ∧ numD = 0 ∧ numG = det",
    ),
    (
        "M6_gram_graviton_nonzero_det",
        "Claim rank-1 graviton-only Gram det equals 1 instead of 0",
        "(4 * g) * g - (2 * g) * (2 * g) = 0",
        "(4 * g) * g - (2 * g) * (2 * g) = 1",
    ),
    (
        "M7_grid_wrong_count",
        "Claim 72 + 54 = 120 instead of 126 in u2t2b_grid_and_xi_k2_exact",
        "72 + 54 = 126 ∧",
        "72 + 54 = 120 ∧",
    ),
    (
        "M8_verdict_false_confirmed",
        "Claim 0C/0M/4m/6P reduces to AUDIT_CONFIRMED instead of AUDIT_CONFIRMED_WITH_MINOR_NOTES",
        "reduceVerdict 0 0 0 0 4 6 = .AUDIT_CONFIRMED_WITH_MINOR_NOTES",
        "reduceVerdict 0 0 0 0 4 6 = .AUDIT_CONFIRMED",
    ),
]


def _run_lean(path: Path) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    return subprocess.run(
        [str(LEAN_BIN), str(path)],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )


def _parse_axioms(stdout: str) -> dict[str, list[str]]:
    axioms: dict[str, list[str]] = {}
    for m in re.finditer(r"^'([^']+)' does not depend on any axioms$", stdout, flags=re.MULTILINE):
        axioms[m.group(1)] = []
    for m in re.finditer(
        r"^'([^']+)' depends on axioms:\s*\[([^\]]*)\]",
        stdout,
        flags=re.MULTILINE | re.DOTALL,
    ):
        raw = m.group(2)
        items = [tok.strip() for tok in raw.replace("\n", " ").split(",") if tok.strip()]
        axioms[m.group(1)] = sorted(items)
    return dict(sorted(axioms.items()))


def verify_lean(*, write_status: bool = True) -> dict[str, Any]:
    if not LEAN_BIN.exists():
        raise FileNotFoundError(f"Lean 4.36.0 binary not found at {LEAN_BIN}")
    src = LEAN_FILE.read_text(encoding="utf-8")

    import_lines = [ln for ln in src.splitlines() if ln.strip().startswith("import ")]
    forbidden_hits = [tok for tok in FORBIDDEN_TOKENS if tok in src]
    if import_lines:
        raise ValueError(f"Pure-Init Lean file must have 0 imports, found: {import_lines}")
    if forbidden_hits:
        raise ValueError(f"Forbidden Lean tokens found in source: {forbidden_hits}")

    ver_proc = subprocess.run([str(LEAN_BIN), "--version"], capture_output=True, text=True, check=True)
    lean_version = ver_proc.stdout.strip().splitlines()[0]

    proc = _run_lean(LEAN_FILE)
    combined = (proc.stdout + "\n" + proc.stderr).strip()
    warning_lines = [ln for ln in combined.splitlines() if ": warning:" in ln]
    error_lines = [ln for ln in combined.splitlines() if ": error" in ln]
    axioms_map = _parse_axioms(proc.stdout)
    all_axioms = sorted({ax for axs in axioms_map.values() for ax in axs})
    disallowed = [ax for ax in all_axioms if ax not in ALLOWED_AXIOMS]

    if proc.returncode != 0 or warning_lines or error_lines or disallowed:
        raise RuntimeError(
            f"Lean verification failed: rc={proc.returncode}, warnings={len(warning_lines)}, "
            f"errors={len(error_lines)}, disallowed_axioms={disallowed}\n{combined}"
        )

    axiom_free = sorted(k for k, v in axioms_map.items() if not v)

    mutation_results: list[dict[str, Any]] = []
    with tempfile.TemporaryDirectory(prefix="xu2_t2b_lean_mut_") as td:
        td_path = Path(td)
        for name, desc, target, replacement in MUTATIONS:
            count = src.count(target)
            if count != 1:
                raise ValueError(f"Mutation {name} target expected count 1, got {count}")
            mut_src = src.replace(target, replacement, 1)
            mut_file = td_path / f"{name}.lean"
            mut_file.write_text(mut_src, encoding="utf-8")
            mproc = _run_lean(mut_file)
            mcomb = (mproc.stdout + "\n" + mproc.stderr).strip()
            err_ln = next((ln for ln in mcomb.splitlines() if ": error" in ln), "")
            norm_err = re.sub(r"^.*?" + re.escape(f"{name}.lean"), f"{name}.lean", err_ln)
            failed_as_expected = mproc.returncode != 0
            mutation_results.append(
                {
                    "id": name,
                    "description": desc,
                    "returncode": mproc.returncode,
                    "failed_as_expected": failed_as_expected,
                    "first_error": norm_err,
                }
            )
            if not failed_as_expected:
                raise RuntimeError(f"Mutation {name} unexpectedly compiled!")

    status = {
        "schema": "wave25_XU2_t2b_lean_status_v1",
        "lean_version": lean_version,
        "lean_file": LEAN_FILE.name,
        "lean_file_sha256": hashlib.sha256(LEAN_FILE.read_bytes()).hexdigest(),
        "zero_imports": len(import_lines) == 0,
        "forbidden_tokens_count": len(forbidden_hits),
        "compile_returncode": proc.returncode,
        "warning_count": len(warning_lines),
        "error_count": len(error_lines),
        "theorem_count": len(axioms_map),
        "axiom_free_count": len(axiom_free),
        "axiom_free_theorems": axiom_free,
        "axioms_used_union": all_axioms,
        "classical_choice_used": "Classical.choice" in all_axioms,
        "all_axioms_allowed": len(disallowed) == 0,
        "theorem_axioms": axioms_map,
        "mutations_tested": len(mutation_results),
        "mutations_failed_as_expected": sum(1 for m in mutation_results if m["failed_as_expected"]),
        "mutations": mutation_results,
    }
    if write_status:
        STATUS_JSON.write_text(dumps_json_strict(status), encoding="utf-8")
    return status


if __name__ == "__main__":
    res = verify_lean(write_status=True)
    print(
        f"LEAN_VERIFY_PASS: thms={res['theorem_count']} "
        f"(axiom_free={res['axiom_free_count']}, classical_choice={res['classical_choice_used']}) "
        f"warnings={res['warning_count']} muts={res['mutations_failed_as_expected']}/{res['mutations_tested']}"
    )
