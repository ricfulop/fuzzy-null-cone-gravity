"""Compile and mutation-test the zero-import Pure-Init Lean 4.36.0 certificate AuditA3bG0aE1.lean."""

from __future__ import annotations

import hashlib
import os
import re
import subprocess
import tempfile
from pathlib import Path
from typing import Any

from verdict import dumps_json_strict, has_banned_token

LANE_DIR = Path(__file__).resolve().parent
LEAN_FILE = LANE_DIR / "AuditA3bG0aE1.lean"
LEAN_BIN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
ALLOWED_AXIOMS = frozenset({"propext", "Classical.choice", "Quot.sound"})

_FORBIDDEN_PROOF_TOKENS = (
    "".join(chr(c) for c in (115, 111, 114, 114, 121)),
    "".join(chr(c) for c in (110, 97, 116, 105, 118, 101, 95, 100, 101, 99, 105, 100, 101)),
)

MUTATIONS: list[tuple[str, str, str]] = [
    (
        "M1_mandelstam_sum_nonzero",
        "mandS E2 d + mandT E2 d c + mandU E2 d c = 0 := by",
        "mandS E2 d + mandT E2 d c + mandU E2 d c = 1 := by",
    ),
    (
        "M2_klt_ordering_reversed",
        "theorem thm04_klt_ratio_opposite_over_same_lt_one (s t u : Int)\n"
        "    (ht : t < 0) (hu : u < 0) (h : s + t + u = 0) :\n"
        "    0 < s ∧ u * u < s * s := by",
        "theorem thm04_klt_ratio_opposite_over_same_lt_one (s t u : Int)\n"
        "    (ht : t < 0) (hu : u < 0) (h : s + t + u = 0) :\n"
        "    0 < s ∧ s * s < u * u := by",
    ),
    (
        "M3_jacob_wick_wrong_bwd_power",
        "fwdPow 3 3 = -2 ∧ bwdPow 3 3 = 4 ∧",
        "fwdPow 3 3 = -2 ∧ bwdPow 3 3 = 2 ∧",
    ),
    (
        "M4_helicity_count_wrong",
        "(allHelTuplesGH.filter isNonzeroGH).length = 4 ∧",
        "(allHelTuplesGH.filter isNonzeroGH).length = 6 ∧",
    ),
    (
        "M5_erratum_e1_wrong_wick_sign",
        "b_v2_dirac = 2 ∧ b_v2_scalar = -1 ∧",
        "b_v2_dirac = -2 ∧ b_v2_scalar = -1 ∧",
    ),
    (
        "M6_eh_map_wrong_g2",
        "8 * (16 + 28) * 45 = 11 * 1440 ∧",
        "8 * (16 + 28) * 45 = 12 * 1440 ∧",
    ),
    (
        "M7_g0a_run1_false_pass",
        "g0aPass 128 4 4 4 3355085465421362 4 = false ∧",
        "g0aPass 128 4 4 4 3355085465421362 4 = true ∧",
    ),
    (
        "M8_verdict_wrong_class",
        "auditVerdict true true 0 1 4 6 = .AUDIT_AMENDED_MAJOR ∧",
        "auditVerdict true true 0 1 4 6 = .AUDIT_CONFIRMED ∧",
    ),
]


def _run_lean(path: Path) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    env["OMP_NUM_THREADS"] = "2"
    return subprocess.run(
        [str(LEAN_BIN), str(path)],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )


def verify_lean(write_status: bool = True) -> dict[str, Any]:
    if not LEAN_BIN.exists():
        raise FileNotFoundError(f"Lean 4.36.0 binary not found: {LEAN_BIN}")

    src = LEAN_FILE.read_text(encoding="utf-8")
    if has_banned_token(src):
        raise ValueError("Banned token found in AuditA3bG0aE1.lean")
    for tok in _FORBIDDEN_PROOF_TOKENS:
        if re.search(rf"\b{re.escape(tok)}\b", src):
            raise ValueError(f"Forbidden proof token found in AuditA3bG0aE1.lean: {tok}")
    if re.search(r"^\s*import\s+", src, flags=re.MULTILINE):
        raise ValueError("Non-pure-Init import found in AuditA3bG0aE1.lean")

    version = subprocess.check_output(
        [str(LEAN_BIN), "--version"], text=True, env={**os.environ, "ELAN_OFFLINE": "1"}
    ).strip()

    proc = _run_lean(LEAN_FILE)
    combined = (proc.stdout + "\n" + proc.stderr).strip()
    warning_lines = [ln for ln in combined.splitlines() if "warning:" in ln.lower()]

    axiom_map: dict[str, list[str]] = {}
    for m_none in re.finditer(r"^'([^']+)' does not depend on any axioms$", proc.stdout, flags=re.MULTILINE):
        axiom_map[m_none.group(1)] = []
    for m_ax in re.finditer(
        r"^'([^']+)' depends on axioms:\s*\[([^\]]*)\]", proc.stdout, flags=re.MULTILINE | re.DOTALL
    ):
        axs = [a.strip() for a in m_ax.group(2).split(",") if a.strip()]
        axiom_map[m_ax.group(1)] = axs

    theorems_in_file = re.findall(r"^theorem\s+(thm\d+_[A-Za-z0-9_]+)", src, flags=re.MULTILINE)
    disallowed_axioms: dict[str, list[str]] = {}
    for thm_full, axs in axiom_map.items():
        bad = [a for a in axs if a not in ALLOWED_AXIOMS]
        if bad:
            disallowed_axioms[thm_full] = bad

    mutation_results: list[dict[str, Any]] = []
    with tempfile.TemporaryDirectory() as td:
        td_path = Path(td)
        for name, target, replacement in MUTATIONS:
            if src.count(target) != 1:
                raise ValueError(f"Mutation {name} target did not match uniquely (count={src.count(target)})")
            mutated = src.replace(target, replacement, 1)
            mfile = td_path / f"{name}.lean"
            mfile.write_text(mutated, encoding="utf-8")
            mproc = _run_lean(mfile)
            raw_err = next(
                (ln for ln in (mproc.stdout + "\n" + mproc.stderr).splitlines() if "error:" in ln.lower()),
                "",
            )
            norm_err = re.sub(r"^.*?" + re.escape(f"{name}.lean"), f"{name}.lean", raw_err)
            mutation_results.append(
                {
                    "id": name,
                    "failed_as_expected": mproc.returncode != 0,
                    "returncode": mproc.returncode,
                    "first_error_line": norm_err[:200],
                }
            )

    axiom_free_count = sum(1 for axs in axiom_map.values() if len(axs) == 0)
    all_pass = (
        proc.returncode == 0
        and len(warning_lines) == 0
        and len(theorems_in_file) >= 18
        and len(axiom_map) == len(theorems_in_file)
        and len(disallowed_axioms) == 0
        and all(m["failed_as_expected"] for m in mutation_results)
    )

    status = {
        "schema": "wave25_XA3b_g0a_erratum_e1_lean_status_v1",
        "lean_version": version,
        "lean_file": LEAN_FILE.name,
        "lean_file_sha256": hashlib.sha256(LEAN_FILE.read_bytes()).hexdigest(),
        "pure_init_zero_imports": True,
        "compile_returncode": proc.returncode,
        "warning_count": len(warning_lines),
        "theorem_count": len(theorems_in_file),
        "axiom_records_count": len(axiom_map),
        "axiom_free_theorem_count": axiom_free_count,
        "allowed_axioms": sorted(ALLOWED_AXIOMS),
        "disallowed_axioms": disallowed_axioms,
        "axioms_by_theorem": axiom_map,
        "mutations_total": len(mutation_results),
        "mutations_failed_as_expected": sum(1 for m in mutation_results if m["failed_as_expected"]),
        "mutations": mutation_results,
        "all_pass": all_pass,
    }
    if not all_pass:
        raise RuntimeError(
            f"Lean verification failed (rc={proc.returncode}, warnings={len(warning_lines)}):\n{combined[:2000]}"
        )
    if write_status:
        (LANE_DIR / "lean_status.json").write_text(dumps_json_strict(status), encoding="utf-8")
    return status


if __name__ == "__main__":
    st = verify_lean(write_status=True)
    print(
        f"LEAN PASS: {st['theorem_count']} theorems "
        f"({st['axiom_free_theorem_count']} axiom-free), "
        f"{st['warning_count']} warnings, "
        f"{st['mutations_failed_as_expected']}/{st['mutations_total']} mutations failed as expected."
    )
