"""Offline Lean 4.36.0 verifier and 5-mutation harness for X25-A-P4-RLOW."""

from __future__ import annotations

import hashlib
import os
import re
import subprocess
import tempfile
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parent
LEAN_FILE = ROOT / "P4RlowSturmAudit.lean"
LEAN_BIN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}

EXPECTED_THEOREMS = [
    "P4RlowSturmAudit.thm01_phi_normalization_exact",
    "P4RlowSturmAudit.thm02_Q1_l0_and_l2_identically_one",
    "P4RlowSturmAudit.thm03_mu4_and_mu6_exact_negativity",
    "P4RlowSturmAudit.thm04_Q1_l4_strictly_positive_all_nonneg_c1",
    "P4RlowSturmAudit.thm05_Q2_alternating_remainder_bound",
    "P4RlowSturmAudit.thm06_Q2cert_lower_bound_soundness",
    "P4RlowSturmAudit.thm07_C5_witness_513_over_1024",
    "P4RlowSturmAudit.thm08_D10_Q2_bounds_index_defect",
    "P4RlowSturmAudit.thm09_taylor3_fourier_mvt_soundness",
    "P4RlowSturmAudit.thm10_chebyshev_x_multiply_identity",
    "P4RlowSturmAudit.thm11_continuous_c1_convexity_extension",
    "P4RlowSturmAudit.thm12_window_vs_tail_disjointness_28p0033",
    "P4RlowSturmAudit.thm13_all_spin_composition",
    "P4RlowSturmAudit.thm14_audit_verdict_soundness",
]

LIVE_MUTATIONS: list[tuple[str, str, str]] = [
    (
        "mut01_false_mu0_normalization",
        "168 * cn + 7 * (2100 * cd - 51 * cn) + 3 * (63 * (cn - 60 * cd)) = 3360 * cd",
        "168 * cn + 7 * (2100 * cd - 51 * cn) + 3 * (63 * (cn - 60 * cd)) = 3361 * cd",
    ),
    (
        "mut02_false_C5_witness_sign",
        "(512 : Int) - 513 = -1 ∧ (512 : Int) - 513 < 0",
        "(512 : Int) - 513 = 1 ∧ (512 : Int) - 513 < 0",
    ),
    (
        "mut03_false_D10_threshold",
        "(204 - 2) + 1 > 200 + 1",
        "(202 - 2) + 1 > 200 + 1",
    ),
    (
        "mut04_false_chebyshev_x_mul",
        "2 * c * Tm + c * Tp1 + c * Tm1",
        "3 * c * Tm + c * Tp1 + c * Tm1",
    ),
    (
        "mut05_false_audit_verdict",
        "classifyAudit 0 0 2 = .confirmedWithMinorNotes",
        "classifyAudit 0 0 2 = .confirmedExact",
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
        timeout=60,
    )


def verify_lean(run_mutations: bool = True) -> dict[str, Any]:
    if not LEAN_BIN.exists():
        raise FileNotFoundError(f"Lean 4.36.0 binary not found: {LEAN_BIN}")
    source = LEAN_FILE.read_text(encoding="utf-8")
    source_sha256 = hashlib.sha256(LEAN_FILE.read_bytes()).hexdigest()

    has_sorry = bool(re.search(r"\bsorry\b", source))
    has_native_decide = bool(re.search(r"\bnative_decide\b", source))
    has_import = bool(re.search(r"^\s*import\s+", source, flags=re.MULTILINE))
    if has_sorry or has_native_decide or has_import:
        raise AssertionError(
            f"Lean static hygiene failed: sorry={has_sorry}, native_decide={has_native_decide}, import={has_import}"
        )

    proc = _run_lean(LEAN_FILE)
    combined = (proc.stdout + "\n" + proc.stderr).strip()
    if proc.returncode != 0:
        raise RuntimeError(f"Lean verification failed (rc={proc.returncode}):\n{combined}")
    if "warning:" in combined.lower():
        raise RuntimeError(f"Lean emitted warnings:\n{combined}")

    axiom_map: dict[str, list[str]] = {}
    for line in proc.stdout.splitlines():
        m = re.match(r"^'([^']+)' depends on axioms: \[([^\]]*)\]$", line.strip())
        if m:
            axiom_map[m.group(1)] = [a.strip() for a in m.group(2).split(",") if a.strip()]

    missing = [t for t in EXPECTED_THEOREMS if t not in axiom_map]
    if missing:
        raise AssertionError(f"Missing axiom reports for theorems: {missing}")

    all_axioms: set[str] = set()
    disallowed: dict[str, list[str]] = {}
    for thm, axs in axiom_map.items():
        all_axioms.update(axs)
        bad = [a for a in axs if a not in ALLOWED_AXIOMS]
        if bad:
            disallowed[thm] = bad
    if disallowed:
        raise AssertionError(f"Disallowed axioms detected: {disallowed}")

    mutation_results: list[dict[str, Any]] = []
    if run_mutations:
        with tempfile.TemporaryDirectory() as td:
            for name, target, replacement in LIVE_MUTATIONS:
                if target not in source:
                    raise AssertionError(f"Mutation target not found for {name}")
                mutated = source.replace(target, replacement, 1)
                mpath = Path(td) / f"{name}.lean"
                mpath.write_text(mutated, encoding="utf-8")
                mproc = _run_lean(mpath)
                killed = mproc.returncode != 0
                if not killed:
                    raise AssertionError(f"Live Lean mutation SURVIVED: {name}")
                mutation_results.append(
                    {"name": name, "killed": killed, "returncode": mproc.returncode}
                )

    ver_proc = subprocess.run(
        [str(LEAN_BIN), "--version"],
        capture_output=True,
        text=True,
        env={**os.environ, "ELAN_OFFLINE": "1"},
        timeout=15,
    )
    return {
        "lean_version": ver_proc.stdout.strip(),
        "lean_file": LEAN_FILE.name,
        "lean_sha256": source_sha256,
        "pure_init": not has_import,
        "theorem_count": len(EXPECTED_THEOREMS),
        "theorems": EXPECTED_THEOREMS,
        "axioms_used": sorted(all_axioms),
        "warnings": 0,
        "sorry_count": 0,
        "native_decide_count": 0,
        "mutations_tested": len(mutation_results),
        "mutations_killed": sum(1 for m in mutation_results if m["killed"]),
        "mutation_details": mutation_results,
        "status": "PASS",
    }


if __name__ == "__main__":
    import json

    print(json.dumps(verify_lean(run_mutations=True), indent=2, sort_keys=True, allow_nan=False))
