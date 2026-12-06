"""Offline Lean 4.36.0 verification and live mutation harness for X25-E-QCD."""

from __future__ import annotations

import hashlib
import os
import re
import subprocess
import tempfile
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parent
LEAN_FILE = ROOT / "QcdMisalignmentAudit.lean"
LEAN_BIN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}

EXPECTED_THEOREMS = [
    "QcdMisalignmentAudit.thm01_beta_monotone_in_AI",
    "QcdMisalignmentAudit.thm02_beta_inversion_exact",
    "QcdMisalignmentAudit.thm03_r_iso_As_pi_cancellation",
    "QcdMisalignmentAudit.thm04_H_iso_lt_H_PQ_iff_AI_lt_Dsq",
    "QcdMisalignmentAudit.thm05_universal_PQ_non_dominance_frozen",
    "QcdMisalignmentAudit.thm06_D_positive_lower_bound_rational",
    "QcdMisalignmentAudit.thm07_omega_dm_rational_enclosure",
    "QcdMisalignmentAudit.thm08_derivative_exponent_coupling",
    "QcdMisalignmentAudit.thm09_r_iso_scaling_xi_squared",
    "QcdMisalignmentAudit.thm10_strict_boundary_deadband_separation",
    "QcdMisalignmentAudit.thm11_pq_restored_implies_beta_near_one",
    "QcdMisalignmentAudit.thm12_audit_verdict_soundness",
]

LIVE_MUTATIONS: list[tuple[str, str, str]] = [
    (
        "mut01_false_pq_dominance_bound",
        "21 * 245 * 100 * (Dd * Dd) < 25 * 9755 * (Dn * Dn)",
        "21 * 245 * 100 * (Dd * Dd) < 20 * 9755 * (Dn * Dn)",
    ),
    (
        "mut02_false_D_lower_bound",
        "6366 * (tn * anh_d) < (2 * td * anh_d + tn * anh_n) * 10000",
        "6367 * (tn * anh_d) < (2 * td * anh_d + tn * anh_n) * 10000",
    ),
    (
        "mut03_false_omega_dm_upper",
        "11940000 * 10000000000 < 2630699439 * (6737 * 6737)",
        "11940000 * 10000000000 < 2630699438 * (6737 * 6737)",
    ),
    (
        "mut04_false_verdict_mapping",
        "classifyAudit 0 1 3 = .amendedWithMajorCorrections",
        "classifyAudit 0 1 3 = .confirmedWithMinorNotes",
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

    # Static hygiene checks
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

    # Parse #print axioms output
    axiom_map: dict[str, list[str]] = {}
    for line in proc.stdout.splitlines():
        m = re.match(r"^'([^']+)' depends on axioms: \[([^\]]*)\]$", line.strip())
        if m:
            thm = m.group(1)
            axioms = [a.strip() for a in m.group(2).split(",") if a.strip()]
            axiom_map[thm] = axioms

    missing = [t for t in EXPECTED_THEOREMS if t not in axiom_map]
    if missing:
        raise AssertionError(f"Missing axiom reports for theorems: {missing}")

    disallowed: dict[str, list[str]] = {}
    all_axioms: set[str] = set()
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
                    {
                        "name": name,
                        "killed": killed,
                        "returncode": mproc.returncode,
                    }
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

    result = verify_lean(run_mutations=True)
    print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))
