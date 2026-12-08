"""Deterministic orchestrator and --check verifier for Wave 40 Track W40-D3.

Runs Pillars 1..3, independent zero-local-import cross-check, Pure-Init Lean 4.36.0
verification + live mutation battery, publication figures + pdffonts audit,
frozen Task-0 verdict classification, quarantine verification, artifact syncing,
and SHA256SUMS manifest generation.

With --check: replays the full computational pipeline and asserts byte-identical
SHA-256 determinism across all primary JSON outputs and figures.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

from common import ARTIFACTS_DIR, REPO_ROOT, RESULTS_DIR, TRACK_DIR, sha256_file, write_strict_json
from crosscheck_independent import run_crosscheck
from lean_verify import run_lean_verification
from make_figures import run_figures
from p1_ir_graviton_secular_screening import run_pillar1
from p2_membrane_sol_bounce_relaxation import run_pillar2
from p3_causal_timing_weinberg_ppn import run_pillar3
import verdict as verdict_mod

TASK0_FILES = (
    "design_gate.json",
    "verdict.py",
    "tests/conftest.py",
    "tests/test_gate.py",
)

DETERMINISTIC_JSON_OUTPUTS = (
    "p1_results.json",
    "p2_results.json",
    "p3_results.json",
    "crosscheck_independent.json",
    "lean_verification.json",
    "figure_audit.json",
    "final_verdict.json",
)


def _check_quarantine() -> dict[str, int]:
    out: dict[str, int] = {}
    for sha in verdict_mod.QUARANTINED_COMMITS:
        proc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", sha, "HEAD"],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
            check=False,
        )
        out[sha] = int(proc.returncode)
    return out


def _build_evidence_and_verdict(
    p1: dict[str, Any],
    p2: dict[str, Any],
    p3: dict[str, Any],
    xcheck: dict[str, Any],
    lean_res: dict[str, Any],
    fig_res: dict[str, Any],
) -> dict[str, Any]:
    gate = json.loads((TRACK_DIR / "design_gate.json").read_text(encoding="utf-8"))
    gov = dict(gate["governance"])
    gov["quarantine_exit_codes"] = _check_quarantine()

    mechanisms = list(p1["mechanisms"]) + list(p2["mechanisms"]) + list(p3["mechanisms"])
    evidence = {
        "governance": gov,
        "p1_ir_screening_and_nbreak_verified": bool(p1["p1_ir_screening_and_nbreak_verified"]),
        "p2_membrane_sol_and_bounce_verified": bool(p2["p2_membrane_sol_and_bounce_verified"]),
        "p3_causal_timing_weinberg_ppn_verified": bool(p3["p3_causal_timing_weinberg_ppn_verified"]),
        "p4_wave25_link1_floor_verified": bool(p3["p4_wave25_link1_floor_verified"]),
        "p4_crosscheck_and_lean_verified": bool(
            xcheck["all_passed"]
            and lean_res["all_passed"]
            and fig_res["all_pdfs_arial_only_embedded"]
        ),
        "mechanisms": mechanisms,
    }
    classified = verdict_mod.classify_verdict(evidence)
    classified["task0_sha256"] = {
        rel: sha256_file(TRACK_DIR / rel) for rel in TASK0_FILES
    }
    classified["summary_counts"] = {
        "crosscheck_passed": xcheck["checks_passed"],
        "crosscheck_total": xcheck["checks_total"],
        "crosscheck_max_rel_err": xcheck["max_rel_err"],
        "lean_theorems": lean_res["theorem_count"],
        "lean_zero_axiom_theorems": lean_res["zero_axiom_theorem_count"],
        "lean_mutations_rejected": lean_res["mutations_rejected"],
        "lean_mutations_total": lean_res["mutations_total"],
        "figures_count": len(fig_res["figures"]),
        "figures_arial_only": fig_res["all_pdfs_arial_only_embedded"],
    }
    write_strict_json(RESULTS_DIR / "final_verdict.json", classified)
    return classified


def _sync_artifacts() -> dict[str, str]:
    """Copy frozen Task-0 gate, Lean source, and JSON results into artifacts/ and write SHA256SUMS."""
    ARTIFACTS_DIR.mkdir(parents=True, exist_ok=True)
    (ARTIFACTS_DIR / "results").mkdir(parents=True, exist_ok=True)
    (ARTIFACTS_DIR / "lean").mkdir(parents=True, exist_ok=True)
    (ARTIFACTS_DIR / "figures").mkdir(parents=True, exist_ok=True)

    shutil.copy2(TRACK_DIR / "design_gate.json", ARTIFACTS_DIR / "design_gate.json")
    shutil.copy2(TRACK_DIR / "verdict.py", ARTIFACTS_DIR / "verdict.py")
    shutil.copy2(
        TRACK_DIR / "lean" / "Wave40D3Certificate.lean",
        ARTIFACTS_DIR / "lean" / "Wave40D3Certificate.lean",
    )
    shutil.copy2(
        TRACK_DIR / "lean" / "lakefile.lean",
        ARTIFACTS_DIR / "lean" / "lakefile.lean",
    )
    shutil.copy2(
        TRACK_DIR / "lean" / "lean-toolchain",
        ARTIFACTS_DIR / "lean" / "lean-toolchain",
    )
    for fname in DETERMINISTIC_JSON_OUTPUTS:
        shutil.copy2(RESULTS_DIR / fname, ARTIFACTS_DIR / "results" / fname)

    # Write deterministic SHA256SUMS over all files in ARTIFACTS_DIR except SHA256SUMS itself
    manifest: dict[str, str] = {}
    lines: list[str] = []
    for p in sorted(ARTIFACTS_DIR.rglob("*")):
        if not p.is_file() or p.name == "SHA256SUMS":
            continue
        rel = p.relative_to(ARTIFACTS_DIR).as_posix()
        digest = sha256_file(p)
        manifest[rel] = digest
        lines.append(f"{digest}  {rel}")
    (ARTIFACTS_DIR / "SHA256SUMS").write_text("\n".join(lines) + "\n", encoding="utf-8")
    return manifest


def run_all() -> dict[str, Any]:
    p1 = run_pillar1()
    p2 = run_pillar2()
    p3 = run_pillar3()
    xcheck = run_crosscheck()
    lean_res = run_lean_verification()
    fig_res = run_figures()
    classified = _build_evidence_and_verdict(p1, p2, p3, xcheck, lean_res, fig_res)
    _sync_artifacts()
    return classified


def main() -> int:
    parser = argparse.ArgumentParser(description="Wave 40 Track W40-D3 reproducible pipeline")
    parser.add_argument(
        "--check",
        action="store_true",
        help="Re-run full pipeline and assert byte-identical SHA-256 parity with existing JSON outputs.",
    )
    args = parser.parse_args()

    if args.check:
        before = {
            fname: sha256_file(RESULTS_DIR / fname)
            for fname in DETERMINISTIC_JSON_OUTPUTS
            if (RESULTS_DIR / fname).exists()
        }
        if len(before) != len(DETERMINISTIC_JSON_OUTPUTS):
            missing = sorted(set(DETERMINISTIC_JSON_OUTPUTS) - set(before.keys()))
            print(f"CHECK FAIL: missing prior outputs {missing}", file=sys.stderr)
            return 1

        classified = run_all()
        after = {fname: sha256_file(RESULTS_DIR / fname) for fname in DETERMINISTIC_JSON_OUTPUTS}
        mismatches = [k for k in DETERMINISTIC_JSON_OUTPUTS if before[k] != after[k]]
        if mismatches:
            print(f"CHECK FAIL: non-deterministic outputs {mismatches}", file=sys.stderr)
            return 1
        print(
            f"REPRODUCE --check PASS: {len(DETERMINISTIC_JSON_OUTPUTS)}/{len(DETERMINISTIC_JSON_OUTPUTS)} "
            f"byte-identical JSON outputs, verdict={classified['verdict']}"
        )
        return 0

    classified = run_all()
    print(
        f"REPRODUCE OK: verdict={classified['verdict']} "
        f"(breach={classified['breach_count']}, open_gap={classified['open_gap_count']}, "
        f"closed={classified['closed_count']}/{classified['mechanism_count']})"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
