"""Deterministic single-threaded replay and integrity checker for Wave 29 Route II.

Usage:
  python3 reproduce.py          # Build all results, Lean audit, cross-check, figures, handoff
  python3 reproduce.py --check  # Verify frozen Task-0 hashes, git provenance, exact JSON replay,
                                # Lean 4.36.0 + mutations, Arial PDFs, and verdict invariance
"""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent.parent
RESULTS_DIR = HERE / "results"
HANDOFF_PATH = HERE / "wave29_route2_handoff.json"

# Immutable SHA-256 pins of Task-0 Freeze Commit 880cc50d1dc01b74e3d1e45c8c82d51548d9da3f
TASK0_FREEZE_COMMIT = "880cc50d1dc01b74e3d1e45c8c82d51548d9da3f"
FROZEN_TASK0_SHA256: dict[str, str] = {
    "design_gate.json": "b854c1a2f9af96acedef28b3dcc754827690bbfcfde86cf81c5c2453f177b56c",
    "constraint_bank_schema.json": "7a0b9c2fbb67c1857b6eead5402fa4fcbbf32df50b16ef431f75f83808eefb3f",
    "verdict.py": "fc9088ad40b5f13fb988f8ba7ff654ec5acb8ad463097f9ddf5526260326c335",
    "test_gate.py": "c23abc75e6d986af3749cf6ce4ee01ae91761fa3ff4eda3c287d612b426b318e",
    "conftest.py": "347ef469fa51aa452d76eb90c9e8db937a70b058d2b1237d7cfc3f780f0d5229",
    "decisions.tsv": "488f21e44bcc5f8e21bc6b668fd987d07404629e4090556386b96fad5d87936f",
}

if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import build_constraint_bank  # noqa: E402
import crosscheck_independent  # noqa: E402
import lean_verify  # noqa: E402
import make_figures  # noqa: E402
import solver_engine  # noqa: E402
import verdict  # noqa: E402


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_task0_frozen_files() -> dict[str, Any]:
    mismatches: dict[str, dict[str, str]] = {}
    actual: dict[str, str] = {}
    for rel, expected in FROZEN_TASK0_SHA256.items():
        got = sha256_file(HERE / rel)
        actual[rel] = got
        if got != expected:
            mismatches[rel] = {"expected": expected, "actual": got}
    return {
        "task0_freeze_commit": TASK0_FREEZE_COMMIT,
        "all_match": len(mismatches) == 0,
        "actual_sha256": actual,
        "mismatches": mismatches,
    }


def verify_quarantined_non_ancestors(gate: dict[str, Any]) -> bool:
    for sha in gate["quarantined_non_ancestors"]:
        proc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", sha, "HEAD"],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
        )
        if proc.returncode == 0:
            return False
    return True


def build_handoff(
    gate: dict[str, Any],
    task0_check: dict[str, Any],
    prov_check: dict[str, Any],
    bank_errors: list[str],
    solve_out: dict[str, Any],
    crosscheck_out: dict[str, Any],
    lean_out: dict[str, Any],
    fig_out: dict[str, Any],
    quarantine_clean: bool,
) -> dict[str, Any]:
    cell_results = solve_out["cell_results"]
    evidence = {
        "remote_spend_usd": 0,
        "tracked_runs_count": 0,
        "fabricated_proxy_spectrum_used": False,
        "refuted_w26_1_cited_as_valid": False,
        "link3_full_pass_claimed": False,
        "link4_day0_pass_claimed": False,
        "gate_5_credit": "OPEN",
        "quarantined_ancestors_clean": quarantine_clean,
        "constraint_bank_schema_valid": len(bank_errors) == 0,
        "all_git_provenance_verified": bool(prov_check["all_verified"]),
        "one_axiom_relaxation_complete": all(
            len(r.get("one_axiom_relaxations", [])) == len(r["active_constraints"])
            for r in cell_results.values()
            if r["status"] == "UNSAT"
        ),
        "independent_crosscheck_passed": bool(crosscheck_out["passed"]),
        "figures_arial_pdffonts_verified": bool(fig_out["pdffonts_audit"]["all_arial_only"]),
        "lean_verification": {
            "lean_passed": lean_out["lean_passed"],
            "pure_init_only": lean_out["pure_init_only"],
            "warnings_count": lean_out["warnings_count"],
            "sorry_count": lean_out["sorry_count"],
            "classical_choice_count": lean_out["classical_choice_count"],
            "native_decide_count": lean_out["native_decide_count"],
            "theorems_count": lean_out["theorems_count"],
            "mutations_rejected": lean_out["mutations_rejected"],
            "mutations_total": lean_out["mutations_total"],
        },
        "cell_results": cell_results,
    }
    verdict_out = verdict.evaluate_verdict(gate, evidence)
    return {
        "schema_version": "wave29-route2-handoff/1",
        "track_code": gate["track_code"],
        "branch": gate["branch"],
        "baseline_commit": gate["baseline_commit"],
        "task0_freeze_commit": TASK0_FREEZE_COMMIT,
        "task0_frozen_files_verified": task0_check["all_match"],
        "quarantined_ancestors_clean": quarantine_clean,
        "compute_spend_usd": 0,
        "tracked_runs_count": 0,
        "refuted_w26_1_cited_as_valid": False,
        "git_provenance": prov_check,
        "verdict_summary": verdict_out,
        "crosscheck_summary": {
            "passed": crosscheck_out["passed"],
            "checks_passed": crosscheck_out["checks_passed"],
            "checks_total": crosscheck_out["checks_total"],
            "max_rel_err": crosscheck_out["max_rel_err"],
            "ast_zero_local_imports": crosscheck_out["ast_audit"]["ast_zero_local_imports"],
        },
        "lean_summary": {
            "lean_passed": lean_out["lean_passed"],
            "lean_version": lean_out["lean_version"],
            "theorems_count": lean_out["theorems_count"],
            "warnings_count": lean_out["warnings_count"],
            "sorry_count": lean_out["sorry_count"],
            "classical_choice_count": lean_out["classical_choice_count"],
            "native_decide_count": lean_out["native_decide_count"],
            "mutations_rejected": lean_out["mutations_rejected"],
            "mutations_total": lean_out["mutations_total"],
        },
        "figures_summary": fig_out,
        "result_sha256": {
            "constraint_bank.json": sha256_file(HERE / "constraint_bank.json"),
            "results/p1_mus_mcs_catalog.json": sha256_file(RESULTS_DIR / "p1_mus_mcs_catalog.json"),
            "results/p2_sat_witnesses_and_relaxation.json": sha256_file(RESULTS_DIR / "p2_sat_witnesses_and_relaxation.json"),
            "results/p3_full_cell_matrix.json": sha256_file(RESULTS_DIR / "p3_full_cell_matrix.json"),
            "results/v1a_independent_crosscheck.json": sha256_file(RESULTS_DIR / "v1a_independent_crosscheck.json"),
            "results/v1b_lean_status.json": sha256_file(RESULTS_DIR / "v1b_lean_status.json"),
            "results/v2_figures_status.json": sha256_file(RESULTS_DIR / "v2_figures_status.json"),
        },
    }


def run_all(check_mode: bool) -> int:
    gate = verdict.load_gate(HERE / "design_gate.json")
    task0_check = verify_task0_frozen_files()
    if not task0_check["all_match"]:
        print(f"FAIL: Task-0 frozen file hash mismatch: {task0_check['mismatches']}", file=sys.stderr)
        return 1

    quarantine_clean = verify_quarantined_non_ancestors(gate)
    if not quarantine_clean:
        print("FAIL: Quarantined commit detected in ancestry", file=sys.stderr)
        return 1

    tracked_json_paths = [
        HERE / "constraint_bank.json",
        RESULTS_DIR / "p1_mus_mcs_catalog.json",
        RESULTS_DIR / "p2_sat_witnesses_and_relaxation.json",
        RESULTS_DIR / "p3_full_cell_matrix.json",
        RESULTS_DIR / "v1a_independent_crosscheck.json",
        RESULTS_DIR / "v1b_lean_status.json",
        RESULTS_DIR / "v2_figures_status.json",
        HANDOFF_PATH,
    ]
    before_bytes: dict[Path, bytes] = {}
    if check_mode:
        for p in tracked_json_paths:
            if not p.exists():
                print(f"FAIL: Missing required file in --check mode: {p}", file=sys.stderr)
                return 1
            before_bytes[p] = p.read_bytes()

    bank_res = build_constraint_bank.build_and_write()
    bank_errors = verdict.validate_constraint_bank_structure(bank_res["bank"])
    solve_out = solver_engine.run_full_inverse_design_solve()
    crosscheck_out = crosscheck_independent.run_crosscheck()
    lean_out = lean_verify.verify_lean()
    fig_out = make_figures.build_all_figures()

    handoff = build_handoff(
        gate=gate,
        task0_check=task0_check,
        prov_check=bank_res["provenance"],
        bank_errors=bank_errors,
        solve_out=solve_out,
        crosscheck_out=crosscheck_out,
        lean_out=lean_out,
        fig_out=fig_out,
        quarantine_clean=quarantine_clean,
    )
    HANDOFF_PATH.write_text(json.dumps(handoff, indent=2) + "\n", encoding="utf-8")

    if check_mode:
        diffs: list[str] = []
        for p, old_b in before_bytes.items():
            new_b = p.read_bytes()
            if old_b != new_b:
                diffs.append(str(p.relative_to(HERE)))
        if diffs:
            print(f"FAIL: Non-deterministic replay diff in: {diffs}", file=sys.stderr)
            return 1

    vs = handoff["verdict_summary"]
    print(
        f"REPRODUCE {'--check ' if check_mode else ''}OK | verdict={vs['verdict']} | "
        f"audited_unsat={vs['audited_cells_unsat']}/{vs['audited_cells_total']} | "
        f"novel_sat={len(vs['novel_cells_sat'])} | novel_unsat={len(vs['novel_cells_unsat'])} | "
        f"total_muses={vs['total_muses_extracted']} | "
        f"lean={lean_out['theorems_count']}thms/{lean_out['mutations_rejected']}/{lean_out['mutations_total']}mut | "
        f"crosscheck={crosscheck_out['checks_passed']}/{crosscheck_out['checks_total']} | "
        f"arial_only={fig_out['pdffonts_audit']['all_arial_only']}"
    )
    if vs["verdict"] != "AUDITED_UNSAT_NOVEL_SAT_WITH_EXPLICIT_GAPS":
        print(f"Unexpected verdict: {vs}", file=sys.stderr)
        return 1
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Wave 29 Route II deterministic replay")
    parser.add_argument("--check", action="store_true", help="Verify byte-identical deterministic replay")
    args = parser.parse_args()
    return run_all(check_mode=args.check)


if __name__ == "__main__":
    raise SystemExit(main())
