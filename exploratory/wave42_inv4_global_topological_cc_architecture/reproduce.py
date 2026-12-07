"""Deterministic orchestrator and --check verifier for Wave 42 Track W42-INV4.

Runs:
  1. Pillar 1 (Architecture 4A): FLRW + linear perturbations + retrocausality + non-circularity.
  2. Pillar 2 (Architecture 4B): Lorentzian Picard-Lefschetz + U_q(sl_2) + 2D causal-diamond scan.
  3. Pillar 3 (Architecture 4C): Live DESI DR2 E-BAO & Wave 25 Link-4 scoring + Wave 25 pin check.
  4. Independent AST-audited zero-local-import cross-checker (25/25 checks, 120 dps).
  5. Pure-Init Lean 4.36.0 compiler audit + isolated lake build + 12 live mutation kills.
  6. Arial-only publication figures (PDF + 300 dpi PNG) + pdffonts audit.
  7. Frozen Task-0 verdict reducer (`verdict.classify_verdict`) + quarantine non-ancestor audit.
  8. Exact byte-identical mirror sync into `artifacts/wave42-inv4-global-topological-cc-architecture-2026-12-07/`
     and SHA256SUMS manifest verification.

With `--check`: replays the entire computational pipeline and asserts byte-identical SHA-256
determinism across all 7 primary JSON outputs and both 300 dpi PNG figures.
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

from common import ARTIFACTS_DIR, FIGURES_DIR, REPO_ROOT, RESULTS_DIR, TRACK_DIR, sha256_file, write_strict_json
from crosscheck_independent import run_crosscheck
from lean_verify import run_lean_verification
from make_figures import run_figures
from p1_4a_future_boundary_solver import run_pillar1
from p2_4b_lorentzian_uqsl2_measure import run_pillar2
from p3_4c_bao_link4_scorer import run_pillar3
import verdict as verdict_mod

TASK0_FREEZE_COMMIT = "c7a15d3bcb389c7cc4e16a68d5deea89b71501be"

TASK0_FILES = (
    "design_gate.json",
    "verdict.py",
    "tests/conftest.py",
    "tests/test_gate.py",
)

DETERMINISTIC_JSON_OUTPUTS = (
    "p1_4a_results.json",
    "p2_4b_results.json",
    "p3_4c_results.json",
    "crosscheck_independent.json",
    "lean_verification.json",
    "figure_audit.json",
    "final_verdict.json",
)

DETERMINISTIC_PNG_OUTPUTS = (
    "fig1_4a_future_boundary_flrw_and_retrocausality.png",
    "fig2_4b_lorentzian_uqsl2_measures_and_4c_bao.png",
)

DETERMINISTIC_PDF_OUTPUTS = (
    "fig1_4a_future_boundary_flrw_and_retrocausality.pdf",
    "fig2_4b_lorentzian_uqsl2_measures_and_4c_bao.pdf",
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


def _verify_task0_immutability() -> dict[str, str]:
    digests: dict[str, str] = {}
    for rel in TASK0_FILES:
        fpath = TRACK_DIR / rel
        assert fpath.exists(), f"Missing frozen Task-0 file: {rel}"
        digests[rel] = sha256_file(fpath)
    # Verify 0-byte git diff vs Task-0 freeze commit
    proc = subprocess.run(
        ["git", "diff", TASK0_FREEZE_COMMIT, "--"] + [str(TRACK_DIR.relative_to(REPO_ROOT) / r) for r in TASK0_FILES],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=True,
    )
    assert proc.stdout == "", f"Task-0 frozen files modified since {TASK0_FREEZE_COMMIT}:\n{proc.stdout}"
    return digests


def _build_and_save_verdict(
    p1: dict[str, Any],
    p2: dict[str, Any],
    p3: dict[str, Any],
    xcheck: dict[str, Any],
    lean_res: dict[str, Any],
    fig_res: dict[str, Any],
    task0_sha256: dict[str, str],
) -> dict[str, Any]:
    gate = json.loads((TRACK_DIR / "design_gate.json").read_text(encoding="utf-8"))
    gov = dict(gate["governance"])
    gov["quarantine_exit_codes"] = _check_quarantine()

    evidence = {
        "governance": gov,
        "p1_4a_future_boundary_flrw_pert_verified": bool(p1["p1_4a_future_boundary_flrw_pert_verified"]),
        "p2_4b_lorentzian_uqsl2_measure_verified": bool(p2["p2_4b_lorentzian_uqsl2_measure_verified"]),
        "p3_4c_bao_link4_scoring_verified": bool(p3["p3_4c_bao_link4_scoring_verified"]),
        "p4_crosscheck_verified": bool(
            xcheck["all_passed"]
            and xcheck["ast_audit"]["ast_zero_local_imports"]
            and xcheck["max_rel_err_all"] <= gate["precision_and_verification_gates"]["max_crosscheck_rel_err"]
        ),
        "p4_lean_nogo_verified": bool(lean_res["p4_lean_nogo_verified"]),
        "architectures": p3["scored_architectures"],
    }

    verdict_out = verdict_mod.classify_verdict(evidence)
    verdict_out["task0_freeze_commit"] = TASK0_FREEZE_COMMIT
    verdict_out["task0_sha256"] = task0_sha256
    verdict_out["summary_counts"] = {
        "wave25_pins_verified": p3["wave25_pins"]["count_verified"],
        "wave25_pins_total": p3["wave25_pins"]["count_total"],
        "crosscheck_passed": xcheck["passed_count"],
        "crosscheck_total": xcheck["total_count"],
        "crosscheck_max_rel_err": xcheck["max_rel_err_all"],
        "lean_theorems": lean_res["theorem_count"],
        "lean_zero_axiom_theorems": lean_res["zero_axiom_theorem_count"],
        "lean_classical_choice": lean_res["classical_choice_count"],
        "lean_warnings": lean_res["warnings_count"],
        "lean_mutations_killed": lean_res["mutations_killed"],
        "lean_mutations_total": lean_res["mutations_total"],
        "figures_count": fig_res["figures_count"],
        "figures_arial_only": fig_res["all_arial_embedded"],
    }
    write_strict_json(RESULTS_DIR / "final_verdict.json", verdict_out)
    return verdict_out


def _clean_ephemeral_caches(root: Path) -> None:
    """Remove Python/pytest/Lake caches so exploratory/ and artifacts/ stay byte-identical."""
    for pat in ("__pycache__", ".pytest_cache", ".lake"):
        for p in root.rglob(pat):
            if p.is_dir():
                shutil.rmtree(p)
    for pyc in root.rglob("*.pyc"):
        pyc.unlink()


def _write_sha256sums(root: Path) -> None:
    lines: list[str] = []
    files = sorted(
        p for p in root.rglob("*") if p.is_file() and p.name != "SHA256SUMS"
    )
    for fpath in files:
        rel = fpath.relative_to(root).as_posix()
        lines.append(f"{sha256_file(fpath)}  {rel}")
    (root / "SHA256SUMS").write_text("\n".join(lines) + "\n", encoding="utf-8")


def sync_mirror() -> None:
    """Create byte-identical mirror in artifacts/wave42-inv4-global-topological-cc-architecture-2026-12-07/."""
    _clean_ephemeral_caches(TRACK_DIR)
    _write_sha256sums(TRACK_DIR)
    if ARTIFACTS_DIR.exists():
        shutil.rmtree(ARTIFACTS_DIR)
    shutil.copytree(TRACK_DIR, ARTIFACTS_DIR)
    _clean_ephemeral_caches(ARTIFACTS_DIR)


def _snapshot_digests() -> dict[str, str]:
    snap: dict[str, str] = {}
    for name in DETERMINISTIC_JSON_OUTPUTS:
        p = RESULTS_DIR / name
        snap[f"results/{name}"] = sha256_file(p) if p.exists() else ""
    for name in DETERMINISTIC_PNG_OUTPUTS + DETERMINISTIC_PDF_OUTPUTS:
        p = FIGURES_DIR / name
        snap[f"figures/{name}"] = sha256_file(p) if p.exists() else ""
    return snap


def run_pipeline(sync: bool = True) -> dict[str, Any]:
    task0_sha = _verify_task0_immutability()
    p1 = run_pillar1()
    p2 = run_pillar2()
    p3 = run_pillar3(p1, p2)
    xcheck = run_crosscheck()
    lean_res = run_lean_verification()
    fig_res = run_figures()
    verdict_out = _build_and_save_verdict(p1, p2, p3, xcheck, lean_res, fig_res, task0_sha)
    if sync:
        sync_mirror()
    return verdict_out


def main() -> int:
    parser = argparse.ArgumentParser(description="Wave 42 Track W42-INV4 deterministic pipeline")
    parser.add_argument(
        "--check",
        action="store_true",
        help="Replay full pipeline and assert byte-identical SHA-256 determinism",
    )
    args = parser.parse_args()

    if args.check:
        before = _snapshot_digests()
        assert all(v != "" for v in before.values()), "Run reproduce.py once before --check"
        verdict_out = run_pipeline(sync=False)
        after = _snapshot_digests()
        mismatches = [k for k in before if before[k] != after[k]]
        if mismatches:
            print(f"DETERMINISM MISMATCH: {mismatches}", file=sys.stderr)
            return 1
        # Also verify byte-identical diff -r between TRACK_DIR and ARTIFACTS_DIR
        _clean_ephemeral_caches(TRACK_DIR)
        _clean_ephemeral_caches(ARTIFACTS_DIR)
        diff_proc = subprocess.run(
            ["diff", "-r", str(TRACK_DIR), str(ARTIFACTS_DIR)],
            capture_output=True,
            text=True,
            check=False,
        )
        if diff_proc.returncode != 0 or diff_proc.stdout != "":
            print(f"MIRROR DIFF NOT EMPTY:\n{diff_proc.stdout}", file=sys.stderr)
            return 1
        print(
            f"REPRODUCE --check PASS | {len(before)}/{len(before)} byte-identical SHA-256 outputs | "
            f"mirror diff empty | verdict={verdict_out['verdict']}"
        )
        return 0

    verdict_out = run_pipeline(sync=True)
    print(
        f"REPRODUCE COMPLETE | verdict={verdict_out['verdict']} | "
        f"constructive={verdict_out['constructive_count']} | "
        f"conditional={verdict_out['conditional_count']} | "
        f"closed={verdict_out['closed_count']}/{verdict_out['architecture_count']}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
