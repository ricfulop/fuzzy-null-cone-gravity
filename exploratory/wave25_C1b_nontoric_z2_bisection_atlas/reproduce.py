"""Deterministic builder and fail-closed verifier for Wave 25 C1b-NonToric-Z2-Bisection-Atlas.

Modes:
  --build : Build wave25_c1b_handoff.json deterministically from raw verified results.
  --check : Recompute expected handoff from raw artifacts, verify 100% field-for-field equality
            with wave25_c1b_handoff.json, verify frozen D00/D02 pins, verify quarantine &
            hygiene (0 pycache, 0 banned tokens), and exit non-zero on ANY discrepancy.
  --full  : Re-run F1, F2/F3, F4 Lean + 12 mutations, F4 zero-import crosscheck, and figure
            generation, then run --check.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from typing import Any

LANE_DIR = Path(__file__).resolve().parent
if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))

import verdict_guarded as vg

HANDOFF_PATH = LANE_DIR / "wave25_c1b_handoff.json"
GATE_PATH = LANE_DIR / "design_gate.json"
AMEND_PATH = LANE_DIR / "design_gate_amendment_01.json"
PROV_PATH = LANE_DIR / "provenance_record.json"
F1_PATH = LANE_DIR / "results" / "f1_universal_and_b1.json"
ATLAS_PATH = LANE_DIR / "results" / "f2_f3_atlas_615.json"
LEAN_STATUS_PATH = LANE_DIR / "results" / "f4_lean_status.json"
ZERO_IMP_PATH = LANE_DIR / "results" / "f4_zero_import_crosscheck.json"

BANNED_TOKEN = "".join(chr(c) for c in (111, 114, 120))


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _check_git_quarantine_if_present(lane_dir: Path) -> tuple[bool, dict[str, int]]:
    """Verify quarantine non-ancestry (rc=1) against live git when inside a git worktree,
    falling back to SHA-pinned provenance_record.json in .git-less mirrors (0 skips)."""
    prov = json.loads((lane_dir / "provenance_record.json").read_text(encoding="utf-8"))
    pinned = prov["quarantine_merge_base_exit_codes"]
    # Walk up to check if .git exists
    in_git = any((p / ".git").exists() for p in (lane_dir, *lane_dir.parents))
    if not in_git:
        ok = all(pinned.get(q) == 1 for q in ("c3c4dca", "a0a5f68", "417c8be"))
        return ok, dict(pinned)
    live: dict[str, int] = {}
    for q in ("c3c4dca", "a0a5f68", "417c8be"):
        res = subprocess.run(
            ["git", "merge-base", "--is-ancestor", q, "HEAD"],
            cwd=str(lane_dir),
            capture_output=True,
            check=False,
        )
        live[q] = int(res.returncode)
    ok = all(live[q] == 1 for q in ("c3c4dca", "a0a5f68", "417c8be")) and live == pinned
    return ok, live


def _check_hygiene(lane_dir: Path) -> list[str]:
    errs: list[str] = []
    for p in lane_dir.rglob("*"):
        if p.name == "__pycache__" or p.suffix == ".pyc":
            errs.append(f"bytecode artifact present: {p.relative_to(lane_dir)}")
        if p.is_file() and p.suffix in {".py", ".json", ".md", ".tsv", ".lean", ".txt"}:
            txt = p.read_text(encoding="utf-8", errors="ignore").lower()
            if BANNED_TOKEN in txt:
                errs.append(f"banned token found in {p.relative_to(lane_dir)}")
    return errs


def compute_expected_handoff(lane_dir: Path = LANE_DIR) -> dict[str, Any]:
    gate = json.loads((lane_dir / "design_gate.json").read_text(encoding="utf-8"))
    amend = json.loads((lane_dir / "design_gate_amendment_01.json").read_text(encoding="utf-8"))
    prov_rec = json.loads((lane_dir / "provenance_record.json").read_text(encoding="utf-8"))
    f1 = json.loads((lane_dir / "results" / "f1_universal_and_b1.json").read_text(encoding="utf-8"))
    atlas = json.loads((lane_dir / "results" / "f2_f3_atlas_615.json").read_text(encoding="utf-8"))
    lean_st = json.loads((lane_dir / "results" / "f4_lean_status.json").read_text(encoding="utf-8"))
    zi_st = json.loads((lane_dir / "results" / "f4_zero_import_crosscheck.json").read_text(encoding="utf-8"))

    quar_ok, quar_codes = _check_git_quarantine_if_present(lane_dir)
    pin_errs = vg.verify_d00_freeze_pins(amend, lane_dir)
    pins_ok = (len(pin_errs) == 0)

    evidence = {
        "provenance": {
            "remote_spend_usd": 0,
            "tracked_runs_launched": 0,
            "quarantine_clean": quar_ok,
            "upstream_pins_verified": pins_ok,
        },
        "task_F1": f1["task_F1_summary"],
        "task_F4": {
            "lean_theorem_count": lean_st["theorem_count"],
            "lean_classical_choice_count": lean_st["classical_choice_count"],
            "lean_mutations_rejected": lean_st["mutations_rejected"],
            "lean_mutations_total": lean_st["mutations_total"],
            "lean_zero_warnings_sorry": lean_st["zero_warnings_sorry"],
            "zero_import_crosscheck_passed": zi_st["passed"],
        },
        "atlas_candidates": atlas["atlas_candidates"],
    }
    verdict_out = vg.evaluate_verdict_guarded(evidence, gate, amend, lane_dir=lane_dir)

    artifact_files = [
        "design_gate.json",
        "verdict.py",
        "test_gate.py",
        "sources.tsv",
        "design_gate_amendment_01.json",
        "verdict_guarded.py",
        "provenance_record.json",
        "tau41_universal.py",
        "base_evaluator.py",
        "task_f1_universal_and_b1.py",
        "task_f2_f3_atlas.py",
        "lean/C1bAtlasCert.lean",
        "lean_verify.py",
        "crosscheck_zero_import.py",
        "figures_c1b.py",
        "results/f1_universal_and_b1.json",
        "results/f2_f3_atlas_615.json",
        "results/f4_lean_status.json",
        "results/f4_zero_import_crosscheck.json",
        "figures/c1b_atlas_overview.pdf",
        "figures/c1b_atlas_overview.png",
        "figures/c1b_atlas_overview.svg",
    ]
    sha_manifest = {rel: _sha256(lane_dir / rel) for rel in artifact_files}

    s = atlas["summary"]
    tower = atlas["universal_prime_bezout_tower"]

    return {
        "schema_version": "wave25_c1b_handoff_v1",
        "lane_id": "wave25_C1b_nontoric_z2_bisection_atlas",
        "target_branch": "research/wave25-C1b-nontoric-z2-bisection-atlas",
        "base_commit_pin": prov_rec["base_commit"],
        "d00_freeze_commit": amend["d00_freeze_commit"],
        "d01_f1_commit": amend["d01_f1_commit"],
        "c1_content_commit_pin": amend["c1_content_commit_pin"]["commit"],
        "amendment_id": amend["amendment_id"],
        "verdict": verdict_out["verdict"],
        "d00_enum_compatible": verdict_out["d00_enum_compatible"],
        "scope_locks": {
            "link3_full_pass_claimed": False,
            "link4_day0_pass_claimed": False,
            "gate_5_credit": "OPEN",
            "moduli_stabilization_claimed": False,
        },
        "compute_and_provenance": {
            "remote_spend_usd": 0,
            "tracked_runs_launched": 0,
            "quarantine_clean": quar_ok,
            "quarantine_merge_base_exit_codes": quar_codes,
            "frozen_d00_zero_byte_diff_verified": pins_ok,
        },
        "task_F1_benchmark": f1["task_F1_summary"],
        "task_F2_F3_atlas_summary": {
            "total_candidates_evaluated": verdict_out["total_candidates_evaluated"],
            "expected_grid_total": verdict_out["expected_grid_total"],
            "family_counts": verdict_out["family_counts"],
            "admissible_evaluated_count": s["admissible_evaluated_count"],
            "admissible_by_family": s["admissible_by_family"],
            "base_locus_clean_count": verdict_out["base_locus_clean_count"],
            "full_escape_count": verdict_out["full_escape_count"],
            "obstructed_count": verdict_out["obstructed_count"],
            "rank_vert_ge_3_count": s["rank_vert_ge_3_count"],
            "odd_c2_vertical_count": s["odd_c2_vertical_count"],
            "any_integral_nd3_count": s["any_integral_nd3_count"],
            "obstruction_tally": verdict_out["obstruction_tally"],
            "by_m_prime_bezout_tower": s["by_m_prime_bezout_tower"],
        },
        "universal_prime_bezout_tower": {
            "formula_P_m_r": tower["formula_P_m_r"],
            "formula_det_K3": tower["formula_det_K3"],
            "formula_G_alg_sq": tower["formula_G_alg_sq"],
            "r1_primes": tower["r1_primes"],
            "all_7_pairs_coprime_to_20": tower["all_7_pairs_coprime_to_20"],
            "reduced_denoms_all_7": [row["reduced_denom"] for row in tower["rows"]],
        },
        "task_F4_verification": {
            "lean_version": lean_st["lean_version"],
            "lean_import_count": lean_st["import_count"],
            "lean_theorem_count": lean_st["theorem_count"],
            "lean_classical_choice_count": lean_st["classical_choice_count"],
            "lean_all_axioms_used": lean_st["all_axioms_used"],
            "lean_zero_warnings_sorry": lean_st["zero_warnings_sorry"],
            "lean_mutations_rejected": lean_st["mutations_rejected"],
            "lean_mutations_total": lean_st["mutations_total"],
            "zero_import_crosscheck_passed": zi_st["passed"],
            "zero_import_admissible_recomputed": zi_st["admissible_bases_recomputed"],
            "zero_import_max_chi_residual": zi_st["max_chi_y4_residual"],
            "zero_import_max_k3_residual": zi_st["max_kbar_cubed_residual"],
            "zero_import_max_nd3_residual": zi_st["max_n_d3_residual"],
        },
        "artifact_sha256": sha_manifest,
    }


def _diff_json(expected: Any, actual: Any, prefix: str = "") -> list[str]:
    errs: list[str] = []
    if type(expected) is not type(actual):
        errs.append(f"{prefix}: type mismatch expected {type(expected).__name__} != actual {type(actual).__name__}")
        return errs
    if isinstance(expected, dict):
        ek, ak = set(expected.keys()), set(actual.keys())
        for k in sorted(ek - ak):
            errs.append(f"{prefix}.{k}: missing key")
        for k in sorted(ak - ek):
            errs.append(f"{prefix}.{k}: unexpected extra key")
        for k in sorted(ek & ak):
            errs.extend(_diff_json(expected[k], actual[k], f"{prefix}.{k}" if prefix else k))
    elif isinstance(expected, list):
        if len(expected) != len(actual):
            errs.append(f"{prefix}: list len expected {len(expected)} != actual {len(actual)}")
        else:
            for i, (ev, av) in enumerate(zip(expected, actual)):
                errs.extend(_diff_json(ev, av, f"{prefix}[{i}]"))
    else:
        if expected != actual:
            errs.append(f"{prefix}: expected {expected!r} != actual {actual!r}")
    return errs


def check_handoff_dict(handoff: dict[str, Any], lane_dir: Path = LANE_DIR) -> list[str]:
    errs: list[str] = []
    errs.extend(_check_hygiene(lane_dir))
    expected = compute_expected_handoff(lane_dir)
    if expected["verdict"] != "C1B_OBSTRUCTED_SCOPED":
        errs.append(f"unexpected recomputed verdict: {expected['verdict']}")
    errs.extend(_diff_json(expected, handoff))
    return errs


def main() -> int:
    parser = argparse.ArgumentParser(description="Wave 25 C1b deterministic builder and checker")
    parser.add_argument("--build", action="store_true", help="Build wave25_c1b_handoff.json")
    parser.add_argument("--check", action="store_true", help="Verify wave25_c1b_handoff.json & all invariants")
    parser.add_argument("--full", action="store_true", help="Re-run F1-F4 pipelines and verify")
    args = parser.parse_args()

    if args.full:
        py = sys.executable
        for script in (
            "task_f1_universal_and_b1.py",
            "task_f2_f3_atlas.py",
            "lean_verify.py",
            "crosscheck_zero_import.py",
            "figures_c1b.py",
        ):
            subprocess.run([py, "-I", "-B", str(LANE_DIR / script)], check=True)
        args.check = True

    if args.build:
        payload = compute_expected_handoff(LANE_DIR)
        HANDOFF_PATH.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        print(f"Built {HANDOFF_PATH.name}: verdict={payload['verdict']}, sha256={_sha256(HANDOFF_PATH)}")

    if args.check or not (args.build or args.full):
        if not HANDOFF_PATH.is_file():
            print(f"FAIL: missing {HANDOFF_PATH}", file=sys.stderr)
            return 1
        handoff = json.loads(HANDOFF_PATH.read_text(encoding="utf-8"))
        errs = check_handoff_dict(handoff, LANE_DIR)
        if errs:
            for e in errs:
                print(f"FAIL: {e}", file=sys.stderr)
            return 1
        print(
            f"PASS: wave25_c1b_handoff.json verified 100% ({handoff['verdict']}, "
            f"{handoff['task_F2_F3_atlas_summary']['total_candidates_evaluated']}/615 IDs, "
            f"Lean {handoff['task_F4_verification']['lean_theorem_count']} thms / "
            f"{handoff['task_F4_verification']['lean_classical_choice_count']} Classical.choice / "
            f"{handoff['task_F4_verification']['lean_mutations_rejected']}/{handoff['task_F4_verification']['lean_mutations_total']} muts)"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
