"""End-to-end verification, leaf-tamper battery, and hygiene tests for Wave 31 Track W31-AB."""

from __future__ import annotations

import copy
import hashlib
import json
import subprocess
from pathlib import Path

import pytest

from verdict import (
    VERDICT_HOLD,
    VERDICT_SCOPED_OBSTRUCTION,
    evaluate_verdict,
    load_design_gate,
)

TRACK_DIR = Path(__file__).resolve().parent
REPO_ROOT = TRACK_DIR.parent.parent
RESULTS_DIR = TRACK_DIR / "results"
ARTIFACTS_DIR = (
    REPO_ROOT / "artifacts" / "wave31-AB-cross-axis-sequestered-4d-toe-synthesis-2026-12-06"
)


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def test_pillar1_all_audited_cells_unsat_in_both_modes() -> None:
    p1 = json.loads((RESULTS_DIR / "pillar1_z3_milp_ablation.json").read_text(encoding="utf-8"))
    s = p1["summary"]
    assert s["audited_cell_count"] == 11
    assert s["audited_unsat_count_mode0"] == 11
    assert s["audited_unsat_count_mode1"] == 11
    assert s["audited_flipped_by_cc_sequestering"] == 0
    assert s["milp_z3_agreement_all"] is True
    assert s["non_cc_mus_verified_all_audited"] is True
    assert s["mode1_novel_sat_all_have_open_gaps"] is True
    assert s["mode1_constructed_survivor_count"] == 0


def test_pillar2_3loop_sm_and_unimodular_theorems() -> None:
    p2 = json.loads((RESULTS_DIR / "pillar2_unimodular_as_3loop_sm.json").read_text(encoding="utf-8"))
    s = p2["summary"]
    assert s["three_loop_five_coupling_used"] is True
    assert s["buttazzo_benchmark_max_abs_err"] < 1e-4
    assert s["w29l_mh_zero_lambda_abs_err_gev"] < 0.01
    assert s["app_c_vs_closed_form_max_err"] < 1e-13
    assert all(v == "SCOPED_OBSTRUCTION" for v in s["local_regime_verdicts"].values())
    assert s["nonlocal_lorentzian_unimodular_status"] == "HOLD_EXACT_OPEN_GAP"

    q = p2["quadratic_ab_obstruction_theorems"]
    assert q["theorem_U2_fR"]["exact_discriminant"] == -551
    assert q["theorem_U3a_tachyon_free_quadrant"]["fy_positive_points"] == 0
    assert q["theorem_U3b_fig10_higgs_predictive"]["100pct_spin2_tachyon"] is True
    assert q["theorem_U3c_b_ge_0_dropping_higgs_predictivity"]["forces_both_stelle_ghost_and_spin0_tachyon"] is True

    # Verify explicit 2010.07183 PDF erratum documented
    assert p2["bibliographic_audit_erratum"]["prompt_listed_id"] == "2010.07183"


def test_pillar3_wave25_anchors_and_subaudits() -> None:
    p3 = json.loads((RESULTS_DIR / "pillar3_link1_curvature_audit.json").read_text(encoding="utf-8"))
    s = p3["summary"]
    assert s["wave25_floor_anchored"] is True
    assert s["wave25_handoffs_sha256_verified"] is True
    assert s["link1_full_pass_granted"] is False
    assert s["refuted_w26_1_cited_as_valid"] is False
    assert all(v == "SCOPED_OBSTRUCTION" for v in s["subaudit_verdicts"].values())
    assert p3["subaudit_3d_knorr_platania"]["fp1"]["P1"] < 0.0
    assert p3["subaudit_3d_knorr_platania"]["fp1"]["P2"] < 0.0


def test_crosscheck_and_lean_certificate() -> None:
    v1a = json.loads((RESULTS_DIR / "v1a_independent_crosscheck.json").read_text(encoding="utf-8"))
    assert v1a["crosscheck_passed"] is True
    assert v1a["crosscheck_zero_local_imports"] is True
    assert v1a["rk4_crosscheck_max_rel_err"] < 1e-10

    v1b = json.loads((RESULTS_DIR / "v1b_lean_status.json").read_text(encoding="utf-8"))
    assert v1b["lean_passed"] is True
    assert v1b["lean_pure_init"] is True
    assert v1b["lean_sorry_count"] == 0
    assert v1b["classical_choice_used"] is False
    assert v1b["warning_free"] is True
    assert v1b["theorem_count"] >= 16
    assert v1b["lean_mutations_rejected"] == v1b["mutations_tested"] >= 8


def test_figures_arial_only_and_dpi() -> None:
    meta = json.loads((RESULTS_DIR / "figures_meta.json").read_text(encoding="utf-8"))
    assert meta["figures_count"] >= 2
    assert meta["figures_300dpi"] is True
    assert meta["figures_arial_only"] is True
    for fig in meta["figures"]:
        assert (TRACK_DIR / fig["png"]).is_file()
        assert (TRACK_DIR / fig["pdf"]).is_file()
        assert fig["arial_only"] is True


def test_pillar4_handoff_and_live_tamper_battery() -> None:
    gate = load_design_gate()
    p4 = json.loads((RESULTS_DIR / "pillar4_decision_matrix.json").read_text(encoding="utf-8"))
    handoff = json.loads((TRACK_DIR / "wave31_ab_handoff.json").read_text(encoding="utf-8"))

    assert p4["frozen_verdict"] == VERDICT_SCOPED_OBSTRUCTION
    assert handoff["frozen_verdict"] == VERDICT_SCOPED_OBSTRUCTION
    assert handoff["fabricated_proxy_spectrum_used"] is False
    assert handoff["refuted_w26_1_cited_as_valid"] is False
    assert handoff["link1_full_pass_granted"] is False
    assert handoff["link3_full_pass_claimed"] is False
    assert handoff["link4_day0_pass_claimed"] is False
    assert handoff["gate_5_credit"] == "OPEN"
    assert handoff["remote_cloud_spend_usd"] == 0
    assert handoff["tracked_cloud_runs"] == 0
    assert handoff["quarantine_checks_all_exit_1"] is True
    assert handoff["task0_frozen_parity_verified"] is True
    assert p4["row_counts"]["total_rows"] == 28
    assert p4["row_counts"]["survivor_rows"] == 0

    # Rebuild exact live verdict payload and tamper-test key leaves
    p1 = json.loads((RESULTS_DIR / "pillar1_z3_milp_ablation.json").read_text(encoding="utf-8"))
    p2 = json.loads((RESULTS_DIR / "pillar2_unimodular_as_3loop_sm.json").read_text(encoding="utf-8"))
    p3 = json.loads((RESULTS_DIR / "pillar3_link1_curvature_audit.json").read_text(encoding="utf-8"))
    v1a = json.loads((RESULTS_DIR / "v1a_independent_crosscheck.json").read_text(encoding="utf-8"))
    v1b = json.loads((RESULTS_DIR / "v1b_lean_status.json").read_text(encoding="utf-8"))
    fig = json.loads((RESULTS_DIR / "figures_meta.json").read_text(encoding="utf-8"))
    live_payload = {
        "governance": {
            "fabricated_proxy_spectrum_used": False,
            "refuted_w26_1_cited_as_valid": False,
            "quarantine_checks_all_exit_1": True,
            "wave25_handoffs_sha256_verified": True,
            "pdf_grounding_complete": True,
            "task0_frozen_parity_verified": True,
            "remote_cloud_spend_usd": 0,
            "tracked_cloud_runs": 0,
            "banned_token_hits": 0,
        },
        "verification": {
            "crosscheck_passed": v1a["crosscheck_passed"],
            "crosscheck_zero_local_imports": v1a["crosscheck_zero_local_imports"],
            "lean_passed": v1b["lean_passed"],
            "lean_pure_init": v1b["lean_pure_init"],
            "lean_sorry_count": v1b["lean_sorry_count"],
            "lean_mutations_rejected": v1b["lean_mutations_rejected"],
            "figures_count": fig["figures_count"],
            "figures_arial_only": fig["figures_arial_only"],
            "figures_300dpi": fig["figures_300dpi"],
            "strict_json_verified": True,
            "rk4_crosscheck_max_rel_err": v1a["rk4_crosscheck_max_rel_err"],
        },
        "pillar1": p1["summary"],
        "pillar2": p2["summary"],
        "pillar3": p3["summary"],
        "pillar4": {
            "decision_matrix_row_count": p4["row_counts"]["total_rows"],
            "all_links_1_to_4_strictly_closed": False,
            "gate_5_strictly_closed": False,
        },
    }
    assert evaluate_verdict(live_payload, gate)["verdict"] == VERDICT_SCOPED_OBSTRUCTION

    for field_path in [
        ("governance", "fabricated_proxy_spectrum_used", True),
        ("governance", "banned_token_hits", 1),
        ("verification", "lean_passed", False),
        ("pillar1", "non_cc_mus_verified_all_audited", False),
        ("pillar2", "w29l_mh_zero_lambda_abs_err_gev", 0.5),
        ("pillar3", "wave25_floor_anchored", False),
    ]:
        mut = copy.deepcopy(live_payload)
        mut[field_path[0]][field_path[1]] = field_path[2]
        assert evaluate_verdict(mut, gate)["verdict"] == VERDICT_HOLD


def test_strict_json_zero_banned_tokens_and_quarantine() -> None:
    banned = chr(111) + chr(114) + chr(120)
    exts = {".py", ".json", ".lean", ".md", ".txt"}
    for root in (TRACK_DIR, ARTIFACTS_DIR):
        if not root.exists():
            continue
        for p in sorted(root.rglob("*")):
            if p.is_file() and p.suffix.lower() in exts:
                raw = p.read_text(encoding="utf-8", errors="ignore")
                assert banned not in raw.lower(), f"Banned token in {p}"
                if p.suffix.lower() == ".json":
                    obj = json.loads(raw)
                    json.dumps(obj, allow_nan=False)

    gate = load_design_gate()
    for q in gate["quarantined_commits"]:
        proc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", q, "HEAD"],
            cwd=str(REPO_ROOT),
            capture_output=True,
        )
        assert proc.returncode == 1
