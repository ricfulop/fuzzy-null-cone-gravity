"""End-to-end verification and live-tamper test suite for Wave 31 Track W31-A."""

from __future__ import annotations

import copy
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

TRACK_DIR = Path(__file__).resolve().parent
REPO_ROOT = TRACK_DIR.parent.parent

if str(TRACK_DIR) not in sys.path:
    sys.path.insert(0, str(TRACK_DIR))

import reproduce
import verdict


@pytest.fixture(scope="module")
def handoff() -> dict:
    return reproduce.run_check()


def test_reproduce_check_cli_succeeds() -> None:
    proc = subprocess.run(
        [sys.executable, str(TRACK_DIR / "reproduce.py"), "--check"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, f"reproduce.py --check failed: {proc.stdout}\n{proc.stderr}"
    assert "SCOPED_OBSTRUCTION_SEQUESTERED_UNIMODULAR" in proc.stdout


def test_handoff_verdict_and_credit_guardrails(handoff: dict) -> None:
    assert handoff["verdict"] == verdict.VERDICT_SCOPED_OBSTRUCTION
    assert handoff["integrity_passed"] is True
    assert handoff["integrity_failures"] == []
    assert handoff["unified_string_unlock_survivors"] == 0
    assert handoff["link1_full_pass_granted"] is False
    assert handoff["link3_full_pass_claimed"] is False
    assert handoff["link4_day0_pass_claimed"] is False
    assert handoff["gate_5_credit"] == "OPEN"


def test_governance_and_quarantine_invariants(handoff: dict) -> None:
    gov = handoff["governance"]
    assert gov["fabricated_proxy_spectrum_used"] is False
    assert gov["w26_1_ab0ae252_dependency_used"] is False
    assert gov["w26_1R_2d7ad976_tag"] == "W26-1R_UNAUDITED_CANDIDATE"
    assert gov["remote_cloud_spend_usd"] == 0
    assert gov["tracked_cloud_runs"] == 0
    assert gov["banned_token_hits"] == 0
    assert gov["home_path_leak_hits"] == 0
    assert gov["baseline_commit"] == "1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb"
    assert gov["task0_freeze_verified"] is True
    assert gov["task0_diff_zero_bytes"] is True
    assert all(gov["task0_sha256_matches"].values())
    qrcs = gov["quarantined_commit_exit_codes"]
    assert len(qrcs) == 3
    assert all(rc == 1 for rc in qrcs.values())


def test_wave25_link1_pins_and_calibration(handoff: dict) -> None:
    w25 = handoff["wave25_link1_integrity"]
    assert w25["all_pins_verified"] is True
    assert len(w25["pin_matches"]) == 7
    assert all(w25["pin_matches"].values())
    assert w25["live_sm_positivity_pass"] is True
    assert w25["live_negative_control_rejected"] is True


def test_pillar_quantitative_headlines(handoff: dict) -> None:
    hm = handoff["headline_metrics"]
    assert -120.2 < hm["log10_Lambda_obs_over_MP4"] < -120.1
    assert hm["p1_kpsz15_1tev_graviton_loop_overshoot_dex"] > 27.5
    assert hm["p1_kpsz15_gut_graviton_loop_overshoot_dex"] > 105.5
    assert hm["p1_omnia_sequestra_planck_min_future_efolds"] > 92.4
    assert 0.39 < hm["p1_lpp23_bp_wgc_ceiling_N100"] < 0.40
    assert hm["p2_ug_qcd_pretuning_dex"] > 43.8
    assert hm["p2_ug_ew_tree_pretuning_dex"] > 54.6
    assert hm["p2_ug_ew_1loop_cw_pretuning_dex"] > 53.8
    assert hm["p2_aghm15_euler_diff_ug_minus_gr"] == "13/90"
    assert abs(hm["p2_hvsg20_beta_split_xi1"] + 0.7599088773175333) < 1e-12
    assert hm["p3_w28_b2_published_unlocked"] == 0
    assert hm["p3_w28_b2_cmmns26_unlocked"] == 0
    assert hm["p3_w29_g_geometries_unlocked"] == 0
    assert hm["p3_w29_g_zero_throat_tc_backfires"] == 5
    assert hm["p3_w29_ns_families_unlocked"] == 0
    assert abs(hm["p3_cmp_universal_m32_min_GeV"] - 413.0752471469817) < 1e-9
    assert hm["p4_inflation_gut_late_residue_dex"] < -30.0
    assert hm["p4_untuned_ug_ew_over_rho_bbn_dex"] > 19.5


def test_independent_crosscheck_clean(handoff: dict) -> None:
    xc = handoff["independent_crosscheck_summary"]
    assert xc["passed"] is True
    assert xc["ast_zero_local_imports"] is True
    assert xc["checks_total"] >= 18
    assert xc["checks_passed"] == xc["checks_total"]
    assert xc["max_rel_err"] <= 1e-12


def test_lean4_certificate_clean(handoff: dict) -> None:
    lean = handoff["lean4_certificate_summary"]
    assert lean["build_ok"] is True
    assert lean["pure_init_no_mathlib"] is True
    assert lean["theorem_count"] == 18
    assert lean["zero_axiom_theorem_count"] >= 8
    assert lean["warnings"] == 0
    assert lean["sorry_count"] == 0
    assert lean["native_decide_count"] == 0
    assert lean["classical_choice_used"] is False
    assert lean["mutations_total"] == 10
    assert lean["mutations_rejected"] == 10
    assert lean["mutations_escaped"] == 0
    assert "sorryAx" not in lean["observed_axioms_union"]
    assert "Classical.choice" not in lean["observed_axioms_union"]


def test_figures_300dpi_and_arial_only_and_strict_json(handoff: dict) -> None:
    fh = handoff["figures_and_hygiene"]
    assert fh["figure_count"] == 2
    assert fh["all_png_ge_300dpi"] is True
    assert fh["all_pdf_arial_only"] is True
    assert fh["strict_rfc8259_json"] is True
    for fig in fh["figures"]:
        assert fig["png_ge_300dpi"] is True
        assert fig["pdf_arial_only"] is True
        assert all("Arial" in font for font in fig["pdf_fonts"])


def test_live_tamper_real_bundle_forces_hold(handoff: dict) -> None:
    gate = verdict.load_design_gate(TRACK_DIR / "design_gate.json")
    real_bundle = handoff["full_bundle_for_audit"]

    # Sanity: real bundle yields SCOPED_OBSTRUCTION
    res_ok = verdict.evaluate_verdict(real_bundle, gate)
    assert res_ok["verdict"] == verdict.VERDICT_SCOPED_OBSTRUCTION

    # Tamper 1: overclaim Gate 5 CLOSED under obstruction -> HOLD
    b1 = copy.deepcopy(real_bundle)
    b1["credit_claims"]["gate_5_credit"] = "CLOSED"
    assert verdict.evaluate_verdict(b1, gate)["verdict"] == verdict.VERDICT_HOLD

    # Tamper 2: flip a Wave 25 pin -> HOLD
    b2 = copy.deepcopy(real_bundle)
    first_pin = next(iter(b2["wave25_link1_integrity"]["pin_matches"]))
    b2["wave25_link1_integrity"]["pin_matches"][first_pin] = False
    assert verdict.evaluate_verdict(b2, gate)["verdict"] == verdict.VERDICT_HOLD

    # Tamper 3: escape a Lean mutation -> HOLD
    b3 = copy.deepcopy(real_bundle)
    b3["lean4_certificate"]["mutations_escaped"] = 1
    b3["lean4_certificate"]["mutations_rejected"] = 9
    assert verdict.evaluate_verdict(b3, gate)["verdict"] == verdict.VERDICT_HOLD

    # Tamper 4: drop a quarantined commit exit code -> HOLD
    b4 = copy.deepcopy(real_bundle)
    first_q = next(iter(b4["governance"]["quarantined_commit_exit_codes"]))
    b4["governance"]["quarantined_commit_exit_codes"][first_q] = 0
    assert verdict.evaluate_verdict(b4, gate)["verdict"] == verdict.VERDICT_HOLD

    # Tamper 5: drop PNG 300-dpi check -> HOLD
    b5 = copy.deepcopy(real_bundle)
    b5["figures_and_hygiene"]["all_png_ge_300dpi"] = False
    assert verdict.evaluate_verdict(b5, gate)["verdict"] == verdict.VERDICT_HOLD


def test_handoff_file_on_disk_is_strict_rfc8259_json(handoff: dict) -> None:
    hpath = TRACK_DIR / "wave31_A_handoff.json"
    assert hpath.exists()
    raw = hpath.read_text(encoding="utf-8")
    parsed = json.loads(raw, parse_constant=lambda x: (_ for _ in ()).throw(ValueError(x)))
    verdict.assert_strict_json_value(parsed, "wave31_A_handoff.json")
    assert parsed["verdict"] == verdict.VERDICT_SCOPED_OBSTRUCTION
    assert hashlib.sha256(hpath.read_bytes()).hexdigest()
