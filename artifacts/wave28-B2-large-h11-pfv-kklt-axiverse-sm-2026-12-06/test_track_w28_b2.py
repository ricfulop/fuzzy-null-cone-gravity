"""Comprehensive Pytest Verification Suite for Wave 28 Track W28-B2.

Validates:
  - Pillar 1 exact vacuum re-audit (Singular-Bulk clearance, BDGL failure, g_X_N1 reproduction, Q_rem=0)
  - Pillar 2 two-regime axiverse/cosmology audit (dS CMP/BHSR clearance vs CC vise & DKMMR21 CMP kill)
  - Pillar 3 4-wall chiral SM no-go across all 16 published vacua + 1,159,086 CMMNS26 ensemble
  - Pillar 4 SHA-256-pinned W26-1 Link-1 SDP 3-outcome calibration, diagnostic benchmarks, & fail-closed Link-4
  - Task V1A zero-local-import SymPy/120-dps cross-check (max_rel_err <= 1e-9)
  - Task V1B Pure-Init Lean 4.36.0 certificate (16 theorems, 0 warnings, 0 forbidden axioms, 10/10 mutations)
  - Task V2 Arial-only 300-dpi PNG+PDF figures, Task-0 SHA-256 immutability, hygiene, and deterministic replay
"""

from __future__ import annotations

from pathlib import Path

import crosscheck_independent as V1A
import lean_verify as V1B
import make_figures as FIG
import pillar4_link1_scoring as P4
import reproduce as REPRO
import verdict as V

HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"
FIG_DIR = HERE / "figures"


def test_task0_immutability_and_pinned_w26_1_digests() -> None:
    gate = V.load_gate()
    t0 = REPRO.verify_task0_immutability()
    assert len(t0) == 3
    w26 = P4.verify_pinned_w26_1_digests(gate)
    assert len(w26) == 7


def test_pillar1_vacuum_reaudit_findings() -> None:
    p1 = V.strict_json_loads((RESULTS_DIR / "p1_vacuum_reaudit.json").read_text(encoding="utf-8"))
    h = p1["headline_summary"]
    assert p1["grade"] == "PARTIAL_BULK_CLEAR_BDGL_AND_CONTROL_OBSTRUCTED"
    assert p1["fabricated_proxy_spectrum_used"] is False
    assert h["flagship_ds_audited"] == 11
    assert h["flagship_ds_clearing_overall_singular_bulk"] == 11
    assert h["flagship_ds_passing_bdgl_46p1"] == 0
    assert h["flagship_ds_passing_all_p1_controls"] == 0
    assert h["max_flagship_gsM2"] < 46.1
    assert h["max_abs_diff_g_X_N1_vs_published_tables"] < 1e-3
    assert h["all_flagship_ds_Q_rem_cov_zero"] is True
    assert h["mmns24_passing_Vols_Cmin_ge_1"] == 0
    assert h["mmns24_passing_frey_polchinski"] == 0
    assert h["cmmns26_passing_frey_polchinski_via_compensator"] == 6
    assert h["cmmns26_table6_high_gsM_passing_bdgl"] == 0
    assert h["dkmmr21_ads_upliftable_at_bdgl"] == 0


def test_pillar2_axiverse_and_cosmology_findings() -> None:
    p2 = V.strict_json_loads((RESULTS_DIR / "p2_axiverse_cosmology.json").read_text(encoding="utf-8"))
    h = p2["headline_summary"]
    assert p2["grade"] == "BIFURCATED_SMALL_W0_CMP_KILL_MOD_W0_HIGH_CC_NO_QCD_AXION"
    assert p2["fabricated_proxy_spectrum_used"] is False
    assert h["flagship_ds_passing_cmp_30TeV"] == 11
    assert h["flagship_ds_total_kahler_axions_in_bhsr"] == 0
    assert h["flagship_ds_passing_dneff"] == 11
    assert h["cmmns26_1p16M_H_dS_min_GeV"] > 7e4
    assert h["cmmns26_1p16M_guaranteed_cmp_clear_count"] == 1159072
    assert h["cmmns26_1p16M_uncorrelated_box_m_min_floor_GeV"] < 3e4
    assert h["flagship_ds_with_realistic_CC"] == 0
    assert h["flagship_ds_with_light_qcd_axion"] == 0
    assert h["flagship_ds_log10_V0_over_Lambda_obs_range"][0] > 94.0
    assert h["dkmmr21_small_w0_ads_passing_cmp_30TeV"] == 0
    assert h["dkmmr21_min_orders_below_cmp"] > 12.0
    assert h["mmns24_appc_bhsr_hits"] == ["MMNS24_Tab8_a"]


def test_pillar3_chiral_sm_universal_obstruction() -> None:
    p3 = V.strict_json_loads((RESULTS_DIR / "p3_chiral_sm_audit.json").read_text(encoding="utf-8"))
    h = p3["headline_summary"]
    assert p3["grade"] == "OBSTRUCTED_CHIRAL_SM_NOGO_AND_ZERO_TADPOLE"
    assert h["published_vacua_audited"] == 16
    assert h["cmmns26_ensemble_vacua_audited"] == 1159086
    assert h["chiral_sm_survivors_published"] == 0
    assert h["chiral_sm_survivors_cmmns26_ensemble"] == 0
    assert h["all_audited_blocked_by_sm1_jain_2610_28730"] is True
    assert h["all_ds_have_exact_zero_Q_rem"] is True
    assert h["all_cmmns26_have_zero_spare_rigid_divisors"] is True
    assert h["all_audited_have_h11_minus_zero_bmp07_obstruction"] is True
    jain = p3["jain_2610_28730_chan_paton_audit"]
    assert jain["total_pair_partitions_checked"] == 5
    assert jain["so_u_only_su3_su2_count"] == 0
    assert jain["partitions_allowing_IQ_eq_3_with_massless_U1Y"] == 0


def test_pillar4_link1_eft_gate_and_fail_closed_link4() -> None:
    p4 = V.strict_json_loads((RESULTS_DIR / "p4_link1_eft_gate.json").read_text(encoding="utf-8"))
    assert p4["grade"] == "DIAGNOSTIC_EFT_LINK1_ADMISSIBLE_ZERO_UNIFIED_SURVIVORS"
    assert p4["fabricated_proxy_spectrum_used"] is False
    assert p4["unified_survivor_count"] == 0
    assert p4["link1_admissible_unified_count"] == 0
    assert p4["link4_day0_survives_unified_count"] == 0
    assert p4["link3_full_pass_claimed"] is False
    assert p4["link4_day0_pass_claimed"] is False
    assert p4["gate_5_credit"] == "OPEN"
    cal = p4["pinned_w26_1_live_calibration"]
    assert cal["admissible_case"] == "ADMISSIBLE"
    assert cal["reject_coupled_sdp_case"] == "REJECT_COUPLED_SDP"
    assert cal["reject_coupled_sdp_only_flag"] is True
    assert cal["reject_single_channel_case"] == "REJECT_SINGLE_CHANNEL"
    diag = p4["diagnostic_eft_summary"]
    assert diag["flagship_ds_benchmarks_scored"] == 11
    assert diag["dkmmr21_ads_benchmarks_scored"] == 5
    assert diag["all_bulk_cutoff_link1_admissible"] is True
    assert diag["all_warped_throat_cutoff_link1_admissible"] is True


def test_v1a_independent_crosscheck_zero_local_imports() -> None:
    res = V1A.run_crosscheck()
    assert res["grade"] == "PASS"
    assert res["local_imports_count"] == 0
    assert res["checks_passed"] == res["checks_count"] == 16
    assert res["max_rel_err"] <= 1e-9


def test_v1b_pure_init_lean_certificate_and_mutations() -> None:
    res = V1B.verify_lean_certificate()
    assert res["grade"] == "PASS"
    assert "4.36.0" in res["lean_version"]
    assert res["imports_beyond_init"] == 0
    assert res["warning_count"] == 0
    assert res["sorry_count"] == 0
    assert res["classical_choice_count"] == 0
    assert res["native_decide_count"] == 0
    assert res["theorem_count"] == 16
    assert res["mutations_rejected"] == res["mutations_tested"] == 10


def test_figures_arial_only_and_hygiene_and_handoff() -> None:
    for stem in (
        "fig1_pillar1_sb_bdgl_control_audit",
        "fig2_pillar2_pillar3_cosmo_bhsr_sm_obstruction",
    ):
        png = FIG_DIR / f"{stem}.png"
        pdf = FIG_DIR / f"{stem}.pdf"
        assert png.is_file() and png.stat().st_size > 10_000
        assert pdf.is_file() and pdf.stat().st_size > 10_000
        fonts = FIG.verify_pdf_arial_only(pdf)
        assert len(fonts) >= 1
        assert all("arial" in f.lower() for f in fonts)

    hyg = REPRO.verify_hygiene_and_strict_json()
    assert hyg["banned_token_hits"] == 0
    assert hyg["hardcoded_user_home_hits"] == 0
    assert hyg["secret_hits"] == 0
    assert hyg["json_files_validated"] >= 8

    handoff = V.strict_json_loads((HERE / "wave28_B2_handoff.json").read_text(encoding="utf-8"))
    vs = handoff["verdict_summary"]
    assert vs["verdict"] == V.VERDICT_SCOPED_OBSTRUCTION
    assert vs["unified_survivor_count"] == 0
    assert vs["link3_full_pass_claimed"] is False
    assert vs["link4_day0_pass_claimed"] is False
    assert vs["gate_5_credit"] == "OPEN"
    assert vs["fabricated_proxy_spectrum_used"] is False
