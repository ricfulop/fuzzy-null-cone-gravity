"""End-to-End Verification & Tamper-Detection Test Suite for Wave 29 Track W29-G.

Verifies:
- Task-0 frozen gate SHA-256 immutability
- Pillar 1-4 exact 120-digit findings, Whitney backfire, CY4 master inequality,
  CMP/Lambda_obs/Tadpole Conjecture vise, T-brane & F-term control walls, and Wave 25 Link-1 audit
- Zero dependency on refuted W26-1 and fabricated_proxy_spectrum_used == False
- V1A zero-local-import SymPy/mpmath cross-check (max_rel_err <= 1e-9)
- V1B Pure-Init Lean 4.36.0 certificate (0 warnings, 0 sorry, 0 Classical.choice, 0 native_decide, >= 6 live mutations rejected)
- 300-dpi PNGs and strictly Arial-only PDFs via pdffonts
- Strict RFC-8259 JSON, zero banned 3-letter CLI token, zero user-home paths, zero secrets
- Live tamper rejection on handoff and verdict governance
"""

from __future__ import annotations

import copy
import json
from pathlib import Path

import pytest

import reproduce as R
import verdict as V

HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"


def test_task0_frozen_gate_immutable() -> None:
    chk = R._check_task0_immutability()
    assert all(chk["sha256_verified"].values())
    if chk["git_diff_bytes_vs_task0"] is not None:
        assert chk["git_diff_bytes_vs_task0"] == 0


def test_reproduce_check_passes_end_to_end() -> None:
    chk = R.run_check()
    assert chk["check_status"] == "PASS"
    assert chk["verdict"] == V.VERDICT_SCOPED_OBSTRUCTION
    assert chk["figures_verified"] == 2
    assert chk["artifacts_sha256_verified"] >= 15


def test_pillar1_global_tadpole_and_whitney_backfire() -> None:
    p1 = V.strict_json_loads((RESULTS_DIR / "p1_global_tadpole_sm.json").read_text(encoding="utf-8"))
    assert p1["grade"] == "OBSTRUCTED_TADPOLE_WHITNEY_BACKFIRE_AND_SM_GAP"
    assert p1["p1_unified_survivor_count"] == 0

    wb = p1["whitney_backfire_exact"]["CQSV22_11_491_exact"]
    assert wb["Q_tot_local_SO8_cov"] == 504
    assert wb["Q_tot_Whitney_cov"] == 6664
    assert wb["Q_tot_Whitney_quot"] == 3332
    assert wb["n_D7_moduli"] == 12796
    assert wb["h31_Y4_lift"] == 13288
    assert wb["TC_deficit_quot_alpha_1_3"] == pytest.approx(3292.0 / 3.0, rel=1e-12)

    # All 5 published PFV anchors fail Q_O > 504, BDGL >= 46.1, Q_rem >= 6, tau_s >= 1, and SM
    for row in p1["published_pfv_anchors"]:
        assert row["clears_QO_gt_504"] is False
        assert row["clears_bdgl_46p1"] is False
        assert row["clears_Qrem_ge_6"] is False
        assert row["ed3_control"]["clears_tau_s_ge_1"] is False
        assert row["clears_all_p1_criteria"] is False

    # Li-Taylor E6 Sec. 6 escapes W28-B1 (4,6,12) but has Q_O^cov = 174 < 504 and no Yukawas
    esc = p1["chiral_sm_escape_matrix"]
    assert esc["exceptional_flux_breaking_E8"]["escapes_w28_b1_f11_4612"] is False
    assert esc["exceptional_flux_breaking_E6_E7"]["escapes_w28_b1_f11_4612"] is True
    assert esc["exceptional_flux_breaking_E6_E7"]["sec6_chi_Y4_over_24"] == 87
    assert esc["exceptional_flux_breaking_E6_E7"]["sec6_Q_rem_quot"] == 68
    assert esc["exceptional_flux_breaking_E6_E7"]["sec6_yukawas_present"] is False


def test_pillar2_kklt_lambda_cmp_tadpole_vise() -> None:
    p2 = V.strict_json_loads((RESULTS_DIR / "p2_kklt_vise_theorem.json").read_text(encoding="utf-8"))
    assert p2["grade"] == "OBSTRUCTED_GLOBAL_KKLT_VISE_WITH_SCOPED_FRONTIER"

    cmp_f = p2["cmp_universal_floor"]
    assert cmp_f["m32_min_GeV"] == pytest.approx(413.07524714698, rel=1e-11)
    assert cmp_f["log10_Nvac_req_cmp_floor"] == pytest.approx(88.936053260245, rel=1e-11)

    # Taylor-Wang Mazo-Odlyzko calibration reproduces 3.59 and 2.95 to < 0.3%
    tw = p2["taylor_wang_mazo_odlyzko_calibration"]
    assert abs(tw["log10_N_per_Q_at_b_24Q_full"] - 3.59) < 0.01
    assert abs(tw["log10_N_per_Q_at_b_12Q_selfdual"] - 2.95) < 0.01

    # Every small-h21 <= 11 benchmark fails Lambda_obs tuning by > 35 dex (DD) and > 56 dex (MO)
    for row in p2["small_h21_lambda_obs_obstruction"]:
        assert row["clears_dd_tuning"] is False
        assert row["clears_mo_b3_tuning"] is False
        assert row["dd_shortfall_dex"] > 35.0
        assert row["mo_b3_shortfall_dex"] > 56.0

    # All 4 KS CY3 BDGL scenarios close under Plauschinn LCS (c=1, gamma=1) vs MO self-dual and BP
    for sc in p2["ks_cy3_intersection_scenarios"]:
        assert sc["closed_under_Plauschinn_c1_gamma1_vs_MO"] is True
        if sc["h21_min_BP_q_1_6"] is not None:
            assert sc["h21_max_Plauschinn_c1_gamma1"] < sc["h21_min_BP_q_1_6"]

    # tau_s=1 at g_s=0.3 with n_cf=2 image throats overflows KS local Q_O^quot = 252
    sc_tau2 = p2["ks_cy3_intersection_scenarios"][3]
    assert sc_tau2["scenario"] == "tauS1_W0_1e-9_ncf2_BDGL"
    assert sc_tau2["L_bulk_quot"] < 0.0


def test_pillar3_non_antid3_uplifts() -> None:
    p3 = V.strict_json_loads((RESULTS_DIR / "p3_non_antid3_uplift.json").read_text(encoding="utf-8"))
    assert p3["grade"] == "OBSTRUCTED_TBRANE_AND_KKLT_FTERM_CONTROL_WALLS"
    assert p3["pure_dterm_nogo"]["status"] == "OBSTRUCTED_EXACT_IDENTITY"

    fl = p3["lvs_and_tbrane_cmp_lambda_obs_floor"]
    assert fl["exact_lvs_VAdS_over_m2AdS_sq"] == "2/27"
    assert fl["exact_tbrane_optimal_alpha"] == "20/19"
    assert fl["exact_tbrane_eq44_equal_coeff"] == "190/9"
    assert fl["exact_tbrane_dS_mass_suppression"] == "11/171"
    assert fl["exact_tbrane_VAdS_over_m2dS_sq"] == "38/33"
    assert fl["log10_Nvac_req_lvs_ads_cmp"] > 91.0
    assert fl["log10_Nvac_req_tbrane_dS_cmp"] > 92.2

    # Every representative T-brane benchmark fails lambda_W < 1
    for b in p3["tbrane_junghans_2609_35985_audit"]["representative_benchmarks"]:
        assert b["warping_controlled_lambdaW_lt_1"] is False

    # Every HLSS F-term KKLT benchmark forces > 98 dex CC tuning
    for h in p3["fterm_hlss_2512_17995_kklt_audit"]:
        assert h["log10_Nvac_req_Lambda_obs"] > 98.0
        assert h["forces_huge_CC_tuning_gt_95_dex"] is True


def test_pillar4_wave25_link1_and_x26_1_containment() -> None:
    p4 = V.strict_json_loads((RESULTS_DIR / "p4_wave25_link1_audit.json").read_text(encoding="utf-8"))
    assert p4["grade"] == "DIAGNOSTIC_WEAK_IIB_WAVE25_LINK1_ADMISSIBLE_ZERO_UNIFIED_SURVIVORS"
    assert p4["w26_1_dependency_used"] is False
    assert p4["fabricated_proxy_spectrum_used"] is False
    assert p4["unified_survivor_count"] == 0
    assert p4["link1_admissible_unified_count"] == 0
    assert p4["link4_day0_survives_unified_count"] == 0
    assert p4["gate_5_credit"] == "OPEN"
    assert len(p4["audited_wave25_baseline_sha256_verified"]) == 8

    cal = p4["live_wave25_a1c_calibration"]
    assert cal["sm_positive_at_me_H0_all_6_pass"] is True
    assert cal["sm_reverse_sign_all_6_rejected"] is True
    assert cal["a1c_off_diagonal_matrix_det_mutation_rejected"] is True
    assert cal["a1c_off_diagonal_witness_det_ub"] < 0.0

    for row in p4["weak_iib_diagnostic_benchmarks"]:
        assert row["diagnostic_eft_benchmark_not_unified_survivor"] is True
    for row in p4["strong_ftheory_benchmarks"]:
        assert row["link1_status"].startswith("OPEN_")
        assert row["link4_status"] == "OPEN"


def test_v1a_crosscheck_and_v1b_lean_certificate() -> None:
    v1a = V.strict_json_loads((RESULTS_DIR / "v1a_independent_crosscheck.json").read_text(encoding="utf-8"))
    assert v1a["grade"] == "PASS"
    assert v1a["local_imports_count"] == 0
    assert v1a["checks_passed"] == v1a["checks_total"] == 16
    assert v1a["max_rel_err"] <= 1e-9

    v1b = V.strict_json_loads((RESULTS_DIR / "v1b_lean_status.json").read_text(encoding="utf-8"))
    assert v1b["grade"] == "PASS"
    assert "4.36.0" in v1b["lean_version"]
    assert v1b["imports_beyond_init"] == 0
    assert v1b["warning_count"] == 0
    assert v1b["sorry_count"] == 0
    assert v1b["classical_choice_count"] == 0
    assert v1b["native_decide_count"] == 0
    assert v1b["theorem_count"] == 18
    assert v1b["zero_axiom_theorem_count"] == 15
    assert v1b["mutations_tested"] == 12
    assert v1b["mutations_rejected"] == 12


def test_figures_300dpi_and_arial_only() -> None:
    fc = R._check_figures()
    assert fc["all_300dpi_arial_only"] is True
    assert len(fc["figures"]) == 2
    for f in fc["figures"]:
        assert f["png_dpi_x"] >= 299.5 and f["png_dpi_y"] >= 299.5
        assert all("Arial" in font for font in f["pdf_fonts"])


def test_live_tamper_rejection_on_handoff_and_governance() -> None:
    handoff = V.strict_json_loads((HERE / "wave29_G_handoff.json").read_text(encoding="utf-8"))
    grades = copy.deepcopy(handoff["verdict_summary"]["grades"])

    # Tamper 1: flipping w26_1_dependency_used to True must force fail-closed HOLD_EXACT_OPEN_GAP
    bad_w26 = V.compute_verdict(
        grades,
        unified_survivor_count=0,
        link1_admissible_unified_count=0,
        link4_day0_survives_unified_count=0,
        fabricated_proxy_spectrum_used=False,
        w26_1_dependency_used=True,
    )
    assert bad_w26["verdict"] == V.VERDICT_HOLD_OPEN_GAP
    assert bad_w26["gate_5_credit"] == "OPEN"

    # Tamper 2: claiming unified_survivor_count=1 without P1/P2 PASS must raise ValueError
    with pytest.raises(ValueError, match="requires P1 PASS"):
        V.compute_verdict(
            grades,
            unified_survivor_count=1,
            link1_admissible_unified_count=0,
            link4_day0_survives_unified_count=0,
            fabricated_proxy_spectrum_used=False,
            w26_1_dependency_used=False,
        )

    # Tamper 3: non-RFC-8259 NaN JSON must be rejected by strict_json_loads
    with pytest.raises(ValueError, match="Non-RFC-8259"):
        V.strict_json_loads('{"x": NaN}')
