"""Comprehensive Pytest Suite for Wave 27 Track W27-3A (Make-or-Break Test #2A)."""

from __future__ import annotations

from pathlib import Path

import make_figures as FIG
import reproduce as REP
import task3_link1_link4_scoring as E3
import verdict as V

HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"
FIG_DIR = HERE / "figures"


def test_task0_frozen_files_byte_identical() -> None:
    hashes = REP.verify_task0_immutability()
    assert len(hashes) == 3


def test_pinned_w26_1_hashes_and_isolated_gate() -> None:
    gate = V.load_gate()
    verified = E3.verify_pinned_w26_1_digests(gate)
    assert len(verified) == 7
    uv_gate, bounds = E3.load_isolated_w26_1_gate()
    res = uv_gate.evaluate_uv_vacuum(
        {"units": "dimensionless_M", "M_s": 1e14, "M_KK": 1e13, "g_2": 1.0, "f_2": 0.0, "g_3": 0.0, "beta": 0.01, "c_R2": 0.0, "c_hpsi": 0.0},
        bounds=bounds,
    )
    assert res["status"] == "ADMISSIBLE"


def test_escape1_results_invariants() -> None:
    e1 = V.strict_json_loads((RESULTS_DIR / "e1_escape1_nontoric_quotient_lvs.json").read_text(encoding="utf-8"))
    assert e1["grade"] == "PARTIAL_ESCAPE1_LVS_DR_PASS_SM_OR_RIGIDITY_BLOCKED"
    assert e1["escape1_unified_survivors"] == 0
    assert e1["subfamily_1A_pcicys"]["cms22_rigid_coord_divisors"] == 0
    assert e1["subfamily_1B_quotients"]["bk16_exact_table_matches"] == 16
    assert e1["subfamily_1B_quotients"]["bk16_with_diagonal_dp_count"] == 1
    assert e1["subfamily_1B_quotients"]["bk16_with_smooth_refl_LW_ge_168_and_stretch"] == 0
    assert e1["subfamily_1D_low_h11_na0_pocket"]["g1_g2_g4_na0_dneff_pass_count"] == 3
    assert e1["split_susy_na0_benchmark"]["g106p75"]["dneff_min"] < 0.17
    assert e1["split_susy_na0_benchmark"]["na1_g106p75_hydra_comparison"]["dneff_min"] > 0.17


def test_escape2_results_invariants() -> None:
    e2 = V.strict_json_loads((RESULTS_DIR / "e2_escape2_small_h11_kklt.json").read_text(encoding="utf-8"))
    assert e2["grade"] == "PARTIAL_ESCAPE2_EFT_KKLT_DS_PASS_MICROSCOPIC_OR_SM_BLOCKED"
    assert e2["escape2_unified_survivors"] == 0
    assert e2["h11_covered"] == [2, 3, 4, 5, 6]
    assert e2["eft_full_axion_lifted_ds_pass_count"] == 8
    sb = e2["universal_singular_bulk_wall"]
    assert sb["min_observed_m_ax_over_m_mod_across_all_h11_2_to_6"] > 1.0
    assert sb["max_observed_V23_over_Q_across_all_h11_2_to_6"] < 0.15
    assert sb["required_Nc_exceeds_so8_and_h11_le_6_ceiling"] is True
    assert e2["chi_nonneg_audit"]["universal_L_loc_ceiling_h11_le_6_chi_ge_0"] == 14


def test_link1_link4_scoring_fail_closed() -> None:
    e3 = V.strict_json_loads((RESULTS_DIR / "e3_link1_link4_scoring.json").read_text(encoding="utf-8"))
    assert e3["grade"] == "LINK1_ADMISSIBLE_LINK4_EXCLUDED_OR_UNRESOLVED_FAIL_CLOSED"
    assert e3["fabricated_proxy_spectrum_used"] is False
    assert e3["gate_5_credit"] == "OPEN"
    assert e3["link1_admissible_unified_survivors"] == 0
    assert e3["link4_day0_survives_unified_count"] == 0
    assert e3["diagnostic_eft_benchmarks_summary"]["all_weakly_coupled_iib_benchmarks_link1_admissible"] is True
    assert "BK08_3_75_Z2_FullRigid_KKLT:eft_kklt_ds_benchmark_e3_microscopic" in e3["diagnostic_eft_benchmarks_summary"]["bhsr_smbh_excluded_e2_benchmarks"]


def test_independent_crosscheck_and_lean_certificate() -> None:
    v1a = V.strict_json_loads((RESULTS_DIR / "v1a_independent_crosscheck.json").read_text(encoding="utf-8"))
    assert v1a["grade"] == "PASS"
    assert v1a["ast_verified_zero_local_imports"] is True
    assert v1a["checks_passed"] == v1a["checks_count"] and v1a["checks_count"] >= 15
    assert v1a["max_rel_err"] <= 1e-9

    v1b = V.strict_json_loads((RESULTS_DIR / "v1b_lean_status.json").read_text(encoding="utf-8"))
    assert v1b["grade"] == "PASS"
    assert "4.36.0" in v1b["lean_version"]
    assert v1b["imports_beyond_init"] == 0
    assert v1b["warning_count"] == 0
    assert v1b["sorry_count"] == 0
    assert v1b["classical_choice_count"] == 0
    assert v1b["native_decide_count"] == 0
    assert v1b["theorem_count"] == 20
    assert v1b["mutations_rejected"] == v1b["mutations_tested"] and v1b["mutations_rejected"] >= 6


def test_figures_arial_only_and_hygiene_and_handoff() -> None:
    for stem in (
        "fig1_escape1_nontoric_quotient_na0_lvs",
        "fig2_escape2_small_h11_kklt_and_link1_link4",
    ):
        assert (FIG_DIR / f"{stem}.png").is_file()
        pdf = FIG_DIR / f"{stem}.pdf"
        assert pdf.is_file()
        FIG.verify_pdf_arial_only(pdf)

    hyg = REP.verify_hygiene_and_strict_json()
    assert hyg["banned_token_hits"] == 0
    assert hyg["hardcoded_user_home_hits"] == 0
    assert hyg["secret_hits"] == 0

    handoff = V.strict_json_loads((HERE / "wave27_3A_handoff.json").read_text(encoding="utf-8"))
    assert handoff["verdict_summary"]["verdict"] == V.VERDICT_SCOPED_OBSTRUCTION
    assert handoff["verdict_summary"]["gate_5_credit"] == "OPEN"
    assert handoff["verdict_summary"]["fabricated_proxy_spectrum_used"] is False
    assert handoff["compute_policy"]["remote_spend_usd"] == 0
    assert handoff["compute_policy"]["tracked_runs_count"] == 0
