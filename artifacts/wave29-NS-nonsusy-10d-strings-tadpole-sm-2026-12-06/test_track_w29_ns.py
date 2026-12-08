"""End-to-End Verification Tests for Wave 29 Track W29-NS."""

from __future__ import annotations

from pathlib import Path
import subprocess
import sys

import verdict as V
import reproduce as R

HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"
FIG_DIR = HERE / "figures"


def test_frozen_task0_zero_byte_drift() -> None:
    verified = R.verify_frozen_task0_digests()
    assert len(verified) == 4


def test_pillar1_physics_and_120digit_precision() -> None:
    p1 = V.strict_json_loads((RESULTS_DIR / "p1_tadpole_ds_stability.json").read_text(encoding="utf-8"))
    assert p1["mpmath_dps"] == 120
    assert p1["all_three_10d_strings_audited"] is True
    assert p1["controlled_weak_coupling_4d_ds_survivor_count"] == 0
    assert p1["all_static_4d_ds_obstructed"] is True

    mod = p1["models_10d"]["SO16_x_SO16_heterotic"]["modular_integral"]
    assert mod["strictly_positive"] is True
    assert mod["t_invariance_rel_err"] < 1e-100
    assert mod["s_invariance_rel_err"] < 1e-100
    assert mod["qseries_vs_direct_2d_rel_err"] < 1e-18
    assert abs(mod["Lambda10_AGMV1986_2pi_alpha_5_float"] - 0.0370670179) < 1e-6

    fr = p1["subaudit_1a_freund_rubin"]
    assert fr["AdS3_x_S7_orientifolds"]["bf_violating_ells"] == [2, 3, 4]
    assert fr["AdS7_x_S3_heterotic"]["bf_violating_ells"] == [1]
    assert abs(fr["AdS4_x_S3_x_S3_heterotic_2604_18692"]["flux_ratio_mu_bf_critical_float"] - 4.674083) < 1e-4

    v4 = p1["subaudit_1c_4d_veff_ds_nogo"]
    assert v4["orientifold_4d_monotonic_runaway"]["extrema_exist"] is False
    assert v4["heterotic_4d_classical_and_casimir_theorem"]["all_grid_dS_extrema_tachyonic"] is True
    assert v4["heterotic_4d_classical_and_casimir_theorem"]["max_sampled_eta_V_on_dS_grid"] < -5.333


def test_pillar2_sm_and_2loop_cc_restoration() -> None:
    p2 = V.strict_json_loads((RESULTS_DIR / "p2_chiral_sm_cc_audit.json").read_text(encoding="utf-8"))
    assert p2["mpmath_dps"] == 120
    assert p2["sm_anomaly_and_ky_audit"]["k_Y_exact"] == "5/3"
    assert p2["sm_anomaly_and_ky_audit"]["anomalies_per_generation"]["all_cancel_identically"] is True
    assert p2["stabilized_weak_coupling_ds_3gen_sm_survivor_count"] == 0
    assert len(p2["audited_families"]) == 5
    assert p2["one_loop_vs_two_loop_cc_and_higgs"]["min_2loop_overshoot_dex_across_scan"] > 50.0


def test_pillar3_instabilities_and_day0_bounds() -> None:
    p3 = V.strict_json_loads((RESULTS_DIR / "p3_nonpert_instabilities_day0.json").read_text(encoding="utf-8"))
    assert p3["mpmath_dps"] == 120
    assert p3["nonpert_stable_day0_survivor_count"] == 0
    assert p3["bubble_of_nothing"]["string_scale_R_ls_decays_catastrophically"] is True
    assert p3["charged_brane_nucleation"]["orientifold_AdS3xS7_D1_nucleation"]["super_extremal"] is True
    assert p3["charged_brane_nucleation"]["heterotic_AdS7xS3_NS5_nucleation"]["super_extremal"] is True
    assert p3["charged_brane_nucleation"]["any_nonperturbatively_stable_nonsusy_AdS_found"] is False
    dr = p3["day0_observational_bounds"]["dark_radiation_dneff_Nb_eq_Nf_hidden_sector"]
    assert dr["max_thermal_hidden_bosons_allowed"] == 6
    assert dr["dneff_thermal_62_hidden_bosons"] > 1.6


def test_pillar4_wave25_containment_and_failclosed_link4() -> None:
    p4 = V.strict_json_loads((RESULTS_DIR / "p4_link1_wave25_and_link4.json").read_text(encoding="utf-8"))
    assert p4["fabricated_proxy_spectrum_used"] is False
    assert p4["w26_1_used"] is False
    assert p4["link1_full_pass_granted"] is False
    assert p4["wave25_digests_verified"] is True
    assert p4["wave25_live_calibration_passed"] is True
    assert p4["x26_1_m1_subnormal_guard_verified"] is True
    assert p4["unified_survivor_count"] == 0
    assert p4["link4_credit"] == "OPEN"
    assert len(p4["diagnostic_benchmarks"]) == 4
    assert all(b["diagnostic_eft_benchmark_not_unified_survivor"] for b in p4["diagnostic_benchmarks"])


def test_lean_certificate_and_independent_crosscheck() -> None:
    lean = V.strict_json_loads((RESULTS_DIR / "v1_lean_status.json").read_text(encoding="utf-8"))
    assert lean["build_succeeded"] is True
    assert "4.36.0" in lean["lean_version"]
    assert lean["imports_beyond_init"] == 0
    assert lean["classical_choice_count"] == 0
    assert lean["native_decide_count"] == 0
    assert lean["sorry_count"] == 0
    assert lean["warning_count"] == 0
    assert lean["theorem_count"] == 22
    assert lean["mutations_rejected"] == lean["mutations_tested"] == 10

    x1 = V.strict_json_loads((RESULTS_DIR / "x1_independent_crosscheck.json").read_text(encoding="utf-8"))
    assert x1["all_checks_passed"] is True


def test_figures_arial_only_and_handoff_verdict() -> None:
    figs = V.strict_json_loads((RESULTS_DIR / "figure_font_audit.json").read_text(encoding="utf-8"))
    assert figs["figures_300dpi"] is True
    assert figs["arial_only_verified"] is True
    for stem in (
        "fig1_nonsusy_10d_tadpole_and_ds_obstruction",
        "fig2_chiral_sm_2loop_cc_and_day0_obstructions",
    ):
        assert (FIG_DIR / f"{stem}.png").is_file()
        assert (FIG_DIR / f"{stem}.pdf").is_file()

    handoff = V.strict_json_loads((HERE / "wave29_NS_handoff.json").read_text(encoding="utf-8"))
    assert handoff["verdict"] == V.VERDICT_OBSTRUCTION
    assert handoff["compute_spend_usd"] == 0
    assert handoff["tracked_cloud_runs"] == 0
    assert handoff["fabricated_proxy_spectrum_used"] is False
    assert handoff["w26_1_used"] is False
    assert handoff["link4_credit"] == "OPEN"


def test_track_hygiene_and_reproduce_check() -> None:
    hyg = R.audit_track_hygiene()
    assert hyg["clean"] is True
    assert hyg["banned_token_hits"] == 0
    assert hyg["hardcoded_home_path_hits"] == 0

    proc = subprocess.run(
        [sys.executable, "-B", str(HERE / "reproduce.py"), "--check"],
        capture_output=True,
        text=True,
        timeout=120,
    )
    assert proc.returncode == 0, f"reproduce.py --check failed:\n{proc.stdout}\n{proc.stderr}"
