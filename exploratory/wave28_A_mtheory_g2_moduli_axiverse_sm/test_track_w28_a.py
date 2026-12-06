"""End-to-End Verification & Hygiene Test Suite for Wave 28 Track W28-A."""

from __future__ import annotations

import hashlib
from pathlib import Path
import shutil
import subprocess

import verdict as V
import reproduce as R

HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"
FIG_DIR = HERE / "figures"


def test_task0_freeze_invariance() -> None:
    obs = R.verify_task0_freeze()
    assert len(obs) == 3


def test_pillar1_compact_g2_geometry_obstruction() -> None:
    p1 = V.strict_json_loads((RESULTS_DIR / "p1_g2_geometry_chiral_sm.json").read_text(encoding="utf-8"))
    assert p1["grade"] == "OBSTRUCTED_COMPACT_G2_FAMILIES_NO_CHIRAL_SM_OR_RACETRACK"
    sc = p1["summary_counts"]
    assert sc["explicit_compact_g2_simultaneous_p1_survivors"] == 0
    assert sc["tcs_codim7_chiral_count_across_50M_pairs"] == 0
    assert sc["etcs_codim7_chiral_count"] == 0
    assert sc["joyce_orbifold_codim7_chiral_count"] == 0
    # Verify S^3/Z_5 Wilson line triviality and S^3/Z_2 k_Y = 5/3
    z5 = next(r for r in p1["local_wilson_line_lens_space_audit"] if r["q"] == 5)
    assert z5["valid_su5_breaking_wilson_line"] is False
    z2 = next(r for r in p1["local_wilson_line_lens_space_audit"] if r["q"] == 2)
    assert z2["k_Y_exact"] == "5/3"
    assert abs(z2["L_Q_ray_singer_torsion"] - 8.0) < 1e-9


def test_pillar2_120digit_ds_stabilization_and_walls() -> None:
    p2 = V.strict_json_loads((RESULTS_DIR / "p2_120digit_g2_ds_moduli_stab.json").read_text(encoding="utf-8"))
    assert p2["grade"] == "OBSTRUCTED_MODULI_STAB_CONTROL_OR_TACHYON"
    assert p2["mpmath_working_dps"] == 120
    assert p2["exact_compact_singular_g2_metric_count"] == 0
    ab = p2["experiment_2A_ab08_nondiag_b3_2_benchmark"]
    assert ab["tachyons_total"] == 0
    assert ab["flat_axions_count"] == 2
    assert ab["positive_axions_count"] == 1
    assert abs(ab["P_eff"] - 61.648) < 0.05
    assert abs(ab["phi_c_sq"] - 0.746) < 0.01
    assert abs(ab["V0_over_m32_sq_MP2"]) < 1e-20
    assert ab["grad_rel_norm_120dps"] < 1e-38
    # Verify Pigeonhole SUGRA breakdown at b3=100 (Q=30), b3=50 (Q=15), and V_X < 10 at min Joyce b3=43 (Q=15)
    dem = p2["experiment_2B_b3_democratic_scan"]
    r_100_30 = next(r for r in dem if r["b3"] == 100 and r["Q"] == 30)
    assert r_100_30["sugra_all_si_gt_1"] is False
    r_50_15 = next(r for r in dem if r["b3"] == 50 and r["Q"] == 15)
    assert r_50_15["sugra_all_si_gt_1"] is False
    r_43_15 = next(r for r in dem if r["b3"] == 43 and r["Q"] == 15)
    assert r_43_15["sugra_VX_gt_10"] is False
    # Verify TCS Kovalev no-scale identity K^{i jbar} K_i K_{jbar} = 7
    assert abs(p2["experiment_2E_tcs_kovalev_limit_audit"]["exact_noscale_Kinv_K_K"] - 7.0) < 1e-15


def test_pillar3_hydra_wino_bhsr_proton_guillotines() -> None:
    p3 = V.strict_json_loads((RESULTS_DIR / "p3_g2_axiverse_hydra_day0.json").read_text(encoding="utf-8"))
    assert p3["grade"] == "OBSTRUCTED_G2_HYDRA_WINO_BHSR_OR_PROTON_DECAY"
    sg = p3["summary_guillotines"]
    assert sg["G2_Multi_Axion_Hydra_realistic_b3_ge_23_ensemble_plus_SUGRA_survivors"] == 0
    assert sg["G2_Multi_Axion_Hydra_realistic_b3_ge_23_bestmode_plus_SUGRA_survivors"] == 0
    assert sg["Wino_100pct_DM_all_excluded_200GeV_to_10TeV_HESS26_Einasto_Fermi_LHC"] is True
    assert sg["Canonical_G2_MSSM_nonthermal_Wino_grid_survivors_Einasto"] == 0
    assert sg["Proton_decay_minimal_S3_Z2_C1_excluded_by_SuperK"] is True
    assert sg["Stellar_BHSR_prob_zero_axions_at_b3_100"] < 1e-6


def test_pillar4_link1_w26_1_and_fail_closed_link4() -> None:
    p4 = V.strict_json_loads((RESULTS_DIR / "p4_link1_w26_1_and_link4.json").read_text(encoding="utf-8"))
    assert p4["grade"] == "EFT_BENCHMARK_LINK1_ADMISSIBLE_ZERO_UNIFIED_LINK4_OPEN"
    assert p4["fabricated_proxy_spectrum_used"] is False
    assert p4["unified_compact_g2_survivors"] == 0
    assert p4["link3_full_pass_claimed"] is False
    assert p4["link4_day0_pass_claimed"] is False
    assert p4["gate_5_credit"] == "OPEN"
    statuses = {r["benchmark_id"]: r["status"] for r in p4["eft_only_benchmark_evaluations"]}
    assert statuses["EFT_BM1_FW_S3Z2_G2_MINIMAL"] == "ADMISSIBLE"
    assert statuses["EFT_BM2_AB08_RACETRACK_MODULI_EFT"] == "ADMISSIBLE"
    assert statuses["EFT_BM3_SMALL_V7_STRONG_COUPLING_BOUNDARY"] == "FAIL_CLOSED_INVALID"
    assert statuses["EFT_BM4_COUPLED_SDP_NONMINIMAL_PROBE"] == "REJECT_COUPLED_SDP"
    assert statuses["EFT_BM5_NEGATIVE_G2_SINGLE_CHANNEL_PROBE"] == "REJECT_SINGLE_CHANNEL"


def test_v1_crosscheck_and_lean4_36_certificate() -> None:
    v1a = V.strict_json_loads((RESULTS_DIR / "v1a_independent_crosscheck.json").read_text(encoding="utf-8"))
    assert v1a["grade"] == "PASS"
    assert v1a["zero_pillar_imports"] is True
    assert v1a["checks_passed"] == v1a["checks_total"]
    assert v1a["high_precision_max_rel_err"] <= 1e-9

    v1b = V.strict_json_loads((RESULTS_DIR / "v1b_lean_status.json").read_text(encoding="utf-8"))
    assert v1b["grade"] == "PASS"
    assert "4.36.0" in v1b["lean_version"]
    assert v1b["imports_beyond_init"] == 0
    assert v1b["warning_count"] == 0
    assert v1b["sorry_count"] == 0
    assert v1b["classical_choice_count"] == 0
    assert v1b["native_decide_count"] == 0
    assert v1b["mutations_rejected"] >= 6
    assert v1b["mutations_rejected"] == v1b["mutations_tested"]


def test_handoff_figures_pdffonts_and_hygiene() -> None:
    hygiene = R.verify_hygiene()
    assert hygiene["banned_token_violations"] == 0
    assert hygiene["hardcoded_home_path_violations"] == 0

    handoff = V.strict_json_loads((HERE / "wave28_A_handoff.json").read_text(encoding="utf-8"))
    vs = handoff["verdict_summary"]
    assert vs["verdict"] == V.VERDICT_SCOPED_OBSTRUCTION
    assert vs["fabricated_proxy_spectrum_used"] is False
    assert vs["link3_full_pass_claimed"] is False
    assert vs["link4_day0_pass_claimed"] is False

    # Verify Arial-only PDFs via pdffonts
    pdffonts = shutil.which("pdffonts")
    for stem in (
        "fig1_g2_moduli_stab_control_and_meson_vev",
        "fig2_g2_axiverse_hydra_wino_proton_guillotines",
    ):
        png = FIG_DIR / f"{stem}.png"
        pdf = FIG_DIR / f"{stem}.pdf"
        assert png.is_file() and png.stat().st_size > 10_000
        assert pdf.is_file() and pdf.stat().st_size > 5_000
        if pdffonts:
            proc = subprocess.run([pdffonts, str(pdf)], capture_output=True, text=True, timeout=15)
            assert proc.returncode == 0
            lines = [ln for ln in proc.stdout.splitlines()[2:] if ln.strip()]
            assert len(lines) >= 1
            for ln in lines:
                assert "arial" in ln.lower(), f"Non-Arial font in {pdf.name}: {ln}"
                assert "type 3" not in ln.lower(), f"Type 3 font in {pdf.name}: {ln}"
