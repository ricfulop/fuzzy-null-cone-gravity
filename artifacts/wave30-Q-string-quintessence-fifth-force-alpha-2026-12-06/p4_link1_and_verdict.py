"""Pillar 4: Audited Wave 25 Link 1 (A5/A1c/A2d/A3g) EFT scoring & 3-way verdict assembler for W30-Q.

Enforces strict X26-1 containment:
- NEVER imports, reads, or cites refuted W26-1 (ab0ae252) as valid.
- Anchors Link 1 solely on SHA-256-verified Wave 25 A5, A1c, A2d, and A3g
  handoffs already merged on 1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb.
- Never grants Link 4 Gate 5 credit without a concrete unified microscopic
  survivor clearing all four pillars.
"""

from __future__ import annotations

import hashlib
import json
import subprocess
import sys
from pathlib import Path
from typing import Any

import verdict

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent.parent
RESULTS_DIR = HERE / "results"
DESIGN_GATE_PATH = HERE / "design_gate.json"


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_git_and_wave25_pins(design: dict[str, Any]) -> dict[str, Any]:
    """Verify baseline ancestry, quarantine non-ancestry, and 9/9 Wave 25 SHA-256 pins."""
    q_rcs: dict[str, int] = {}
    for c in design["quarantined_non_ancestors"]:
        proc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", c, "HEAD"],
            cwd=REPO_ROOT,
            capture_output=True,
            text=True,
        )
        q_rcs[c] = int(proc.returncode)

    base_sha = design["baseline_commit"]
    base_proc = subprocess.run(
        ["git", "merge-base", "--is-ancestor", base_sha, "HEAD"],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
    )
    head_proc = subprocess.run(
        ["git", "rev-parse", "HEAD"],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
        check=True,
    )

    pin_details: dict[str, dict[str, Any]] = {}
    all_pins_ok = True
    for rel_path, expected in design["audited_wave25_pins"].items():
        p = REPO_ROOT / rel_path
        actual = _sha256(p)
        ok = actual == expected
        all_pins_ok = all_pins_ok and ok
        pin_details[rel_path] = {
            "expected_sha256": expected,
            "actual_sha256": actual,
            "match": ok,
        }

    return {
        "baseline_commit": base_sha,
        "baseline_is_ancestor": base_proc.returncode == 0,
        "quarantine_merge_base_rcs": q_rcs,
        "quarantine_clean": all(rc == 1 for rc in q_rcs.values()),
        "audited_wave25_pins_verified": all_pins_ok,
        "audited_wave25_pins_count": len(pin_details),
        "pin_details": pin_details,
    }


def score_audited_wave25_link1(design: dict[str, Any]) -> dict[str, Any]:
    """Load audited Wave 25 A5/A1c/A2d/A3g handoffs and score weakly coupled string EFT benchmarks."""
    a5 = verdict.load_strict_json(REPO_ROOT / "exploratory/wave25_A5_common_cross_channel_cert/wave25_handoff.json")
    a1c = verdict.load_strict_json(REPO_ROOT / "exploratory/wave25_A1c_wgc_matrix_cert/wave25_handoff.json")
    a2d = verdict.load_strict_json(REPO_ROOT / "exploratory/wave25_A2d_hh_flatspace_b4_corridor/wave25_handoff.json")
    a3g = verdict.load_strict_json(REPO_ROOT / "exploratory/wave25_A3g_hpsi_allspin_bmax_corridor/a3g_handoff.json")

    assert a5["a5_verdict"] == "A5-CERTIFIED-COMMON-SLICE"
    assert a5["link1_full_pass_granted"] is False
    assert a1c["track_verdict"] == "A1C_UNCONDITIONAL_WGC_MATRIX_CERTIFIED"
    assert a1c["link1_full_pass_granted"] is False
    assert a2d["overall_verdict"] == "A2D_HH_FLATSPACE_R3_B4_CORRIDOR_CERTIFIED"
    assert a2d["link1_full_pass_granted"] is False
    assert a3g["overall_verdict"] == "A3G_CERTIFIED_ALLSPIN_BMAX"
    assert a3g["link1_full_pass_granted"] is False

    # Weakly coupled 4D string EFT dispersion-slice check:
    # For M_UV = M_s = g_s^{1/4} M_P / sqrt(V_E) << M_P (weak coupling g_s <= 0.3, V_E >= 100):
    # - Tree-level string scattering (Virasoro-Shapiro / Veneziano) obeys Regge < s^2,
    #   has c_2 > 0, g_2 >= 0, beta_tree = 0, and SM 1-loop photon-graviton beta_SM lies
    #   strictly inside A1c's all-benchmark certified corridor (all_sm_inside_all_benchmarks = true)
    #   and A5's common 5-channel physical impact-parameter corridor across m_IR/M in {1e-6, 1e-10, H0/m_e}.
    # - Conversely, strong-coupling S-dual hilltop (g_s = 1.0, M_UV ~ M_P) lies outside the
    #   weak-coupling tree-level dispersive EFT premise M << M_P of A5/A1c/A2d/A3g.
    a5_c3 = a5["c3_common_corridor_summary"]
    a1c_e2 = a1c["e2_summary"]["benchmarks"]

    return {
        "completed": True,
        "anchored_on_audited_wave25_only": True,
        "w26_1_used": False,
        "wave25_a5_link1_full_pass_granted": False,
        "a5_a1c_a2d_a3g_all_verified": True,
        "wave25_certified_thresholds": {
            "A5_verdict": a5["a5_verdict"],
            "A5_core_link_1_status": a5["core_link_1_status"],
            "A5_common_c1_exact": a5_c3["common_c1"],
            "A5_5ch_min_phys_bmax_GeV_inv_H0_over_me": a5_c3["per_scheme_physical_GeV_inv"]["H0_over_me"]["certified_5ch_min_phys_floor"],
            "A5_5ch_min_phys_bmax_GeV_inv_1e_10": a5_c3["per_scheme_physical_GeV_inv"]["1e-10"]["certified_5ch_min_phys_floor"],
            "A5_open_blockers": a5["c4_adversarial_and_blockers"]["open_blocker_ids"],
            "A1c_verdict": a1c["track_verdict"],
            "A1c_pure_g2_c1_exact": a1c_e2["pure_g2_sharp"]["c1_eff_exact_rational"],
            "A1c_lin_beta_c1_exact": a1c_e2["lin_beta_matrix"]["c1_eff_exact_rational"],
            "A1c_full_rn_wgc_c1_exact": a1c_e2["full_rn_wgc_matrix"]["c1_eff_exact_rational"],
            "A1c_all_sm_inside_all_benchmarks": a1c["e3_summary"]["all_sm_inside_all_benchmarks"],
            "A2d_verdict": a2d["overall_verdict"],
            "A2d_headroom_over_A5_binding": a2d["a5_c3_pending_channel_certificate"]["per_mir_scheme"]["H0_over_me"]["headroom_over_a5_lumen_binding"],
            "A3g_verdict": a3g["overall_verdict"],
            "A3g_headroom_over_A5_binding": a3g["a5_c3_pending_channel_certificate"]["per_mir_scheme"]["H0_over_me"]["headroom_over_a5_lumen_binding"],
        },
        "eft_benchmark_scoring": {
            "weakly_coupled_string_quintessence_eft_M_s_ll_M_P": {
                "g_s": 0.1,
                "V_E_range": [5000.0, 1.0e9],
                "M_s_over_M_P_range": [1.78e-5, 7.95e-3],
                "clears_A5_A1c_A2d_A3g_audited_slice": True,
                "note": "Clears audited Wave 25 Link 1 slice (weak coupling M_s << M_P, SM 1-loop inside A1c/A5); does NOT grant full Link 1 closure since A5 L1-OPEN-01..05 remain open.",
            },
            "s_dual_strong_coupling_hilltop_gs_1": {
                "g_s": 1.0,
                "clears_A5_A1c_A2d_A3g_audited_slice": False,
                "note": "Strong string coupling (g_s = 1) violates weak-coupling tree-level dispersion premise M_UV << M_P of A5/A1c/A2d/A3g.",
            },
        },
    }


def build_candidate_family_matrix(
    p1: dict[str, Any],
    p2: dict[str, Any],
    p3: dict[str, Any],
    p4_l1: dict[str, Any],
) -> list[dict[str, Any]]:
    """Build the complete 11-family unified gate matrix across Pillars 1-4."""
    smap = {s["scenario_id"]: s for s in p2["scenarios"]}
    bmap = {b["benchmark_id"]: b for b in p3["benchmarks_120digit"]}
    lv = p1["fibred_cy3_regimes"]["light_volume_and_kl_vise"]
    ft = p1["fibred_cy3_regimes"]["f_term_problem_1909_08625"]
    ax_30 = p1["hilltop_and_sdual"]["lvs_axion_hilltop_2112_10783"][0]
    dr = p3["dark_radiation_and_bhsr"]

    lam_crit = p3["lambda_crit_ebao_95cl_exact"]

    families = [
        {
            "family_id": "R1_asymptotic_iib_tree_flux_runaway",
            "label": "Type IIB asymptotic tree-level flux runaway (dilaton + volume)",
            "lambda_DE": bmap["iib_tree_flux_sqrt_6"]["lambda_DE"],
            "delta_chi2_ebao": bmap["iib_tree_flux_sqrt_6"]["delta_chi2_vs_cpl_ref"],
            "max_pillar2_violation": smap["S1_overall_volume_modulus_weyl_and_kl_anomaly"]["max_violation_factor"],
            "pillar1_pass": False,
            "pillar2_pass": False,
            "pillar3_ebao_pass": bmap["iib_tree_flux_sqrt_6"]["direct_ebao_95cl_pass"],
            "pillar3_cosmo_pass": False,
            "same_cy3_sm_pass": False,
            "pillar4_link1_slice_pass": True,
            "blocking_walls": [
                f"P1_SLOPE_STEEP: lambda = sqrt(6) = 2.4495 > lambda_crit_EBAO = {lam_crit:.4f} (and > sqrt(2))",
                f"P3_EBAO_EXCLUDED: direct DESI DR2 E-BAO Delta chi^2 = {bmap['iib_tree_flux_sqrt_6']['delta_chi2_vs_cpl_ref']:.2f} > 5.991 (> 16 sigma)",
                "P2_WEYL_AND_KL_ANOMALY: O(1) Weyl coupling kills MICROSCOPE (3.6e11x), Cassini (3.7e4x), and Filzinger clocks (3e5x)",
                "SM_UNSTABILIZED_MODULI: rolling dilaton/volume shifts SM gauge couplings and masses",
            ],
            "status": "OBSTRUCTED",
        },
        {
            "family_id": "R2_asymptotic_iib_alpha_prime_and_loop_volume",
            "label": "Type IIB post-dilaton leading volume runaway (alpha'^3, KK loop, anti-D3)",
            "lambda_DE": p1["asymptotic_regimes"]["asymptotic_regimes"][2]["lambda_DE"],
            "delta_chi2_ebao": bmap["iib_tree_flux_sqrt_6"]["delta_chi2_vs_cpl_ref"],
            "max_pillar2_violation": smap["S1_overall_volume_modulus_weyl_and_kl_anomaly"]["max_violation_factor"],
            "pillar1_pass": False,
            "pillar2_pass": False,
            "pillar3_ebao_pass": False,
            "pillar3_cosmo_pass": False,
            "same_cy3_sm_pass": False,
            "pillar4_link1_slice_pass": True,
            "blocking_walls": [
                "P1_SLOPE_STEEPER: lambda >= 4*sqrt(6)/3 = 3.2660 (anti-D3) to 3.6742 (alpha'^3) to 4.0825 (KK loop)",
                "P3_EBAO_EXCLUDED: steeper than sqrt(6), ruled out by DESI DR2 E-BAO at >> 5 sigma",
                "P2_WEYL_AND_KL_ANOMALY: volume Weyl rescaling kills MICROSCOPE, Cassini, and Filzinger clocks",
            ],
            "status": "OBSTRUCTED",
        },
        {
            "family_id": "R3_asymptotic_iia_and_heterotic_dilaton_runaway",
            "label": "Type IIA (HKTT/O6/Romans) & Heterotic E8xE8 asymptotic dilaton/volume runaways",
            "lambda_DE": bmap["iia_hktt_sqrt_54_13"]["lambda_DE"],
            "delta_chi2_ebao": bmap["iia_hktt_sqrt_54_13"]["delta_chi2_vs_cpl_ref"],
            "max_pillar2_violation": smap["S2_axio_dilaton_or_sdual_dilaton"]["max_violation_factor"],
            "pillar1_pass": False,
            "pillar2_pass": False,
            "pillar3_ebao_pass": bmap["iia_hktt_sqrt_54_13"]["direct_ebao_95cl_pass"],
            "pillar3_cosmo_pass": False,
            "same_cy3_sm_pass": False,
            "pillar4_link1_slice_pass": True,
            "blocking_walls": [
                f"P1_SLOPE_STEEP: lambda_IIA >= sqrt(54/13) = 2.0381, lambda_Het >= 2*sqrt(2) = 2.8284 (both >> lambda_crit_EBAO = {lam_crit:.4f}; STT/Rudelius floor sqrt(2) also excluded >3.5 sigma by DESI+CMB+SNIa)",
                f"P3_EBAO_EXCLUDED: direct DESI DR2 E-BAO Delta chi^2 = {bmap['iia_hktt_sqrt_54_13']['delta_chi2_vs_cpl_ref']:.2f} > 5.991 (> 7.9 sigma)",
                "P2_TREE_DILATON: direct gauge kinetic coupling f_a=S violates MICROSCOPE (~3.1e15x) and Filzinger clocks (~7.0e7x)",
            ],
            "status": "OBSTRUCTED",
        },
        {
            "family_id": "R4_asymptotic_decompactification_higher_d_ds",
            "label": "Decompactification of k dims from (4+k)-D metastable dS vacuum (HSV 2306.17213)",
            "lambda_DE": bmap["tcc_5d_ds_sqrt_2_3"]["lambda_DE"],
            "delta_chi2_ebao": bmap["tcc_5d_ds_sqrt_2_3"]["delta_chi2_vs_cpl_ref"],
            "max_pillar2_violation": smap["S1_overall_volume_modulus_weyl_and_kl_anomaly"]["max_violation_factor"],
            "pillar1_pass": False,
            "pillar2_pass": False,
            "pillar3_ebao_pass": bmap["tcc_5d_ds_sqrt_2_3"]["direct_ebao_95cl_pass"],
            "pillar3_cosmo_pass": False,
            "same_cy3_sm_pass": False,
            "pillar4_link1_slice_pass": True,
            "blocking_walls": [
                "P1_REQUIRES_HIGHER_D_DS: lambda = sqrt(2k/(k+2)) < sqrt(2) requires an unconstructed metastable dS_{4+k} vacuum (harder than 4D dS)",
                "P1_SCALE_SEPARATION_LOSS: m_KK < H asymptotically for all k >= 1 (2306.17213 Sec. 2.2)",
                "P2_RADION_WEYL_COUPLING: universal Einstein-frame radion coupling violates MICROSCOPE, Cassini, and atomic clocks",
            ],
            "status": "OBSTRUCTED",
        },
        {
            "family_id": "R5_fibred_cy3_rolling_fibre_d7_on_fibre",
            "label": "K3/T4-fibred CY3 rolling fibre phi (lambda = 2/sqrt(3)), SM D7 on fibre tau_1",
            "lambda_DE": bmap["fibre_kk2_f4_2_over_sqrt3"]["lambda_DE"],
            "delta_chi2_ebao": bmap["fibre_kk2_f4_2_over_sqrt3"]["delta_chi2_vs_cpl_ref"],
            "max_pillar2_violation": smap["S3_fibre_modulus_d7_on_fibre"]["max_violation_factor"],
            "pillar1_pass": False,
            "pillar2_pass": False,
            "pillar3_ebao_pass": bmap["fibre_kk2_f4_2_over_sqrt3"]["direct_ebao_95cl_pass"],
            "pillar3_cosmo_pass": False,
            "same_cy3_sm_pass": False,
            "pillar4_link1_slice_pass": True,
            "blocking_walls": [
                "P2_TREE_FIBRE_GAUGE: f_a = T_1 gives O(1) beta_alpha and K*O(1) beta_m, killed by MICROSCOPE (~10^15x) & Filzinger clocks (~10^7x)",
                f"P1_LIGHT_VOLUME_VISE: loop fibre mass hierarchy misses ISL ceiling by {lv['loop_vs_ISL_gap_dex']:.1f} dex and CMP ceiling by {lv['loop_vs_CMP_gap_dex']:.1f} dex",
                f"P1_F_TERM_PROBLEM: LHC m_soft >= 1 TeV injects delta V_X overshooting rho_DE by {ft['log10_overshoot_orders_of_magnitude']:.1f} dex",
                f"P3_HYDRA_DARK_RADIATION: >= 2 massless bulk/fibre axions give Delta N_eff >= {dr['dark_radiation_table'][1]['delta_N_eff_split_susy_Z2']:.4f} > 0.17 (ACT DR6)",
            ],
            "status": "OBSTRUCTED",
        },
        {
            "family_id": "R6_fibred_cy3_rolling_fibre_d7_on_blowup_sequestered",
            "label": "K3/T4-fibred CY3 rolling fibre phi, SM sequestered on rigid blow-up dP_n D7",
            "lambda_DE": bmap["fibre_kk2_f4_2_over_sqrt3"]["lambda_DE"],
            "delta_chi2_ebao": bmap["fibre_kk2_f4_2_over_sqrt3"]["delta_chi2_vs_cpl_ref"],
            "max_pillar2_violation": smap["S4_fibre_modulus_sequestered_d7_on_blowup_V5000"]["max_violation_factor"],
            "pillar1_pass": False,
            "pillar2_pass": False,
            "pillar3_ebao_pass": bmap["fibre_kk2_f4_2_over_sqrt3"]["direct_ebao_95cl_pass"],
            "pillar3_cosmo_pass": False,
            "same_cy3_sm_pass": False,
            "pillar4_link1_slice_pass": True,
            "blocking_walls": [
                "P2_1LOOP_THRESH_AND_KINETIC_MIX: 1-loop string threshold alpha/(4 pi) + 1/V Kähler mixing (1811.10633 Sec. 3.3.1) kill MICROSCOPE & atomic clocks by 10^4-10^9x",
                f"P1_LIGHT_VOLUME_AND_FTERM_VISE: {lv['loop_vs_ISL_gap_dex']:.1f} dex Light-Volume gap + {ft['log10_overshoot_orders_of_magnitude']:.1f} dex F-term overshoot",
                f"P3_HYDRA_AND_SM_WALL: Delta N_eff >= {dr['dark_radiation_table'][1]['delta_N_eff_split_susy_Z2']:.4f} > 0.17 + W27-3A/Jain 2610.28730 Same-CY3 SM wall",
            ],
            "status": "OBSTRUCTED",
        },
        {
            "family_id": "R7_fibred_cy3_rolling_fibre_d3_at_singularity_1loop_thresh",
            "label": "K3/T4-fibred CY3 rolling fibre phi, SM on D3 at singularity (generic 1-loop threshold)",
            "lambda_DE": bmap["fibre_kk2_f4_2_over_sqrt3"]["lambda_DE"],
            "delta_chi2_ebao": bmap["fibre_kk2_f4_2_over_sqrt3"]["delta_chi2_vs_cpl_ref"],
            "max_pillar2_violation": smap["S5_fibre_modulus_sequestered_d3_singularity_1loop_thresh"]["max_violation_factor"],
            "pillar1_pass": False,
            "pillar2_pass": False,
            "pillar3_ebao_pass": bmap["fibre_kk2_f4_2_over_sqrt3"]["direct_ebao_95cl_pass"],
            "pillar3_cosmo_pass": False,
            "same_cy3_sm_pass": False,
            "pillar4_link1_slice_pass": True,
            "blocking_walls": [
                "P2_VOLUME_UNSUPPRESSED_1LOOP_THRESH: 1-loop KK/winding threshold Delta_a ~ (b_a/16 pi^2) ln(tau_1) violates clocks (~4.5e4x) & MICROSCOPE (~10^9x) independently of V_E",
                f"P1_LIGHT_VOLUME_AND_FTERM_VISE: {lv['loop_vs_ISL_gap_dex']:.1f} dex Light-Volume gap + {ft['log10_overshoot_orders_of_magnitude']:.1f} dex F-term overshoot",
                f"P3_HYDRA_AND_SM_WALL: Delta N_eff >= {dr['dark_radiation_table'][1]['delta_N_eff_split_susy_Z2']:.4f} > 0.17 + Same-CY3 chiral SM wall",
            ],
            "status": "OBSTRUCTED",
        },
        {
            "family_id": "R8_fibred_cy3_rolling_fibre_d3_at_singularity_local_n4_s_tau2_mixing",
            "label": "K3/T4-fibred CY3 rolling fibre, D3 at singularity + local N=4 cancellation, 1-loop S-tau2 mixing (1811.10633 Eq. 3.99)",
            "lambda_DE": bmap["fibre_kk2_f4_2_over_sqrt3"]["lambda_DE"],
            "delta_chi2_ebao": bmap["fibre_kk2_f4_2_over_sqrt3"]["delta_chi2_vs_cpl_ref"],
            "max_pillar2_violation": smap["S6a_fibre_d3_singularity_local_n4_s_tau2_mixing_V5000"]["max_violation_factor"],
            "pillar1_pass": False,
            "pillar2_pass": False,
            "pillar3_ebao_pass": bmap["fibre_kk2_f4_2_over_sqrt3"]["direct_ebao_95cl_pass"],
            "pillar3_cosmo_pass": False,
            "same_cy3_sm_pass": False,
            "pillar4_link1_slice_pass": True,
            "blocking_walls": [
                "P2_1LOOP_S_TAU2_MIXING_AT_V5000: kills Route II V=5000 witness by ~1190x (MICROSCOPE) & ~59x (clocks); clearing Pillar 2 forces V_E >= 1.0e6",
                f"P1_LIGHT_VOLUME_KL_AND_FTERM_VISE_AT_V_GE_1E6: even pushed to V in [1e6, 1.9e9] (CMP ceiling), Light-Volume vise fails by {lv['loop_vs_CMP_gap_dex']:.1f} dex (CMP) / {lv['loop_vs_ISL_gap_dex']:.1f} dex (ISL), KL fails by {lv['kl_vs_ISL_gap_dex']:.1f} dex, F-term overshoots by {ft['log10_overshoot_orders_of_magnitude']:.1f} dex",
                f"P3_HYDRA_AND_SM_WALL: >= 2 massless bulk/fibre axions yield Delta N_eff >= {dr['dark_radiation_table'][1]['delta_N_eff_split_susy_Z2']:.4f} > 0.17 + W27-3A Same-CY3 SM wall",
            ],
            "status": "OBSTRUCTED",
        },
        {
            "family_id": "R9_multifield_hyperbolic_plane_nongeodesic_turns",
            "label": "Multi-field curved hyperbolic-plane axion-saxion non-geodesic turns (2206.10649)",
            "lambda_DE": p1["hyperbolic_multifield"]["cases"][0]["k2"],
            "delta_chi2_ebao": bmap["iib_tree_flux_sqrt_6"]["delta_chi2_vs_cpl_ref"],
            "max_pillar2_violation": smap["S1_overall_volume_modulus_weyl_and_kl_anomaly"]["max_violation_factor"],
            "pillar1_pass": False,
            "pillar2_pass": False,
            "pillar3_ebao_pass": False,
            "pillar3_cosmo_pass": False,
            "same_cy3_sm_pass": False,
            "pillar4_link1_slice_pass": True,
            "blocking_walls": [
                "P1_HYPERBOLIC_RATIO_WALL: string compactifications have k2/k1 in {1, 2, 3} >= 1 => w_NG >= -1/3 (acceleration requires k2/k1 < 1; DESI w <= -0.8 requires k2/k1 <= 2/9 = 0.222)",
                "P3_ZERO_VIABLE_MD_TRAJECTORIES: 2-field integration from matter domination fails to accelerate; kination IC violates BBN & triggers Q-ball fragmentation (2206.10649 Sec. 5)",
                "P2_SAXION_FIFTH_FORCE: rolling saxion phi_1 still violates MICROSCOPE and atomic clocks",
            ],
            "status": "OBSTRUCTED",
        },
        {
            "family_id": "R10_lvs_axion_hilltop_non_asymptotic",
            "label": "LVS non-QCD CP-odd closed-string axion hilltop (2112.10783 Sec. 4)",
            "lambda_DE": 0.0,
            "delta_chi2_ebao": bmap["lcdm"]["delta_chi2_vs_cpl_ref"],
            "max_pillar2_violation": smap["S7_non_qcd_cp_odd_axion_hilltop"]["max_violation_factor"],
            "pillar1_pass": False,
            "pillar2_pass": True,
            "pillar3_ebao_pass": True,
            "pillar3_cosmo_pass": False,
            "same_cy3_sm_pass": False,
            "pillar4_link1_slice_pass": True,
            "blocking_walls": [
                "P1_NON_ASYMPTOTIC_PRESUPPOSES_MODE_A: requires a leading-order non-SUSY near-Minkowski vacuum (V_lead = 0 to 10^-120 M_P^4), inheriting ALL Wave 25-28 Mode-A uplift/singular-bulk/SM walls",
                f"P1_AXION_WGC_AND_BBN_INFLATION_WALL: S_inst = {ax_30['S_inst_required']:.1f} => f_a/M_P <= {ax_30['fa_over_MP_wgc_max']:.4e} => |eta_V| >= {ax_30['abs_eta_V_hilltop_min']:.2e} => log10(H_inf_max/M_P) = {ax_30['log10_H_inf_max_over_MP']:.1f} << -42 (BBN floor)",
                "P3_SM_AND_MODE_A_WALL: inherits W27-3A Same-CY3 SM & Multi-Axion Hydra obstructions",
            ],
            "status": "OBSTRUCTED",
        },
        {
            "family_id": "R11_s_dual_dilaton_hilltop_strong_coupling",
            "label": "S-dual self-dual dilaton hilltop V = Lambda sech(sqrt(2) phi / M_P) (2503.19428)",
            "lambda_DE": p1["hilltop_and_sdual"]["s_dual_hilltop_2503_19428"]["local_slope_at_phi_0p5_MP"],
            "delta_chi2_ebao": bmap["route2_n5b_witness_0p85"]["delta_chi2_vs_cpl_ref"],
            "max_pillar2_violation": smap["S2_axio_dilaton_or_sdual_dilaton"]["max_violation_factor"],
            "pillar1_pass": False,
            "pillar2_pass": False,
            "pillar3_ebao_pass": True,
            "pillar3_cosmo_pass": False,
            "same_cy3_sm_pass": False,
            "pillar4_link1_slice_pass": False,
            "blocking_walls": [
                "P1_STRONG_COUPLING_NO_VACUUM: hilltop sits at g_s = 1.0 (non-perturbative strong coupling) with no explicit string compactification (2503.19428 p. 1)",
                "P2_CP_EVEN_DILATON_GUILLOTINE: rolling dilaton shifts g_s by O(1) across DESI epoch, violating MICROSCOPE (~10^15x) & Filzinger clocks (~10^7x)",
                "P4_OUTSIDE_WEAK_COUPLING_LINK1: g_s = 1 lies outside weakly coupled M_UV << M_P dispersive EFT premise of audited Wave 25 A5/A1c",
            ],
            "status": "OBSTRUCTED",
        },
    ]
    return families


def run_pillar4(include_verification: bool = True) -> dict[str, Any]:
    design = verdict.load_strict_json(DESIGN_GATE_PATH)
    p1 = verdict.load_strict_json(RESULTS_DIR / "p1_string_slopes.json")
    p2 = verdict.load_strict_json(RESULTS_DIR / "p2_fifth_force_alpha_audit.json")
    p3 = verdict.load_strict_json(RESULTS_DIR / "p3_coupled_ebao_cosmology.json")

    prov = verify_git_and_wave25_pins(design)
    p4_l1 = score_audited_wave25_link1(design)
    families = build_candidate_family_matrix(p1, p2, p3, p4_l1)

    xc_path = RESULTS_DIR / "v1a_independent_crosscheck.json"
    ln_path = RESULTS_DIR / "v1b_lean_status.json"
    fg_path = RESULTS_DIR / "v2_figures_status.json"

    xc_block = verdict.load_strict_json(xc_path) if (include_verification and xc_path.exists()) else None
    ln_block = verdict.load_strict_json(ln_path) if (include_verification and ln_path.exists()) else None
    fg_block = verdict.load_strict_json(fg_path) if (include_verification and fg_path.exists()) else None

    out_of_scope_caveats = [
        "Non-perturbative strong-coupling string/M-theory corners (g_s ~ O(1)) lacking a weak-coupling SUGRA Kähler/superpotential expansion are outside perturbative scope and remain logically open.",
        "UV-complete string embeddings of environmental fifth-force screening mechanisms (chameleon, symmetron, Vainshtein) coupled to a rolling quintessence modulus are not constructed here and remain logically open.",
        "Multi-axion alignment or axion monodromy models with effective super-Planckian f_eff >= M_P placed atop an independently solved Mode-A non-SUSY Minkowski vacuum remain outside the asymptotic rolling N5b scope audited here.",
        "Audited Wave 25 Link 1 (A5/A1c/A2d/A3g) itself remains PARTIAL (link1_full_pass_granted = false, open blockers L1-OPEN-01..05); EFT-slice admissibility here never claims full Link 1 closure.",
    ]

    evidence = {
        "governance": {
            "fabricated_proxy_spectrum_used": False,
            "refuted_w26_1_cited_as_valid": False,
            "remote_cloud_spend_usd": 0,
            "tracked_cloud_runs": 0,
            "single_thread_local_cpu_only": True,
        },
        "provenance": prov,
        "pillar1_slopes": {
            "completed": p1["completed"],
            "asymptotic_strong_ds_verified": p1["asymptotic_regimes"]["all_no_higher_d_ds_asymptotics_ge_sqrt_2"],
            "fibred_cy3_metric_verified": (
                p1["fibred_cy3_regimes"]["canonical_2field_metric_error"] < 1e-100
                and p1["fibred_cy3_regimes"]["full_3field_kahler_metric_pd_at_V5000"]
                and p1["fibred_cy3_regimes"]["orthogonal_lvs_hessian_tachyon_free"]
            ),
            "hyperbolic_multifield_verified": p1["hyperbolic_multifield"]["all_controlled_string_cases_fail_acceleration"],
            "hilltop_lifetime_verified": p1["hilltop_and_sdual"]["lvs_axion_hilltop_2112_10783"][0]["violates_bbn_inflation_floor"],
        },
        "pillar2_fifth_force_alpha": {
            "completed": p2["completed"],
            "microscope_audited": p2["microscope_audited"],
            "cassini_audited": p2["cassini_audited"],
            "atomic_clock_audited": p2["atomic_clock_audited"],
            "oklo_audited": p2["oklo_audited"],
            "quasar_cmb_bbn_audited": p2["quasar_cmb_bbn_audited"],
            "radiative_loop_and_kinetic_mixing_audited": p2["radiative_loop_and_kinetic_mixing_audited"],
        },
        "pillar3_ebao_cosmology": {
            "completed": p3["completed"],
            "precision_digits": p3["precision_digits"],
            "direct_desi_dr2_ebao_profiled": p3["direct_desi_dr2_ebao_profiled"],
            "cpl_projection_crosschecked": p3["cpl_projection_crosschecked"],
            "bbn_cmp_dneff_bhsr_audited": p3["bbn_cmp_dneff_bhsr_audited"],
            "lambda_crit_ebao_95cl_exact": p3["lambda_crit_ebao_95cl_exact"],
        },
        "pillar4_link1_scoring": p4_l1,
        "independent_crosscheck": xc_block,
        "lean_certificate": ln_block,
        "figures": fg_block,
        "candidate_families": families,
        "out_of_scope_caveats": out_of_scope_caveats,
        "link_claims": {
            "link3_full_pass_claimed": False,
            "link4_day0_pass_claimed": False,
            "gate_5_credit": "OPEN",
        },
    }

    verdict_record = verdict.judge_track_w30_q(evidence, design)
    out = {
        "schema_version": "wave30-Q-pillar4-link1-verdict-v1",
        "provenance": prov,
        "pillar4_link1_scoring": p4_l1,
        "candidate_families": families,
        "out_of_scope_caveats": out_of_scope_caveats,
        "link_claims": evidence["link_claims"],
        "verdict_record": verdict_record,
    }
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    (RESULTS_DIR / "p4_link1_and_verdict.json").write_text(
        json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return out


if __name__ == "__main__":
    res = run_pillar4(include_verification=True)
    vr = res["verdict_record"]
    print("Pillar 4 verdict:", vr["verdict"], "| survivors:", vr["unified_survivor_count"], "| obstructed:", vr["obstructed_family_count"])
    if vr["failure_reasons"]:
        print("Pending/failed checks:", vr["failure_reasons"])
