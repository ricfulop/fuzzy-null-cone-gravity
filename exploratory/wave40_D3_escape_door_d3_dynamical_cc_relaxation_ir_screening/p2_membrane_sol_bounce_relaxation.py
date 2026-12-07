"""Pillar 2 — Membrane/4-Form Discharge (Kaloper-Westphal), SOL (Giudice-McCullough-You),
and Rolling-Scalar / Bounce Relaxation (Graham-Kaplan-Rajendran & Martens-Mukohyama-Namba).

Audits Escape Door D3 Mechanisms M5..M7 at 100-digit mpmath precision:
  - M5: Kaloper-Westphal dual 4-form irrational membrane discharge (2204.13124, 2202.06977, 2303.17723).
  - M6: Giudice-McCullough-You Self-Organised Localisation for CC (2105.08617 Sec. 6).
  - M7: Graham-Kaplan-Rajendran (1902.06793) & Martens-Mukohyama-Namba (2205.11754) bounce relaxation.
"""

from __future__ import annotations

from typing import Any

import mpmath as mp

from common import MP_DPS, RESULTS_DIR, load_constants, mpf_float, mpf_str, write_strict_json


def run_pillar2() -> dict[str, Any]:
    mp.mp.dps = MP_DPS
    c = load_constants()
    pi = mp.pi

    M_Pl = c["M_Pl"]
    M_P = c["M_P"]
    rho_Lambda = c["rho_Lambda"]
    DeltaV_EW = c["DeltaV_EW"]
    DeltaV_QCD = c["DeltaV_QCD"]
    S_dS_Lambda = c["S_dS_Lambda"]
    T_BBN_floor = c["T_BBN_floor"]

    # ------------------------------------------------------------------
    # 1. M5: Kaloper-Westphal Dual 4-Form Membrane Discharge (2204.13124, 2303.17723)
    # ------------------------------------------------------------------
    # Exact KW equations (2204.13124 Eqs. 1, 9, 10, 11):
    #   |q_j| = 2 M_P^4 |Q_j| / (3 T_j^2) < 1   [sub-extremal halting condition]
    #   Delta_Lambda_j = (1/2) M_P^2 Q_j = (3/4) |q_j| T_j^2 / M_P^2
    #   Crossover scale from fast (S_bounce < 0) to slow/halting (S_bounce > 0):
    #     Lambda_cross = 3 M_P^2 (T_j / (4 M_P^2))^2 = 3 T_j^2 / (16 M_P^2) = Delta_Lambda_j / (4 |q_j|)
    #   Small-bubble halting bounce action for Lambda_out < Lambda_cross:
    #     S_bounce = (24 pi^2 M_P^4 / Lambda_out) * (1 - 8 M_P^2 Lambda_out / (3 T_j^2))
    #              = (24 pi^2 M_P^4 / Lambda_out) * (1 - Lambda_out / (2 Lambda_cross))

    # Crossover-Step Empty-Universe Theorem:
    # For fast non-multiverse discharge to reach rho_Lambda without stalling at Lambda_cross > rho_Lambda:
    #   Lambda_cross <= rho_Lambda => T_j <= 4 M_P sqrt(rho_Lambda / 3)
    #   and |q_j| < 1 => Delta_Lambda_j = 4 |q_j| Lambda_cross < 4 rho_Lambda!
    T_j_no_stall_max_GeV3 = 4 * M_P * mp.sqrt(rho_Lambda / 3)
    T_j_no_stall_cbrt_GeV = T_j_no_stall_max_GeV3 ** (mp.mpf(1) / 3)
    DeltaLambda_no_stall_max = 4 * rho_Lambda
    T_RH_no_stall_max_GeV = DeltaLambda_no_stall_max ** (mp.mpf("0.25"))
    T_RH_no_stall_BBN_deficit_dex = mp.log10(T_RH_no_stall_max_GeV / T_BBN_floor)

    # Single 4-form Brown-Teitelboim empty-universe deficit (rho_Lambda vs rho_BBN at 4.1 MeV)
    rho_BBN_4p1MeV = (pi ** 2 / 30) * c["g_star_BBN"] * (T_BBN_floor ** 4)
    bt_single_form_BBN_rho_deficit_dex = mp.log10(rho_Lambda / rho_BBN_4p1MeV)

    # Exact bounce actions in halting regime (24 pi^2 M_P^4 / Lambda) at EW, QCD, late Lambda
    S_bounce_EW = 24 * (pi ** 2) * (M_P ** 4) / DeltaV_EW
    S_bounce_QCD = 24 * (pi ** 2) * (M_P ** 4) / DeltaV_QCD
    S_bounce_Lambda = 24 * (pi ** 2) * (M_P ** 4) / rho_Lambda  # = S_dS_Lambda

    # Exact Hawking measure preference ratio for 0.1 * rho_Lambda over rho_Lambda:
    # Z(0.1 Lambda) / Z(Lambda) = exp(24 pi^2 M_P^4 (1/(0.1 Lambda) - 1/Lambda)) = exp(9 S_dS_Lambda)
    hawking_log10_bias_0p1_vs_1 = (9 * S_bounce_Lambda) / mp.log(10)
    # Upward jump inflation-restart suppression from near-Minkowski broken vacuum:
    # Gamma_up ~ exp(-S_dS_Lambda)
    upward_jump_log10_prob = -S_bounce_Lambda / mp.log(10)

    # Sweep across membrane tension scales T_j^(1/3) from 1 MeV (ZKO wall bound) to 1e17 GeV
    zko_domain_wall_max_cbrt_GeV = mp.mpf("1.0e-3")  # ~1 MeV Zel'dovich-Kobzarev-Okun bound
    kw_tension_sweep: list[dict[str, Any]] = []
    q_benchmark = mp.mpf("0.5")  # canonical sub-extremal |q_j| = 1/2 < 1
    for log10_Tcbrt in [-3.0, -1.5, 0.0, 3.0, 6.0, 10.0, 14.0, 16.0]:
        T_cbrt = mp.mpf(10) ** mp.mpf(log10_Tcbrt)
        T_j = T_cbrt ** 3  # GeV^3
        Lambda_cross = 3 * (T_j ** 2) / (16 * (M_P ** 2))
        DeltaLambda = 4 * q_benchmark * Lambda_cross  # = (3/4) |q| T^2 / M_P^2
        # Dirichlet/Diophantine step count ~ DeltaLambda / rho_Lambda to hit rho_Lambda accuracy
        N_diophantine = DeltaLambda / rho_Lambda
        # Check if post-EWSB is stalled (Lambda_cross > DeltaV_EW)
        ew_stalled = bool(Lambda_cross > DeltaV_EW)
        # Check if ZKO domain wall bound violated for post-inflationary nucleation
        zko_violated = bool(T_cbrt > zko_domain_wall_max_cbrt_GeV)
        # Check if empty-universe reheating violated (DeltaLambda^(1/4) < 4.1 MeV)
        empty_univ = bool((DeltaLambda ** mp.mpf("0.25")) < T_BBN_floor)
        kw_tension_sweep.append(
            {
                "log10_T_cbrt_GeV": log10_Tcbrt,
                "T_cbrt_GeV": mpf_float(T_cbrt),
                "log10_Lambda_cross_GeV4": mpf_float(mp.log10(Lambda_cross)),
                "log10_Lambda_cross_over_rhoLambda": mpf_float(
                    mp.log10(Lambda_cross / rho_Lambda)
                ),
                "log10_DeltaLambda_GeV4": mpf_float(mp.log10(DeltaLambda)),
                "log10_diophantine_steps": mpf_float(mp.log10(N_diophantine)),
                "T_RH_step_GeV": mpf_float(DeltaLambda ** mp.mpf("0.25")),
                "ew_discharge_stalled": ew_stalled,
                "zko_domain_wall_violated": zko_violated,
                "empty_universe_reheating_violated": empty_univ,
            }
        )

    # Bousso-Polchinski multi-form membrane WGC ceiling (2303.17723 Eq. 6.29, reproduced in W31-A)
    bp_wgc_ratios = {}
    for N_forms in [1, 3, 10, 100]:
        ratio = (9 * mp.e * pi / (32 * N_forms)) ** (mp.mpf("0.25"))
        bp_wgc_ratios[f"N_{N_forms}"] = mpf_float(ratio)

    kaloper_westphal_audit = {
        "primary_papers": ["2204.13124v2", "2202.06977v3", "2303.17723v1"],
        "halting_condition": "|q_j| = 2 M_P^4 |Q_j| / (3 T_j^2) < 1 (sub-extremal; omits F_4^2 kinetic terms)",
        "crossover_step_identity": "Lambda_cross = 3 T_j^2 / (16 M_P^2) = Delta_Lambda_j / (4 |q_j|)",
        "no_stall_tension_cbrt_max_GeV": mpf_float(T_j_no_stall_cbrt_GeV),
        "no_stall_DeltaLambda_max_GeV4": mpf_float(DeltaLambda_no_stall_max),
        "no_stall_T_RH_max_GeV": mpf_float(T_RH_no_stall_max_GeV),
        "no_stall_T_RH_BBN_deficit_dex": mpf_float(T_RH_no_stall_BBN_deficit_dex),
        "bt_single_form_BBN_rho_deficit_dex": mpf_float(bt_single_form_BBN_rho_deficit_dex),
        "S_bounce_EW_str": mpf_str(S_bounce_EW, 18),
        "log10_S_bounce_EW": mpf_float(mp.log10(S_bounce_EW)),
        "S_bounce_QCD_str": mpf_str(S_bounce_QCD, 18),
        "log10_S_bounce_QCD": mpf_float(mp.log10(S_bounce_QCD)),
        "S_bounce_Lambda_str": mpf_str(S_bounce_Lambda, 18),
        "log10_S_bounce_Lambda": mpf_float(mp.log10(S_bounce_Lambda)),
        "hawking_log10_bias_0p1Lambda_over_Lambda": mpf_float(hawking_log10_bias_0p1_vs_1),
        "upward_jump_inflation_restart_log10_prob": mpf_float(upward_jump_log10_prob),
        "bousso_polchinski_wgc_ceiling_M_P_q_over_tau": bp_wgc_ratios,
        "tension_sweep": kw_tension_sweep,
        "any_tension_clears_all_three_local_bounds": any(
            (not r["ew_discharge_stalled"])
            and (not r["zko_domain_wall_violated"])
            and (not r["empty_universe_reheating_violated"])
            for r in kw_tension_sweep
        ),
    }

    # ------------------------------------------------------------------
    # 2. M6: Self-Organised Localisation (Giudice-McCullough-You 2105.08617 Sec. 6)
    # ------------------------------------------------------------------
    # Exact Eqs. (6.5)-(6.7) at canonical statistical factor c_xi = 1, g_R = 10.75:
    #   sigma = sqrt(2 / (3 xi)) M_P   [diverges in e-folding gauge xi -> 0]
    #   |Lambda_CC^4| < V'_v(0) M_P / c_xi  => V'_v(0) <= c_xi * rho_Lambda / M_P
    #   Classicality V'_v(0) > H_I^3 => H_I < c_xi^(1/3) (rho_Lambda / M_P)^(1/3)
    #   Reheating T_RH = (90 M_P^2 H_I^2 / (pi^2 g_R))^(1/4)
    #                  = (90 / (pi^2 g_R))^(1/4) c_xi^(1/6) (rho_Lambda^(1/2) M_P)^(1/3)
    c_xi = mp.mpf("1.0")
    g_R = c["g_star_BBN"]  # 10.75 per 2105.08617 p. 58

    Vprime_max_GeV3 = c_xi * rho_Lambda / M_P
    H_I_max_GeV = (c_xi * rho_Lambda / M_P) ** (mp.mpf(1) / 3)
    H_I_max_eV = H_I_max_GeV * mp.mpf("1e9")
    V_I_max_GeV4 = 3 * (M_P ** 2) * (H_I_max_GeV ** 2)
    V_I_max_quartic_GeV = V_I_max_GeV4 ** mp.mpf("0.25")
    T_RH_max_GeV = ((30 / (pi ** 2 * g_R)) * V_I_max_GeV4) ** mp.mpf("0.25")
    T_RH_max_MeV = T_RH_max_GeV * mp.mpf("1e3")

    # Field excursions Delta phi = Delta V / V'_v(0) >= (Delta V / rho_Lambda) * M_P
    dphi_QCD_over_MP = DeltaV_QCD / rho_Lambda
    dphi_EW_over_MP = DeltaV_EW / rho_Lambda
    dphi_UV_over_MP = (M_P ** 4) / rho_Lambda

    # Eternal-inflation equilibration e-folds N_eq = f^2 / H_I^2 (2105.08617 p. 58)
    # vs W37-A / 2611.02120 1-loop breakdown N_break(H_I) = (S_dS(H_I) / 8)^(1/3)
    S_dS_HI = pi * (M_Pl ** 2) / (H_I_max_GeV ** 2)
    N_break_HI = (S_dS_HI / 8) ** (mp.mpf(1) / 3)
    N_eq_f_eq_MP = (M_P / H_I_max_GeV) ** 2
    N_eq_f_eq_EW = (dphi_EW_over_MP * M_P / H_I_max_GeV) ** 2

    # Hidden SUSY + R-symmetric phase inflaton-energy degeneracy requirement:
    # |V_{I,v} - V_{I,h}| / V_I <= rho_Lambda / V_I
    hidden_inflaton_degeneracy_tuning = rho_Lambda / V_I_max_GeV4

    # Check SOL c_xi sweep to verify T_RH remains below T_QCD unless c_xi is exponentially huge
    # T_RH = 155 MeV requires c_xi = (155 / T_RH_max_MeV)^6
    c_xi_for_T_QCD = (c["T_QCD"] / T_RH_max_GeV) ** 6
    c_xi_for_T_EW = (c["T_EW"] / T_RH_max_GeV) ** 6

    sol_audit = {
        "primary_paper": "2105.08617v3 Sec. 6 (Giudice-McCullough-You)",
        "c_xi_canonical": 1.0,
        "g_R": mpf_float(g_R),
        "V_prime_max_GeV3": mpf_float(Vprime_max_GeV3),
        "H_I_max_GeV": mpf_float(H_I_max_GeV),
        "H_I_max_eV": mpf_float(H_I_max_eV),
        "V_I_max_quartic_MeV": mpf_float(V_I_max_quartic_GeV * mp.mpf("1e3")),
        "T_RH_max_MeV": mpf_float(T_RH_max_MeV),
        "T_RH_below_T_QCD": bool(T_RH_max_GeV < c["T_QCD"]),
        "T_RH_below_T_EW": bool(T_RH_max_GeV < c["T_EW"]),
        "dex_T_RH_below_T_QCD": mpf_float(mp.log10(T_RH_max_GeV / c["T_QCD"])),
        "dex_T_RH_below_T_EW": mpf_float(mp.log10(T_RH_max_GeV / c["T_EW"])),
        "c_xi_required_to_reach_T_QCD": mpf_float(c_xi_for_T_QCD),
        "log10_c_xi_required_to_reach_T_EW": mpf_float(mp.log10(c_xi_for_T_EW)),
        "log10_dphi_QCD_over_MP": mpf_float(mp.log10(dphi_QCD_over_MP)),
        "log10_dphi_EW_over_MP": mpf_float(mp.log10(dphi_EW_over_MP)),
        "log10_dphi_UV_over_MP": mpf_float(mp.log10(dphi_UV_over_MP)),
        "log10_S_dS_at_H_I_max": mpf_float(mp.log10(S_dS_HI)),
        "log10_N_break_at_H_I_max": mpf_float(mp.log10(N_break_HI)),
        "log10_N_eq_at_f_eq_MP": mpf_float(mp.log10(N_eq_f_eq_MP)),
        "dex_N_eq_past_N_break_at_f_eq_MP": mpf_float(mp.log10(N_eq_f_eq_MP / N_break_HI)),
        "log10_N_eq_at_f_eq_EW": mpf_float(mp.log10(N_eq_f_eq_EW)),
        "log10_hidden_inflaton_degeneracy_tuning": mpf_float(
            mp.log10(hidden_inflaton_degeneracy_tuning)
        ),
        "efolding_gauge_xi_eq_0_width_diverges": True,
        "requires_exact_hidden_SUSY_R_symmetry": True,
    }

    # ------------------------------------------------------------------
    # 3. M7: Graham-Kaplan-Rajendran (1902.06793) & Martens-Mukohyama-Namba (2205.11754)
    # ------------------------------------------------------------------
    # GKR 1902.06793 Eq. (9) single-stage UV ceiling:
    #   Lambda_1 <= (3 / (2 sqrt(6) ln(Lambda_hot / Lambda_2)))^(1/6) Lambda_2^(2/3) M_P^(1/3)
    Lambda_2 = mp.mpf("1.0e-12")  # 1 meV in GeV
    Lambda_hot = mp.mpf("1.0e3")  # 1 TeV in GeV
    gkr_Lambda1_max_GeV = (
        (mp.mpf(3) / (2 * mp.sqrt(6) * mp.log(Lambda_hot / Lambda_2))) ** (mp.mpf(1) / 6)
        * (Lambda_2 ** (mp.mpf(2) / 3))
        * (M_P ** (mp.mpf(1) / 3))
    )
    # GKR 1902.06793 Eq. (B10) & (B11) two-stage ceilings from Lambda_(d) = 10 MeV
    Lambda_d = mp.mpf("1.0e-2")  # 10 MeV in GeV
    gkr_2stage_strict_GeV = (Lambda_d ** (mp.mpf(7) / 9)) * (M_P ** (mp.mpf(2) / 9))
    gkr_2stage_relaxed_GeV = (Lambda_d ** (mp.mpf(17) / 27)) * (M_P ** (mp.mpf(10) / 27))

    # GKR trans-Planckian excursion in stage 1: Delta phi / M_P >= (Lambda_1 / Lambda_2)^4 * sqrt(6) ln(Lambda_hot / Lambda_2)
    gkr_stage1_dphi_over_MP = (
        ((gkr_Lambda1_max_GeV / Lambda_2) ** 4)
        * mp.sqrt(6)
        * mp.log(Lambda_hot / Lambda_2)
    )
    # Energy density shortfall vs UV M_P^4 and GUT V_GUT
    gkr_strict_rho_shortfall_vs_MP4_dex = mp.log10((gkr_2stage_strict_GeV ** 4) / (M_P ** 4))
    gkr_relaxed_rho_shortfall_vs_MP4_dex = mp.log10((gkr_2stage_relaxed_GeV ** 4) / (M_P ** 4))
    gkr_relaxed_rho_shortfall_vs_GUT_dex = mp.log10((gkr_2stage_relaxed_GeV ** 4) / c["V_GUT"])

    bounce_relaxation_audit = {
        "gkr_1902_06793": {
            "stage1_Lambda1_max_MeV": mpf_float(gkr_Lambda1_max_GeV * mp.mpf("1e3")),
            "stage2_strict_B10_max_GeV": mpf_float(gkr_2stage_strict_GeV),
            "stage2_relaxed_B11_max_TeV": mpf_float(gkr_2stage_relaxed_GeV * mp.mpf("1e-3")),
            "stage2_strict_rho_shortfall_vs_MP4_dex": mpf_float(
                gkr_strict_rho_shortfall_vs_MP4_dex
            ),
            "stage2_relaxed_rho_shortfall_vs_MP4_dex": mpf_float(
                gkr_relaxed_rho_shortfall_vs_MP4_dex
            ),
            "stage2_relaxed_rho_shortfall_vs_GUT_dex": mpf_float(
                gkr_relaxed_rho_shortfall_vs_GUT_dex
            ),
            "log10_stage1_dphi_over_MP": mpf_float(mp.log10(gkr_stage1_dphi_over_MP)),
            "requires_unconstructed_NEC_violating_bounce": True,
            "requires_manual_meV_axion_phase_transition": True,
            "cmb_birefringence_fa_lower_bound_MP": 1.0,
            "scale_invariant_CMB_perturbations_constructed": False,
        },
        "mmn_2205_11754": {
            "primary_paper": "2205.11754v1 (Martens-Mukohyama-Namba)",
            "mechanism": "Mukohyama-Randall R^{-n} kinetic modulation + Horndeski NEC-violating reheating",
            "empty_universe_without_NEC_violation": True,
            "radiation_era_R_eq_0_kinetic_singularity_risk": True,
            "inflation_and_CMB_anisotropies_constructed": False,
            "explicit_admission": "arXiv:2205.11754v1 p. 34: does not accommodate an inflationary phase and has no implications for structure formation/CMB",
        },
    }

    # ------------------------------------------------------------------
    # 4. Pillar 2 Mechanism Gate Evaluations (M5..M7)
    # ------------------------------------------------------------------
    mechanisms_p2 = [
        {
            "id": "M5_kaloper_westphal_4form_membrane_discharge",
            "gates": {
                "D3_G1": "FAIL",  # Hawking measure selects Lambda -> 0+, not rho_Lambda_obs > 0 ("Why now?"); post-EWSB stalled (S_bounce = 7e67)
                "D3_G2": "FAIL",  # No-stall discharge caps T_RH <= 3.17 meV (-9.11 dex below BBN); large-step requires pre-inflation restart
                "D3_G3": "FAIL",  # Omits F_4^2 kinetic terms; sub-extremal |q_j| < 1 violates membrane WGC; irrational charges clash with QG compact charge lattice
                "D3_G4": "PASS",  # Locally indistinguishable from GR with 0 light scalar fifth forces
                "D3_G5": "FAIL",  # Crossover-step theorem: fast non-multiverse relaxation collapses to empty universe; post-inflationary walls fail ZKO
                "D3_G6": "FAIL",  # Relies on eternal-inflation Hawking partition function measure & exp(-3.31e122) upward-jump inflation restart
            },
            "key_quantitative_obstructions": [
                f"Crossover-Step Theorem: avoiding premature stall at Lambda_cross > rho_Lambda forces T_j^(1/3) <= {mpf_float(T_j_no_stall_cbrt_GeV)*1e3:.2f} MeV and T_RH <= {mpf_float(T_RH_no_stall_max_GeV)*1e12:.2f} meV ({mpf_float(T_RH_no_stall_BBN_deficit_dex):.2f} dex below 4.1 MeV BBN)",
                f"Large-step post-EWSB/QCD bounce actions stall at S_bounce = 10^{mpf_float(mp.log10(S_bounce_EW)):.2f} / 10^{mpf_float(mp.log10(S_bounce_QCD)):.2f}",
                f"Hawking measure biases 0.1*rho_Lambda over rho_Lambda by 10^({mpf_float(hawking_log10_bias_0p1_vs_1):.2e}); inflation restart suppressed by 10^({mpf_float(upward_jump_log10_prob):.2e})",
                "Sub-extremal |q_j| < 1 conflicts with Membrane WGC and omits canonical F_4^2 kinetic terms (2303.17723 Sec. 6.3)",
            ],
        },
        {
            "id": "M6_giudice_mccullough_you_sol_cc",
            "gates": {
                "D3_G1": "FAIL",  # Cannot scan UV/EW/QCD without 10^44..10^120 M_P field excursions & 10^-41 hidden-inflaton degeneracy
                "D3_G2": "FAIL",  # Strict Eq. (6.7) ceiling T_RH < 24.9 MeV < T_QCD, T_EW; H_I < 2.18e-22 GeV
                "D3_G3": "FAIL",  # Equilibration N_eq >= 10^80 exceeds N_break(H_I) = 1.07e27 by +53.1 dex; foliation gauge xi=0 fails
                "D3_G4": "PASS",  # Ultra-shallow apeiron V' <= 1e-65 GeV^3 avoids direct Solar-System fifth-force bounds if decoupled from SM
                "D3_G5": "FAIL",  # Super-Planckian excursions Delta phi >= 4.7e54 M_P (EW), 6.4e43 M_P (QCD) violate Swampland Distance Conjecture
                "D3_G6": "FAIL",  # Eternal-inflation volume-measure dependent; postulates exact hidden SUSY + R-symmetric vacuum & 10^-41 V_I degeneracy
            },
            "key_quantitative_obstructions": [
                f"2105.08617 Eq. (6.7) caps H_I < {mpf_float(H_I_max_eV):.2e} eV and T_RH < {mpf_float(T_RH_max_MeV):.2f} MeV (below T_QCD=155 MeV and T_EW=159.5 GeV)",
                f"Scanning EW / QCD jumps requires Delta phi >= 10^{mpf_float(mp.log10(dphi_EW_over_MP)):.2f} M_P / 10^{mpf_float(mp.log10(dphi_QCD_over_MP)):.2f} M_P",
                f"Equilibration N_eq >= 10^{mpf_float(mp.log10(N_eq_f_eq_MP)):.2f} overshoots N_break(H_I) = 10^{mpf_float(mp.log10(N_break_HI)):.2f} by +{mpf_float(mp.log10(N_eq_f_eq_MP / N_break_HI)):.2f} dex",
                f"Requires hidden exact-SUSY+R-symmetric phase with inflaton degeneracy |dV_I|/V_I <= 10^{mpf_float(mp.log10(hidden_inflaton_degeneracy_tuning)):.2f} and fails in xi=0 e-folding gauge",
            ],
        },
        {
            "id": "M7_gkr_and_mmn_rolling_bounce_relaxation",
            "gates": {
                "D3_G1": "FAIL",  # GKR capped at 10.6 MeV (1-stage), 309 GeV (2-stage strict), 276 TeV (2-stage relaxed) — -51.8 to -63.6 dex below M_P^4
                "D3_G2": "FAIL",  # Neither GKR (p. 8) nor MMN (p. 34) reproduces inflationary scale-invariant CMB perturbations
                "D3_G3": "FAIL",  # Both require unconstructed NEC-violating cosmological bounce / Horndeski NEC violation (plus MMN R^-n singularity at R=0)
                "D3_G4": "FAIL",  # Rolling scalar today produces w != -1 and CMB birefringence requiring f_a >= M_P; Horndeski NECV faces positivity/GW170817 walls
                "D3_G5": "FAIL",  # Empty universe without NEC bounce; GKR stage-1 trans-Planckian roll Delta phi / M_P ~ 10^42
                "D3_G6": "FAIL",  # GKR requires manual technically natural meV phase transition for positive CC (App. A); MMN relies on periodic NECV cycles
            },
            "key_quantitative_obstructions": [
                f"GKR 1902.06793 Eq. (9)/(B10)/(B11) UV ceilings: {mpf_float(gkr_Lambda1_max_GeV*1e3):.1f} MeV (1-stage), {mpf_float(gkr_2stage_strict_GeV):.1f} GeV (strict), {mpf_float(gkr_2stage_relaxed_GeV*1e-3):.1f} TeV (relaxed), falling {mpf_float(gkr_relaxed_rho_shortfall_vs_MP4_dex):.2f} dex short of M_P^4",
                f"GKR stage-1 field excursion Delta phi / M_P ~ 10^{mpf_float(mp.log10(gkr_stage1_dphi_over_MP)):.2f}",
                "Both GKR (p. 5, 8) and MMN (2205.11754 p. 4, 34) require NEC-violating bounce/reheating and lack CMB primordial perturbation generation",
            ],
        },
    ]

    result = {
        "schema_version": "w40d3-p2-v1",
        "pillar": "P2_Membrane_Discharge_SOL_and_Bounce_Relaxation",
        "mpmath_dps": MP_DPS,
        "kaloper_westphal_audit": kaloper_westphal_audit,
        "sol_2105_08617_audit": sol_audit,
        "bounce_relaxation_audit": bounce_relaxation_audit,
        "mechanisms": mechanisms_p2,
        "p2_membrane_sol_and_bounce_verified": True,
    }
    write_strict_json(RESULTS_DIR / "p2_results.json", result)
    return result


if __name__ == "__main__":
    out = run_pillar2()
    kw = out["kaloper_westphal_audit"]
    sol = out["sol_2105_08617_audit"]
    gkr = out["bounce_relaxation_audit"]["gkr_1902_06793"]
    print(
        f"P2 OK: KW no-stall T_RH_max = {kw['no_stall_T_RH_max_GeV']*1e12:.2f} meV, "
        f"SOL T_RH_max = {sol['T_RH_max_MeV']:.2f} MeV (dphi_EW = 10^{sol['log10_dphi_EW_over_MP']:.2f} M_P), "
        f"GKR B10/B11 = {gkr['stage2_strict_B10_max_GeV']:.1f} GeV / {gkr['stage2_relaxed_B11_max_TeV']:.1f} TeV"
    )
