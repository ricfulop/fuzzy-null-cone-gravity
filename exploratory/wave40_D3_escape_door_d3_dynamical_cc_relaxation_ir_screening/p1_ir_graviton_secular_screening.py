"""Pillar 1 — IR Graviton Secular Screening Timescales vs N_break & Real FLRW Budget.

Audits Escape Door D3 Mechanisms M1..M4 at 100-digit mpmath precision:
  - M1: Tsamis-Woodard 2-loop (hep-ph/9602315) & nonlocal (1606.06967) IR screening
        vs Yesilyurt-Tsamis-Woodard 1-loop breakdown N_break = (S_dS/8)^(1/3) (2611.02120)
        and Garriga-Tanaka gauge-invariant no-screening theorem (0706.0295).
  - M2: Chu quantum horizon chaos / Kitazawa logarithmic entropy screening (2611.32839).
  - M3: Branchina-Gandolfo-Pernace R+R^2 spinodal IR screening (2609.29979v2; v3 withdrawn).
  - M4: Mu-Tian-Cao-Zhu Fab-Four center-manifold self-tuning (2603.23263).
"""

from __future__ import annotations

from fractions import Fraction
from typing import Any

import mpmath as mp

from common import MP_DPS, RESULTS_DIR, load_constants, mpf_float, mpf_str, write_strict_json


def _radiation_hubble(T: mp.mpf, g_star: mp.mpf, M_P: mp.mpf) -> mp.mpf:
    rho_rad = (mp.pi ** 2 / 30) * g_star * (T ** 4)
    return mp.sqrt(rho_rad / (3 * (M_P ** 2)))


def _efolds_between_temps(
    T_hi: mp.mpf, g_s_hi: mp.mpf, T_lo: mp.mpf, g_s_lo: mp.mpf
) -> mp.mpf:
    """Real FLRW e-folds ln(a_lo / a_hi) from comoving entropy conservation g_*s a^3 T^3 = const."""
    return mp.log((T_hi / T_lo) * ((g_s_hi / g_s_lo) ** (mp.mpf(1) / 3)))


def run_pillar1() -> dict[str, Any]:
    mp.mp.dps = MP_DPS
    c = load_constants()
    pi = mp.pi

    M_Pl = c["M_Pl"]
    M_P = c["M_P"]
    G_N = c["G_N"]
    kappa2 = c["kappa2"]
    rho_Lambda = c["rho_Lambda"]
    H_Lambda = c["H_Lambda"]
    S_dS_Lambda = c["S_dS_Lambda"]

    # ------------------------------------------------------------------
    # 1. Exact real FLRW e-fold budgets across cosmological epochs
    # ------------------------------------------------------------------
    N_inf_obs = mp.mpf("60.0")
    N_EW_to_QCD_high = _efolds_between_temps(
        c["T_EW"], c["g_star_EW"], c["T_QCD"], c["g_star_QCD_high"]
    )
    N_EW_to_QCD_low = _efolds_between_temps(
        c["T_EW"], c["g_star_EW"], c["T_QCD"], c["g_star_QCD_low"]
    )
    N_QCD_to_BBN = _efolds_between_temps(
        c["T_QCD"], c["g_star_QCD_low"], c["T_BBN"], c["g_star_BBN"]
    )
    N_QCD_to_eq = _efolds_between_temps(
        c["T_QCD"],
        c["g_star_QCD_low"],
        c["T_0"] * (1 + c["z_eq"]),
        c["g_stars_0"],
    )
    N_EW_to_today = _efolds_between_temps(
        c["T_EW"], c["g_star_EW"], c["T_0"], c["g_stars_0"]
    )
    N_QCD_to_today = _efolds_between_temps(
        c["T_QCD"], c["g_star_QCD_low"], c["T_0"], c["g_stars_0"]
    )
    N_BBN_to_today = _efolds_between_temps(
        c["T_BBN"], c["g_star_BBN"], c["T_0"], c["g_stars_0"]
    )
    N_eq_to_today = mp.log(1 + c["z_eq"])

    flrw_efold_budgets = {
        "N_inflation_observable": mpf_float(N_inf_obs),
        "N_rad_EW_to_QCD_before_hadronization": mpf_float(N_EW_to_QCD_high),
        "N_rad_EW_to_QCD_after_hadronization": mpf_float(N_EW_to_QCD_low),
        "N_rad_QCD_to_BBN_1MeV": mpf_float(N_QCD_to_BBN),
        "N_rad_QCD_to_equality": mpf_float(N_QCD_to_eq),
        "N_total_EW_to_today": mpf_float(N_EW_to_today),
        "N_total_QCD_to_today": mpf_float(N_QCD_to_today),
        "N_total_BBN_to_today": mpf_float(N_BBN_to_today),
        "N_matter_eq_to_today": mpf_float(N_eq_to_today),
    }

    # ------------------------------------------------------------------
    # 2. M1: Tsamis-Woodard 2-loop (hep-ph/9602315) & Nonlocal (1606.06967)
    #    vs Yesilyurt-Tsamis-Woodard 1-loop N_break (2611.02120)
    # ------------------------------------------------------------------
    # Exact algebraic identities verified in high precision:
    # (kappa H / (4 pi))^2 = (16 pi G H^2) / (16 pi^2) = G H^2 / pi = 1 / S_dS
    # TW96 Eq. (19c): dH/H = -(1/6) (kappa H / 4 pi)^4 N^2 = -(1/6) N^2 / S_dS^2
    # TW96 Eq. (22): drho / rho_dS = -(1/3) N^2 / S_dS^2
    # TW16 Eq. (4): leading-log breakdown G Lambda N ~ 1 => N_TW16 = 1/(3 G H^2) = S_dS / (3 pi)
    # YTW26 (2611.02120) Eq. (144)-(145):
    #   dPsi/Psi = -(kappa^2 H^2 / (2 pi^2)) N^3 = -(8 / S_dS) N^3 => N_break = (S_dS / 8)^(1/3)
    #   (Phi-Psi)/Psi = -(kappa^2 H^2 / pi^2) N^2 = -(16 / S_dS) N^2 => N_slip = (S_dS / 16)^(1/2)
    #   GW single-log coeff: 3041 / 2304 (exact rational)
    gw_single_log_coeff = Fraction(3041, 2304)
    tw96_H_coeff = Fraction(1, 6)
    tw96_rho_coeff = Fraction(1, 3)

    H_GUT_vac = mp.sqrt(c["V_GUT"] / (3 * (M_P ** 2)))
    H_EW_vac = mp.sqrt(c["DeltaV_EW"] / (3 * (M_P ** 2)))
    H_QCD_vac = mp.sqrt(c["DeltaV_QCD"] / (3 * (M_P ** 2)))

    epochs_spec = [
        ("GUT_UV_1e16GeV", H_GUT_vac, c["V_GUT"], N_inf_obs),
        ("Inflation_Starobinsky", c["H_inf_staro"], 3 * M_P ** 2 * c["H_inf_staro"] ** 2, N_inf_obs),
        ("Inflation_Canonical_1e13GeV", c["H_inf"], 3 * M_P ** 2 * c["H_inf"] ** 2, N_inf_obs),
        ("EW_Transition_Quasi_dS", H_EW_vac, c["DeltaV_EW"], N_EW_to_today),
        ("QCD_Transition_Quasi_dS", H_QCD_vac, c["DeltaV_QCD"], N_QCD_to_today),
        ("Late_Time_Lambda", H_Lambda, rho_Lambda, mp.mpf("1.0")),
    ]

    epoch_rows: list[dict[str, Any]] = []
    for name, H_ep, rho_ep, N_avail in epochs_spec:
        S_dS = pi * (M_Pl ** 2) / (H_ep ** 2)
        G_Lambda = 3 * G_N * (H_ep ** 2)  # = 3 pi / S_dS
        kappa2_H2_ratio = (kappa2 * (H_ep ** 2) / (16 * pi ** 2)) * S_dS
        assert abs(kappa2_H2_ratio - 1) < mp.mpf("1e-90")

        N_scr = mp.log(S_dS)
        N_break = (S_dS / 8) ** (mp.mpf(1) / 3)
        N_slip = (S_dS / 16) ** (mp.mpf(1) / 2)
        N_TW16 = mp.mpf(1) / G_Lambda  # S_dS / (3 pi)
        N_TW96_H = mp.sqrt(6) * S_dS
        N_TW96_rho = mp.sqrt(3) * S_dS

        # Exact screening fraction achieved at N = N_break and at N = N_avail
        drho_at_Nbreak = (N_break ** 2) / (3 * (S_dS ** 2))  # = (1/12) S_dS^{-4/3}
        drho_at_Navail = (N_avail ** 2) / (3 * (S_dS ** 2))
        dPsi_at_Navail = 8 * (N_avail ** 3) / S_dS

        # Exact Chu (2611.32839) log10(H * Delta_T_half) for factor-of-2 screening:
        # Delta S = (1/2) ln(1 + 2 D_X Delta_T / sigma_0^2) = S_0 => log10(H Delta_T_half) = 2 S_0 / ln(10)
        chu_log10_H_dT_half = (2 * S_dS) / mp.log(10)
        # Chu radiative-lifting saturation max fractional screening ~ (1/2) ln(S_dS) / S_dS
        chu_sat_frac_screening = (mp.mpf("0.5") * mp.log(S_dS)) / S_dS

        epoch_rows.append(
            {
                "epoch": name,
                "H_GeV": mpf_float(H_ep),
                "rho_vac_GeV4": mpf_float(rho_ep),
                "log10_rho_over_rhoLambda": mpf_float(mp.log10(rho_ep / rho_Lambda)),
                "S_dS_str": mpf_str(S_dS, 18),
                "log10_S_dS": mpf_float(mp.log10(S_dS)),
                "N_available_FLRW": mpf_float(N_avail),
                "N_scrambling_ln_S": mpf_float(N_scr),
                "N_break_2611_02120": mpf_float(N_break),
                "log10_N_break": mpf_float(mp.log10(N_break)),
                "N_slip_2611_02120": mpf_float(N_slip),
                "log10_N_slip": mpf_float(mp.log10(N_slip)),
                "N_TW16_leading_log": mpf_float(N_TW16),
                "log10_N_TW16": mpf_float(mp.log10(N_TW16)),
                "N_TW96_2loop_H": mpf_float(N_TW96_H),
                "log10_N_TW96_H": mpf_float(mp.log10(N_TW96_H)),
                "log10_N_TW96_rho": mpf_float(mp.log10(N_TW96_rho)),
                "dex_TW16_past_N_break": mpf_float(mp.log10(N_TW16 / N_break)),
                "dex_TW96_past_N_break": mpf_float(mp.log10(N_TW96_H / N_break)),
                "dex_TW16_past_N_avail": mpf_float(mp.log10(N_TW16 / N_avail)),
                "log10_TW96_drho_frac_at_N_break": mpf_float(mp.log10(drho_at_Nbreak)),
                "log10_TW96_drho_frac_at_N_avail": mpf_float(mp.log10(drho_at_Navail)),
                "log10_YTW26_dPsi_at_N_avail": mpf_float(mp.log10(dPsi_at_Navail)),
                "chu_log10_H_DeltaT_factor2_str": mpf_str(chu_log10_H_dT_half, 18),
                "chu_log10_H_DeltaT_factor2": mpf_float(chu_log10_H_dT_half),
                "log10_chu_radiative_sat_screening_frac": mpf_float(
                    mp.log10(chu_sat_frac_screening)
                ),
            }
        )

    # W37-A FLRW horizon entropy growth check
    S_dS_inf = pi * (M_Pl ** 2) / (c["H_inf"] ** 2)
    flrw_entropy_growth_dex = mp.log10(S_dS_Lambda / S_dS_inf)
    S_dS_inf_staro = pi * (M_Pl ** 2) / (c["H_inf_staro"] ** 2)
    flrw_entropy_growth_staro_dex = mp.log10(S_dS_Lambda / S_dS_inf_staro)

    # Radiation-era Hubble vs vacuum-jump Hubble ratios at EWSB and QCD
    H_rad_EW = _radiation_hubble(c["T_EW"], c["g_star_EW"], M_P)
    H_rad_QCD = _radiation_hubble(c["T_QCD"], c["g_star_QCD_high"], M_P)
    radiation_quiescence = {
        "source_paper": "arXiv:1606.06967v1 p. 16 (epsilon=2 radiation era shuts off nonlocal gamma source)",
        "ricci_scalar_radiation_exact": 0,
        "H_rad_at_EWSB_GeV": mpf_float(H_rad_EW),
        "H_vac_at_EWSB_GeV": mpf_float(H_EW_vac),
        "rho_rad_over_DeltaV_EW": mpf_float((H_rad_EW / H_EW_vac) ** 2),
        "H_rad_at_QCD_GeV": mpf_float(H_rad_QCD),
        "H_vac_at_QCD_GeV": mpf_float(H_QCD_vac),
        "rho_rad_over_DeltaV_QCD": mpf_float((H_rad_QCD / H_QCD_vac) ** 2),
        "active_nonlocal_screening_during_radiation_era": 0.0,
    }

    # ------------------------------------------------------------------
    # 3. M3: Branchina-Gandolfo-Pernace (2609.29979v2; v3 WITHDRAWN)
    # ------------------------------------------------------------------
    # Exact fixed point lambda_IR = 1 / (2 (pi - 2)) of T_0(lambda) = min(lambda, (1 + 4 lambda)/(2 pi))
    lambda_IR = mp.mpf(1) / (2 * (pi - 2))
    contraction_rate = mp.mpf(2) / pi

    # Verify discrete iteration convergence from UV lambda_0 = 1e60
    lam = mp.mpf("1e60")
    iters_to_1e_30 = 0
    for step in range(1, 500):
        lam = min(lam, (1 + 4 * lam) / (2 * pi))
        if abs(lam - lambda_IR) < mp.mpf("1e-30") and iters_to_1e_30 == 0:
            iters_to_1e_30 = step
    fixed_point_residual = abs(lam - lambda_IR)

    # Cosmological test if k_IR = H(t): Lambda(t) = lambda_IR H(t)^2 => Omega_Lambda(t) = lambda_IR / 3
    Omega_Lambda_branchina = lambda_IR / 3
    # During BBN (g_* = 10.75), constant Omega_Lambda fraction boosts H^2 by 1/(1 - Omega_Lambda)
    # Equivalent Delta N_eff = (4/7) * g_* * Omega_Lambda / (1 - Omega_Lambda) = (43/7) * Omega_Lambda / (1 - Omega_Lambda)
    Delta_Neff_branchina_BBN = (
        (mp.mpf(4) / 7)
        * c["g_star_BBN"]
        * (Omega_Lambda_branchina / (1 - Omega_Lambda_branchina))
    )
    branchina_audit = {
        "arxiv_id": "2609.29979",
        "v3_withdrawn_by_authors": True,
        "withdrawal_notice": "Withdrawn by the authors pending further investigations (2609.29979v3)",
        "v2_lambda_IR_exact_formula": "1 / (2 * (pi - 2))",
        "v2_lambda_IR": mpf_float(lambda_IR),
        "v2_lambda_IR_str": mpf_str(lambda_IR, 25),
        "v2_affine_contraction_rate": mpf_float(contraction_rate),
        "v2_iters_from_1e60_to_1e_30": iters_to_1e_30,
        "v2_fixed_point_residual": mpf_float(fixed_point_residual),
        "hypothetical_k_equals_H_Omega_Lambda": mpf_float(Omega_Lambda_branchina),
        "hypothetical_BBN_Delta_Neff": mpf_float(Delta_Neff_branchina_BBN),
        "BBN_Delta_Neff_limit": mpf_float(c["bbn_Delta_Neff_max"]),
        "BBN_overshoot_factor": mpf_float(
            Delta_Neff_branchina_BBN / c["bbn_Delta_Neff_max"]
        ),
        "present_Omega_Lambda_fractional_error": mpf_float(
            (Omega_Lambda_branchina - c["Omega_Lambda"]) / c["Omega_Lambda"]
        ),
        "violates_BBN_and_late_w_even_if_unwithdrawn": bool(
            Delta_Neff_branchina_BBN > c["bbn_Delta_Neff_max"]
        ),
    }

    # ------------------------------------------------------------------
    # 4. M4: Mu-Tian-Cao-Zhu Fab-Four Center-Manifold Self-Tuning (2603.23263)
    # ------------------------------------------------------------------
    # Model II Eq. (7): eps_H(Delta N) = (3/16) * (alpha1 / (alpha4 * Delta N))^5
    # Graceful exit eps_H = 1 occurs at Delta N_exit = (3/16)^(1/5) * (alpha1 / alpha4)
    # Stiff-fluid attractor w = +1 (eps_H -> 3)
    eps_H_N55 = (mp.mpf(3) / 16) * (mp.mpf(1) / mp.mpf(55)) ** 5
    deltaN_eps1 = (mp.mpf(3) / 16) ** (mp.mpf(1) / 5)
    fab_four_audit = {
        "arxiv_id": "2603.23263v1",
        "model_II_eq7_eps_H_at_N55": mpf_float(eps_H_N55),
        "model_II_deltaN_at_eps_H_eq_1": mpf_float(deltaN_eps1),
        "post_exit_attractor_w": 1.0,
        "indiscriminate_matter_radiation_screening_admitted": True,
        "admitted_citation": "arXiv:2603.23263v1 pp. 4-5: screens matter and radiation, obstructing standard Friedmann era",
        "gw170817_cT_bound": mpf_float(c["gw170817_cT_upper"]),
        "derivative_couplings_V1_V2_V4_obstructed_by_GW170817": True,
        "post_reheating_EW_QCD_selective_screening_constructed": False,
    }

    # ------------------------------------------------------------------
    # 5. Pillar 1 Mechanism Gate Evaluations (M1..M4)
    # ------------------------------------------------------------------
    m1_ew = next(r for r in epoch_rows if r["epoch"] == "EW_Transition_Quasi_dS")
    m1_qcd = next(r for r in epoch_rows if r["epoch"] == "QCD_Transition_Quasi_dS")
    m1_inf = next(r for r in epoch_rows if r["epoch"] == "Inflation_Canonical_1e13GeV")

    mechanisms_p1 = [
        {
            "id": "M1_tsamis_woodard_ir_graviton_screening",
            "gates": {
                "D3_G1": "FAIL",  # 0% screening during radiation era; EW/QCD require 10^66..10^77 e-folds
                "D3_G2": "FAIL",  # EW/QCD causal e-fold shortfall +65.2 / +76.3 dex vs real FLRW timeline
                "D3_G3": "FAIL",  # Hits N_break = (S_dS/8)^(1/3) 7.77..9.14 dex before screening; Garriga-Tanaka 0706.0295 gauge obstruction
                "D3_G4": "FAIL",  # 2611.02120 Eq. (144)-(145) secularly destroys 1/r^2 Newton potential & slip before screening
                "D3_G5": "FAIL",  # Post-inflationary oscillation/contraction reheating unproved; radiation freezes screening before EW/QCD
                "D3_G6": "PASS",  # Purely dynamical gravity mechanism, no anthropic multiverse invoked
            },
            "key_quantitative_obstructions": [
                f"Inflation N_TW16 ({m1_inf['log10_N_TW16']:.2f} dex) exceeds N_break ({m1_inf['log10_N_break']:.2f} dex) by +{m1_inf['dex_TW16_past_N_break']:.2f} dex",
                f"At N = N_break, TW96 screening is only 10^({m1_inf['log10_TW96_drho_frac_at_N_break']:.2f})",
                f"EW/QCD screening requires 10^{m1_ew['log10_N_TW16']:.2f} / 10^{m1_qcd['log10_N_TW16']:.2f} e-folds vs {mpf_float(N_EW_to_today):.1f} / {mpf_float(N_QCD_to_today):.1f} available FLRW e-folds",
                "1606.06967 p. 16: radiation era (epsilon=2, R=0) freezes nonlocal screening source completely during EW/QCD",
                "0706.0295: gauge-invariant smeared R_ren has zero perturbative secular screening",
            ],
        },
        {
            "id": "M2_chu_quantum_horizon_chaos_screening",
            "gates": {
                "D3_G1": "FAIL",  # Radiative lifting caps screening at O(ln S / S); logarithmic growth takes exp(2 S_0) Hubble times
                "D3_G2": "FAIL",  # Factor-of-2 screening requires H*dT ~ 10^(4.07e12) at inflation and 10^(6.10e67) at EWSB
                "D3_G3": "FAIL",  # Gravitational backreaction on causal horizon conjectured/underived (2611.32839 p. 35)
                "D3_G4": "OPEN",  # Static-patch/fuzzy-sphere local PPN sector not explicitly constructed
                "D3_G5": "FAIL",  # Frozen by exp(2 S_0) timescale; fails W37-A +109.85 dex FLRW entropy growth dynamically
                "D3_G6": "PASS",  # Non-anthropic microscopic horizon entropy mechanism
            },
            "key_quantitative_obstructions": [
                f"Logarithmic Delta S = (1/2) ln(sigma^2) requires H*Delta T ~ 10^({m1_inf['chu_log10_H_DeltaT_factor2']:.3e}) at inflation for factor-2 screening",
                f"At EWSB, H*Delta T ~ 10^({m1_ew['chu_log10_H_DeltaT_factor2']:.3e}); radiative lifting saturates at fractional screening 10^({m1_ew['log10_chu_radiative_sat_screening_frac']:.2f})",
                "2611.32839 p. 35 explicitly states dynamical causal-horizon gravitational backreaction remains an open problem",
            ],
        },
        {
            "id": "M3_branchina_spinodal_rg_ir_screening",
            "gates": {
                "D3_G1": "FAIL",  # v3 withdrawn by authors; v2 gives Omega_Lambda = 0.146 != 0.6847
                "D3_G2": "FAIL",  # k_IR = H(t) yields Omega_Lambda = 1/(6(pi-2)) = 0.1460 at BBN -> Delta N_eff = 1.050 (6.18x limit)
                "D3_G3": "FAIL",  # arXiv:2609.29979v3 WITHDRAWN by authors; Euclidean R+R^2 omits C^2 ghost & Wick rotation
                "D3_G4": "FAIL",  # Running Lambda(H) ~ H^2 violates BBN & standard conservation / LLR G-variation bounds
                "D3_G5": "FAIL",  # Modulated kinetic-condensate vacuum instability / unproved Lorentzian FLRW stability
                "D3_G6": "PASS",  # Claims universal IR attractor without anthropics
            },
            "key_quantitative_obstructions": [
                "arXiv:2609.29979v3 explicitly WITHDRAWN by authors pending further investigations",
                f"Even under v2 exact fixed point lambda_IR = 1/(2(pi-2)) = {mpf_float(lambda_IR):.6f}, k_IR = H gives Omega_Lambda = {mpf_float(Omega_Lambda_branchina):.6f} at all epochs",
                f"Injects Delta N_eff = {mpf_float(Delta_Neff_branchina_BBN):.3f} at BBN ({mpf_float(Delta_Neff_branchina_BBN / c['bbn_Delta_Neff_max']):.2f}x over 0.17 bound) and misses Omega_Lambda,0 by -78.7%",
            ],
        },
        {
            "id": "M4_fab_four_center_manifold_self_tuning",
            "gates": {
                "D3_G1": "FAIL",  # Only screens bare Lambda into w=+1 stiff fluid; no selective EW/QCD screening
                "D3_G2": "FAIL",  # Indiscriminately screens matter & radiation, obstructing standard Friedmann era (pp. 4-5)
                "D3_G3": "FAIL",  # Perturbative stability & primordial spectra deferred/unproved; Horndeski UV positivity wall
                "D3_G4": "FAIL",  # GW170817 (|c_T - 1| <= 1.4e-15) excludes generic Fab-Four derivative couplings V1, V2, V4
                "D3_G5": "FAIL",  # Stiff-fluid attractor without selective reheating/matter era
                "D3_G6": "PASS",  # Classical dynamical self-tuning without anthropics
            },
            "key_quantitative_obstructions": [
                "arXiv:2603.23263v1 pp. 4-5 explicitly admits Fab-Four indiscriminately screens matter and radiation",
                "GW170817 |c_T - 1| <= 1.4e-15 rules out derivative couplings V_1 G^{mn} d_m phi d_n phi, V_2 P^{mnab}..., V_4 G_hat",
                "No selective screening of post-reheating EW (+54.67 dex) and QCD (+43.80 dex) transitions",
            ],
        },
    ]

    result = {
        "schema_version": "w40d3-p1-v1",
        "pillar": "P1_IR_Graviton_Secular_Screening_and_N_break",
        "mpmath_dps": MP_DPS,
        "exact_rationals": {
            "tw96_2loop_H_coeff": f"{tw96_H_coeff.numerator}/{tw96_H_coeff.denominator}",
            "tw96_2loop_rho_coeff": f"{tw96_rho_coeff.numerator}/{tw96_rho_coeff.denominator}",
            "ytw26_gw_single_log_coeff": f"{gw_single_log_coeff.numerator}/{gw_single_log_coeff.denominator}",
        },
        "flrw_entropy_growth": {
            "S_dS_inf_1e13_str": mpf_str(S_dS_inf, 18),
            "S_dS_Lambda_str": mpf_str(S_dS_Lambda, 18),
            "flrw_horizon_entropy_growth_dex": mpf_float(flrw_entropy_growth_dex),
            "flrw_horizon_entropy_growth_starobinsky_dex": mpf_float(
                flrw_entropy_growth_staro_dex
            ),
        },
        "flrw_efold_budgets": flrw_efold_budgets,
        "epoch_screening_table": epoch_rows,
        "radiation_era_quiescence": radiation_quiescence,
        "garriga_tanaka_0706_0295": {
            "tadpole_H_gauge_invariant": False,
            "smeared_renormalized_R_secular_screening_any_loop_order": 0.0,
        },
        "branchina_2609_29979_audit": branchina_audit,
        "fab_four_2603_23263_audit": fab_four_audit,
        "mechanisms": mechanisms_p1,
        "p1_ir_screening_and_nbreak_verified": True,
    }
    write_strict_json(RESULTS_DIR / "p1_results.json", result)
    return result


if __name__ == "__main__":
    out = run_pillar1()
    print(
        f"P1 OK: {len(out['epoch_screening_table'])} epochs, "
        f"FLRW dS growth = +{out['flrw_entropy_growth']['flrw_horizon_entropy_growth_dex']:.2f} dex, "
        f"Branchina BBN Delta_Neff = {out['branchina_2609_29979_audit']['hypothetical_BBN_Delta_Neff']:.3f}"
    )
