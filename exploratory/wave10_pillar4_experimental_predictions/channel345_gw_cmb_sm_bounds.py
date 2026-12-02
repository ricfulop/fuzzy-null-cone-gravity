#!/usr/bin/env python3
"""Channels 3, 4, and 5: Primordial CMB/GWs, BH Ringdown/Area/Love, and Photon-Graviton/Pati-Salam.

Computes exact SI + natural-unit predictions and testability classifications for:
  - Channel 3 (CMB / Primordial GWs): Bridge B SM species scale M_new -> H_inf limits
    vs. BICEP/Keck (r < 0.036) and CMB-S4/LiteBIRD (r ~ 1e-3), Wave 8/9 Wall 1 exact
    null tree-level R^3 (a_3 = 0) parity prediction, and R^4 suppression (H_inf/M_new)^6.
  - Channel 4 (BH Ringdown Echoes, Discrete Area Spectrum & Tidal Love Numbers):
    Exact echo delay Delta t_echo and f_echo across M in [10, 1e7] M_sun, exact
    U_q(sl_2)_k area-gap transitions (both kappa_H = 1/(4GM) and R_s^-1 = 1/(2GM)
    normalizations cleanly documented) vs. Leaver l=2 QNM + N_punc ~ 10^78 broadening
    caveat, and Wall 1 R^4 tidal Love suppression (M_new R_s)^-6.
  - Channel 5 (Coupled Photon-Graviton EFT & Pati-Salam Unification):
    Bridge B |c_{RF^2}| in magnetar vacuum birefringence (IXPE) and LHC/FCC UPC
    light-by-light shifts, plus 1-loop SM -> Pati-Salam RG unification scale M_PS vs.
    Super-K (tau_p > 2.4e34 yr) and Hyper-K (~1e35 yr).
"""

from __future__ import annotations

import math
import sys
from pathlib import Path
from typing import Any, Dict

THIS_DIR = Path(__file__).resolve().parent
if str(THIS_DIR) not in sys.path:
    sys.path.insert(0, str(THIS_DIR))

import common_pillar4 as cp


# Planck 2018 scalar amplitude & CMB bounds
PLANCK_AS = 2.10e-9
BICEP_KECK_R_MAX = 0.036
CMBS4_LITEBIRD_R_TARGET = 1.0e-3

# PDG 2024 electroweak inputs at M_Z
M_Z_GEV = 91.1876
ALPHA_EM_INV_MZ = 127.951
SIN2_THETA_W_MZ = 0.23122
ALPHA_3_MZ = 0.1180
PROTON_MASS_GEV = 0.938272

# Astrophysical & collider reference parameters
ALPHA_EM_LOW = 1.0 / 137.035999084
B_SCHWINGER_QED_G = 4.414e13
MAGNETAR_B_G = 1.3e14  # IXPE 4U 0142+61 benchmark surface B
MAGNETAR_MASS_MSUN = 1.4
MAGNETAR_RADIUS_M = 1.0e4


def h_inf_from_r(r_tensor_scalar: float, a_s: float = PLANCK_AS) -> float:
    """Slow-roll Hubble parameter H_inf [GeV] from tensor-to-scalar ratio r."""
    return math.pi * cp.M_PL_RED_GEV * math.sqrt(0.5 * r_tensor_scalar * a_s)


def v_quarter_from_h_inf(h_inf_gev: float) -> float:
    """Inflation energy scale V^{1/4} [GeV] = (3 M_Pl_red^2 H_inf^2)^{1/4}."""
    return (3.0 * (cp.M_PL_RED_GEV ** 2) * (h_inf_gev ** 2)) ** 0.25


def r_from_h_inf(h_inf_gev: float, a_s: float = PLANCK_AS) -> float:
    return (2.0 * (h_inf_gev ** 2)) / ((math.pi ** 2) * (cp.M_PL_RED_GEV ** 2) * a_s)


def run_channel3_cmb_gw() -> Dict[str, Any]:
    """Compute Channel 3 CMB/Primordial GW bounds and UV EFT suppression."""
    h_bk18 = h_inf_from_r(BICEP_KECK_R_MAX)
    v_bk18 = v_quarter_from_h_inf(h_bk18)
    h_s4 = h_inf_from_r(CMBS4_LITEBIRD_R_TARGET)
    v_s4 = v_quarter_from_h_inf(h_s4)

    # Check Bridge B SM species-scale window vs H_inf
    m_min = cp.BRIDGE_B_MNEW_MIN_GEV
    m_max = cp.BRIDGE_B_MNEW_MAX_GEV
    m_bh_comp = cp.BRIDGE_B_BH_COMPTON_GEV

    experiments = []
    for name, r_lim in (
        ("BICEP/Keck BK18 (95% CL upper bound)", BICEP_KECK_R_MAX),
        ("CMB-S4 / LiteBIRD (projected sensitivity)", CMBS4_LITEBIRD_R_TARGET),
    ):
        h_val = h_inf_from_r(r_lim)
        v_val = v_quarter_from_h_inf(h_val)
        r4_max_supp = (h_val / m_min) ** 6
        r4_min_supp = (h_val / m_max) ** 6
        r3_hyp_supp = (h_val / m_min) ** 4
        experiments.append(
            {
                "experiment": name,
                "r_bound_or_target": r_lim,
                "H_inf_GeV": h_val,
                "V_quarter_GeV": v_val,
                "ratio_Mnew_min_over_H_inf": m_min / h_val,
                "ratio_Mnew_max_over_H_inf": m_max / h_val,
                "R3_tree_a3_predicted": cp.WAVE9_WALL1_A3_NULL,
                "R3_hypothetical_dim6_scale_(H_over_Mnew_min)^4": r3_hyp_supp,
                "R4_dim8_suppression_at_Mnew_min_(H_over_Mnew)^6": r4_max_supp,
                "R4_dim8_suppression_at_Mnew_max_(H_over_Mnew)^6": r4_min_supp,
                "R4_VS_weighted_shift_g0_times_(H_over_Mnew_min)^6": cp.WAVE9_WALL1_G0_VS * r4_max_supp,
            }
        )

    return {
        "channel": "Channel 3: CMB B-Modes & Primordial Gravitational Waves",
        "tier_uv_eft": cp.TestabilityTier.TIER_C.value,
        "tier_inflation_note": (
            "Tier C for quantum-gravity UV EFT corrections (R^3 parity is identically zero via "
            "Wave 8/9 Wall 1 a_3 = 0, and R^4 corrections scale as (H_inf/M_new)^6 <= 5.28e-26). "
            "Inflationary r itself (H_inf <= 4.70e13 GeV at BK18) is Tier A via BICEP/Keck & CMB-S4/LiteBIRD, "
            "but sits >10^4 below Bridge B's M_new = 7.68e17..1.80e18 GeV."
        ),
        "bridge_b_scales_GeV": {
            "M_new_min": m_min,
            "M_new_max": m_max,
            "BH_Compton": m_bh_comp,
            "M_Pl_red": cp.M_PL_RED_GEV,
            "M_Pl_std": cp.M_PL_STD_GEV,
            "hypothetical_r_if_H_eq_Mnew_min": r_from_h_inf(m_min),
        },
        "wall1_null_parity_prediction": {
            "a3_tree_R3": cp.WAVE9_WALL1_A3_NULL,
            "surviving_6gate_theories": ["Pure_EH", "TypeII_VS", "Heterotic_KLT"],
            "killed_R3_window": "Window (iii) Bosonic R^3 (a3 = 0.65) killed by Bridge C CEMZ + Attack 1 + 5-pt [12] poles",
            "primordial_tensor_TB_EB_R3_chirality_prediction": 0.0,
        },
        "experiments": experiments,
        "honest_caveats": [
            "BICEP/Keck (r < 0.036) bounds H_inf < 4.70e13 GeV (V^{1/4} < 1.409e16 GeV), leaving a 1.63e4x..3.83e4x separation below Bridge B's M_new.",
            "Wave 8/9 Wall 1 forces zero tree-level R^3 (a_3 = 0) across all surviving 6-gate theories, predicting zero tree-level R^3 primordial tensor parity violation.",
            "Leading surviving R^4 corrections are suppressed by (H_inf/M_new)^6 <= 5.28e-26 at r = 0.036 (<= 1.13e-30 at r = 1e-3), which is Tier C unobservable in CMB B-modes.",
        ],
    }


def bh_echo_metrics(mass_msun: float, delta_wall_m: float) -> Dict[str, float]:
    """Exact Schwarzschild photon-sphere-to-wall echo delay, frequency, and QNM/area ratios."""
    m_kg = mass_msun * cp.G_M_SUN_KG
    r_s_m = 2.0 * cp.G_SI * m_kg / (cp.C_M_S ** 2)
    t_cross_s = r_s_m / cp.C_M_S  # 2 GM / c^3
    kappa_h_inv_s = cp.C_M_S / (2.0 * r_s_m)  # c^4 / (4 GM) = c / (2 R_s)

    # Proper distance delta_wall = 2 sqrt(R_s * Delta r) => epsilon = Delta r / R_s = delta^2 / (4 R_s^2)
    eps = (delta_wall_m ** 2) / (4.0 * (r_s_m ** 2))
    # Exact tortoise bounce: Delta t = (2 R_s / c) * (1/2 - ln 2 - ln(eps))
    dt_echo_s = 2.0 * t_cross_s * (0.5 - math.log(2.0) - math.log(eps))
    f_echo_hz = 1.0 / dt_echo_s

    # Horizon area and U_q(sl_2)_k puncture count
    area_m2 = 4.0 * math.pi * (r_s_m ** 2)
    area_lp2 = area_m2 / (cp.L_PL_STD_M ** 2)
    a_half_lp2 = 4.0 * math.pi * cp.GAMMA_ENP_INF * math.sqrt(3.0)
    a_one_lp2 = 8.0 * math.pi * cp.GAMMA_ENP_INF * math.sqrt(2.0)
    n_punc_upper = area_lp2 / a_half_lp2

    # Leaver l=2 n=0 Schwarzschild QNM frequency in Hz
    omega_220_inv_s = cp.LEAVER_M_OMEGA_220_REAL * (cp.C_M_S ** 3) / (cp.G_SI * m_kg)
    f_qnm_220_hz = omega_220_inv_s / (2.0 * math.pi)
    tau_qnm_220_s = 1.0 / (abs(cp.LEAVER_M_OMEGA_220_IMAG) * (cp.C_M_S ** 3) / (cp.G_SI * m_kg))

    # Minimal area-gap transition frequencies (in Hz)
    # 1. Single j=1/2 puncture: dA = 4 pi gamma sqrt(3) l_P^2 => omega = 0.5 * gamma * sqrt(3) * kappa_H
    omega_half_inv_s = 0.5 * cp.GAMMA_ENP_INF * math.sqrt(3.0) * kappa_h_inv_s
    # 2. Minimal SU(2)-singlet-preserving transition (2 x j=1/2): dA = 8 pi gamma sqrt(3) l_P^2 => omega = gamma * sqrt(3) * kappa_H
    omega_singlet_inv_s = cp.GAMMA_ENP_INF * math.sqrt(3.0) * kappa_h_inv_s
    # 3. Single j=1 puncture: dA = 8 pi gamma sqrt(2) l_P^2 => omega = gamma * sqrt(2) * kappa_H
    omega_j1_inv_s = cp.GAMMA_ENP_INF * math.sqrt(2.0) * kappa_h_inv_s

    # Wall 1 R^4 tidal Love number suppression (M_new R_s / hbar c)^-6
    m_new_min_rs = (cp.BRIDGE_B_MNEW_MIN_GEV * r_s_m) / cp.HBAR_C_GEV_M
    m_new_max_rs = (cp.BRIDGE_B_MNEW_MAX_GEV * r_s_m) / cp.HBAR_C_GEV_M
    love_r4_max = cp.WAVE9_WALL1_G0_VS * (m_new_min_rs ** (-6.0))
    love_r4_min = cp.WAVE9_WALL1_G0_VS * (m_new_max_rs ** (-6.0))
    love_r3_hyp_ref = m_new_min_rs ** (-4.0)

    return {
        "mass_Msun": float(mass_msun),
        "R_s_m": float(r_s_m),
        "kappa_H_inv_s": float(kappa_h_inv_s),
        "delta_wall_m": float(delta_wall_m),
        "delta_t_echo_s": float(dt_echo_s),
        "delta_t_echo_ms": float(dt_echo_s * 1.0e3),
        "f_echo_Hz": float(f_echo_hz),
        "f_qnm_220_Hz": float(f_qnm_220_hz),
        "tau_qnm_220_s": float(tau_qnm_220_s),
        "f_min_singlet_Hz": float(omega_singlet_inv_s / (2.0 * math.pi)),
        "f_min_half_Hz": float(omega_half_inv_s / (2.0 * math.pi)),
        "f_min_j1_Hz": float(omega_j1_inv_s / (2.0 * math.pi)),
        "area_over_lp2_std": float(area_lp2),
        "N_punc_upper_bound": float(n_punc_upper),
        "M_new_min_times_R_s_dimless": float(m_new_min_rs),
        "tidal_love_k2_R4_max": float(love_r4_max),
        "tidal_love_k2_R4_min": float(love_r4_min),
        "tidal_love_hypothetical_R3_scaling_ref": float(love_r3_hyp_ref),
    }


def run_channel4_bh_ringdown() -> Dict[str, Any]:
    """Compute Channel 4 BH echo spectra, U_q(sl_2)_k area-gap transitions, and Love numbers."""
    # Exact dimensionless ratios (mass-independent)
    omega_singlet_over_kappa_h = cp.GAMMA_ENP_INF * math.sqrt(3.0)
    omega_half_over_kappa_h = 0.5 * cp.GAMMA_ENP_INF * math.sqrt(3.0)
    omega_j1_over_kappa_h = cp.GAMMA_ENP_INF * math.sqrt(2.0)

    omega_220_times_m = cp.LEAVER_M_OMEGA_220_REAL
    omega_220_times_rs = 2.0 * omega_220_times_m  # 2*M*omega_220 = omega_220 / (2 * kappa_H) = 0.74734
    omega_220_over_kappa_h = 4.0 * omega_220_times_m  # 4*M*omega_220 = omega_220 / kappa_H = 1.49469

    masses_msun = [10.0, 30.0, 100.0, 1.0e4, 1.0e6, 1.0e7]
    delta_l_pl = cp.L_PL_STD_M
    delta_m_new_min = cp.HBAR_C_GEV_M / cp.BRIDGE_B_MNEW_MIN_GEV

    rows_lp = [bh_echo_metrics(m, delta_l_pl) for m in masses_msun]
    rows_mnew = [bh_echo_metrics(m, delta_m_new_min) for m in masses_msun]

    detector_bands = [
        {"detector": "LIGO / Virgo / KAGRA (O4/O5)", "band_Hz": [10.0, 2000.0], "target_masses_Msun": [10.0, 30.0, 100.0]},
        {"detector": "Einstein Telescope / Cosmic Explorer", "band_Hz": [2.0, 2000.0], "target_masses_Msun": [10.0, 100.0, 1.0e3]},
        {"detector": "LISA", "band_Hz": [1.0e-4, 0.1], "target_masses_Msun": [1.0e5, 1.0e6, 1.0e7]},
    ]

    return {
        "channel": "Channel 4: BH Ringdown Echoes, Discrete Area Spectrum & Tidal Love Numbers",
        "tier_echoes_and_area_gap": cp.TestabilityTier.TIER_B.value,
        "tier_tidal_love": cp.TestabilityTier.TIER_C.value,
        "tier_rationale": (
            "Echoes and discrete area-gap ringdown lines are Tier B (observable in LIGO/ET/LISA bands "
            "ONLY if quantum-horizon reflectivity R != 0 survives semiclassical BH absorption and "
            "N_punc ~ 10^78 line broadening is suppressed). Wall 1 R^4 tidal Love corrections "
            "(g_0 (M_new R_s)^-6 <= 1.043e-228 at 10 M_sun) are strictly Tier C unobservable."
        ),
        "dimensionless_area_vs_qnm_ratios": {
            "gamma_ENP_inf": cp.GAMMA_ENP_INF,
            "omega_min_singlet_2xhalf_over_kappa_H": float(omega_singlet_over_kappa_h),
            "omega_min_single_half_over_kappa_H": float(omega_half_over_kappa_h),
            "omega_j1_over_kappa_H": float(omega_j1_over_kappa_h),
            "leaver_M_omega_220": float(omega_220_times_m),
            "leaver_Rs_omega_220_eq_omega220_over_2kappaH": float(omega_220_times_rs),
            "leaver_omega_220_over_kappa_H_exact": float(omega_220_over_kappa_h),
            "ratio_singlet_over_exact_omega220_kappaH": float(omega_singlet_over_kappa_h / omega_220_over_kappa_h),
            "ratio_single_half_over_exact_omega220_kappaH": float(omega_half_over_kappa_h / omega_220_over_kappa_h),
            "ratio_j1_over_exact_omega220_kappaH": float(omega_j1_over_kappa_h / omega_220_over_kappa_h),
            "ratio_singlet_over_Rs_omega220_2M_convention": float(omega_singlet_over_kappa_h / omega_220_times_rs),
            "ratio_j1_over_Rs_omega220_2M_convention": float(omega_j1_over_kappa_h / omega_220_times_rs),
            "normalization_audit_note": (
                "Exact Schwarzschild surface gravity is kappa_H = c^4/(4GM) = c/(2 R_s), so "
                "omega_220 / kappa_H = 4 M omega_220 = 1.49469, whereas 2 M omega_220 = R_s omega_220 = 0.74734. "
                "Comparing the minimal SU(2)-singlet transition (2 * a_{1/2} => omega_min / kappa_H = gamma_inf*sqrt(3) = 0.47470) "
                "gives 0.31759 of omega_220 / kappa_H (or 0.63518 when normalized to R_s^-1 = 2 kappa_H = 0.74734)."
            ),
        },
        "echo_sweep_delta_l_Pl": rows_lp,
        "echo_sweep_delta_M_new_min": rows_mnew,
        "detector_bands": detector_bands,
        "honest_caveats": [
            "For M = 10..10^7 M_sun, macroscopic puncture count is N_punc ~ 7.03e78 .. 7.03e90: generic combinatorial level spacing decays as exp(-S_BH), and Hawking thermal width T_H/hbar = kappa_H/(2 pi) broadens transitions unless selection rules protect discrete lines.",
            "Moonshot 1 and Paper IV Sprint 2 Front 3B enforce strong semiclassical BH absorption inside R_s, which suppresses prompt echoes unless corner U_q(sl_2)_k boundary states sustain partial horizon reflectivity.",
            "Wall 1 sets a_3 = 0 (zero R^3 Love term); surviving R^4 tidal Love shifts at 10 M_sun are <= 1.043e-228 (far below LIGO/ET precision ~10^-3..10^-2), certified Tier C unobservable.",
        ],
    }


def run_channel5_photon_graviton_and_patisalam() -> Dict[str, Any]:
    """Compute Channel 5 IXPE/UPC c_{RF^2} shifts and Bridge D Pati-Salam / proton decay bounds."""
    m_min = cp.BRIDGE_B_MNEW_MIN_GEV
    m_max = cp.BRIDGE_B_MNEW_MAX_GEV
    c_rf2_max = cp.BRIDGE_B_CRF2_MAX_LOW_K2  # 7.9732 at k2 = 1e-4

    # 1. Magnetar vacuum birefringence (IXPE 4U 0142+61)
    dn_qed_surface = (ALPHA_EM_LOW / (45.0 * math.pi)) * ((MAGNETAR_B_G / B_SCHWINGER_QED_G) ** 2)
    r_g_ns_m = cp.G_SI * (MAGNETAR_MASS_MSUN * cp.G_M_SUN_KG) / (cp.C_M_S ** 2)
    weyl_tidal_m2 = r_g_ns_m / (MAGNETAR_RADIUS_M ** 3)
    lambda_new_max_m = cp.HBAR_C_GEV_M / m_min
    dn_rf2_max = c_rf2_max * (lambda_new_max_m ** 2) * weyl_tidal_m2
    # Also check k_2 = 0.01 bound |c_RF2| <= 3.3257 at M_new = 7.68e17 GeV
    dn_rf2_k001 = cp.BRIDGE_B_CRF2_MIN_CAP_K001 * (lambda_new_max_m ** 2) * weyl_tidal_m2

    # 2. LHC / FCC Pb+Pb UPC light-by-light scattering
    upc_rows = []
    for facility, sqrt_s_gev in (("LHC ATLAS/CMS Pb+Pb UPC", 100.0), ("FCC-hh Pb+Pb UPC", 500.0)):
        s_gev2 = sqrt_s_gev ** 2
        amp_qed_scale = ALPHA_EM_LOW ** 2
        # Dimension-8 4-gamma EFT contact g_2 * s^2 / M_new^4 with g_2 ~ 3 k_2 = 3 (M_new / M_Pl_red)^2
        amp_eft_max = 3.0 * s_gev2 / ((cp.M_PL_RED_GEV ** 2) * (m_min ** 2))
        amp_tree_grav = s_gev2 / (cp.M_PL_RED_GEV ** 2)
        upc_rows.append(
            {
                "facility": facility,
                "sqrt_s_gg_GeV": sqrt_s_gev,
                "amp_QED_alpha_sq": amp_qed_scale,
                "rel_shift_dim8_EFT_over_QED": amp_eft_max / amp_qed_scale,
                "rel_shift_tree_grav_over_QED": amp_tree_grav / amp_qed_scale,
                "pure_EFT_cross_section_ratio": (amp_eft_max / amp_qed_scale) ** 2,
            }
        )

    # 3. Bridge D Pati-Salam (U(4)_PS x U(2)_L x U(2)_R) 1-loop RG & Super-K / Hyper-K proton decay
    a1_inv_mz = (3.0 / 5.0) * ALPHA_EM_INV_MZ * (1.0 - SIN2_THETA_W_MZ)
    a2_inv_mz = ALPHA_EM_INV_MZ * SIN2_THETA_W_MZ
    a3_inv_mz = 1.0 / ALPHA_3_MZ

    # Standard Model 1-loop beta coefficients: (b1, b2, b3) = (41/10, -19/6, -7)
    b1, b2, b3 = 4.1, -19.0 / 6.0, -7.0
    # Left-right symmetric Pati-Salam matching: alpha_1^{-1}(M_PS) = (3/5) alpha_2^{-1}(M_PS) + (2/5) alpha_3^{-1}(M_PS)
    b_eff = b1 - 0.6 * b2 - 0.4 * b3  # 44/5 = 8.8
    diff_mz = a1_inv_mz - 0.6 * a2_inv_mz - 0.4 * a3_inv_mz
    ln_mps_over_mz = (2.0 * math.pi * diff_mz) / b_eff
    m_ps_1loop_gev = M_Z_GEV * math.exp(ln_mps_over_mz)
    a1_inv_ps = a1_inv_mz - (b1 / (2.0 * math.pi)) * ln_mps_over_mz
    a2_inv_ps = a2_inv_mz - (b2 / (2.0 * math.pi)) * ln_mps_over_mz
    a3_inv_ps = a3_inv_mz - (b3 / (2.0 * math.pi)) * ln_mps_over_mz

    # SM alpha_2 = alpha_3 crossing scale (reference non-SUSY upper gauge meeting scale)
    ln_m23_over_mz = (2.0 * math.pi * (a2_inv_mz - a3_inv_mz)) / (b2 - b3)
    m_23_gev = M_Z_GEV * math.exp(ln_m23_over_mz)
    alpha_23_inv = a2_inv_mz - (b2 / (2.0 * math.pi)) * ln_m23_over_mz

    # Standard SO(10)/SU(5) dim-6 proton decay p -> e+ pi0 benchmark:
    # tau_p = 1.0e35 yr * (M_X / 1e16 GeV)^4 * (38 / alpha_GUT^-1)^2
    def tau_p_yr(m_x_gev: float, alpha_gut_inv: float = 38.0) -> float:
        return 1.0e35 * ((m_x_gev / 1.0e16) ** 4) * ((38.0 / alpha_gut_inv) ** 2)

    super_k_limit_yr = 2.4e34
    hyper_k_reach_yr = 1.0e35
    # Invert tau_p for M_X threshold
    m_x_superk_min_gev = 1.0e16 * ((super_k_limit_yr / 1.0e35) ** 0.25)
    m_x_hyperk_reach_gev = 1.0e16 * ((hyper_k_reach_yr / 1.0e35) ** 0.25)
    m_gut_std_gev = 2.0e16

    proton_decay_benchmarks = [
        {
            "scenario": "Super-K 90% CL lower bound (p -> e+ pi0)",
            "scale_GeV": m_x_superk_min_gev,
            "tau_p_yr": super_k_limit_yr,
            "status": "Current experimental bound",
        },
        {
            "scenario": "Hyper-K projected reach (~10 yr, p -> e+ pi0)",
            "scale_GeV": m_x_hyperk_reach_gev,
            "tau_p_yr": hyper_k_reach_yr,
            "status": "Near-term probe up to ~1e16 GeV",
        },
        {
            "scenario": "Standard GUT benchmark (M_GUT = 2e16 GeV)",
            "scale_GeV": m_gut_std_gev,
            "tau_p_yr": tau_p_yr(m_gut_std_gev, 38.0),
            "status": "Above Hyper-K dim-6 reach unless threshold-lowered",
        },
        {
            "scenario": "Bridge B SM species scale min (7.68e17 GeV)",
            "scale_GeV": m_min,
            "tau_p_yr": tau_p_yr(m_min, 38.0),
            "status": "38.4x above M_GUT; dim-6 Planck operators safe",
        },
        {
            "scenario": "Bridge B SM species scale max (1.80e18 GeV)",
            "scale_GeV": m_max,
            "tau_p_yr": tau_p_yr(m_max, 38.0),
            "status": "90.0x above M_GUT; dim-6 Planck operators safe",
        },
    ]

    return {
        "channel": "Channel 5: Photon-Graviton EFT (IXPE / UPC) & Pati-Salam Unification",
        "tier_photon_graviton": cp.TestabilityTier.TIER_C.value,
        "tier_pati_salam": cp.TestabilityTier.TIER_B.value,
        "tier_rationale": (
            "Coupled photon-graviton c_{RF^2} shifts at magnetars (Delta n/n_QED ~ 1e-72) and "
            "LHC/FCC UPC amplitude shifts (~1.6e-64..4.0e-63) are strictly Tier C unobservable. Bridge D's Pati-Salam "
            "unification M_PS ~ 5.078e13 GeV is Tier B: pure SU(4)_C gauge bosons conserve baryon "
            "number at dim-6 (tau_p -> inf, constrained only by K_L -> mu e at M_PS > 1e6 GeV), "
            "while SO(10) embedding at M_X ~ 1e16 GeV sits near Hyper-K reach (1e35 yr)."
        ),
        "magnetar_birefringence_ixpe": {
            "source_benchmark": "4U 0142+61 (B = 1.3e14 G, M = 1.4 M_sun, R = 10 km)",
            "delta_n_QED_surface": dn_qed_surface,
            "tidal_weyl_curvature_m_minus2": weyl_tidal_m2,
            "c_RF2_max_bridgeB_k1e4": c_rf2_max,
            "c_RF2_max_bridgeB_k001": cp.BRIDGE_B_CRF2_MIN_CAP_K001,
            "delta_n_RF2_max_at_Mnew_min": dn_rf2_max,
            "delta_n_RF2_at_k001_Mnew_min": dn_rf2_k001,
            "ratio_delta_n_RF2_over_QED": dn_rf2_max / dn_qed_surface,
        },
        "upc_light_by_light": upc_rows,
        "pati_salam_rg_and_proton_decay": {
            "ew_inputs_MZ": {
                "M_Z_GeV": M_Z_GEV,
                "alpha_1_inv": a1_inv_mz,
                "alpha_2_inv": a2_inv_mz,
                "alpha_3_inv": a3_inv_mz,
            },
            "M_PS_1loop_LR_GeV": m_ps_1loop_gev,
            "alpha_inv_at_M_PS": {
                "alpha_1_inv": a1_inv_ps,
                "alpha_2_inv": a2_inv_ps,
                "alpha_3_inv": a3_inv_ps,
                "matching_residual": abs(a1_inv_ps - (0.6 * a2_inv_ps + 0.4 * a3_inv_ps)),
            },
            "M_23_alpha2_eq_alpha3_GeV": m_23_gev,
            "alpha_23_inv": alpha_23_inv,
            "flavor_bound_KL_mue_GeV": 1.0e6,
            "ratio_M_PS_over_flavor_bound": m_ps_1loop_gev / 1.0e6,
            "proton_decay_benchmarks": proton_decay_benchmarks,
        },
        "honest_caveats": [
            "IXPE magnetar X-ray polarization probes 1-loop QED vacuum birefringence (Delta n ~ 4.5e-4); gravitational c_{RF^2} contributes <= 1.1e-75 (72 orders of magnitude below QED).",
            "LHC and FCC-hh Pb+Pb UPC light-by-light scattering cross sections receive relative amplitude EFT corrections of ~1.6e-64..4.0e-63 (~2.6e-128..1.6e-125 pure-EFT cross-section ratio; Tier C unobservable).",
            "Pure Pati-Salam SU(4)_C x SU(2)_L x SU(2)_R has no dim-6 proton-decay gauge bosons; proton decay at ~1e34..1e36 yr requires embedding into SO(10) at M_X ~ 7e15..2e16 GeV, while Bridge B's M_new >= 7.68e17 GeV sits safely above M_GUT.",
        ],
    }


def run_channels_345_analysis() -> Dict[str, Any]:
    return {
        "channel3": run_channel3_cmb_gw(),
        "channel4": run_channel4_bh_ringdown(),
        "channel5": run_channel5_photon_graviton_and_patisalam(),
    }


def main() -> None:
    res = run_channels_345_analysis()
    out_path = cp.PILLAR4_DIR / "channel345_results.json"
    cp.save_json_strict(out_path, res)
    c3 = res["channel3"]["experiments"][0]
    c4_10 = res["channel4"]["echo_sweep_delta_l_Pl"][0]
    c5_ps = res["channel5"]["pati_salam_rg_and_proton_decay"]
    cp.append_decision(
        phase="channels345",
        decision="Computed Channels 3 (CMB/GW), 4 (BH echoes/area/Love), and 5 (IXPE/UPC/Pati-Salam) SI+natural-unit bounds",
        why="Separate near-term / model-dependent phenomena from Planck-suppressed Tier C observables honestly",
        evidence="channel345_gw_cmb_sm_bounds.py -> channel345_results.json",
        result=(
            f"R4_BK18={c3['R4_dim8_suppression_at_Mnew_min_(H_over_Mnew)^6']:.2e}; "
            f"echo_10Msun={c4_10['delta_t_echo_ms']:.2f}ms ({c4_10['f_echo_Hz']:.2f}Hz); "
            f"M_PS={c5_ps['M_PS_1loop_LR_GeV']:.2e} GeV"
        ),
    )
    print(f"Saved {out_path}")
    print(f"  [Ch3] H_inf(BK18)={c3['H_inf_GeV']:.3e} GeV | R4_supp={c3['R4_dim8_suppression_at_Mnew_min_(H_over_Mnew)^6']:.3e} | a3={c3['R3_tree_a3_predicted']}")
    c4r = res["channel4"]["dimensionless_area_vs_qnm_ratios"]
    print(
        f"  [Ch4] omega_singlet/kappa_H={c4r['omega_min_singlet_2xhalf_over_kappa_H']:.5f}, "
        f"j1/kappa_H={c4r['omega_j1_over_kappa_H']:.5f}, omega_220/kappa_H={c4r['leaver_omega_220_over_kappa_H_exact']:.5f} "
        f"(ratio={c4r['ratio_singlet_over_exact_omega220_kappaH']:.4f}, 2M-conv={c4r['ratio_singlet_over_Rs_omega220_2M_convention']:.4f})"
    )
    print(
        f"  [Ch4] M=10 M_sun: dt_echo={c4_10['delta_t_echo_ms']:.2f} ms, f_echo={c4_10['f_echo_Hz']:.2f} Hz, "
        f"k2_R4_max={c4_10['tidal_love_k2_R4_max']:.3e}"
    )
    c5m = res["channel5"]["magnetar_birefringence_ixpe"]
    print(
        f"  [Ch5] dn_RF2/dn_QED={c5m['ratio_delta_n_RF2_over_QED']:.3e} | "
        f"UPC={res['channel5']['upc_light_by_light'][0]['rel_shift_dim8_EFT_over_QED']:.3e} | "
        f"M_PS(1-loop)={c5_ps['M_PS_1loop_LR_GeV']:.3e} GeV"
    )


if __name__ == "__main__":
    main()
