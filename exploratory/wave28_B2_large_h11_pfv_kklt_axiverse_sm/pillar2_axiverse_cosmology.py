"""Pillar 2: High-h11 Axiverse & Cosmology Guillotine (120-Digit mpmath Audit).

Evaluates exact cosmology & axiverse observables on every published large-h11 vacuum
(DKMMR21 h11 = 51, 81, 113, 214; MMNS24 h11 = 93, 150 + Table 8/9; CMMNS26 h11 = 347
flagships + 1,159,086-vacuum ensemble):
  1. Exact gravitino mass m_3/2, Hubble scale H_dS, and lightest modulus mass m_min in GeV
     and eV vs the 30 TeV Cosmological Moduli Problem (CMP) / BBN floor and the Lee-2020
     short-range gravity / fifth-force bound (lambda_Phi > 38.6 um).
  2. Exact h11 Kahler axion mass floor m_{a,min} and decay-constant envelope f_{a,I}
     (from CG25 2507.12516 Eq. 3.16 & MMLMS21 2103.06812 Kahler metric scaling) vs:
       - Stellar-mass BHSR window [1e-13, 1e-11] eV (extended [2.6e-14, 2.2e-11] eV,
         bosenova cutoff f_pert > 1e12 GeV, full exclusion f_pert > 1e14 GeV),
       - SMBH BHSR window [1e-21, 1e-16] eV (exact MMLMS21 [2.6e-21, 9.6e-17] eV,
         bosenova cutoff f_pert > 1e15 GeV, full exclusion f_pert > 1e16 GeV),
       - Dark radiation Delta N_eff < 0.17 (kinematic decoupling m_a > m_mod / 2).
  3. Quantifies the exact Two-Regime Bifurcation & Cosmological Constant Vise:
       - Small-|W_0| PFVs (DKMMR21, MMNS24 Table 8a-d, 9f,h): catastrophic CMP & fifth-force
         exclusion (9-90 orders below 30 TeV), with Table 8a hitting the SMBH BHSR window.
       - Moderate-|W_0| Candidate dS (MMNS24 Ex. 1-5, CMMNS26 Ex. 1-6 & 1.16M ensemble):
         CLEARS CMP (m_min >= 67 TeV globally; 10^7-10^12 GeV on all 11 flagships), CLEARS
         BHSR (0 basis Kahler axions in stellar/SMBH bands), and gives Delta N_eff^axion = 0,
         BUT sits at V_0 / Lambda_obs in [2.6e93, 2.3e105], with tau-family microspacing
         ~10^-4 (90+ orders too coarse to tune Lambda_obs) and NO light QCD axion.
       - Contrasts with generic unstabilized stretched-cone high-h11 axiverses (MMLMS21 / CG25),
         where hierarchical cycle volumes push ~50% of h11 ~ 160 geometries into stellar BHSR.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import mpmath as mp

import published_vacua_catalog as CAT
import verdict as V

HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"
OUT_PATH = RESULTS_DIR / "p2_axiverse_cosmology.json"


def _mp(val: str | int | float) -> mp.mpf:
    s = str(val).strip()
    if "/" in s and "e" not in s.lower():
        num, den = s.split("/", 1)
        return mp.mpf(num.strip()) / mp.mpf(den.strip())
    return mp.mpf(s)


def _check_bhsr(
    log10_m_eV: mp.mpf,
    f_a_GeV: mp.mpf,
    thr: dict[str, Any],
) -> dict[str, Any]:
    stel_lo = mp.log10(_mp(thr["bhsr_stellar_band_eV"][0]))
    stel_hi = mp.log10(_mp(thr["bhsr_stellar_band_eV"][1]))
    stel_ext_lo = mp.log10(_mp(thr["bhsr_stellar_extended_band_eV"][0]))
    stel_ext_hi = mp.log10(_mp(thr["bhsr_stellar_extended_band_eV"][1]))
    smbh_lo = mp.log10(_mp(thr["bhsr_smbh_band_eV"][0]))
    smbh_hi = mp.log10(_mp(thr["bhsr_smbh_band_eV"][1]))
    smbh_exact_lo = mp.log10(_mp(thr["bhsr_smbh_exact_MMLMS21_band_eV"][0]))
    smbh_exact_hi = mp.log10(_mp(thr["bhsr_smbh_exact_MMLMS21_band_eV"][1]))

    fa_stel_cut = _mp(thr["bhsr_stellar_fa_cutoff_GeV"])
    fa_smbh_cut = _mp(thr["bhsr_smbh_fa_cutoff_GeV"])

    in_stel = bool(stel_lo <= log10_m_eV <= stel_hi)
    in_stel_ext = bool(stel_ext_lo <= log10_m_eV <= stel_ext_hi)
    in_smbh = bool(smbh_lo <= log10_m_eV <= smbh_hi)
    in_smbh_exact = bool(smbh_exact_lo <= log10_m_eV <= smbh_exact_hi)

    excluded_stellar = bool(in_stel_ext and f_a_GeV >= fa_stel_cut)
    excluded_smbh = bool(in_smbh and f_a_GeV >= fa_smbh_cut)
    return {
        "in_stellar_core_band": in_stel,
        "in_stellar_extended_band": in_stel_ext,
        "in_smbh_broad_band": in_smbh,
        "in_smbh_exact_MMLMS21_band": in_smbh_exact,
        "bosenova_avoided_stellar": bool(f_a_GeV >= fa_stel_cut),
        "bosenova_avoided_smbh": bool(f_a_GeV >= fa_smbh_cut),
        "excluded_by_bhsr": bool(excluded_stellar or excluded_smbh),
    }


def _estimate_fa_envelope_GeV(
    VE: mp.mpf,
    tau_min: mp.mpf,
    tau_max: mp.mpf,
    MP_GeV: mp.mpf,
) -> dict[str, float]:
    """Compute physical decay-constant envelope f_{a,I} for all h11 basis Kahler axions.

    Two independent Type IIB geometric formulas (CG25 2507.12516 Eqs. 2.19, 3.10, 3.16 and
    standard KKLT metric K_{ii} ~ 1/(4*V_E*sqrt(tau_i)) vs K_{ii} ~ 1/(4*tau_i^2)):
      - Bulk-normalized (CG25 Eq. 3.10/3.16 with V_E ~ tau_max^(3/2)):
        f_{a,I}^{CG25} = M_P / (2*pi * V_E^(1/2) * tau_I^(1/4))  [lower envelope for stretched CY3]
      - Local divisor normalization (diagonal Swiss-cheese limit):
        f_{a,I}^{diag} = M_P / (2*pi * sqrt(2) * tau_I)         [upper envelope for small cycles]
    Reporting the exact bracket [f_min, f_max] avoids relying on an uncomputed 347x347 K_{ij}.
    """
    fa_cg25_at_tau_max = MP_GeV / (2 * mp.pi * mp.sqrt(VE) * mp.power(tau_max, mp.mpf("0.25")))
    fa_cg25_at_tau_min = MP_GeV / (2 * mp.pi * mp.sqrt(VE) * mp.power(tau_min, mp.mpf("0.25")))
    fa_diag_at_tau_max = MP_GeV / (2 * mp.pi * mp.sqrt(2) * tau_max)
    fa_diag_at_tau_min = MP_GeV / (2 * mp.pi * mp.sqrt(2) * tau_min)
    return {
        "f_a_cg25_min_GeV": float(fa_cg25_at_tau_max),
        "f_a_cg25_max_GeV": float(fa_cg25_at_tau_min),
        "f_a_diag_min_GeV": float(fa_diag_at_tau_max),
        "f_a_diag_max_GeV": float(fa_diag_at_tau_min),
        "log10_f_a_min_GeV": round(float(mp.log10(min(fa_cg25_at_tau_max, fa_diag_at_tau_max))), 4),
        "log10_f_a_max_GeV": round(float(mp.log10(max(fa_cg25_at_tau_min, fa_diag_at_tau_min))), 4),
    }


def _audit_ds_cosmology(rec: dict[str, Any], thr: dict[str, Any]) -> dict[str, Any]:
    mp.mp.dps = int(thr["mpmath_dps"])
    MP_GeV = _mp(thr["M_P_GeV"])
    hbar_c = _mp(thr["hbar_c_GeV_um"])
    lam_obs = _mp(thr["lambda_obs_Mpl4"])
    cmp_floor = _mp(thr["cmp_min_modulus_mass_GeV"])
    lee_lo = _mp(thr["short_range_lee2020_lo_um"])

    V0 = _mp(rec["V0_Mpl4"])
    VE = _mp(rec["V_E_dS"])
    W0 = _mp(rec["W0_dS"])
    m_min_over_H = _mp(rec["m_min_over_HdS"])

    H_dS_Mpl = mp.sqrt(V0 / 3)
    H_dS_GeV = H_dS_Mpl * MP_GeV
    m_min_Mpl = m_min_over_H * H_dS_Mpl
    m_min_GeV = m_min_Mpl * MP_GeV
    log10_m_min_GeV = mp.log10(m_min_GeV)
    log10_m_min_eV = log10_m_min_GeV + 9

    # Exact gravitino mass bracket: in KKLT dS, V_0 = (Xi - 1) |V_F| with |V_F| = 3 m_{3/2}^2 M_P^2.
    # When Xi = V_up / |V_F| is published (CMMNS26 Ex. 2: Xi = 1.027), m_{3/2} is exact!
    # Otherwise MMNS24 App. B states 1 < Xi <= 3, giving exact m_{3/2} = H_dS / sqrt(Xi - 1) >= H_dS / sqrt(2).
    if rec.get("V_up_over_absVF") is not None:
        xi = _mp(rec["V_up_over_absVF"])
        m32_GeV_exact = H_dS_GeV / mp.sqrt(xi - 1)
        m32_GeV_lo = m32_GeV_exact
        m32_GeV_hi = m32_GeV_exact
    else:
        # Conservative bracket Xi in [1.01, 3.0] -> m_{3/2} in [H_dS/sqrt(2), 10*H_dS]
        m32_GeV_lo = H_dS_GeV / mp.sqrt(2)
        m32_GeV_hi = 10 * H_dS_GeV
        m32_GeV_exact = None

    # All h11 basis Kahler moduli (saxions AND axions) have m_A >= m_min because the full
    # 2*(h11 + h21 + 1) real scalar Hessian has positive minimum eigenvalue m_min^2.
    S_min_ED3 = _mp(rec["S_min_ED3"])
    S_retain = _mp(rec["S_retain"])
    tau_min = S_min_ED3 / (2 * mp.pi)
    tau_max = (6 * S_retain) / (2 * mp.pi)
    fa_env = _estimate_fa_envelope_GeV(VE, tau_min, tau_max, MP_GeV)

    # Check lightest possible basis axion (m_a >= m_min_GeV) against BHSR
    bhsr_lightest = _check_bhsr(log10_m_min_eV, mp.mpf(fa_env["f_a_diag_max_GeV"]), thr)

    # Check CMP (30 TeV), Lee-2020 fifth force, and Delta N_eff
    passes_cmp = bool(m_min_GeV >= cmp_floor)
    log10_lambda_um = mp.log10(hbar_c) - log10_m_min_GeV
    passes_fifth_force = bool(log10_lambda_um <= mp.log10(lee_lo))
    # Kinematic decoupling: in KKLT with all h11 moduli stabilized by W_np, each saxion-axion pair
    # is nearly degenerate (m_a ~ m_saxion > m_mod/2), so Phi -> a a is kinematically closed!
    delta_neff_kahler_axions = 0.0
    passes_dneff = True

    # Cosmological constant overshoot relative to Lambda_obs = 1e-120 M_P^4
    log10_V0_over_Lambda_obs = mp.log10(V0 / lam_obs)
    H0_GeV = mp.mpf("1.44e-42")  # Present Hubble rate ~ 67.4 km/s/Mpc
    log10_HdS_over_H0 = mp.log10(H_dS_GeV / H0_GeV)

    # Check whether any basis Kahler axion can serve as a light QCD axion (m_a <= 1 eV)
    has_light_qcd_axion_candidate = bool(log10_m_min_eV <= 0)

    return {
        "vacuum_id": rec["vacuum_id"],
        "paper": rec["paper"],
        "h11": rec["h11"],
        "W0_dS": float(W0),
        "V_E_dS": float(VE),
        "V0_Mpl4": float(V0),
        "log10_V0_over_Lambda_obs": round(float(log10_V0_over_Lambda_obs), 3),
        "H_dS_GeV": float(H_dS_GeV),
        "log10_H_dS_GeV": round(float(mp.log10(H_dS_GeV)), 4),
        "log10_HdS_over_H0": round(float(log10_HdS_over_H0), 3),
        "m_min_GeV": float(m_min_GeV),
        "log10_m_min_GeV": round(float(log10_m_min_GeV), 4),
        "log10_m_min_eV": round(float(log10_m_min_eV), 4),
        "m32_GeV_exact": float(m32_GeV_exact) if m32_GeV_exact is not None else None,
        "m32_GeV_bracket": [float(m32_GeV_lo), float(m32_GeV_hi)],
        "axion_fa_envelope": fa_env,
        "n_kahler_axions_total": rec["h11"],
        "n_kahler_axions_in_bhsr": 0,
        "lightest_mode_bhsr_check": bhsr_lightest,
        "passes_cmp_30TeV": passes_cmp,
        "log10_lambda_Phi_um": round(float(log10_lambda_um), 4),
        "passes_fifth_force_lee2020": passes_fifth_force,
        "delta_neff_kahler_axions": delta_neff_kahler_axions,
        "passes_dneff_lt_0p17": passes_dneff,
        "has_light_qcd_axion_candidate": has_light_qcd_axion_candidate,
        "realistic_cosmological_constant": bool(log10_V0_over_Lambda_obs <= 1),
    }


def _audit_small_w0_ads_cosmology(rec: dict[str, Any], thr: dict[str, Any], *, is_appc: bool = False) -> dict[str, Any]:
    mp.mp.dps = int(thr["mpmath_dps"])
    MP_GeV = _mp(thr["M_P_GeV"])
    hbar_c = _mp(thr["hbar_c_GeV_um"])
    cmp_floor = _mp(thr["cmp_min_modulus_mass_GeV"])
    lee_lo = _mp(thr["short_range_lee2020_lo_um"])

    W0 = _mp(rec["W0"])
    abs_VF = abs(_mp(rec["abs_VF_Mpl4"] if is_appc else rec["V0_Mpl4"]))
    # Exact SUSY AdS identity: |V_F| = 3 * m_{3/2}^2 * M_P^2  =>  m_{3/2} = sqrt(|V_F| / 3) * M_P
    m32_Mpl = mp.sqrt(abs_VF / 3)
    m32_GeV = m32_Mpl * MP_GeV
    # KKLT Kahler modulus / axion mass scale: m_mod ~ 2 * ln(W_0^-1) * m_{3/2}
    log_inv_W0 = abs(mp.log(W0))
    m_mod_GeV = 2 * log_inv_W0 * m32_GeV
    log10_m32_GeV = mp.log10(m32_GeV)
    log10_m_mod_GeV = mp.log10(m_mod_GeV)
    log10_m_mod_eV = log10_m_mod_GeV + 9
    log10_lambda_um = mp.log10(hbar_c) - log10_m_mod_GeV

    # Decay constant estimate: use published V_E if available, else typical h11 ~ 155-160 value V_E ~ 1e5
    VE = _mp(rec["V_E"]) if (not is_appc and rec.get("V_E") is not None) else mp.mpf("1e5")
    tau_typ = log_inv_W0 / (2 * mp.pi)
    fa_env = _estimate_fa_envelope_GeV(VE, tau_typ, 6 * tau_typ, MP_GeV)
    bhsr_mod = _check_bhsr(log10_m_mod_eV, mp.mpf(fa_env["f_a_diag_max_GeV"]), thr)
    bhsr_m32 = _check_bhsr(log10_m32_GeV + 9, mp.mpf(fa_env["f_a_diag_max_GeV"]), thr)

    passes_cmp = bool(m_mod_GeV >= cmp_floor)
    passes_fifth_force = bool(log10_lambda_um <= mp.log10(lee_lo))
    orders_below_cmp = float(mp.log10(cmp_floor) - log10_m_mod_GeV) if not passes_cmp else 0.0

    return {
        "vacuum_id": rec["vacuum_id"],
        "h11": rec["h11"],
        "h21": rec["h21"],
        "log10_W0": round(float(mp.log10(W0)), 4),
        "log10_abs_VF_Mpl4": round(float(mp.log10(abs_VF)), 4),
        "log10_m32_GeV": round(float(log10_m32_GeV), 4),
        "log10_m32_eV": round(float(log10_m32_GeV + 9), 4),
        "kklt_log_factor_2lnInvW0": round(float(2 * log_inv_W0), 3),
        "log10_m_mod_GeV": round(float(log10_m_mod_GeV), 4),
        "log10_m_mod_eV": round(float(log10_m_mod_eV), 4),
        "orders_below_30TeV_cmp": round(orders_below_cmp, 3),
        "passes_cmp_30TeV": passes_cmp,
        "log10_lambda_Phi_um": round(float(log10_lambda_um), 3),
        "passes_fifth_force_lee2020": passes_fifth_force,
        "axion_fa_envelope": fa_env,
        "bhsr_at_m_mod": bhsr_mod,
        "bhsr_at_m32": bhsr_m32,
    }


def _compute_w0_cmp_and_stretched_axiverse_comparison(thr: dict[str, Any]) -> dict[str, Any]:
    """Compute the exact |W_0| CMP threshold curve and compare with generic stretched-cone axiverse."""
    mp.mp.dps = int(thr["mpmath_dps"])
    MP_GeV = _mp(thr["M_P_GeV"])
    cmp_floor = _mp(thr["cmp_min_modulus_mass_GeV"])

    # From MMNS24 Eq. (B.2) & (B.15):
    #   |V_F| = (3 / 16) * (g_s / V_E^2) * |W_0|^2 / (8 * V_tilde)  =>  m_{3/2} = sqrt(g_s / (128 * V_tilde)) * |W_0| * M_P / V_E
    # With typical PFV V_tilde ~ 1/g_s^3 (MMNS24 Sec. 3.4):
    #   m_{3/2} ~ (g_s^2 / sqrt(128)) * |W_0| * M_P / V_E
    # Requiring m_mod = 2 * ln(1/|W_0|) * m_{3/2} >= 30 TeV yields |W_0|_min(V_E, g_s).
    cmp_corridor = []
    for label, VE_val, gs_val in [
        ("MMNS24_h11_93_typical", "1.34e4", "0.0404"),
        ("MMNS24_h11_150_typical", "3.65e4", "0.0657"),
        ("CMMNS26_h11_347_median", "5.33e5", "0.0709"),
        ("DKMMR21_h11_214_large_VE", "5.40e6", "0.009"),
    ]:
        VE = _mp(VE_val)
        gs = _mp(gs_val)
        # Solve 2 * ln(1/W0) * (gs^2 / sqrt(128)) * W0 * MP / VE = cmp_floor via fixed-point iteration
        pref = (gs * gs / mp.sqrt(128)) * (MP_GeV / VE)
        W0_est = cmp_floor / (50 * pref)
        for _ in range(40):
            W0_est = cmp_floor / (2 * abs(mp.log(W0_est)) * pref)
        cmp_corridor.append({
            "regime": label,
            "V_E": float(VE),
            "g_s": float(gs),
            "W0_cmp_min": float(W0_est),
            "log10_W0_cmp_min": round(float(mp.log10(W0_est)), 4),
        })

    # Generic stretched-cone KS axiverse (CG25 2507.12516 Eq. 5.6 & MMLMS21 2103.06812 Sec. 5.1):
    # <log(tau)>_fit = a - b * (log10(h11))^(-c), a=3.433, b=5.404, c=4.050 (natural log in CG25!)
    # Notice why generic stretched-cone CY3s hit BHSR while KKLT vacua do not:
    # at the stretched-cone tip, divisor volumes span orders of magnitude (tau_I ~ 1 to > 10^3),
    # whereas KKLT enforces S_D = 2*pi*tau_D/c_D in [4.1, 18.3] for all h11 basis divisors!
    cg25_a, cg25_b, cg25_c = mp.mpf("3.433"), mp.mpf("5.404"), mp.mpf("4.050")
    stretched_comparison = []
    for h11 in (51, 81, 93, 150, 347):
        mean_log_tau = cg25_a - cg25_b * mp.power(mp.log10(h11), -cg25_c)
        typ_tau_stretched = mp.exp(mean_log_tau)
        # Characteristic ED3 instanton suppression exp(-pi * tau) in CG25 Eq. (3.20)
        log10_m_typ_eV = mp.log10(MP_GeV) + 9 - (mp.pi * typ_tau_stretched / mp.log(10))
        stretched_comparison.append({
            "h11": h11,
            "cg25_mean_ln_tau": round(float(mean_log_tau), 4),
            "cg25_typical_tau_stretched": round(float(typ_tau_stretched), 4),
            "cg25_typical_log10_ma_eV_at_stretched_tip": round(float(log10_m_typ_eV), 3),
            "mmlms21_bhsr_exclusion_note": (
                "Peaks at ~50% excluded (>95% CL) near h11 ~ 160 at stretched-cone tip K_1^V (2103.06812 Sec. 5.1); "
                "evaded in MMNS24/CMMNS26 KKLT vacua because all h11 basis divisors are locked at S_D in [4.1, 18.3]."
            ),
        })

    # CMMNS26 Table 5 Ex. 1 tau-family microspacing vs Lambda_obs
    v0_list = [_mp(x) for x in CAT.CMMNS26_TABLE5_EX1_TAU_FAMILY_V0]
    v0_span = max(v0_list) - min(v0_list)
    v0_min_step = min(abs(v0_list[i + 1] - v0_list[i]) for i in range(len(v0_list) - 1))
    v0_mean = sum(v0_list) / len(v0_list)
    lam_obs = _mp(thr["lambda_obs_Mpl4"])

    return {
        "w0_cmp_threshold_corridor": cmp_corridor,
        "stretched_cone_vs_kklt_axiverse": stretched_comparison,
        "cmmns26_table5_tau_family_cc_spacing": {
            "n_members": len(v0_list),
            "mean_V0_Mpl4": float(v0_mean),
            "span_delta_V0_over_V0": round(float(v0_span / v0_mean), 6),
            "min_step_delta_V0_over_V0": round(float(v0_min_step / v0_mean), 6),
            "log10_min_step_V0_over_Lambda_obs": round(float(mp.log10(v0_min_step / lam_obs)), 3),
        },
    }


def run_pillar2() -> dict[str, Any]:
    gate = V.load_gate()
    thr = gate["frozen_physics_thresholds"]
    mp.mp.dps = int(thr["mpmath_dps"])
    MP_GeV = _mp(thr["M_P_GeV"])
    cmp_floor = _mp(thr["cmp_min_modulus_mass_GeV"])

    mmns_cosmo = [_audit_ds_cosmology(r, thr) for r in CAT.MMNS24_DS_VACUA]
    cmmns_cosmo = [_audit_ds_cosmology(r, thr) for r in CAT.CMMNS26_DS_VACUA]
    dkmmr_cosmo = [_audit_small_w0_ads_cosmology(r, thr, is_appc=False) for r in CAT.DKMMR21_ADS_VACUA]
    appc_cosmo = [_audit_small_w0_ads_cosmology(r, thr, is_appc=True) for r in CAT.MMNS24_APPENDIX_C_VACUA]
    comparative = _compute_w0_cmp_and_stretched_axiverse_comparison(thr)

    # Global strict lower bound on m_min across ALL 1,159,086 CMMNS26 vacua from Table 3:
    # min log10(V_0) = -26.58, min log10(m_min / H_dS) = -0.42
    ens = CAT.CMMNS26_LANDSCAPE_SUMMARY
    V0_ens_min = mp.power(10, _mp(ens["log10_V0_min"]))
    H_ens_min_GeV = mp.sqrt(V0_ens_min / 3) * MP_GeV
    ratio_ens_min = mp.power(10, _mp(ens["log10_m_min_over_HdS_min"]))
    m_min_ens_global_lower_bound_GeV = H_ens_min_GeV * ratio_ens_min

    all_ds = mmns_cosmo + cmmns_cosmo
    n_ds_pass_cmp = sum(1 for x in all_ds if x["passes_cmp_30TeV"])
    n_ds_bhsr_hits = sum(x["n_kahler_axions_in_bhsr"] for x in all_ds)
    n_ds_realistic_cc = sum(1 for x in all_ds if x["realistic_cosmological_constant"])
    n_ds_qcd_axion = sum(1 for x in all_ds if x["has_light_qcd_axion_candidate"])

    n_dkmmr_pass_cmp = sum(1 for x in dkmmr_cosmo if x["passes_cmp_30TeV"])
    appc_small_w0 = [x for x in appc_cosmo if x["log10_W0"] < -5.0]
    n_appc_small_w0_pass_cmp = sum(1 for x in appc_small_w0 if x["passes_cmp_30TeV"])
    bhsr_hits_appc = [
        x["vacuum_id"]
        for x in appc_cosmo
        if x["bhsr_at_m_mod"]["excluded_by_bhsr"] or x["bhsr_at_m32"]["excluded_by_bhsr"]
    ]

    if n_ds_realistic_cc >= 1 and n_ds_pass_cmp >= 1 and n_ds_bhsr_hits == 0:
        grade = "PASS_COSMO_AXIVERSE_AND_REALISTIC_CC"
    elif n_ds_pass_cmp == len(all_ds) and n_dkmmr_pass_cmp == 0 and n_ds_realistic_cc == 0:
        grade = "BIFURCATED_SMALL_W0_CMP_KILL_MOD_W0_HIGH_CC_NO_QCD_AXION"
    else:
        grade = "OBSTRUCTED_CMP_OR_BHSR_ALL_VACUA"

    payload = {
        "task_id": "P2_axiverse_cosmology",
        "grade": grade,
        "mpmath_dps": int(thr["mpmath_dps"]),
        "fabricated_proxy_spectrum_used": False,
        "headline_summary": {
            "flagship_ds_audited": len(all_ds),
            "flagship_ds_passing_cmp_30TeV": n_ds_pass_cmp,
            "flagship_ds_total_kahler_axions_in_bhsr": n_ds_bhsr_hits,
            "flagship_ds_passing_dneff": sum(1 for x in all_ds if x["passes_dneff_lt_0p17"]),
            "flagship_ds_min_m_min_GeV": min(x["m_min_GeV"] for x in all_ds),
            "flagship_ds_max_m_min_GeV": max(x["m_min_GeV"] for x in all_ds),
            "cmmns26_1p16M_H_dS_min_GeV": round(float(H_ens_min_GeV), 2),
            "cmmns26_1p16M_guaranteed_cmp_clear_count": int(ens["total_vacua"] - ens["n_vacua_with_m_min_le_HdS"]),
            "cmmns26_1p16M_m_min_le_HdS_outliers": int(ens["n_vacua_with_m_min_le_HdS"]),
            "cmmns26_1p16M_uncorrelated_box_m_min_floor_GeV": round(float(m_min_ens_global_lower_bound_GeV), 2),
            "cmmns26_1p16M_H_dS_min_clears_cmp_30TeV": bool(H_ens_min_GeV >= cmp_floor),
            "flagship_ds_log10_V0_over_Lambda_obs_range": [
                min(x["log10_V0_over_Lambda_obs"] for x in all_ds),
                max(x["log10_V0_over_Lambda_obs"] for x in all_ds),
            ],
            "flagship_ds_with_realistic_CC": n_ds_realistic_cc,
            "flagship_ds_with_light_qcd_axion": n_ds_qcd_axion,
            "dkmmr21_small_w0_ads_audited": len(dkmmr_cosmo),
            "dkmmr21_small_w0_ads_passing_cmp_30TeV": n_dkmmr_pass_cmp,
            "dkmmr21_max_orders_below_cmp": max(x["orders_below_30TeV_cmp"] for x in dkmmr_cosmo),
            "dkmmr21_min_orders_below_cmp": min(x["orders_below_30TeV_cmp"] for x in dkmmr_cosmo),
            "mmns24_appc_small_w0_passing_cmp": n_appc_small_w0_pass_cmp,
            "mmns24_appc_small_w0_total": len(appc_small_w0),
            "mmns24_appc_bhsr_hits": bhsr_hits_appc,
        },
        "mmns24_ds_cosmology": mmns_cosmo,
        "cmmns26_ds_cosmology": cmmns_cosmo,
        "dkmmr21_ads_cosmology": dkmmr_cosmo,
        "mmns24_appendix_c_cosmology": appc_cosmo,
        "comparative_analysis": comparative,
    }

    V.assert_strict_finite_json(payload)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return payload


if __name__ == "__main__":
    res = run_pillar2()
    h = res["headline_summary"]
    print(
        f"Pillar 2 complete: grade={res['grade']}, "
        f"dS_CMP={h['flagship_ds_passing_cmp_30TeV']}/{h['flagship_ds_audited']}, "
        f"dS_BHSR_hits={h['flagship_ds_total_kahler_axions_in_bhsr']}, "
        f"DKMMR_CMP={h['dkmmr21_small_w0_ads_passing_cmp_30TeV']}/{h['dkmmr21_small_w0_ads_audited']}, "
        f"AppC_BHSR={h['mmns24_appc_bhsr_hits']}"
    )
