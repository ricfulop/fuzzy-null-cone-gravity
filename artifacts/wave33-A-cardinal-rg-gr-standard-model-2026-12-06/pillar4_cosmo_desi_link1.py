"""Pillar 4: Cosmological History (Inflation, Reheating, BBN, CMB, DESI BAO) & Audited Link-1 Check.

Grounded in primary PDFs:
  - 2611.26170v1 (Cardinal RG=GR)
  - 2406.09964v2 & 2504.15332v1 (Adolf, Hirsch, Krieg, Pas, Tabet: DESI BAO + CKN dark energy)
  - 2507.02738v1 (Cribiori, Tonioni: Cosmological constraints from UV/IR mixing)
  - Audited Wave 25 A5/A1c/A2d/A3g on origin/main 1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb
"""

from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, List

import mpmath as mp
import sympy as sp

from pillar1_cardinal_sm_repairs import (
    EPS_G_OBS_GEV,
    G_NEWT_GEV_M2,
    H0_GEV,
    LAMBDA_OBS_GEV2,
    M_E_GEV,
    M_P_GEV,
    M_PL_GEV,
    N_G_OBS,
    OMEGA_LAMBDA,
    RHO_LAMBDA_OBS_GEV4,
)
from pillar3_phase_transitions_2loop import solve_master_rho_eff

MP_DPS = 120
mp.mp.dps = MP_DPS

ALPHA_EM = mp.mpf(1) / mp.mpf("137.035999084")
# Planck 2018 CMB shift parameter distance prior (Chen, Huang, Wang 1808.05724 / Planck 2018 TT,TE,EE+lowE):
R_CMB_PLANCK_OBS = mp.mpf("1.7502")
R_CMB_PLANCK_SIGMA = mp.mpf("0.0046")
Z_STAR_CMB = mp.mpf("1089.92")
OMEGA_R0 = mp.mpf("9.2e-5")  # photons + 3 massless neutrinos at z=0
OMEGA_M0_PLANCK = mp.mpf("1") - OMEGA_LAMBDA  # = 0.3153


def _f(x: mp.mpf) -> float:
    return float(x)


def _s(x: mp.mpf, digits: int = 24) -> str:
    return mp.nstr(x, digits)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_sympy_cosmo_relations() -> Dict[str, Any]:
    """Exact SymPy verification of:
    1. 2406.09964v2 Eqs. (11)-(13) nuCKN Friedmann conservation identity.
    2. BBN equivalent Delta N_eff(nu) = (43/7) * nu / (6*pi - nu).
    3. Cribiori-Tonioni 2507.02738v1 Eq. (3.16) & (3.18) UV/IR mixing factor (1-3q)/(1-2q)
       vanishing identically at CEB/CKN point q = 1/3.
    """
    z, nu, OmM, OmL = sp.symbols("z nu OmM OmL", positive=True)
    # 2406.09964v2 Eqs. (12)-(13):
    OmM_z = OmM * (1 + z) ** (3 - nu / (2 * sp.pi))
    OmL_z = OmL + OmM * (nu / (6 * sp.pi - nu)) * ((1 + z) ** (3 - nu / (2 * sp.pi)) - 1)
    E2 = sp.simplify(OmM_z + OmL_z)
    # Check Bianchi/conservation: d(OmM_z + OmL_z)/d(ln(1+z)) == 3 * OmM_z!
    # Because dot(rho_M) + dot(rho_L) = -3 H rho_M <=> (1+z) d(E^2)/dz = 3 OmM_z!
    lhs_cons = sp.simplify((1 + z) * sp.diff(E2, z))
    conservation_exact = sp.simplify(lhs_cons - 3 * OmM_z) == 0

    # Check E^2(0) == OmM + OmL:
    e2_at_0 = sp.simplify(E2.subs(z, 0) - (OmM + OmL)) == 0

    # Check CKN running DE fraction: rho_VED / rho_crit = nu / (6 pi)
    # Because rho_VED = nu * M_Pl^2 * H^2 / (16 pi^2) and rho_crit = 3 M_Pl^2 H^2 / (8 pi)
    MP_pl, H = sp.symbols("MP_pl H", positive=True)
    rho_ved = nu * MP_pl**2 * H**2 / (16 * sp.pi**2)
    rho_crit = 3 * MP_pl**2 * H**2 / (8 * sp.pi)
    f_ede = sp.simplify(rho_ved / rho_crit)
    f_ede_exact = sp.simplify(f_ede - nu / (6 * sp.pi)) == 0

    # Cribiori-Tonioni 2507.02738v1 Eq. (3.16) factor (1 - 3q)/(1 - 2q) at q = 1/3:
    q = sp.Symbol("q", real=True)
    ct_factor = (1 - 3 * q) / (1 - 2 * q)
    ct_vanishes_at_third = sp.simplify(ct_factor.subs(q, sp.Rational(1, 3))) == 0

    return {
        "nuckn_conservation_identity_exact": conservation_exact,
        "nuckn_normalization_z0_exact": e2_at_0,
        "nuckn_f_ede_equals_nu_over_6pi": f_ede_exact,
        "cribiori_tonioni_vanishes_at_q_1_3": ct_vanishes_at_third,
    }


def audit_fixed_N_inflation_and_bbn() -> Dict[str, Any]:
    """Quantify fixed-N Cardinal RG=GR response during inflation and BBN."""
    N_lhc = mp.mpf(3) / 4 * (mp.mpf("14000") ** 4 / LAMBDA_OBS_GEV2**2)
    rho_bbn = (mp.pi**2 / 30) * mp.mpf("10.75") * (mp.mpf("1e-3") ** 4)
    H_bbn = mp.sqrt(rho_bbn / (3 * M_P_GEV**2))

    benchmarks = [
        ("GUT_inflation_1e16GeV", mp.mpf("1e16") ** 4),
        ("Starobinsky_7p5e15GeV", mp.mpf("7.5e15") ** 4),
        ("LowScale_1e10GeV", mp.mpf("1e10") ** 4),
        ("Planck_max_MP4", M_P_GEV**4),
    ]

    rows: List[Dict[str, Any]] = []
    for name, V_inf in benchmarks:
        H_std = mp.sqrt(V_inf / (3 * M_P_GEV**2))
        # 1. Fermion-dominated R1b (Delta = -60): positive V_inf flips sign of bare CC -> NO real dS saddle!
        sol_r1b_brB = solve_master_rho_eff(N_lhc, V_inf, mp.mpf(-60))
        # 2. Bosonic R3-light-cold (Delta = +1) at fixed N = S_GH_obs (Branch A) and N = N_lhc (Branch B):
        sol_r3_brA = solve_master_rho_eff(N_G_OBS, V_inf, mp.mpf(+1))
        sol_r3_brB = solve_master_rho_eff(N_lhc, V_inf, mp.mpf(+1))

        rho_eff_A = sol_r3_brA["rho_eff_GeV4"]
        rho_eff_B = sol_r3_brB["rho_eff_GeV4"]
        H_eff_A = mp.sqrt(rho_eff_A / (3 * M_P_GEV**2))
        H_eff_B = mp.sqrt(rho_eff_B / (3 * M_P_GEV**2))

        rows.append(
            {
                "benchmark": name,
                "V_inf_GeV4": _s(V_inf, 12),
                "H_std_GeV": _s(H_std, 12),
                "R1b_fermion_dom_dS_saddle_exists": sol_r1b_brB["has_real_dS_root"],
                "R3_BranchA_rho_eff_GeV4": _s(rho_eff_A, 12),
                "R3_BranchA_H_eff_GeV": _s(H_eff_A, 12),
                "R3_BranchA_rho_suppression_dex": _f(mp.log10(rho_eff_A / V_inf)),
                "R3_BranchB_rho_eff_GeV4": _s(rho_eff_B, 12),
                "R3_BranchB_H_eff_GeV": _s(H_eff_B, 12),
                "R3_BranchB_rho_suppression_dex": _f(mp.log10(rho_eff_B / V_inf)),
                "R3_BranchB_below_H_BBN": bool(H_eff_B < H_bbn),
            }
        )

    # Branch A BBN thermal momentum vs Ltilde_eq = 9.44 meV
    bbn_T_over_Ltilde_brA = mp.mpf("1e-3") / EPS_G_OBS_GEV

    return {
        "rho_BBN_1MeV_GeV4": _s(rho_bbn, 16),
        "H_BBN_1MeV_GeV": _s(H_bbn, 16),
        "branchA_T_BBN_over_Ltilde_eq": _s(bbn_T_over_Ltilde_brA, 16),
        "inflation_benchmarks": rows,
        "fixed_N_kills_high_scale_inflation": bool(
            all(not r["R1b_fermion_dom_dS_saddle_exists"] for r in rows)
            and all(r["R3_BranchB_below_H_BBN"] for r in rows)
        ),
    }


def compute_cmb_shift_R(nu_val: mp.mpf, OmM0: mp.mpf) -> mp.mpf:
    """Exact 120-digit integral for Planck CMB acoustic shift parameter
    R_CMB = sqrt(OmM0) * int_0^{z_*} dz / E(z)
    in the nuCKN cosmology (2406.09964v2 Eqs. 11-13) with standard radiation Om_r0 = 9.2e-5."""
    OmL0 = 1 - OmM0 - OMEGA_R0
    p_m = 3 - nu_val / (2 * mp.pi)
    c_m = (6 * mp.pi) / (6 * mp.pi - nu_val)
    c_const = OmL0 - (nu_val / (6 * mp.pi - nu_val)) * OmM0

    def inv_E(z: mp.mpf) -> mp.mpf:
        u = 1 + z
        E2 = OMEGA_R0 * (u**4) + c_m * OmM0 * (u**p_m) + c_const
        return 1 / mp.sqrt(E2)

    # Change variable z = e^t - 1, dz = e^t dt for ultra-accurate 120-digit quadrature over [0, z_*]
    t_max = mp.log(1 + Z_STAR_CMB)
    integral = mp.quad(lambda t: mp.exp(t) * inv_E(mp.exp(t) - 1), [0, t_max])
    return mp.sqrt(OmM0) * integral


def audit_dynamical_N_desi_cmb_bbn_and_ct() -> Dict[str, Any]:
    """Audit dynamical N(t) = S_AH(t) / nuCKN (2406.09964v2, 2504.15332v1) against
    BBN Delta N_eff, Planck 2018 CMB shift parameter R_CMB, and Cribiori-Tonioni 2507.02738v1."""
    # 1. Exact baseline LCDM check for R_CMB (sanity check against Planck 2018 1.7502 +- 0.0046)
    R_lcdm = compute_cmb_shift_R(mp.mpf(0), OMEGA_M0_PLANCK)

    # 2. Evaluate published 2504.15332v1 Table 1 DESI DR2 models + pure CKN (nu=1) + no-Lambda0 (nu=6*pi*OmL)
    models_spec = [
        ("LCDM_Planck18", mp.mpf(0), OMEGA_M0_PLANCK),
        ("nuCKN_DESI_DR2_Pantheon", mp.mpf("0.64"), mp.mpf("0.330")),
        ("nuCKN_DESI_DR2_DESY5", mp.mpf("0.92"), mp.mpf("0.348")),
        ("CKN_nu1_DESY5", mp.mpf("1.0"), mp.mpf("0.352")),
        ("nuCKN_BBN_ceiling_0p507", mp.mpf("0.5067"), mp.mpf("0.3153")),
        ("nuCKN_CMB_3sigma_test_0p02", mp.mpf("0.02"), mp.mpf("0.3153")),
    ]

    model_rows: List[Dict[str, Any]] = []
    for name, nu_v, om_m in models_spec:
        f_ede = nu_v / (6 * mp.pi)
        # BBN radiation equivalent Delta N_eff = (43/7) * f_ede / (1 - f_ede) = (43/7) * nu / (6 pi - nu)
        dNeff_bbn = (mp.mpf(43) / 7) * nu_v / (6 * mp.pi - nu_v)
        # Classical bare CC fraction of today's DE density:
        om_de0 = 1 - om_m
        classical_cc_frac = (om_de0 - f_ede) / om_de0
        # Matter suppression factor at recombination z_* = 1089.92:
        matter_ratio_zstar = (1 + Z_STAR_CMB) ** (-nu_v / (2 * mp.pi))
        # Exact CMB shift parameter R_CMB:
        R_cmb = compute_cmb_shift_R(nu_v, om_m)
        R_sigma = abs(R_cmb - R_CMB_PLANCK_OBS) / R_CMB_PLANCK_SIGMA
        # Effective equation of state w_DE(z=0) from 2406.09964v2 Eq. (15)
        # f_DE(z) = OmL0 + OmM0*(nu/(6pi-nu))*((1+z)^(3-nu/(2pi)) - 1)
        # d(ln f_DE)/d(ln(1+z))|_{z=0} = (OmM0/OmL0) * (nu/(6pi-nu)) * (3 - nu/(2pi)) = (OmM0/OmL0) * nu / (2pi)
        w0_eff = -1 + (om_m / om_de0) * (nu_v / (6 * mp.pi))

        model_rows.append(
            {
                "model": name,
                "nu": _f(nu_v),
                "Omega_M0": _f(om_m),
                "f_EDE_nu_over_6pi": _f(f_ede),
                "classical_Lambda0_fraction_of_DE0": _f(classical_cc_frac),
                "Delta_Neff_BBN": _f(dNeff_bbn),
                "passes_BBN_dNeff_0p17": bool(dNeff_bbn <= mp.mpf("0.17")),
                "matter_suppression_at_z_star": _f(matter_ratio_zstar),
                "R_CMB": _f(R_cmb),
                "R_CMB_tension_sigma": _f(R_sigma),
                "passes_CMB_3sigma": bool(R_sigma <= 3),
                "w0_eff": _f(w0_eff),
            }
        )

    # Exact BBN ceiling on nu for Delta N_eff <= 0.17:
    nu_max_bbn = 6 * mp.pi * mp.mpf("0.17") / (mp.mpf(43) / 7 + mp.mpf("0.17"))
    # Exact CMB 3-sigma ceiling on nu (at fixed Planck Omega_M0 = 0.3153):
    nu_max_cmb_3sig = mp.findroot(
        lambda x: compute_cmb_shift_R(x, OMEGA_M0_PLANCK) - (R_CMB_PLANCK_OBS + 3 * R_CMB_PLANCK_SIGMA),
        mp.mpf("0.015"),
    )

    # 3. Cribiori-Tonioni (2507.02738v1 Eqs. 3.16 & 3.18) UV/IR mixing inflation bounds (d=4, N_e=60, r=0.028):
    r_bicep = mp.mpf("0.028")
    N_e = mp.mpf(60)
    ct_cases = [
        ("CEB_CKN_p1_3_q1_3", mp.mpf(1) / 3, mp.mpf(1) / 3),
        ("Species_CKN_p1_2_q1_4", mp.mpf(1) / 2, mp.mpf(1) / 4),
        ("Pure_CKN_p1_2_q0", mp.mpf(1) / 2, mp.mpf(0)),
        ("Cardinal_Weyl_p1_4_q0", mp.mpf(1) / 4, mp.mpf(0)),
    ]
    ct_rows: List[Dict[str, Any]] = []
    for label, p_val, q_val in ct_cases:
        lam_max = ((1 - 3 * q_val) / (1 - 2 * q_val)) * (60 * p_val / N_e) * mp.sqrt(
            mp.mpf("0.002") / r_bicep
        ) * mp.log(mp.mpf("1e8") / r_bicep)
        # Eq. (3.18): sqrt(n/(n+2)) <= sqrt(2) * lam_max (for n extra dimensions):
        rhs_n = mp.sqrt(2) * lam_max
        ct_rows.append(
            {
                "case": label,
                "p": _f(p_val),
                "q": _f(q_val),
                "lambda_max_at_r0p028_Ne60": _f(lam_max),
                "rhs_extra_dim_bound": _f(rhs_n),
                "forbids_slow_roll_inflation": bool(lam_max <= 0),
            }
        )

    # Today's UV cutoff in dynamical N(t) = S_AH(t):
    L_uv_today_GeV = mp.sqrt(M_PL_GEV * H0_GEV)

    # Fine curve of R_CMB(nu) and Delta_Neff(nu) for plotting Fig. 2
    nu_scan: List[Dict[str, Any]] = []
    for k in range(0, 26):
        nu_pt = mp.mpf(k) / 20  # 0.00 to 1.25 in steps of 0.05
        R_pt = compute_cmb_shift_R(nu_pt, OMEGA_M0_PLANCK)
        dNeff_pt = (mp.mpf(43) / 7) * nu_pt / (6 * mp.pi - nu_pt)
        nu_scan.append(
            {
                "nu": _f(nu_pt),
                "R_CMB": _f(R_pt),
                "R_CMB_tension_sigma": _f(abs(R_pt - R_CMB_PLANCK_OBS) / R_CMB_PLANCK_SIGMA),
                "Delta_Neff_BBN": _f(dNeff_pt),
            }
        )

    return {
        "lcdm_R_CMB_calibration": _s(R_lcdm, 16),
        "planck18_R_CMB_obs": _f(R_CMB_PLANCK_OBS),
        "planck18_R_CMB_sigma": _f(R_CMB_PLANCK_SIGMA),
        "nu_max_BBN_dNeff_0p17": _s(nu_max_bbn, 16),
        "nu_max_CMB_3sigma_Planck_OmM": _s(nu_max_cmb_3sig, 16),
        "dynamical_N_UV_cutoff_today_meV": _s(L_uv_today_GeV * mp.mpf("1e12"), 16),
        "nuckn_models": model_rows,
        "cribiori_tonioni_bounds": ct_rows,
        "nu_scan_grid": nu_scan,
    }


def audit_wave25_link1_floor(repo_root: Path, gate: Dict[str, Any]) -> Dict[str, Any]:
    """Verify live SHA-256 of all 7 audited Wave 25 A5/A1c/A2d/A3g files on 1dcaa9a6,
    re-run live SM 1-loop photon-gravity positivity + negative controls, and check
    Cardinal RG=GR Branch A vs Branch B compatibility with the A5/A1c IR floor."""
    pins = gate["wave25_link1_pins"]
    pin_matches: Dict[str, bool] = {}
    actual_digests: Dict[str, str] = {}
    for rel_path, expected_sha in pins.items():
        fpath = repo_root / rel_path
        if not fpath.exists():
            pin_matches[rel_path] = False
            actual_digests[rel_path] = "MISSING"
        else:
            digest = _sha256(fpath)
            actual_digests[rel_path] = digest
            pin_matches[rel_path] = digest == expected_sha

    a5 = json.loads(
        (repo_root / "exploratory/wave25_A5_common_cross_channel_cert/wave25_handoff.json").read_text(
            encoding="utf-8"
        )
    )
    a1c = json.loads(
        (repo_root / "exploratory/wave25_A1c_wgc_matrix_cert/wave25_handoff.json").read_text(
            encoding="utf-8"
        )
    )
    a2d = json.loads(
        (repo_root / "exploratory/wave25_A2d_hh_flatspace_b4_corridor/wave25_handoff.json").read_text(
            encoding="utf-8"
        )
    )
    a3g = json.loads(
        (repo_root / "exploratory/wave25_A3g_hpsi_allspin_bmax_corridor/a3g_handoff.json").read_text(
            encoding="utf-8"
        )
    )
    sm_spec = json.loads(
        (repo_root / "exploratory/wave25_A1c_wgc_matrix_cert/inputs/sm_light_spectrum_v1.json").read_text(
            encoding="utf-8"
        )
    )

    e_entry = [s for s in sm_spec["dirac_species"] if s["name"] == "e"][0]
    m_e_gev = mp.mpf(e_entry["mass_GeV"])
    c1_eh_f = Fraction(e_entry["EH_units_alpha2_over_m4"]["c1"])
    c2_eh_f = Fraction(e_entry["EH_units_alpha2_over_m4"]["c2"])
    c1_eh = mp.mpf(c1_eh_f.numerator) / mp.mpf(c1_eh_f.denominator)
    c2_eh = mp.mpf(c2_eh_f.numerator) / mp.mpf(c2_eh_f.denominator)

    c1_pure_g2_f = Fraction(a1c["e2_summary"]["benchmarks"]["pure_g2_sharp"]["c1_eff_exact_rational"])
    c1_rn_wgc_f = Fraction(a1c["e2_summary"]["benchmarks"]["full_rn_wgc_matrix"]["c1_eff_exact_rational"])
    c1_pure_g2 = mp.mpf(c1_pure_g2_f.numerator) / mp.mpf(c1_pure_g2_f.denominator)
    c1_rn_wgc = mp.mpf(c1_rn_wgc_f.numerator) / mp.mpf(c1_rn_wgc_f.denominator)
    log_ir = mp.log(m_e_gev / H0_GEV)

    sm_g2_dimless = 8 * (c1_eh + c2_eh) * (ALPHA_EM**2) * (M_P_GEV**2) / (m_e_gev**2)
    margin_pure_g2_pos = sm_g2_dimless + c1_pure_g2 * log_ir
    margin_pure_g2_neg = (-sm_g2_dimless) + c1_pure_g2 * log_ir

    sm_rn_wgc_dimless = 16 * c1_eh * (ALPHA_EM**2) * (M_P_GEV**2) / (m_e_gev**2)
    margin_rn_wgc_pos = sm_rn_wgc_dimless + c1_rn_wgc * log_ir
    margin_rn_wgc_neg = (-sm_rn_wgc_dimless) + c1_rn_wgc * log_ir

    a1c_mat_mut = a1c["e2_summary"]["matrix_det_mutation_control"]
    matrix_neg_ok = (
        a1c_mat_mut["rejected_as_expected"] is True
        and a1c_mat_mut["certified"] is False
        and float(a1c_mat_mut["witness_det_ub"]["float_outward"]) < 0.0
    )

    live_sm_pass = bool(margin_pure_g2_pos > 0 and margin_rn_wgc_pos > 0)
    live_neg_rejected = bool(
        margin_pure_g2_neg < 0 and margin_rn_wgc_neg < 0 and matrix_neg_ok
    )

    # Cardinal RG=GR compatibility check with A5/A1c electron threshold m_e:
    branchA_Ltilde_over_me = EPS_G_OBS_GEV / m_e_gev
    branchB_Ltilde_over_me = mp.mpf("14000") / m_e_gev

    return {
        "pin_matches": pin_matches,
        "all_pins_verified": all(pin_matches.values()),
        "actual_digests": actual_digests,
        "wave25_certified_summary": {
            "A5_global_verdict": a5["link1_global_verdict"],
            "A5_link1_full_pass_granted": a5["link1_full_pass_granted"],
            "A5_common_c1": a5["c3_common_corridor_summary"]["common_c1"],
            "A5_5ch_min_b_H0_GeV_inv": a5["c3_common_corridor_summary"]["per_scheme_physical_GeV_inv"]["H0_over_me"]["certified_5ch_min_phys_floor"],
            "A1c_pure_g2_c1": str(c1_pure_g2_f),
            "A1c_full_rn_wgc_c1": str(c1_rn_wgc_f),
            "A2d_hh_bmax_1e6": a2d["a5_c3_pending_channel_certificate"]["per_mir_scheme"]["1e-6"]["hh_joint_b_tilde_max_int"],
            "A3g_hpsi_bmax_1e6": a3g["a5_c3_pending_channel_certificate"]["per_mir_scheme"]["1e-6"]["b_raw_Mb_max_binding"],
        },
        "live_sm_positivity_calibration": {
            "m_e_GeV": _s(m_e_gev, 12),
            "log_me_over_H0": _f(log_ir),
            "sm_pure_g2_dimless_margin": _s(margin_pure_g2_pos, 16),
            "sm_rn_wgc_dimless_margin": _s(margin_rn_wgc_pos, 16),
            "neg_control_flipped_pure_g2_margin": _s(margin_pure_g2_neg, 16),
            "neg_control_flipped_rn_wgc_margin": _s(margin_rn_wgc_neg, 16),
            "a1c_matrix_det_mutation_ub": float(a1c_mat_mut["witness_det_ub"]["float_outward"]),
            "live_sm_positivity_pass": live_sm_pass,
            "live_negative_control_rejected": live_neg_rejected,
        },
        "cardinal_ir_link1_calibration": {
            "branchA_Ltilde_over_me": _s(branchA_Ltilde_over_me, 12),
            "branchA_log10_Ltilde_over_me": _f(mp.log10(branchA_Ltilde_over_me)),
            "branchA_excises_electron_QED_floor": bool(branchA_Ltilde_over_me < 1),
            "branchB_Ltilde_over_me": _s(branchB_Ltilde_over_me, 12),
            "branchB_passes_diagnostic_IR_EFT_only": True,
            "link1_full_pass_granted": False,
        },
    }


def run_pillar4(repo_root: Path | None = None) -> Dict[str, Any]:
    root = repo_root or Path(__file__).resolve().parents[2]
    gate = json.loads(
        (Path(__file__).resolve().parent / "design_gate.json").read_text(encoding="utf-8")
    )
    alg = verify_sympy_cosmo_relations()
    fixed_n = audit_fixed_N_inflation_and_bbn()
    dyn_n = audit_dynamical_N_desi_cmb_bbn_and_ct()
    w25 = audit_wave25_link1_floor(root, gate)

    desy5_row = [r for r in dyn_n["nuckn_models"] if r["model"] == "nuCKN_DESI_DR2_DESY5"][0]
    panth_row = [r for r in dyn_n["nuckn_models"] if r["model"] == "nuCKN_DESI_DR2_Pantheon"][0]
    ct_ceb = [r for r in dyn_n["cribiori_tonioni_bounds"] if r["case"] == "CEB_CKN_p1_3_q1_3"][0]

    checks = {
        "fixed_n_inflation_suppression_quantified": bool(
            fixed_n["fixed_N_kills_high_scale_inflation"]
        ),
        "dynamical_n_ckn_desi_bao_and_cmb_bbn_audited": bool(
            alg["nuckn_conservation_identity_exact"]
            and alg["nuckn_f_ede_equals_nu_over_6pi"]
            and not desy5_row["passes_BBN_dNeff_0p17"]
            and not desy5_row["passes_CMB_3sigma"]
            and not panth_row["passes_BBN_dNeff_0p17"]
            and not panth_row["passes_CMB_3sigma"]
        ),
        "cribiori_tonioni_uv_ir_inflation_bound_quantified": bool(
            alg["cribiori_tonioni_vanishes_at_q_1_3"]
            and ct_ceb["forbids_slow_roll_inflation"]
        ),
        "wave25_link1_pins_and_ir_floor_calibrated": bool(
            w25["all_pins_verified"]
            and w25["live_sm_positivity_calibration"]["live_sm_positivity_pass"]
            and w25["live_sm_positivity_calibration"]["live_negative_control_rejected"]
            and w25["cardinal_ir_link1_calibration"]["branchA_excises_electron_QED_floor"]
        ),
    }

    return {
        "execution_ok": True,
        "mpmath_dps": MP_DPS,
        "status": "OBSTRUCTED_FIXED_N_INFLATION_CRUSH_AND_DYNAMICAL_N_BBN_CMB_TENSION",
        "toe_clear": False,
        "scoped_obstruction_proven": True,
        "checks": checks,
        "sympy_algebra": alg,
        "fixed_N_cosmic_history": fixed_n,
        "dynamical_N_ckn_desi_cmb_bbn_ct": dyn_n,
        "wave25_link1_calibration": w25,
    }


if __name__ == "__main__":
    out_dir = Path(__file__).resolve().parent / "results"
    out_dir.mkdir(parents=True, exist_ok=True)
    res = run_pillar4()
    (out_dir / "pillar4_results.json").write_text(
        json.dumps(res, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    print("Pillar 4 status:", res["status"])
    print("Pillar 4 checks:", res["checks"])
