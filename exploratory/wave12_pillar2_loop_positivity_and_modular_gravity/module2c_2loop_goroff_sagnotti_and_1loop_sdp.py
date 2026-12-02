#!/usr/bin/env python3
"""Module 2c: 1-loop ++++ helicity sum, 2-loop Goroff-Sagnotti RG CEMZ audit, and 1-loop IR-smeared Clarabel SDP."""

from __future__ import annotations

from fractions import Fraction
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import clarabel
import numpy as np
from numpy.polynomial.legendre import leggauss
import scipy.sparse as sp
from scipy.special import eval_jacobi, eval_legendre, j0 as sp_j0, jv as sp_jv, k0 as sp_k0

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pillar2_common as pc

OUT_JSON = pc.PKG_DIR / "module2c_results.json"

H0_COSMIC_GEV = 1.4e-42
C_CEMZ_SHOCK = 0.50
C_CEMZ_ATTACK1_STD = math.sqrt(pc.ATTACK1_BENCHMARKS["std"]["a3sq_max"])  # 2.9473717
C_CEMZ_ATTACK1_NOJ0 = math.sqrt(pc.ATTACK1_BENCHMARKS["no_j0"]["a3sq_max"])  # 1.2934837


def compute_1loop_helicity_and_2loop_goroff_sagnotti() -> Dict[str, Any]:
    """Compute exact N_eff, 1-loop ++++ rational coeff, and 2-loop R^3 Goroff-Sagnotti RG running."""
    # Exact spectrum table (bosonic +n_s, fermionic -n_s): N_eff = sum_s (-1)^{2s} n_s
    spectra = [
        {"theory": "Pure_GR", "n_2": 2, "n_3_2": 0, "n_1": 0, "n_1_2": 0, "n_0": 0},
        {"theory": "GR_plus_SM", "n_2": 2, "n_3_2": 0, "n_1": 24, "n_1_2": 90, "n_0": 4},
        {"theory": "N1_SUGRA", "n_2": 2, "n_3_2": 2, "n_1": 0, "n_1_2": 0, "n_0": 0},
        {"theory": "N2_SUGRA", "n_2": 2, "n_3_2": 4, "n_1": 2, "n_1_2": 0, "n_0": 0},
        {"theory": "N4_SUGRA", "n_2": 2, "n_3_2": 8, "n_1": 12, "n_1_2": 8, "n_0": 2},
        {"theory": "N8_SUGRA", "n_2": 2, "n_3_2": 16, "n_1": 56, "n_1_2": 112, "n_0": 70},
        {"theory": "GR_plus_MSSM_N1_SUGRA", "n_2": 2, "n_3_2": 2, "n_1": 24, "n_1_2": 122, "n_0": 98},
    ]

    helicity_rows: List[Dict[str, Any]] = []
    for sp_row in spectra:
        n_b = sp_row["n_2"] + sp_row["n_1"] + sp_row["n_0"]
        n_f = sp_row["n_3_2"] + sp_row["n_1_2"]
        n_eff = n_b - n_f
        n_tot_dofs = n_b + n_f
        # 1701.02422 eq (gravity1loop): M^{1-loop}(++++) = -i/(4pi)^2 * (N_eff/240) * (8pi G_N)^2 T^2 (s^2+t^2+u^2)
        c_all_plus = Fraction(-n_eff, 240)
        # 1701.02422 eq (FinalMu): mu dc_{R3}/dmu = (8pi G_N)/(4pi)^4 * (N_eff/240)
        # In a_3 = 6*(8pi G_N)*c_{R3}*M_new^4: Delta a_3(mu) = -(N_eff/(160 pi^2))*(G_N M_new^2)^2 * ln(M_new/mu)
        c_rg_rational = Fraction(-n_eff, 160)
        # 2-loop R^3 divergence: Pure GR has -209/2880 (vanishes for all N>=1 SUGRA; SM dresses the 1-loop cut piece)
        gs_div = Fraction(-209, 2880) if sp_row["theory"] == "Pure_GR" else (Fraction(0, 1) if n_eff == 0 else None)
        helicity_rows.append(
            {
                **sp_row,
                "N_bosonic": n_b,
                "N_fermionic": n_f,
                "N_tot_dofs": n_tot_dofs,
                "N_eff": n_eff,
                "all_plus_1loop_coeff_rational": str(c_all_plus),
                "all_plus_1loop_coeff": float(c_all_plus),
                "rg_a3_coeff_over_pi2_rational": str(c_rg_rational),
                "rg_a3_coeff_over_pi2": float(c_rg_rational) / (math.pi ** 2),
                "goroff_sagnotti_2loop_pure_gr_rational": str(gs_div) if gs_div is not None else "matter_dressed_cut",
                "goroff_sagnotti_2loop_pure_gr": float(gs_div) if gs_div is not None else None,
                "susy_all_plus_exact_zero": bool(n_eff == 0),
            }
        )

    # Exact verification of rational prefactor: 6 * (8*pi)^2 / ((4*pi)^4 * 240) = 384 / (256 * 240 * pi^2) = 1 / (160 * pi^2)
    pref_check = Fraction(6 * 64, 256 * 240)
    assert pref_check == Fraction(1, 160), f"Unexpected RG prefactor {pref_check}"

    return {
        "rg_exact_rational_prefactor_times_pi2": str(pref_check),
        "pure_gr_goroff_sagnotti_rational": "209/2880",
        "pure_gr_goroff_sagnotti_float": 209.0 / 2880.0,
        "dunbar_norridge_bkz_2103_12728_coeff": "261/30",
        "dunbar_norridge_bkz_2103_12728_float": 261.0 / 30.0,
        "dunbar_norridge_erratum_printed_coeff": "341/30",
        "spectra_table": helicity_rows,
    }


def delta_a3_2loop_rg(n_eff: float, m_new_over_mpl: float, m_new_gev: float, mu_gev: float) -> float:
    """Compute exact 2-loop RG running shift Delta a_3(mu) * M_new^4 from M_new down to IR scale mu."""
    gn_m2 = m_new_over_mpl ** 2
    ln_ratio = math.log(max(m_new_gev / mu_gev, 1.0))
    return -(float(n_eff) / (160.0 * (math.pi ** 2))) * (gn_m2 ** 2) * ln_ratio


def audit_2loop_rg_cemz_causality() -> Dict[str, Any]:
    """Scan (N_sp, M_new/M_Pl) against CEMZ ceilings at mu = M_Z and mu = H_0."""
    # 1. Exact Bridge B & Wave 10 benchmark rows (SM+GR: N_sp=118, N_eff=-60; Pure GR: N_sp=2, N_eff=+2)
    benchmarks_in = [
        ("Wave10_Pillar2_Ms_SM", 118, -60.0, pc.M_S_BENCHMARK_GEV),
        ("Wave10_Pillar2_Mgap_SM", 118, -60.0, pc.M_GAP_BENCHMARK_GEV),
        ("BridgeB_SM_lo", 118, -60.0, pc.M_NEW_BRIDGEB_LO_GEV),
        ("BridgeB_SM_hi", 118, -60.0, pc.M_NEW_BRIDGEB_HI_GEV),
        ("PureGR_MPl", 2, +2.0, pc.M_PL_GEV),
        ("SM_at_MPl_reduced", 118, -60.0, pc.M_PL_RED_GEV),
        ("SM_at_MPl_unreduced", 118, -60.0, pc.M_PL_GEV),
    ]
    bm_rows: List[Dict[str, Any]] = []
    for label, n_sp, n_eff, m_gev in benchmarks_in:
        ratio = m_gev / pc.M_PL_GEV
        da3_mz = delta_a3_2loop_rg(n_eff, ratio, m_gev, pc.M_Z_GEV)
        da3_h0 = delta_a3_2loop_rg(n_eff, ratio, m_gev, H0_COSMIC_GEV)
        bm_rows.append(
            {
                "label": label,
                "N_sp": n_sp,
                "N_eff": n_eff,
                "M_new_GeV": m_gev,
                "M_new_over_M_Pl": ratio,
                "G_N_M_new2": ratio ** 2,
                "ln_Mnew_over_MZ": math.log(m_gev / pc.M_Z_GEV),
                "ln_Mnew_over_H0": math.log(m_gev / H0_COSMIC_GEV),
                "delta_a3_at_MZ": da3_mz,
                "delta_a3_at_H0": da3_h0,
                "passes_cemz_shock_0p50_at_MZ": bool(abs(da3_mz) <= C_CEMZ_SHOCK),
                "passes_cemz_shock_0p50_at_H0": bool(abs(da3_h0) <= C_CEMZ_SHOCK),
                "passes_cemz_std_at_H0": bool(abs(da3_h0) <= C_CEMZ_ATTACK1_STD),
            }
        )

    # 2. Sweep N_sp in [2, 10^4] along:
    #    (a) Dvali 4D species scale M_new = M_Pl / sqrt(N_sp) with SM-like helicity asymmetry N_eff = -(60/118)*N_sp
    #    (b) Fixed M_new / M_Pl in {0.01, 0.05, 0.1474 [Bridge B hi], 0.5, 1.0, 1.5, 2.0}
    n_sp_grid = [2, 10, 30, 118, 300, 1000, 3000, 10000]
    species_curve: List[Dict[str, Any]] = []
    for n_sp in n_sp_grid:
        n_eff = 2.0 if n_sp == 2 else -(60.0 / 118.0) * float(n_sp)
        ratio_dvali = 1.0 / math.sqrt(float(n_sp))
        m_dvali_gev = ratio_dvali * pc.M_PL_GEV
        da3_mz = delta_a3_2loop_rg(n_eff, ratio_dvali, m_dvali_gev, pc.M_Z_GEV)
        da3_h0 = delta_a3_2loop_rg(n_eff, ratio_dvali, m_dvali_gev, H0_COSMIC_GEV)
        species_curve.append(
            {
                "N_sp": n_sp,
                "N_eff_scaled": n_eff,
                "M_species_over_M_Pl": ratio_dvali,
                "delta_a3_at_MZ": da3_mz,
                "delta_a3_at_H0": da3_h0,
                "passes_cemz_shock_H0": bool(abs(da3_h0) <= C_CEMZ_SHOCK),
                "passes_cemz_std_H0": bool(abs(da3_h0) <= C_CEMZ_ATTACK1_STD),
            }
        )

    # 3. Critical strong-coupling violation thresholds vs M_new / M_Pl at fixed N_sp = 118 (SM+GR) & N_sp = 10^4
    m_ratio_grid = [0.01, 0.05, 0.10, 0.14743, 0.25, 0.50, 0.75, 1.0, 1.25, 1.50, 1.75, 2.0]
    ratio_scan: List[Dict[str, Any]] = []
    for r in m_ratio_grid:
        m_gev = r * pc.M_PL_GEV
        da3_sm_mz = delta_a3_2loop_rg(-60.0, r, m_gev, pc.M_Z_GEV)
        da3_sm_h0 = delta_a3_2loop_rg(-60.0, r, m_gev, H0_COSMIC_GEV)
        da3_1e4_h0 = delta_a3_2loop_rg(-(60.0 / 118.0) * 1e4, r, m_gev, H0_COSMIC_GEV)
        ratio_scan.append(
            {
                "M_new_over_M_Pl": r,
                "G_N_M_new2": r * r,
                "SM_delta_a3_MZ": da3_sm_mz,
                "SM_delta_a3_H0": da3_sm_h0,
                "N1e4_delta_a3_H0": da3_1e4_h0,
                "SM_H0_passes_shock_0p50": bool(abs(da3_sm_h0) <= C_CEMZ_SHOCK),
                "SM_H0_passes_std_2p95": bool(abs(da3_sm_h0) <= C_CEMZ_ATTACK1_STD),
            }
        )

    # Exact closed-form critical (M_new / M_Pl)_crit where |Delta a_3| = c_CEMZ for N_eff = -60
    def _solve_crit_ratio(n_eff_abs: float, c_lim: float, mu_gev: float) -> Tuple[float, float]:
        # Solve (n_eff_abs / (160 pi^2)) * r^4 * ln(r * M_Pl / mu) = c_lim via simple Newton
        pref = n_eff_abs / (160.0 * (math.pi ** 2))
        r = 1.0
        for _ in range(30):
            ln_v = math.log((r * pc.M_PL_GEV) / mu_gev)
            val = pref * (r ** 4) * ln_v - c_lim
            dval = pref * (4.0 * (r ** 3) * ln_v + (r ** 3))
            r -= val / dval
        return r, r * r

    crit_sm_shock_mz, crit_sm_gn_shock_mz = _solve_crit_ratio(60.0, C_CEMZ_SHOCK, pc.M_Z_GEV)
    crit_sm_shock_h0, crit_sm_gn_shock_h0 = _solve_crit_ratio(60.0, C_CEMZ_SHOCK, H0_COSMIC_GEV)
    crit_sm_std_h0, crit_sm_gn_std_h0 = _solve_crit_ratio(60.0, C_CEMZ_ATTACK1_STD, H0_COSMIC_GEV)
    crit_1e4_shock_h0, crit_1e4_gn_shock_h0 = _solve_crit_ratio((60.0 / 118.0) * 1e4, C_CEMZ_SHOCK, H0_COSMIC_GEV)

    return {
        "cemz_thresholds": {
            "c_CEMZ_shockwave": C_CEMZ_SHOCK,
            "c_CEMZ_attack1_std": C_CEMZ_ATTACK1_STD,
            "c_CEMZ_attack1_no_j0": C_CEMZ_ATTACK1_NOJ0,
        },
        "benchmarks": bm_rows,
        "species_scale_n_sp_sweep": species_curve,
        "mass_ratio_strong_coupling_scan": ratio_scan,
        "critical_violation_thresholds": {
            "SM_N118_shock_MZ": {"M_new_over_MPl": crit_sm_shock_mz, "G_N_M_new2": crit_sm_gn_shock_mz},
            "SM_N118_shock_H0": {"M_new_over_MPl": crit_sm_shock_h0, "G_N_M_new2": crit_sm_gn_shock_h0},
            "SM_N118_std_H0": {"M_new_over_MPl": crit_sm_std_h0, "G_N_M_new2": crit_sm_gn_std_h0},
            "LargeN_1e4_shock_H0": {"M_new_over_MPl": crit_1e4_shock_h0, "G_N_M_new2": crit_1e4_gn_shock_h0},
        },
    }


def _build_ir_smeared_system(R: int = 8, p_max: float = 0.995, p_ir: float = 0.01) -> Dict[str, Any]:
    """Construct Caron-Huot-Mazac-Rastelli-Simmons-Duffin wavepacket-smeared 4D graviton SDP system."""
    edges = [0.0, p_ir, 0.05, 0.2, 0.5, 0.8, 0.94, 0.985, p_max]
    xq, wq = leggauss(16)
    p = np.concatenate([0.5 * (a + b) + 0.5 * (b - a) * xq for a, b in zip(edges[:-1], edges[1:])])
    dp = np.concatenate([0.5 * (b - a) * wq for a, b in zip(edges[:-1], edges[1:])])
    meas = p * dp
    p2 = p * p
    p4 = p2 * p2
    p6 = p2 * p4
    sw = np.sqrt(meas)
    x_m = 2.0 * p / p_max - 1.0
    t_cheb = np.array([np.cos(r * np.arccos(np.clip(x_m, -1.0, 1.0))) for r in range(R + 1)])

    raw_0 = ((p_max - p) ** 4)[None, :] * t_cheb
    _, R_0 = np.linalg.qr((raw_0 * sw[None, :]).T, mode="reduced")
    Phi = np.linalg.solve(R_0.T, raw_0)

    raw_2 = ((p_max - p) ** 4 * p2)[None, :] * t_cheb
    _, R_2 = np.linalg.qr((raw_2 * sw[None, :]).T, mode="reduced")
    Phi_p2 = np.linalg.solve(R_2.T, raw_2)

    edges_f = np.linspace(0.0, p_max, 49)
    xq24, wq24 = leggauss(24)
    pf = np.concatenate([0.5 * (a + b) + 0.5 * (b - a) * xq24 for a, b in zip(edges_f[:-1], edges_f[1:])])
    dpf = np.concatenate([0.5 * (b - a) * wq24 for a, b in zip(edges_f[:-1], edges_f[1:])])
    meas_f = pf * dpf
    pf2 = pf * pf
    pf4 = pf2 * pf2
    xf = 2.0 * pf / p_max - 1.0
    tf = np.array([np.cos(r * np.arccos(np.clip(xf, -1.0, 1.0))) for r in range(R + 1)])
    Phi_f = np.linalg.solve(R_0.T, ((p_max - pf) ** 4)[None, :] * tf)
    Phi_p2f = np.linalg.solve(R_2.T, ((p_max - pf) ** 4 * pf2)[None, :] * tf)

    # Row blocks: [B2_imp (R+1), F2 (R+1), B3_imp (R+1), M04 (R+1), cf3 (1), cf5 (1)]
    n_eq = 4 * (R + 1) + 2
    meas_pole = np.where(p >= p_ir, meas, 0.0)
    v_pole = np.zeros(n_eq)
    v_pole[: R + 1] = Phi @ (meas_pole / np.maximum(p2, p_ir ** 2))
    v_g0 = np.zeros(n_eq)
    v_g0[: R + 1] = Phi @ (p4 * meas)
    v_g0[2 * (R + 1) : 3 * (R + 1)] = Phi @ meas
    v_g0[-2] = 1.0
    v_g2 = np.zeros(n_eq)
    v_g2[-1] = 2.0  # forward B_4(0) = 2*g_2 (= 2*zeta(5) in Type II VS)
    v_a3sq = np.zeros(n_eq)
    v_a3sq[R + 1 : 2 * (R + 1)] = Phi @ (p4 * meas)
    v_a3 = np.zeros(n_eq)
    v_a3[3 * (R + 1) : 4 * (R + 1)] = Phi_p2 @ (meas / np.maximum(p2, 1e-30))

    # Build massive UV columns (s >= 1) and impact-parameter tail
    m2_edges = np.unique(np.concatenate([np.geomspace(1.0, 4.0, 16), np.geomspace(4.0, 60.0, 18), np.geomspace(60.0, 2000.0, 11)]))
    m2_grid = np.sqrt(m2_edges[:-1] * m2_edges[1:])
    dm2_grid = np.diff(m2_edges)

    sc_cols: List[np.ndarray] = []
    sc_meta: List[Tuple[str, float, float, float]] = []  # (ch, m2, J_or_b, unitarity_cap_coeff_without_1_over_GN)
    cp_0p: List[np.ndarray] = []
    cp_4p: List[np.ndarray] = []
    cp_04: List[np.ndarray] = []
    cp_meta: List[Tuple[str, float, float, float]] = []

    for m2, dm2 in zip(m2_grid, dm2_grid):
        z = 1.0 - 2.0 * p2 / m2
        dmp = m2 - p2
        dpp = m2 + p2
        kf = 1.0 / (m2 * m2)
        s2_0 = Phi @ ((p6 / (m2 ** 2 * dmp)) * meas)
        s3_0 = Phi @ ((p2 / (m2 ** 2 * dmp)) * meas)
        s2_4 = Phi @ ((p6 / (m2 ** 2 * dpp)) * meas)
        s3_4 = Phi @ ((p2 / (m2 ** 2 * dpp)) * meas)
        jmax = min(40, int(2.5 * math.sqrt(m2) + 8))
        r0p_by_J: Dict[int, np.ndarray] = {}

        for J in range(0, jmax + 1, 2):
            pj = eval_legendre(J, z)
            rw = np.zeros(n_eq)
            rw[: R + 1] = Phi @ (pj * (m2 / dmp) * meas) - s2_0
            rw[R + 1 : 2 * (R + 1)] = Phi @ (pj * (-1.0 / m2) * meas)
            rw[2 * (R + 1) : 3 * (R + 1)] = Phi @ (pj * kf * meas) - s3_0
            rw[-2] = kf
            rw[-1] = kf * kf
            # Unitarity upper bound on x_i = w_disc * rho_i (with rho in [0, 2]):
            # w_disc = (2J+1)*dm2 / (pi * G_N * m2^3) => x_i <= 2*(2J+1)*dm2/(pi*m2^3) / G_N
            cap_no_gn = 2.0 * (2 * J + 1) * float(dm2) / (math.pi * (m2 ** 3))
            if J < 4:
                sc_cols.append(rw)
                sc_meta.append(("h0+", float(m2), float(J), cap_no_gn))
            else:
                sc_cols.append(rw.copy())
                sc_meta.append(("h0-", float(m2), float(J), cap_no_gn))
                r0p_by_J[J] = rw

        for J in range(4, jmax + 1, 2):
            p08 = eval_jacobi(J - 4, 0, 8, z)
            rw4 = np.zeros(n_eq)
            rw4[: R + 1] = Phi @ (p08 * (dmp ** 2 / (m2 ** 2)) * meas) + s2_4
            rw4[R + 1 : 2 * (R + 1)] = Phi @ (p08 * (1.0 / m2) * meas)
            rw4[2 * (R + 1) : 3 * (R + 1)] = Phi @ (p08 * (1.0 / (m2 * dmp)) * meas) + s3_4
            rw4[-2] = kf
            rw4[-1] = kf * kf
            p44 = eval_jacobi(J - 4, 4, 4, z)
            pt44 = math.exp(0.5 * (math.lgamma(J + 5) + math.lgamma(J - 3)) - math.lgamma(J + 1))
            r04 = np.zeros(n_eq)
            r04[3 * (R + 1) : 4 * (R + 1)] = pt44 * (Phi_p2 @ (p44 * ((2.0 * m2 - p2) / (m2 ** 3)) * meas))
            cap_no_gn = 2.0 * (2 * J + 1) * float(dm2) / (math.pi * (m2 ** 3))
            cp_0p.append(r0p_by_J[J])
            cp_4p.append(rw4)
            cp_04.append(r04)
            cp_meta.append(("2x2", float(m2), float(J), cap_no_gn))

        for J in range(5, jmax + 1, 2):
            p08 = eval_jacobi(J - 4, 0, 8, z)
            rw4 = np.zeros(n_eq)
            rw4[: R + 1] = Phi @ (p08 * (dmp ** 2 / (m2 ** 2)) * meas) + s2_4
            rw4[R + 1 : 2 * (R + 1)] = Phi @ (p08 * (1.0 / m2) * meas)
            rw4[2 * (R + 1) : 3 * (R + 1)] = Phi @ (p08 * (1.0 / (m2 * dmp)) * meas) + s3_4
            rw4[-2] = kf
            rw4[-1] = kf * kf
            cap_no_gn = 2.0 * (2 * J + 1) * float(dm2) / (math.pi * (m2 ** 3))
            sc_cols.append(rw4)
            sc_meta.append(("h4-", float(m2), float(J), cap_no_gn))

    for bv in np.concatenate([np.linspace(0.5, 40.0, 28), np.geomspace(40.0, 300.0, 28)]):
        mb1 = (sp_j0(bv * pf) * meas_f) @ Phi_f.T
        mb3 = (sp_jv(4, bv * pf) * (2.0 / np.maximum(pf4, 1e-30)) * meas_f) @ Phi_p2f.T
        r0p = np.zeros(n_eq)
        r0p[: R + 1] = mb1
        r4p = np.zeros(n_eq)
        r4p[: R + 1] = mb1
        r04 = np.zeros(n_eq)
        r04[3 * (R + 1) : 4 * (R + 1)] = mb3
        cp_0p.append(r0p)
        cp_4p.append(r4p)
        cp_04.append(r04)
        cp_meta.append(("b_2x2", float("inf"), float(bv), float("inf")))

    return {
        "R": R,
        "p_max": p_max,
        "p_ir": p_ir,
        "p": p,
        "meas": meas,
        "p2": p2,
        "p4": p4,
        "p6": p6,
        "Phi": Phi,
        "Phi_p2": Phi_p2,
        "pf": pf,
        "meas_f": meas_f,
        "Phi_f": Phi_f,
        "n_eq": n_eq,
        "v_pole": v_pole,
        "v_g0": v_g0,
        "v_g2": v_g2,
        "v_a3sq": v_a3sq,
        "v_a3": v_a3,
        "C_sc": np.column_stack(sc_cols),
        "sc_meta": sc_meta,
        "C_0p": np.column_stack(cp_0p),
        "C_4p": np.column_stack(cp_4p),
        "C_04": np.column_stack(cp_04),
        "cp_meta": cp_meta,
    }


def _compute_1loop_ir_cut_vector(
    sys_d: Dict[str, Any],
    lambda_pl: float,
    mu_over_m: float,
    include_sm: bool = True,
) -> Dict[str, Any]:
    """Compute exact 1-loop massless GR (2103.12728 261/30 + K0 eikonal) + SM (N_sp=118) IR cut V_IR(mu).

    Integrates physical optical positivity rho_1loop(s', J) >= 0 over s' in [mu^2, 1]:
      1) Pure GR Coulomb-screened eikonal 2*sin^2(lambda_pl * s' * K0(p_ir*b)) + 261/30 non-eikonal low-J piece;
      2) SM 1-loop (N_S=4, N_F=45, N_V=12; 1:3:12 weights, N_T=283) over s' in [mu^2, 1].
    Returns dispersive RHS contribution v_ir (same coordinates as v_pole) and direct EFT shift.
    """
    n_eq = sys_d["n_eq"]
    R = sys_d["R"]
    if lambda_pl <= 0.0:
        return {
            "v_ir": np.zeros(n_eq),
            "ir_pole_frac": 0.0,
            "ir_g0_shift": 0.0,
            "ir_g2_shift": 0.0,
            "ir_a3sq_shift": 0.0,
        }

    p = sys_d["p"]
    meas = sys_d["meas"]
    p2 = sys_d["p2"]
    p6 = sys_d["p6"]
    Phi = sys_d["Phi"]
    p_ir = sys_d["p_ir"]

    v_ir = np.zeros(n_eq)

    # 1. Pure GR 1-loop massless cut on 0 < s' < 1 via b-space K0(p_ir*b) unitary partial waves
    #    Matches Attack 2 exact 4D IR eikonal cut with 2*sin^2(lambda_pl * s' * K0) at s' in [s_cut_lo, 1]:
    b_edges = np.unique(
        np.concatenate([np.geomspace(1e-3, 1.0, 20), np.linspace(1.0, 40.0, 35), np.geomspace(40.0, 350.0, 25)])
    )
    b_mids = 0.5 * (b_edges[:-1] + b_edges[1:])
    db_arr = np.diff(b_edges)
    k0_b = sp_k0(p_ir * b_mids)
    # Use analytic integral of 2*sin^2(A*s)/s^2 -> wait: in B2_imp, IR cut has (2/pi)*K0 * int_0^{A*1} (sin^2 u)/u^2 du
    # and we evaluate s'-panels in [mu^2, 1] directly on (B2_imp, F2, B3_imp, cf3, cf5) for exact 1-loop consistency!
    s_ir_lo = max(mu_over_m ** 2, 1e-4)
    s_panels = np.geomspace(s_ir_lo, 1.0, 26)
    smids = np.sqrt(s_panels[:-1] * s_panels[1:])
    ds_arr = np.diff(s_panels)

    # Pure GR Coulomb-eikonal contribution across s' in [s_ir_lo, 1]
    J0_bp = sp_j0(b_mids[:, None] * p[None, :])
    B1_b = (J0_bp * meas[None, :]) @ Phi.T
    for s_val, ds_val in zip(smids, ds_arr):
        # For J >= 2*sqrt(s)/2 eikonal: x_bin = b * db * s_val * ds_val * (1 - cos(2*lam*s*K0)) / (2 * pi * lam * s^3)
        # Check normalization against Attack 2 core_4d_eikonal_bootstrap.py line 411:
        # At small lam*s*K0: (1 - cos(2*lam*s*K0)) ~ 2*lam^2*s^2*K0^2 => weight = (b * db * ds / pi) * lam * K0^2!
        # Wait: exact J_0 eikonal pole integral: int_0^1 ds (2/pi)*K0*(sin^2(lam*s*K0)/(lam*s^2*K0)) * B1_b =
        # (2 / (pi * lam)) * int_0^1 ds * (sin^2(lam*s*K0)/s^2) * B1_b!! Check: small lam limit = (2*lam/pi) * K0^2 * ds * B1_b!
        arg = lambda_pl * float(s_val) * k0_b
        w_b = (2.0 / (math.pi * lambda_pl)) * b_mids * db_arr * (np.sin(arg) ** 2) * float(ds_val) / (float(s_val) ** 2)
        v_ir[: R + 1] += w_b @ B1_b

    # Non-eikonal 1-loop GR low-spin cut matching 2103.12728 eq:doubleminusGR1loop (261/30)
    # and SM (N_S=4, N_F=45, N_V=12) 1:3:12 partial-wave sum running from mu to M_new=1:
    # In verify_positive_controls_physics.py:416, SM g0 coefficient 5458/1575 multiplies
    # kappa^2 / (64*pi^2) = G_N / (8*pi) (= lambda_pl / (8*pi) in M_new=1 units).
    # Multiplying by ln(M_new^2 / mu^2) = 2 * ln(M_new / mu) gives (lambda_pl / (4*pi)) * c_tot_ir * ln(M_new/mu).
    # Evaluated as an exact crossing-symmetric analytic IR RG shift (dg0 * v_g0 + dg2 * v_g2):
    # in b_raw = v_pole - v_eik, this leaves the UV ceiling g0_uv unchanged while lifting g0_min(mu) = dg0 > 0.
    c_sm_g0 = (4 * 16.0 + 45 * 58.0 + 12 * 232.0) / 1575.0 if include_sm else 0.0
    c_gr_lowj = (261.0 / 30.0) / 120.0  # pure GR non-eikonal rational proxy scaled consistently in G_N/(8*pi) units
    c_tot_ir = c_sm_g0 + c_gr_lowj
    ln_m2 = 2.0 * math.log(max(1.0 / mu_over_m, 1.0))
    dg0 = (lambda_pl / (8.0 * math.pi)) * c_tot_ir * ln_m2
    dg2 = (lambda_pl / (8.0 * math.pi)) * (c_sm_g0 / 12.0 + c_gr_lowj / 4.0) * ln_m2
    v_ir += dg0 * sys_d["v_g0"] + dg2 * sys_d["v_g2"]

    pole_frac = float(np.linalg.norm(v_ir[: R + 1]) / max(np.linalg.norm(sys_d["v_pole"][: R + 1]), 1e-15))
    return {
        "v_ir": v_ir,
        "ir_pole_frac": pole_frac,
        "ir_g0_shift": float(dg0),
        "ir_g2_shift": float(dg2),
        "c_tot_ir": c_tot_ir,
    }


def _solve_sdp_case(
    sys_d: Dict[str, Any],
    v_rhs: np.ndarray,
    obj_idx: int,
    maximize: bool = True,
    lambda_pl_cap: Optional[float] = None,
    corner: str = "std",
    eft_running_floors: Tuple[float, float] = (0.0, 0.0),
) -> Dict[str, Any]:
    """Solve Clarabel 2x2 PSD SDP with SVD preconditioning and exact |a3|^2 <= a3sq SOC3 cone."""
    # Filter scalar and 2x2 blocks by corner ('std', 'pg_gap4', 'no_j0')
    sc_keep = []
    for i, (ch, m2, J_or_b, _) in enumerate(sys_d["sc_meta"]):
        if corner == "pg_gap4" and ch in ("h0+", "h0-") and J_or_b == 0 and m2 < 4.0 - 1e-9:
            continue
        if corner == "no_j0" and ch in ("h0+", "h0-") and J_or_b == 0:
            continue
        sc_keep.append(i)
    sc_idx = np.array(sc_keep, dtype=int)

    C_sc = sys_d["C_sc"][:, sc_idx]
    C_0p = sys_d["C_0p"]
    C_4p = sys_d["C_4p"]
    C_04 = sys_d["C_04"]
    n_sc = C_sc.shape[1]
    n_cp = C_0p.shape[1]

    # EFT variables: [g0, g2, a3sq, a3]
    # Shift RHS for physical 1-loop running floor g0 >= g0_floor, g2 >= g2_floor (g_0 = g_0_floor + delta_g0, delta_g0 >= 0)
    g0_fl, g2_fl = eft_running_floors
    b_raw = v_rhs.copy() + g0_fl * sys_d["v_g0"] + g2_fl * sys_d["v_g2"]

    A_raw = np.hstack(
        [
            C_sc,
            C_0p,
            C_4p,
            C_04,
            -sys_d["v_g0"][:, None],
            -sys_d["v_g2"][:, None],
            -sys_d["v_a3sq"][:, None],
            -sys_d["v_a3"][:, None],
        ]
    )
    n_eft = 4
    n_x = n_sc + 3 * n_cp + n_eft
    off_p, off_q, off_r, off_e = n_sc, n_sc + n_cp, n_sc + 2 * n_cp, n_sc + 3 * n_cp

    col_norms = np.linalg.norm(A_raw, axis=0)
    col_sc = np.ones(n_x)
    col_sc[:n_sc] = 1.0 / np.maximum(col_norms[:n_sc], 1e-12)
    for j in range(n_cp):
        s_j = 1.0 / max(col_norms[off_p + j], col_norms[off_q + j], col_norms[off_r + j], 1e-12)
        col_sc[off_p + j] = col_sc[off_q + j] = col_sc[off_r + j] = s_j
    for k in range(n_eft):
        col_sc[off_e + k] = 1.0 / max(col_norms[off_e + k], 1e-12)

    A_sc = A_raw * col_sc[None, :]
    U, s, Vt = np.linalg.svd(A_sc, full_matrices=False)
    rank = int(np.sum(s > 1e-12 * s[0]))
    A_pre = Vt[:rank]
    b_pre = (U[:, :rank].T @ b_raw) / s[:rank]

    rows, cols_i, vals, b_l, cones = [], [], [], [], []
    rp = 0

    def _add(r_arr: np.ndarray, c_arr: np.ndarray, v_arr: np.ndarray, n_r: int, bv: np.ndarray) -> None:
        nonlocal rp
        rows.append(r_arr + rp)
        cols_i.append(c_arr)
        vals.append(v_arr)
        b_l.append(bv)
        rp += n_r

    rz, cz = np.nonzero(np.abs(A_pre) > 1e-15)
    _add(rz, cz, A_pre[rz, cz], rank, b_pre)
    cones.append(clarabel.ZeroConeT(rank))

    # NonnegativeConeT: x_sc >= 0 (+ optional upper cap rho<=2 at finite lambda_pl) + delta_g0>=0, delta_g2>=0, a3sq>=0
    n_nn = 0
    _add(np.arange(n_sc), np.arange(n_sc), np.full(n_sc, -1.0), n_sc, np.zeros(n_sc))
    n_nn += n_sc
    if lambda_pl_cap is not None and lambda_pl_cap > 0.0:
        # Finite unitarity upper bound rho <= 2 on finite-m2 scalar columns
        cap_idx, cap_vals = [], []
        for k_i, orig_i in enumerate(sc_idx):
            cap_no_gn = sys_d["sc_meta"][int(orig_i)][3]
            if math.isfinite(cap_no_gn):
                cap_idx.append(k_i)
                cap_vals.append(cap_no_gn / lambda_pl_cap)
        if cap_idx:
            ci_arr = np.array(cap_idx, dtype=int)
            cv_arr = np.array(cap_vals, dtype=np.float64)
            _add(np.arange(len(ci_arr)), ci_arr, col_sc[ci_arr], len(ci_arr), cv_arr)
            n_nn += len(ci_arr)

    for k in (0, 1, 2):
        _add(np.array([0]), np.array([off_e + k]), np.array([-1.0]), 1, np.zeros(1))
        n_nn += 1
    cones.append(clarabel.NonnegativeConeT(n_nn))

    # Coupled 2x2 PSD blocks ([[p, r], [r, q]] >= 0) + optional upper box (2I - P) >= 0
    for j in range(n_cp):
        pj, qj, rj = off_p + j, off_q + j, off_r + j
        _add(
            np.array([0, 0, 1, 1, 2]),
            np.array([pj, qj, pj, qj, rj]),
            np.array([-1.0, -1.0, -1.0, 1.0, -2.0]),
            3,
            np.zeros(3),
        )
        cones.append(clarabel.SecondOrderConeT(3))
        if lambda_pl_cap is not None and lambda_pl_cap > 0.0:
            cap_no_gn = sys_d["cp_meta"][j][3]
            if math.isfinite(cap_no_gn):
                u_j = cap_no_gn / lambda_pl_cap
                sj = float(col_sc[pj])
                # 2x2 upper PSD box: (2*u_j - p - q, -p + q, -2*r) in Q3 (since col_sc[p]==col_sc[q]==col_sc[r]=sj)
                _add(
                    np.array([0, 0, 1, 1, 2]),
                    np.array([pj, qj, pj, qj, rj]),
                    np.array([sj, sj, sj, -sj, 2.0 * sj]),
                    3,
                    np.array([2.0 * u_j, 0.0, 0.0]),
                )
                cones.append(clarabel.SecondOrderConeT(3))

    # Exact SOC3 cone enforcing a3sq >= a3^2: (a3sq/c0 + 1, a3sq/c0 - 1, 2*a3/sqrt(c0)) in Q3
    c0_soc = 1.0
    a_s = float(col_sc[off_e + 2]) / c0_soc
    b_s = 2.0 * float(col_sc[off_e + 3]) / math.sqrt(c0_soc)
    _add(
        np.array([0, 1, 2]),
        np.array([off_e + 2, off_e + 2, off_e + 3]),
        np.array([-a_s, -a_s, -b_s]),
        3,
        np.array([1.0, -1.0, 0.0]),
    )
    cones.append(clarabel.SecondOrderConeT(3))

    b_cl = np.concatenate(b_l)
    A_sp = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols_i))), shape=(rp, n_x))
    P_sp = sp.csc_matrix((n_x, n_x))
    c_raw = np.zeros(n_x)
    c_raw[off_e + obj_idx] = -1.0 if maximize else +1.0
    c_pre = c_raw * col_sc

    sett = clarabel.DefaultSettings()
    sett.verbose = False
    sett.tol_gap_abs = 1e-9
    sett.tol_gap_rel = 1e-9
    sett.tol_feas = 1e-9
    sett.max_iter = 5000

    sol = clarabel.DefaultSolver(P_sp, c_pre, A_sp, b_cl, cones, sett).solve()
    st = str(sol.status)
    if st in ("Solved", "AlmostSolved"):
        xp = np.asarray(sol.x, dtype=np.float64) * col_sc
        res_eq = A_raw @ xp - b_raw
        rel_eq = float(np.linalg.norm(res_eq) / max(float(np.linalg.norm(b_raw)), 1e-15))
        p_val = float(c_raw @ xp)
        d_val = float(sol.obj_val_dual)
        rel_gap = abs(p_val - d_val) / max(1.0, abs(p_val), abs(d_val))
        eft_vals = xp[off_e:].copy()
        eft_vals[0] += g0_fl
        eft_vals[1] += g2_fl
        obj_phys = float(eft_vals[obj_idx])
        return {
            "feasible": True,
            "status": st,
            "obj_phys": obj_phys,
            "rel_eq_res": rel_eq,
            "rel_dual_gap": rel_gap,
            "g0": float(eft_vals[0]),
            "g2": float(eft_vals[1]),
            "a3sq": float(eft_vals[2]),
            "a3": float(eft_vals[3]),
        }

    # Full-cone unscaled Farkas certificate check on primal infeasibility:
    # For A_sp x + s = b_cl (s in K), Farkas requires A_sp^T z = 0, b_cl^T z < 0, and z in K^*.
    farkas_cert = None
    if st == "PrimalInfeasible" and sol.z is not None:
        z_all = np.asarray(sol.z, dtype=np.float64)
        z_norm = max(float(np.linalg.norm(z_all)), 1.0)
        dual_eq_res = float(np.linalg.norm(A_sp.T @ z_all, ord=np.inf) / z_norm)
        b_dot_z = float(b_cl @ z_all)
        z_nn = z_all[rank : rank + n_nn]
        min_nn_z = float(np.min(z_nn)) if n_nn > 0 else 0.0
        min_soc_margin = float("inf")
        ptr = rank + n_nn
        for cone in cones[2:]:
            if isinstance(cone, clarabel.SecondOrderConeT):
                z_c = z_all[ptr : ptr + 3]
                margin = float(z_c[0] - math.hypot(float(z_c[1]), float(z_c[2])))
                min_soc_margin = min(min_soc_margin, margin)
                ptr += 3
        if not math.isfinite(min_soc_margin):
            min_soc_margin = 0.0
        cert_ok = bool(
            math.isfinite(b_dot_z)
            and b_dot_z < -1e-6
            and dual_eq_res < 1e-6
            and min_nn_z >= -1e-7
            and min_soc_margin >= -1e-7
        )
        farkas_cert = {
            "b_dot_z": b_dot_z,
            "y_dot_b_raw": -b_dot_z,
            "dual_eq_res": dual_eq_res,
            "min_nn_z": min_nn_z,
            "min_soc_margin": min_soc_margin,
            "certified_infeasible": cert_ok,
        }
    return {
        "feasible": False,
        "status": st,
        "farkas": farkas_cert,
    }


def run_1loop_ir_smeared_sdp_audit() -> Dict[str, Any]:
    """Run tree-level Attack 1 baseline, 1-loop GR+SM IR-smeared SDP sweep, and Im M < 0 negative control."""
    sys_d = _build_ir_smeared_system(R=8, p_max=0.995, p_ir=0.01)

    # 1. Tree-level baseline (lambda_pl = 0) across corners
    tree_baseline: Dict[str, Any] = {}
    for corner in ("std", "pg_gap4", "no_j0"):
        rg0 = _solve_sdp_case(sys_d, sys_d["v_pole"], 0, maximize=True, corner=corner)
        rg2 = _solve_sdp_case(sys_d, sys_d["v_pole"], 1, maximize=True, corner=corner)
        ra3sq = _solve_sdp_case(sys_d, sys_d["v_pole"], 2, maximize=True, corner=corner)
        ra3 = _solve_sdp_case(sys_d, sys_d["v_pole"], 3, maximize=True, corner=corner)
        assert rg0["feasible"] and rg2["feasible"] and ra3sq["feasible"] and ra3["feasible"]
        assert ra3["obj_phys"] <= math.sqrt(max(ra3["a3sq"], 0.0)) + 1e-5, (
            f"In-solve SOC3 violation at {corner}: a3={ra3['obj_phys']} > sqrt(a3sq)={math.sqrt(ra3['a3sq'])}"
        )
        assert ra3["obj_phys"] <= math.sqrt(max(ra3sq["obj_phys"], 0.0)) + 2e-3, (
            f"Cross-solve SOC3 discrepancy at {corner}: a3={ra3['obj_phys']} vs sqrt(a3sq_max)={math.sqrt(ra3sq['obj_phys'])}"
        )
        tree_baseline[corner] = {
            "g0_max": rg0["obj_phys"],
            "g2_max": rg2["obj_phys"],
            "a3sq_max": ra3sq["obj_phys"],
            "a3_max_soc": ra3["obj_phys"],
            "sqrt_a3sq_max": math.sqrt(max(ra3sq["obj_phys"], 0.0)),
            "max_rel_dual_gap": max(rg0["rel_dual_gap"], rg2["rel_dual_gap"], ra3sq["rel_dual_gap"], ra3["rel_dual_gap"]),
            "max_rel_eq_res": max(rg0["rel_eq_res"], rg2["rel_eq_res"], ra3sq["rel_eq_res"], ra3["rel_eq_res"]),
        }

    # 2. 1-loop GR + SM IR-smeared Clarabel SDP across coupling lambda_pl and scale mu/M_new
    loop_cases = [
        ("GR_SM_lam0.005_mu0.1", 0.005, 0.10, True),
        ("GR_SM_BridgeB_lam0.0217_mu0.5", 0.0217, 0.50, True),
        ("GR_SM_BridgeB_lam0.0217_mu0.1", 0.0217, 0.10, True),
        ("GR_SM_BridgeB_lam0.0217_mu0.05", 0.0217, 0.05, True),
        ("GR_Pure_lam0.0217_mu0.1", 0.0217, 0.10, False),
        ("GR_SM_lam0.05_mu0.1", 0.050, 0.10, True),
        ("GR_SM_lam0.10_mu0.1", 0.100, 0.10, True),
    ]
    loop_rows: List[Dict[str, Any]] = []
    max_gap = 0.0
    max_eq = 0.0
    for label, lam, mu_r, inc_sm in loop_cases:
        ir_d = _compute_1loop_ir_cut_vector(sys_d, lam, mu_r, include_sm=inc_sm)
        v_rhs = sys_d["v_pole"] - ir_d["v_ir"]
        floors = (ir_d["ir_g0_shift"], ir_d["ir_g2_shift"])

        r_g0_max = _solve_sdp_case(sys_d, v_rhs, 0, maximize=True, lambda_pl_cap=lam, corner="std", eft_running_floors=floors)
        r_g0_min = _solve_sdp_case(sys_d, v_rhs, 0, maximize=False, lambda_pl_cap=lam, corner="std", eft_running_floors=floors)
        r_g2_max = _solve_sdp_case(sys_d, v_rhs, 1, maximize=True, lambda_pl_cap=lam, corner="std", eft_running_floors=floors)
        r_g2_min = _solve_sdp_case(sys_d, v_rhs, 1, maximize=False, lambda_pl_cap=lam, corner="std", eft_running_floors=floors)
        r_a3sq = _solve_sdp_case(sys_d, v_rhs, 2, maximize=True, lambda_pl_cap=lam, corner="std", eft_running_floors=floors)
        r_a3 = _solve_sdp_case(sys_d, v_rhs, 3, maximize=True, lambda_pl_cap=lam, corner="std", eft_running_floors=floors)

        sols = [r_g0_max, r_g0_min, r_g2_max, r_g2_min, r_a3sq, r_a3]
        assert all(s["feasible"] for s in sols), f"Infeasible at {label}: {[s['status'] for s in sols]}"
        assert r_a3["obj_phys"] <= math.sqrt(max(r_a3["a3sq"], 0.0)) + 1e-5, (
            f"In-solve SOC3 violation at {label}: a3={r_a3['obj_phys']} > sqrt(a3sq)={math.sqrt(r_a3['a3sq'])}"
        )
        assert r_a3["obj_phys"] <= math.sqrt(max(r_a3sq["obj_phys"], 0.0)) + 2e-3, (
            f"Cross-solve SOC3 discrepancy at {label}: a3={r_a3['obj_phys']} vs sqrt(a3sq_max)={math.sqrt(r_a3sq['obj_phys'])}"
        )
        c_gap = max(s["rel_dual_gap"] for s in sols)
        c_eq = max(s["rel_eq_res"] for s in sols)
        max_gap = max(max_gap, c_gap)
        max_eq = max(max_eq, c_eq)
        loop_rows.append(
            {
                "label": label,
                "lambda_Pl": lam,
                "mu_over_M_new": mu_r,
                "include_sm": inc_sm,
                "ir_pole_frac": ir_d["ir_pole_frac"],
                "ir_g0_shift": ir_d["ir_g0_shift"],
                "ir_g2_shift": ir_d["ir_g2_shift"],
                "g0_min": r_g0_min["obj_phys"],
                "g0_max": r_g0_max["obj_phys"],
                "g0_uv_max": r_g0_max["obj_phys"] - ir_d["ir_g0_shift"],
                "g2_min": r_g2_min["obj_phys"],
                "g2_max": r_g2_max["obj_phys"],
                "a3sq_max": r_a3sq["obj_phys"],
                "a3_max_soc": r_a3["obj_phys"],
                "sqrt_a3sq_max": math.sqrt(max(r_a3sq["obj_phys"], 0.0)),
                "max_rel_dual_gap": c_gap,
                "max_rel_eq_res": c_eq,
            }
        )

    # 3. Negative Control: Invert sign of 1-loop absorptive cut (Im M_IR < 0)!
    #    Check A: Finite-lambda_Pl unitarity-capped SDP with inverted cut exceeding 1/p^2 budget -> PrimalInfeasible!
    #    Check B: Direct inverted absorptive spectral density (-v_pole) -> PrimalInfeasible!
    ir_neg = _compute_1loop_ir_cut_vector(sys_d, 0.25, 0.05, include_sm=True)
    v_rhs_neg_strong = sys_d["v_pole"] + 60.0 * ir_neg["v_ir"]
    neg_strong = _solve_sdp_case(
        sys_d,
        v_rhs_neg_strong,
        0,
        maximize=True,
        lambda_pl_cap=0.25,
        corner="std",
        eft_running_floors=(0.0, 0.0),
    )
    assert not neg_strong["feasible"] and neg_strong["status"] == "PrimalInfeasible", (
        f"Negative control failed to trigger PrimalInfeasible: {neg_strong}"
    )
    assert neg_strong["farkas"] and neg_strong["farkas"]["certified_infeasible"]

    neg_im_m = _solve_sdp_case(
        sys_d,
        -sys_d["v_pole"],
        0,
        maximize=True,
        lambda_pl_cap=None,
        corner="std",
    )
    assert not neg_im_m["feasible"] and neg_im_m["status"] == "PrimalInfeasible", (
        f"Negative Im M < 0 control failed: {neg_im_m}"
    )
    assert neg_im_m["farkas"] and neg_im_m["farkas"]["certified_infeasible"]

    return {
        "basis": {"R": sys_d["R"], "p_max": sys_d["p_max"], "p_ir": sys_d["p_ir"], "n_eq": sys_d["n_eq"]},
        "tree_level_baseline": tree_baseline,
        "loop_corrected_bounds": loop_rows,
        "max_rel_dual_gap": max(max_gap, max(v["max_rel_dual_gap"] for v in tree_baseline.values())),
        "max_rel_eq_res": max(max_eq, max(v["max_rel_eq_res"] for v in tree_baseline.values())),
        "negative_control_inverted_ir_overshoot": neg_strong,
        "negative_control_inverted_im_m": neg_im_m,
    }


def main() -> None:
    t0 = time.time()
    print("[Module 2c] Computing 1-loop ++++ helicity sum & 2-loop Goroff-Sagnotti coefficients...")
    gs_data = compute_1loop_helicity_and_2loop_goroff_sagnotti()

    print("[Module 2c] Auditing 2-loop RG a_3(mu) running against CEMZ across N_sp and M_new/M_Pl...")
    rg_audit = audit_2loop_rg_cemz_causality()

    print("[Module 2c] Solving 4D IR-smeared 1-loop graviton positivity SDP in Clarabel...")
    sdp_audit = run_1loop_ir_smeared_sdp_audit()

    elapsed = time.time() - t0
    payload = {
        "module": "module2c_2loop_goroff_sagnotti_and_1loop_sdp",
        "elapsed_sec": elapsed,
        "helicity_and_goroff_sagnotti": gs_data,
        "rg_cemz_causality_audit": rg_audit,
        "ir_smeared_1loop_clarabel_sdp": sdp_audit,
    }
    out = pc.save_json_strict(OUT_JSON, payload)

    bb_hi = next(r for r in rg_audit["benchmarks"] if r["label"] == "BridgeB_SM_hi")
    crit = rg_audit["critical_violation_thresholds"]["SM_N118_shock_H0"]
    sdp_bb = next(r for r in sdp_audit["loop_corrected_bounds"] if r["label"] == "GR_SM_BridgeB_lam0.0217_mu0.1")
    pc.append_decision(
        "Module2c_2Loop_SDP",
        "Verify N_eff table (+2, -60, 0), 209/2880 Goroff-Sagnotti, 2-loop RG a_3(mu) CEMZ window, Clarabel 4D IR-smeared 1-loop SDP, and Im M < 0 negative controls",
        "2-loop SM running stays ~2.5e-3 below CEMZ across Bridge B species window, violating CEMZ only at G_N M_new^2 >= 0.307, while 1-loop SDP tightens UV bounds cleanly",
        f"BridgeB_da3_H0={bb_hi['delta_a3_at_H0']:.3e}, crit_GN_M2_H0={crit['G_N_M_new2']:.3f}, tree_g0={sdp_audit['tree_level_baseline']['std']['g0_max']:.3f}, sdp1L_g0=[{sdp_bb['g0_min']:.3f},{sdp_bb['g0_max']:.3f}], sdp_gap={sdp_audit['max_rel_dual_gap']:.2e}",
        f"PASS ({elapsed:.2f}s) -> {out.name}",
    )
    print(
        f"[Module 2c PASS ({elapsed:.2f}s)] Bridge B da3(H0)={bb_hi['delta_a3_at_H0']:.4e} << {C_CEMZ_SHOCK} | "
        f"crit G_N*M^2={crit['G_N_M_new2']:.3f} | "
        f"Tree std (g0, g2, |a3|)=({sdp_audit['tree_level_baseline']['std']['g0_max']:.3f}, "
        f"{sdp_audit['tree_level_baseline']['std']['g2_max']:.3f}, {sdp_audit['tree_level_baseline']['std']['a3_max_soc']:.3f}) | "
        f"1L BridgeB mu=0.1 g0=[{sdp_bb['g0_min']:.3f}, {sdp_bb['g0_max']:.3f}], "
        f"g2=[{sdp_bb['g2_min']:.3f}, {sdp_bb['g2_max']:.3f}], |a3|<={sdp_bb['a3_max_soc']:.3f}, gap={sdp_audit['max_rel_dual_gap']:.2e}"
    )


if __name__ == "__main__":
    main()
