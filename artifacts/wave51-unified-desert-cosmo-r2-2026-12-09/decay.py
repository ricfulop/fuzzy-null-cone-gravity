"""Continuous rotated 2-loop VL decay bracket, 5x5 FCNC SVD, and shared-D1 PQ portal."""
from __future__ import annotations

import math
import numpy as np
from scipy.optimize import brentq

from flow import active_state, run_flow_at_md
from model import HBAR, M_PQ_RADIAL, P, V_EW
import tensor_rge as tr


def _fcnc_5x5_svd(m_d: float, m_q: float, y_mix: float) -> dict[str, float]:
    """Exact 5x5 broken-phase quark mass-matrix SVD for Z-mediated FCNC and R_b bounds.

    Down sector basis: (d, s, b, D_1, D_2) with CKM-aligned hierarchy y_{D_i, a} = y_mix * |V_{a b}|
    where V_{ub} ~ 0.0038, V_{cb} ~ 0.041, V_{tb} ~ 0.999.
    Up sector basis: (u, c, t, U_{Q1}, U_{Q2}) with Q_{1,2} coupling to u^c_{R3} and CKM-suppressed 1,2.
    Non-unitarity of the 3x3 light block induces tree-level Z FCNCs X_{ab} = -(U_L^d)_{D, a}^* (U_L^d)_{D, b}
    for singlet D mixing and right-handed Z couplings delta g_{uR} from doublet Q mixing.
    """
    vev = V_EW / math.sqrt(2.0)
    v_ckm_3 = np.array([0.0038, 0.0410, 0.99915], dtype=float)

    # 5x5 Down-type mass matrix M_d (rows = L: d,s,b,D1,D2; cols = R: d^c,s^c,b^c,D1^c,D2^c)
    Md = np.diag([0.00467, 0.0934, 4.18, m_d, m_d])
    for i in range(3):
        Md[i, 3] = y_mix * v_ckm_3[i] * vev
        Md[i, 4] = y_mix * v_ckm_3[i] * vev
    Ud_L, _, Ud_Rh = np.linalg.svd(Md)
    # Sort singular states ascending by mass so indices 0,1,2 are (d,s,b) and 3,4 are (D1,D2)
    order_d = np.argsort(np.linalg.svd(Md, compute_uv=False))
    Ud_L = Ud_L[:, order_d]

    # Left-handed singlet-D admixture in light down quarks -> Z-coupling matrix X_L = U_L^dag diag(1,1,1,0,0) U_L
    # Deviation from unitarity: delta_X_{ab} = - sum_{k in {3,4}} Ud_L[k, a] * Ud_L[k, b]
    d_heavy_L = Ud_L[3:, :3]  # (2, 3)
    delta_X = -(d_heavy_L.T @ d_heavy_L)  # (3, 3)

    # 5x5 Up-type mass matrix M_u (rows = L: u,c,t,UQ1,UQ2; cols = R: u^c,c^c,t^c,UQ1^c,UQ2^c)
    Mu = np.diag([0.00216, 1.27, tr.TOP, m_q, m_q])
    for j in range(3):
        Mu[3, j] = y_mix * v_ckm_3[j] * vev
        Mu[4, j] = y_mix * v_ckm_3[j] * vev
    _, s_u, Uu_Rh = np.linalg.svd(Mu)
    order_u = np.argsort(s_u)
    Uu_R = Uu_Rh.T[:, order_u]
    q_heavy_R = Uu_R[3:, :3]  # (2, 3)
    delta_X_uR = q_heavy_R.T @ q_heavy_R

    # Conservative PDG / LEP / flavor bounds:
    #   |delta g_{bL}| = (1/2) |delta_X_{bb}| < 2.0e-3 (LEP R_b)
    #   |X_{sb}| < 2.0e-3 (Delta M_{Bs}, B_s -> mu mu)
    #   |X_{db}| < 4.0e-4 (Delta M_{Bd})
    #   |X_{ds}| < 1.5e-4 (Delta M_K, K -> pi nu nubar)
    #   |delta g_{tR}| = (1/2) |delta_X_uR_{tt}| < 1.0e-2 (EWPT / top-Z)
    checks = {
        "delta_g_bL_over_bound": 0.5 * abs(float(delta_X[2, 2])) / 2.0e-3,
        "X_sb_over_bound": abs(float(delta_X[1, 2])) / 2.0e-3,
        "X_db_over_bound": abs(float(delta_X[0, 2])) / 4.0e-4,
        "X_ds_over_bound": abs(float(delta_X[0, 1])) / 1.5e-4,
        "delta_g_tR_over_bound": 0.5 * abs(float(delta_X_uR[2, 2])) / 1.0e-2,
    }
    return {
        "fcnc_ratio": max(checks.values()),
        "channel_ratios": checks,
        "D_light_left_hypercharge_overlap": float(np.sum(d_heavy_L[:, 2] ** 2)),
        "Q_light_right_hypercharge_overlap": float(np.sum(q_heavy_R[:, 2] ** 2)),
    }


def run(central_row: dict, central_flow) -> dict:
    """Continuously bracket rotated 2-loop VL decay stability at +2 sigma m_t and compute FCNC bounds."""
    m_d = float(central_row["M_D"])
    m_q = float(central_row["M_Q"])
    r_qd = m_q / m_d
    y_mix = float(P["y_mix"])
    offset = (2, 0, 0)

    def margin(y: float, samples: int = 48) -> float:
        fl = run_flow_at_md(
            offset, m_d, r_qd=r_qd, y_mix=y,
            include_relevant=False, rtol=1e-9, samples=samples,
        )
        return float(fl.diag.lH_min)

    # Locate exact continuous root where min_lambda_H(y) crosses 0 at +2 sigma m_t
    # Bracket cleanly between y_mix and 0.45
    y_grid = [0.05, 0.12, 0.18, 0.24, 0.30, 0.36, 0.45]
    bracket = None
    prev = None
    for yg in y_grid:
        mv = margin(yg, samples=24)
        if prev is not None and prev[1] > 0.0 >= mv:
            bracket = (prev[0], yg)
            break
        prev = (yg, mv)
    if bracket is None:
        raise RuntimeError("Could not bracket rotated VL decay endpoint y_max")

    endpoint = float(brentq(lambda y: margin(y, samples=48), bracket[0], bracket[1], xtol=1e-9, rtol=1e-11))
    half_width = 1e-6
    y_lo = endpoint - half_width
    y_hi = endpoint + half_width
    margin_lo = margin(y_lo, samples=128)
    margin_hi = margin(y_hi, samples=128)
    if not (margin_lo > 0.0 >= margin_hi):
        raise RuntimeError(f"Bracket verification failed: margin_lo={margin_lo}, margin_hi={margin_hi}")

    fcnc = _fcnc_5x5_svd(m_d, m_q, y_mix)
    tau_d = 16.0 * math.pi * HBAR / (y_mix ** 2 * m_d)
    tau_q = 32.0 * math.pi * HBAR / (y_mix ** 2 * m_q)
    bbn_floor = max(
        math.sqrt(16.0 * math.pi * HBAR / (m_d * 0.1)),
        math.sqrt(32.0 * math.pi * HBAR / (m_q * 0.1)),
    )

    return {
        "y_mix": y_mix,
        "y_lo": y_lo,
        "y_hi": y_hi,
        "y_max_2loop": endpoint,
        "margin_lo": margin_lo,
        "margin_hi": margin_hi,
        "offsets": list(offset),
        "fixed_M_D_GeV": m_d,
        "fixed_M_Q_GeV": m_q,
        "tau_D_s": tau_d,
        "tau_Q_s": tau_q,
        "tau_max_s": max(tau_d, tau_q),
        "BBN_y_floor": bbn_floor,
        "fcnc_ratio": fcnc["fcnc_ratio"],
        "fcnc_channels": fcnc["channel_ratios"],
        "D_light_left_hypercharge_overlap": fcnc["D_light_left_hypercharge_overlap"],
        "Q_light_right_hypercharge_overlap": fcnc["Q_light_right_hypercharge_overlap"],
        "rotated_D_threshold_state": active_state(central_flow, m_d),
        "rotated_Q_threshold_state": active_state(central_flow, m_q),
        "scope": "continuous complete 2-loop rotated-VL stability bracket at +2 sigma m_t and 5x5 broken-phase CKM+VL SVD",
    }


def generated_portal(central_flow) -> dict:
    """Measure exact 1-loop -12 |y_PQ y_D1|^2/(16 pi^2) fermion-determinant portal from tensor_rge."""
    st = active_state(central_flow, M_PQ_RADIAL)
    y_pq = float(st["yPQ"])
    y_d1 = float(st["d12"])
    measured = tr.measure_fermion_det_portal(y_pq, y_d1)
    return {
        "evaluated_scale_GeV": M_PQ_RADIAL,
        "y_PQ": y_pq,
        "y_D1": y_d1,
        "beta_lambda_HPQ_fermion_det": measured["beta_lambda_HPQ_fermion_det"],
        "expected_minus_12_ypq2_yd12_over_16pi2": measured["expected_minus_12_ypq2_yd12_over_16pi2"],
        "two_loop_pure_yukawa_shift": measured["two_loop_pure_yukawa_shift"],
        "lambda_HPQ_at_M_P": float(active_state(central_flow, tr.MP)["lHPQ"]),
        "lambda_SPQ_at_M_P": float(active_state(central_flow, tr.MP)["lSPQ"]),
        "scope": "direct measurement from complete 2-loop Luo-Wang-Xiao tensor engine at M_PQ_radial",
    }
