"""Continuous rotated 2-loop VL decay bracket, 5x5 FCNC SVD, charm Phi_1 FCNC, and shared-D1 PQ portal (R4)."""
from __future__ import annotations

import math
import numpy as np
from scipy.optimize import brentq

from flow import active_state, run_flow_at_md
from model import HBAR, M_PQ_RADIAL, P, V_EW
import tensor_rge as tr


def _fcnc_5x5_svd(m_d: float, m_q: float, y_mix: float) -> dict:
    """Exact 5x5 broken-phase quark mass-matrix SVD for Z-mediated FCNC and R_b bounds."""
    vev = V_EW / math.sqrt(2.0)
    v_ckm_3 = np.array([0.0038, 0.0410, 0.99915], dtype=float)

    Md = np.diag([0.00467, 0.0934, 4.18, m_d, m_d])
    for i in range(3):
        Md[i, 3] = y_mix * v_ckm_3[i] * vev
        Md[i, 4] = y_mix * v_ckm_3[i] * vev
    Ud_L, s_d, _ = np.linalg.svd(Md)
    order_d = np.argsort(s_d)
    Ud_L = Ud_L[:, order_d]

    d_heavy_L = Ud_L[3:, :3]
    delta_X = -(d_heavy_L.T @ d_heavy_L)

    Mu = np.diag([0.00216, 1.27, tr.TOP, m_q, m_q])
    for j in range(3):
        Mu[3, j] = y_mix * v_ckm_3[j] * vev
        Mu[4, j] = y_mix * v_ckm_3[j] * vev
    _, s_u, Uu_Rh = np.linalg.svd(Mu)
    order_u = np.argsort(s_u)
    Uu_R = Uu_Rh.T[:, order_u]
    q_heavy_R = Uu_R[3:, :3]
    delta_X_uR = q_heavy_R.T @ q_heavy_R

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


def _charm_phi1_fcnc_bound(m_phi1: float, m_phi2: float, y_u1: float, y_u2: float) -> dict:
    """Evaluate charm-sector D^0-D^0bar mixing bound for inert doublets Phi_1 and Phi_2.

    Because Phi_{1,2} carry zero VEV (inert Z_3^lep doublets) and couple to 2nd-generation charm
    (q_{L2}-u^c_{R2}), tree-level FCNC vanishes identically. The leading Delta C = 2 contribution
    arises at 1-loop (box diagrams with CKM misalignment ~ V_us = 0.225):
      |C_1^D| ~ |y_{u,i}|^4 |V_us|^2 / (128 pi^2 M_{Phi_i}^2)
    compared against the conservative UTfit / PDG bound |C_1^D| < (1.0e7 GeV)^-2 (1.0e-14 GeV^-2)
    and |C_4^D| < (3.0e7 GeV)^-2 (1.11e-15 GeV^-2).
    """
    v_us = 0.225
    c1_bound = 1.0 / (1.0e7 ** 2)
    c4_bound = 1.0 / (3.0e7 ** 2)
    c_box_phi1 = (y_u1 ** 4) * (v_us ** 2) / (128.0 * math.pi ** 2 * m_phi1 ** 2)
    c_box_phi2 = (y_u2 ** 4) * (v_us ** 2) / (128.0 * math.pi ** 2 * m_phi2 ** 2)
    c_box_mixed = (y_u1 ** 2 * y_u2 ** 2) * (v_us ** 2) / (64.0 * math.pi ** 2 * (m_phi2 ** 2 - m_phi1 ** 2)) * math.log(m_phi2 / m_phi1)
    c_tot = c_box_phi1 + c_box_phi2 + c_box_mixed
    return {
        "tree_level_fcnc": 0.0,
        "C_D_box_Phi1_GeV_m2": c_box_phi1,
        "C_D_box_Phi2_GeV_m2": c_box_phi2,
        "C_D_box_mixed_GeV_m2": c_box_mixed,
        "C_D_box_total_GeV_m2": c_tot,
        "C_1_bound_GeV_m2": c1_bound,
        "C_4_bound_GeV_m2": c4_bound,
        "charm_phi1_fcnc_ratio": c_box_phi1 / c4_bound,
        "charm_total_phi12_fcnc_ratio": c_tot / c4_bound,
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
    charm_fcnc = _charm_phi1_fcnc_bound(
        float(P["M_Phi1"]), float(P["M_Phi2"]),
        float(P["y_u_Phi"][0]), float(P["y_u_Phi"][1]),
    )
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
        "charm_phi1_fcnc_ratio": charm_fcnc["charm_phi1_fcnc_ratio"],
        "charm_phi12_fcnc_details": charm_fcnc,
        "D_light_left_hypercharge_overlap": fcnc["D_light_left_hypercharge_overlap"],
        "Q_light_right_hypercharge_overlap": fcnc["Q_light_right_hypercharge_overlap"],
        "rotated_D_threshold_state": active_state(central_flow, m_d),
        "rotated_Q_threshold_state": active_state(central_flow, m_q),
        "scope": "continuous complete 2-loop rotated-VL stability bracket at +2 sigma m_t, 5x5 CKM+VL SVD, and charm-sector Phi_1/Phi_2 D0-D0bar box bound",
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
