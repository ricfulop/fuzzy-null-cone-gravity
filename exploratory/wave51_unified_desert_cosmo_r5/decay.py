"""Rank-2 VL quark non-degeneracy (zero Q_perp/D_perp), 5x5 FCNC SVD, LL QCD + V_cs^2 charm FCNC, and 2-loop stability bracket (R5)."""
from __future__ import annotations

import math
import numpy as np
from scipy.optimize import brentq

from flow import active_state, run_flow_at_md
from model import GATE, HBAR, M_PQ_RADIAL, P, V_EW
import tensor_rge as tr

PI = math.pi
CONST = GATE["charm_fcnc_constants"]
G_F = 1.1663788e-5
M_W = 80.3692
M_Z = float(CONST["m_Z"])
M_H = 125.20
M_T = tr.TOP
M_B = float(CONST["m_b"])
M_C = 1.2730
M_S = 0.0935
M_D_QUARK = 0.00470
M_U_QUARK = 0.00216
SIN2_TW = 0.23129
R_B = 0.21629
R_B_SIG = 0.00066
PHI12_DEG = 0.58
PHI12_DEG_SIG = 0.91


def _unitary_ckm() -> np.ndarray:
    """Exact unitary PDG 2024 CKM matrix (standard Chau-Keung parametrization)."""
    s12 = 0.22501
    s23 = 0.04183
    s13 = 0.003732
    delta = 1.147
    c12 = math.sqrt(1.0 - s12 * s12)
    c23 = math.sqrt(1.0 - s23 * s23)
    c13 = math.sqrt(1.0 - s13 * s13)
    eip = complex(math.cos(delta), math.sin(delta))
    eim = eip.conjugate()
    return np.array([
        [c12 * c13, s12 * c13, s13 * eim],
        [-s12 * c23 - c12 * s23 * s13 * eip, c12 * c23 - s12 * s23 * s13 * eip, s23 * c13],
        [s12 * s23 - c12 * c23 * s13 * eip, -c12 * s23 - s12 * c23 * s13 * eip, c23 * c13],
    ], dtype=np.complex128)


def _lam_half(m: float, m1: float, m2: float) -> float:
    a = 1.0 - ((m1 + m2) / m) ** 2
    b = 1.0 - ((m1 - m2) / m) ** 2
    return math.sqrt(max(a, 0.0) * max(b, 0.0))


def _gamma_vector_unit(m: float, mq: float, mv: float, v: float, neutral: bool) -> float:
    """Two-body width per unit |Y_{aj}|^2 (with mixing angle theta = Y v / (sqrt(2) M))."""
    if m <= mq + mv:
        return 0.0
    rq, rv = (mq / m) ** 2, (mv / m) ** 2
    kin = 1.0 + rv - 2.0 * rq - 2.0 * rv * rv + rq * rq + rv * rq
    pref = (4.0 / (v * v)) / (128.0 * PI if neutral else 64.0 * PI)
    mix2_unit = (v * v) / (2.0 * m * m)
    return pref * mix2_unit * (m ** 3) * _lam_half(m, mq, mv) * kin


def _gamma_higgs_unit(m: float, mq: float, mh: float, v: float) -> float:
    if m <= mq + mh:
        return 0.0
    rq, rh = (mq / m) ** 2, (mh / m) ** 2
    kin = 1.0 + 6.0 * rq - rh + rq * rq - rq * rh
    pref = (4.0 / (v * v)) / (128.0 * PI)
    mix2_unit = (v * v) / (2.0 * m * m)
    return pref * mix2_unit * (m ** 3) * _lam_half(m, mq, mh) * kin


def _rank2_vl_widths_and_fcnc(m_d: float, m_q: float, y_mix: float, m_top: float = M_T) -> dict:
    """Explicit rank-2 VL quark texture (Q_1 -> t_R, Q_2 -> c_R; D_1 -> q_L3, D_2 -> q_L1).

    Constructs orthonormal CKM rows/columns so BOTH 2x3 Yukawa matrices Y_Q and Y_D have exact
    rank 2, condition number 1, singular values [y_mix, y_mix], and strictly positive 2x2
    Hermitian decay-width matrices (zero Q_perp, zero D_perp).
    """
    v_ew = (math.sqrt(2.0) * G_F) ** -0.5
    v_ckm = _unitary_ckm()

    # D_1 couples to q_L3 (row 3 of V_CKM), D_2 couples to q_L1 (row 1 of V_CKM): strictly orthogonal
    w_d1 = v_ckm[2, :].copy()
    w_d2 = v_ckm[0, :].copy()
    # Q_1 couples to t_R (col 3 of V_CKM), Q_2 couples to c_R (col 2 of V_CKM): strictly orthogonal
    w_q1 = v_ckm[:, 2].copy()
    w_q2 = v_ckm[:, 1].copy()

    y_d_mat = np.vstack([y_mix * w_d1, y_mix * w_d2])  # (2, 3)
    y_q_mat = np.vstack([y_mix * w_q1, y_mix * w_q2])  # (2, 3)

    d_sv = [float(s) for s in np.linalg.svd(y_d_mat, compute_uv=False)]
    q_sv = [float(s) for s in np.linalg.svd(y_q_mat, compute_uv=False)]
    d_rank = int(np.linalg.matrix_rank(y_d_mat, tol=1e-15))
    q_rank = int(np.linalg.matrix_rank(y_q_mat, tol=1e-15))

    # Full two-body 2x2 Hermitian decay-width matrices (Aguilar-Saavedra kinematics)
    up_masses = (M_U_QUARK, M_C, m_top)
    dn_masses = (M_D_QUARK, M_S, M_B)

    gam_d_mat = np.zeros((2, 2), dtype=np.complex128)
    for i in range(3):
        c_i = (
            _gamma_vector_unit(m_d, up_masses[i], M_W, v_ew, neutral=False)
            + _gamma_vector_unit(m_d, dn_masses[i], M_Z, v_ew, neutral=True)
            + _gamma_higgs_unit(m_d, dn_masses[i], M_H, v_ew)
        )
        gam_d_mat += c_i * np.outer(y_d_mat[:, i], np.conj(y_d_mat[:, i]))

    gam_qu_mat = np.zeros((2, 2), dtype=np.complex128)
    gam_qd_mat = np.zeros((2, 2), dtype=np.complex128)
    for j in range(3):
        cu_j = (
            _gamma_vector_unit(m_q, up_masses[j], M_Z, v_ew, neutral=True)
            + _gamma_higgs_unit(m_q, up_masses[j], M_H, v_ew)
        )
        cd_j = _gamma_vector_unit(m_q, up_masses[j], M_W, v_ew, neutral=False)
        gam_qu_mat += cu_j * np.outer(y_q_mat[:, j], np.conj(y_q_mat[:, j]))
        gam_qd_mat += cd_j * np.outer(y_q_mat[:, j], np.conj(y_q_mat[:, j]))

    eigs_d = sorted(float(x) for x in np.linalg.eigvalsh(gam_d_mat))
    eigs_qu = sorted(float(x) for x in np.linalg.eigvalsh(gam_qu_mat))
    eigs_qd = sorted(float(x) for x in np.linalg.eigvalsh(gam_qd_mat))
    eigs_q = [min(eigs_qu[0], eigs_qd[0]), max(eigs_qu[1], eigs_qd[1])]

    n_stable_d = sum(1 for x in eigs_d if x <= 0.0)
    n_stable_q = sum(1 for x in eigs_q if x <= 0.0)
    tau_d = HBAR / min(eigs_d)
    tau_q = HBAR / min(eigs_q)

    # Exact 5x5 broken-phase mass matrices (complex SVD) for Z-mediated FCNC & R_b bounds
    vev = v_ew / math.sqrt(2.0)
    m_d_5 = np.diag(np.array([M_D_QUARK, M_S, M_B, m_d, m_d], dtype=np.complex128))
    m_d_5[:3, 3] = y_d_mat[0, :] * vev
    m_d_5[:3, 4] = y_d_mat[1, :] * vev
    u_dl, s_d5, _ = np.linalg.svd(m_d_5)
    u_dl = u_dl[:, np.argsort(s_d5)]
    d_heavy_l = u_dl[3:, :3]
    delta_x_d = -(d_heavy_l.conj().T @ d_heavy_l)

    m_u_5 = np.diag(np.array([M_U_QUARK, M_C, m_top, m_q, m_q], dtype=np.complex128))
    m_u_5[3, :3] = y_q_mat[0, :] * vev
    m_u_5[4, :3] = y_q_mat[1, :] * vev
    _, s_u5, u_urh = np.linalg.svd(m_u_5)
    u_ur = u_urh.conj().T[:, np.argsort(s_u5)]
    q_heavy_r = u_ur[3:, :3]
    delta_x_u = q_heavy_r.conj().T @ q_heavy_r

    # PDG 2024 R_b bound on delta g_L^b
    gl, gr = -0.5 + SIN2_TW / 3.0, SIN2_TW / 3.0
    drb_dgl = R_B * (1.0 - R_B) * 2.0 * gl / (gl * gl + gr * gr)
    dgl_bound = 2.0 * R_B_SIG / abs(drb_dgl)

    # Tree-level Z-mediated D^0 - D^0bar from Q_2 right-handed mixing X_{uc}
    x_uc = abs(complex(delta_x_u[0, 1]))
    c1_z_q2 = (G_F / math.sqrt(2.0)) * (x_uc ** 2)

    checks = {
        "delta_g_bL_over_bound": 0.5 * abs(complex(delta_x_d[2, 2])) / dgl_bound,
        "X_sb_over_bound": abs(complex(delta_x_d[1, 2])) / 2.0e-3,
        "X_db_over_bound": abs(complex(delta_x_d[0, 2])) / 4.0e-4,
        "X_ds_over_bound": abs(complex(delta_x_d[0, 1])) / 1.5e-4,
        "delta_g_tR_over_bound": 0.5 * abs(complex(delta_x_u[2, 2])) / 1.0e-2,
        "X_uc_R_Q2_over_bound": x_uc / 1.0e-4,
    }
    return {
        "q_yukawa_rank": q_rank,
        "d_yukawa_rank": d_rank,
        "n_stable_Q": n_stable_q,
        "n_stable_D": n_stable_d,
        "q_singular_values": q_sv,
        "d_singular_values": d_sv,
        "q_condition_number": q_sv[0] / q_sv[1],
        "d_condition_number": d_sv[0] / d_sv[1],
        "w_Q1_dot_w_Q2_abs": float(abs(np.vdot(w_q1, w_q2))),
        "w_D1_dot_w_D2_abs": float(abs(np.vdot(w_d1, w_d2))),
        "q_width_matrix_eigenvalues_GeV": eigs_q,
        "q_up_width_eigenvalues_GeV": eigs_qu,
        "q_down_width_eigenvalues_GeV": eigs_qd,
        "d_width_matrix_eigenvalues_GeV": eigs_d,
        "q_width_min_eigenvalue_GeV": min(eigs_q),
        "d_width_min_eigenvalue_GeV": min(eigs_d),
        "tau_D_s": tau_d,
        "tau_Q_s": tau_q,
        "tau_max_s": max(tau_d, tau_q),
        "fcnc_ratio": max(checks.values()),
        "channel_ratios": checks,
        "Q2_tree_Z_charm_C1_GeV_m2": c1_z_q2,
        "D_light_left_hypercharge_overlap": float(np.sum(np.abs(d_heavy_l[:, 2]) ** 2)),
        "Q_light_right_hypercharge_overlap": float(np.sum(np.abs(q_heavy_r[:, 2]) ** 2)),
    }


def _alpha_s_lo(mu: float, m_top: float) -> float:
    def step(inv_a: float, nf: int, mu_from: float, mu_to: float) -> float:
        b0 = 11.0 - 2.0 * nf / 3.0
        return inv_a + b0 / (2.0 * PI) * math.log(mu_to / mu_from)

    inv = 1.0 / float(CONST["alpha_s_MZ"])
    if mu >= M_Z:
        if mu <= m_top:
            return 1.0 / step(inv, 5, M_Z, mu)
        return 1.0 / step(step(inv, 5, M_Z, m_top), 6, m_top, mu)
    if mu >= M_B:
        return 1.0 / step(inv, 5, M_Z, mu)
    return 1.0 / step(step(inv, 5, M_Z, M_B), 4, M_B, mu)


def _vll_qcd_factor(m_high: float, mu_low: float, m_top: float) -> float:
    """LO QCD running factor C_1(mu_low) / C_1(m_high) for VLL Delta C = 2 operator (gamma_0 = 4)."""
    knots = [m_high]
    for thr in (m_top, M_B):
        if mu_low < thr < m_high:
            knots.append(thr)
    knots.append(mu_low)
    fac = 1.0
    for hi, lo in zip(knots[:-1], knots[1:]):
        mid = math.sqrt(hi * lo)
        nf = 6 if mid > m_top else (5 if mid > M_B else 4)
        expo = 6.0 / (33.0 - 2.0 * nf)
        fac *= (_alpha_s_lo(hi, m_top) / _alpha_s_lo(lo, m_top)) ** expo
    return fac


def _charm_box_ll(y_u: float, m_phi: float) -> dict:
    """First-principles LL QCD C_1 D^0 - D^0bar mixing with full V_us^2 V_cs^2 and C_4 comparison."""
    vus, vcs = float(CONST["V_us"]), float(CONST["V_cs"])
    m_top_2s = float(CONST["m_t_2sigma"])
    c1_high = (y_u * y_u * vus * vcs) ** 2 / (128.0 * PI * PI * m_phi * m_phi)
    eta = _vll_qcd_factor(m_phi, float(CONST["mu_had_GeV"]), m_top_2s)
    c1_low = c1_high * eta
    md0, fd, b1 = float(CONST["m_D0"]), float(CONST["f_D_GeV"]), float(CONST["B1_D_3GeV"])
    o1 = (2.0 / 3.0) * md0 * md0 * fd * fd * b1
    m12 = c1_low * o1 / (2.0 * md0)
    gamma_d = HBAR / float(CONST["tau_D0_s"])
    x_np = 2.0 * abs(m12) / gamma_d
    x_bound = float(CONST["x12_central"]) + 1.96 * float(CONST["x12_sigma"])
    phi_hi = math.radians(abs(PHI12_DEG) + 1.96 * PHI12_DEG_SIG)
    x_sin_bound = x_bound * math.sin(phi_hi)
    c4_bound = float(CONST["C4_bound_GeV_m2"])
    return {
        "C1_at_M_GeV_m2": c1_high,
        "QCD_LO_running_factor": eta,
        "C1_at_3GeV_GeV_m2": c1_low,
        "O1_matrix_element_GeV4": o1,
        "M12_GeV": m12,
        "Gamma_D_GeV": gamma_d,
        "x_NP": x_np,
        "x12_95pct_upper": x_bound,
        "ratio_vs_x12": x_np / x_bound,
        "x12_sinphi_95pct_upper": x_sin_bound,
        "ratio_vs_x12_sinphi_maxphase": x_np / x_sin_bound,
        "C4_bound_GeV_m2": c4_bound,
        "ratio_vs_C4_bound": c1_low / c4_bound,
        "tree_level_DeltaC2": 0.0,
    }


def _charm_fcnc_full(m_phi1: float, m_phi2: float, y_u1: float, y_u2: float, c1_z_q2: float) -> dict:
    ch1 = _charm_box_ll(y_u1, m_phi1)
    ch2 = _charm_box_ll(y_u2, m_phi2)
    vus, vcs = float(CONST["V_us"]), float(CONST["V_cs"])
    m_top_2s = float(CONST["m_t_2sigma"])
    c_mix_high = (
        2.0 * (y_u1 * y_u2 * vus * vcs) ** 2
        / (128.0 * PI * PI * (m_phi2 * m_phi2 - m_phi1 * m_phi1))
        * math.log((m_phi2 * m_phi2) / (m_phi1 * m_phi1))
    )
    eta_mix = _vll_qcd_factor(math.sqrt(m_phi1 * m_phi2), float(CONST["mu_had_GeV"]), m_top_2s)
    c_mix_low = c_mix_high * eta_mix
    scale_x12 = ch1["ratio_vs_x12"] / ch1["C1_at_3GeV_GeV_m2"]
    mix_ratio_x12 = c_mix_low * scale_x12
    q2_ratio_x12 = c1_z_q2 * _vll_qcd_factor(m_phi2, float(CONST["mu_had_GeV"]), m_top_2s) * scale_x12
    c4_bound = float(CONST["C4_bound_GeV_m2"])
    tot_x12 = ch1["ratio_vs_x12"] + ch2["ratio_vs_x12"] + mix_ratio_x12
    tot_c4 = ch1["ratio_vs_C4_bound"] + ch2["ratio_vs_C4_bound"] + c_mix_low / c4_bound
    return {
        "includes_V_cs_squared": True,
        "includes_LL_QCD_running": True,
        "phi1": ch1,
        "phi2": ch2,
        "mixed_C1_at_M_GeV_m2": c_mix_high,
        "mixed_C1_at_3GeV_GeV_m2": c_mix_low,
        "mixed_ratio_vs_x12": mix_ratio_x12,
        "Q2_tree_Z_C1_GeV_m2": c1_z_q2,
        "Q2_tree_Z_ratio_vs_x12": q2_ratio_x12,
        "charm_phi1_fcnc_ratio": ch1["ratio_vs_x12"],
        "charm_phi2_fcnc_ratio": ch2["ratio_vs_x12"],
        "charm_total_fcnc_ratio": tot_x12,
        "charm_C4_bound_ratio": tot_c4,
    }


def run(central_row: dict, central_flow, box3_rows: list[dict] | None = None) -> dict:
    """Continuously bracket rank-2 2-loop VL decay stability at +2 sigma m_t, prove zero Q_perp/D_perp, and check FCNC."""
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
        raise RuntimeError("Could not bracket rank-2 VL decay endpoint y_max")

    endpoint = float(brentq(lambda y: margin(y, samples=48), bracket[0], bracket[1], xtol=1e-9, rtol=1e-11))
    half_width = 1e-6
    y_lo = endpoint - half_width
    y_hi = endpoint + half_width
    margin_lo = margin(y_lo, samples=128)
    margin_hi = margin(y_hi, samples=128)
    if not (margin_lo > 0.0 >= margin_hi):
        raise RuntimeError(f"Bracket verification failed: margin_lo={margin_lo}, margin_hi={margin_hi}")

    vl = _rank2_vl_widths_and_fcnc(m_d, m_q, y_mix, m_top=float(CONST["m_t_2sigma"]))
    charm = _charm_fcnc_full(
        float(P["M_Phi1"]), float(P["M_Phi2"]),
        float(P["y_u_Phi"][0]), float(P["y_u_Phi"][1]),
        vl["Q2_tree_Z_charm_C1_GeV_m2"],
    )
    tau_max_3sigma = vl["tau_max_s"]
    if box3_rows:
        tau_max_3sigma = max(
            _rank2_vl_widths_and_fcnc(float(r["M_D"]), float(r["M_Q"]), y_mix, m_top=float(CONST["m_t_2sigma"]))["tau_max_s"]
            for r in box3_rows
        )

    bbn_floor = max(
        math.sqrt(16.0 * PI * HBAR / (m_d * 0.1)),
        math.sqrt(32.0 * PI * HBAR / (m_q * 0.1)),
    )

    return {
        "vl_texture": P["vl_texture"],
        "y_mix": y_mix,
        "y_lo": y_lo,
        "y_hi": y_hi,
        "y_max_2loop": endpoint,
        "margin_lo": margin_lo,
        "margin_hi": margin_hi,
        "offsets": list(offset),
        "fixed_M_D_GeV": m_d,
        "fixed_M_Q_GeV": m_q,
        "q_yukawa_rank": vl["q_yukawa_rank"],
        "d_yukawa_rank": vl["d_yukawa_rank"],
        "n_stable_Q": vl["n_stable_Q"],
        "n_stable_D": vl["n_stable_D"],
        "q_singular_values": vl["q_singular_values"],
        "d_singular_values": vl["d_singular_values"],
        "q_condition_number": vl["q_condition_number"],
        "d_condition_number": vl["d_condition_number"],
        "w_Q1_dot_w_Q2_abs": vl["w_Q1_dot_w_Q2_abs"],
        "w_D1_dot_w_D2_abs": vl["w_D1_dot_w_D2_abs"],
        "q_width_matrix_eigenvalues_GeV": vl["q_width_matrix_eigenvalues_GeV"],
        "q_up_width_eigenvalues_GeV": vl["q_up_width_eigenvalues_GeV"],
        "q_down_width_eigenvalues_GeV": vl["q_down_width_eigenvalues_GeV"],
        "d_width_matrix_eigenvalues_GeV": vl["d_width_matrix_eigenvalues_GeV"],
        "q_width_min_eigenvalue_GeV": vl["q_width_min_eigenvalue_GeV"],
        "d_width_min_eigenvalue_GeV": vl["d_width_min_eigenvalue_GeV"],
        "tau_D_s": vl["tau_D_s"],
        "tau_Q_s": vl["tau_Q_s"],
        "tau_max_s": vl["tau_max_s"],
        "tau_max_3sigma_box_s": tau_max_3sigma,
        "BBN_y_floor": bbn_floor,
        "fcnc_ratio": vl["fcnc_ratio"],
        "fcnc_channels": vl["channel_ratios"],
        "charm_phi1_fcnc_ratio": charm["charm_phi1_fcnc_ratio"],
        "charm_phi2_fcnc_ratio": charm["charm_phi2_fcnc_ratio"],
        "charm_total_fcnc_ratio": charm["charm_total_fcnc_ratio"],
        "charm_C4_bound_ratio": charm["charm_C4_bound_ratio"],
        "charm_phi12_fcnc_details": charm,
        "D_light_left_hypercharge_overlap": vl["D_light_left_hypercharge_overlap"],
        "Q_light_right_hypercharge_overlap": vl["Q_light_right_hypercharge_overlap"],
        "rank2_D_threshold_state": active_state(central_flow, m_d),
        "rank2_Q_threshold_state": active_state(central_flow, m_q),
        "scope": "explicit rank-2 VL texture (Q1->tR, Q2->cR, D1->qL3, D2->qL1; zero Q_perp/D_perp), full two-body Aguilar-Saavedra 2x2 width matrices, 5x5 complex CKM+VL SVD, and LL QCD + V_cs^2 charm D0-D0bar mixing",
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
        "scope": "direct measurement from complete 2-loop Luo-Wang-Xiao 69-state tensor engine at M_PQ_radial",
    }
