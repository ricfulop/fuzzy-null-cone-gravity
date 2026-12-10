"""Probe B (decay): independent recomputation of R4's charm Phi1 D0-D0bar ratio, VL lifetime and VL FCNC ratio.

Independent side (this file): every formula below is written from standard textbook / PDG expressions.
R4 side (object under test, read only as data): the parameter card (y_mix, M_Phi1, M_Phi2, y_u_Phi, r_QD),
the per-row M_D / M_Q / offsets of the archived Spark boxes, and the recorded rge.decay numbers that are
compared against. No R4 module is imported.

Physics conventions
-------------------
* Charm: Phi_1 is an inert doublet (no vev, Z_3-charged so no Phi Phi propagator => no tree Delta C = 2)
  coupling y q_L2 PhiTilde u_R2. In the down-aligned basis the up component of q_L2 is
  V_us u_L + V_cs c_L + V_ts t_L, so the neutral scalar couples ubar_L c_R with y V_us and cbar_L c_R
  with y V_cs. The only Delta C = 2 one-loop diagram is the scalar box with an internal c_R line, which
  generates the LL operator O_1 = (ubar_L gamma^mu c_L)(ubar_L gamma_mu c_L) with
      C_1(M) = (y^2 V_us V_cs)^2 / (128 pi^2 M^2)
  (the standard heavy-scalar box with massless internal fermions). C_1 is run to 3 GeV at LO QCD
  (gamma_0 = 4, exponent 6/(33 - 2 n_f)), M_12 = C_1 <O_1>/(2 m_D) with <O_1> = (2/3) m_D^2 f_D^2 B_1,
  x_NP = 2 |M_12| / Gamma_D, and the ratio is x_NP / x_12^{95%} (HFLAV x_12 upper bound).
* VL quarks: a down-type singlet D with Yukawa y qbar_L3-like H D_R (flavour vector w = R4's CKM column)
  mixes with left-handed light quarks with angle theta_i = y w_i v / (sqrt 2 M). Widths into W u_i,
  Z d_i, h d_i use the full two-body formulas (Aguilar-Saavedra et al. conventions,
  g^2/m_W^2 = g^2/(c_W^2 m_Z^2) = 4/v^2 at tree level), which reduce to y^2 M / (16 pi) for M >> v.
  A VL doublet component coupled with y_Q to u_R decays to (Z t, h t) or W t with total
  y_Q^2 M / (32 pi).
* Degenerate copies: R4's card has two Dirac D and two Dirac Q at one mass each. For a degenerate set
  with coupling rows Y the mass-eigenstate couplings are the singular values of Y; a zero singular value
  is a state with no renormalizable decay. The two Q carry identical couplings and nothing else
  distinguishes them, so one Q combination is exactly stable (accidental U(1)). The two D are split
  radiatively by the PQ Yukawa, which couples only D_1, so both D eigenstates keep coupling y_mix.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np

LANE = Path(__file__).resolve().parent
REPO = LANE.parent.parent
R4_REL = "exploratory/wave51_unified_desert_cosmo_r4"
R4 = REPO / R4_REL
BASELINE = "13da79c2f7c572b31acecbc4225a4e1188e9d71d"
PRODUCER = "decay_audit.py"

# Unbounded-lifetime sentinel (JSON forbids inf): the largest finite double.
STABLE_SENTINEL_S = sys.float_info.max

# ---------------------------------------------------------------- constants (stated sources)
CONST = {
    "hbar_GeV_s": 6.582119569e-25,      # CODATA 2018 (exact in SI), PDG 2024
    "G_F_GeV_m2": 1.1663788e-5,         # PDG 2024
    "m_W": 80.3692,                     # PDG 2024 average
    "m_Z": 91.1880,                     # PDG 2024
    "m_h": 125.20,                      # PDG 2024
    "m_t": 172.57,                      # PDG 2024 direct average
    "m_t_sigma": 0.29,                  # PDG 2024
    "m_b": 4.183, "m_c": 1.2730, "m_s": 0.0935, "m_d": 0.00470, "m_u": 0.00216,  # PDG 2024
    "alpha_s_MZ": 0.1180,               # PDG 2024
    "V_us": 0.22501, "V_cs": 0.97349,   # PDG 2024 CKM global fit magnitudes
    "m_D0": 1.86484,                    # PDG 2024
    "tau_D0_s": 410.3e-15,              # PDG 2024
    "f_D_GeV": 0.2120,                  # FLAG 2024, N_f = 2+1+1
    "B1_D_3GeV": 0.757,                 # ETM 2015 (arXiv:1505.06639), MSbar at 3 GeV
    "mu_had_GeV": 3.0,
    "x12_central": 0.409e-2,            # HFLAV 2023 average (arXiv:2411.18639), x_12
    "x12_sigma": 0.048e-2,
    "phi12_deg_central": 0.58,          # HFLAV 2023, phi_12
    "phi12_deg_sigma": 0.91,
    "R_b": 0.21629, "R_b_sigma": 0.00066,  # PDG 2024 electroweak review
    "sin2_thetaW_MSbar": 0.23129,       # PDG 2024
}
SOURCES = {
    "PDG": "Review of Particle Physics, PDG 2024 edition (Navas et al., Phys. Rev. D 110, 030001)",
    "FLAG": "FLAG Review 2024 (arXiv:2411.04268), f_D N_f=2+1+1",
    "ETM_B1": "Carrasco et al. 2015 (arXiv:1505.06639), D-meson bag parameter B_1 at 3 GeV MSbar",
    "HFLAV": "HFLAV 2023 (arXiv:2411.18639), charm mixing x_12 and phi_12",
    "widths": "Aguilar-Saavedra, Benbrik, Heinemeyer, Perez-Victoria 2013 (arXiv:1306.0572) two-body VLQ widths",
    "box": "heavy-scalar box with massless internal fermion, C = (lambda lambda'*)^2/(128 pi^2 M^2)",
}


def v_ew() -> float:
    return (math.sqrt(2.0) * CONST["G_F_GeV_m2"]) ** -0.5


# ---------------------------------------------------------------- charm D0-D0bar
def alpha_s_lo(mu: float, m_top: float) -> float:
    """One-loop alpha_s with n_f thresholds at m_b and m_t, from alpha_s(M_Z)."""
    mz, mb = CONST["m_Z"], CONST["m_b"]

    def step(inv_a: float, nf: int, mu_from: float, mu_to: float) -> float:
        b0 = 11.0 - 2.0 * nf / 3.0
        return inv_a + b0 / (2.0 * math.pi) * math.log(mu_to / mu_from)

    inv = 1.0 / CONST["alpha_s_MZ"]
    if mu >= mz:
        if mu <= m_top:
            return 1.0 / step(inv, 5, mz, mu)
        inv_t = step(inv, 5, mz, m_top)
        return 1.0 / step(inv_t, 6, m_top, mu)
    if mu >= mb:
        return 1.0 / step(inv, 5, mz, mu)
    inv_b = step(inv, 5, mz, mb)
    return 1.0 / step(inv_b, 4, mb, mu)


def vll_running_factor(m_high: float, mu_low: float, m_top: float) -> float:
    """LO QCD factor C_1(mu_low)/C_1(m_high) for the VLL Delta F = 2 operator (gamma_0 = 4)."""
    knots = [m_high]
    for thr in (m_top, CONST["m_b"]):
        if mu_low < thr < m_high:
            knots.append(thr)
    knots.append(mu_low)
    fac = 1.0
    for hi, lo in zip(knots[:-1], knots[1:]):
        mid = math.sqrt(hi * lo)
        nf = 6 if mid > m_top else (5 if mid > CONST["m_b"] else 4)
        expo = 6.0 / (33.0 - 2.0 * nf)
        fac *= (alpha_s_lo(hi, m_top) / alpha_s_lo(lo, m_top)) ** expo
    return fac


def charm_box(y: float, m_phi: float, m_top: float) -> dict:
    vus, vcs = CONST["V_us"], CONST["V_cs"]
    c1_high = (y * y * vus * vcs) ** 2 / (128.0 * math.pi ** 2 * m_phi ** 2)
    eta = vll_running_factor(m_phi, CONST["mu_had_GeV"], m_top)
    c1_low = c1_high * eta
    md, fd, b1 = CONST["m_D0"], CONST["f_D_GeV"], CONST["B1_D_3GeV"]
    o1 = (2.0 / 3.0) * md * md * fd * fd * b1
    m12 = c1_low * o1 / (2.0 * md)
    gamma_d = CONST["hbar_GeV_s"] / CONST["tau_D0_s"]
    x_np = 2.0 * abs(m12) / gamma_d
    x_bound = CONST["x12_central"] + 1.96 * CONST["x12_sigma"]
    # CP-violating conservative variant: maximal NP phase against |x_12 sin phi_12| at 95%.
    phi_hi = math.radians(abs(CONST["phi12_deg_central"]) + 1.96 * CONST["phi12_deg_sigma"])
    x_sin_bound = x_bound * math.sin(phi_hi)
    c1_equiv_bound_high = x_bound * gamma_d * 2.0 * md / (2.0 * o1) / eta
    return {
        "C1_at_M_GeV_m2": c1_high,
        "QCD_LO_running_factor_M_to_3GeV": eta,
        "C1_at_3GeV_GeV_m2": c1_low,
        "O1_matrix_element_GeV4": o1,
        "M12_GeV": m12,
        "Gamma_D_GeV": gamma_d,
        "x_NP": x_np,
        "x12_95pct_upper": x_bound,
        "ratio_vs_x12": x_np / x_bound,
        "x12_sinphi_95pct_upper": x_sin_bound,
        "ratio_vs_x12_sinphi_maxphase": x_np / x_sin_bound,
        "C1_bound_equiv_at_M_GeV_m2": c1_equiv_bound_high,
        "tree_level_DeltaC2": 0.0,
    }


# ---------------------------------------------------------------- VL two-body widths
def lam_half(m: float, m1: float, m2: float) -> float:
    a = 1.0 - ((m1 + m2) / m) ** 2
    b = 1.0 - ((m1 - m2) / m) ** 2
    return math.sqrt(max(a, 0.0) * max(b, 0.0))


def gamma_vector(m: float, mix: float, mq: float, mv: float, v: float, neutral: bool) -> float:
    """Gamma(F -> V q) for mixing mix; W: g^2/(64 pi), Z: g^2/(128 pi c_W^2); g^2/m_V^2 -> 4/v^2."""
    if m <= mq + mv:
        return 0.0
    rq, rv = (mq / m) ** 2, (mv / m) ** 2
    kin = 1.0 + rv - 2.0 * rq - 2.0 * rv * rv + rq * rq + rv * rq
    pref = (4.0 / (v * v)) / (128.0 * math.pi if neutral else 64.0 * math.pi)
    return pref * mix * mix * m ** 3 * lam_half(m, mq, mv) * kin


def gamma_higgs(m: float, mix: float, mq: float, mh: float, v: float) -> float:
    if m <= mq + mh:
        return 0.0
    rq, rh = (mq / m) ** 2, (mh / m) ** 2
    kin = 1.0 + 6.0 * rq - rh + rq * rq - rq * rh
    pref = (4.0 / (v * v)) / (128.0 * math.pi)
    return pref * mix * mix * m ** 3 * lam_half(m, mq, mh) * kin


def singlet_d_width(m: float, y: float, w: np.ndarray, m_top: float) -> dict:
    """Down-type singlet: theta_i = y w_i v/(sqrt2 M); channels W u_i, Z d_i, h d_i."""
    v = v_ew()
    up = (CONST["m_u"], CONST["m_c"], m_top)
    dn = (CONST["m_d"], CONST["m_s"], CONST["m_b"])
    gw = gz = gh = 0.0
    for i in range(3):
        th = y * float(w[i]) * v / (math.sqrt(2.0) * m)
        gw += gamma_vector(m, th, up[i], CONST["m_W"], v, neutral=False)
        gz += gamma_vector(m, th, dn[i], CONST["m_Z"], v, neutral=True)
        gh += gamma_higgs(m, th, dn[i], CONST["m_h"], v)
    tot = gw + gz + gh
    return {"Gamma_W": gw, "Gamma_Z": gz, "Gamma_h": gh, "Gamma_total": tot,
            "tau_s": CONST["hbar_GeV_s"] / tot if tot > 0 else STABLE_SENTINEL_S}


def doublet_component_width(m: float, y_q: float, w: np.ndarray, m_top: float) -> dict:
    """Doublet coupled y_Q Qbar HTilde u_R: theta_R,j = y_Q w_j v/(sqrt2 M).

    Up component: Z u_j + h u_j; down component: W u_j. Lifetime of each component returned."""
    v = v_ew()
    up = (CONST["m_u"], CONST["m_c"], m_top)
    gz = gh = gw = 0.0
    for j in range(3):
        th = y_q * float(w[j]) * v / (math.sqrt(2.0) * m)
        gz += gamma_vector(m, th, up[j], CONST["m_Z"], v, neutral=True)
        gh += gamma_higgs(m, th, up[j], CONST["m_h"], v)
        gw += gamma_vector(m, th, up[j], CONST["m_W"], v, neutral=False)
    g_up, g_dn = gz + gh, gw
    hb = CONST["hbar_GeV_s"]
    return {"Gamma_up_component": g_up, "Gamma_down_component": g_dn,
            "tau_up_s": hb / g_up if g_up > 0 else STABLE_SENTINEL_S,
            "tau_down_s": hb / g_dn if g_dn > 0 else STABLE_SENTINEL_S}


def degenerate_eigen_couplings(rows: list[list[float]]) -> list[float]:
    """Mass-eigenstate couplings of a mass-degenerate set with coupling rows (singular values, padded)."""
    a = np.asarray(rows, dtype=float)
    sv = list(np.linalg.svd(a, compute_uv=False))
    sv += [0.0] * (a.shape[0] - len(sv))
    return [float(s) for s in sorted(sv, reverse=True)]


# ---------------------------------------------------------------- VL Z-FCNC (analytic mixing)
def vl_fcnc(m_d: float, m_q: float, y: float, w: np.ndarray, n_d: int, n_q: int) -> dict:
    v = v_ew()
    # sum over heavy states of theta_i theta_j is basis invariant: n copies of coupling y
    xd = n_d * (y * v / (math.sqrt(2.0) * m_d)) ** 2 * np.outer(w, w)
    xu = n_q * (y * v / (math.sqrt(2.0) * m_q)) ** 2 * np.outer(w, w)
    s2 = CONST["sin2_thetaW_MSbar"]
    gl, gr = -0.5 + s2 / 3.0, s2 / 3.0
    rb = CONST["R_b"]
    drb_dgl = rb * (1.0 - rb) * 2.0 * gl / (gl * gl + gr * gr)
    dgl_bound = 2.0 * CONST["R_b_sigma"] / abs(drb_dgl)
    ch = {
        "delta_g_bL_over_bound": 0.5 * abs(float(xd[2, 2])) / dgl_bound,
        # off-diagonal bounds kept at R4's values (decay.py lines 41-44) for schema continuity;
        # they are not the binding channel (each is < 1e-24 here).
        "X_sb_over_bound": abs(float(xd[1, 2])) / 2.0e-3,
        "X_db_over_bound": abs(float(xd[0, 2])) / 4.0e-4,
        "X_ds_over_bound": abs(float(xd[0, 1])) / 1.5e-4,
        "delta_g_tR_over_bound": 0.5 * abs(float(xu[2, 2])) / 1.0e-2,
    }
    return {"channels": ch, "fcnc_ratio": max(ch.values()), "delta_gL_b_bound_from_Rb": dgl_bound,
            "X_bb": float(xd[2, 2]), "X_sb": float(xd[1, 2]), "X_db": float(xd[0, 2]), "X_ds": float(xd[0, 1])}


# ---------------------------------------------------------------- driver
def load_r4() -> dict:
    params = json.loads((R4 / "parameters.json").read_text())
    boxes = json.loads((R4 / "results" / "spark_boxes.json").read_text())
    ev = json.loads((R4 / "results" / "evidence.json").read_text())
    return {"params": params, "boxes": boxes, "decay": ev["rge"]["decay"]}


def compute() -> dict:
    r4 = load_r4()
    p, dec = r4["params"], r4["decay"]
    y_mix = float(p["y_mix"])
    m_top_2s = CONST["m_t"] + 2.0 * CONST["m_t_sigma"]
    w = np.array([0.0038, 0.0410, 0.99915])  # R4's flavour vector (decay.py:16), card input
    w = w / np.linalg.norm(w)

    # charm (Phi1 only is the gated quantity; Phi2 reported)
    ch1 = charm_box(float(p["y_u_Phi"][0]), float(p["M_Phi1"]), m_top_2s)
    ch2 = charm_box(float(p["y_u_Phi"][1]), float(p["M_Phi2"]), m_top_2s)
    charm_ratio = ch1["ratio_vs_x12"]

    # degenerate-copy eigencouplings (R4 card: two Dirac D, two Dirac Q, one mass each)
    q_eig = degenerate_eigen_couplings([[y_mix], [y_mix]])
    d_eig_exact_degenerate = degenerate_eigen_couplings([[y_mix], [y_mix]])
    d_eig_pq_split = [y_mix, y_mix]  # PQ Yukawa splits D1 from D2: eigenstates D1, D2, each y_mix
    n_stable_q = sum(1 for s in q_eig if s == 0.0)

    rows2 = r4["boxes"]["2"]
    rows_kt2 = [r for r in rows2 if r["offsets"][0] == 2]
    per_row = []
    for r in rows_kt2:
        md, mq = float(r["M_D"]), float(r["M_Q"])
        dw = singlet_d_width(md, y_mix, w, m_top_2s)
        qw = doublet_component_width(mq, q_eig[0], w, m_top_2s)
        per_row.append({"offsets": r["offsets"], "M_D": md, "M_Q": mq, "tau_D_s": dw["tau_s"],
                        "tau_Qplus_s": max(qw["tau_up_s"], qw["tau_down_s"]),
                        "R4_tau_D_s": float(r["tau_D_s"]), "R4_tau_Q_s": float(r["tau_Q_s"])})
    tau_d_max = max(x["tau_D_s"] for x in per_row)
    tau_qp_max = max(x["tau_Qplus_s"] for x in per_row)
    tau_decaying_max = max(tau_d_max, tau_qp_max)
    tau_max = STABLE_SENTINEL_S if n_stable_q > 0 else tau_decaying_max

    # same-point comparison with R4's central number (central M_D, M_Q)
    md_c, mq_c = float(dec["fixed_M_D_GeV"]), float(dec["fixed_M_Q_GeV"])
    dw_c = singlet_d_width(md_c, y_mix, w, m_top_2s)
    qw_c = doublet_component_width(mq_c, q_eig[0], w, m_top_2s)
    qw_c_single = doublet_component_width(mq_c, y_mix, w, m_top_2s)
    heavy_limit_d = CONST["hbar_GeV_s"] * 16.0 * math.pi / (y_mix ** 2 * md_c)

    # rows over the full 3 sigma box (report only)
    rows3 = r4["boxes"]["3"]
    tau_d_3s = max(singlet_d_width(float(r["M_D"]), y_mix, w, m_top_2s)["tau_s"] for r in rows3)

    # illustrative Planck-suppressed dim-6 decay of the stable Q combination (unit coefficient)
    mpl_red = 2.435e18
    gam_dim6 = mq_c ** 5 / (192.0 * math.pi ** 3 * mpl_red ** 4)

    fc = vl_fcnc(md_c, mq_c, y_mix, w, n_d=2, n_q=2)

    r4_charm = float(dec["charm_phi1_fcnc_ratio"])
    r4_tau = float(dec["tau_max_s"])
    meas = {
        "B_charm_fcnc_ratio": charm_ratio,
        "B_vl_tau_max_s": tau_max,
        "B_charm_fcnc_abs_log10_vs_R4": abs(math.log10(charm_ratio) - math.log10(r4_charm)),
        "B_vl_tau_abs_log10_vs_R4": abs(math.log10(tau_max) - math.log10(r4_tau)),
    }
    diag = {
        "readings": {
            "B_charm_fcnc_ratio": "x_NP(Phi1 box, LO-run to 3 GeV) / x_12 95% upper bound (HFLAV); NP phase is the CKM phase of (V_us V_cs*)^2, i.e. CP conserving, so the CP-conserving x_12 bound is the literal comparison",
            "B_vl_tau_max_s": "maximum over all VL mass eigenstates at m_t + 2 sigma over the kt=+2 rows of the 125-row box; one Q combination has zero coupling (stable) so the literal maximum is unbounded, encoded as the largest finite double",
            "inputs_from_R4": "card y_mix, M_Phi1/2, y_u_Phi, flavour vector w (decay.py:16); per-row M_D, M_Q from R4 spark_boxes.json (another probe recomputes M_D independently)",
        },
        "constants": CONST,
        "sources": SOURCES,
        "charm_phi1": ch1,
        "charm_phi2": ch2,
        "charm_R4_formula_reading": {
            "R4_C_box_Phi1_GeV_m2": float(dec["charm_phi12_fcnc_details"]["C_D_box_Phi1_GeV_m2"]),
            "R4_bound_used_GeV_m2": float(dec["charm_phi12_fcnc_details"]["C_4_bound_GeV_m2"]),
            "R4_ratio": r4_charm,
            "this_lane_C1_at_M_GeV_m2": ch1["C1_at_M_GeV_m2"],
            "this_lane_equiv_C1_bound_at_M_GeV_m2": ch1["C1_bound_equiv_at_M_GeV_m2"],
            "note": "R4 divides an LL box coefficient by the LR (C_4) bound (3e7 GeV)^-2 and omits V_cs^2; the measured x_12 corresponds to |C_1| < ~3e-13 GeV^-2 at M_Phi1, so R4's ratio is ~2.5 dex conservative",
        },
        "vl": {
            "m_top_plus_2sigma": m_top_2s,
            "v_from_GF": v_ew(),
            "Q_eigen_couplings": q_eig,
            "n_stable_Q_combinations": n_stable_q,
            "D_eigen_couplings_exact_degenerate": d_eig_exact_degenerate,
            "D_eigen_couplings_PQ_split": d_eig_pq_split,
            "D_note": "PQ Yukawa (only D1 is PQ-charged) splits D1/D2 at one loop by ~yPQ^2 M/(16 pi^2) >> y_mix-induced off-diagonal; both D eigenstates decay with y_mix",
            "rows_kt_plus2": len(per_row),
            "tau_D_max_kt2_s": tau_d_max,
            "tau_Qplus_max_kt2_s": tau_qp_max,
            "tau_decaying_states_max_kt2_s": tau_decaying_max,
            "tau_decaying_abs_log10_vs_R4": abs(math.log10(tau_decaying_max / r4_tau)),
            "tau_D_max_full_3sigma_box_s": tau_d_3s,
            "central_point": {
                "M_D": md_c, "M_Q": mq_c,
                "tau_D_s_full_kinematics": dw_c["tau_s"],
                "tau_D_s_heavy_limit_16pi_hbar_over_y2M": heavy_limit_d,
                "tau_D_rel_diff_vs_heavy_limit": abs(dw_c["tau_s"] / heavy_limit_d - 1.0),
                "D_width_split_W_Z_h": [dw_c["Gamma_W"], dw_c["Gamma_Z"], dw_c["Gamma_h"]],
                "tau_Qplus_s_coupling_sqrt2_ymix": max(qw_c["tau_up_s"], qw_c["tau_down_s"]),
                "tau_Q_s_if_single_coupling_ymix": max(qw_c_single["tau_up_s"], qw_c_single["tau_down_s"]),
                "R4_tau_D_s": float(dec["tau_D_s"]), "R4_tau_Q_s": float(dec["tau_Q_s"]),
                "R4_tau_max_s": r4_tau,
            },
            "stable_Q_dim6_planck_illustration": {
                "Gamma_GeV": gam_dim6, "tau_s": CONST["hbar_GeV_s"] / gam_dim6,
                "note": "unit-coefficient (Qbar gamma q)(ubar gamma u)/M_Pl_red^2, M^5/(192 pi^3 M^4): not part of R4's card; illustrates that Planck-suppressed decay would still exceed 0.1 s",
            },
            "per_row_kt2": per_row,
        },
        "vl_fcnc": fc,
        "vl_fcnc_R4": {"fcnc_ratio": float(dec["fcnc_ratio"]), "channels": dec["fcnc_channels"]},
    }
    subs_edits = [
        {"file": "results/evidence.json", "path": ["rge", "decay", "tau_max_s"], "value": tau_max},
        {"file": "results/evidence.json", "path": ["rge", "decay", "tau_D_s"], "value": tau_d_max},
        {"file": "results/evidence.json", "path": ["rge", "decay", "tau_Q_s"],
         "value": STABLE_SENTINEL_S if n_stable_q > 0 else tau_qp_max},
        {"file": "results/evidence.json", "path": ["rge", "decay", "fcnc_ratio"], "value": fc["fcnc_ratio"]},
        {"file": "results/evidence.json", "path": ["rge", "decay", "charm_phi1_fcnc_ratio"], "value": charm_ratio},
        {"file": "results/evidence.json",
         "path": ["rge", "decay", "charm_phi12_fcnc_details", "charm_phi1_fcnc_ratio"], "value": charm_ratio},
    ]
    for k, val in fc["channels"].items():
        subs_edits.append({"file": "results/evidence.json", "path": ["rge", "decay", "fcnc_channels", k], "value": val})
    return {"measurements": meas, "diagnostics": diag, "subs_edits": subs_edits}


def dump(obj) -> str:
    return json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n"


def main() -> None:
    res = compute()
    out = LANE / "results" / "parts"
    out.mkdir(parents=True, exist_ok=True)
    part = {"schema": 1, "baseline": BASELINE, "producer": PRODUCER,
            "measurements": res["measurements"], "diagnostics": res["diagnostics"]}
    subs = {"schema": 1, "baseline": BASELINE, "set": "F1", "producer": PRODUCER,
            "edits": res["subs_edits"], "rehash": []}
    (out / "b_decay.json").write_text(dump(part))
    (out / "subs_F1_decay.json").write_text(dump(subs))
    for k, v in res["measurements"].items():
        print(f"{k} = {v!r}")


if __name__ == "__main__":
    main()
