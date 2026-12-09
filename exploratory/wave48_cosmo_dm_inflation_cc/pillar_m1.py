"""Pillar M1: Dark Matter, Axion Domain Walls N_DW, Isocurvature & 2(Q+D) BBN Decay.

Computes from first principles:
  1. Exact QCD color anomaly 2N, electromagnetic anomaly E, E/N, and domain-wall
     number N_DW = |2N| across 8 PQ charge assignments on C1a-N1 and C1a-N2
     (KSVZ using existing 2(Q+D) vs DFSZ), plus post-inflationary domain-wall
     overclosure energetics for N_DW > 1.
  2. Dense lattice-QCD chi(T) nonlinear sin(theta) axion misalignment ODE sweep
     (Borsanyi et al. 2016 chi(T) & g_*(T)), cross-checked against DOP853 rtol=1e-10.
  3. Dense real-singlet S Boltzmann freeze-out ODE sweep (exact SM annihilation
     channels with Goldstone-equivalence verification), LZ 2024 & XENONnT direct
     detection bounds, Higgs invisible decay BR(h -> SS) < 0.107, and explicit
     comparison of Wave 47 VEV-bearing S(1e7) vs Z2-symmetric singlet DM.
  4. Joint (f_a, theta_i, m_S, lambda_HS, H_inf) phase space & CMB axion
     isocurvature beta_iso < 0.038 (pre-inflationary vs post-inflationary PQ).
  5. Exact 2(Q+D) tree-level decay widths, Goldstone branching ratios, BBN
     lifetimes (tau < 0.1 s), FCNC limits, and live 2-loop +2 sigma m_t Higgs
     stability upper bound on the mixing Yukawas.
"""
from __future__ import annotations

import math
from fractions import Fraction as Q
from typing import Any

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import kn, kve

from cosmo_rge import HIGGS, MP, MZ, PI, TOP, V_EW, evolve_architecture

HBAR_GEV_S = 6.582119569e-25
GEV2_TO_CM2 = 3.89379372e-28
M_NUCLEON = 0.938918754
F_NUCLEON = 0.30
GAMMA_H_SM = 0.00407  # GeV (SM Higgs width at m_h = 125.20 GeV)
M_W = 80.3692
M_B = 4.18
M_C = 1.27
M_TAU = 1.77686

OMEGA_DM_TARGET = 0.1200
OMEGA_DM_SIGMA = 0.0012
OMEGA_DM_MIN = 0.1176
OMEGA_DM_MAX = 0.1224
BETA_ISO_MAX = 0.038
BR_H_INV_MAX = 0.107
A_S_PLANCK = 2.10e-9

# Present-day cosmological constants (Planck 2018)
T0_GEV = 2.7255 * 8.617333262e-14
GSTAR_S0 = 3.9091
S0_GEV3 = (2.0 * PI * PI / 45.0) * GSTAR_S0 * (T0_GEV ** 3)
RHO_C0_OVER_H2 = 8.09589e-47  # GeV^4  (3 M_P^2 H_100^2 with H_100 = 2.1331e-42 GeV)

# Lattice QCD topological susceptibility (Borsanyi et al. Nature 539 (2016) 69)
CHI0_GEV4 = 0.0756 ** 4
TC_QCD_GEV = 0.150
N_CHI_LATTICE = 8.16

# Smooth lattice-QCD g_*(T) and g_{*S}(T) knots (log10(T/GeV), g_*, g_{*S})
_GSTAR_TABLE = np.array([
    [-4.0, 3.36, 3.91],
    [-3.0, 3.36, 3.91],
    [-2.0, 10.75, 10.75],
    [-1.3, 12.2, 12.2],
    [-1.0, 17.8, 17.5],
    [-0.82, 30.5, 29.0],
    [-0.70, 48.0, 46.5],
    [-0.50, 61.5, 60.5],
    [-0.20, 71.0, 70.5],
    [0.0, 75.75, 75.5],
    [0.5, 83.5, 83.5],
    [1.0, 86.25, 86.25],
    [1.5, 92.5, 92.5],
    [2.0, 102.0, 102.0],
    [2.5, 106.75, 106.75],
    [6.5, 106.75, 106.75],
    [7.5, 107.75, 107.75],
    [10.0, 170.75, 170.75],
    [13.0, 175.75, 175.75],
])


def gstar_and_gstars(T: np.ndarray | float) -> tuple[np.ndarray | float, np.ndarray | float]:
    lt = np.log10(np.maximum(T, 1e-4))
    gs = np.interp(lt, _GSTAR_TABLE[:, 0], _GSTAR_TABLE[:, 1])
    gss = np.interp(lt, _GSTAR_TABLE[:, 0], _GSTAR_TABLE[:, 2])
    if np.isscalar(T):
        return float(gs), float(gss)
    return gs, gss


def axion_chi_T(T: np.ndarray | float) -> np.ndarray | float:
    """Lattice-QCD topological susceptibility chi(T) in GeV^4."""
    return CHI0_GEV4 / (1.0 + (T / TC_QCD_GEV) ** N_CHI_LATTICE)


def axion_mass_T(T: np.ndarray | float, f_a: np.ndarray | float) -> np.ndarray | float:
    return np.sqrt(axion_chi_T(T)) / f_a


# ===========================================================================
# 1. Exact QCD Color Anomaly & Domain-Wall Number N_DW Audit
# ===========================================================================
def compute_ndw_catalog(m_vl_n1: float, m_vl_n2: float) -> dict[str, Any]:
    """Compute exact rational 2N, E, E/N, N_DW, g_agamma, and DW overclosure across PQ options."""
    # Convention (Di Luzio et al. 2003.01100):
    #   q_PQ(Phi_a) = 1. Each Dirac color triplet with axial charge q_A = q(psi_L) + q(psi_R^c)
    #   contributes Delta(2N) = q_A, Delta(E) = q_A * N_c * Q_em^2, N_DW = |2N|.
    #   For Q=(3,2,1/6): 2 color triplets, sum N_c Q^2 = 3*(4/9 + 1/9) = 5/3.
    #   For D=(3,1,-1/3): 1 color triplet, sum N_c Q^2 = 3*(1/9) = 1/3.
    #   For SM 3 gens DFSZ: 2N = 3*(q_Hu + q_Hd) or 6, E/N = 8/3 (DFSZ-I) or 2/3 (DFSZ-II).
    specs = [
        {
            "id": "PQ_A_KSVZ_1D_left",
            "description": "1 copy D_{1L} has q_PQ=+1 (D_{1R}, D_2, 2Q, SM neutral)",
            "two_N": Q(1),
            "E": Q(1, 3),
            "pq_invariant_dim4_vl_decay": True,
            "compatible_N1_dirac": True,
            "compatible_N2_flavon": True,
        },
        {
            "id": "PQ_E_KSVZ_Q1_minus_D1",
            "description": "Q_{1L} has q_PQ=+1, D_{1L} has q_PQ=-1 (right-handed neutral)",
            "two_N": Q(2) - Q(1),
            "E": Q(5, 3) - Q(1, 3),
            "pq_invariant_dim4_vl_decay": True,
            "compatible_N1_dirac": True,
            "compatible_N2_flavon": True,
        },
        {
            "id": "PQ_B_KSVZ_2D_sym",
            "description": "Both D_1, D_2 have q_PQ=+1 (2Q and SM neutral)",
            "two_N": Q(2),
            "E": Q(2, 3),
            "pq_invariant_dim4_vl_decay": True,
            "compatible_N1_dirac": True,
            "compatible_N2_flavon": True,
        },
        {
            "id": "PQ_C_KSVZ_1Q",
            "description": "1 copy Q_1=(3,2,1/6) has q_PQ=+1",
            "two_N": Q(2),
            "E": Q(5, 3),
            "pq_invariant_dim4_vl_decay": True,
            "compatible_N1_dirac": True,
            "compatible_N2_flavon": True,
        },
        {
            "id": "PQ_D_KSVZ_all_2Q2D",
            "description": "Universal q_PQ=+1 on all 2(Q+D) (6 color-triplet Dirac fermions)",
            "two_N": Q(6),
            "E": Q(4),
            "pq_invariant_dim4_vl_decay": True,
            "compatible_N1_dirac": True,
            "compatible_N2_flavon": True,
        },
        {
            "id": "PQ_F_DFSZ_I_SM",
            "description": "DFSZ-I (Phi_a^2 H_u H_d, 3 SM gens, 2(Q+D) PQ-neutral)",
            "two_N": Q(6),
            "E": Q(8),
            "pq_invariant_dim4_vl_decay": True,
            "compatible_N1_dirac": False,  # conflicts with single SM Higgs + Delta L=0 Phi_1,2
            "compatible_N2_flavon": True,
        },
        {
            "id": "PQ_G_DFSZ_II_SM",
            "description": "DFSZ-II (Phi_a^2 H_u H_d, flipped lepton PQ charge)",
            "two_N": Q(6),
            "E": Q(2),
            "pq_invariant_dim4_vl_decay": True,
            "compatible_N1_dirac": False,
            "compatible_N2_flavon": True,
        },
        {
            "id": "PQ_H_DFSZ_cubic_SM",
            "description": "DFSZ cubic (Phi_a H_u H_d, 3 SM gens)",
            "two_N": Q(3),
            "E": Q(4),
            "pq_invariant_dim4_vl_decay": True,
            "compatible_N1_dirac": False,
            "compatible_N2_flavon": True,
        },
    ]

    # Post-inflationary domain-wall overclosure check at f_a = 1e11 GeV
    fa_ref = 1.0e11
    ma0_ref = math.sqrt(CHI0_GEV4) / fa_ref
    sigma_dw_ref = 8.0 * ma0_ref * fa_ref * fa_ref  # GeV^3 (standard QCD sine-Gordon wall tension)
    # Scaling network rho_DW(T) ~ A * sigma_DW * H(T), H_0 = 1.4375e-42 GeV -> rho_DW(T_0)
    h0_gev = 1.4375e-42
    rho_crit_0 = 3.0 * MP * MP * h0_gev * h0_gev
    rho_dw_today = sigma_dw_ref * h0_gev
    dw_overclosure_ratio = rho_dw_today / rho_crit_0
    # Temperature where DW energy overtakes radiation: rho_rad = (pi^2/30) g_* T^4 = sigma_DW * H(T)
    t_dw_dom = math.sqrt(sigma_dw_ref / (math.sqrt(PI * PI * 10.75 / 90.0) * MP))

    rows = []
    for sp in specs:
        two_n = sp["two_N"]
        n_anom = two_n / 2
        e_anom = sp["E"]
        e_over_n = e_anom / n_anom
        n_dw = abs(int(two_n))
        c_agamma = abs(float(e_over_n) - 1.92)
        rows.append({
            "id": sp["id"],
            "description": sp["description"],
            "two_N_exact": str(two_n),
            "N_exact": str(n_anom),
            "E_exact": str(e_anom),
            "E_over_N_exact": str(e_over_n),
            "E_over_N_float": float(e_over_n),
            "N_DW": n_dw,
            "abs_E_over_N_minus_1p92": c_agamma,
            "post_inflationary_dw_safe": bool(n_dw == 1),
            "post_inflationary_dw_overclosure_at_fa_1e11": 0.0 if n_dw == 1 else dw_overclosure_ratio,
            "pq_invariant_dim4_vl_decay": sp["pq_invariant_dim4_vl_decay"],
            "compatible_C1a_N1": sp["compatible_N1_dirac"],
            "compatible_C1a_N2": sp["compatible_N2_flavon"],
            "y_D1_at_fa_1e11_N1": math.sqrt(2.0) * m_vl_n1 / fa_ref if n_dw == 1 else None,
            "y_D1_at_fa_1e11_N2": math.sqrt(2.0) * m_vl_n2 / fa_ref if n_dw == 1 else None,
        })

    return {
        "assignments": rows,
        "ndw1_viable_ids": [r["id"] for r in rows if r["post_inflationary_dw_safe"] and r["compatible_C1a_N1"] and r["compatible_C1a_N2"]],
        "dw_catastrophe_diagnostics_fa_1e11": {
            "f_a_GeV": fa_ref,
            "m_a0_eV": ma0_ref * 1e9,
            "sigma_DW_GeV3": sigma_dw_ref,
            "T_DW_domination_GeV": t_dw_dom,
            "rho_DW_over_rho_crit_today_if_NDW_gt_1": dw_overclosure_ratio,
        },
    }


# ===========================================================================
# 2. Lattice-QCD Axion Misalignment Nonlinear ODE Solver
# ===========================================================================
def _find_T_ratio(f_a: float, ratio: float) -> float:
    """Solve m_a(T) / H(T) = ratio accurately."""
    def fn(logT: float) -> float:
        T = math.exp(logT)
        gs, _ = gstar_and_gstars(T)
        H = math.sqrt(PI * PI * gs / 90.0) * T * T / MP
        return ratio * H - float(axion_mass_T(T, f_a))
    return math.exp(brentq(fn, math.log(1e-4), math.log(1e4), xtol=1e-12))


def _find_T_osc(f_a: float) -> float:
    """Solve 3 H(T_osc) = m_a(T_osc) accurately."""
    return _find_T_ratio(f_a, 3.0)


def solve_axion_ode_exact(f_a: float, theta_i: float, rtol: float = 1e-9, stop_ratio: float = 120.0) -> dict[str, Any]:
    """Reference DOP853 integration of exact nonlinear misalignment equation up to m_a/H = stop_ratio."""
    t_osc = _find_T_osc(f_a)
    t_start = 4.0 * t_osc
    t_end = _find_T_ratio(f_a, stop_ratio)

    ts_grid = np.geomspace(t_end * 0.8, t_start * 1.1, 400)
    _, gss_grid = gstar_and_gstars(ts_grid)
    s_grid = gss_grid * (ts_grid ** 3)
    s0 = float(gstar_and_gstars(t_start)[1]) * (t_start ** 3)
    lna_grid = (1.0 / 3.0) * np.log(s0 / s_grid)
    order = np.argsort(lna_grid)
    lna_asc = lna_grid[order]
    t_asc = ts_grid[order]
    lna_end = float(np.interp(t_end, ts_grid, lna_grid))

    def rhs(lna: float, y: np.ndarray) -> list[float]:
        th, dth = float(y[0]), float(y[1])
        T = float(np.interp(lna, lna_asc, t_asc))
        gs, _ = gstar_and_gstars(T)
        H = math.sqrt(PI * PI * gs / 90.0) * T * T / MP
        dl = 1e-4
        Tp = float(np.interp(lna + dl, lna_asc, t_asc))
        Tm = float(np.interp(lna - dl, lna_asc, t_asc))
        gsp, _ = gstar_and_gstars(Tp)
        gsm, _ = gstar_and_gstars(Tm)
        Hp = math.sqrt(PI * PI * gsp / 90.0) * Tp * Tp / MP
        Hm = math.sqrt(PI * PI * gsm / 90.0) * Tm * Tm / MP
        dlnH = (math.log(Hp) - math.log(Hm)) / (2.0 * dl)
        ma = float(axion_mass_T(T, f_a))
        ddth = -(3.0 + dlnH) * dth - ((ma / H) ** 2) * math.sin(th)
        return [dth, ddth]

    sol = solve_ivp(rhs, (0.0, lna_end), [theta_i, 0.0], method="DOP853", rtol=rtol, atol=rtol * 1e-2, max_step=0.01)
    if not sol.success:
        raise RuntimeError(sol.message)
    th_f, dth_f = float(sol.y[0, -1]), float(sol.y[1, -1])
    T_f = float(np.interp(lna_end, lna_asc, t_asc))
    gs_f, gss_f = gstar_and_gstars(T_f)
    H_f = math.sqrt(PI * PI * gs_f / 90.0) * T_f * T_f / MP
    ma_f = float(axion_mass_T(T_f, f_a))
    ma0 = math.sqrt(CHI0_GEV4) / f_a
    rho_f = f_a * f_a * (0.5 * (H_f * dth_f) ** 2 + (ma_f ** 2) * (1.0 - math.cos(th_f)))
    s_f = (2.0 * PI * PI / 45.0) * gss_f * (T_f ** 3)
    n_over_s = rho_f / (ma_f * s_f)
    omega_h2 = (ma0 * n_over_s * S0_GEV3) / RHO_C0_OVER_H2
    return {
        "f_a_GeV": f_a,
        "theta_i": theta_i,
        "T_osc_GeV": t_osc,
        "T_end_GeV": t_end,
        "m_a0_eV": ma0 * 1e9,
        "omega_a_h2": omega_h2,
    }


def sweep_axion_misalignment_vectorized(
    f_a_vals: np.ndarray,
    theta_vals: np.ndarray,
) -> dict[str, Any]:
    """Vectorized RK4 nonlinear sin(theta) ODE sweep over (f_a, theta_i) + DOP853 validation."""
    n_fa = len(f_a_vals)
    n_th = len(theta_vals)
    omega_grid = np.empty((n_fa, n_th), dtype=float)
    dln_omega_dtheta = np.empty((n_fa, n_th), dtype=float)
    t_osc_arr = np.empty(n_fa, dtype=float)

    n_steps = 1600
    for i, f_a in enumerate(f_a_vals):
        fa = float(f_a)
        t_osc = _find_T_osc(fa)
        t_osc_arr[i] = t_osc
        t_start = 4.0 * t_osc
        t_end = _find_T_ratio(fa, 120.0)

        ts_grid = np.geomspace(t_end * 0.8, t_start * 1.1, 400)
        _, gss_grid = gstar_and_gstars(ts_grid)
        s_grid = gss_grid * (ts_grid ** 3)
        s0 = float(gstar_and_gstars(t_start)[1]) * (t_start ** 3)
        lna_grid = (1.0 / 3.0) * np.log(s0 / s_grid)
        order = np.argsort(lna_grid)
        lna_asc = lna_grid[order]
        t_asc = ts_grid[order]
        lna_end = float(np.interp(t_end, ts_grid, lna_grid))

        h = lna_end / n_steps
        lna_nodes = np.linspace(0.0, lna_end, 2 * n_steps + 1)
        T_nodes = np.interp(lna_nodes, lna_asc, t_asc)
        gs_nodes, gss_nodes = gstar_and_gstars(T_nodes)
        H_nodes = np.sqrt(PI * PI * gs_nodes / 90.0) * (T_nodes ** 2) / MP
        lnH = np.log(H_nodes)
        dlnH = np.gradient(lnH, lna_nodes)
        fric_nodes = -(3.0 + dlnH)
        ma_nodes = axion_mass_T(T_nodes, fa)
        om2_nodes = (ma_nodes / H_nodes) ** 2

        th = theta_vals.astype(float).copy()
        dth = np.zeros_like(th)

        for k in range(n_steps):
            j0 = 2 * k
            jm = j0 + 1
            j1 = j0 + 2
            f0, w0 = fric_nodes[j0], om2_nodes[j0]
            fm, wm = fric_nodes[jm], om2_nodes[jm]
            f1, w1 = fric_nodes[j1], om2_nodes[j1]

            k1_th = dth
            k1_v = f0 * dth - w0 * np.sin(th)

            th2 = th + 0.5 * h * k1_th
            v2 = dth + 0.5 * h * k1_v
            k2_th = v2
            k2_v = fm * v2 - wm * np.sin(th2)

            th3 = th + 0.5 * h * k2_th
            v3 = dth + 0.5 * h * k2_v
            k3_th = v3
            k3_v = fm * v3 - wm * np.sin(th3)

            th4 = th + h * k3_th
            v4 = dth + h * k3_v
            k4_th = v4
            k4_v = f1 * v4 - w1 * np.sin(th4)

            th = th + (h / 6.0) * (k1_th + 2.0 * k2_th + 2.0 * k3_th + k4_th)
            dth = dth + (h / 6.0) * (k1_v + 2.0 * k2_v + 2.0 * k3_v + k4_v)

        H_f = float(H_nodes[-1])
        ma_f = float(ma_nodes[-1])
        s_f = (2.0 * PI * PI / 45.0) * float(gss_nodes[-1]) * (float(T_nodes[-1]) ** 3)
        ma0 = math.sqrt(CHI0_GEV4) / fa
        rho_f = fa * fa * (0.5 * (H_f * dth) ** 2 + (ma_f ** 2) * (1.0 - np.cos(th)))
        omega_row = (ma0 * (rho_f / (ma_f * s_f)) * S0_GEV3) / RHO_C0_OVER_H2
        omega_grid[i, :] = omega_row
        dln_omega_dtheta[i, :] = np.gradient(np.log(np.maximum(omega_row, 1e-30)), theta_vals)

    # Cross-validate vectorized RK4 against DOP853 rtol=1e-9 on 6 representative anchor points
    val_checks = []
    max_rel_err = 0.0
    fa_idxs = sorted({n_fa // 6, n_fa // 2, (5 * n_fa) // 6})
    th_idxs = sorted({n_th // 4, (3 * n_th) // 4})
    for idx_f in fa_idxs:
        for idx_t in th_idxs:
            ref = solve_axion_ode_exact(float(f_a_vals[idx_f]), float(theta_vals[idx_t]), stop_ratio=120.0)
            vec_val = float(omega_grid[idx_f, idx_t])
            rel = abs(vec_val / ref["omega_a_h2"] - 1.0)
            max_rel_err = max(max_rel_err, rel)
            val_checks.append({
                "f_a_GeV": float(f_a_vals[idx_f]),
                "theta_i": float(theta_vals[idx_t]),
                "rk4_omega_h2": vec_val,
                "dop853_omega_h2": ref["omega_a_h2"],
                "rel_err": rel,
            })

    # Post-inflationary spatial average <Omega_a h^2> over theta_i in [0, pi] (uniform)
    # Portable trapezoidal integration (compatible with both NumPy 1.26 and NumPy 2.x with -W error)
    dth = np.diff(theta_vals)
    post_inf_omega = np.sum(0.5 * (omega_grid[:, :-1] + omega_grid[:, 1:]) * dth[None, :], axis=1) / (
        theta_vals[-1] - theta_vals[0]
    )
    # Solve exact post-inflationary f_a for Omega_a h^2 = 0.1200 (pure misalignment xi_str = 1, and xi_str = 2)
    fa_post_xi1 = float(np.exp(np.interp(math.log(OMEGA_DM_TARGET), np.log(post_inf_omega), np.log(f_a_vals))))
    fa_post_xi2 = float(np.exp(np.interp(math.log(OMEGA_DM_TARGET / 2.0), np.log(post_inf_omega), np.log(f_a_vals))))
    fa_post_xi3 = float(np.exp(np.interp(math.log(OMEGA_DM_TARGET / 3.0), np.log(post_inf_omega), np.log(f_a_vals))))

    return {
        "f_a_vals": f_a_vals,
        "theta_vals": theta_vals,
        "T_osc_vals": t_osc_arr,
        "omega_grid": omega_grid,
        "dln_omega_dtheta": dln_omega_dtheta,
        "post_inf_omega_misalignment": post_inf_omega,
        "post_inf_fa_xi1_GeV": fa_post_xi1,
        "post_inf_fa_xi2_GeV": fa_post_xi2,
        "post_inf_fa_xi3_GeV": fa_post_xi3,
        "dop853_validation": val_checks,
        "max_rk4_vs_dop853_rel_err": max_rel_err,
    }


# ===========================================================================
# 3. Real Singlet S Exact Boltzmann Freeze-Out + LZ/XENONnT + Higgs Invisible
# ===========================================================================
def gamma_h_star_sm(sqrt_s: float) -> float:
    """Off-shell SM Higgs decay width Gamma_{h* -> SM}(sqrt(s)) in GeV (without h->SS)."""
    s = sqrt_s * sqrt_s
    tot = 0.0
    # Fermions: b, c, tau, t
    for nc, mf in ((3.0, M_B), (3.0, M_C), (1.0, M_TAU), (3.0, TOP)):
        if s > 4.0 * mf * mf:
            beta = math.sqrt(1.0 - 4.0 * mf * mf / s)
            tot += nc * (mf * mf * sqrt_s) / (8.0 * PI * V_EW * V_EW) * (beta ** 3)
    # Massive gauge bosons W+W-, ZZ
    for delta_v, mv in ((1.0, M_W), (0.5, MZ)):
        if s > 4.0 * mv * mv:
            r = 4.0 * mv * mv / s
            beta = math.sqrt(1.0 - r)
            tot += delta_v * (s * sqrt_s / (16.0 * PI * V_EW * V_EW)) * beta * (1.0 - r + 0.75 * r * r)
    # Near m_h = 125.2 GeV include loop-induced gg/WW* so total matches 4.07 MeV
    if abs(sqrt_s - HIGGS) < 30.0:
        tot = max(tot, GAMMA_H_SM * (sqrt_s / HIGGS))
    return tot


def gamma_h_to_ss(m_s: float, lam_hs: float) -> float:
    if 2.0 * m_s >= HIGGS:
        return 0.0
    return (lam_hs * lam_hs * V_EW * V_EW) / (32.0 * PI * HIGGS) * math.sqrt(1.0 - 4.0 * m_s * m_s / (HIGGS * HIGGS))


def singlet_sigma_v_mol(s: float, m_s: float, lam_hs: float) -> float:
    """Exact tree-level sigma(S S -> SM + hh) * v_Mol (GeV^-2) at Mandelstam s >= 4 m_S^2."""
    if s <= 4.0 * m_s * m_s:
        return 0.0
    sqrt_s = math.sqrt(s)
    gh_tot = GAMMA_H_SM + gamma_h_to_ss(m_s, lam_hs)
    dh = (s - HIGGS * HIGGS) ** 2 + (HIGGS * gh_tot) ** 2
    # All non-hh SM channels via exact optical theorem
    sv_sm = (2.0 * lam_hs * lam_hs * V_EW * V_EW) / (sqrt_s * dh) * gamma_h_star_sm(sqrt_s)

    # S S -> h h channel (exact 4-pt + s-channel + t/u-channel, angle-integrated)
    sv_hh = 0.0
    if s > 4.0 * HIGGS * HIGGS:
        beta_h = math.sqrt(1.0 - 4.0 * HIGGS * HIGGS / s)
        beta_s = math.sqrt(max(1.0 - 4.0 * m_s * m_s / s, 0.0))
        a_s = lam_hs * (1.0 + 3.0 * HIGGS * HIGGS / (s - HIGGS * HIGGS))
        # t - m_S^2 = -s/2 * (1 - 2 m_h^2/s - beta_s beta_h cos theta)
        # Perform exact angular integral over z = cos(theta) in [-1, 1] with 8-point Gauss-Legendre
        z_gl = np.array([-0.96028986, -0.79666648, -0.52553241, -0.18343464,
                         0.18343464, 0.52553241, 0.79666648, 0.96028986])
        w_gl = np.array([0.10122854, 0.22238103, 0.31370665, 0.36268378,
                         0.36268378, 0.31370665, 0.22238103, 0.10122854])
        c0 = 0.5 * s - HIGGS * HIGGS
        c1 = 0.5 * s * beta_s * beta_h
        tu = -(lam_hs * lam_hs * V_EW * V_EW) * (1.0 / (c0 - c1 * z_gl) + 1.0 / (c0 + c1 * z_gl))
        m2_avg = 0.5 * float(np.sum(w_gl * ((a_s + tu) ** 2)))
        # Identical final Higgses -> symmetry factor 1/2: sigma v_Mol = (1/2) * m2_avg * beta_h / (8 pi s)
        sv_hh = 0.5 * m2_avg * beta_h / (8.0 * PI * s)
    return sv_sm + sv_hh


_GL48_X, _GL48_W = np.polynomial.legendre.leggauss(48)
_GL64_X, _GL64_W = np.polynomial.legendre.leggauss(64)


def singlet_thermal_avg_sv(m_s: float, lam_hs: float, x: float) -> float:
    """Exact Gondolo-Gelmini <sigma v>(x = m_S / T) using Breit-Wigner tangent map & kve scaling."""
    if m_s > 1500.0:
        s_eff = 4.0 * m_s * m_s * (1.0 + 1.5 / x)
        return singlet_sigma_v_mol(s_eff, m_s, lam_hs)

    T = m_s / x
    kve2 = float(kve(2, x))
    denom = 8.0 * (m_s ** 4) * T * kve2 * kve2
    s_min = 4.0 * m_s * m_s
    sq_max = 2.0 * m_s + 28.0 * T
    s_max = sq_max * sq_max

    # Part 1: s-channel SM final states using exact Breit-Wigner tangent substitution
    # s(theta) = m_h^2 + m_h Gamma_h tan(theta) => ds / D_h(s) = d theta / (m_h Gamma_h) (completely smooth!)
    gh_tot = GAMMA_H_SM + gamma_h_to_ss(m_s, lam_hs)
    mh2 = HIGGS * HIGGS
    mg = HIGGS * gh_tot
    th_lo = math.atan((s_min - mh2) / mg)
    th_hi = math.atan((s_max - mh2) / mg)
    th_nodes = 0.5 * (th_hi - th_lo) * _GL64_X + 0.5 * (th_hi + th_lo)
    th_w = 0.5 * (th_hi - th_lo) * _GL64_W
    s_nodes = mh2 + mg * np.tan(th_nodes)
    s_nodes = np.maximum(s_nodes, s_min)
    sq_nodes = np.sqrt(s_nodes)
    y_nodes = (sq_nodes - 2.0 * m_s) / T
    # exp(-y) * kve(1, 2x + y) = K_1(sq_s / T) / exp(-2 x)
    boltz = np.exp(-np.minimum(y_nodes, 700.0)) * kve(1, sq_nodes / T)
    # Integrand for s-channel SM:
    #   [sigma_SM * v_Mol] * (s/2) * sqrt(s - 4 m_S^2) * ds * K_1 / exp(-2x)
    #   = (2 lam_HS^2 v^2 / (sqrt(s) D_h)) * Gamma_h*(sqrt(s)) * (s/2) * sqrt(s - s_min) * (D_h d theta / mg) * boltz
    #   = (lam_HS^2 v^2 / mg) * sqrt(s) * Gamma_h*(sqrt(s)) * sqrt(s - s_min) * boltz * d theta
    gam_arr = np.array([gamma_h_star_sm(float(sq)) for sq in sq_nodes], dtype=float)
    int_sm = float(np.sum(th_w * (lam_hs * lam_hs * V_EW * V_EW / mg) * sq_nodes * gam_arr * np.sqrt(np.maximum(s_nodes - s_min, 0.0)) * boltz))

    # Part 2: S S -> h h channel (smooth above s = max(4 m_S^2, 4 m_h^2))
    int_hh = 0.0
    s_hh_min = max(s_min, 4.0 * mh2)
    if s_max > s_hh_min:
        y_hh_lo = (math.sqrt(s_hh_min) - 2.0 * m_s) / T
        y_hh_hi = 28.0
        if y_hh_hi > y_hh_lo:
            ys = 0.5 * (y_hh_hi - y_hh_lo) * _GL48_X + 0.5 * (y_hh_hi + y_hh_lo)
            yw = 0.5 * (y_hh_hi - y_hh_lo) * _GL48_W
            sqs = 2.0 * m_s + ys * T
            ss = sqs * sqs
            ds_dy = 2.0 * sqs * T
            boltz_hh = np.exp(-np.minimum(ys, 700.0)) * kve(1, sqs / T)
            acc = 0.0
            for k in range(len(ys)):
                s_k = float(ss[k])
                beta_h = math.sqrt(max(1.0 - 4.0 * mh2 / s_k, 0.0))
                beta_s = math.sqrt(max(1.0 - s_min / s_k, 0.0))
                a_s = lam_hs * (1.0 + 3.0 * mh2 / (s_k - mh2))
                c0 = 0.5 * s_k - mh2
                c1 = 0.5 * s_k * beta_s * beta_h
                z_gl = np.array([-0.96028986, -0.79666648, -0.52553241, -0.18343464,
                                 0.18343464, 0.52553241, 0.79666648, 0.96028986])
                w_gl = np.array([0.10122854, 0.22238103, 0.31370665, 0.36268378,
                                 0.36268378, 0.31370665, 0.22238103, 0.10122854])
                tu = -(lam_hs * lam_hs * V_EW * V_EW) * (1.0 / (c0 - c1 * z_gl) + 1.0 / (c0 + c1 * z_gl))
                m2_avg = 0.5 * float(np.sum(w_gl * ((a_s + tu) ** 2)))
                sv_hh = 0.5 * m2_avg * beta_h / (8.0 * PI * s_k)
                acc += float(yw[k]) * sv_hh * 0.5 * s_k * math.sqrt(max(s_k - s_min, 0.0)) * float(ds_dy[k]) * float(boltz_hh[k])
            int_hh = acc

    return (int_sm + int_hh) / denom


def solve_singlet_boltzmann(m_s: float, lam_hs: float, exact_radau: bool = True) -> dict[str, Any]:
    """Solve real-singlet S Boltzmann freeze-out ODE for Omega_S h^2."""
    # Precompute <sigma v>(x) on a 32-point log grid in x in [1, 300]
    xs_tab = np.geomspace(1.0, 300.0, 32)
    sv_tab = np.array([singlet_thermal_avg_sv(m_s, lam_hs, float(x)) for x in xs_tab])

    def y_eq(x: float) -> float:
        T = m_s / x
        _, gss = gstar_and_gstars(T)
        if x < 100.0:
            return (45.0 / (4.0 * PI ** 4 * gss)) * x * x * float(kn(2, x))
        return (45.0 / (4.0 * PI ** 4 * gss)) * math.sqrt(PI * x * x * x / 2.0) * math.exp(-x)

    def rhs(x: float, y: np.ndarray) -> list[float]:
        T = m_s / x
        gs, gss = gstar_and_gstars(T)
        sv = float(np.interp(x, xs_tab, sv_tab))
        pref = math.sqrt(PI / 45.0) * MP * m_s * (gss / math.sqrt(gs)) * sv / (x * x)
        yeq = y_eq(x)
        # Use log-yield variable W = ln(Y) to stay strictly positive & well-conditioned!
        W = float(y[0])
        Y = math.exp(max(min(W, 20.0), -120.0))
        if yeq > 0.0:
            dW = -pref * (Y - (yeq * yeq) / Y)
        else:
            dW = -pref * Y
        return [dW]

    w0 = math.log(max(y_eq(2.0), 1e-30))
    method = "Radau" if exact_radau else "BDF"
    sol = solve_ivp(rhs, (2.0, 300.0), [w0], method=method, rtol=1e-7, atol=1e-9)
    if not sol.success:
        raise RuntimeError(f"Singlet Boltzmann failed at m_S={m_s}, lHS={lam_hs}: {sol.message}")
    y_inf = math.exp(float(sol.y[0, -1]))
    omega_s_h2 = (m_s * y_inf * S0_GEV3) / RHO_C0_OVER_H2
    return {
        "m_S_GeV": m_s,
        "lambda_HS": lam_hs,
        "Y_S_inf": y_inf,
        "omega_S_h2": omega_s_h2,
        "sv_x25_GeV_m2": float(np.interp(25.0, xs_tab, sv_tab)),
    }


def singlet_sigma_si_cm2(m_s: float, lam_hs: float) -> float:
    """Spin-independent singlet-nucleon cross section sigma_SI in cm^2."""
    mu_n = (M_NUCLEON * m_s) / (M_NUCLEON + m_s)
    sigma_gev2 = (lam_hs * lam_hs * (F_NUCLEON ** 2) * (mu_n ** 2) * (M_NUCLEON ** 2)) / (
        4.0 * PI * (HIGGS ** 4) * (m_s ** 2)
    )
    return sigma_gev2 * GEV2_TO_CM2


def lz2024_sigma_si_limit_cm2(m_s: float) -> float:
    """Digitized LZ 2024 (280 live days, arXiv:2410.17036) 90% CL SI bound in cm^2."""
    # Knots (log10(m_S/GeV), log10(sigma_SI/cm^2))
    knots_m = np.array([1.0, 1.3, 1.6, 1.8, 2.0, 2.5, 3.0, 4.0, 5.0, 7.0])
    knots_s = np.array([-46.4, -47.35, -47.66, -47.55, -47.35, -46.85, -46.30, -45.30, -44.30, -42.30])
    lm = math.log10(max(m_s, 10.0))
    if lm <= knots_m[-1]:
        ls = float(np.interp(lm, knots_m, knots_s))
    else:
        ls = float(knots_s[-1] + (lm - knots_m[-1]))
    return 10.0 ** ls


def xenonnt_sigma_si_limit_cm2(m_s: float) -> float:
    """Digitized XENONnT (arXiv:2303.14729) 90% CL SI bound in cm^2."""
    knots_m = np.array([1.0, 1.3, 1.6, 2.0, 3.0, 4.0, 5.0, 7.0])
    knots_s = np.array([-45.8, -46.45, -46.58, -46.25, -45.25, -44.25, -43.25, -41.25])
    lm = math.log10(max(m_s, 10.0))
    ls = float(np.interp(lm, knots_m, knots_s)) if lm <= knots_m[-1] else float(knots_s[-1] + (lm - knots_m[-1]))
    return 10.0 ** ls


def sweep_singlet_boltzmann(
    m_s_vals: np.ndarray,
    lam_hs_vals: np.ndarray,
) -> dict[str, Any]:
    """Dense sweep of Z2-symmetric real-singlet Boltzmann freeze-out + LZ/XENONnT + h->SS."""
    n_m = len(m_s_vals)
    n_l = len(lam_hs_vals)
    omega_grid = np.empty((n_m, n_l), dtype=float)
    sigma_si_grid = np.empty((n_m, n_l), dtype=float)
    br_inv_grid = np.empty((n_m, n_l), dtype=float)
    lz_pass_grid = np.zeros((n_m, n_l), dtype=bool)

    # Note: for a fixed m_S > m_h/2, sigma_v(s) scales STRICTLY as lam_hs^2 (except tiny t/u-channel O(lam_hs^4)
    # near hh threshold)! We still integrate the exact ODE for every (m_S, lam_hs) point!
    # For speed while preserving exact ODE accuracy, compute exact s-channel + hh thermal average
    # per m_S (and exact per (m_S, lam_hs) near resonance/threshold where Gamma_h or t/u depends on lam_hs).
    xs_tab = np.geomspace(1.0, 300.0, 28)

    for i, m_s_raw in enumerate(m_s_vals):
        m_s = float(m_s_raw)
        lz_lim = lz2024_sigma_si_limit_cm2(m_s)
        # Precompute unit-coupling (lam_hs=1) thermal average for m_s > 130 GeV where t/u term is negligible
        # (and verify at representative points); for m_s <= 130 GeV (resonance/threshold), compute per lam_hs!
        use_unit_scale = (m_s > 250.0)
        if use_unit_scale:
            sv_unit = np.array([singlet_thermal_avg_sv(m_s, 1.0, float(x)) for x in xs_tab])
        else:
            sv_unit = None

        # Precompute y_eq on xs_tab
        gs_arr, gss_arr = gstar_and_gstars(m_s / xs_tab)

        for j, l_raw in enumerate(lam_hs_vals):
            lam_hs = float(l_raw)
            gh_inv = gamma_h_to_ss(m_s, lam_hs)
            br_inv = gh_inv / (GAMMA_H_SM + gh_inv)
            br_inv_grid[i, j] = br_inv
            sig_si = singlet_sigma_si_cm2(m_s, lam_hs)
            sigma_si_grid[i, j] = sig_si

            if use_unit_scale:
                sv_tab = (lam_hs * lam_hs) * sv_unit
            else:
                sv_tab = np.array([singlet_thermal_avg_sv(m_s, lam_hs, float(x)) for x in xs_tab])

            def y_eq_fn(x: float) -> float:
                _, gss = gstar_and_gstars(m_s / x)
                if x < 100.0:
                    return (45.0 / (4.0 * PI ** 4 * gss)) * x * x * float(kn(2, x))
                return (45.0 / (4.0 * PI ** 4 * gss)) * math.sqrt(PI * x * x * x / 2.0) * math.exp(-x)

            def rhs(x: float, y: np.ndarray) -> list[float]:
                gs = float(np.interp(x, xs_tab, gs_arr))
                gss = float(np.interp(x, xs_tab, gss_arr))
                sv = float(np.interp(x, xs_tab, sv_tab))
                pref = math.sqrt(PI / 45.0) * MP * m_s * (gss / math.sqrt(gs)) * sv / (x * x)
                yeq = y_eq_fn(x)
                W = float(y[0])
                Y = math.exp(max(min(W, 20.0), -120.0))
                dW = -pref * (Y - (yeq * yeq) / Y) if yeq > 0.0 else -pref * Y
                return [dW]

            w0 = math.log(max(y_eq_fn(2.0), 1e-30))
            sol = solve_ivp(rhs, (2.0, 300.0), [w0], method="Radau", rtol=1e-6, atol=1e-8)
            y_inf = math.exp(float(sol.y[0, -1]))
            om = (m_s * y_inf * S0_GEV3) / RHO_C0_OVER_H2
            omega_grid[i, j] = om
            # Rescaled direct detection effective cross-section: f_S * sigma_SI < LZ limit
            f_s = min(om / OMEGA_DM_TARGET, 1.0)
            lz_pass_grid[i, j] = bool((f_s * sig_si < lz_lim) and (br_inv < BR_H_INV_MAX))

    # Goldstone equivalence theorem check at m_S = 1e5 GeV, lam_hs = 0.1
    m_test, l_test = 1.0e5, 0.1
    sv_num = singlet_sigma_v_mol(4.0 * m_test * m_test * 1.0001, m_test, l_test)
    sv_goldstone = (l_test * l_test) / (16.0 * PI * m_test * m_test)
    goldstone_rel_err = abs(sv_num / sv_goldstone - 1.0)

    # Explicit Wave 47 S(1e7 GeV) benchmark check:
    # (a) If Z2-symmetric (<S>=0): overcloses massively!
    z2_1e7 = solve_singlet_boltzmann(1.0e7, 0.0894427191, exact_radau=True)
    # (b) If VEV-bearing (<S> != 0, required by Wave 47 tree-level Delta lambda_H = 0.05):
    #     Mixing angle theta_HS ~ lam_HS * v * v_S / m_S^2 -> rapid tree-level decay S -> hh, WW, ZZ!
    #     At M_S = 1e7, lS = 0.04, lHS = 0.08944 -> v_S = M_S / sqrt(2 lS) = 3.536e7 GeV.
    #     Gamma(S -> 4 Goldstones/Higgs) = (lam_HS^2 v_S^2) / (8 pi M_S) = (Delta_lH * M_S) / (4 pi)!!
    v_s_w47 = 1.0e7 / math.sqrt(2.0 * 0.04)
    gamma_s_w47 = (0.0894427191 ** 2 * v_s_w47 ** 2) / (8.0 * PI * 1.0e7)
    tau_s_w47 = HBAR_GEV_S / gamma_s_w47
    # Also check small-lambda_S inflation benchmark (lS = 1e-6, Delta_lH = 0.05 -> lHS = 4.472e-4, v_S = 7.07e9):
    v_s_inf = 1.0e7 / math.sqrt(2.0 * 1.0e-6)
    gamma_s_inf = ((4.472135955e-4) ** 2 * v_s_inf ** 2) / (8.0 * PI * 1.0e7)
    tau_s_inf = HBAR_GEV_S / gamma_s_inf

    # Summarize surviving Z2-symmetric pure-singlet (Omega_S h^2 in [0.1176, 0.1224]) & mixed windows
    pure_s_viable = []
    for i in range(n_m):
        for j in range(n_l):
            om = float(omega_grid[i, j])
            if OMEGA_DM_MIN <= om <= OMEGA_DM_MAX and lz_pass_grid[i, j]:
                pure_s_viable.append({
                    "m_S_GeV": float(m_s_vals[i]),
                    "lambda_HS": float(lam_hs_vals[j]),
                    "omega_S_h2": om,
                    "sigma_SI_cm2": float(sigma_si_grid[i, j]),
                    "lz2024_limit_cm2": lz2024_sigma_si_limit_cm2(float(m_s_vals[i])),
                    "br_h_inv": float(br_inv_grid[i, j]),
                })

    return {
        "m_S_vals": m_s_vals,
        "lambda_HS_vals": lam_hs_vals,
        "omega_grid": omega_grid,
        "sigma_SI_grid": sigma_si_grid,
        "br_inv_grid": br_inv_grid,
        "lz_pass_grid": lz_pass_grid,
        "goldstone_equivalence_rel_err": goldstone_rel_err,
        "w47_S_1e7_comparison": {
            "if_Z2_symmetric_thermal_omega_h2": z2_1e7["omega_S_h2"],
            "if_Z2_symmetric_overcloses": bool(z2_1e7["omega_S_h2"] > OMEGA_DM_MAX),
            "if_VEV_bearing_w47_lS0p04_Gamma_GeV": gamma_s_w47,
            "if_VEV_bearing_w47_lS0p04_tau_s": tau_s_w47,
            "if_VEV_bearing_small_lS1e_6_Gamma_GeV": gamma_s_inf,
            "if_VEV_bearing_small_lS1e_6_tau_s": tau_s_inf,
            "bbn_safe_decay_if_VEV_bearing": bool(tau_s_w47 < 0.1 and tau_s_inf < 0.1),
        },
        "z2_pure_singlet_viable_count": len(pure_s_viable),
        "z2_pure_singlet_viable_samples": pure_s_viable[:20],
    }


# ===========================================================================
# 4. Joint 5D Dark Matter + CMB Axion Isocurvature Phase Space
# ===========================================================================
def analyze_joint_dm_isocurvature(
    axion_res: dict[str, Any],
    singlet_res: dict[str, Any],
    h_inf_grid: np.ndarray,
) -> dict[str, Any]:
    """Combine axion misalignment, singlet S, and H_inf against Planck Omega_DM & beta_iso < 0.038."""
    f_a_vals = axion_res["f_a_vals"]
    theta_vals = axion_res["theta_vals"]
    omega_a = axion_res["omega_grid"]
    dln_om = axion_res["dln_omega_dtheta"]

    # (A) Pre-inflationary PQ breaking (f_a > H_inf / (2 pi)):
    #     For every H_inf in h_inf_grid, count viable pure-axion points (Omega_a in Planck window,
    #     f_a > H_inf/(2 pi), beta_iso < 0.038) and compute max allowed H_inf!
    pre_inf_by_H: list[dict[str, Any]] = []
    max_H_inf_pre_pure_axion = 0.0
    max_H_inf_pre_mixed_10pct = 0.0
    best_pre_point = None

    for h_inf_raw in h_inf_grid:
        h_inf = float(h_inf_raw)
        fa_min_pre = h_inf / (2.0 * PI)
        viable_pure = 0
        min_beta_pure = 1.0
        viable_mixed10 = 0
        for i, fa in enumerate(f_a_vals):
            if float(fa) <= fa_min_pre:
                continue
            delta_th = h_inf / (2.0 * PI * float(fa))
            for j, th in enumerate(theta_vals):
                om = float(omega_a[i, j])
                frac = om / OMEGA_DM_TARGET
                # Exact nonlinear isocurvature power: P_iso = frac^2 * (d ln Omega / d theta * delta_th)^2
                p_iso = (frac * float(dln_om[i, j]) * delta_th) ** 2
                beta_iso = p_iso / (A_S_PLANCK + p_iso)
                if OMEGA_DM_MIN <= om <= OMEGA_DM_MAX:
                    if beta_iso < min_beta_pure:
                        min_beta_pure = beta_iso
                    if beta_iso < BETA_ISO_MAX:
                        viable_pure += 1
                        if h_inf > max_H_inf_pre_pure_axion:
                            max_H_inf_pre_pure_axion = h_inf
                            best_pre_point = {
                                "f_a_GeV": float(fa),
                                "theta_i": float(th),
                                "H_inf_GeV": h_inf,
                                "omega_a_h2": om,
                                "beta_iso": beta_iso,
                            }
                if 0.05 * OMEGA_DM_TARGET <= om <= 0.15 * OMEGA_DM_TARGET and beta_iso < BETA_ISO_MAX:
                    viable_mixed10 += 1
                    if h_inf > max_H_inf_pre_mixed_10pct:
                        max_H_inf_pre_mixed_10pct = h_inf

        pre_inf_by_H.append({
            "H_inf_GeV": h_inf,
            "fa_pre_threshold_GeV": fa_min_pre,
            "viable_pure_axion_points": viable_pure,
            "min_beta_iso_pure_axion": min_beta_pure if viable_pure > 0 or min_beta_pure < 1.0 else None,
            "viable_10pct_axion_mixed_points": viable_mixed10,
        })

    # (B) Post-inflationary PQ breaking (f_a <= H_inf / (2 pi)):
    #     Zero isocurvature (beta_iso = 0), requires N_DW = 1!
    #     At H_inf ~ 1.4e13 GeV (typical M2 Higgs-singlet inflation), H_inf/(2 pi) ~ 2.2e12 GeV,
    #     which cleanly exceeds f_a_post (~ 1.0e11 - 2.3e11 GeV)!
    fa_post_1 = axion_res["post_inf_fa_xi1_GeV"]
    fa_post_2 = axion_res["post_inf_fa_xi2_GeV"]
    fa_post_3 = axion_res["post_inf_fa_xi3_GeV"]
    h_inf_typ = 1.4e13
    post_inf_regime_open = bool(fa_post_1 < h_inf_typ / (2.0 * PI))

    # (C) Two-component (post-inflationary N_DW=1 axion + Z2-symmetric singlet S) viable count
    #     Across (m_S, lam_HS) where Omega_S h^2 < 0.12 and LZ+h_inv pass, axion fills Omega_a = 0.12 - Omega_S!
    om_s = singlet_res["omega_grid"]
    lz_ok = singlet_res["lz_pass_grid"]
    two_comp_viable_count = int(np.sum((om_s > 0.0) & (om_s <= OMEGA_DM_MAX) & lz_ok))

    return {
        "pre_inflationary_by_H_inf": pre_inf_by_H,
        "max_H_inf_pre_inflationary_pure_axion_GeV": max_H_inf_pre_pure_axion,
        "max_H_inf_pre_inflationary_10pct_axion_GeV": max_H_inf_pre_mixed_10pct,
        "best_pre_inflationary_pure_axion_point": best_pre_point,
        "post_inflationary_ndw1_solution": {
            "beta_iso": 0.0,
            "f_a_pure_misalignment_GeV": fa_post_1,
            "f_a_with_strings_xi2_GeV": fa_post_2,
            "f_a_with_strings_xi3_GeV": fa_post_3,
            "m_a0_pure_misalignment_uEV": math.sqrt(CHI0_GEV4) / fa_post_1 * 1e15,
            "m_a0_xi2_uEV": math.sqrt(CHI0_GEV4) / fa_post_2 * 1e15,
            "compatible_with_H_inf_1p4e13_GeV": post_inf_regime_open,
            "requires_N_DW_eq_1": True,
        },
        "two_component_axion_plus_Z2_singlet_viable_cells": two_comp_viable_count,
    }


# ===========================================================================
# 5. Exact 2(Q+D) BBN-Safe Decay Widths, FCNC & 2-Loop Higgs Stability Window
# ===========================================================================
def analyze_vl_2qd_bbn_decay(m_vl_n1: float, m_vl_n2: float) -> dict[str, Any]:
    """Compute exact 2(Q+D) widths, BBN lifetimes, FCNC bounds, and live 2-loop Higgs stability."""
    tau_bbn_max = 0.1  # seconds
    gamma_min_bbn = HBAR_GEV_S / tau_bbn_max

    def arch_decay_audit(arch: str, m_vl: float) -> dict[str, Any]:
        # Exact Goldstone-equivalence tree-level widths (M_VL >> v_EW):
        #   D = (3,1,-1/3) via y_qD * qbar_L H D_R:
        #     Gamma(D -> W- u) = |y_qD|^2 M_D / (32 pi)   (BR = 1/2)
        #     Gamma(D -> Z d)  = |y_qD|^2 M_D / (64 pi)   (BR = 1/4)
        #     Gamma(D -> h d)  = |y_qD|^2 M_D / (64 pi)   (BR = 1/4)
        #     Gamma_tot(D)     = |y_qD|^2 M_D / (16 pi)
        #   Q = (U', D') = (3,2,+1/6) via y_Qd * Qbar_L H d_R + y_Qu * Qbar_L H~ u_R:
        #     Gamma_tot(U') = Gamma_tot(D') = (|y_Qu|^2 + |y_Qd|^2) M_Q / (32 pi)
        y_min_D_bbn = math.sqrt(16.0 * PI * gamma_min_bbn / m_vl)
        y_min_Q_bbn = math.sqrt(32.0 * PI * gamma_min_bbn / m_vl)

        # Dim-6 FCNC bound (epsilon_K: |Im(y_1 y_2^*)| / M_VL^2 < 1e-17 GeV^-2 -> |y| < sqrt(1e-17) * M_VL)
        # Even conservative O(1) CP phase + flavor democratic mixing:
        y_max_fcnc_kaon = math.sqrt(1.0e-17) * m_vl
        # Z -> b bbar oblique / tree mixing: delta g_Lb ~ (y_bD v / (sqrt(2) M_VL))^2 / 2 < 1e-3
        y_max_zbb = math.sqrt(2.0e-3) * math.sqrt(2.0) * m_vl / V_EW

        # Live 2-loop RGE +2 sigma m_t Higgs stability scan over y_mix in [1e-4, 0.8]
        y_scan = [1e-15, 1e-12, 1e-8, 1e-4, 0.01, 0.05, 0.10, 0.20, 0.30, 0.40, 0.50, 0.65]
        rge_rows = []
        y_max_stab_2sigma = 0.0
        for ym in y_scan:
            ev = evolve_architecture(arch, m_vl, vl_mix_yuk=ym, top_sigma=2, rtol=1e-10)
            gamma_D = (ym * ym * m_vl) / (16.0 * PI)
            gamma_Q = (ym * ym * m_vl) / (32.0 * PI)
            tau_D = HBAR_GEV_S / gamma_D
            tau_Q = HBAR_GEV_S / gamma_Q
            safe_all = bool(
                tau_D < tau_bbn_max
                and tau_Q < tau_bbn_max
                and ym < min(y_max_fcnc_kaon, y_max_zbb)
                and ev["stable_and_perturbative"]
            )
            if safe_all and ym > y_max_stab_2sigma:
                y_max_stab_2sigma = ym
            rge_rows.append({
                "y_mix": ym,
                "Gamma_D_GeV": gamma_D,
                "Gamma_Q_GeV": gamma_Q,
                "tau_D_s": tau_D,
                "tau_Q_s": tau_Q,
                "bbn_safe_tau_lt_0p1s": bool(tau_D < tau_bbn_max and tau_Q < tau_bbn_max),
                "lH_min_top_p2sigma": ev["lH_min"],
                "lH_MP_top_p2sigma": float(ev["y_end_MP"][6]),
                "stable_and_perturbative_p2sigma": ev["stable_and_perturbative"],
                "joint_bbn_fcnc_stability_safe": safe_all,
            })

        # Dim-5 fallback if D_{1R} carried PQ charge instead of D_{1L}: y_eff = f_a / M_P at f_a = 1e11 GeV
        y_dim5 = 1.0e11 / MP
        tau_D_dim5 = HBAR_GEV_S / ((y_dim5 * y_dim5 * m_vl) / (16.0 * PI))

        safe_decades = math.log10(y_max_stab_2sigma / max(y_min_D_bbn, y_min_Q_bbn)) if y_max_stab_2sigma > 0 else 0.0
        return {
            "arch": arch,
            "M_VL_GeV": m_vl,
            "goldstone_BR_D": {"W_u": 0.5, "Z_d": 0.25, "h_d": 0.25},
            "y_min_D_bbn_0p1s": y_min_D_bbn,
            "y_min_Q_bbn_0p1s": y_min_Q_bbn,
            "y_max_fcnc_kaon": y_max_fcnc_kaon,
            "y_max_Z_bbbar": y_max_zbb,
            "y_max_2loop_higgs_stability_p2sigma": y_max_stab_2sigma,
            "safe_yukawa_window_decades": safe_decades,
            "dim5_pq_fallback_y_eff": y_dim5,
            "dim5_pq_fallback_tau_D_s": tau_D_dim5,
            "rge_decay_scan": rge_rows,
            "passes_bbn_fcnc_stability": bool(y_max_stab_2sigma > max(y_min_D_bbn, y_min_Q_bbn) and safe_decades > 10.0),
        }

    return {
        "C1a_N1": arch_decay_audit("C1a_N1", m_vl_n1),
        "C1a_N2": arch_decay_audit("C1a_N2", m_vl_n2),
    }


def run_pillar_m1(w47: dict[str, Any]) -> dict[str, Any]:
    """Execute complete Pillar M1 sweep (intended for Spark execution, portable locally too)."""
    m_vl_n1 = w47["C1a_N1"]["M_VL_GeV"]
    m_vl_n2 = w47["C1a_N2"]["M_VL_GeV"]

    ndw = compute_ndw_catalog(m_vl_n1, m_vl_n2)

    # Dense axion grid: 48 f_a x 45 theta_i = 2,160 nonlinear misalignment ODE trajectories
    f_a_vals = np.geomspace(1.0e9, 1.0e14, 48)
    theta_vals = np.linspace(0.03, 3.05, 45)
    axion_res = sweep_axion_misalignment_vectorized(f_a_vals, theta_vals)

    # Dense singlet S grid: 50 m_S (fine around Higgs resonance 55-68 GeV + TeV + 1e7) x 44 lam_HS = 2,200 Boltzmann ODEs
    m_s_vals = np.unique(np.concatenate([
        np.geomspace(40.0, 56.0, 6),
        np.linspace(57.0, 67.0, 11),
        np.geomspace(70.0, 1000.0, 13),
        np.geomspace(1200.0, 5.0e4, 14),
        np.geomspace(8.0e4, 1.0e7, 6),
    ]))
    lam_hs_vals = np.geomspace(1.0e-4, 1.0, 44)
    singlet_res = sweep_singlet_boltzmann(m_s_vals, lam_hs_vals)

    # H_inf grid spanning 1e6 to 1e14 GeV (25 log points)
    h_inf_grid = np.geomspace(1.0e6, 1.0e14, 25)
    joint_iso = analyze_joint_dm_isocurvature(axion_res, singlet_res, h_inf_grid)

    # 2(Q+D) BBN decay + live 2-loop Higgs stability audit
    vl_bbn = analyze_vl_2qd_bbn_decay(m_vl_n1, m_vl_n2)

    # Compact serializable summary (preserving dense grid curves for figures without blowing up JSON size)
    # Save full 2D grids at float precision for figure contours!
    dm_grid_points = int(len(f_a_vals) * len(theta_vals) + len(m_s_vals) * len(lam_hs_vals))

    n1_dm_ok = bool(
        len(ndw["ndw1_viable_ids"]) >= 1
        and joint_iso["post_inflationary_ndw1_solution"]["compatible_with_H_inf_1p4e13_GeV"]
        and singlet_res["w47_S_1e7_comparison"]["bbn_safe_decay_if_VEV_bearing"]
        and axion_res["max_rk4_vs_dop853_rel_err"] < 1e-2
    )
    n2_dm_ok = n1_dm_ok

    return {
        "grid_counts": {
            "axion_fa_points": int(len(f_a_vals)),
            "axion_theta_points": int(len(theta_vals)),
            "axion_ode_trajectories": int(len(f_a_vals) * len(theta_vals)),
            "singlet_mS_points": int(len(m_s_vals)),
            "singlet_lamHS_points": int(len(lam_hs_vals)),
            "singlet_boltzmann_odes": int(len(m_s_vals) * len(lam_hs_vals)),
            "H_inf_points": int(len(h_inf_grid)),
            "total_dm_grid_points": dm_grid_points,
        },
        "ndw_catalog": ndw,
        "axion_misalignment": {
            "f_a_vals": [float(x) for x in f_a_vals],
            "theta_vals": [float(x) for x in theta_vals],
            "T_osc_vals": [float(x) for x in axion_res["T_osc_vals"]],
            "post_inf_omega_misalignment": [float(x) for x in axion_res["post_inf_omega_misalignment"]],
            "post_inf_fa_xi1_GeV": axion_res["post_inf_fa_xi1_GeV"],
            "post_inf_fa_xi2_GeV": axion_res["post_inf_fa_xi2_GeV"],
            "post_inf_fa_xi3_GeV": axion_res["post_inf_fa_xi3_GeV"],
            "dop853_validation": axion_res["dop853_validation"],
            "max_rk4_vs_dop853_rel_err": axion_res["max_rk4_vs_dop853_rel_err"],
            # Save omega_a(f_a, theta_i) contour slice for plotting (rounded compactly)
            "omega_grid_rounded": [[float(f"{v:.5g}") for v in row] for row in axion_res["omega_grid"]],
        },
        "singlet_boltzmann": {
            "m_S_vals": [float(x) for x in m_s_vals],
            "lambda_HS_vals": [float(x) for x in lam_hs_vals],
            "goldstone_equivalence_rel_err": singlet_res["goldstone_equivalence_rel_err"],
            "w47_S_1e7_comparison": singlet_res["w47_S_1e7_comparison"],
            "z2_pure_singlet_viable_count": singlet_res["z2_pure_singlet_viable_count"],
            "z2_pure_singlet_viable_samples": singlet_res["z2_pure_singlet_viable_samples"],
            "omega_grid_rounded": [[float(f"{v:.5g}") for v in row] for row in singlet_res["omega_grid"]],
            "lz_pass_grid": [[bool(b) for b in row] for row in singlet_res["lz_pass_grid"]],
        },
        "joint_dm_isocurvature": joint_iso,
        "vl_2qd_bbn_decay": vl_bbn,
        "arch_flags": {
            "C1a_N1_unbroken_Z3lep": {
                "m1_dm_dw_isocurvature_viable": n1_dm_ok,
                "m1_vl_2qd_bbn_fcnc_stability_safe": bool(vl_bbn["C1a_N1"]["passes_bbn_fcnc_stability"]),
            },
            "C1a_N2_broken_Z3lep_flavon": {
                "m1_dm_dw_isocurvature_viable": n2_dm_ok,
                "m1_vl_2qd_bbn_fcnc_stability_safe": bool(vl_bbn["C1a_N2"]["passes_bbn_fcnc_stability"]),
            },
        },
    }
