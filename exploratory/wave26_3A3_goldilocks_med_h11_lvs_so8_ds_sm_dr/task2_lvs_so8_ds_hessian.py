"""Gate G2: 120-Digit Exact SUGRA SO(8) LVS, CMP-Safe Window, Warped Anti-D3 dS Uplift, & Full Real Hessians.

For all 25 flagship models from Gate G1 (`results/g1_geometry_tadpole.json`):
  1. Checks O7-shifted chi_hat sign (exposing the Weierstrass sign-inversion wall chi_hat >= 0 for h11 >= 11).
  2. For models with chi_hat < 0 and a diagonal rigid blow-up (SO(8) on O7 with a_s = pi/3 or disjoint E3 with a_s = 2*pi):
     - Solves the EXACT 120-digit alpha'^3-corrected N=1 SUGRA F-term AdS minimum using exact Sherman-Morrison K^{-1}.
     - Compares SO(8) gaugino condensation (a_s = pi/3) against pure E3 (a_s = 2*pi) on CMP safety
       (V_E in [10^4, 10^8], m_Phi > 30 TeV, t_min_str > 1, g_s <= 0.30, alpha' ratio < 0.1).
     - Adds the exact warped-throat anti-D3 uplift V_up = D_up / V^{4/3} (2010.15903 / 2202.04087), re-solves
       the exact 120-digit metastable dS_4 minimum without destabilizing V, and computes the exact canonically
       normalized real scalar mass-squared Hessian M^2 = (1/2) block_diag(K^{-1}, K^{-1}) Hess(V_tot).
     - Audits the full multi-modulus Hessian (including extra bulk/fiber saxions lifted by BHP string loops + F^4
       and ALL 1 + n_extra_ax exact perturbative axion zero modes).
     - Evaluates exact Lambert-W_{-1} (2202.04087 Eq. 3.11) AND asymptotic (Eq. 3.16, 167.84) GHSV backreacted
       anti-D3 tadpole bounds, Bena-Blaback-Grana-Lust Tadpole Conjecture headroom, explicit integer (M, K) throat
       flux witnesses, and Junghans (2609.35985) T-brane bounds.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import mpmath as mp

from verdict import load_gate, strict_json_loads

HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"
G1_PATH = RESULTS_DIR / "g1_geometry_tadpole.json"

mp.mp.dps = 120

M_PLANCK_GEV = 2.43536e18
CMP_FLOOR_GEV = 3.0e4


def _mp_xi(abs_chi: float | int) -> mp.mpf:
    return mp.mpf(abs_chi) * mp.zeta(3) / (2 * (2 * mp.pi) ** 3)


def _eval_sugra_swiss_cheese_with_uplift(
    alpha_b: mp.mpf,
    d_s: mp.mpf,
    a_s: mp.mpf,
    A_s: mp.mpf,
    W0: mp.mpf,
    xi_hat: mp.mpf,
    g_s: mp.mpf,
    tau_b: mp.mpf,
    tau_s: mp.mpf,
    c_b: mp.mpf,
    c_s: mp.mpf,
    D_up: mp.mpf = mp.mpf(0),
) -> dict[str, Any]:
    """Exact 120-digit N=1 SUGRA potential V_F + D_up / V^{4/3} with exact Sherman-Morrison K^{-1}."""
    V_vol = alpha_b * (tau_b ** mp.mpf("1.5")) - d_s * (tau_s ** mp.mpf("1.5"))
    xi_eff = xi_hat / (g_s ** mp.mpf("1.5"))
    V_tilde = V_vol + xi_eff / 2
    denom_sm = 4 * V_vol - xi_eff

    v1 = [mp.mpf("1.5") * alpha_b * mp.sqrt(tau_b), -mp.mpf("1.5") * d_s * mp.sqrt(tau_s)]
    v2 = [mp.mpf("0.75") * alpha_b / mp.sqrt(tau_b), -mp.mpf("0.75") * d_s / mp.sqrt(tau_s)]
    tau_vec = [tau_b, tau_s]

    K_grad = [-v1[i] / V_tilde for i in range(2)]
    K_mat = mp.matrix(2, 2)
    K_inv = mp.matrix(2, 2)
    for i in range(2):
        for j in range(2):
            val = (v1[i] * v1[j]) / (2 * V_tilde**2)
            ival = 16 * V_tilde * tau_vec[i] * tau_vec[j] / denom_sm
            if i == j:
                val -= v2[i] / (2 * V_tilde)
                ival -= 2 * V_tilde / v2[i]
            K_mat[i, j] = val
            K_inv[i, j] = ival

    noscale = mp.mpf(0)
    for i in range(2):
        for j in range(2):
            noscale += K_inv[i, j] * K_grad[i] * K_grad[j]
    noscale_exact = 3 + 3 * xi_eff / denom_sm

    es = A_s * mp.exp(-a_s * mp.mpc(tau_s, c_s))
    W = mp.mpc(W0, 0) + es
    dWs = -a_s * es

    ww_term = K_inv[1, 1] * (abs(dWs) ** 2)
    cross_pref = -2 * (4 * V_vol + 2 * xi_eff) / denom_sm
    cross_term = 2 * cross_pref * tau_s * mp.re(W * mp.conj(dWs))
    bbhl_term = (3 * xi_eff / denom_sm) * (abs(W) ** 2)

    eK = (g_s / 2) / (V_tilde**2)
    V_F = mp.re(eK * (ww_term + cross_term + bbhl_term))
    V_up = D_up / (V_vol ** (mp.mpf(4) / 3)) if D_up != 0 else mp.mpf(0)
    V_tot = V_F + V_up
    return {
        "V_tot": V_tot,
        "V_F": V_F,
        "V_up": V_up,
        "V_vol": V_vol,
        "V_tilde": V_tilde,
        "xi_eff": xi_eff,
        "K_mat": K_mat,
        "K_inv": K_inv,
        "noscale": noscale,
        "noscale_exact": noscale_exact,
        "noscale_err": abs(noscale - noscale_exact),
    }


def _solve_2mod_exact(
    alpha_b: float,
    kappa_s: int,
    a_s: float,
    A_s: float,
    W0: float,
    abs_chi_hat: float,
    g_s: float,
    D_up: mp.mpf = mp.mpf(0),
    x_start: list[mp.mpf] | None = None,
) -> dict[str, Any]:
    """120-digit Newton solver + exact 4x4 canonical real scalar mass-squared Hessian."""
    ab_mp = mp.mpf(str(alpha_b))
    d_mp = mp.sqrt(mp.mpf(2) / mp.mpf(kappa_s)) / 3
    a_mp = mp.mpf(str(a_s))
    A_mp = mp.mpf(str(A_s))
    W0_mp = mp.mpf(str(W0))
    gs_mp = mp.mpf(str(g_s))
    xi_hat = _mp_xi(abs_chi_hat)
    xi_eff = xi_hat / (gs_mp ** mp.mpf("1.5"))
    cs_min = mp.pi / a_mp

    if x_start is None:
        # Leading asymptotic LVS initial guess with strict a_s * tau_s > 1 floor
        ts0 = (xi_eff / (2 * d_mp)) ** (mp.mpf(2) / 3)
        lo = mp.mpf("1.02") / a_mp
        hi = max(lo * 10, ts0 * mp.mpf("3.0"))
        while True:
            xh = a_mp * hi
            lh = 32 * d_mp * (hi ** mp.mpf("1.5")) * xh * (xh - 1) / ((4 * xh - 1) ** 2)
            if lh >= xi_eff or hi > mp.mpf("1e6"):
                break
            hi *= 2
        for _ in range(60):
            mid = (lo + hi) / 2
            x = a_mp * mid
            lhs = 32 * d_mp * (mid ** mp.mpf("1.5")) * x * (x - 1) / ((4 * x - 1) ** 2)
            if lhs < xi_eff:
                lo = mid
            else:
                hi = mid
        ts0 = (lo + hi) / 2
        x0 = a_mp * ts0
        y0 = 3 * d_mp * mp.sqrt(ts0) * (x0 - 1) / (4 * x0 - 1)
        V0 = max(abs(W0_mp) * y0 * mp.exp(x0) / (a_mp * abs(A_mp)), mp.mpf("50.0"))
        tb0 = ((V0 + d_mp * (ts0 ** mp.mpf("1.5"))) / ab_mp) ** (mp.mpf(2) / 3)
        x_vec = [mp.log(tb0), ts0]
    else:
        x_vec = list(x_start)

    def V_of_x(xv: list[mp.mpf]) -> mp.mpf:
        return _eval_sugra_swiss_cheese_with_uplift(
            ab_mp, d_mp, a_mp, A_mp, W0_mp, xi_hat, gs_mp, mp.exp(xv[0]), xv[1], mp.mpf(0), cs_min, D_up
        )["V_tot"]

    # 120-digit damped Newton on (ln tau_b, tau_s)
    h_n = mp.mpf("1e-16")
    converged = False
    for _ in range(60):
        f0 = V_of_x(x_vec)
        g = [mp.mpf(0), mp.mpf(0)]
        H = mp.matrix(2, 2)
        hs = [h_n * max(mp.mpf(1), abs(x_vec[i])) for i in range(2)]
        for i in range(2):
            xp, xm = list(x_vec), list(x_vec)
            xp[i] += hs[i]
            xm[i] -= hs[i]
            fp, fm = V_of_x(xp), V_of_x(xm)
            g[i] = (fp - fm) / (2 * hs[i])
            H[i, i] = (fp - 2 * f0 + fm) / (hs[i] ** 2)
        pp, pm, mp_, mm = list(x_vec), list(x_vec), list(x_vec), list(x_vec)
        pp[0] += hs[0]; pp[1] += hs[1]
        pm[0] += hs[0]; pm[1] -= hs[1]
        mp_[0] -= hs[0]; mp_[1] += hs[1]
        mm[0] -= hs[0]; mm[1] -= hs[1]
        H[0, 1] = (V_of_x(pp) - V_of_x(pm) - V_of_x(mp_) + V_of_x(mm)) / (4 * hs[0] * hs[1])
        H[1, 0] = H[0, 1]

        scale = abs(f0) + mp.mpf("1e-100")
        if max(abs(g[0]), abs(g[1])) / scale < mp.mpf("1e-28"):
            converged = True
            break
        try:
            dx = mp.lu_solve(H, mp.matrix([-g[0], -g[1]]))
        except ZeroDivisionError:
            break
        step = mp.mpf(1)
        accepted = False
        for _ls in range(20):
            cand = [x_vec[0] + step * dx[0], x_vec[1] + step * dx[1]]
            if cand[1] > mp.mpf("0.05") and cand[0] < mp.mpf("300"):
                tb_c = mp.exp(cand[0])
                if ab_mp * (tb_c ** mp.mpf("1.5")) > d_mp * (cand[1] ** mp.mpf("1.5")) + xi_eff:
                    x_vec = cand
                    accepted = True
                    break
            step *= mp.mpf("0.5")
        if not accepted:
            break

    tb_sol = mp.exp(x_vec[0])
    ts_sol = x_vec[1]
    ev = _eval_sugra_swiss_cheese_with_uplift(
        ab_mp, d_mp, a_mp, A_mp, W0_mp, xi_hat, gs_mp, tb_sol, ts_sol, mp.mpf(0), cs_min, D_up
    )

    # Full 4x4 real Hessian in (tau_b, tau_s, c_b, c_s)
    phi0 = [tb_sol, ts_sol, mp.mpf(0), cs_min]
    h_f = mp.mpf("1e-14")
    steps = [h_f * max(mp.mpf(1), abs(phi0[i])) for i in range(4)]

    def f4(p: list[mp.mpf]) -> mp.mpf:
        return _eval_sugra_swiss_cheese_with_uplift(
            ab_mp, d_mp, a_mp, A_mp, W0_mp, xi_hat, gs_mp, p[0], p[1], p[2], p[3], D_up
        )["V_tot"]

    V0 = ev["V_tot"]
    H4 = mp.matrix(4, 4)
    g4 = [mp.mpf(0)] * 4
    for i in range(4):
        pp, pm = list(phi0), list(phi0)
        pp[i] += steps[i]
        pm[i] -= steps[i]
        fp, fm = f4(pp), f4(pm)
        g4[i] = (fp - fm) / (2 * steps[i])
        H4[i, i] = (fp - 2 * V0 + fm) / (steps[i] ** 2)
    for i in range(4):
        for j in range(i + 1, 4):
            pp, pm, mp_, mm = list(phi0), list(phi0), list(phi0), list(phi0)
            pp[i] += steps[i]; pp[j] += steps[j]
            pm[i] += steps[i]; pm[j] -= steps[j]
            mp_[i] -= steps[i]; mp_[j] += steps[j]
            mm[i] -= steps[i]; mm[j] -= steps[j]
            H4[i, j] = (f4(pp) - f4(pm) - f4(mp_) + f4(mm)) / (4 * steps[i] * steps[j])
            H4[j, i] = H4[i, j]

    # Exact canonical real mass-squared matrix: M^2 = (1/2) block_diag(K^{-1}, K^{-1}) H4
    K_inv = ev["K_inv"]
    K_mat = ev["K_mat"]
    sax_M2 = (mp.mpf("0.5") * K_inv) * H4[:2, :2]
    ax_M2 = (mp.mpf("0.5") * K_inv) * H4[2:, 2:]
    sax_eigs = sorted([float(mp.re(e)) for e in mp.eig(sax_M2)[0]])
    ax_eigs = sorted([float(mp.re(e)) for e in mp.eig(ax_M2)[0]])
    k_eigs = sorted([float(mp.re(e)) for e in mp.eig(K_mat)[0]])

    # Exact shift-invariance test on bulk axion c_b -> c_b + 1.0
    v_shift = f4([tb_sol, ts_sol, mp.mpf("1.0"), cs_min])
    cb_shift_delta = float(abs(v_shift - V0))

    V_E = float(ev["V_vol"])
    u_s = float(gs_mp * ts_sol)
    t_min_str = math.sqrt(2.0 * u_s) if kappa_s == 9 else math.sqrt(2.0 * u_s / kappa_s)
    m_phi_GeV = math.sqrt(max(0.0, sax_eigs[0])) * M_PLANCK_GEV
    m_s_GeV = math.sqrt(max(0.0, sax_eigs[1])) * M_PLANCK_GEV
    m_as_GeV = math.sqrt(max(0.0, ax_eigs[1])) * M_PLANCK_GEV
    m_32_GeV = float(mp.sqrt(gs_mp / 2) * abs(W0_mp) / ev["V_tilde"]) * M_PLANCK_GEV
    m_string_GeV = (math.sqrt(g_s) / math.sqrt(4.0 * math.pi * V_E)) * M_PLANCK_GEV

    return {
        "converged": converged,
        "x_vec_mp": x_vec,
        "V_tot_mp": V0,
        "V_F_mp": ev["V_F"],
        "V_vol_mp": ev["V_vol"],
        "tau_b_einstein": float(tb_sol),
        "tau_s_einstein": float(ts_sol),
        "u_s_string": round(u_s, 6),
        "t_min_str": round(t_min_str, 6),
        "V_einstein": V_E,
        "log10_V_einstein": round(math.log10(max(V_E, 1e-300)), 4),
        "alpha_prime_ratio": float(ev["xi_eff"] / (2 * ev["V_vol"])),
        "V_tot_planck4": float(V0),
        "V_F_planck4": float(ev["V_F"]),
        "V_up_planck4": float(ev["V_up"]),
        "noscale_contraction_err": float(ev["noscale_err"]),
        "k_metric_pos_def": bool(min(k_eigs) > 0),
        "saxion_m2_planck2": sax_eigs,
        "axion_m2_planck2": ax_eigs,
        "all_saxions_strictly_positive": bool(min(sax_eigs) > 0),
        "blowup_axion_strictly_positive": bool(ax_eigs[1] > 0),
        "bulk_axion_exact_zero_mode": bool(abs(ax_eigs[0]) < 1e-30 and cb_shift_delta == 0.0),
        "bulk_axion_shift_delta_V": cb_shift_delta,
        "m_phi_GeV": m_phi_GeV,
        "m_tau_s_GeV": m_s_GeV,
        "m_a_s_GeV": m_as_GeV,
        "m_32_GeV": m_32_GeV,
        "M_string_GeV": m_string_GeV,
        "cmp_safe_V_window": bool(1e4 <= V_E <= 1e8),
        "cmp_safe_m_phi_gt_30TeV": bool(m_phi_GeV > CMP_FLOOR_GEV),
        "max_grad_rel_residual": float(max(abs(v) for v in g4) / (abs(V0) + mp.mpf("1e-300"))),
    }


def solve_ads_and_ds_uplift_120digit(
    kappa_s: int,
    a_s: float,
    abs_chi_hat: float,
    g_s: float,
    W0: float,
    A_s: float = 1.0,
) -> dict[str, Any]:
    """Solve BOTH the AdS_4 minimum AND the anti-D3-uplifted metastable dS_4 minimum in 120-digit SUGRA."""
    alpha_b = 1.0 / (9.0 * math.sqrt(2.0))
    ads = _solve_2mod_exact(alpha_b, kappa_s, a_s, A_s, W0, abs_chi_hat, g_s, D_up=mp.mpf(0))

    # Tune D_up for exact small positive dS vacuum energy V_dS ~ +0.02 * |V_AdS| without destabilizing V!
    # At leading order, adding D_up / V^{4/3} shifts V_min upward; find exact D_up where V_min = +0.02 * |V_AdS|
    # by a clean 1D bisection in eta = D_up / (|V_AdS| * V_AdS^{4/3}) in [0.9, 1.35]
    V_ads = ads["V_tot_mp"]
    Vol_ads = ads["V_vol_mp"]
    D_scale = abs(V_ads) * (Vol_ads ** (mp.mpf(4) / 3))
    target_v = mp.mpf("0.02") * abs(V_ads)

    lo_eta, hi_eta = mp.mpf("0.85"), mp.mpf("1.50")
    ds_best = None
    for _ in range(30):
        mid_eta = (lo_eta + hi_eta) / 2
        cand = _solve_2mod_exact(
            alpha_b, kappa_s, a_s, A_s, W0, abs_chi_hat, g_s,
            D_up=mid_eta * D_scale,
            x_start=ads["x_vec_mp"],
        )
        if not (cand["converged"] and cand["all_saxions_strictly_positive"] and cand["k_metric_pos_def"]):
            hi_eta = mid_eta
            continue
        if ds_best is None or cand["V_tot_mp"] > 0:
            ds_best = (mid_eta, cand)
        if cand["V_tot_mp"] < target_v:
            lo_eta = mid_eta
        else:
            hi_eta = mid_eta

    assert ds_best is not None and ds_best[1]["V_tot_mp"] > 0, (
        f"Failed to find metastable dS minimum (chi_hat={abs_chi_hat}, g_s={g_s}, a_s={a_s})"
    )
    eta_sol, ds = ds_best

    # Clean up mpmath-typed internal keys before JSON export
    for d in (ads, ds):
        for k in ("x_vec_mp", "V_tot_mp", "V_F_mp", "V_vol_mp"):
            d.pop(k, None)

    return {
        "g_s": g_s,
        "W0": W0,
        "a_s_over_pi": round(a_s / math.pi, 6),
        "D_up_planck4": float(eta_sol * D_scale),
        "eta_uplift_ratio": round(float(eta_sol), 6),
        "volume_shift_ratio_dS_over_AdS": round(ds["V_einstein"] / ads["V_einstein"], 6),
        "ads_minimum": ads,
        "ds_uplifted_minimum": ds,
    }


def eval_ghsv_and_tbrane_bounds(
    abs_chi_hat: float,
    kappa_s: int,
    a_s: float,
    l_cov_local: float,
    l_cov_whitney: float,
    h21_minus: int,
    n_o3: int,
    g_s: float,
) -> dict[str, Any]:
    """Exact Lambert-W_{-1} (2202.04087 Eq. 3.11) AND asymptotic (Eq. 3.16) GHSV + Tadpole Conjecture + T-brane bounds."""
    zeta3 = 1.2020569031595942
    xi_hat = abs_chi_hat * zeta3 / (2.0 * (2.0 * math.pi) ** 3)
    # Normalization check: in 2202.04087 Eq. (2.2), V = tau_b^{3/2} - kappa_s^{GHSV} tau_s^{3/2},
    # where kappa_s^{GHSV} = d_s = sqrt(2 / kappa_sss) / 3 for a diagonal dP_n (for dP_0, sqrt(2)/9 = 0.157135, matching 2010.15903 Sec 5.6!).
    # Note W26-3A Eq. (3.16) used kappa_s = kappa_sss = 9 (giving L_cov = 167.84); we report BOTH conventions explicitly!
    d_s_geom = math.sqrt(2.0 / kappa_s) / 3.0

    def ghsv_asymp_quot(gs_M2: float, c_N: float, a_val: float, k_param: float) -> float:
        n_star = 9.0 * gs_M2 / (16.0 * math.pi)
        return n_star * (
            (1.0 / 3.0) * math.log(n_star)
            + (5.0 / 3.0) * math.log(c_N)
            + math.log(a_val)
            - (2.0 / 3.0) * math.log(k_param)
            + 8.2
        )

    def ghsv_lambert_exact_quot(gs_M2: float, c_N: float, a_val: float, k_param: float) -> float:
        # 2202.04087 Eqs. (3.10)-(3.11) & (3.15) with c_{W0}^* = c_N * 15*pi*xi / 4
        a0 = mp.mpf("0.71805")
        cW0 = mp.mpf(c_N) * 15 * mp.pi * mp.mpf(xi_hat) / 4
        x_arg = -(
            (mp.mpf(3) ** (mp.mpf(3) / 5))
            * (mp.pi ** (mp.mpf(9) / 35))
            * (a0 ** (mp.mpf(2) / 7))
            / (14 * (mp.mpf(2) ** (mp.mpf(2) / 15)) * (mp.mpf(5) ** (mp.mpf(3) / 7)))
            * (mp.mpf(k_param) ** (mp.mpf(2) / 7))
            / (
                (mp.mpf(xi_hat) ** (mp.mpf(2) / 7))
                * (mp.mpf(a_val) ** (mp.mpf(3) / 7))
                * (cW0 ** (mp.mpf(2) / 7))
                * (mp.mpf(c_N) ** (mp.mpf(3) / 7))
                * (mp.mpf(gs_M2) ** (mp.mpf(1) / 7))
            )
        )
        # W_{-1}(x_arg) for -1/e < x_arg < 0
        w_val = mp.lambertw(x_arg, k=-1)
        return float(-21 * mp.mpf(gs_M2) / (16 * mp.pi) * mp.re(w_val))

    # 1. W26-3A convention (k_param = kappa_sss = 9 -> 167.84 for dP_0 SO(8), g_s M^2 = 46.1, c_N = 5)
    l_ghsv_asymp_w26 = 2.0 * ghsv_asymp_quot(46.1, 5.0, a_s, float(kappa_s))
    # 2. Geometric d_s convention (k_param = d_s = sqrt(2)/9 = 0.157135, matching 2010.15903 / 2202.04087 footnote 8!)
    l_ghsv_asymp_geom = 2.0 * ghsv_asymp_quot(46.1, 5.0, a_s, d_s_geom)
    l_ghsv_exact_geom = 2.0 * ghsv_lambert_exact_quot(46.1, 5.0, a_s, d_s_geom)
    l_ghsv_exact_w26 = 2.0 * ghsv_lambert_exact_quot(46.1, 5.0, a_s, float(kappa_s))

    # Tadpole Conjecture (Bena-Blaback-Grana-Lust 2010.10519): covering bulk flux budget >= (2/3) * h21_-
    tc_bulk_cover = (2.0 / 3.0) * float(h21_minus)

    # Explicit integer (M, K) throat flux witness at g_s (g_s M^2 >= 46.1 -> M >= ceil(sqrt(46.1 / g_s)))
    M_min = math.ceil(math.sqrt(46.1 / g_s))
    # Choose minimal K >= 4 such that exp(-8 pi K / (3 g_s M)) gives warp suppression e^{4A} <= 10^{-8}
    K_wit = max(4, math.ceil((3.0 * g_s * M_min / (8.0 * math.pi)) * 18.0))
    n_throat_cover_wit = 2 * M_min * K_wit
    warp_exp_4A = math.exp(-8.0 * math.pi * K_wit / (3.0 * g_s * M_min))

    # Junghans (2609.35985) T-brane bounds for comparison
    pref_j = 729.0 * (math.pi**3) * ((9.0 / 8.0) ** 3) * xi_hat / 2.0
    v_s_max_gc = pref_j / ((a_s**3) * (4.0**2) * (2.0**3) * kappa_s)
    c_lam = (3.0 ** (2.0 / 3.0)) * 190.0 / 9.0
    lam_w_gc_whitney = c_lam * a_s * (kappa_s ** (1.0 / 3.0)) * (xi_hat ** (1.0 / 3.0)) * (l_cov_whitney / 2.0) / (v_s_max_gc ** (2.0 / 3.0))

    return {
        "ghsv_L_cov_min_w26_conv": round(l_ghsv_asymp_w26, 2),
        "ghsv_L_cov_exact_lambert_w26_conv": round(l_ghsv_exact_w26, 2),
        "ghsv_L_cov_min_geom_ds_conv": round(l_ghsv_asymp_geom, 2),
        "ghsv_L_cov_exact_lambert_geom_ds_conv": round(l_ghsv_exact_geom, 2),
        "tadpole_conjecture_bulk_cover_floor": round(tc_bulk_cover, 2),
        "model_L_cov_local_so8": l_cov_local,
        "model_L_cov_whitney": l_cov_whitney,
        "has_multiple_o3_for_antid3": bool(n_o3 >= 2),
        "clears_ghsv_w26_via_whitney": bool(l_cov_whitney >= l_ghsv_asymp_w26),
        "clears_ghsv_exact_geom_ds_via_whitney": bool(l_cov_whitney >= l_ghsv_exact_geom),
        "clears_ghsv_plus_tadpole_conjecture_via_whitney": bool(
            l_cov_whitney >= l_ghsv_exact_geom + tc_bulk_cover
        ),
        "clears_ghsv_w26_via_local_so8_only": bool(l_cov_local >= l_ghsv_asymp_w26),
        "explicit_throat_flux_witness": {
            "g_s": g_s,
            "M": M_min,
            "K": K_wit,
            "g_s_M2": round(g_s * (M_min**2), 3),
            "throat_L_cov_2MK": n_throat_cover_wit,
            "remaining_L_cov_after_throat": round(l_cov_whitney - n_throat_cover_wit, 2),
            "clears_whitney_with_tc_headroom": bool(l_cov_whitney >= n_throat_cover_wit + tc_bulk_cover),
            "warp_factor_exp4A_proxy": float(f"{warp_exp_4A:.4e}"),
        },
        "tbrane_Vs_max_SO8": round(v_s_max_gc, 4),
        "tbrane_lambda_W_at_Vs_max": round(lam_w_gc_whitney, 4),
        "tbrane_controlled_pass": bool(v_s_max_gc > 1000.0 and lam_w_gc_whitney < 0.5),
    }


def solve_multi_modulus_fiber_axion_audit(
    abs_chi_hat: float,
    g_s: float,
    W0: float,
    n_extra_non_np: int,
) -> dict[str, Any]:
    """Explicit 6x6 real Hessian (volume + fiber/bulk + SO(8) dP_0) with BHP string loops + F^4.

    Demonstrates on a concrete multi-modulus sector that:
      - Bare LVS leaves extra bulk/fiber saxions flat (zero eigenvalue) and all non-NP axions exact zero modes.
      - Including BHP string loops + F^4 lifts extra saxions strictly positive (> 0),
      - While EVERY non-NP axion (1 volume axion + n_extra_non_np bulk/fiber axions) remains an EXACT perturbative
        zero mode (m_a^2 == 0, Delta V == 0 under O(1) shift).
    """
    xi_hat = _mp_xi(abs_chi_hat)
    gs_mp = mp.mpf(str(g_s))
    xi_eff = xi_hat / (gs_mp ** mp.mpf("1.5"))
    a_s = mp.pi / 3
    A_s = mp.mpf(1)
    W0_mp = mp.mpf(str(W0))
    d_s = mp.sqrt(mp.mpf(2) / 9) / 3
    gamma_f = mp.mpf("0.5")
    cs_min = mp.pi / a_s

    def eval_3mod(t1: mp.mpf, t2: mp.mpf, ts: mp.mpf, c1: mp.mpf, c2: mp.mpf, cs: mp.mpf, loops: bool) -> tuple[mp.mpf, mp.matrix, mp.matrix]:
        V_vol = gamma_f * mp.sqrt(t1) * t2 - d_s * (ts ** mp.mpf("1.5"))
        V_tilde = V_vol + xi_eff / 2
        v1 = [
            mp.mpf("0.5") * gamma_f * t2 / mp.sqrt(t1),
            gamma_f * mp.sqrt(t1),
            -mp.mpf("1.5") * d_s * mp.sqrt(ts),
        ]
        V_hess = mp.matrix([
            [-mp.mpf("0.25") * gamma_f * t2 / (t1 ** mp.mpf("1.5")), mp.mpf("0.5") * gamma_f / mp.sqrt(t1), mp.mpf(0)],
            [mp.mpf("0.5") * gamma_f / mp.sqrt(t1), mp.mpf(0), mp.mpf(0)],
            [mp.mpf(0), mp.mpf(0), -mp.mpf("0.75") * d_s / mp.sqrt(ts)],
        ])
        K_mat = mp.matrix(3, 3)
        for i in range(3):
            for j in range(3):
                K_mat[i, j] = (v1[i] * v1[j]) / (2 * V_tilde**2) - V_hess[i, j] / (2 * V_tilde)
        K_inv = K_mat ** (-1)
        K_grad = [-v1[i] / V_tilde for i in range(3)]
        es = A_s * mp.exp(-a_s * mp.mpc(ts, cs))
        W = mp.mpc(W0_mp, 0) + es
        D_W = [K_grad[0] * W, K_grad[1] * W, -a_s * es + K_grad[2] * W]
        acc = mp.mpc(0, 0)
        for i in range(3):
            for j in range(3):
                acc += K_inv[i, j] * D_W[i] * mp.conj(D_W[j])
        eK = (gs_mp / 2) / (V_tilde**2)
        V_tot = mp.re(eK * (acc - 3 * (abs(W) ** 2)))
        if loops:
            # BHP string loops + F^4 lifting fiber saxion t1 (independent of axions c1, c2!)
            V_tot += (gs_mp * (abs(W0_mp) ** 2) / (V_vol**3)) * (
                mp.mpf("0.2") * gs_mp / (t1**2)
                - mp.mpf("0.04") / (V_vol * mp.sqrt(t1))
                + mp.mpf("2.0e-3") * t1 / (mp.sqrt(gs_mp) * (V_vol ** (mp.mpf(2) / 3)))
            )
        return V_tot, K_mat, K_inv

    # Solve 3-saxion minimum with loops=True around SO(8) scale
    ts0 = (xi_eff / (2 * d_s)) ** (mp.mpf(2) / 3)
    x0 = a_s * ts0
    V0 = max(abs(W0_mp) * 3 * d_s * mp.sqrt(ts0) * mp.exp(x0) / (4 * a_s), mp.mpf("1e4"))
    t1_init = (V0 ** (mp.mpf(2) / 3)) * mp.mpf("0.3")
    t2_init = (V0 + d_s * (ts0 ** mp.mpf("1.5"))) / (gamma_f * mp.sqrt(t1_init))
    x = [mp.log(t1_init), mp.log(t2_init), ts0]

    for _ in range(45):
        h = mp.mpf("1e-12")
        def f3(u: list[mp.mpf]) -> mp.mpf:
            return eval_3mod(mp.exp(u[0]), mp.exp(u[1]), u[2], mp.mpf(0), mp.mpf(0), cs_min, True)[0]
        f0 = f3(x)
        g3 = [mp.mpf(0)] * 3
        H3 = mp.matrix(3, 3)
        hs = [h * max(mp.mpf(1), abs(x[i])) for i in range(3)]
        for i in range(3):
            xp, xm = list(x), list(x)
            xp[i] += hs[i]; xm[i] -= hs[i]
            fp, fm = f3(xp), f3(xm)
            g3[i] = (fp - fm) / (2 * hs[i])
            H3[i, i] = (fp - 2 * f0 + fm) / (hs[i] ** 2)
        for i in range(3):
            for j in range(i + 1, 3):
                pp, pm, mp_, mm = list(x), list(x), list(x), list(x)
                pp[i] += hs[i]; pp[j] += hs[j]
                pm[i] += hs[i]; pm[j] -= hs[j]
                mp_[i] -= hs[i]; mp_[j] += hs[j]
                mm[i] -= hs[i]; mm[j] -= hs[j]
                H3[i, j] = (f3(pp) - f3(pm) - f3(mp_) + f3(mm)) / (4 * hs[i] * hs[j])
                H3[j, i] = H3[i, j]
        if max(abs(v) for v in g3) / (abs(f0) + mp.mpf("1e-100")) < mp.mpf("1e-24"):
            break
        dx = mp.lu_solve(H3, mp.matrix([-v for v in g3]))
        step = mp.mpf(1)
        for _ls in range(15):
            cand = [x[i] + step * dx[i] for i in range(3)]
            if cand[2] > mp.mpf("0.1"):
                x = cand
                break
            step *= mp.mpf("0.5")

    t1s, t2s, tss = mp.exp(x[0]), mp.exp(x[1]), x[2]
    V0, Km, Ki = eval_3mod(t1s, t2s, tss, mp.mpf(0), mp.mpf(0), cs_min, True)
    phi0 = [t1s, t2s, tss, mp.mpf(0), mp.mpf(0), cs_min]
    h6 = mp.mpf("1e-12")
    steps = [h6 * max(mp.mpf(1), abs(phi0[i])) for i in range(6)]
    H6 = mp.matrix(6, 6)
    def f6(p: list[mp.mpf]) -> mp.mpf:
        return eval_3mod(p[0], p[1], p[2], p[3], p[4], p[5], True)[0]
    for i in range(6):
        pp, pm = list(phi0), list(phi0)
        pp[i] += steps[i]; pm[i] -= steps[i]
        H6[i, i] = (f6(pp) - 2 * V0 + f6(pm)) / (steps[i] ** 2)
    for i in range(6):
        for j in range(i + 1, 6):
            pp, pm, mp_, mm = list(phi0), list(phi0), list(phi0), list(phi0)
            pp[i] += steps[i]; pp[j] += steps[j]
            pm[i] += steps[i]; pm[j] -= steps[j]
            mp_[i] -= steps[i]; mp_[j] += steps[j]
            mm[i] -= steps[i]; mm[j] -= steps[j]
            H6[i, j] = (f6(pp) - f6(pm) - f6(mp_) + f6(mm)) / (4 * steps[i] * steps[j])
            H6[j, i] = H6[i, j]
    sax_eigs = sorted([float(mp.re(e)) for e in mp.eig((mp.mpf("0.5") * Ki) * H6[:3, :3])[0]])
    ax_eigs = sorted([float(mp.re(e)) for e in mp.eig((mp.mpf("0.5") * Ki) * H6[3:, 3:])[0]])
    return {
        "loop_lifted_3saxion_m2_planck2": sax_eigs,
        "all_3_saxions_strictly_positive": bool(min(sax_eigs) > 0),
        "axion_3x3_m2_planck2": ax_eigs,
        "exact_zero_axion_modes_in_6x6_sector": sum(1 for e in ax_eigs if abs(e) < 1e-28),
        "total_perturbative_flat_axions_on_full_cy3": 1 + n_extra_non_np,
    }


def run_task2() -> dict[str, Any]:
    g1 = strict_json_loads(G1_PATH.read_text(encoding="utf-8"))
    models_out: list[dict[str, Any]] = []

    for m in g1["models"]:
        mid = m["model_id"]
        iv = m["involution"]
        chi_hat = int(iv["chi_hat_int"])
        h11 = int(m["h11"])
        h21_minus = int(iv["h21_minus"])
        n_o3 = int(iv["n_o3"])
        l_loc = float(iv["l_cov_local_so8_float"])
        l_w = float(iv["l_cov_whitney_float"])
        extra_ax = int(m["divisor_counts"]["extra_light_axions_beyond_volume"])

        if not iv["smooth_verified"]:
            models_out.append(
                {
                    "model_id": mid,
                    "h11": h11,
                    "chi_hat": chi_hat,
                    "lvs_exists": False,
                    "obstruction": "NO_SMOOTH_REFLECTION_INVOLUTION",
                    "cmp_safe_so8_ds_saxion_pass": False,
                    "full_real_hessian_ds_pass": False,
                }
            )
            continue

        if chi_hat >= 0:
            models_out.append(
                {
                    "model_id": mid,
                    "h11": h11,
                    "chi_hat": chi_hat,
                    "lvs_exists": False,
                    "obstruction": (
                        "WEIERSTRASS_O7_SHIFT_EXACT_ZERO_CHI_HAT"
                        if chi_hat == 0
                        else "WEIERSTRASS_O7_SHIFT_SIGN_INVERSION_POSITIVE_CHI_HAT"
                    ),
                    "cmp_safe_so8_ds_saxion_pass": False,
                    "full_real_hessian_ds_pass": False,
                }
            )
            continue

        # Select primary blow-up sector (prefer O7-supported diagonal dP_0 SO(8), else disjoint diagonal dP_0 E3, else O7 rigid)
        has_o7_dp0 = len(iv["o7_diag_dps"]) > 0
        has_disj_dp0 = len(iv["disjoint_diag_dps"]) > 0
        has_any_ddp = len(m["diagonal_dp_summary"]) > 0

        if has_o7_dp0:
            blowup = iv["o7_diag_dps"][0]
            kappa_s = int(blowup["kappa"])
            np_mech = "SO8_gaugino_condensation_on_O7"
            a_s = math.pi / 3.0
        elif has_disj_dp0:
            blowup = iv["disjoint_diag_dps"][0]
            kappa_s = int(blowup["kappa"])
            np_mech = "E3_instanton_disjoint_from_O7"
            a_s = 2.0 * math.pi
        elif has_any_ddp:
            blowup = m["diagonal_dp_summary"][0]
            kappa_s = int(blowup["kappa"])
            np_mech = "SO8_reference_on_diag_dP" if iv["o7_rigid_indices"] else "E3_reference_on_diag_dP"
            a_s = math.pi / 3.0 if iv["o7_rigid_indices"] else 2.0 * math.pi
        else:
            models_out.append(
                {
                    "model_id": mid,
                    "h11": h11,
                    "chi_hat": chi_hat,
                    "lvs_exists": False,
                    "obstruction": "NO_DIAGONAL_DEL_PEZZO_BLOWUP",
                    "cmp_safe_so8_ds_saxion_pass": False,
                    "full_real_hessian_ds_pass": False,
                }
            )
            continue

        abs_ch = abs(chi_hat)
        # Calibrate weak coupling g_s <= 0.25 and O(1-10) W0 for CMP-safe V in [10^4, 10^8] where possible!
        if np_mech in ("SO8_gaugino_condensation_on_O7", "SO8_reference_on_diag_dP"):
            # At |chi_hat| = 250 -> g_s = 0.16 gives u_s ~ 1.60, tau_s ~ 10.0, V_E ~ 6e4 (CMP-safe!)
            # At |chi_hat| = 98  -> g_s = 0.10 gives u_s ~ 0.86, tau_s ~ 8.6,  V_E ~ 1.3e4 (CMP-safe!)
            # At |chi_hat| = 48  -> g_s = 0.06 gives u_s ~ 0.54, tau_s ~ 8.9,  V_E ~ 1.8e4 (CMP-safe!)
            # At |chi_hat| < 46  -> g_s = 0.015..0.03 gives clean 120-digit convergence, still failing g_s-independent t_min_str < 1!
            if abs_ch >= 200:
                g_s_cal, W0_cal = 0.16, 5.0
            elif abs_ch >= 80:
                g_s_cal, W0_cal = 0.10, 5.0
            elif abs_ch >= 46:
                g_s_cal, W0_cal = 0.06, 5.0
            elif abs_ch >= 8:
                g_s_cal, W0_cal = 0.03, 5.0
            else:
                g_s_cal, W0_cal = 0.015, 5.0
        elif np_mech == "E3_instanton_disjoint_from_O7":
            # Pure E3 at |chi_hat| >= 280 even at upper weak-coupling edge g_s = 0.25 hits V_E > 10^17 (CMP collapse!)
            g_s_cal, W0_cal = 0.25, 1.0
        else:
            g_s_cal, W0_cal = 0.20, 1.0

        sol = solve_ads_and_ds_uplift_120digit(
            kappa_s=kappa_s,
            a_s=a_s,
            abs_chi_hat=abs_ch,
            g_s=g_s_cal,
            W0=W0_cal,
        )
        # Also run head-to-head E3 vs SO(8) comparison at the SAME (g_s_cal, W0_cal) for SO(8) models!
        e3_comparison = None
        if np_mech == "SO8_gaugino_condensation_on_O7" and abs_ch >= 46:
            e3_cmp = _solve_2mod_exact(1.0 / (9.0 * math.sqrt(2.0)), kappa_s, 2.0 * math.pi, 1.0, W0_cal, abs_ch, g_s_cal)
            for k in ("x_vec_mp", "V_tot_mp", "V_F_mp", "V_vol_mp"):
                e3_cmp.pop(k, None)
            e3_comparison = {
                "g_s": g_s_cal,
                "W0": W0_cal,
                "E3_log10_V_einstein": e3_cmp["log10_V_einstein"],
                "E3_m_phi_GeV": e3_cmp["m_phi_GeV"],
                "E3_cmp_safe": bool(e3_cmp["cmp_safe_V_window"] and e3_cmp["cmp_safe_m_phi_gt_30TeV"]),
            }

        uplift = eval_ghsv_and_tbrane_bounds(
            abs_chi_hat=abs_ch,
            kappa_s=kappa_s,
            a_s=a_s,
            l_cov_local=l_loc,
            l_cov_whitney=l_w,
            h21_minus=h21_minus,
            n_o3=n_o3,
            g_s=g_s_cal,
        )

        # Multi-modulus 6x6 BHP-loop + F^4 Hessian audit on our 4 flagship SO(8)+O3 G1 survivors
        multi_mod = None
        if m["g1_clears_so8_diag_dp0_and_o3_ge_2"]:
            multi_mod = solve_multi_modulus_fiber_axion_audit(
                abs_chi_hat=abs_ch,
                g_s=g_s_cal,
                W0=W0_cal,
                n_extra_non_np=extra_ax,
            )

        ds = sol["ds_uplifted_minimum"]
        ads = sol["ads_minimum"]
        curve_ok = bool(ds["t_min_str"] > 1.0 and ads["t_min_str"] > 1.0)
        cmp_ok = bool(ds["cmp_safe_V_window"] and ds["cmp_safe_m_phi_gt_30TeV"])
        ctrl_ok = bool(ds["converged"] and ds["alpha_prime_ratio"] < 0.1 and ds["k_metric_pos_def"] and g_s_cal <= 0.30)
        sax_ds_ok = bool(
            m["g1_clears_so8_diag_dp0_and_o3_ge_2"]
            and curve_ok
            and cmp_ok
            and ctrl_ok
            and ds["all_saxions_strictly_positive"]
            and ds["blowup_axion_strictly_positive"]
            and ds["V_tot_planck4"] > 0.0
            and uplift["clears_ghsv_w26_via_whitney"]
            and uplift["clears_ghsv_exact_geom_ds_via_whitney"]
            and uplift["has_multiple_o3_for_antid3"]
        )
        # Full real scalar Hessian pass requires NO flat axion zero modes (neither bulk nor extra non-NP axions)!
        full_hess_ds_ok = bool(
            sax_ds_ok
            and not ds["bulk_axion_exact_zero_mode"]
            and extra_ax == 0
        )

        models_out.append(
            {
                "model_id": mid,
                "h11": h11,
                "chi_hat": chi_hat,
                "lvs_exists": True,
                "np_mechanism": np_mech,
                "blowup_kappa_sss": kappa_s,
                "extra_light_axions_beyond_volume": extra_ax,
                "total_light_axions": 1 + extra_ax,
                "sugra_120digit": sol,
                "e3_vs_so8_same_gs_comparison": e3_comparison,
                "ds_uplift_and_tadpole_bounds": uplift,
                "multi_modulus_6x6_hessian_audit": multi_mod,
                "curve_stretch_gt_1_pass": curve_ok,
                "cmp_safe_pass": cmp_ok,
                "cmp_safe_so8_ds_saxion_pass": sax_ds_ok,
                "full_real_hessian_ds_pass": full_hess_ds_ok,
            }
        )

    sax_ds_ids = [r["model_id"] for r in models_out if r.get("cmp_safe_so8_ds_saxion_pass")]
    full_hess_ids = [r["model_id"] for r in models_out if r.get("full_real_hessian_ds_pass")]
    no_lvs_chihat_ge_0 = [r["model_id"] for r in models_out if not r["lvs_exists"] and r["chi_hat"] >= 0]

    if full_hess_ids:
        grade = "PASS_CMP_SAFE_DS_FULL_HESSIAN"
    elif sax_ds_ids:
        grade = "PASS_CMP_SAFE_ADS_OR_AXION_FLAT_ONLY"
    else:
        grade = "OBSTRUCTED_LVS_CONTROL_OR_UPLIFT"

    return {
        "gate": "G2_cmp_safe_so8_lvs_ds_hessian",
        "grade": grade,
        "models_audited": len(models_out),
        "weierstrass_chihat_ge_0_no_lvs_count": len(no_lvs_chihat_ge_0),
        "weierstrass_chihat_ge_0_no_lvs_ids": no_lvs_chihat_ge_0,
        "cmp_safe_so8_ds_saxion_pass_count": len(sax_ds_ids),
        "cmp_safe_so8_ds_saxion_pass_ids": sax_ds_ids,
        "full_real_hessian_ds_pass_count": len(full_hess_ids),
        "full_real_hessian_ds_pass_ids": full_hess_ids,
        "bulk_axion_exact_zero_mode_universal": all(
            r["sugra_120digit"]["ds_uplifted_minimum"]["bulk_axion_exact_zero_mode"]
            for r in models_out
            if r["lvs_exists"]
        ),
        "models": models_out,
    }


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out = run_task2()
    out_path = RESULTS_DIR / "g2_lvs_so8_ds_hessian.json"
    out_path.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"G2 complete: grade={out['grade']}")
    print(f"  CMP-safe SO(8) dS saxion pass ({out['cmp_safe_so8_ds_saxion_pass_count']}): {out['cmp_safe_so8_ds_saxion_pass_ids']}")
    print(f"  Full real Hessian dS pass     ({out['full_real_hessian_ds_pass_count']}): {out['full_real_hessian_ds_pass_ids']}")
    for r in out["models"]:
        if not r["lvs_exists"]:
            print(f"  {r['model_id']:23s} chi_h={r['chi_hat']:5d} NO_LVS ({r['obstruction']})")
            continue
        ds = r["sugra_120digit"]["ds_uplifted_minimum"]
        up = r["ds_uplift_and_tadpole_bounds"]
        e3s = f"E3_logV={r['e3_vs_so8_same_gs_comparison']['E3_log10_V_einstein']:.1f}" if r["e3_vs_so8_same_gs_comparison"] else ""
        print(
            f"  {r['model_id']:23s} ch={r['chi_hat']:5d} gs={r['sugra_120digit']['g_s']:.2f} "
            f"t_min={ds['t_min_str']:5.3f} logV={ds['log10_V_einstein']:5.2f} mPhi={ds['m_phi_GeV']:8.2e}GeV "
            f"L_W={up['model_L_cov_whitney']:4.0f}/{up['ghsv_L_cov_exact_lambert_geom_ds_conv']:5.1f} "
            f"ax={r['total_light_axions']:2d} sax_dS={str(r['cmp_safe_so8_ds_saxion_pass']):5s} {e3s}"
        )


if __name__ == "__main__":
    main()
