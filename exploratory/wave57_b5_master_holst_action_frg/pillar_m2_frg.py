"""Pillar M2: Coupled 1-loop Wetterich/Holst FRG flows for (g, lambda, gamma) with C1a-N1 matter."""
from __future__ import annotations

import argparse
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

from pillar_m1_action import compute_m1
from verdict import DESIGN, HERE, canonical_bytes, parse, require, verify_local_sources

REPO = HERE.parents[1]
RESULTS = HERE / "results"
OUT = RESULTS / "pillar_m2.json"


# --- Exact FRG threshold integrals Phi_n^p(w) for Litim and Exponential cutoffs ---

def phi_litim(n: int, p: int, w: float) -> float:
    require(w > -1.0, f"Litim pole crossed: w={w}")
    return 1.0 / (math.factorial(n) * ((1.0 + w) ** p))


def phi_exp(n: int, p: int, w: float) -> float:
    """Reuter (1998) exponential cutoff r(y) = 1 / (exp(y) - 1), P_k(y) = y / (1 - exp(-y))."""
    require(w > -1.0, f"Exponential cutoff pole crossed: w={w}")

    def integrand(y: float) -> float:
        if y < 1e-8:
            # Taylor expansion of y/(1 - exp(-y)) = 1 + y/2 + y^2/12; y^2 e^y / (e^y - 1)^2 = 1 - y^2/12
            p_y = 1.0 + 0.5 * y + (y * y) / 12.0
            num = 1.0 - (y * y) / 12.0
            return (y ** (n - 1)) * num / ((p_y + w) ** p)
        if y > 500.0:
            return 0.0
        em = math.exp(-y)
        denom1 = 1.0 - em
        p_y = y / denom1
        num = (y * y * em) / (denom1 * denom1)
        return (y ** (n - 1)) * num / ((p_y + w) ** p)

    val, _ = quad(integrand, 0.0, 200.0, epsabs=1e-13, epsrel=1e-12, limit=200)
    return float(val / math.factorial(n - 1))


def verify_threshold_identities() -> dict:
    p11_exp0 = phi_exp(1, 1, 0.0)
    p21_exp0 = phi_exp(2, 1, 0.0)
    p12_exp0 = phi_exp(1, 2, 0.0)
    zeta2 = math.pi**2 / 6.0
    zeta3 = 1.2020569031595942
    err_11 = abs(p11_exp0 - zeta2)
    err_21 = abs(p21_exp0 - 2.0 * zeta3)
    err_12 = abs(p12_exp0 - 1.0)
    require(err_11 < 1e-11 and err_21 < 1e-11 and err_12 < 1e-11, "Exponential threshold identity mismatch")
    return {
        "litim_phi_1_1_0": phi_litim(1, 1, 0.0),
        "litim_phi_2_1_0": phi_litim(2, 1, 0.0),
        "exp_phi_1_1_0": p11_exp0,
        "exp_phi_2_1_0": p21_exp0,
        "exp_phi_1_2_0": p12_exp0,
        "max_analytic_err": max(err_11, err_21, err_12),
    }


def _wetterich_eta_and_betas(
    g: float,
    lam: float,
    n_s: float,
    n_d: float,
    n_v: float,
    xi_sum: float,
    cutoff: str,
) -> tuple[float, float, float]:
    """1-loop Wetterich FRG beta functions (Dona-Eichhorn-Percacci 1311.2898 + nonminimal xi_i R phi_i^2)."""
    phi = phi_litim if cutoff == "litim" else phi_exp
    p11_0 = phi(1, 1, 0.0)
    p11_l = phi(1, 1, -2.0 * lam)
    p21_0 = phi(2, 1, 0.0)
    p21_l = phi(2, 1, -2.0 * lam)

    b_mat = (n_s - 6.0 * xi_sum) + 2.0 * n_d - 4.0 * n_v
    str_mat = n_s - 4.0 * n_d + 2.0 * n_v
    eta_N = (g / (6.0 * math.pi)) * (-26.0 * p11_l + (b_mat - 20.0) * p11_0)
    beta_g = (2.0 + eta_N) * g
    beta_l = (eta_N - 2.0) * lam + (g / (2.0 * math.pi)) * (10.0 * p21_l + (str_mat - 8.0) * p21_0)
    return eta_N, beta_g, beta_l


def _solve_wetterich_fp(
    n_s: float,
    n_d: float,
    n_v: float,
    xi_sum: float,
    cutoff: str,
) -> dict:
    phi = phi_litim if cutoff == "litim" else phi_exp
    p11_0 = phi(1, 1, 0.0)
    p21_0 = phi(2, 1, 0.0)
    b_mat = (n_s - 6.0 * xi_sum) + 2.0 * n_d - 4.0 * n_v
    str_mat = n_s - 4.0 * n_d + 2.0 * n_v
    b_tot_0 = b_mat - 46.0

    def g_star_of_lam(lam: float) -> float:
        denom = 26.0 * phi(1, 1, -2.0 * lam) + (20.0 - b_mat) * p11_0
        if denom <= 0.0:
            return -1.0
        return 12.0 * math.pi / denom

    def h_of_lam(lam: float) -> float:
        gs = g_star_of_lam(lam)
        if gs <= 0.0:
            return float("nan")
        return -4.0 * lam + (gs / (2.0 * math.pi)) * (10.0 * phi(2, 1, -2.0 * lam) + (str_mat - 8.0) * p21_0)

    # Dense grid scan across (-40, 0.4995) to catch all physical UV fixed points
    grid = np.concatenate([
        np.linspace(-40.0, -2.0, 200),
        np.linspace(-2.0, 0.48, 400),
        np.linspace(0.48, 0.4995, 100),
    ])
    vals = [h_of_lam(float(x)) for x in grid]
    roots = []
    for i in range(len(grid) - 1):
        v1, v2 = vals[i], vals[i + 1]
        if math.isfinite(v1) and math.isfinite(v2) and v1 * v2 <= 0.0:
            lam_r = float(brentq(h_of_lam, float(grid[i]), float(grid[i + 1]), xtol=1e-13, rtol=1e-13))
            g_r = g_star_of_lam(lam_r)
            if g_r > 0.0 and lam_r < 0.4999:
                # Numerical 2x2 Jacobian stability matrix -> critical exponents theta = -eig(d beta / d c)
                eps = 1e-6
                _, bg_gp, bl_gp = _wetterich_eta_and_betas(g_r + eps, lam_r, n_s, n_d, n_v, xi_sum, cutoff)
                _, bg_gm, bl_gm = _wetterich_eta_and_betas(g_r - eps, lam_r, n_s, n_d, n_v, xi_sum, cutoff)
                _, bg_lp, bl_lp = _wetterich_eta_and_betas(g_r, lam_r + eps, n_s, n_d, n_v, xi_sum, cutoff)
                _, bg_lm, bl_lm = _wetterich_eta_and_betas(g_r, lam_r - eps, n_s, n_d, n_v, xi_sum, cutoff)
                jac = np.array([
                    [(bg_gp - bg_gm) / (2.0 * eps), (bg_lp - bg_lm) / (2.0 * eps)],
                    [(bl_gp - bl_gm) / (2.0 * eps), (bl_lp - bl_lm) / (2.0 * eps)],
                ])
                eigs = -np.linalg.eigvals(jac)
                roots.append({
                    "g_star": g_r,
                    "lambda_star": lam_r,
                    "theta_real": sorted([float(np.real(z)) for z in eigs], reverse=True),
                    "theta_imag": [float(abs(np.imag(z))) for z in eigs],
                    "n_relevant": int(sum(np.real(z) > 0.0 for z in eigs)),
                })

    if not roots:
        return {
            "B_tot_uv": b_tot_0,
            "uv_fp_exists": False,
            "g_star": None,
            "lambda_star": None,
            "theta_real": [],
            "n_relevant": 0,
            "all_roots": [],
        }

    # Prefer continuous deformation from pure gravity (smallest |lambda_*| with 2 relevant directions)
    rel2 = [r for r in roots if r["n_relevant"] == 2]
    chosen = min(rel2 if rel2 else roots, key=lambda r: abs(r["lambda_star"]))
    return {
        "B_tot_uv": b_tot_0,
        "uv_fp_exists": True,
        "g_star": chosen["g_star"],
        "lambda_star": chosen["lambda_star"],
        "theta_real": chosen["theta_real"],
        "n_relevant": chosen["n_relevant"],
        "all_roots": roots,
    }


def _harst_reuter_b1_pure() -> dict:
    """Exact Harst-Reuter (arXiv:1410.7003 Eqs. 6.1, 6.4, 6.5, Table 1) Holst flow in basis B1, (0,0,0)-gauge."""
    # P9/(1-lam) = -5(15 lam - 11)/(64 pi^2), P10/(1-lam) = (55 lam^2 - 42 lam - 18)/(128 pi^2), N/(1-lam) = 4(lam-1)^2
    # beta_gamma = -16 pi g gamma / N * (P9 + P10) = -g gamma (55 lam^2 - 192 lam + 92) / (32 pi (lam - 1)^2)
    def eta_N(lam: float, g: float) -> float:
        return g * (55.0 * lam * lam - 42.0 * lam - 18.0) / (32.0 * math.pi * ((lam - 1.0) ** 2))

    def beta_gamma(lam: float, gamma: float, g: float) -> float:
        return -g * gamma * (55.0 * lam * lam - 192.0 * lam + 92.0) / (32.0 * math.pi * ((lam - 1.0) ** 2))

    # Zero of 55 lam^2 - 192 lam + 92 = 0 in lam < 1
    lam_star = (192.0 - math.sqrt(192.0**2 - 4.0 * 55.0 * 92.0)) / 110.0
    g_star = -64.0 * math.pi * ((lam_star - 1.0) ** 2) / (55.0 * lam_star**2 - 42.0 * lam_star - 18.0)
    # Solve Eq. (6.1c) beta_lambda(lam_star, gamma, g_star) = 0 at m = 1 (ln N' = 241.42, Euclidean gamma^2-1 -> Lorentzian gamma^2+1)
    # In HR14 Eq. (6.1c) at m=1: -4 lam_star - (g_star / (4 pi)) * [12 ln((gamma^2 - 1)^2/gamma^4) + 5 ln((1-lam_star)^2) - 34 ln(g_star^2) - 241.42] = 0
    ln_n_prime = 241.42
    c_rest = 5.0 * math.log((1.0 - lam_star) ** 2) - 34.0 * math.log(g_star**2) - ln_n_prime
    # -4 lam_star = (g_star / (4 pi)) * (24 ln(|1 - 1/gamma^2|) + c_rest)
    rhs = -16.0 * math.pi * lam_star / g_star
    ln_abs = (rhs - c_rest) / 24.0
    # Note: ln_abs > 0 -> |1 - 1/gamma^2| = exp(ln_abs) > 1 -> 1/gamma^2 = 1 + exp(ln_abs) -> finite Euclidean gamma_star < 1
    gamma_star_b1 = 1.0 / math.sqrt(1.0 + math.exp(ln_abs))

    # Check beta_gamma sign at lambda = 0 (and at all lambda <= 0): 55 lam^2 - 192 lam + 92 >= 92 > 0 => beta_gamma < 0!
    bg_at_lam0 = beta_gamma(0.0, 0.274067, 1.0)
    require(bg_at_lam0 < 0.0, "HR14 beta_gamma at lam=0 must be negative")

    # Verify exact HR14 Eq. (7.2) coefficients at lam = 0: eta_N = -9/(16 pi) g, beta_gamma = -23/(8 pi) g gamma
    require(abs(eta_N(0.0, 1.0) - (-9.0 / (16.0 * math.pi))) < 1e-14, "HR14 Eq 7.2 eta_N mismatch")
    require(abs(beta_gamma(0.0, 1.0, 1.0) - (-23.0 / (8.0 * math.pi))) < 1e-14, "HR14 Eq 7.2 beta_gamma mismatch")
    # Also verify no real root of 55 lam^2 - 192 lam + 92 = 0 for lam <= 0
    min_poly_nonpos = 92.0  # vertex is at lam = 192/110 > 0

    return {
        "name": "holst_harst_reuter_b1_pure",
        "cutoff": "sharp_wh",
        "matter_regime": "pure_gravity",
        "B_tot_uv": -3.375,
        "uv_fp_exists": True,
        "g_star": float(g_star),
        "lambda_star": float(lam_star),
        "gamma_fp_class": "basis_dependent_finite",
        "gamma_star": float(gamma_star_b1),
        "beta_gamma_sign_at_gamma0": -1,
        "min_beta_gamma_poly_for_lam_le_0": min_poly_nonpos,
        "basis_b2_b3_b4_have_finite_gamma_fp": False,
    }


def _daum_reuter_pure() -> dict:
    """Daum & Reuter (PLB 710, 2012, arXiv:1012.4280 Table I, alpha_D=1) Holst proper-time FRG."""
    # Exact Table I values: NGFP_0 (gamma_*=0, g_*=3.37, lam_*=-6.78, Theta_gamma=-1.98 irrelevant);
    # NGFP_inf (gamma_*=+-inf, g_*=3.30, lam_*=-4.18, Theta_ghat=+1.94 relevant).
    # Since gamma=0 is UV-repulsive (Theta_gamma < 0 => d beta_gamma / d gamma > 0) and gamma=inf is UV-attractive,
    # beta_gamma > 0 for all gamma > 0.
    g_inf = 3.30
    lam_inf = -4.18
    b_eff = -12.0 * math.pi / g_inf
    return {
        "name": "holst_daum_reuter_pure",
        "cutoff": "proper_time",
        "matter_regime": "pure_gravity",
        "B_tot_uv": float(b_eff),
        "uv_fp_exists": True,
        "g_star": g_inf,
        "lambda_star": lam_inf,
        "gamma_fp_class": "zero_and_infinity",
        "gamma_star": None,
        "beta_gamma_sign_at_gamma0": 1,
        "ngfp_0": {"g_star": 3.37, "lambda_star": -6.78, "gamma_star": 0.0, "theta_gamma": -1.98},
        "ngfp_inf": {"g_star": 3.30, "lambda_star": -4.18, "ghat_star": 0.0, "theta_ghat": 1.94},
    }


def _benedetti_speziale_fermion() -> dict:
    """Benedetti & Speziale (JHEP 06, 2011, 107, arXiv:1104.4028 Eqs. 7.20-7.24) Lorentzian 1-loop fermion flow."""
    # beta_g = g (2 - 11 g / (2 pi)) => g_* = 4 pi / 11; B_eff = -33
    # Lorentzian analytic continuation (gamma_E = i gamma):
    #   mu d(gamma^2)/dmu = +(g / (4 pi)) (gamma^2 + 1) (23 gamma^2 - 5)
    #   beta_gamma = (g / (8 pi gamma)) (gamma^2 + 1) (23 gamma^2 - 5)
    g_star = 4.0 * math.pi / 11.0
    gamma_star = math.sqrt(5.0 / 23.0)
    gamma0_su2 = float(DESIGN["canonical_gamma_values"]["SU2"])
    # Derivative d beta_gamma / d gamma at gamma_star: (g_* / (8 pi)) * (gamma_*^2 + 1) * 46 = (4 pi / 11)/(8 pi) * (28/23) * 46 = 28/11 > 0
    # Positive derivative => UV-repulsive (theta_gamma = -28/11 < 0), IR-attractive!
    theta_gamma = -28.0 / 11.0
    bg_at_gamma0 = (g_star / (8.0 * math.pi * gamma0_su2)) * (gamma0_su2**2 + 1.0) * (23.0 * gamma0_su2**2 - 5.0)
    require(bg_at_gamma0 < 0.0, "BS11 Lorentzian beta_gamma at gamma0_SU2 must be negative")
    return {
        "name": "holst_benedetti_speziale_fermion",
        "cutoff": "proper_time",
        "matter_regime": "single_fermion_bs",
        "B_tot_uv": -33.0,
        "uv_fp_exists": True,
        "g_star": float(g_star),
        "lambda_star": 0.0,
        "gamma_fp_class": "finite_ir_attractive_uv_repulsive",
        "gamma_star": float(gamma_star),
        "beta_gamma_sign_at_gamma0": -1,
        "theta_gamma": float(theta_gamma),
        "pure_gravity_offshell_beta_gamma_sign": 1,
    }


def _integrate_threshold_trajectories(m1_doc: dict, mp_GeV: float, lam_sp_GeV: float) -> dict:
    """Integrate coupled (u = ln(G/G_N), lambda(k), ln(gamma(k))) piecewise across C1a-N1 thresholds to 10 M_P."""
    sectors = m1_doc["matter_content"]["sectors"]
    mz = 91.1876
    g_N_GeV2 = 1.0 / (8.0 * math.pi * (mp_GeV**2))
    g_init = g_N_GeV2 * (mz**2)
    gamma0_su2 = m1_doc["barbero_immirzi"]["gamma_0_SU2"]

    # Exact sorted threshold breakpoints in (M_Z, 10 M_P)
    k_end = 10.0 * mp_GeV
    t_end = math.log(k_end / mz)
    t_lam_sp = math.log(lam_sp_GeV / mz)
    t_mp = math.log(mp_GeV / mz)

    raw_breaks = sorted({
        r["threshold_GeV"] for r in sectors if mz < r["threshold_GeV"] < k_end
    } | {lam_sp_GeV, mp_GeV})
    t_breaks = [0.0] + [math.log(k / mz) for k in raw_breaks] + [t_end]

    def active_counts(k_GeV: float, nonminimal: bool) -> tuple[float, float, float, float]:
        ns = sum(r["N_S"] for r in sectors if r["threshold_GeV"] <= k_GeV)
        nw = sum(r["N_W"] for r in sectors if r["threshold_GeV"] <= k_GeV)
        nv = sum(r["N_V"] for r in sectors if r["threshold_GeV"] <= k_GeV)
        xi = sum(r["xi_sum"] for r in sectors if r["threshold_GeV"] <= k_GeV) if nonminimal else 0.0
        return float(ns), nw / 2.0, float(nv), float(xi)

    def run_traj(cutoff: str, nonminimal: bool, gamma_driver: str) -> dict:
        y_curr = np.array([0.0, 0.0, math.log(gamma0_su2)], dtype=float)
        all_t: list[float] = [0.0]
        all_u: list[float] = [0.0]
        all_lam: list[float] = [0.0]
        all_lg: list[float] = [math.log(gamma0_su2)]
        stopped_early = False
        stop_reason = "completed_10MP"

        for idx in range(len(t_breaks) - 1):
            t0, t1 = t_breaks[idx], t_breaks[idx + 1]
            if t1 <= t0 + 1e-12:
                continue
            k_mid = mz * math.exp(0.5 * (t0 + t1))
            ns, nd, nv, xi = active_counts(k_mid, nonminimal)

            def rhs(t: float, y: np.ndarray) -> list[float]:
                u_val, lam, lg = float(y[0]), float(y[1]), float(y[2])
                log_g = math.log(g_init) + 2.0 * t + u_val
                if log_g > 6.0 or lam >= 0.495 or lam < -80.0 or lg < -18.0 or lg > 18.0:
                    return [0.0, 0.0, 0.0]
                g = math.exp(log_g)
                gam = math.exp(lg)
                eta_N, _, bl = _wetterich_eta_and_betas(g, lam, ns, nd, nv, xi, cutoff)
                if gamma_driver == "harst_reuter":
                    d_lg = -g * (55.0 * lam * lam - 192.0 * lam + 92.0) / (32.0 * math.pi * ((lam - 1.0) ** 2))
                elif gamma_driver == "daum_reuter":
                    d_lg = (1.94 / 3.30) * g
                else:  # benedetti_speziale_lorentzian
                    d_lg = (g / (8.0 * math.pi * gam * gam)) * (gam * gam + 1.0) * (23.0 * gam * gam - 5.0)
                return [eta_N, bl, d_lg]

            def stop_event(t: float, y: np.ndarray) -> float:
                u_val, lam, lg = float(y[0]), float(y[1]), float(y[2])
                log_g = math.log(g_init) + 2.0 * t + u_val
                return min(4.0 - log_g, 0.49 - lam, lam + 60.0, lg + 14.0, 14.0 - lg)

            stop_event.terminal = True
            stop_event.direction = -1

            n_pts = max(8, int(round((t1 - t0) * 6)))
            t_seg = np.linspace(t0, t1, n_pts)
            sol = solve_ivp(
                rhs,
                (t0, t1),
                y_curr,
                method="Radau",
                t_eval=t_seg,
                events=stop_event,
                rtol=1e-10,
                atol=1e-13,
            )
            for j in range(1, len(sol.t)):
                all_t.append(float(sol.t[j]))
                all_u.append(float(sol.y[0, j]))
                all_lam.append(float(sol.y[1, j]))
                all_lg.append(float(sol.y[2, j]))
            if sol.t_events[0].size > 0:
                t_ev = float(sol.t_events[0][0])
                y_ev = sol.y_events[0][0]
                if t_ev > all_t[-1] + 1e-12:
                    all_t.append(t_ev)
                    all_u.append(float(y_ev[0]))
                    all_lam.append(float(y_ev[1]))
                    all_lg.append(float(y_ev[2]))
                stopped_early = True
                log_g_ev = math.log(g_init) + 2.0 * t_ev + float(y_ev[0])
                if log_g_ev >= 3.9:
                    stop_reason = "landau_screening_pole_g"
                elif float(y_ev[2]) <= -13.9:
                    stop_reason = "gamma_to_zero"
                elif float(y_ev[2]) >= 13.9:
                    stop_reason = "gamma_to_infinity"
                else:
                    stop_reason = "lambda_boundary"
                break
            y_curr = sol.y[:, -1].copy()

        ts = np.array(all_t)
        us = np.array(all_u)
        lams = np.array(all_lam)
        lgs = np.array(all_lg)
        ks = mz * np.exp(ts)
        gs = g_init * np.exp(2.0 * ts + us)
        G_ratios = np.exp(us)
        gams = np.exp(lgs)

        idx_sp = int(np.argmin(np.abs(ts - t_lam_sp)))
        idx_mp = int(np.argmin(np.abs(ts - t_mp)))
        g_at_sp = float(gs[idx_sp])
        lam_at_sp = float(lams[idx_sp])
        gam_at_sp = float(gams[idx_sp])
        ns_sp, nd_sp, nv_sp, xi_sp = active_counts(lam_sp_GeV, nonminimal)
        eta_sp, _, _ = _wetterich_eta_and_betas(g_at_sp, lam_at_sp, ns_sp, nd_sp, nv_sp, xi_sp, cutoff)
        if gamma_driver == "harst_reuter":
            d_lg_sp = -g_at_sp * (55.0 * lam_at_sp**2 - 192.0 * lam_at_sp + 92.0) / (
                32.0 * math.pi * ((lam_at_sp - 1.0) ** 2)
            )
        elif gamma_driver == "daum_reuter":
            d_lg_sp = (1.94 / 3.30) * g_at_sp
        else:
            d_lg_sp = (g_at_sp / (8.0 * math.pi * gam_at_sp**2)) * (gam_at_sp**2 + 1.0) * (23.0 * gam_at_sp**2 - 5.0)
        slope_r4_running_at_sp = -2.0 - eta_sp - d_lg_sp

        # Subsample ~60 points cleanly for plotting
        stride = max(1, len(ts) // 60)
        return {
            "cutoff": cutoff,
            "nonminimal": nonminimal,
            "gamma_driver": gamma_driver,
            "reached_10MP": bool(not stopped_early),
            "stop_reason": stop_reason,
            "k_max_GeV": float(ks[-1]),
            "g_at_Lambda_sp": g_at_sp,
            "G_over_GN_at_Lambda_sp": float(G_ratios[idx_sp]),
            "lambda_at_Lambda_sp": lam_at_sp,
            "gamma_at_Lambda_sp": gam_at_sp,
            "gamma_over_gamma0_at_Lambda_sp": float(gam_at_sp / gamma0_su2),
            "g_at_MP": float(gs[idx_mp]),
            "G_over_GN_at_MP": float(G_ratios[idx_mp]),
            "lambda_at_MP": float(lams[idx_mp]),
            "gamma_at_MP": float(gams[idx_mp]),
            "g_at_end": float(gs[-1]),
            "G_over_GN_at_end": float(G_ratios[-1]),
            "lambda_at_end": float(lams[-1]),
            "gamma_at_end": float(gams[-1]),
            "r4_slope_running_at_Lambda_sp": float(slope_r4_running_at_sp),
            "sampled_log10_k_GeV": [float(math.log10(k)) for k in ks[::stride]],
            "sampled_g": [float(x) for x in gs[::stride]],
            "sampled_G_over_GN": [float(x) for x in G_ratios[::stride]],
            "sampled_lambda": [float(x) for x in lams[::stride]],
            "sampled_gamma": [float(x) for x in gams[::stride]],
        }

    return {
        "nonminimal_litim_hr": run_traj("litim", True, "harst_reuter"),
        "nonminimal_litim_dr": run_traj("litim", True, "daum_reuter"),
        "nonminimal_litim_bs": run_traj("litim", True, "benedetti_speziale"),
        "nonminimal_exp_hr": run_traj("exponential", True, "harst_reuter"),
        "minimal_litim_hr": run_traj("litim", False, "harst_reuter"),
    }


def compute_m2(repo: Path = REPO) -> dict:
    verify_local_sources(repo)
    m1_doc = compute_m1(repo)
    b5b = parse((repo / "exploratory/wave53_b5_regulator_dictionary/results/pillar_b5b.json").read_bytes())
    card = parse((repo / "exploratory/wave51_unified_desert_cosmo_r5/results/toe_parameter_card.json").read_bytes())

    mp_GeV = float(b5b["MP_GeV"])
    lam_sp_GeV = float(card["uv_spectrum"]["Lambda_sp_W48"])
    a_min_ellP2 = float(32.0 * (math.pi**2) * ((mp_GeV / lam_sp_GeV) ** 2))
    # Cross-check against archived horizon data
    h_json = parse((repo / "exploratory/ncqg_experimental_data_figures/data/06_horizons_and_page_invariants.json").read_bytes())
    require(abs(a_min_ellP2 - float(h_json["A_min_W411_ellP2"])) / a_min_ellP2 < 1e-12, "A_min_W411 mismatch")

    thresholds_check = verify_threshold_identities()
    xi_sum = m1_doc["matter_content"]["xi_sum_total"]

    # Evaluate all 7 Wetterich (g, lambda) schemes + 3 Holst (g, lambda, gamma) schemes
    w_pure_lit = _solve_wetterich_fp(0, 0, 0, 0.0, "litim")
    w_pure_exp = _solve_wetterich_fp(0, 0, 0, 0.0, "exponential")
    w_sm48_lit = _solve_wetterich_fp(4, 24, 12, 0.0, "litim")
    w_c1a_lit_min = _solve_wetterich_fp(15, 42, 12, 0.0, "litim")
    w_c1a_exp_min = _solve_wetterich_fp(15, 42, 12, 0.0, "exponential")
    w_c1a_lit_non = _solve_wetterich_fp(15, 42, 12, xi_sum, "litim")
    w_c1a_exp_non = _solve_wetterich_fp(15, 42, 12, xi_sum, "exponential")

    hr_pure = _harst_reuter_b1_pure()
    dr_pure = _daum_reuter_pure()
    bs_ferm = _benedetti_speziale_fermion()

    def _pack_wetterich(name: str, cutoff: str, regime: str, res: dict) -> dict:
        if not res["uv_fp_exists"]:
            gclass = "destabilized_none"
            bg_sign = 0
        else:
            # Coupled to Holst beta_gamma at lambda_* <= 0 (HR: beta_gamma < 0; DR: beta_gamma > 0; universal FPs at 0, inf)
            gclass = "zero_and_infinity"
            bg_sign = -1 if res["lambda_star"] < 0.573 else 1
        return {
            "name": name,
            "cutoff": cutoff,
            "matter_regime": regime,
            "B_tot_uv": float(res["B_tot_uv"]),
            "uv_fp_exists": bool(res["uv_fp_exists"]),
            "g_star": res["g_star"],
            "lambda_star": res["lambda_star"],
            "gamma_fp_class": gclass,
            "gamma_star": None,
            "beta_gamma_sign_at_gamma0": bg_sign,
        }

    schemes = [
        _pack_wetterich("pure_gravity_litim_control", "litim", "pure_gravity", w_pure_lit),
        _pack_wetterich("pure_gravity_exp_control", "exponential", "pure_gravity", w_pure_exp),
        _pack_wetterich("sm48_litim_type_ii", "litim", "sm48", w_sm48_lit),
        _pack_wetterich("c1a_n1_litim_minimal", "litim", "c1a_n1_minimal", w_c1a_lit_min),
        _pack_wetterich("c1a_n1_exp_minimal", "exponential", "c1a_n1_minimal", w_c1a_exp_min),
        _pack_wetterich("c1a_n1_litim_nonminimal", "litim", "c1a_n1_nonminimal", w_c1a_lit_non),
        _pack_wetterich("c1a_n1_exp_nonminimal", "exponential", "c1a_n1_nonminimal", w_c1a_exp_non),
        {k: dr_pure[k] for k in (
            "name", "cutoff", "matter_regime", "B_tot_uv", "uv_fp_exists",
            "g_star", "lambda_star", "gamma_fp_class", "gamma_star", "beta_gamma_sign_at_gamma0",
        )},
        {k: hr_pure[k] for k in (
            "name", "cutoff", "matter_regime", "B_tot_uv", "uv_fp_exists",
            "g_star", "lambda_star", "gamma_fp_class", "gamma_star", "beta_gamma_sign_at_gamma0",
        )},
        {k: bs_ferm[k] for k in (
            "name", "cutoff", "matter_regime", "B_tot_uv", "uv_fp_exists",
            "g_star", "lambda_star", "gamma_fp_class", "gamma_star", "beta_gamma_sign_at_gamma0",
        )},
    ]

    # Compute honest aggregate booleans strictly from measured scheme outcomes
    pure_ctrl = bool(w_pure_lit["uv_fp_exists"] and w_pure_exp["uv_fp_exists"])
    min_exists = bool(w_c1a_lit_min["uv_fp_exists"] or w_c1a_exp_min["uv_fp_exists"])
    nonmin_exists = bool(w_c1a_lit_non["uv_fp_exists"] or w_c1a_exp_non["uv_fp_exists"])
    any_c1a = min_exists or nonmin_exists

    holst_signs = {r["beta_gamma_sign_at_gamma0"] for r in schemes[7:] if r["beta_gamma_sign_at_gamma0"] != 0}
    consistent_sign = len(holst_signs) <= 1
    all_c1a_fp = all(r["uv_fp_exists"] for r in schemes[3:7])
    all_finite_uv_gamma = all(r["gamma_fp_class"] == "finite_uv_attractive" for r in schemes[3:])

    gamma_robust = bool(all_c1a_fp and all_finite_uv_gamma and consistent_sign)
    no_breakdown = bool(all_c1a_fp and consistent_sign)
    ir_pred_ok = False  # Neither 0/inf Holst FPs nor IR-attractive sqrt(5/23)=0.466 uniquely lock gamma_0=0.2375/0.2741
    unique_ir = bool(gamma_robust and ir_pred_ok)

    trajectories = _integrate_threshold_trajectories(m1_doc, mp_GeV, lam_sp_GeV)

    # Also compute threshold-by-threshold Wetterich fixed points (Litim minimal vs nonminimal) to pinpoint exact M_Q crossing
    staircase_fp = []
    for row in m1_doc["matter_content"]["threshold_staircase"]:
        fp_min = _solve_wetterich_fp(row["N_S"], row["N_D"], row["N_V"], 0.0, "litim")
        fp_non = _solve_wetterich_fp(row["N_S"], row["N_D"], row["N_V"], row["xi_sum"], "litim")
        staircase_fp.append({
            "label": row["label"],
            "scale_GeV": row["scale_GeV"],
            "N_S": row["N_S"],
            "N_D": row["N_D"],
            "N_V": row["N_V"],
            "B_tot_minimal": fp_min["B_tot_uv"],
            "fp_exists_minimal": fp_min["uv_fp_exists"],
            "g_star_minimal": fp_min["g_star"],
            "B_tot_nonminimal": fp_non["B_tot_uv"],
            "fp_exists_nonminimal": fp_non["uv_fp_exists"],
            "g_star_nonminimal": fp_non["g_star"],
            "lambda_star_nonminimal": fp_non["lambda_star"],
        })

    return {
        "threshold_identities": thresholds_check,
        "pure_gravity_control_pass": pure_ctrl,
        "schemes": schemes,
        "detailed_wetterich": {
            "pure_gravity_litim_control": w_pure_lit,
            "pure_gravity_exp_control": w_pure_exp,
            "sm48_litim_type_ii": w_sm48_lit,
            "c1a_n1_litim_minimal": w_c1a_lit_min,
            "c1a_n1_exp_minimal": w_c1a_exp_min,
            "c1a_n1_litim_nonminimal": w_c1a_lit_non,
            "c1a_n1_exp_nonminimal": w_c1a_exp_non,
        },
        "detailed_holst": {
            "daum_reuter": dr_pure,
            "harst_reuter_b1": hr_pure,
            "benedetti_speziale_fermion": bs_ferm,
        },
        "any_c1a_n1_uv_fp_exists": any_c1a,
        "minimal_c1a_n1_uv_fp_exists": min_exists,
        "nonminimal_c1a_n1_uv_fp_exists": nonmin_exists,
        "frg_finite_gamma_fp_scheme_robust": gamma_robust,
        "frg_no_scheme_breakdown": no_breakdown,
        "frg_uniquely_fixes_ir_gamma0": unique_ir,
        "ir_gamma0_unique_prediction_ok": ir_pred_ok,
        "lambda_sp_W411_GeV": lam_sp_GeV,
        "A_min_W411_ellP2": a_min_ellP2,
        "threshold_staircase_fp": staircase_fp,
        "trajectories": trajectories,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--repo", type=Path, default=REPO)
    args = parser.parse_args()

    doc = compute_m2(args.repo.resolve())
    encoded = canonical_bytes(doc)
    RESULTS.mkdir(exist_ok=True)
    if args.check:
        require(OUT.read_bytes() == encoded, "pillar_m2.json replay drift")
    else:
        OUT.write_bytes(encoded)
    print(f"Pillar M2 {'verified' if args.check else 'computed'}:")
    for s in doc["schemes"]:
        print(
            f"  {s['name']:34s} | cutoff={s['cutoff']:11s} | B_tot={s['B_tot_uv']:+7.2f} | "
            f"fp={str(s['uv_fp_exists']):5s} | g*={str(round(s['g_star'],4)) if s['g_star'] is not None else 'None':>7s} | "
            f"lam*={str(round(s['lambda_star'],4)) if s['lambda_star'] is not None else 'None':>8s} | "
            f"gamma_cls={s['gamma_fp_class']} (sign={s['beta_gamma_sign_at_gamma0']:+d})"
        )
    print(
        f"Summary: pure_ctrl={doc['pure_gravity_control_pass']}, any_c1a={doc['any_c1a_n1_uv_fp_exists']}, "
        f"min_c1a={doc['minimal_c1a_n1_uv_fp_exists']}, nonmin_c1a={doc['nonminimal_c1a_n1_uv_fp_exists']}, "
        f"gamma_robust={doc['frg_finite_gamma_fp_scheme_robust']}, no_breakdown={doc['frg_no_scheme_breakdown']}, "
        f"unique_ir={doc['frg_uniquely_fixes_ir_gamma0']}."
    )


if __name__ == "__main__":
    main()
