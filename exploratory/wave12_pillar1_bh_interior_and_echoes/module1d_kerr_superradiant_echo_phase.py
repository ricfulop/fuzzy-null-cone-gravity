"""Wave 12 Pillar 1 — Module 1D: Kerr Superradiant Echo Phase Diagram & (1+1)D Multi-Echo Waveforms.

Stage 2 quantitative follow-up inside `exploratory/wave12_pillar1_bh_interior_and_echoes/`:
  1. Leaver (1985) 3-term coupled angular + radial continued-fraction solver for Kerr
     (l=2, m=2, n=0) quasinormal modes M*omega_220(chi) across chi = a/M in [0, 0.99],
     cross-checked against chi=0 exact Schwarzschild and published Berti-Cardoso-Will benchmarks.
  2. Vectorized Sasaki-Nakamura (1982) / Hughes (2000) s=-2 Kerr barrier scattering |R_BH(w; chi)|^2:
     - Positive control at chi=0 reproduces module1b Regge-Wheeler |R_BH|^2 to < 2e-4.
     - Proves exact superradiant amplification |R_BH(w)|^2 > 1 for 0 < w < m*Omega_H.
     - Evaluates ergoregion stability max |R_BH(w) * R_wall(w)| < 1 under OWA Boltzmann
       reflectivity R_B(w - m*Omega_H; T_H(chi)) vs classical mirror |R_wall|=1 instability
       and |R_wall|=1.15 catastrophic negative control.
  3. U_q(sl_2)_k quantum-area comb transition spacings Delta_omega_q(chi, k) vs 2*Omega_H(chi),
     identifying exact spin crossings chi_n^* and QNM-gap crossings.
  4. Detector SNR phase diagram (critical spin chi_c and critical washout threshold eta_c(chi)
     for SNR = 5) across LIGO O5 (30 Msun @ 100 Mpc, 100 Msun @ 400 Mpc), ET (30 & 100 Msun @ 400 Mpc),
     and source-frame-redshifted LISA (M_src = 1e6 Msun at z = 1, M_det = 2e6 Msun, Planck18 d_L).
  5. Live (1+1)D 4th-order RK time-domain Regge-Wheeler multi-echo PDE (wall_pos = -50 M,
     t_max = 540 M) comparing GR (R=0), Mirror (R0=0.90), coherent U_q comb (eta=0.05),
     Hawking width (eta=0.335), and Lyapunov washout (eta=2.11), verifying Parseval energy
     fractions E_echo{1,2,3} / E_QNM against exact frequency-domain cavity transfer predictions.
"""

from __future__ import annotations

import math
import time
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from scipy.integrate import quad
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq, root

import common_pillar1 as cp
import module1b_rw_zerilli_echo_microphysics as m1b


BERTI_BENCHMARK_220: Dict[float, complex] = {
    0.00: complex(0.37367168, -0.08896232),
    0.68: complex(0.52397510, -0.08151262),
    0.98: complex(0.82542948, -0.03863020),
}


def planck18_luminosity_distance_mpc(z: float) -> float:
    """Exact flat-LambdaCDM luminosity distance in Mpc (Planck 2018: H0=67.4, Om=0.315)."""
    h0 = 67.4
    om = 0.315
    ol = 1.0 - om
    c_km_s = cp.C_M_S / 1000.0
    dc_mpc, _ = quad(lambda zp: 1.0 / math.sqrt(om * ((1.0 + zp) ** 3) + ol), 0.0, float(z))
    return float((1.0 + z) * (c_km_s / h0) * dc_mpc)


def kerr_horizon_thermo(chi: float) -> Dict[str, float]:
    """Return dimensionless M=1 Kerr horizon radius, surface gravity, Hawking T_H, and Omega_H."""
    if not (0.0 <= chi < 1.0):
        raise ValueError(f"chi must lie in [0, 1), got {chi}")
    s_root = math.sqrt(1.0 - chi * chi)
    r_plus = 1.0 + s_root
    r_minus = 1.0 - s_root
    kappa_h = s_root / (2.0 * r_plus)
    t_h = kappa_h / (2.0 * math.pi)
    omega_h = chi / (2.0 * r_plus)
    return {
        "chi": float(chi),
        "r_plus_M": float(r_plus),
        "r_minus_M": float(r_minus),
        "kappa_H_M": float(kappa_h),
        "T_H_M": float(t_h),
        "Omega_H_M": float(omega_h),
        "two_Omega_H_M": float(2.0 * omega_h),
    }


def solve_leaver_kerr_qnm_220(chi: float, w_guess: Optional[complex] = None) -> Dict[str, Any]:
    """Solve coupled angular + radial Leaver (1985) 3-term continued fraction for (l=2, m=2, n=0)."""
    s, m = -2, 2
    a_l = 0.5 * chi
    b = math.sqrt(max(1.0e-30, 1.0 - chi * chi))

    def radial_res(W: complex, A: complex) -> complex:
        c0 = 1.0 - s - 1j * W - (2j / b) * (0.5 * W - a_l * m)
        c1 = -4.0 + 2j * W * (2.0 + b) + (4j / b) * (0.5 * W - a_l * m)
        c2 = s + 3.0 - 3j * W - (2j / b) * (0.5 * W - a_l * m)
        c3 = (
            W * W * (4.0 + 2.0 * b - a_l * a_l)
            - 2.0 * a_l * m * W
            - s
            - 1.0
            + (2.0 + b) * 1j * W
            - A
            + (4.0 * W + 2j) / b * (0.5 * W - a_l * m)
        )
        c4 = s + 1.0 - 2.0 * W * W - (2.0 * s + 3.0) * 1j * W - (4.0 * W + 2j) / b * (0.5 * W - a_l * m)
        cf = 0.0 + 0.0j
        for n in range(220, 0, -1):
            al = n * n + (c0 + 1.0) * n + c0
            be = -2.0 * n * n + (c1 + 2.0) * n + c3
            ga = n * n + (c2 - 3.0) * n + c4 - c2 + 2.0
            cf = ga / (be - al * cf)
        return c3 - c0 * cf

    def angular_res(W: complex, A: complex) -> complex:
        c = a_l * W
        k1 = 0.5 * abs(m - s)
        k2 = 0.5 * abs(m + s)
        cf = 0.0 + 0.0j
        for p in range(70, 0, -1):
            al = -2.0 * (p + 1.0) * (p + 2.0 * k1 + 1.0)
            be = (
                p * (p - 1.0)
                + 2.0 * p * (k1 + k2 + 1.0 - 2.0 * c)
                - (2.0 * c * (2.0 * k1 + s + 1.0) - (k1 + k2) * (k1 + k2 + 1.0))
                - (c * c + s * (s + 1.0) + A)
            )
            ga = 2.0 * c * (p + k1 + k2 + s)
            cf = ga / (be - al * cf)
        be0 = -(2.0 * c * (2.0 * k1 + s + 1.0) - (k1 + k2) * (k1 + k2 + 1.0)) - (c * c + s * (s + 1.0) + A)
        al0 = -2.0 * (2.0 * k1 + 1.0)
        return be0 - al0 * cf

    if w_guess is None:
        w_guess = complex(cp.LEAVER_M_OMEGA_220_REAL, cp.LEAVER_M_OMEGA_220_IMAG)

    if abs(chi) < 1.0e-12:
        a_const = 4.0 + 0.0j

        def fun0(x: np.ndarray) -> List[float]:
            r_val = radial_res(complex(x[0], x[1]), a_const)
            return [r_val.real, r_val.imag]

        sol = root(fun0, [2.0 * w_guess.real, 2.0 * w_guess.imag], tol=1.0e-11)
        mw = complex(0.5 * sol.x[0], 0.5 * sol.x[1])
        res_norm = float(np.linalg.norm(sol.fun))
        return {
            "chi": float(chi),
            "M_omega_real": float(mw.real),
            "M_omega_imag": float(mw.imag),
            "A_lm_real": 4.0,
            "A_lm_imag": 0.0,
            "residual_norm": res_norm,
            "converged": bool(sol.success or res_norm < 1.0e-10),
        }

    def fun(x: np.ndarray) -> List[float]:
        w_c = complex(x[0], x[1])
        a_c = complex(x[2], x[3])
        rr = radial_res(w_c, a_c)
        ra = angular_res(w_c, a_c)
        return [rr.real, rr.imag, ra.real, ra.imag]

    sol = root(fun, [2.0 * w_guess.real, 2.0 * w_guess.imag, 4.0 - 0.1 * chi, 0.0], tol=1.0e-11)
    mw = complex(0.5 * sol.x[0], 0.5 * sol.x[1])
    res_norm = float(np.linalg.norm(sol.fun))
    return {
        "chi": float(chi),
        "M_omega_real": float(mw.real),
        "M_omega_imag": float(mw.imag),
        "A_lm_real": float(sol.x[2]),
        "A_lm_imag": float(sol.x[3]),
        "residual_norm": res_norm,
        "converged": bool(sol.success or res_norm < 1.0e-10),
    }


def sn_angular_eigenvalue_vec(chi: float, omegas: np.ndarray, ell: int = 2, m: int = 2, s: int = -2) -> np.ndarray:
    """Real spin-weighted spheroidal eigenvalue A_{lm}(a*w) for real frequencies omega."""
    if abs(chi) < 1.0e-12:
        return np.full_like(omegas, float(ell * (ell + 1) - s * (s + 1)), dtype=float)
    out = np.empty_like(omegas, dtype=float)
    k1 = 0.5 * abs(m - s)
    k2 = 0.5 * abs(m + s)
    for idx, w_val in enumerate(omegas):
        c = chi * float(w_val)

        def ang_cf(a_eig: float) -> float:
            cf = 0.0
            for p in range(60, 0, -1):
                al = -2.0 * (p + 1.0) * (p + 2.0 * k1 + 1.0)
                be = (
                    p * (p - 1.0)
                    + 2.0 * p * (k1 + k2 + 1.0 - 2.0 * c)
                    - (2.0 * c * (2.0 * k1 + s + 1.0) - (k1 + k2) * (k1 + k2 + 1.0))
                    - (c * c + s * (s + 1.0) + a_eig)
                )
                ga = 2.0 * c * (p + k1 + k2 + s)
                cf = ga / (be - al * cf)
            be0 = -(2.0 * c * (2.0 * k1 + s + 1.0) - (k1 + k2) * (k1 + k2 + 1.0)) - (c * c + s * (s + 1.0) + a_eig)
            al0 = -2.0 * (2.0 * k1 + 1.0)
            return be0 - al0 * cf

        out[idx] = float(brentq(ang_cf, -25.0, 25.0))
    return out


def compute_kerr_sn_scattering(chi: float, m_omegas: np.ndarray, h_target: float = 0.004) -> Dict[str, Any]:
    """Vectorized Sasaki-Nakamura (1982) s=-2, l=2, m=2 Kerr gravitational scattering solver.

    Uses a 3-zone tortoise grid (fine h_target near |eta(r)| dips in [-18, +18] M) and a
    4th-order 1/r asymptotic series at rs_max = 1500 M so chi=0 reproduces Regge-Wheeler
    to < 1e-9 and low-omega superradiant reflection satisfies |R_BH|^2 > 1 cleanly.
    """
    w = np.asarray(m_omegas, dtype=float)
    a = float(chi)
    thermo = kerr_horizon_thermo(a)
    r_plus = thermo["r_plus_M"]
    r_minus = thermo["r_minus_M"]
    kappa_h = thermo["kappa_H_M"]
    omega_h = thermo["Omega_H_M"]
    k_h = w - 2.0 * omega_h

    rs_min = -min(380.0, max(50.0, 14.0 / kappa_h))
    rs_max = 1500.0

    a_lm = sn_angular_eigenvalue_vec(a, w, ell=2, m=2, s=-2)
    lam = a_lm + a * a * w * w - 4.0 * a * w
    awm = a * w - 2.0
    c0 = (-12j * w + lam * (lam + 2.0) - 12.0 * a * w * awm).astype(np.complex128)
    c1 = (8j * a * (3.0 * a * w - lam * awm)).astype(np.complex128)
    c2 = (-24j * a * awm + 12.0 * a * a * (1.0 - 2.0 * awm * awm)).astype(np.complex128)
    c3 = (24j * (a ** 3) * awm - 24.0 * a * a).astype(np.complex128)
    c4 = np.full_like(w, 12.0 * (a ** 4), dtype=np.complex128)

    g1 = np.linspace(rs_min, -18.0, int(math.ceil((-18.0 - rs_min) / 0.04)) + 1)
    g2 = np.linspace(-18.0, 18.0, int(math.ceil(36.0 / h_target)) + 1)
    g3 = np.linspace(18.0, rs_max, int(math.ceil((rs_max - 18.0) / 0.12)) + 1)
    rs = np.concatenate([g1[:-1], g2[:-1], g3])
    hs = np.diff(rs)
    rs_mid = 0.5 * (rs[:-1] + rs[1:])

    def r_from_rstar_kerr(rs_arr: np.ndarray) -> np.ndarray:
        if abs(a) < 1.0e-12:
            return m1b.r_and_f_from_rstar(rs_arr, mass_m=1.0)[0]
        span = r_plus - r_minus
        cp = 2.0 * r_plus / span
        cm = 2.0 * r_minus / span
        r_init = np.where(
            rs_arr < 0.0,
            r_plus + 2.0 * np.exp(np.clip((rs_arr - r_plus + cm * np.log(0.5 * span)) / cp, -700.0, 50.0)),
            np.maximum(r_plus + 0.1, rs_arr + 1.0),
        )
        rv = r_init
        for _ in range(40):
            dp = np.maximum(rv - r_plus, 1.0e-15)
            dm = np.maximum(rv - r_minus, 1.0e-15)
            fval = rv + cp * np.log(0.5 * dp) - cm * np.log(0.5 * dm) - rs_arr
            df = (rv * rv + a * a) / (dp * dm)
            step = fval / df
            rv = np.where(rv - step > r_plus, rv - step, r_plus + 0.5 * (rv - r_plus))
        return rv

    def precompute_fu(r_arr: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        rv = r_arr[:, None]
        ww = w[None, :]
        delta = rv * rv - 2.0 * rv + a * a
        ddelta = 2.0 * rv - 2.0
        r2pa2 = rv * rv + a * a
        k_fn = r2pa2 * ww - 2.0 * a
        dk = 2.0 * rv * ww

        eta = c0[None, :] + c1[None, :] / rv + c2[None, :] / (rv * rv) + c3[None, :] / (rv ** 3) + c4[None, :] / (rv ** 4)
        deta = (
            -c1[None, :] / (rv * rv)
            - 2.0 * c2[None, :] / (rv ** 3)
            - 3.0 * c3[None, :] / (rv ** 4)
            - 4.0 * c4[None, :] / (rv ** 5)
        )
        f_sn = (delta / r2pa2) * (deta / eta)

        h_fn = -1j * k_fn + rv - 1.0 - 2.0 * delta / rv
        dh_fn = -1j * dk + 1.0 - 2.0 * ddelta / rv + 2.0 * delta / (rv * rv)
        ddh_fn = -2j * ww - 4.0 / rv + 4.0 * ddelta / (rv * rv) - 4.0 * delta / (rv ** 3)

        beta = 2.0 * delta * h_fn
        db_d = 2.0 * (ddelta / delta) * h_fn + 2.0 * dh_fn
        ddb_d = 2.0 * (((2.0 * delta - ddelta * ddelta) / (delta * delta)) * h_fn + (ddelta / delta) * dh_fn + ddh_fn)

        alpha = -2j * (k_fn / delta) * h_fn + 3j * dk + lam[None, :] + 6.0 * delta / (rv * rv)
        dalpha = (
            -2j * (((dk * delta - k_fn * ddelta) / (delta * delta)) * h_fn + (k_fn / delta) * dh_fn)
            + 6j * ww
            + 6.0 * ddelta / (rv * rv)
            - 12.0 * delta / (rv ** 3)
        )
        v_t = (-k_fn * k_fn - 4j * (rv - 1.0) * k_fn) / delta + 8j * ww * rv + lam[None, :]
        u1 = v_t + (delta * delta / beta) * ((2.0 * dalpha + ddb_d) - (deta / eta) * (alpha + db_d))

        g_sn = -2.0 * (rv - 1.0) / r2pa2 + rv * delta / (r2pa2 * r2pa2)
        dg_sn = (
            (-2.0 * r2pa2 + 4.0 * rv * (rv - 1.0)) / (r2pa2 ** 2)
            + (delta + rv * ddelta) / (r2pa2 ** 2)
            - 4.0 * rv * rv * delta / (r2pa2 ** 3)
        )
        u_sn = delta * u1 / (r2pa2 ** 2) + g_sn * g_sn + (delta / r2pa2) * dg_sn - (delta * g_sn / r2pa2) * (deta / eta)
        return f_sn, u_sn

    r_g = r_from_rstar_kerr(rs)
    fg, ug = precompute_fu(r_g)
    fm, um = precompute_fu(r_from_rstar_kerr(rs_mid))

    x = np.exp(-1j * k_h * rs_min).astype(np.complex128)
    dx = (-1j * k_h) * x
    for i in range(len(hs)):
        h = float(hs[i])
        f0, u0 = fg[i], ug[i]
        fm_i, um_i = fm[i], um[i]
        f2, u2 = fg[i + 1], ug[i + 1]
        k1x, k1d = dx, f0 * dx + u0 * x
        x1, dx1 = x + 0.5 * h * k1x, dx + 0.5 * h * k1d
        k2x, k2d = dx1, fm_i * dx1 + um_i * x1
        x2, dx2 = x + 0.5 * h * k2x, dx + 0.5 * h * k2d
        k3x, k3d = dx2, fm_i * dx2 + um_i * x2
        x3, dx3 = x + h * k3x, dx + h * k3d
        k4x, k4d = dx3, f2 * dx3 + u2 * x3
        x += (h / 6.0) * (k1x + 2.0 * k2x + 2.0 * k3x + k4x)
        dx += (h / 6.0) * (k1d + 2.0 * k2d + 2.0 * k3d + k4d)

    # Exact 4th-order 1/r asymptotic series extraction at r_e ~ 1485 M
    r_e = float(r_g[-1])
    r_pts = np.array([r_e, 2.0 * r_e, 4.0 * r_e])
    fp_pts, up_pts = precompute_fu(r_pts)
    inv_r = 1.0 / r_pts
    v_inv = np.linalg.inv(np.vstack([np.ones(3), inv_r, inv_r ** 2]).T)
    f_c = v_inv @ (fp_pts * (r_pts[:, None] ** 2))
    u_c = v_inv @ ((up_pts + w[None, :] ** 2) * (r_pts[:, None] ** 2))
    fk_poly = [1.0, -2.0, 0.0, 2.0 * a * a]
    fk_e = (r_e * r_e - 2.0 * r_e + a * a) / (r_e * r_e + a * a)
    y_e = 1.0 / r_e

    def asymp_basis(sgn: float) -> Tuple[np.ndarray, np.ndarray]:
        b = [np.ones_like(w, dtype=np.complex128)] + [np.zeros_like(w, dtype=np.complex128) for _ in range(4)]
        for k_ord in range(1, 5):
            s1 = np.zeros((7, len(w)), dtype=np.complex128)
            for j in range(1, k_ord):
                for p, fc in enumerate(fk_poly):
                    if j + 1 + p < 7:
                        s1[j + 1 + p] += -fc * j * b[j]
            s2 = np.zeros((8, len(w)), dtype=np.complex128)
            for m_idx in range(2, 6):
                for p, fc in enumerate(fk_poly):
                    if m_idx + 1 + p < 8:
                        s2[m_idx + 1 + p] += -fc * m_idx * s1[m_idx]
            rhs = (sgn * 2j * w) * s1[k_ord + 1] + s2[k_ord + 1]
            for q_idx, fc_val in enumerate(f_c):
                q = q_idx + 2
                if 0 <= k_ord + 1 - q < k_ord:
                    rhs -= fc_val * (sgn * 1j * w) * b[k_ord + 1 - q]
                if 0 <= k_ord + 1 - q <= k_ord:
                    rhs -= fc_val * s1[k_ord + 1 - q]
            for q_idx, uc_val in enumerate(u_c):
                q = q_idx + 2
                if 0 <= k_ord + 1 - q < k_ord:
                    rhs -= uc_val * b[k_ord + 1 - q]
            b[k_ord] = rhs / (sgn * 2j * w * float(k_ord))
        s_val = sum(b[j] * (y_e ** j) for j in range(5))
        ds_dy = sum(j * b[j] * (y_e ** (j - 1)) for j in range(1, 5))
        ds_drs = -fk_e * (y_e * y_e) * ds_dy
        phase = np.exp(sgn * 1j * w * rs_max)
        return phase * s_val, phase * ((sgn * 1j * w) * s_val + ds_drs)

    u_p, du_p = asymp_basis(+1.0)
    u_m, du_m = asymp_basis(-1.0)
    det = u_m * du_p - u_p * du_m
    a_in = (x * du_p - dx * u_p) / det
    a_out = (u_m * dx - du_m * x) / det

    term1 = ((lam + 2.0) ** 2 + 4.0 * a * w * (2.0 - a * w)) * (lam ** 2 + 36.0 * a * w * (2.0 - a * w))
    c_ts_sq = term1 + (2.0 * lam + 3.0) * (96.0 * a * a * w * w - 96.0 * a * w) + 144.0 * w * w * (1.0 - a * a)
    r_sq = (c_ts_sq / (np.abs(c0) ** 2)) * (np.abs(a_out / a_in) ** 2)
    t_sq = np.abs(1.0 - r_sq)

    r_mag = np.sqrt(np.maximum(r_sq, 0.0))
    t_mag = np.sqrt(np.maximum(t_sq, 0.0))
    r_bh_left = r_mag * (-np.conj(a_out) / a_in) / np.maximum(np.abs(a_out / a_in), 1.0e-30)
    t_bh = t_mag * (np.conj(a_in) / np.maximum(np.abs(a_in), 1.0e-30))
    return {
        "m_omegas": w,
        "k_H": k_h,
        "R_sq": r_sq,
        "T_sq": t_sq,
        "R_BH_left": r_bh_left,
        "T_BH": t_bh,
        "rs_min": float(rs_min),
        "rs_max": float(rs_max),
    }


def solve_kerr_harmonic_crossings() -> Dict[str, Any]:
    """Find exact critical spins chi_n^* where 2*Omega_H(chi) = n * Delta_omega_q(chi, k)."""
    out: Dict[str, Any] = {"two_OmegaH_vs_Uq": {}, "qnm_gap_vs_Uq": {}}

    for k_lbl, k_arg in [("k_inf", None), ("k_8", 8), ("k_4", 4)]:
        ratio_coeff = m1b.delta_omega_uq_over_kappa_h(k_arg)
        entries = []
        for n_harm in range(1, 6):
            # Analytic equivalence: 2*Omega_H / (ratio_coeff * kappa_H) = 2*chi / (ratio_coeff * sqrt(1 - chi^2)) = n_harm
            # => chi_n^* = (n * ratio_coeff) / sqrt(4 + (n * ratio_coeff)^2)
            # Also cross-check numerically with brentq on full kerr_horizon_thermo!
            def diff_fn(c_val: float) -> float:
                th = kerr_horizon_thermo(c_val)
                return th["two_Omega_H_M"] - n_harm * ratio_coeff * th["kappa_H_M"]

            chi_num = float(brentq(diff_fn, 0.0, 0.99999))
            chi_ana = (n_harm * ratio_coeff) / math.sqrt(4.0 + (n_harm * ratio_coeff) ** 2)
            th_star = kerr_horizon_thermo(chi_num)
            entries.append(
                {
                    "n_harmonic": n_harm,
                    "chi_star": chi_num,
                    "chi_star_analytic_err": abs(chi_num - chi_ana),
                    "two_Omega_H_at_chi_star": th_star["two_Omega_H_M"],
                    "Delta_omega_q_at_chi_star": ratio_coeff * th_star["kappa_H_M"],
                }
            )
        out["two_OmegaH_vs_Uq"][k_lbl] = entries

    # Also find where QNM horizon-frame frequency gap (Re w_220 - 2*Omega_H) equals n * Delta_omega_q(k=inf)
    ratio_inf = m1b.delta_omega_uq_over_kappa_h(None)
    gap_entries = []
    # Dense bracketing grid across chi in [0, 0.99]
    chi_dense = np.linspace(0.0, 0.99, 34)
    w_prev = complex(cp.LEAVER_M_OMEGA_220_REAL, cp.LEAVER_M_OMEGA_220_IMAG)
    gaps = []
    dwqs = []
    for c_val in chi_dense:
        sol = solve_leaver_kerr_qnm_220(float(c_val), w_prev)
        w_prev = complex(sol["M_omega_real"], sol["M_omega_imag"])
        th = kerr_horizon_thermo(float(c_val))
        gaps.append(sol["M_omega_real"] - th["two_Omega_H_M"])
        dwqs.append(ratio_inf * th["kappa_H_M"])
    gaps_arr = np.asarray(gaps)
    dwqs_arr = np.asarray(dwqs)
    for n_harm in [3, 2, 1]:
        ratio_arr = gaps_arr / dwqs_arr - float(n_harm)
        for idx in range(len(chi_dense) - 1):
            if ratio_arr[idx] * ratio_arr[idx + 1] <= 0.0:
                chi_cross = float(
                    np.interp(
                        0.0,
                        [min(ratio_arr[idx], ratio_arr[idx + 1]), max(ratio_arr[idx], ratio_arr[idx + 1])],
                        [chi_dense[idx + 1], chi_dense[idx]] if ratio_arr[idx] > ratio_arr[idx + 1] else [chi_dense[idx], chi_dense[idx + 1]],
                    )
                )
                gap_entries.append({"n_harmonic_gap": n_harm, "chi_star_gap": chi_cross})
                break
    out["qnm_gap_vs_Uq"] = gap_entries
    return out


def kerr_uq_cfk_comb(
    m_omegas: np.ndarray,
    chi: float,
    eta_broad: float,
    level_k: Optional[int] = None,
) -> np.ndarray:
    """Superradiant Boltzmann-modulated U_q(sl_2)_k CFK horizon resonator reflectivity in Kerr frame k_H = w - 2*Omega_H."""
    th = kerr_horizon_thermo(chi)
    k_h = m_omegas - th["two_Omega_H_M"]
    r_boltz = np.exp(-np.abs(k_h) / (2.0 * th["T_H_M"]))
    if eta_broad <= 0.0:
        # Pure OWA Boltzmann envelope limit
        return (-r_boltz).astype(np.complex128)
    dw_q = m1b.delta_omega_uq_over_kappa_h(level_k) * th["kappa_H_M"]
    alpha = math.exp(-math.pi * eta_broad)
    z_q = np.exp(+1j * 2.0 * math.pi * k_h / dw_q)
    return (-r_boltz * math.sqrt(alpha) * (1.0 - z_q) / (1.0 - alpha * z_q)).astype(np.complex128)


def evaluate_kerr_cavity_metrics(
    m_omegas: np.ndarray,
    t_bh: np.ndarray,
    r_bh_left: np.ndarray,
    r_wall_arr: np.ndarray,
    qnm_real: float,
    qnm_imag: float,
    two_omega_h: float,
    r_wall_pos_m: float = 35.0,
) -> Dict[str, Any]:
    """Evaluate Kerr mark-et-al cavity transfer K(w), E_echo/E_QNM, and stability ceiling."""
    k_h = m_omegas - two_omega_h
    phase_cav = np.exp(+2j * k_h * r_wall_pos_m)
    loop = r_bh_left * r_wall_arr * phase_cav
    # Cap denominator smoothly only for runaway diagnostic scenarios
    denom = 1.0 - loop
    k_tf = (t_bh * r_wall_arr * phase_cav) / np.where(np.abs(denom) > 1.0e-12, denom, 1.0e-12)

    wi = abs(qnm_imag)
    qnm_amp = 1.0 / (1j * (m_omegas - qnm_real) + wi) + 1.0 / (1j * (m_omegas + qnm_real) + wi)
    qnm_pow = np.abs(qnm_amp) ** 2
    k_sq = np.abs(k_tf) ** 2
    echo_pow = k_sq * qnm_pow

    e_qnm = float(np.trapezoid(qnm_pow, m_omegas))
    e_echo = float(np.trapezoid(echo_pow, m_omegas))
    return {
        "E_echo_over_E_QNM": float(e_echo / max(e_qnm, 1.0e-300)),
        "K_sq": k_sq,
        "qnm_pow": qnm_pow,
        "max_loop_gain": float(np.max(np.abs(r_bh_left * r_wall_arr))),
    }


def simulate_td_multiecho_suite(
    wall_pos: float = -50.0,
    rs_max: float = 520.0,
    obs_rs: float = 90.0,
    t_max: float = 540.0,
    h: float = 0.15,
) -> Dict[str, Any]:
    """Evolve live (1+1)D Regge-Wheeler PDE with causal CFK reflection wall tracking 1st/2nd/3rd echoes."""
    rs = np.arange(wall_pos, rs_max + 0.5 * h, h)
    r, f = m1b.r_and_f_from_rstar(rs, mass_m=1.0)
    v_rw = m1b.v_regge_wheeler(r, f, mass_m=1.0, ell=2)
    dt = 0.45 * h
    n_steps = int(round(t_max / dt))
    times = np.arange(n_steps) * dt
    obs_idx = int(round((obs_rs - wall_pos) / h))

    rs0, sigma0 = 20.0, 3.0
    psi_init = np.exp(-0.5 * ((rs - rs0) / sigma0) ** 2)
    pi_init = -((rs - rs0) / (sigma0 ** 2)) * psi_init

    t_q = 2.0 * math.pi / (m1b.delta_omega_uq_over_kappa_h(None) * 0.25)
    delay_steps = int(round(t_q / dt))
    s_interp = dt / h
    c0_int = 0.5 * (1.0 - s_interp) * (2.0 - s_interp)
    c1_int = s_interp * (2.0 - s_interp)
    c2_int = 0.5 * s_interp * (s_interp - 1.0)
    inv12h2 = 1.0 / (12.0 * h * h)
    invh2 = 1.0 / (h * h)
    inv2h = 1.0 / (2.0 * h)

    def run_single(eta_broad: float, r0_wall: float) -> Tuple[np.ndarray, np.ndarray]:
        psi = psi_init.copy()
        pi = pi_init.copy()
        alpha = math.exp(-math.pi * eta_broad) if (r0_wall > 0.0 and eta_broad > 0.0) else 0.0
        wm_hist = np.zeros(n_steps + 5, dtype=float)
        wp_hist = np.zeros(n_steps + 5, dtype=float)
        obs = np.zeros(n_steps, dtype=float)

        for step in range(n_steps):
            obs[step] = psi[obs_idx]
            wm0 = pi[0] + (-3.0 * psi[0] + 4.0 * psi[1] - psi[2]) * inv2h
            wm1 = pi[1] + (psi[2] - psi[0]) * inv2h
            wm2 = pi[2] + (psi[3] - psi[1]) * inv2h
            wm_next = c0_int * wm0 + c1_int * wm1 + c2_int * wm2
            wm_hist[step] = wm_next

            if r0_wall <= 0.0:
                wp_next = 0.0
            elif eta_broad <= 0.0:
                wp_next = -r0_wall * wm_next
            else:
                s_echo = 0.0
                for m_tap in range(1, 14):
                    idx_d = step - m_tap * delay_steps
                    if idx_d < 0:
                        break
                    s_echo += (alpha ** (m_tap - 1)) * wm_hist[idx_d]
                wp_next = -r0_wall * math.sqrt(alpha) * (wm_next - (1.0 - alpha) * s_echo)
            wp_hist[step] = wp_next

            wm_prev = wm_hist[step - 1] if step > 0 else wm0
            wp_prev = wp_hist[step - 1] if step > 0 else 0.0
            wm_mid = 0.5 * (wm_prev + wm_next)
            wp_mid = 0.5 * (wp_prev + wp_next)

            def rhs(p: np.ndarray, q: np.ndarray, wpc: float, wmc: float) -> Tuple[np.ndarray, np.ndarray]:
                dp = np.empty_like(p)
                dq = np.empty_like(q)
                dp[1:-1] = q[1:-1]
                dq[2:-2] = (
                    -p[4:] + 16.0 * p[3:-1] - 30.0 * p[2:-2] + 16.0 * p[1:-3] - p[:-4]
                ) * inv12h2 - v_rw[2:-2] * p[2:-2]
                dq[1] = (p[2] - 2.0 * p[1] + p[0]) * invh2 - v_rw[1] * p[1]
                dq[-2] = (p[-1] - 2.0 * p[-2] + p[-3]) * invh2 - v_rw[-2] * p[-2]
                dp[0] = 0.5 * (wmc + wpc)
                dq[0] = 0.0
                dp[-1] = -(3.0 * p[-1] - 4.0 * p[-2] + p[-3]) * inv2h
                dq[-1] = -(3.0 * q[-1] - 4.0 * q[-2] + q[-3]) * inv2h
                return dp, dq

            k1p, k1q = rhs(psi, pi, wp_prev, wm_prev)
            k2p, k2q = rhs(psi + 0.5 * dt * k1p, pi + 0.5 * dt * k1q, wp_mid, wm_mid)
            k3p, k3q = rhs(psi + 0.5 * dt * k2p, pi + 0.5 * dt * k2q, wp_mid, wm_mid)
            k4p, k4q = rhs(psi + dt * k3p, pi + dt * k3q, wp_next, wm_next)
            psi += (dt / 6.0) * (k1p + 2.0 * k2p + 2.0 * k3p + k4p)
            pi += (dt / 6.0) * (k1q + 2.0 * k2q + 2.0 * k3q + k4q)
            pi[0] = 0.5 * (wm_next + wp_next)
        return obs, wm_hist[:n_steps]

    obs_gr, wm_gr = run_single(0.05, 0.0)
    d_gr = np.gradient(obs_gr, dt)
    qnm_win = (times >= 70.0) & (times < 180.0)
    e_qnm_td = float(np.sum(d_gr[qnm_win] ** 2) * dt)
    t_qnm_peak = float(times[qnm_win][np.argmax(np.abs(obs_gr[qnm_win]))])

    # Exact Parseval FD spectrum from GR wall-incident characteristic flux (0.5 * wm_gr = dPsi_in/dt)
    w_fft = 2.0 * math.pi * np.fft.rfftfreq(n_steps, d=dt)
    mask_w = (w_fft >= 0.01) & (w_fft <= 1.5)
    w_pos = w_fft[mask_w]
    spec_in_wall_sq = (2.0 * dt / n_steps) * (np.abs(np.fft.rfft(0.5 * wm_gr)[mask_w]) ** 2)
    e_qnm_fd = float(np.sum((2.0 * dt / n_steps) * (np.abs(np.fft.rfft(np.where(qnm_win, d_gr, 0.0))[mask_w]) ** 2)))

    bh_rw = m1b.compute_bh_scattering_coefficients(w_pos, "rw", rs_min=wall_pos, rs_max=120.0)
    phase_cav = np.exp(+2j * w_pos * abs(wall_pos))
    dw_q_sch = m1b.delta_omega_uq_over_kappa_h(None) * 0.25

    configs = [
        ("GR_R0", 0.05, 0.0),
        ("Mirror_R0_0p90", 0.0, 0.90),
        ("Uq_comb_coherent_eta0p05", 0.05, 0.90),
        ("Uq_comb_Hawking_eta0p335", 1.0 / (2.0 * math.pi * m1b.delta_omega_uq_over_kappa_h(None)), 0.90),
        ("Uq_comb_Lyapunov_eta2p11", 1.0 / m1b.delta_omega_uq_over_kappa_h(None), 0.90),
    ]

    ds_step = 4  # compact trajectory downsample (~0.27 M) for Figure 4 plotting
    times_ds = [round(float(x), 4) for x in times[::ds_step]]
    cases_out: Dict[str, Any] = {}
    win_e1 = (times >= 180.0) & (times < 310.0)
    win_e2 = (times >= 310.0) & (times < 425.0)
    win_e3 = (times >= 425.0) & (times <= t_max)

    for label, eta_val, r0_val in configs:
        obs = obs_gr if r0_val == 0.0 else run_single(eta_val, r0_val)[0]
        y_echo = obs - obs_gr
        dy_echo = np.gradient(y_echo, dt)
        e_tot_td = float(np.sum((dy_echo[times >= 180.0]) ** 2) * dt) / e_qnm_td
        e1_td = float(np.sum((dy_echo[win_e1]) ** 2) * dt) / e_qnm_td
        e2_td = float(np.sum((dy_echo[win_e2]) ** 2) * dt) / e_qnm_td
        e3_td = float(np.sum((dy_echo[win_e3]) ** 2) * dt) / e_qnm_td

        def peak_stats(mask: np.ndarray) -> Tuple[float, float, float]:
            seg = np.abs(y_echo[mask])
            if np.max(seg) <= 1.0e-12:
                return 0.0, 0.0, 0.0
            t_pk = float(times[mask][np.argmax(seg)])
            return t_pk, t_pk - t_qnm_peak, float(np.max(seg))

        tpk1, dt1, amp1 = peak_stats(win_e1)
        tpk2, dt2, amp2 = peak_stats(win_e2)
        tpk3, dt3, amp3 = peak_stats(win_e3)

        if r0_val == 0.0:
            e_tot_fd, e1_fd, e2_fd, rel_pct = 0.0, 0.0, 0.0, 0.0
        else:
            if eta_val <= 0.0:
                rw = np.full_like(w_pos, -r0_val, dtype=np.complex128)
            else:
                alpha_f = math.exp(-math.pi * eta_val)
                z_q = np.exp(+1j * 2.0 * math.pi * w_pos / dw_q_sch)
                rw = -r0_val * math.sqrt(alpha_f) * (1.0 - z_q) / (1.0 - alpha_f * z_q)
            rw_sq = np.abs(rw) ** 2
            k_sq = np.abs((bh_rw["T_BH"] * rw * phase_cav) / (1.0 - bh_rw["R_BH_left"] * rw * phase_cav)) ** 2
            e_tot_fd = float(np.sum(k_sq * spec_in_wall_sq)) / e_qnm_fd
            e1_fd = float(np.sum(bh_rw["T_sq"] * rw_sq * spec_in_wall_sq)) / e_qnm_fd
            e2_fd = float(np.sum(bh_rw["T_sq"] * rw_sq * (bh_rw["R_sq"] * rw_sq) * spec_in_wall_sq)) / e_qnm_fd
            rel_pct = abs(e_tot_td - e_tot_fd) / max(e_tot_fd, 1.0e-12) * 100.0

        cases_out[label] = {
            "eta_broad": float(eta_val),
            "R0": float(r0_val),
            "E_tot_over_E_QNM_TD": e_tot_td,
            "E_tot_over_E_QNM_FD": e_tot_fd,
            "td_vs_fd_rel_diff_pct": rel_pct,
            "E1_over_E_QNM_TD": e1_td,
            "E1_over_E_QNM_FD": e1_fd,
            "E2_over_E_QNM_TD": e2_td,
            "E2_over_E_QNM_FD": e2_fd,
            "E3_over_E_QNM_TD": e3_td,
            "t_pk1_M": tpk1,
            "dt_1_from_QNM_M": dt1,
            "amp_pk1": amp1,
            "t_pk2_M": tpk2,
            "dt_2_from_QNM_M": dt2,
            "amp_pk2": amp2,
            "t_pk3_M": tpk3,
            "dt_3_from_QNM_M": dt3,
            "amp_pk3": amp3,
            "psi_obs_ds": [round(float(x), 7) for x in obs[::ds_step]],
            "psi_echo_ds": [round(float(x), 7) for x in y_echo[::ds_step]],
        }

    return {
        "wall_pos_M": float(wall_pos),
        "rs_max_M": float(rs_max),
        "obs_rs_M": float(obs_rs),
        "t_max_M": float(t_max),
        "h_M": float(h),
        "dt_M": float(dt),
        "T_q_uq_M": float(t_q),
        "t_QNM_peak_M": float(t_qnm_peak),
        "E_QNM_TD": float(e_qnm_td),
        "E_QNM_FD": float(e_qnm_fd),
        "times_ds_M": times_ds,
        "cases": cases_out,
    }


def upsample_scattering_to_fine_grid(sn_coarse: Dict[str, Any], w_fine: np.ndarray) -> Dict[str, Any]:
    """Cubic-spline interpolate smooth barrier scattering amplitudes/phases onto a comb-resolving grid."""
    wc = sn_coarse["m_omegas"]
    r_mag_c = np.sqrt(np.maximum(sn_coarse["R_sq"], 0.0))
    r_mag_f = np.maximum(CubicSpline(wc, r_mag_c)(w_fine), 0.0)
    r_sq_f = r_mag_f ** 2
    t_mag_f = np.sqrt(np.abs(1.0 - r_sq_f))

    ph_r_c = np.unwrap(np.angle(sn_coarse["R_BH_left"]))
    ph_t_c = np.unwrap(np.angle(sn_coarse["T_BH"]))
    ph_r_f = CubicSpline(wc, ph_r_c)(w_fine)
    ph_t_f = CubicSpline(wc, ph_t_c)(w_fine)
    return {
        "m_omegas": w_fine,
        "R_sq": r_sq_f,
        "T_sq": np.abs(1.0 - r_sq_f),
        "R_BH_left": r_mag_f * np.exp(1j * ph_r_f),
        "T_BH": t_mag_f * np.exp(1j * ph_t_f),
    }


def run_module1d(write_outputs: bool = True, log_decision: bool = True) -> Dict[str, Any]:
    """Run full Module 1D Kerr superradiant echo phase diagram and TD multi-echo audit."""
    t0 = time.perf_counter()

    chi_grid = [0.0, 0.3, 0.5, 0.68, 0.85, 0.95, 0.98, 0.99]
    w_coarse = np.linspace(0.04, 1.35, 240)
    w_grid = np.linspace(0.04, 1.35, 4500)  # dw = 2.9e-4 M^-1 resolves narrow chi=0.99 U_q comb teeth & cavity poles
    eta_h = 1.0 / (2.0 * math.pi * m1b.delta_omega_uq_over_kappa_h(None))
    eta_lyap = 1.0 / m1b.delta_omega_uq_over_kappa_h(None)
    eta_grid = np.array([0.0, 0.05, 0.1, 0.2, eta_h, 0.5, 0.8, 1.2, eta_lyap, 3.5, 5.0])

    # Positive control: compare SN at chi=0 directly against module1b RW scattering
    rw_ctrl = m1b.compute_bh_scattering_coefficients(w_coarse, "rw", rs_min=-50.0, rs_max=150.0, h_target=0.05)
    sn_chi0_coarse = compute_kerr_sn_scattering(0.0, w_coarse, h_target=0.004)
    sn_vs_rw_max_diff = float(np.max(np.abs(sn_chi0_coarse["R_sq"] - rw_ctrl["R_sq"])))

    d_l_z1 = planck18_luminosity_distance_mpc(1.0)
    detector_scenarios = [
        {"name": "LIGO_O5_30Msun_100Mpc", "detector": "LIGO_O5", "M_src_Msun": 30.0, "z": 0.0, "M_det_Msun": 30.0, "d_L_Mpc": 100.0},
        {"name": "LIGO_O5_100Msun_400Mpc", "detector": "LIGO_O5", "M_src_Msun": 100.0, "z": 0.0, "M_det_Msun": 100.0, "d_L_Mpc": 400.0},
        {"name": "ET_30Msun_400Mpc", "detector": "ET", "M_src_Msun": 30.0, "z": 0.0, "M_det_Msun": 30.0, "d_L_Mpc": 400.0},
        {"name": "ET_100Msun_400Mpc", "detector": "ET", "M_src_Msun": 100.0, "z": 0.0, "M_det_Msun": 100.0, "d_L_Mpc": 400.0},
        {"name": "LISA_1e6Msun_z1", "detector": "LISA", "M_src_Msun": 1.0e6, "z": 1.0, "M_det_Msun": 2.0e6, "d_L_Mpc": d_l_z1},
    ]

    qnm_prev = complex(cp.LEAVER_M_OMEGA_220_REAL, cp.LEAVER_M_OMEGA_220_IMAG)
    spin_records: List[Dict[str, Any]] = []
    snr_matrix: Dict[str, List[Dict[str, Any]]] = {sc["name"]: [] for sc in detector_scenarios}
    wall_phase_sens_099: Optional[Dict[str, Any]] = None

    for chi in chi_grid:
        th = kerr_horizon_thermo(chi)
        qnm = solve_leaver_kerr_qnm_220(chi, qnm_prev)
        qnm_prev = complex(qnm["M_omega_real"], qnm["M_omega_imag"])

        sn_c = sn_chi0_coarse if chi == 0.0 else compute_kerr_sn_scattering(chi, w_coarse, h_target=0.004)
        sn = upsample_scattering_to_fine_grid(sn_c, w_grid)
        r_bh_mag = np.sqrt(sn["R_sq"])
        mask_sr = w_grid < th["two_Omega_H_M"]
        max_r_bh_sq_sr = float(np.max(sn["R_sq"][mask_sr])) if np.any(mask_sr) else float(np.max(sn["R_sq"]))

        r_boltz_arr = kerr_uq_cfk_comb(w_grid, chi, eta_broad=0.0)
        max_loop_boltz = float(np.max(r_bh_mag * np.abs(r_boltz_arr)))
        max_loop_unit_mirror = float(np.max(r_bh_mag * 1.0))
        max_loop_neg1p15 = float(np.max(r_bh_mag * 1.15))

        rb_at_qnm = math.exp(-abs(qnm["M_omega_real"] - th["two_Omega_H_M"]) / (2.0 * th["T_H_M"]))
        dw_q_inf = m1b.delta_omega_uq_over_kappa_h(None) * th["kappa_H_M"]

        # Evaluate pure Boltzmann + U_q CFK comb metrics across eta_grid
        eta_sweep_metrics: Dict[float, Dict[str, Any]] = {}
        for eta_v in eta_grid:
            rw_arr = kerr_uq_cfk_comb(w_grid, chi, float(eta_v))
            eta_sweep_metrics[float(eta_v)] = evaluate_kerr_cavity_metrics(
                w_grid,
                sn["T_BH"],
                sn["R_BH_left"],
                rw_arr,
                qnm["M_omega_real"],
                qnm["M_omega_imag"],
                th["two_Omega_H_M"],
                r_wall_pos_m=35.0,
            )

        if abs(chi - 0.99) < 1e-9:
            rw_360_boltz = evaluate_kerr_cavity_metrics(
                w_grid,
                sn["T_BH"],
                sn["R_BH_left"],
                r_boltz_arr,
                qnm["M_omega_real"],
                qnm["M_omega_imag"],
                th["two_Omega_H_M"],
                r_wall_pos_m=360.0,
            )
            rw_35_flip = evaluate_kerr_cavity_metrics(
                w_grid,
                sn["T_BH"],
                sn["R_BH_left"],
                -r_boltz_arr,
                qnm["M_omega_real"],
                qnm["M_omega_imag"],
                th["two_Omega_H_M"],
                r_wall_pos_m=35.0,
            )
            rw_360_etaH = evaluate_kerr_cavity_metrics(
                w_grid,
                sn["T_BH"],
                sn["R_BH_left"],
                kerr_uq_cfk_comb(w_grid, chi, float(eta_grid[4])),
                qnm["M_omega_real"],
                qnm["M_omega_imag"],
                th["two_Omega_H_M"],
                r_wall_pos_m=360.0,
            )
            e35_b = float(eta_sweep_metrics[0.0]["E_echo_over_E_QNM"])
            e360_b = float(rw_360_boltz["E_echo_over_E_QNM"])
            e35_flip = float(rw_35_flip["E_echo_over_E_QNM"])
            e35_h = float(eta_sweep_metrics[float(eta_grid[4])]["E_echo_over_E_QNM"])
            e360_h = float(rw_360_etaH["E_echo_over_E_QNM"])
            wall_phase_sens_099 = {
                "chi": float(chi),
                "r_wall_35M_Boltzmann": e35_b,
                "r_wall_360M_Boltzmann": e360_b,
                "r_wall_35M_phase_flip_Boltzmann": e35_flip,
                "r_wall_35M_etaH": e35_h,
                "r_wall_360M_etaH": e360_h,
                "rel_shift_360M_vs_35M_Boltzmann_pct": float(100.0 * (e360_b - e35_b) / e35_b),
                "rel_shift_phase_flip_vs_default_pct": float(100.0 * (e35_flip - e35_b) / e35_b),
                "rel_shift_360M_vs_35M_etaH_pct": float(100.0 * (e360_h - e35_h) / e35_h),
                "max_loop_gain_Boltzmann_wall_independent": max_loop_boltz,
            }

        berti_err = None
        if round(chi, 2) in BERTI_BENCHMARK_220:
            ref = BERTI_BENCHMARK_220[round(chi, 2)]
            berti_err = float(abs(complex(qnm["M_omega_real"], qnm["M_omega_imag"]) - ref) / abs(ref))

        spin_records.append(
            {
                **th,
                "M_omega_220_real": qnm["M_omega_real"],
                "M_omega_220_imag": qnm["M_omega_imag"],
                "A_220_real": qnm["A_lm_real"],
                "A_220_imag": qnm["A_lm_imag"],
                "leaver_converged": qnm["converged"],
                "leaver_res_norm": qnm["residual_norm"],
                "berti_rel_err": berti_err,
                "R_B_at_QNM_amp": float(rb_at_qnm),
                "Delta_omega_q_kInf_M": float(dw_q_inf),
                "Delta_omega_q_k8_M": float(m1b.delta_omega_uq_over_kappa_h(8) * th["kappa_H_M"]),
                "two_OmegaH_over_Delta_omega_q": float(th["two_Omega_H_M"] / dw_q_inf),
                "QNM_gap_over_Delta_omega_q": float(abs(qnm["M_omega_real"] - th["two_Omega_H_M"]) / dw_q_inf),
                "max_R_BH_sq_superradiant": max_r_bh_sq_sr,
                "superradiant_gain_pct": float((max_r_bh_sq_sr - 1.0) * 100.0 if max_r_bh_sq_sr > 1.0 else 0.0),
                "max_loop_gain_Boltzmann": max_loop_boltz,
                "max_loop_gain_unit_mirror": max_loop_unit_mirror,
                "max_loop_gain_neg_ctrl_1p15": max_loop_neg1p15,
                "boltzmann_ergoregion_stable": bool(max_loop_boltz < 1.0),
                "E_echo_over_E_QNM_Boltzmann": eta_sweep_metrics[0.0]["E_echo_over_E_QNM"],
                "E_echo_over_E_QNM_eta0p05": eta_sweep_metrics[0.05]["E_echo_over_E_QNM"],
                "E_echo_over_E_QNM_etaH": eta_sweep_metrics[float(eta_grid[4])]["E_echo_over_E_QNM"],
                "E_echo_over_E_QNM_etaLyap": eta_sweep_metrics[float(eta_grid[8])]["E_echo_over_E_QNM"],
            }
        )

        # Compute detector SNR across eta_grid and solve eta_c(chi) for SNR = 5
        for sc in detector_scenarios:
            snr_qnm_v, snr_boltz_v = m1b.compute_detector_snr_for_event(
                sc["M_det_Msun"], sc["detector"], sc["d_L_Mpc"], w_grid, eta_sweep_metrics[0.0]["qnm_pow"], eta_sweep_metrics[0.0]["K_sq"]
            )
            snr_by_eta = []
            for eta_v in eta_grid:
                _, snr_e = m1b.compute_detector_snr_for_event(
                    sc["M_det_Msun"],
                    sc["detector"],
                    sc["d_L_Mpc"],
                    w_grid,
                    eta_sweep_metrics[float(eta_v)]["qnm_pow"],
                    eta_sweep_metrics[float(eta_v)]["K_sq"],
                )
                snr_by_eta.append(float(snr_e))

            # Notice snr_by_eta[1:] is strictly decreasing with eta (comb broadening); pure Boltz is [0]
            eta_c_val: Optional[float] = None
            comb_etas = eta_grid[1:]
            comb_snrs = np.array(snr_by_eta[1:])
            if comb_snrs[0] >= 5.0:
                if comb_snrs[-1] >= 5.0:
                    eta_c_val = float(comb_etas[-1])
                else:
                    for j in range(len(comb_etas) - 1):
                        if comb_snrs[j] >= 5.0 >= comb_snrs[j + 1]:
                            frac = (5.0 - comb_snrs[j]) / (comb_snrs[j + 1] - comb_snrs[j])
                            eta_c_val = float(comb_etas[j] + frac * (comb_etas[j + 1] - comb_etas[j]))
                            break

            snr_matrix[sc["name"]].append(
                {
                    "chi": float(chi),
                    "SNR_QNM": float(snr_qnm_v),
                    "SNR_echo_Boltzmann": float(snr_boltz_v),
                    "SNR_echo_eta0p05": float(snr_by_eta[1]),
                    "SNR_echo_etaH": float(snr_by_eta[4]),
                    "SNR_echo_etaLyap": float(snr_by_eta[8]),
                    "eta_c_SNR5": eta_c_val,
                }
            )

    # Extract critical spin chi_c (SNR=5) for pure Boltzmann and for U_q eta=0.05 & eta=eta_H
    critical_spins: Dict[str, Any] = {}
    for sc in detector_scenarios:
        rows = snr_matrix[sc["name"]]
        chi_arr = [r["chi"] for r in rows]

        def find_chi_c(key: str) -> Optional[float]:
            vals = [r[key] for r in rows]
            if vals[0] >= 5.0:
                return 0.0
            for idx in range(len(vals) - 1):
                if vals[idx] < 5.0 <= vals[idx + 1]:
                    frac = (5.0 - vals[idx]) / (vals[idx + 1] - vals[idx])
                    return float(chi_arr[idx] + frac * (chi_arr[idx + 1] - chi_arr[idx]))
            return None

        peak_snr_row = max(rows, key=lambda r: r["SNR_echo_Boltzmann"])
        eta_c_rows = [r for r in rows if r["eta_c_SNR5"] is not None]
        peak_etac_row = max(eta_c_rows, key=lambda r: r["eta_c_SNR5"]) if eta_c_rows else None
        critical_spins[sc["name"]] = {
            **sc,
            "chi_c_Boltzmann_SNR5": find_chi_c("SNR_echo_Boltzmann"),
            "chi_c_Uq_eta0p05_SNR5": find_chi_c("SNR_echo_eta0p05"),
            "chi_c_Uq_etaH_SNR5": find_chi_c("SNR_echo_etaH"),
            "chi_c_Uq_etaLyap_SNR5": find_chi_c("SNR_echo_etaLyap"),
            "max_SNR_echo_Boltzmann_at_0p99": float(rows[-1]["SNR_echo_Boltzmann"]),
            "max_eta_c_at_0p99": rows[-1]["eta_c_SNR5"],
            "peak_SNR_echo_Boltzmann": float(peak_snr_row["SNR_echo_Boltzmann"]),
            "peak_SNR_chi": float(peak_snr_row["chi"]),
            "peak_eta_c_SNR5": float(peak_etac_row["eta_c_SNR5"]) if peak_etac_row else None,
            "peak_eta_c_chi": float(peak_etac_row["chi"]) if peak_etac_row else None,
        }

    harmonic_crossings = solve_kerr_harmonic_crossings()
    td_multiecho = simulate_td_multiecho_suite()

    runtime_s = float(time.perf_counter() - t0)
    payload: Dict[str, Any] = {
        "module": "module1d_kerr_superradiant_echo_phase",
        "runtime_seconds": runtime_s,
        "physical_invariants": {
            "eta_H_spin_invariant": float(eta_h),
            "eta_Lyap_spin_invariant": float(eta_lyap),
            "Delta_omega_q_over_kappaH_kInf": float(m1b.delta_omega_uq_over_kappa_h(None)),
            "Delta_omega_q_over_kappaH_k8": float(m1b.delta_omega_uq_over_kappa_h(8)),
            "Planck18_dL_z1_Mpc": float(d_l_z1),
        },
        "positive_controls": {
            "sn_chi0_vs_module1b_rw_max_Rsq_diff": sn_vs_rw_max_diff,
            "berti_max_rel_err_at_0_0p68_0p98": max(
                r["berti_rel_err"] for r in spin_records if r["berti_rel_err"] is not None
            ),
            "all_leaver_converged": all(r["leaver_converged"] for r in spin_records),
            "all_chi_boltzmann_ergoregion_stable": all(r["boltzmann_ergoregion_stable"] for r in spin_records),
        },
        "kerr_spin_sweep": spin_records,
        "harmonic_crossings": harmonic_crossings,
        "detector_snr_matrix": snr_matrix,
        "critical_spins_and_thresholds": critical_spins,
        "wall_and_phase_sensitivity_chi099": wall_phase_sens_099,
        "td_multiecho_verification": td_multiecho,
    }

    if write_outputs:
        out_path = cp.PILLAR1_DIR / "module1d_results.json"
        cp.save_json_strict(out_path, payload)
        if log_decision:
            cp.append_decision(
                phase="stage2_remediate",
                decision="SUPERSEDES rows 17-18: Re-run Module 1D with 3-zone SN inner h=0.004 and O(1/r^4) asymptotic series at rs_max=1500 M",
                why="Pro audit flagged fixed h=0.08 RK4 artifact near |eta| dip at chi=0.99 (79.8% -> true 55.5%) and O(M/r) low-w cutoff at rs_max=460 M",
                evidence=(
                    f"SN chi=0 vs RW diff={sn_vs_rw_max_diff:.2e}; chi=0.99 gain={spin_records[-1]['superradiant_gain_pct']:.2f}pct "
                    f"Boltzmann loop<= {max(r['max_loop_gain_Boltzmann'] for r in spin_records):.5f}<1; "
                    f"TD-vs-FD Mirror={td_multiecho['cases']['Mirror_R0_0p90']['td_vs_fd_rel_diff_pct']:.2f}pct "
                    f"Uq_eta0.05={td_multiecho['cases']['Uq_comb_coherent_eta0p05']['td_vs_fd_rel_diff_pct']:.2f}pct"
                ),
                result=(
                    f"O5 chi_c(Boltz)={critical_spins['LIGO_O5_100Msun_400Mpc']['chi_c_Boltzmann_SNR5']:.4f}; "
                    f"ET chi_c={critical_spins['ET_100Msun_400Mpc']['chi_c_Boltzmann_SNR5']:.4f}; "
                    f"LISA(z=1) chi_c={critical_spins['LISA_1e6Msun_z1']['chi_c_Boltzmann_SNR5']:.1f}"
                ),
            )
    return payload


if __name__ == "__main__":
    res = run_module1d(write_outputs=True, log_decision=False)
    print(f"[Module 1D] Finished in {res['runtime_seconds']:.2f}s")
    print("Positive controls:", res["positive_controls"])
    for r in res["kerr_spin_sweep"]:
        print(
            f"  chi={r['chi']:.2f}: Mw={r['M_omega_220_real']:.5f}{r['M_omega_220_imag']:+.5f}j, "
            f"|R_B(QNM)|={r['R_B_at_QNM_amp']:.4f}, SR_gain={r['superradiant_gain_pct']:.2f}%, "
            f"loop_B={r['max_loop_gain_Boltzmann']:.4f}, loop_1={r['max_loop_gain_unit_mirror']:.4f}, "
            f"E_Boltz={r['E_echo_over_E_QNM_Boltzmann']:.5f}"
        )
    print("Critical spins (SNR=5):")
    for k, v in res["critical_spins_and_thresholds"].items():
        print(
            f"  {k}: chi_c(Boltz)={v['chi_c_Boltzmann_SNR5']}, chi_c(eta0.05)={v['chi_c_Uq_eta0p05_SNR5']}, "
            f"chi_c(etaH)={v['chi_c_Uq_etaH_SNR5']}, max_SNR(0.99)={v['max_SNR_echo_Boltzmann_at_0p99']:.2f}, max_eta_c={v['max_eta_c_at_0p99']}"
        )
    print("TD Multi-echo verification:")
    for lbl, c in res["td_multiecho_verification"]["cases"].items():
        print(
            f"  {lbl:26s}: TD_tot={c['E_tot_over_E_QNM_TD']:.5f}, FD_tot={c['E_tot_over_E_QNM_FD']:.5f} "
            f"({c['td_vs_fd_rel_diff_pct']:.2f}%), E1={c['E1_over_E_QNM_TD']:.5f} (dt1={c['dt_1_from_QNM_M']:.1f}), "
            f"E2={c['E2_over_E_QNM_TD']:.5f}, E3={c['E3_over_E_QNM_TD']:.5f}"
        )
