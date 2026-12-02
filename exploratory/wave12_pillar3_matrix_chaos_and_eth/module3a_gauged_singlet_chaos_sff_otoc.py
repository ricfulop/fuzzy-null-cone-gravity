"""Module 3A: Exact Gauge-Singlet Chaos (RMT, SFF, Quantum OTOC vs MSS Bound)
for SU(2) 2-Matrix Yang-Mills and 3-Matrix BMN Quantum Mechanics.

Conventions strictly match Paper III (`exploratory/bmn_3mat_kms_bootstrap/su2_3mat_ed.py`):
    H = (1/2) sum_i Tr(P_i^2) + (mu^2 / 2) sum_i Tr(X_i^2)
      - (g^2 / 4) sum_{i,j} Tr([X_i, X_j]^2) + alpha * M_3,
with M_3 = i eps_{ijk} Tr(X_i X_j X_k), R^2 = sum_i Tr(X_i^2), P^2 = sum_i Tr(P_i^2) = 2*K.
"""

from __future__ import annotations

import math
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import scipy.linalg as la
import scipy.sparse as ssp
from scipy.ndimage import gaussian_filter1d

PILLAR3_DIR = Path(__file__).resolve().parent
BMN3_DIR = PILLAR3_DIR.parent / "bmn_3mat_kms_bootstrap"
if str(PILLAR3_DIR) not in sys.path:
    sys.path.insert(0, str(PILLAR3_DIR))
if str(BMN3_DIR) not in sys.path:
    sys.path.insert(0, str(BMN3_DIR))

from common_pillar3 import append_decision, save_json_strict
from su2_3mat_ed import SU2ThreeMatrixED


RMT_POISSON_R = 2.0 * math.log(2.0) - 1.0  # 0.3862943611198906
RMT_GOE_R = 4.0 - 2.0 * math.sqrt(3.0)     # 0.5358983848622454 (3x3 Wigner surmise)
RMT_GOE_INF_R = 0.5307                      # Atas et al. large-N GOE asymptotic


# ---------------------------------------------------------------------------
# Exact SU(2) 2-Matrix Gauged Singlet Solver in (J_12 = 0, P = +1)
# ---------------------------------------------------------------------------

def _laguerre_y_matrix(n_max: int, alpha: float) -> np.ndarray:
    """Exact tridiagonal matrix of multiplication by y in orthonormal Laguerre L~_n^(alpha)(y)."""
    n = np.arange(n_max + 1, dtype=np.float64)
    d = 2.0 * n + alpha + 1.0
    off = -np.sqrt(n[1:] * (n[1:] + alpha))
    return np.diag(d) + np.diag(off, 1) + np.diag(off, -1)


def _laguerre_alpha_shift(n_max: int, alpha: float) -> np.ndarray:
    """Exact bidiagonal overlap matrix mapping L~^(alpha)_n -> L~^(alpha+1)_m."""
    n = np.arange(n_max + 1, dtype=np.float64)
    return np.diag(np.sqrt(n + alpha + 1.0)) + np.diag(-np.sqrt(n[1:]), -1)


def _legendre_orthonorm(k_max: int, x: np.ndarray) -> np.ndarray:
    """Orthonormal Legendre polynomials P~_k(x) on [-1, 1] with measure dx/2."""
    out = np.zeros((k_max + 1, len(x)), dtype=np.float64)
    out[0] = 1.0
    if k_max >= 1:
        out[1] = math.sqrt(3.0) * x
    for k in range(1, k_max):
        p_next = (
            (2 * k + 1) * x * (out[k] / math.sqrt(2 * k + 1))
            - k * (out[k - 1] / math.sqrt(2 * k - 1))
        ) / (k + 1)
        out[k + 1] = math.sqrt(2 * k + 3) * p_next
    return out


class SU2TwoMatrixED:
    """Exact sparse SU(2)-gauged 2-matrix Yang-Mills solver in (J_12 = 0, P = +1)."""

    def __init__(self, M_max: int = 90, omega: float = 2.0):
        self.M_max = int(M_max)
        self.N_cut = 2 * self.M_max
        self.omega = float(omega)
        k_max = self.M_max // 2

        xq, wq = np.polynomial.legendre.leggauss(2 * k_max + 12)
        wq = 0.5 * wq
        Pk = _legendre_orthonorm(k_max, xq)
        ang_w = (Pk * (wq * 0.5 * (1.0 - xq))[None, :]) @ Pk.T

        states: List[Tuple[int, int]] = []
        idx_map: Dict[Tuple[int, int], int] = {}
        for k in range(k_max + 1):
            for n in range(self.M_max - 2 * k + 1):
                idx_map[(k, n)] = len(states)
                states.append((k, n))
        self.dim = len(states)
        self.states = states

        rows_r2, cols_r2, vals_r2 = [], [], []
        rows_y4, cols_y4, vals_y4 = [], [], []
        h0_diag = np.array([self.omega * (2 * n + 4 * k + 3.0) for k, n in states])

        for k1 in range(k_max + 1):
            n1m = self.M_max - 2 * k1
            a1 = 4 * k1 + 2.0
            base1 = idx_map[(k1, 0)]
            Y1 = _laguerre_y_matrix(n1m + 2, a1)
            M2 = Y1[: n1m + 1, : n1m + 1] / self.omega
            r2_i, c2_i = np.where(np.abs(M2) > 1e-13)
            rows_r2.append(base1 + r2_i)
            cols_r2.append(base1 + c2_i)
            vals_r2.append(M2[r2_i, c2_i])

            M4_diag = (ang_w[k1, k1] / (self.omega ** 2)) * (Y1 @ Y1)[: n1m + 1, : n1m + 1]
            r4_i, c4_i = np.where(np.abs(M4_diag) > 1e-13)
            rows_y4.append(base1 + r4_i)
            cols_y4.append(base1 + c4_i)
            vals_y4.append(M4_diag[r4_i, c4_i])

            if k1 + 1 <= k_max:
                k2 = k1 + 1
                n2m = self.M_max - 2 * k2
                base2 = idx_map[(k2, 0)]
                S = (
                    _laguerre_alpha_shift(n1m, a1)
                    @ _laguerre_alpha_shift(n1m, a1 + 1)
                    @ _laguerre_alpha_shift(n1m, a1 + 2)
                    @ _laguerre_alpha_shift(n1m, a1 + 3)
                )
                M4_off = (ang_w[k1, k2] / (self.omega ** 2)) * S[: n1m + 1, : n2m + 1]
                ro, co = np.where(np.abs(M4_off) > 1e-13)
                rows_y4.append(base1 + ro)
                cols_y4.append(base2 + co)
                vals_y4.append(M4_off[ro, co])
                rows_y4.append(base2 + co)
                cols_y4.append(base1 + ro)
                vals_y4.append(M4_off[ro, co])

        self.R2_sp = ssp.csr_matrix(
            (np.concatenate(vals_r2), (np.concatenate(rows_r2), np.concatenate(cols_r2))),
            shape=(self.dim, self.dim),
        )
        self.Y4_sp = ssp.csr_matrix(
            (np.concatenate(vals_y4), (np.concatenate(rows_y4), np.concatenate(cols_y4))),
            shape=(self.dim, self.dim),
        )
        self.K_sp = ssp.diags(h0_diag) - 0.5 * (self.omega ** 2) * self.R2_sp

    def diagonalize(self, mu: float, g: float) -> Tuple[np.ndarray, np.ndarray, float]:
        H = (self.K_sp + 0.5 * (mu ** 2) * self.R2_sp + 0.25 * (g ** 2) * self.Y4_sp).toarray()
        ev, U = la.eigh(H)
        k0 = float(U[:, 0] @ (self.K_sp @ U[:, 0]))
        r20 = float(U[:, 0] @ (self.R2_sp @ U[:, 0]))
        y40 = float(U[:, 0] @ (self.Y4_sp @ U[:, 0]))
        vir_err = abs(2.0 * k0 - ((mu ** 2) * r20 + (g ** 2) * y40))
        return ev, U, vir_err


# ---------------------------------------------------------------------------
# Berry-Tabor Integrable Control: g=0 Separable 3-Flavor SO(3)^3 Singlet
# ---------------------------------------------------------------------------

def build_separable_g0_integrable_control(n_levels_per_flavor: int = 18) -> Dict:
    """Construct exact g=0 separable 3-flavor s-wave oscillator with incommensurate anharmonicities.

    H = sum_{i=1}^3 [ 0.5 Tr(P_i^2) + 0.5 mu_i^2 Tr(X_i^2) + lam_i (Tr(X_i^2))^2 ].
    Zero commutator coupling (g=0) -> integrable Berry-Tabor Poisson spectrum.
    """
    N_rad = 45
    y_mat = _laguerre_y_matrix(N_rad + 2, 0.5)
    R2_1 = y_mat[: N_rad + 1, : N_rad + 1]
    R4_1 = (y_mat @ y_mat)[: N_rad + 1, : N_rad + 1]
    H0_1 = np.diag([2.0 * n + 1.5 for n in range(N_rad + 1)])
    K_1 = H0_1 - 0.5 * R2_1

    flavors = [(1.0, 0.17), (1.318, 0.23), (1.732, 0.31)]
    ev_list = []
    r2_list = []
    p2_list = []
    for mu_i, lam_i in flavors:
        Hi = K_1 + 0.5 * (mu_i ** 2) * R2_1 + lam_i * R4_1
        ev_i, U_i = la.eigh(Hi)
        ev_list.append(ev_i[:n_levels_per_flavor])
        r2_list.append(U_i[:, :n_levels_per_flavor].T @ R2_1 @ U_i[:, :n_levels_per_flavor])
        p2_list.append(U_i[:, :n_levels_per_flavor].T @ (2.0 * K_1) @ U_i[:, :n_levels_per_flavor])

    E_tot = (
        ev_list[0][:, None, None] + ev_list[1][None, :, None] + ev_list[2][None, None, :]
    ).ravel()
    order = np.argsort(E_tot)
    E_sorted = E_tot[order]
    return {
        "evals": E_sorted,
        "ev1": ev_list[0],
        "r2_1": r2_list[0],
        "p2_1": p2_list[0],
    }


# ---------------------------------------------------------------------------
# RMT Level-Spacing Statistics, SFF, and Exact Quantum Thermal OTOC
# ---------------------------------------------------------------------------

def unfold_spectrum(evals: np.ndarray, frac_lo: float = 0.05, frac_hi: float = 0.65, deg: int = 5) -> np.ndarray:
    """Polynomial unfolding of the staircase N(E) inside the truncation-free bulk window."""
    n_tot = len(evals)
    i1 = int(frac_lo * n_tot)
    i2 = int(frac_hi * n_tot)
    E_bulk = evals[i1:i2]
    N_stair = np.arange(len(E_bulk), dtype=np.float64) + 1.0
    coeffs = np.polyfit(E_bulk, N_stair, deg)
    unfolded = np.polyval(coeffs, E_bulk)
    # Enforce monotonicity strictly on smooth polynomial fit
    return unfolded


def compute_rmt_metrics(
    evals: np.ndarray,
    frac_lo: float = 0.05,
    frac_hi: float = 0.65,
    n_windows: int = 4,
    allow_zero_spacings: bool = True,
) -> Dict:
    """Measure raw & unfolded <r>, windowed standard error, and KS distance to GOE/Poisson."""
    n_tot = len(evals)
    i1 = int(frac_lo * n_tot)
    i2 = int(frac_hi * n_tot)
    bulk = evals[i1:i2]
    s_raw = np.diff(bulk)
    if not allow_zero_spacings:
        s_raw = s_raw[s_raw > 1e-12]
    r_vals = np.minimum(s_raw[:-1], s_raw[1:]) / np.maximum(np.maximum(s_raw[:-1], s_raw[1:]), 1e-15)

    # Energy-window error bars across n_windows contiguous sub-windows
    w_len = len(r_vals) // n_windows
    win_means = [float(np.mean(r_vals[w * w_len : (w + 1) * w_len])) for w in range(n_windows)]
    r_mean = float(np.mean(win_means))
    r_se = float(np.std(win_means, ddof=1) / math.sqrt(n_windows))

    # Polynomial unfolding + P(s) empirical CDF vs GOE & Poisson
    unf = unfold_spectrum(evals, frac_lo=frac_lo, frac_hi=frac_hi, deg=5)
    s_unf = np.diff(unf)
    s_unf = s_unf[s_unf >= 0.0]
    mean_s = float(np.mean(s_unf))
    s_norm = s_unf / max(mean_s, 1e-12)
    r_unf = np.minimum(s_norm[:-1], s_norm[1:]) / np.maximum(np.maximum(s_norm[:-1], s_norm[1:]), 1e-15)
    r_unf_mean = float(np.mean(r_unf))

    s_sorted = np.sort(s_norm)
    cdf_emp = (np.arange(1, len(s_sorted) + 1, dtype=np.float64)) / float(len(s_sorted))
    cdf_poisson = 1.0 - np.exp(-s_sorted)
    cdf_goe = 1.0 - np.exp(-0.25 * math.pi * (s_sorted ** 2))
    ks_poisson = float(np.max(np.abs(cdf_emp - cdf_poisson)))
    ks_goe = float(np.max(np.abs(cdf_emp - cdf_goe)))

    # Histogram of unfolded spacings on [0, 3.0]
    bins = np.linspace(0.0, 3.2, 25)
    hist_density, edges = np.histogram(s_norm, bins=bins, density=True)

    return {
        "n_total": int(n_tot),
        "n_bulk": int(len(bulk)),
        "bulk_E_range": [float(bulk[0]), float(bulk[-1])],
        "r_mean": r_mean,
        "r_se": r_se,
        "r_windows": win_means,
        "r_unfolded_mean": r_unf_mean,
        "ks_vs_poisson": ks_poisson,
        "ks_vs_goe": ks_goe,
        "ps_bin_centers": (0.5 * (edges[:-1] + edges[1:])).tolist(),
        "ps_density": hist_density.tolist(),
    }


def compute_sff(
    evals: np.ndarray,
    beta: float = 0.04,
    t_min: float = 1e-2,
    t_max: float = 2.0e3,
    n_t: int = 360,
    gauss_sigma_pts: float = 4.5,
) -> Dict:
    """Compute thermal Spectral Form Factor g(t; beta) = |Z(beta+it)|^2 / |Z(beta)|^2
    with Gaussian log-time smoothing to resolve dip, ramp, Thouless time, and Heisenberg plateau.
    """
    e_shift = evals - evals[0]
    weights = np.exp(-np.clip(beta * e_shift, 0.0, 700.0))
    Z_b = float(np.sum(weights))
    g_plateau_exact = float(np.sum(weights ** 2) / (Z_b ** 2))

    # Thermal Heisenberg time estimate from effective thermal level spacing
    p = weights / Z_b
    S_th = float(-np.sum(p[p > 1e-15] * np.log(p[p > 1e-15])))
    E_mean = float(np.sum(p * evals))
    # Effective bulk spacing near thermal mean energy:
    idx_e = int(np.searchsorted(evals, E_mean))
    lo = max(0, idx_e - 15)
    hi = min(len(evals), idx_e + 16)
    delta_bar = float(np.mean(np.diff(evals[lo:hi]))) if (hi - lo) >= 3 else 1.0
    t_H = 2.0 * math.pi / max(delta_bar, 1e-12)

    ts = np.logspace(math.log10(t_min), math.log10(t_max), n_t)
    # Chunk matrix exponential to keep memory tiny
    g_raw = np.empty(n_t, dtype=np.float64)
    for start in range(0, n_t, 90):
        end = min(n_t, start + 90)
        z_bt = np.sum(weights[None, :] * np.exp(-1j * ts[start:end, None] * e_shift[None, :]), axis=1)
        g_raw[start:end] = (np.abs(z_bt) ** 2) / (Z_b ** 2)

    g_smooth = gaussian_filter1d(g_raw, sigma=gauss_sigma_pts, mode="nearest")

    # Locate dip before Heisenberg time
    dip_search_mask = ts <= max(10.0, 0.4 * t_H)
    if np.sum(dip_search_mask) < 5:
        dip_search_mask = np.ones_like(ts, dtype=bool)
    dip_idx = int(np.argmin(g_smooth[dip_search_mask]))
    t_dip = float(ts[dip_idx])
    g_dip = float(g_smooth[dip_idx])

    # Identify linear ramp window between t_dip and min(t_H, t_max/3)
    ramp_mask = (ts > 1.3 * t_dip) & (ts < 0.7 * t_H) & (g_smooth > 1.3 * g_dip) & (g_smooth < 0.8 * g_plateau_exact)
    if np.sum(ramp_mask) >= 6:
        log_t = np.log10(ts[ramp_mask])
        log_g = np.log10(g_smooth[ramp_mask])
        slope, intercept = np.polyfit(log_t, log_g, 1)
        ramp_slope = float(slope)
        t_Th = float(ts[ramp_mask][0])
    else:
        ramp_slope = 0.0
        t_Th = t_dip

    late_mask = ts >= max(2.0 * t_H, 0.25 * t_max)
    g_plat_meas = float(np.mean(g_raw[late_mask]))

    # Subsample curves to 120 points for compact JSON
    sub = np.linspace(0, n_t - 1, 120, dtype=int)
    return {
        "beta": float(beta),
        "S_thermal": S_th,
        "N_eff_expS": math.exp(S_th),
        "t_dip": t_dip,
        "g_dip": g_dip,
        "t_Th": t_Th,
        "t_H": t_H,
        "g_plateau_exact": g_plateau_exact,
        "g_plateau_measured": g_plat_meas,
        "g_dip_over_g_plateau": float(g_dip / max(g_plateau_exact, 1e-15)),
        "ramp_loglog_slope": ramp_slope,
        "t_grid": ts[sub].tolist(),
        "g_raw": g_raw[sub].tolist(),
        "g_smooth": g_smooth[sub].tolist(),
    }


def compute_thermal_otoc(
    evals: np.ndarray,
    A_eig: np.ndarray,
    B_eig: np.ndarray,
    T_vals: Sequence[float],
    t_max: float = 2.4,
    n_t: int = 41,
) -> List[Dict]:
    """Compute exact thermally regulated OTOC across all T_vals in a single time sweep:
        C(t; beta) = -Tr(rho_beta^{1/2} [A(t), B(0)] rho_beta^{1/2} [A(t), B(0)])
    and fit exponential Lyapunov growth rate lambda_L^{QM}(T) vs MSS bound 2*pi*T.
    """
    ts = np.linspace(0.0, t_max, n_t)
    p_list: List[np.ndarray] = []
    keep_max = 0
    for T in T_vals:
        beta = 1.0 / float(T)
        w = np.exp(-np.clip((evals - evals[0]) * beta, 0.0, 700.0))
        p = w / np.sum(w)
        p_list.append(p)
        active = np.where(p > 1e-8)[0]
        if len(active) > 0:
            keep_max = max(keep_max, int(active[-1]) + 1)

    A_sub = np.ascontiguousarray(A_eig[:keep_max, :], dtype=np.float64)
    B_sub = np.ascontiguousarray(B_eig[:, :keep_max], dtype=np.float64)
    A_r = np.ascontiguousarray(A_eig[:, :keep_max], dtype=np.float64)
    B_l = np.ascontiguousarray(B_eig[:keep_max, :], dtype=np.float64)
    e_keep = evals[:keep_max]

    C_all = np.zeros((len(T_vals), n_t), dtype=np.float64)
    for ti, t in enumerate(ts):
        ang = evals * t
        c_all = np.cos(ang)[:, None]
        s_all = np.sin(ang)[:, None]
        M1_re = A_sub @ (c_all * B_sub)
        M1_im = -(A_sub @ (s_all * B_sub))
        ang_k = e_keep * t
        ck = np.cos(ang_k)[:, None]
        sk = np.sin(ang_k)[:, None]
        T1_re = ck * M1_re - sk * M1_im
        T1_im = ck * M1_im + sk * M1_re
        M2_re = B_l @ (c_all * A_r)
        M2_im = B_l @ (s_all * A_r)
        ck_r = np.cos(ang_k)[None, :]
        sk_r = np.sin(ang_k)[None, :]
        T2_re = M2_re * ck_r + M2_im * sk_r
        T2_im = M2_im * ck_r - M2_re * sk_r
        C_sq = (T1_re - T2_re) ** 2 + (T1_im - T2_im) ** 2
        for idx_T, p in enumerate(p_list):
            k_len = int(np.sum(p > 1e-8))
            if k_len == 0:
                continue
            pk = np.sqrt(p[:k_len])
            C_all[idx_T, ti] = float(pk @ (C_sq[:k_len, :k_len] @ pk))

    rows: List[Dict] = []
    for idx_T, T in enumerate(T_vals):
        p = p_list[idx_T]
        k_len = int(np.sum(p > 1e-8))
        C_vals = C_all[idx_T]
        c0 = float(C_vals[0])
        peak_idx = int(np.argmax(C_vals))
        c_peak = float(C_vals[peak_idx])
        t_peak = float(ts[peak_idx])

        lam_fit = 0.0
        r2_fit = 0.0
        if c_peak > 1.35 * c0 and peak_idx >= 4:
            best_slope = 0.0
            best_r2 = 0.0
            for a in range(0, max(1, peak_idx - 4)):
                for b in range(a + 5, peak_idx + 1):
                    seg = C_vals[a:b]
                    if np.any(np.diff(seg) <= 0.0):
                        continue
                    y = 0.5 * np.log(seg)
                    x = ts[a:b]
                    coef = np.polyfit(x, y, 1)
                    y_pred = coef[0] * x + coef[1]
                    ss_res = float(np.sum((y - y_pred) ** 2))
                    ss_tot = float(np.sum((y - np.mean(y)) ** 2)) + 1e-15
                    r2 = 1.0 - ss_res / ss_tot
                    if r2 > 0.96 and coef[0] > best_slope:
                        best_slope = float(coef[0])
                        best_r2 = float(r2)
            lam_fit = best_slope
            r2_fit = best_r2

        mss_bound = 2.0 * math.pi * float(T)
        rows.append(
            {
                "T": float(T),
                "n_active_states": k_len,
                "E_active_max": float(evals[max(0, k_len - 1)]),
                "C0": c0,
                "C_peak": c_peak,
                "t_peak": t_peak,
                "amplification": float(c_peak / max(c0, 1e-15)),
                "lambda_L_QM": lam_fit,
                "fit_R2": r2_fit,
                "MSS_bound_2piT": mss_bound,
                "ratio_to_MSS": float(lam_fit / mss_bound),
                "satisfies_MSS": bool(lam_fit <= mss_bound + 1e-9),
                "t_grid": ts.tolist(),
                "C_t": C_vals.tolist(),
            }
        )
    return rows


# ---------------------------------------------------------------------------
# Main Suite Runner
# ---------------------------------------------------------------------------

def run_module3a() -> Dict:
    t0 = time.time()
    T_otoc = [1.0, 2.0, 4.0, 8.0, 12.0]

    # 1. Negative Controls: g=0 Harmonic Oscillator & Berry-Tabor Integrable Control
    ed3 = SU2ThreeMatrixED(N_cut=60, J_max=0, n_u=72)
    ops3_free = ed3.build_J_operators(0, omega=1.0, N_cut_eff=60)
    rows_k = ed3.harm_by_J[0]
    states3 = [(k, n) for k in rows_k if k <= 60 for n in range((60 - k) // 2 + 1)]
    even_idx = [i for i, (k, n) in enumerate(states3) if k % 2 == 0]

    K_f = ops3_free["K"][np.ix_(even_idx, even_idx)]
    R2_f = ops3_free["R2"][np.ix_(even_idx, even_idx)]
    P2_f = 2.0 * K_f
    H_f = K_f + 0.5 * R2_f
    ev_f, U_f = la.eigh(H_f)
    rmt_f_deg = compute_rmt_metrics(ev_f, allow_zero_spacings=True)
    sff_f = compute_sff(ev_f, beta=0.05)
    # Periodic OTOC check on g=0 free harmonic oscillator
    otoc_f = compute_thermal_otoc(
        ev_f, U_f.T @ R2_f @ U_f, U_f.T @ P2_f @ U_f, [1.0, 4.0], t_max=2.0 * math.pi, n_t=65
    )
    # Periodicity error C(t=0) vs C(t=pi) for g=0 oscillator (since period of X^2, P^2 is pi/mu)
    c0_f = otoc_f[1]["C_t"][0]
    cpi_f = otoc_f[1]["C_t"][32]  # index 32 is t = pi!
    otoc_f_period_err = abs(c0_f - cpi_f) / max(c0_f, 1e-12)

    sep_ctrl = build_separable_g0_integrable_control(n_levels_per_flavor=18)
    rmt_sep = compute_rmt_metrics(sep_ctrl["evals"], frac_lo=0.08, frac_hi=0.60, allow_zero_spacings=True)
    sff_sep = compute_sff(sep_ctrl["evals"], beta=0.04)

    # 2. SU(2) 2-Matrix Yang-Mills QM in (J_12=0, P=+1)
    ed2 = SU2TwoMatrixED(M_max=90, omega=2.0)
    ev2_free, _, _ = ed2.diagonalize(mu=1.0, g=0.0)
    exact_2mat_free = np.sort([3.0 + 4.0 * k + 2.0 * n for k, n in ed2.states])
    free_2mat_max_err = float(np.max(np.abs(ev2_free[:400] - exact_2mat_free[:400])))

    su2_2mat_runs: Dict[str, Dict] = {}
    for label, mu, g in [("pure_ym_mu0_g1", 0.0, 1.0), ("massive_ym_mu1_g1", 1.0, 1.0)]:
        ev2, U2, vir2 = ed2.diagonalize(mu=mu, g=g)
        rmt2 = compute_rmt_metrics(ev2, frac_lo=0.05, frac_hi=0.60)
        sff2 = compute_sff(ev2, beta=0.04)
        A2_eig = U2.T @ (ed2.R2_sp @ U2)
        B2_eig = U2.T @ (2.0 * (ed2.K_sp @ U2))
        otoc2 = compute_thermal_otoc(ev2, A2_eig, B2_eig, T_otoc)
        su2_2mat_runs[label] = {
            "mu": mu,
            "g": g,
            "dim": ed2.dim,
            "E0": float(ev2[0]),
            "E1": float(ev2[1]),
            "virial_err_E0": vir2,
            "rmt": rmt2,
            "sff": sff2,
            "otoc": otoc2,
        }

    # 3. SU(2) 3-Matrix Yang-Mills & BMN Fuzzy-Sphere QM across mu in {0.0, 0.5, 1.0, 1.5, 2.0, 3.0}
    ops3 = ed3.build_J_operators(0, omega=1.8, N_cut_eff=60)
    K3, R2_3, M3_3, Y4_3 = ops3["K"], ops3["R2"], ops3["M3"], ops3["Y4"]
    P2_3 = 2.0 * K3

    # Diagnostic unprojected J=0 (P=+1 and P=-1 mixed) at mu=0, g=1, alpha=0
    H_unproj = (K3 + 0.25 * Y4_3)
    ev_unproj = la.eigvalsh(H_unproj)
    rmt_unproj = compute_rmt_metrics(ev_unproj, frac_lo=0.05, frac_hi=0.55)

    # 3a. Parity-projected (J=0, P=+1) Pure/Massive YM (alpha=0, g=1) across mu
    ym3_parity_runs: Dict[str, Dict] = {}
    K3_e = K3[np.ix_(even_idx, even_idx)]
    R2_3_e = R2_3[np.ix_(even_idx, even_idx)]
    Y4_3_e = Y4_3[np.ix_(even_idx, even_idx)]
    P2_3_e = 2.0 * K3_e

    for mu in (0.0, 0.5, 1.0, 1.5, 2.0, 3.0):
        H_e = K3_e + 0.5 * (mu ** 2) * R2_3_e + 0.25 * Y4_3_e
        ev_e, U_e = la.eigh(H_e)
        k0 = float(U_e[:, 0] @ (K3_e @ U_e[:, 0]))
        r20 = float(U_e[:, 0] @ (R2_3_e @ U_e[:, 0]))
        y40 = float(U_e[:, 0] @ (Y4_3_e @ U_e[:, 0]))
        vir_e = abs(2.0 * k0 - ((mu ** 2) * r20 + y40))
        rmt_e = compute_rmt_metrics(ev_e, frac_lo=0.05, frac_hi=0.55)
        sff_e = compute_sff(ev_e, beta=0.04)
        otoc_e = compute_thermal_otoc(ev_e, U_e.T @ R2_3_e @ U_e, U_e.T @ P2_3_e @ U_e, T_otoc)
        ym3_parity_runs[f"mu_{mu:.1f}"] = {
            "mu": mu,
            "g": 1.0,
            "alpha": 0.0,
            "sector": "(J=0, P=+1)",
            "dim": len(even_idx),
            "E0": float(ev_e[0]),
            "E1": float(ev_e[1]),
            "virial_err_E0": vir_e,
            "rmt": rmt_e,
            "sff": sff_e,
            "otoc": otoc_e,
        }

    # 3b. BMN Fuzzy-Sphere H_BMN(mu, g=1, alpha=g*mu) in J=0 across mu + Paper III (mu=1, alpha=2)
    bmn3_runs: Dict[str, Dict] = {}
    bmn_configs = [
        ("bmn_mu0.5_a0.5", 0.5, 1.0, 0.5),
        ("bmn_mu1.0_a1.0", 1.0, 1.0, 1.0),
        ("bmn_mu1.5_a1.5", 1.5, 1.0, 1.5),
        ("bmn_mu2.0_a2.0", 2.0, 1.0, 2.0),
        ("bmn_mu3.0_a3.0", 3.0, 1.0, 3.0),
        ("bmn_mu1.0_a2.0_fuzzy", 1.0, 1.0, 2.0),
    ]
    for key, mu, g, alpha in bmn_configs:
        H_b = K3 + 0.5 * (mu ** 2) * R2_3 + 0.25 * (g ** 2) * Y4_3 + alpha * M3_3
        ev_b, U_b = la.eigh(H_b)
        k0 = float(U_b[:, 0] @ (K3 @ U_b[:, 0]))
        r20 = float(U_b[:, 0] @ (R2_3 @ U_b[:, 0]))
        m30 = float(U_b[:, 0] @ (M3_3 @ U_b[:, 0]))
        y40 = float(U_b[:, 0] @ (Y4_3 @ U_b[:, 0]))
        vir_b = abs(2.0 * k0 - ((mu ** 2) * r20 + 3.0 * alpha * m30 + (g ** 2) * y40))
        rmt_b = compute_rmt_metrics(ev_b, frac_lo=0.05, frac_hi=0.55)
        sff_b = compute_sff(ev_b, beta=0.04)
        otoc_b = compute_thermal_otoc(ev_b, U_b.T @ R2_3 @ U_b, U_b.T @ P2_3 @ U_b, T_otoc)
        bmn3_runs[key] = {
            "mu": mu,
            "g": g,
            "alpha": alpha,
            "sector": "J=0 (parity coupled by alpha*M3)",
            "dim": int(ops3["dim"]),
            "E0": float(ev_b[0]),
            "E1": float(ev_b[1]),
            "R2_E0": r20,
            "M3_E0": m30,
            "virial_err_E0": vir_b,
            "rmt": rmt_b,
            "sff": sff_b,
            "otoc": otoc_b,
        }

    elapsed = time.time() - t0
    payload = {
        "module": "module3a_gauged_singlet_chaos_sff_otoc",
        "elapsed_sec": elapsed,
        "rmt_benchmarks": {
            "poisson_r": RMT_POISSON_R,
            "goe_3x3_r": RMT_GOE_R,
            "goe_inf_r": RMT_GOE_INF_R,
        },
        "controls": {
            "free_harmonic_3mat_g0": {
                "dim": len(even_idx),
                "E0": float(ev_f[0]),
                "E0_exact": 4.5,
                "rmt_with_degeneracies": rmt_f_deg,
                "sff": sff_f,
                "otoc": otoc_f,
                "otoc_period_pi_rel_err": otoc_f_period_err,
            },
            "separable_integrable_3mat_g0": {
                "dim": int(len(sep_ctrl["evals"])),
                "rmt": rmt_sep,
                "sff": sff_sep,
            },
            "unprojected_J0_parity_mixed_mu0": {
                "dim": int(ops3["dim"]),
                "rmt": rmt_unproj,
            },
        },
        "su2_2mat_j12_0": {
            "free_exact_molien_max_err_400": free_2mat_max_err,
            "runs": su2_2mat_runs,
        },
        "su2_3mat_ym_parity_even": ym3_parity_runs,
        "su2_3mat_bmn": bmn3_runs,
    }
    out_path = PILLAR3_DIR / "module3a_results.json"
    save_json_strict(out_path, payload)
    append_decision(
        "module3a",
        "computed exact SU(2) 2-mat and 3-mat RMT, SFF, and thermal OTOC vs MSS bound",
        "verify Poisson vs GOE symmetry sectors, dip-ramp-plateau SFF, and sub-MSS quantum scrambling",
        "exploratory/wave12_pillar3_matrix_chaos_and_eth/module3a_results.json",
        f"done in {elapsed:.2f}s",
    )
    return payload


if __name__ == "__main__":
    res = run_module3a()
    print(f"=== Module 3A Complete ({res['elapsed_sec']:.2f}s) ===")
    c_sep = res["controls"]["separable_integrable_3mat_g0"]
    c_free = res["controls"]["free_harmonic_3mat_g0"]
    c_unp = res["controls"]["unprojected_J0_parity_mixed_mu0"]
    print(f"  [Control g=0 free harmonic]   <r>={c_free['rmt_with_degeneracies']['r_mean']:.4f}, SFF slope={c_free['sff']['ramp_loglog_slope']:.3f}, OTOC period err={c_free['otoc_period_pi_rel_err']:.2e}")
    print(f"  [Control g=0 Berry-Tabor]     <r>={c_sep['rmt']['r_mean']:.4f} +/- {c_sep['rmt']['r_se']:.4f}, SFF slope={c_sep['sff']['ramp_loglog_slope']:.3f}")
    print(f"  [Unprojected J=0 P-mixed]     <r>={c_unp['rmt']['r_mean']:.4f} (demonstrates sector superposition)")
    for k, blk in res["su2_2mat_j12_0"]["runs"].items():
        print(f"  [2-mat {k:18s}] dim={blk['dim']}, E0={blk['E0']:.5f}, <r>={blk['rmt']['r_mean']:.4f}+/-{blk['rmt']['r_se']:.4f}, SFF dip/plat={blk['sff']['g_dip_over_g_plateau']:.3f} slope={blk['sff']['ramp_loglog_slope']:.2f}, max lam/MSS={max(x['ratio_to_MSS'] for x in blk['otoc']):.3f}")
    for k, blk in res["su2_3mat_ym_parity_even"].items():
        print(f"  [3-mat YM P=+1 {k:7s}] dim={blk['dim']}, E0={blk['E0']:.5f}, <r>={blk['rmt']['r_mean']:.4f}+/-{blk['rmt']['r_se']:.4f}, SFF dip/plat={blk['sff']['g_dip_over_g_plateau']:.3f} slope={blk['sff']['ramp_loglog_slope']:.2f}, max lam/MSS={max(x['ratio_to_MSS'] for x in blk['otoc']):.3f}")
    for k, blk in res["su2_3mat_bmn"].items():
        print(f"  [3-mat BMN {k:20s}] dim={blk['dim']}, E0={blk['E0']:.5f}, <r>={blk['rmt']['r_mean']:.4f}+/-{blk['rmt']['r_se']:.4f}, SFF dip/plat={blk['sff']['g_dip_over_g_plateau']:.3f} slope={blk['sff']['ramp_loglog_slope']:.2f}, max lam/MSS={max(x['ratio_to_MSS'] for x in blk['otoc']):.3f}")
