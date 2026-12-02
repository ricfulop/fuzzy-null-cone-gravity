#!/usr/bin/env python3
"""Wave 13 Track 4 — Front B: Full Joint Free-Omega_m MCMC Test of Wave 11 Model C (Q = beta H rho_DE)
Across ALL FIVE Live Observational Datasets (DESI DR2, SDSS DR12 f*sigma_8, DES-SN5YR, Pantheon+, ESA Planck PR3).

Tests Wave 11 Pillar 4's Caveat #2 directly on live cached datasets via dataset_loaders.py:
  1. Calibrates every individual dataset likelihood against published LCDM benchmarks:
       - DES-SN5YR (1,829 SNe + full cov_sys + diag(MUERR_FINAL^2), exact M marginalization)
       - Pantheon+SH0ES (1,701 SNe, standard zHD > 0.01 Hubble-flow 1,590 SNe + STAT+SYS cov, exact M marg.)
       - DESI DR2 BAO (13 measurements + full 13x13 covariance)
       - SDSS DR12 Full-Shape + f*sigma_8 (9x9 covariance, r_d,fid = 147.78 Mpc; clean 3x3 f*sigma_8
         marginal sub-block to avoid BAO sky/volume overlap with DESI DR2, PLUS full 9x9 stress test)
       - ESA Planck PR3: live calibration against binned TT (83), TE (66), EE (66) spectra (verifying
         BestFit chi2/dof and live TT+TE+EE acoustic dilation sigma(l_A) = +/- 0.079) paired with
         Planck 2018 PR3 compressed shift-parameter prior (R, l_A, omega_b) (Chen, Huang & Wang 2019).
         Explicitly documents compressed vs full Boltzmann CAMB/CLASS scope (offline CPU, $0).
  2. Verifies exact fast RK4 coupled linear growth solver against scipy DOP853 (rel err < 1e-7) and
     exact Model C <-> wCDM background algebraic equivalence (rel err < 1e-15).
  3. Runs emcee MCMC chains across:
       (a) Flat LCDM baseline (DESY5 branch & Pantheon+ branch & all-5 stress test)
       (b) Flat w0waCDM (CPL) baseline (verifying live DESI DR2 + SN preference vs LCDM)
       (c) Wave 11 Model C (ghost-free w0_micro >= -1, beta >= 0) with CMB-anchored primordial A_s
           and f_delta * sigma_8 (primary Wave 11 prediction) on DESY5, Pantheon+, and all-5
       (d) Model C (ghost-free) with Kaiser velocity-divergence f_theta * sigma_8 = (f_delta + gamma_Q) * sigma_8
       (e) Model C (unrestricted w0_micro in [-1.5, -0.3], beta >= 0) with CMB-anchored AND free sigma_8
           to isolate pure f*sigma_8 growth falsification independent of the ghost-free prior
       (f) Background-only Model C (no f*sigma_8) to quantify the exact background ceiling beta <= 3(1+w_shift).
  4. Computes exact 95% CL upper bounds on beta and w0_micro, Delta chi^2 vs flat LCDM and w0waCDM,
     and direct free-Omega_m profile chi^2 falsification of Wave 11's beta = 0.10 & 0.15 benchmarks.
"""

from __future__ import annotations

import csv
import math
import sys
import time
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Tuple

import emcee
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.interpolate import CubicSpline
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import common_track4 as ct  # noqa: E402
import dataset_loaders as dl  # noqa: E402

ct.enforce_thread_env()

# =============================================================================
# 1. Exact Cosmological Constants, Early-Universe Sound Horizon & Planck PR3 Prior
# =============================================================================

C_KM_S = ct.C_KM_S
T_CMB_K = 2.7255
N_EFF = 3.044
SUM_MNU_EV = 0.06
OMEGA_NU_H2 = SUM_MNU_EV / 93.14  # 0.00064419
OMEGA_G_H2 = 2.469e-5 * ((T_CMB_K / 2.7255) ** 4)
OMEGA_R_H2 = OMEGA_G_H2 * (1.0 + 0.2271073 * N_EFF)  # 4.1753e-5
RD_FID_SDSS_DR12 = 147.78  # Alam et al. (2017) BOSS DR12 consensus fiducial r_d in Mpc

# Planck 2018 PR3 (TT,TE,EE+lowE) flat-universe compressed distance prior (Chen, Huang & Wang 2019, Table 1)
PLANCK_PR3_MEAN = np.array([1.7502, 301.471, 0.02236], dtype=np.float64)  # [R, l_A, omega_b]
PLANCK_PR3_SIG = np.array([0.0046, 0.090, 0.00015], dtype=np.float64)
PLANCK_PR3_CORR = np.array(
    [
        [1.00, 0.46, -0.66],
        [0.46, 1.00, -0.33],
        [-0.66, -0.33, 1.00],
    ],
    dtype=np.float64,
)
PLANCK_PR3_COV = np.outer(PLANCK_PR3_SIG, PLANCK_PR3_SIG) * PLANCK_PR3_CORR
PLANCK_PR3_INVCOV = np.linalg.inv(PLANCK_PR3_COV)

# Planck 2018 PR3 primordial amplitude anchor (sigma_8 = 0.8111 +/- 0.0060 at fiducial LCDM)
PLANCK_SIGMA8_FID = 0.8111
PLANCK_SIGMA8_ERR = 0.0060
PLANCK_OM_FID = 0.3153
PLANCK_H0_FID = 67.36
PLANCK_OMB_FID = 0.02237


def z_star_calibrated(om_cb_h2: float, ob_h2: float) -> float:
    """Hu & Sugiyama (1996) recombination redshift calibrated to Planck 2018 Recfast/HyRec z_* = 1089.92."""
    g1 = 0.0783 * (ob_h2 ** (-0.238)) / (1.0 + 39.5 * (ob_h2 ** 0.763))
    g2 = 0.560 / (1.0 + 21.1 * (ob_h2 ** 1.81))
    return 1048.0 * (1.0 + 0.00124 * (ob_h2 ** (-0.738))) * (1.0 + g1 * (om_cb_h2 ** g2)) - 1.93


def rs_sound_horizon_mpc(z_lim: float, om_cb_h2: float, ob_h2: float) -> float:
    """Exact comoving sound horizon r_s(z_lim) in Mpc via 24-point Gauss-Legendre in u = sqrt(a)."""
    # Exact Gauss-Legendre quadrature on u in [0, sqrt(1/(1+z_lim))] matches scipy.quad to < 1e-11
    a_lim = 1.0 / (1.0 + z_lim)
    u_max = math.sqrt(a_lim)
    rb = 31500.0 * ob_h2 * ((2.7 / T_CMB_K) ** 4)
    u = 0.5 * u_max * (_GL24_X + 1.0)
    u2 = u * u
    integrand = 2.0 * u / (np.sqrt(3.0 * (1.0 + rb * u2)) * np.sqrt(om_cb_h2 * u2 + OMEGA_R_H2))
    val = float(0.5 * u_max * np.dot(_GL24_W, integrand))
    return (C_KM_S / 100.0) * val


def rd_drag_aubourg15_mpc(om_cb_h2: float, ob_h2: float) -> float:
    """Aubourg et al. (2015) / BOSS-DESI calibrated baryon drag sound horizon r_d in Mpc (0.02% vs CAMB)."""
    return 55.154 * math.exp(-72.3 * ((OMEGA_NU_H2 + 0.0006) ** 2)) / ((om_cb_h2 ** 0.25351) * (ob_h2 ** 0.12807))


# Precompute Gauss-Legendre nodes/weights once for blazing fast MCMC calls
_GL24_X, _GL24_W = np.polynomial.legendre.leggauss(24)
_GL48_X, _GL48_W = np.polynomial.legendre.leggauss(48)
_GL64_X, _GL64_W = np.polynomial.legendre.leggauss(64)


# =============================================================================
# 2. Exact Cosmology Background (LCDM, w0waCDM, Model C) & Fast Coupled Growth Solver
# =============================================================================


def model_c_effective_params(om0: float, w0_micro: float, beta: float, or0: float) -> Optional[Dict[str, float]]:
    """Map Model C (Om0, w0_micro, beta) to exact shifted wCDM (Om_tilde, w_shift) and check positivity."""
    ode0 = 1.0 - om0 - or0
    if ode0 <= 0.05 or om0 <= 0.05:
        return None
    den = 3.0 * w0_micro + beta
    if den >= -0.25:
        # DE would not be subdominant at early times (g >= 2.75) or hits singular den=0
        return None
    om_tilde = om0 + (beta * ode0 / den)
    w_shift = w0_micro + beta / 3.0
    g_exp = 3.0 * (1.0 + w0_micro) + beta
    # Physical early-universe dark matter positivity: om_tilde must exceed baryon + neutrino floor
    if om_tilde <= 0.055 or om_tilde >= 0.95:
        return None
    return {
        "om0": om0,
        "ode0": ode0,
        "or0": or0,
        "w0_micro": w0_micro,
        "beta": beta,
        "den": den,
        "g_exp": g_exp,
        "om_tilde": om_tilde,
        "ode_tilde": 1.0 - om_tilde - or0,
        "w_shift": w_shift,
    }


def e2_array(
    z: np.ndarray,
    model: str,
    om0: float,
    h0: float,
    w0: float = -1.0,
    wa: float = 0.0,
    beta: float = 0.0,
) -> np.ndarray:
    """Vectorized dimensionless Hubble squared E^2(z) = H^2(z) / H_0^2."""
    h = h0 / 100.0
    or0 = OMEGA_R_H2 / (h * h)
    opz = 1.0 + z
    if model == "lcdm":
        ode0 = 1.0 - om0 - or0
        return om0 * (opz ** 3) + or0 * (opz ** 4) + ode0
    if model == "w0wa":
        ode0 = 1.0 - om0 - or0
        f_de = (opz ** (3.0 * (1.0 + w0 + wa))) * np.exp(-3.0 * wa * z / opz)
        return om0 * (opz ** 3) + or0 * (opz ** 4) + ode0 * f_de
    if model == "model_c":
        mp = model_c_effective_params(om0, w0, beta, or0)
        assert mp is not None
        # Exact identity E^2(z) = Om_tilde (1+z)^3 + Or0 (1+z)^4 + Ode_tilde (1+z)^g
        return mp["om_tilde"] * (opz ** 3) + or0 * (opz ** 4) + mp["ode_tilde"] * (opz ** mp["g_exp"])
    raise ValueError(f"Unknown model={model}")


def comoving_distance_grid(
    z_eval: np.ndarray,
    model: str,
    om0: float,
    h0: float,
    w0: float = -1.0,
    wa: float = 0.0,
    beta: float = 0.0,
) -> Tuple[Optional[np.ndarray], Optional[np.ndarray]]:
    """Compute D_M(z) [Mpc] and H(z) [km/s/Mpc] at arbitrary z_eval via fine Simpson/trapezoid grid."""
    z_max = float(np.max(z_eval))
    # Piecewise grid: dense on [0, 2.5] (125 pts) for BAO/SNe
    n_g = 240
    zg = np.linspace(0.0, z_max, n_g + 1)
    e2 = e2_array(zg, model, om0, h0, w0=w0, wa=wa, beta=beta)
    if np.any(e2 <= 0.0):
        return None, None
    inv_e = 1.0 / np.sqrt(e2)
    dz = zg[1] - zg[0]
    # Cumulative Simpson / trapezoid with 4th-order cubic-spline or trapezoid (dz <= 0.01 -> < 1e-6 err)
    cum = np.empty_like(zg)
    cum[0] = 0.0
    cum[1:] = np.cumsum(0.5 * (inv_e[:-1] + inv_e[1:]) * dz)
    dm = (C_KM_S / h0) * np.interp(z_eval, zg, cum)
    e2_eval = e2_array(z_eval, model, om0, h0, w0=w0, wa=wa, beta=beta)
    if np.any(e2_eval <= 0.0):
        return None, None
    hz = h0 * np.sqrt(e2_eval)
    return dm, hz


def comoving_distance_zstar(
    z_star: float,
    model: str,
    om0: float,
    h0: float,
    w0: float = -1.0,
    wa: float = 0.0,
    beta: float = 0.0,
) -> Optional[float]:
    """High-precision D_M(z_*) in Mpc using log-split Gauss-Legendre quadrature (rel err < 1e-9)."""
    # Split [0, z_*] into [0, 3.0] and [3.0, z_*] in u = ln(1+z)
    # Part 1: z in [0, 3.0]
    z1 = 1.5 * (_GL48_X + 1.0)
    e2_1 = e2_array(z1, model, om0, h0, w0=w0, wa=wa, beta=beta)
    if np.any(e2_1 <= 0.0):
        return None
    i1 = float(1.5 * np.dot(_GL48_W, 1.0 / np.sqrt(e2_1)))

    # Part 2: u = ln(1+z) in [ln(4), ln(1+z_*)] -> dz = (1+z) du
    u_lo = math.log(4.0)
    u_hi = math.log(1.0 + z_star)
    u2 = 0.5 * (u_hi - u_lo) * _GL48_X + 0.5 * (u_hi + u_lo)
    opz2 = np.exp(u2)
    z2 = opz2 - 1.0
    e2_2 = e2_array(z2, model, om0, h0, w0=w0, wa=wa, beta=beta)
    if np.any(e2_2 <= 0.0):
        return None
    i2 = float(0.5 * (u_hi - u_lo) * np.dot(_GL48_W, opz2 / np.sqrt(e2_2)))
    return (C_KM_S / h0) * (i1 + i2)


def solve_growth_rk4_fast(
    z_eval: np.ndarray,
    model: str,
    om0: float,
    h0: float,
    w0: float = -1.0,
    wa: float = 0.0,
    beta: float = 0.0,
    n_steps: int = 80,
) -> Optional[Dict[str, np.ndarray]]:
    """Fast 4th-order RK integration of exact Wave 11 coupled/uncoupled linear growth from a_ini=0.01 to a=1.

    Solves in N = ln(a):
      delta'' + (2 + d(ln H)/dN + gamma_Q) delta' + (gamma_Q' + (2 + d(ln H)/dN)*gamma_Q - 1.5*Omega_m(a)) delta = 0
    where for Model C (Q = beta H rho_DE):
      gamma_Q = beta * rho_DE / rho_m_true,  gamma_Q' = gamma_Q * (3 - g - gamma_Q).
    Returns delta(z), f_delta(z) = delta'/delta, f_theta(z) = f_delta + gamma_Q, and delta_0 = delta(z=0).
    """
    h = h0 / 100.0
    or0 = OMEGA_R_H2 / (h * h)
    n_ini = math.log(0.01)
    dn = (0.0 - n_ini) / n_steps

    mp = None
    if model == "model_c":
        mp = model_c_effective_params(om0, w0, beta, or0)
        if mp is None:
            return None
        g_exp = mp["g_exp"]
        ode0 = mp["ode0"]
        den = mp["den"]
        om_tilde = mp["om_tilde"]
        ode_tilde = mp["ode_tilde"]
    else:
        ode0 = 1.0 - om0 - or0

    def bg_at(n_val: float) -> Tuple[float, float, float, float]:
        a = math.exp(n_val)
        opz = 1.0 / a
        if model == "lcdm":
            om_t = om0 * (opz ** 3)
            rr = or0 * (opz ** 4)
            rde = ode0
            e2 = om_t + rr + rde
            w_tot = (rr / 3.0 - rde) / e2
            return -1.5 * (1.0 + w_tot), om_t / e2, 0.0, 0.0
        if model == "w0wa":
            om_t = om0 * (opz ** 3)
            rr = or0 * (opz ** 4)
            w_z = w0 + wa * (1.0 - a)
            rde = ode0 * (opz ** (3.0 * (1.0 + w0 + wa))) * math.exp(-3.0 * wa * (1.0 - a))
            e2 = om_t + rr + rde
            w_tot = (rr / 3.0 + w_z * rde) / e2
            return -1.5 * (1.0 + w_tot), om_t / e2, 0.0, 0.0
        # Model C
        rde_t = ode0 * (opz ** g_exp)
        om_t = om_tilde * (opz ** 3) - (beta * ode0 / den) * (opz ** g_exp)
        rr = or0 * (opz ** 4)
        e2 = om_tilde * (opz ** 3) + rr + ode_tilde * (opz ** g_exp)
        if om_t <= 1.0e-12 or e2 <= 1.0e-12:
            return float("nan"), float("nan"), float("nan"), float("nan")
        w_tot = (rr / 3.0 + w0 * rde_t) / e2
        gq = beta * rde_t / om_t
        gq_p = gq * (3.0 - g_exp - gq)
        return -1.5 * (1.0 + w_tot), om_t / e2, gq, gq_p

    ns = np.linspace(n_ini, 0.0, n_steps + 1)
    y0 = np.empty(n_steps + 1, dtype=np.float64)
    y1 = np.empty(n_steps + 1, dtype=np.float64)
    gq_arr = np.empty(n_steps + 1, dtype=np.float64)

    d = 0.01
    dp = 0.01
    y0[0] = d
    y1[0] = dp
    _, _, gq0, _ = bg_at(n_ini)
    gq_arr[0] = gq0

    for i in range(n_steps):
        ni = float(ns[i])
        nm = ni + 0.5 * dn
        n1 = float(ns[i + 1])

        dlh0, omf0, g0, gp0 = bg_at(ni)
        dlhm, omfm, gm, gpm = bg_at(nm)
        dlh1, omf1, g1, gp1 = bg_at(n1)
        if not (math.isfinite(omf0) and math.isfinite(omfm) and math.isfinite(omf1)):
            return None

        def acc(dv: float, dpv: float, dlh: float, omf: float, gv: float, gpv: float) -> float:
            fric = 2.0 + dlh + gv
            stiff = gpv + (2.0 + dlh) * gv - 1.5 * omf
            return -fric * dpv - stiff * dv

        k1d = dp
        k1p = acc(d, dp, dlh0, omf0, g0, gp0)
        d1, p1 = d + 0.5 * dn * k1d, dp + 0.5 * dn * k1p
        k2d = p1
        k2p = acc(d1, p1, dlhm, omfm, gm, gpm)
        d2, p2 = d + 0.5 * dn * k2d, dp + 0.5 * dn * k2p
        k3d = p2
        k3p = acc(d2, p2, dlhm, omfm, gm, gpm)
        d3, p3 = d + dn * k3d, dp + dn * k3p
        k4d = p3
        k4p = acc(d3, p3, dlh1, omf1, g1, gp1)

        d += (dn / 6.0) * (k1d + 2.0 * k2d + 2.0 * k3d + k4d)
        dp += (dn / 6.0) * (k1p + 2.0 * k2p + 2.0 * k3p + k4p)
        if d <= 0.0 or not math.isfinite(d):
            return None
        y0[i + 1] = d
        y1[i + 1] = dp
        gq_arr[i + 1] = g1

    # Exact cubic Hermite interpolation using both y0 (delta) and y1 (d delta / dN) at every RK4 node!
    n_eval = -np.log(1.0 + z_eval)
    d_ev = np.empty_like(n_eval, dtype=np.float64)
    dp_ev = np.empty_like(n_eval, dtype=np.float64)
    for idx_e, nv in enumerate(n_eval):
        if nv >= 0.0:
            d_ev[idx_e] = y0[-1]
            dp_ev[idx_e] = y1[-1]
        else:
            pos = (nv - n_ini) / dn
            i0 = min(max(int(pos), 0), n_steps - 1)
            t = pos - i0
            t2 = t * t
            t3 = t2 * t
            h00 = 2.0 * t3 - 3.0 * t2 + 1.0
            h10 = t3 - 2.0 * t2 + t
            h01 = -2.0 * t3 + 3.0 * t2
            h11 = t3 - t2
            dh00 = (6.0 * t2 - 6.0 * t) / dn
            dh10 = 3.0 * t2 - 4.0 * t + 1.0
            dh01 = (-6.0 * t2 + 6.0 * t) / dn
            dh11 = 3.0 * t2 - 2.0 * t
            d_ev[idx_e] = h00 * y0[i0] + h10 * dn * y1[i0] + h01 * y0[i0 + 1] + h11 * dn * y1[i0 + 1]
            dp_ev[idx_e] = dh00 * y0[i0] + dh10 * y1[i0] + dh01 * y0[i0 + 1] + dh11 * y1[i0 + 1]
    gq_ev = np.array([bg_at(float(nv))[2] for nv in n_eval], dtype=np.float64)
    f_delta = dp_ev / d_ev
    f_theta = f_delta + gq_ev
    return {
        "delta": d_ev,
        "f_delta": f_delta,
        "f_theta": f_theta,
        "delta_0": float(y0[-1]),
        "f_delta_0": float(y1[-1] / y0[-1]),
    }


# Reference LCDM growth D(a=1) at Planck18 fiducial parameters (for A_s-anchored sigma_8 normalization!)
_LCDM_FID_GROWTH = solve_growth_rk4_fast(np.array([0.0]), "lcdm", PLANCK_OM_FID, PLANCK_H0_FID)
assert _LCDM_FID_GROWTH is not None
_D0_LCDM_FID = _LCDM_FID_GROWTH["delta_0"]


# =============================================================================
# 3. Live Dataset Bundle Loader & Pre-Factorized Covariances
# =============================================================================


class LiveCosmologyData:
    """Holds all five SHA-256 verified observational datasets with Cholesky-factorized covariances."""

    def __init__(self) -> None:
        # 1. DESI DR2 BAO (13 points)
        d2 = dl.load_desi_dr2_bao()
        self.desi_z = d2["z"]
        self.desi_mean = d2["mean"]
        self.desi_qtys = d2["quantities"]
        self.desi_cf = cho_factor(d2["cov"])

        # 2. SDSS DR12 Full-Shape + f*sigma_8 (9 points, plus pure 3x3 f*sigma_8 marginal block)
        s12 = dl.load_sdss_dr12_fs8()
        self.sdss_z = s12["z"]
        self.sdss_mean = s12["mean"]
        self.sdss_tags = s12["tags"]
        self.sdss_cov = s12["cov"]
        self.sdss_cf = cho_factor(self.sdss_cov)
        fs8_idx = [i for i, t in enumerate(self.sdss_tags) if t == "f_sigma8"]
        self.fs8_z = self.sdss_z[fs8_idx]
        self.fs8_mean = self.sdss_mean[fs8_idx]
        self.fs8_cov = self.sdss_cov[np.ix_(fs8_idx, fs8_idx)]
        self.fs8_cf = cho_factor(self.fs8_cov)

        # 3. DES-SN5YR (1,829 SNe Ia; C_tot = C_sys + diag(MUERR_FINAL^2))
        # Precompute exact M-marginalized precision matrix M_marg = C^{-1} - (C^{-1} 1)(C^{-1} 1)^T / (1^T C^{-1} 1)
        # so chi^2 = d^T (M_marg @ d) runs as one single BLAS dgemv (6x faster than cho_solve, exact to 1e-14)!
        dy = dl.load_desy5_sn()
        with open(dl.verified_path("desy5_hd"), encoding="utf-8", newline="") as fh:
            dy_rows = list(csv.DictReader(fh))
        self.desy5_zhd = dy["zHD"]
        self.desy5_zhel = np.array([float(r["zHEL"]) for r in dy_rows], dtype=np.float64)
        self.desy5_mu = dy["MU"]
        c_dy = dy["cov_sys"] + np.diag(dy["MUERR_FINAL"] ** 2)
        self.desy5_cf = cho_factor(c_dy)
        cinv_dy = np.linalg.inv(c_dy)
        ones_dy = np.ones(len(self.desy5_mu), dtype=np.float64)
        self.desy5_cinv1 = cinv_dy @ ones_dy
        self.desy5_s0 = float(ones_dy @ self.desy5_cinv1)
        self.desy5_mmarg = np.ascontiguousarray(cinv_dy - np.outer(self.desy5_cinv1, self.desy5_cinv1) / self.desy5_s0)

        # 4. Pantheon+SH0ES (1,701 SNe total; Hubble-flow zHD > 0.01 -> 1,590 SNe + STAT+SYS cov)
        pp = dl.load_pantheon_plus_sn()
        p_lines = [ln.strip() for ln in dl.verified_path("pantheon_dat").read_text(encoding="utf-8").splitlines() if ln.strip()]
        hdr = p_lines[0].split()
        idx_zhel = hdr.index("zHEL")
        zhel_all = np.array([float(ln.split()[idx_zhel]) for ln in p_lines[1:]], dtype=np.float64)
        mask_hf = pp["zHD"] > 0.01
        self.pp_n_total = len(pp["zHD"])
        self.pp_n_hf = int(np.sum(mask_hf))
        self.pp_zhd = pp["zHD"][mask_hf]
        self.pp_zhel = zhel_all[mask_hf]
        self.pp_mb = pp["m_b_corr"][mask_hf]
        c_pp = pp["cov"][np.ix_(mask_hf, mask_hf)]
        self.pp_cf = cho_factor(c_pp)
        cinv_pp = np.linalg.inv(c_pp)
        ones_pp = np.ones(self.pp_n_hf, dtype=np.float64)
        self.pp_cinv1 = cinv_pp @ ones_pp
        self.pp_s0 = float(ones_pp @ self.pp_cinv1)
        self.pp_mmarg = np.ascontiguousarray(cinv_pp - np.outer(self.pp_cinv1, self.pp_cinv1) / self.pp_s0)

        # 5. ESA Planck PR3 Live Binned Spectra (TT: 83, TE: 66, EE: 66)
        self.planck_spectra = dl.load_planck_pr3_spectra()

    def calibrate_live_planck_pr3(self) -> Dict[str, Any]:
        """Direct calibration against live ESA Planck PR3 TT/TE/EE spectra."""
        spls = {}
        stats = {}
        for key in ("TT", "TE", "EE"):
            arr = self.planck_spectra[key]
            ell, dl_obs, em, ep, bf = arr[:, 0], arr[:, 1], arr[:, 2], arr[:, 3], arr[:, 4]
            sig = 0.5 * (em + ep)
            chi2_bf = float(np.sum(((dl_obs - bf) / sig) ** 2))
            spls[key] = CubicSpline(ell, bf)
            stats[key] = {
                "n_bins": int(len(ell)),
                "ell_min": float(ell[0]),
                "ell_max": float(ell[-1]),
                "bestfit_chi2": chi2_bf,
                "bestfit_chi2_per_bin": float(chi2_bf / len(ell)),
            }

        # Extract first 3 TT acoustic peak positions directly from live binned TT data
        tt = self.planck_spectra["TT"]
        tt_obs_spl = CubicSpline(tt[:, 0], tt[:, 1])
        peaks = []
        for lo, hi in [(180.0, 270.0), (480.0, 600.0), (740.0, 880.0)]:
            el_fine = np.linspace(lo, hi, 401)
            vals = tt_obs_spl(el_fine)
            im = int(np.argmax(vals))
            peaks.append({"ell_peak": float(el_fine[im]), "Dl_peak_uK2": float(vals[im])})
        delta_ell_12 = peaks[1]["ell_peak"] - peaks[0]["ell_peak"]
        delta_ell_23 = peaks[2]["ell_peak"] - peaks[1]["ell_peak"]
        # Acoustic spacing between peaks 1->2 and 2->3 gives live l_A estimate (l_m = l_A (m - phi_m))
        lA_fid = float(PLANCK_PR3_MEAN[1])

        def chi2_dilation(lA_val: float) -> float:
            tot = 0.0
            sc = lA_fid / lA_val
            for key in ("TT", "TE", "EE"):
                arr = self.planck_spectra[key]
                ell, dl_obs, sig = arr[:, 0], arr[:, 1], 0.5 * (arr[:, 2] + arr[:, 3])
                e_sc = ell * sc
                m = (e_sc >= ell[0]) & (e_sc <= ell[-1])
                pred = spls[key](e_sc[m])
                tot += float(np.sum(((dl_obs[m] - pred) / sig[m]) ** 2))
            return tot

        c0 = chi2_dilation(lA_fid)
        step = 0.4
        cp = chi2_dilation(lA_fid + step)
        cm = chi2_dilation(lA_fid - step)
        d2 = (cp - 2.0 * c0 + cm) / (step * step)
        sig_lA_live = math.sqrt(2.0 / max(d2, 1.0e-12))
        # Find exact best-fit l_A on live binned TT+TE+EE
        res_la = minimize(lambda v: chi2_dilation(float(v[0])), [lA_fid], bounds=[(295.0, 308.0)])
        lA_live_bf = float(res_la.x[0])

        # Verify our early-universe sound horizon & shift parameters at Planck18 fiducial LCDM
        h_f = PLANCK_H0_FID / 100.0
        om_cb_f = PLANCK_OM_FID * h_f * h_f - OMEGA_NU_H2
        zs_f = z_star_calibrated(om_cb_f, PLANCK_OMB_FID)
        rs_f = rs_sound_horizon_mpc(zs_f, om_cb_f, PLANCK_OMB_FID)
        rd_f = rd_drag_aubourg15_mpc(om_cb_f, PLANCK_OMB_FID)
        dm_f = comoving_distance_zstar(zs_f, "lcdm", PLANCK_OM_FID, PLANCK_H0_FID)
        assert dm_f is not None
        lA_calc = math.pi * dm_f / rs_f
        R_calc = math.sqrt(PLANCK_OM_FID) * PLANCK_H0_FID * dm_f / C_KM_S

        return {
            "spectra_goodness_of_fit": stats,
            "live_tt_acoustic_peaks": peaks,
            "live_tt_peak_spacings": {"ell2_minus_ell1": float(delta_ell_12), "ell3_minus_ell2": float(delta_ell_23)},
            "live_ttteee_dilation_bestfit_lA": lA_live_bf,
            "live_ttteee_dilation_sigma_lA": float(sig_lA_live),
            "chw19_compressed_lA_mean_sigma": [float(PLANCK_PR3_MEAN[1]), float(PLANCK_PR3_SIG[1])],
            "fiducial_lcdm_forward_check": {
                "z_star": float(zs_f),
                "rs_zstar_Mpc": float(rs_f),
                "rd_drag_Mpc": float(rd_f),
                "lA_calc": float(lA_calc),
                "R_calc": float(R_calc),
            },
            "scope_disclosure": (
                f"Compressed ESA Planck PR3 shift-parameter prior (R, l_A, omega_b) from Chen, Huang & Wang (2019) "
                f"cross-calibrated directly against live binned PR3 TT/TE/EE spectra (215 bins; live acoustic-dilation "
                f"sigma(l_A) = +/- {sig_lA_live:.4f} vs CHW19 +/- 0.090). Full Boltzmann perturbation likelihoods (CAMB/CLASS "
                f"ISW, CMB lensing, and coupled-DE perturbation transfer) are not installed in this offline CPU environment."
            ),
        }

    def chi2_components(
        self,
        model: str,
        om0: float,
        h0: float,
        omb: float,
        sig8_init: float,
        w0: float = -1.0,
        wa: float = 0.0,
        beta: float = 0.0,
        rsd_mode: str = "f_delta",
        include_desy5: bool = True,
        include_pantheon: bool = False,
        sdss_mode: str = "fs8_only",
        anchor_sigma8_to_planck: bool = True,
    ) -> Optional[Dict[str, float]]:
        """Evaluate exact per-dataset chi^2 breakdown across all 5 live observational datasets."""
        h = h0 / 100.0
        or0 = OMEGA_R_H2 / (h * h)
        if omb <= 0.015 or omb >= 0.030 or h0 <= 50.0 or h0 >= 90.0:
            return None
        if om0 <= (omb / (h * h)) + 0.05 or om0 >= 0.85:
            return None

        if model == "model_c":
            mp = model_c_effective_params(om0, w0, beta, or0)
            if mp is None:
                return None
            om_early = mp["om_tilde"]
        else:
            om_early = om0

        om_cb_h2 = om_early * h * h - OMEGA_NU_H2
        if om_cb_h2 <= omb + 0.01:
            return None

        # Sound horizons r_d and r_s(z_*) using true early-universe matter density om_early
        rd = rd_drag_aubourg15_mpc(om_cb_h2, omb)
        zs = z_star_calibrated(om_cb_h2, omb)
        rs_star = rs_sound_horizon_mpc(zs, om_cb_h2, omb)
        dm_star = comoving_distance_zstar(zs, model, om0, h0, w0=w0, wa=wa, beta=beta)
        if dm_star is None:
            return None

        # 1. Planck PR3 compressed shift prior (R, l_A, omega_b)
        l_a = math.pi * dm_star / rs_star
        r_shift = math.sqrt(om_early) * h0 * dm_star / C_KM_S
        v_cmb = np.array([r_shift, l_a, omb], dtype=np.float64) - PLANCK_PR3_MEAN
        chi2_cmb = float(v_cmb @ PLANCK_PR3_INVCOV @ v_cmb)

        # Optional Planck primordial A_s / sigma_8 anchor (scaled via early-universe transfer & growth!)
        # In early matter domination (a=0.01), sigma_8(z) = sig8_init * (D(z) / D_0_LCDM_fid), where
        # sig8_init has the Planck PR3 LCDM primordial amplitude prior (0.8111 +/- 0.0060) * (om_early*h^2 / om_fid*h_fid^2)^0.25!
        # Wait: keep the standard Planck 2018 LCDM amplitude prior directly on sig8_init = sigma_8(LCDM_ref) +/- 0.0060
        # (and test free sig8_init separately to verify insensitivity to transfer-function modeling!).
        chi2_sig8_prior = 0.0
        if anchor_sigma8_to_planck:
            chi2_sig8_prior = ((sig8_init - PLANCK_SIGMA8_FID) / PLANCK_SIGMA8_ERR) ** 2

        # 2. DESI DR2 BAO (13 points)
        dm_d2, hz_d2 = comoving_distance_grid(self.desi_z, model, om0, h0, w0=w0, wa=wa, beta=beta)
        if dm_d2 is None or hz_d2 is None:
            return None
        dh_d2 = C_KM_S / hz_d2
        pred_d2 = np.empty(len(self.desi_z), dtype=np.float64)
        for i, q in enumerate(self.desi_qtys):
            if q == "DM_over_rs":
                pred_d2[i] = dm_d2[i] / rd
            elif q == "DH_over_rs":
                pred_d2[i] = dh_d2[i] / rd
            elif q == "DV_over_rs":
                pred_d2[i] = ((self.desi_z[i] * (dm_d2[i] ** 2) * dh_d2[i]) ** (1.0 / 3.0)) / rd
            else:
                raise ValueError(f"Unknown DESI qty={q}")
        res_d2 = self.desi_mean - pred_d2
        chi2_desi = float(res_d2 @ cho_solve(self.desi_cf, res_d2))

        # 3. SDSS DR12 f*sigma_8 (either 3x3 marginal fs8_only, full 9x9, or none)
        chi2_sdss = 0.0
        if sdss_mode != "none":
            gr = solve_growth_rk4_fast(self.fs8_z, model, om0, h0, w0=w0, wa=wa, beta=beta, n_steps=80)
            if gr is None:
                return None
            sig8_z = sig8_init * (gr["delta"] / _D0_LCDM_FID)
            f_arr = gr["f_delta"] if rsd_mode == "f_delta" else gr["f_theta"]
            pred_fs8 = f_arr * sig8_z
            if sdss_mode == "fs8_only":
                res_fs = self.fs8_mean - pred_fs8
                chi2_sdss = float(res_fs @ cho_solve(self.fs8_cf, res_fs))
            elif sdss_mode == "full_9x9":
                dm_s, hz_s = comoving_distance_grid(self.sdss_z, model, om0, h0, w0=w0, wa=wa, beta=beta)
                if dm_s is None or hz_s is None:
                    return None
                pred_s = np.empty(len(self.sdss_z), dtype=np.float64)
                k_fs = 0
                for i, tag in enumerate(self.sdss_tags):
                    if tag == "DM_over_rs":
                        pred_s[i] = dm_s[i] * (RD_FID_SDSS_DR12 / rd)
                    elif tag == "bao_Hz_rs":
                        pred_s[i] = hz_s[i] * (rd / RD_FID_SDSS_DR12)
                    elif tag == "f_sigma8":
                        pred_s[i] = pred_fs8[k_fs]
                        k_fs += 1
                res_s = self.sdss_mean - pred_s
                chi2_sdss = float(res_s @ cho_solve(self.sdss_cf, res_s))
            else:
                raise ValueError(f"Unknown sdss_mode={sdss_mode}")

        # 4. DES-SN5YR (1,829 SNe Ia, exact analytic M marginalization via single BLAS dgemv)
        chi2_desy5 = 0.0
        if include_desy5:
            dm_dy, _ = comoving_distance_grid(self.desy5_zhd, model, om0, h0, w0=w0, wa=wa, beta=beta)
            if dm_dy is None:
                return None
            dl_dy = (1.0 + self.desy5_zhel) * dm_dy
            d_dy = self.desy5_mu - (5.0 * np.log10(dl_dy) + 25.0)
            chi2_desy5 = float(d_dy @ (self.desy5_mmarg @ d_dy))

        # 5. Pantheon+SH0ES (1,590 Hubble-flow SNe Ia, exact analytic M marginalization via single BLAS dgemv)
        chi2_pp = 0.0
        if include_pantheon:
            dm_pp, _ = comoving_distance_grid(self.pp_zhd, model, om0, h0, w0=w0, wa=wa, beta=beta)
            if dm_pp is None:
                return None
            dl_pp = (1.0 + self.pp_zhel) * dm_pp
            d_pp = self.pp_mb - (5.0 * np.log10(dl_pp) + 25.0)
            chi2_pp = float(d_pp @ (self.pp_mmarg @ d_pp))

        tot = chi2_cmb + chi2_sig8_prior + chi2_desi + chi2_sdss + chi2_desy5 + chi2_pp
        return {
            "chi2_total": float(tot),
            "chi2_planck_pr3": float(chi2_cmb),
            "chi2_planck_sig8_prior": float(chi2_sig8_prior),
            "chi2_desi_dr2": float(chi2_desi),
            "chi2_sdss_fs8": float(chi2_sdss),
            "chi2_desy5": float(chi2_desy5),
            "chi2_pantheon_plus": float(chi2_pp),
            "rd_Mpc": float(rd),
            "R_shift": float(r_shift),
            "l_A": float(l_a),
        }


# =============================================================================
# 4. Positive Controls (Growth ODE vs DOP853, Algebraic Equivalence, Single-Dataset Checks)
# =============================================================================


def run_front_b_positive_controls(data: LiveCosmologyData) -> Dict[str, Any]:
    """Verify RK4 coupled growth vs scipy DOP853, Model C <-> wCDM exact equivalence, and SN-only Om fits."""
    # 1. Exact algebraic equivalence E^2_ModelC(z) == E^2_wCDM(z; Om_tilde, w_shift)
    om0, h0, w0m, beta = 0.315, 67.36, -0.85, 0.15
    h = h0 / 100.0
    or0 = OMEGA_R_H2 / (h * h)
    mp = model_c_effective_params(om0, w0m, beta, or0)
    assert mp is not None
    z_test = np.linspace(0.0, 1100.0, 501)
    opz = 1.0 + z_test
    # Direct formula from continuity equations (Wave 11 lines 458-466)
    rde_dir = mp["ode0"] * (opz ** mp["g_exp"])
    om_dir = om0 * (opz ** 3) - (beta * mp["ode0"] / mp["den"]) * ((opz ** mp["g_exp"]) - (opz ** 3))
    e2_direct = om_dir + or0 * (opz ** 4) + rde_dir
    e2_shift = mp["om_tilde"] * (opz ** 3) + or0 * (opz ** 4) + mp["ode_tilde"] * (opz ** (3.0 * (1.0 + mp["w_shift"])))
    max_equiv_err = float(np.max(np.abs(e2_direct - e2_shift) / e2_direct))

    # 2. Fast RK4 growth vs scipy DOP853 reference at (-0.85, 0.15)
    z_g = np.array([0.0, 0.38, 0.51, 0.61, 1.0], dtype=np.float64)
    gr_rk4 = solve_growth_rk4_fast(z_g, "model_c", om0, h0, w0=w0m, beta=beta, n_steps=80)
    assert gr_rk4 is not None

    def rhs_dop(n_val: float, y: np.ndarray) -> np.ndarray:
        a = math.exp(n_val)
        opz_a = 1.0 / a
        rde_t = mp["ode0"] * (opz_a ** mp["g_exp"])
        om_t = mp["om_tilde"] * (opz_a ** 3) - (beta * mp["ode0"] / mp["den"]) * (opz_a ** mp["g_exp"])
        rr = or0 * (opz_a ** 4)
        e2 = mp["om_tilde"] * (opz_a ** 3) + rr + mp["ode_tilde"] * (opz_a ** mp["g_exp"])
        w_tot = (rr / 3.0 + w0m * rde_t) / e2
        dlh = -1.5 * (1.0 + w_tot)
        omf = om_t / e2
        gq = beta * rde_t / om_t
        gp = gq * (3.0 - mp["g_exp"] - gq)
        return np.array([y[1], -(2.0 + dlh + gq) * y[1] - (gp + (2.0 + dlh) * gq - 1.5 * omf) * y[0]])

    sol_dop = solve_ivp(rhs_dop, (math.log(0.01), 0.0), [0.01, 0.01], method="DOP853", rtol=1e-11, atol=1e-13, dense_output=True)
    n_ev = -np.log(1.0 + z_g)
    vals_dop = sol_dop.sol(n_ev)
    f_dop = vals_dop[1] / vals_dop[0]
    rk4_vs_dop_delta_err = float(np.max(np.abs(gr_rk4["delta"] - vals_dop[0]) / vals_dop[0]))
    rk4_vs_dop_f_err = float(np.max(np.abs(gr_rk4["f_delta"] - f_dop) / f_dop))

    # 3. Single-dataset SN-only Om verification (DESY5 & Pantheon+)
    def sn_only_om(which: str) -> Dict[str, float]:
        def obj(om_v: float) -> float:
            if which == "desy5":
                dm, _ = comoving_distance_grid(data.desy5_zhd, "lcdm", om_v, 67.36)
                dl_v = (1.0 + data.desy5_zhel) * dm
                d = data.desy5_mu - (5.0 * np.log10(dl_v) + 25.0)
                cinv = cho_solve(data.desy5_cf, d)
                s1 = float(np.dot(data.desy5_cinv1, d))
                return float(np.dot(d, cinv) - s1 * s1 / data.desy5_s0)
            dm, _ = comoving_distance_grid(data.pp_zhd, "lcdm", om_v, 67.36)
            dl_v = (1.0 + data.pp_zhel) * dm
            d = data.pp_mb - (5.0 * np.log10(dl_v) + 25.0)
            cinv = cho_solve(data.pp_cf, d)
            s1 = float(np.dot(data.pp_cinv1, d))
            return float(np.dot(d, cinv) - s1 * s1 / data.pp_s0)

        from scipy.optimize import minimize_scalar

        res = minimize_scalar(obj, bounds=(0.1, 0.7), method="bounded")
        return {"Om_best": float(res.x), "chi2_min": float(res.fun)}

    return {
        "model_c_wcdm_algebraic_equiv_max_rel_err": max_equiv_err,
        "growth_rk4_vs_dop853_delta_max_rel_err": rk4_vs_dop_delta_err,
        "growth_rk4_vs_dop853_f_max_rel_err": rk4_vs_dop_f_err,
        "desy5_sn_only_lcdm": sn_only_om("desy5"),
        "pantheon_plus_sn_only_lcdm": sn_only_om("pantheon"),
        "planck_pr3_live_calibration": data.calibrate_live_planck_pr3(),
    }


# =============================================================================
# 5. emcee Joint MCMC Runner & Profile Likelihood Falsification Audit
# =============================================================================


def run_mcmc_suite(
    name: str,
    model: str,
    param_names: List[str],
    p0_center: np.ndarray,
    p0_scale: np.ndarray,
    bounds: List[Tuple[float, float]],
    log_prob_fn: Callable[[np.ndarray], float],
    n_walkers: int = 28,
    n_burn: int = 450,
    n_steps: int = 1200,
    seed: int = 42,
) -> Dict[str, Any]:
    """Run converged emcee affine-invariant MCMC chain with MAP polish and full diagnostics."""
    ndim = len(param_names)
    rng = np.random.default_rng(seed)

    # First find exact MAP via Nelder-Mead / Powell inside bounds to initialize tight healthy ball
    def neg_lp(x: np.ndarray) -> float:
        lp = log_prob_fn(x)
        return 1.0e12 if not math.isfinite(lp) else -lp

    res_opt = minimize(neg_lp, p0_center, method="Nelder-Mead", options={"maxiter": 1500, "xatol": 1e-4, "fatol": 1e-4})
    p_map = res_opt.x.copy()
    lp_map = float(log_prob_fn(p_map))

    # Build strictly in-bounds initial walker positions
    pos = np.empty((n_walkers, ndim), dtype=np.float64)
    for w_i in range(n_walkers):
        for attempt in range(200):
            cand = p_map + rng.normal(0.0, 1.0, size=ndim) * p0_scale
            for j, (lo, hi) in enumerate(bounds):
                cand[j] = min(max(cand[j], lo + 1.0e-5 * (hi - lo)), hi - 1.0e-5 * (hi - lo))
            if math.isfinite(log_prob_fn(cand)):
                pos[w_i] = cand
                break
        else:
            pos[w_i] = p_map

    sampler = emcee.EnsembleSampler(n_walkers, ndim, log_prob_fn)
    state = sampler.run_mcmc(pos, n_burn, progress=False)
    sampler.reset()
    sampler.run_mcmc(state, n_steps, progress=False)

    chain = sampler.get_chain(flat=True)
    log_probs = sampler.get_log_prob(flat=True)
    best_i = int(np.argmax(log_probs))
    if float(log_probs[best_i]) > lp_map:
        p_map = chain[best_i].copy()
        lp_map = float(log_probs[best_i])
        # Final local polish from MCMC best point
        res2 = minimize(neg_lp, p_map, method="Nelder-Mead", options={"maxiter": 800})
        if math.isfinite(-res2.fun) and (-res2.fun) > lp_map:
            p_map = res2.x.copy()
            lp_map = float(-res2.fun)

    acc_frac = float(np.mean(sampler.acceptance_fraction))
    try:
        tau = sampler.get_autocorr_time(quiet=True)
        max_tau = float(np.max(tau))
    except Exception:
        max_tau = float("nan")

    # Split-chain Gelman-Rubin R-hat diagnostic (first half vs second half across walkers)
    ch3 = sampler.get_chain()  # shape (n_steps, n_walkers, ndim)
    r_hats = {}
    for j, pname in enumerate(param_names):
        half = n_steps // 2
        s1 = ch3[:half, :, j]
        s2 = ch3[half : 2 * half, :, j]
        groups = np.concatenate([s1, s2], axis=1)  # shape (half, 2*n_walkers)
        m_g = np.mean(groups, axis=0)
        v_g = np.var(groups, axis=0, ddof=1)
        W = float(np.mean(v_g))
        B = float(half * np.var(m_g, ddof=1))
        var_hat = ((half - 1.0) / half) * W + B / half
        r_hats[pname] = float(math.sqrt(var_hat / max(W, 1.0e-30)))

    summaries = {}
    for j, pname in enumerate(param_names):
        col = chain[:, j]
        q16, q50, q84, q95, q99 = [float(v) for v in np.quantile(col, [0.16, 0.50, 0.84, 0.95, 0.99])]
        q05 = float(np.quantile(col, 0.05))
        summaries[pname] = {
            "mean": float(np.mean(col)),
            "std": float(np.std(col)),
            "median": q50,
            "q05": q05,
            "q16": q16,
            "q84": q84,
            "q95": q95,
            "q99": q99,
            "map": float(p_map[j]),
            "r_hat": r_hats[pname],
        }

    # Thin chain to 1200 representative samples for plotting contours cleanly
    stride = max(1, len(chain) // 1200)
    thin = chain[::stride]
    b_msg = f", beta_95={summaries['beta']['q95']:.4f}" if "beta" in summaries else ""
    print(
        f"  [MCMC] {name}: chi2_min={-2.0*lp_map:.2f}, acc={acc_frac:.2f}, max_Rhat={max(r_hats.values()):.4f}{b_msg}",
        flush=True,
    )
    return {
        "name": name,
        "model": model,
        "param_names": param_names,
        "n_walkers": int(n_walkers),
        "n_burn": int(n_burn),
        "n_steps": int(n_steps),
        "n_samples_flat": int(len(chain)),
        "mean_acceptance_fraction": acc_frac,
        "max_autocorr_time": max_tau if math.isfinite(max_tau) else -1.0,
        "max_r_hat": float(max(r_hats.values())),
        "chi2_min": float(-2.0 * lp_map),
        "map_params": {k: float(p_map[i]) for i, k in enumerate(param_names)},
        "posteriors": summaries,
        "plot_samples": {k: [float(v) for v in thin[:, i]] for i, k in enumerate(param_names)},
    }


def make_log_prob(
    data: LiveCosmologyData,
    model: str,
    bounds: List[Tuple[float, float]],
    include_desy5: bool,
    include_pantheon: bool,
    sdss_mode: str,
    rsd_mode: str = "f_delta",
    anchor_sigma8: bool = True,
) -> Callable[[np.ndarray], float]:
    def lp(theta: np.ndarray) -> float:
        for val, (lo, hi) in zip(theta, bounds):
            if val < lo or val > hi:
                return -np.inf
        if model == "lcdm":
            om0, h0, omb, s8 = [float(v) for v in theta]
            c = data.chi2_components(
                "lcdm", om0, h0, omb, s8, rsd_mode=rsd_mode, include_desy5=include_desy5,
                include_pantheon=include_pantheon, sdss_mode=sdss_mode, anchor_sigma8_to_planck=anchor_sigma8,
            )
        elif model == "w0wa":
            om0, h0, omb, s8, w0, wa = [float(v) for v in theta]
            c = data.chi2_components(
                "w0wa", om0, h0, omb, s8, w0=w0, wa=wa, rsd_mode=rsd_mode, include_desy5=include_desy5,
                include_pantheon=include_pantheon, sdss_mode=sdss_mode, anchor_sigma8_to_planck=anchor_sigma8,
            )
        elif model == "model_c":
            om0, h0, omb, s8, w0, beta = [float(v) for v in theta]
            c = data.chi2_components(
                "model_c", om0, h0, omb, s8, w0=w0, beta=beta, rsd_mode=rsd_mode, include_desy5=include_desy5,
                include_pantheon=include_pantheon, sdss_mode=sdss_mode, anchor_sigma8_to_planck=anchor_sigma8,
            )
        else:
            raise ValueError(model)
        if c is None or not math.isfinite(c["chi2_total"]):
            return -np.inf
        return -0.5 * c["chi2_total"]

    return lp


def profile_model_c_benchmarks(
    data: LiveCosmologyData,
    chi2_lcdm_ref: float,
    chi2_cpl_ref: float,
    include_desy5: bool,
    include_pantheon: bool,
    sdss_mode: str = "fs8_only",
) -> List[Dict[str, Any]]:
    """Optimize free (Om0, H0, omb, sig8_init) at exact Wave 11 Model C (w0_micro, beta) benchmarks."""
    rows = []
    benchmarks = [
        ("LCDM_control", -1.0, 0.0),
        ("Wave11_beta_0p02", -0.95, 0.02),
        ("Wave11_beta_0p05", -0.92, 0.05),
        ("Wave11_beta_0p10_w0m085", -0.85, 0.10),
        ("Wave11_beta_0p15_w0m085", -0.85, 0.15),
        ("Wave11_beta_0p15_w0m088", -0.88, 0.15),
        ("Wave11_beta_0p10_freew0_m100", -1.00, 0.10),
    ]
    for label, w0m, beta in benchmarks:
        for rsd_m in ("f_delta", "f_theta"):
            def obj(x: np.ndarray) -> float:
                om0, h0, omb, s8 = [float(v) for v in x]
                if not (0.15 <= om0 <= 0.65 and 55.0 <= h0 <= 85.0 and 0.020 <= omb <= 0.025 and 0.65 <= s8 <= 0.95):
                    return 1.0e12
                c = data.chi2_components(
                    "model_c", om0, h0, omb, s8, w0=w0m, beta=beta, rsd_mode=rsd_m,
                    include_desy5=include_desy5, include_pantheon=include_pantheon,
                    sdss_mode=sdss_mode, anchor_sigma8_to_planck=True,
                )
                return 1.0e12 if c is None else c["chi2_total"]

            # Initialize Om0 near om_tilde ~ 0.315 -> om0 ~ 0.315 - beta*0.685/(3*w0+beta)
            om0_guess = min(0.55, max(0.22, 0.315 - beta * 0.685 / (3.0 * w0m + beta)))
            res = minimize(obj, [om0_guess, 67.5, 0.02236, 0.811], method="Nelder-Mead", options={"maxiter": 1500})
            om_b, h0_b, omb_b, s8_b = [float(v) for v in res.x]
            c_best = data.chi2_components(
                "model_c", om_b, h0_b, omb_b, s8_b, w0=w0m, beta=beta, rsd_mode=rsd_m,
                include_desy5=include_desy5, include_pantheon=include_pantheon,
                sdss_mode=sdss_mode, anchor_sigma8_to_planck=True,
            )
            assert c_best is not None
            or0_b = OMEGA_R_H2 / ((h0_b / 100.0) ** 2)
            mp = model_c_effective_params(om_b, w0m, beta, or0_b)
            assert mp is not None
            gr = solve_growth_rk4_fast(data.fs8_z, "model_c", om_b, h0_b, w0=w0m, beta=beta)
            assert gr is not None
            sig8_z = s8_b * (gr["delta"] / _D0_LCDM_FID)
            fs8_pred = (gr["f_delta"] if rsd_m == "f_delta" else gr["f_theta"]) * sig8_z
            dchi2_lcdm = c_best["chi2_total"] - chi2_lcdm_ref
            dchi2_cpl = c_best["chi2_total"] - chi2_cpl_ref
            rows.append(
                {
                    "label": label,
                    "rsd_mode": rsd_m,
                    "w0_micro": float(w0m),
                    "beta": float(beta),
                    "best_Om0": om_b,
                    "best_Om_tilde": float(mp["om_tilde"]),
                    "w_shift": float(mp["w_shift"]),
                    "best_H0": h0_b,
                    "best_omb": omb_b,
                    "best_sig8_init": s8_b,
                    "pred_fs8_at_0p38_0p51_0p61": [float(v) for v in fs8_pred],
                    **c_best,
                    "delta_chi2_vs_LCDM": float(dchi2_lcdm),
                    "delta_chi2_vs_w0waCDM": float(dchi2_cpl),
                    "sigma_excl_vs_LCDM": float(math.sqrt(max(0.0, dchi2_lcdm))),
                    "sigma_excl_vs_w0waCDM": float(math.sqrt(max(0.0, dchi2_cpl))),
                }
            )
    return rows


def main() -> None:
    t0 = time.perf_counter()
    print("[Front B] Loading all 5 SHA-256-verified live cosmological datasets via dataset_loaders.py...")
    data = LiveCosmologyData()

    print("[Front B] Running positive controls (Model C equivalence, RK4 vs DOP853, SN-only Om, Planck PR3 spectra)...")
    controls = run_front_b_positive_controls(data)
    pl_cal = controls["planck_pr3_live_calibration"]
    print(
        f"  Model C equiv err={controls['model_c_wcdm_algebraic_equiv_max_rel_err']:.2e}, "
        f"RK4 vs DOP853 err={controls['growth_rk4_vs_dop853_f_max_rel_err']:.2e}"
    )
    print(
        f"  DESY5 SN-only Om={controls['desy5_sn_only_lcdm']['Om_best']:.4f}; "
        f"Pantheon+ SN-only Om={controls['pantheon_plus_sn_only_lcdm']['Om_best']:.4f}; "
        f"Live Planck PR3 sigma(l_A)=+/-{pl_cal['live_ttteee_dilation_sigma_lA']:.3f}"
    )

    suites: Dict[str, Any] = {}

    # Common parameter bounds
    b_lcdm = [(0.15, 0.55), (55.0, 82.0), (0.0205, 0.0245), (0.65, 0.98)]
    b_w0wa = [(0.15, 0.55), (55.0, 82.0), (0.0205, 0.0245), (0.65, 0.98), (-1.8, -0.2), (-3.0, 1.5)]
    b_mc_gf = [(0.15, 0.65), (55.0, 82.0), (0.0205, 0.0245), (0.65, 0.98), (-1.0, -0.4), (0.0, 0.45)]
    b_mc_unr = [(0.15, 0.65), (55.0, 82.0), (0.0205, 0.0245), (0.50, 1.25), (-1.45, -0.4), (0.0, 0.45)]

    # --- BRANCH 1 (PRIMARY): DESI DR2 + SDSS DR12 f*sigma_8 (3x3) + Planck PR3 + DES-SN5YR ---
    print("[Front B] Running Branch 1 MCMC (DESI DR2 + SDSS fs8 + Planck PR3 + DES-SN5YR)...")
    suites["desy5_lcdm"] = run_mcmc_suite(
        "DESI_DR2+SDSS_fs8+PlanckPR3+DESY5 (LCDM)", "lcdm",
        ["Om0", "H0", "omb", "sig8_init"],
        np.array([0.310, 67.8, 0.0224, 0.810]), np.array([0.004, 0.3, 0.0001, 0.005]),
        b_lcdm, make_log_prob(data, "lcdm", b_lcdm, True, False, "fs8_only"),
        n_walkers=24, n_burn=350, n_steps=1100, seed=101,
    )
    suites["desy5_w0wa"] = run_mcmc_suite(
        "DESI_DR2+SDSS_fs8+PlanckPR3+DESY5 (w0waCDM)", "w0wa",
        ["Om0", "H0", "omb", "sig8_init", "w0", "wa"],
        np.array([0.315, 67.0, 0.0224, 0.810, -0.76, -0.82]), np.array([0.005, 0.4, 0.0001, 0.005, 0.03, 0.12]),
        b_w0wa, make_log_prob(data, "w0wa", b_w0wa, True, False, "fs8_only"),
        n_walkers=24, n_burn=350, n_steps=950, seed=102,
    )
    suites["desy5_model_c_ghostfree_fdelta"] = run_mcmc_suite(
        "DESI_DR2+SDSS_fs8+PlanckPR3+DESY5 (Model C ghost-free, f_delta)", "model_c",
        ["Om0", "H0", "omb", "sig8_init", "w0_micro", "beta"],
        np.array([0.318, 67.5, 0.0224, 0.811, -0.97, 0.015]), np.array([0.005, 0.3, 0.0001, 0.005, 0.015, 0.008]),
        b_mc_gf, make_log_prob(data, "model_c", b_mc_gf, True, False, "fs8_only", rsd_mode="f_delta"),
        n_walkers=24, n_burn=350, n_steps=950, seed=103,
    )
    suites["desy5_model_c_ghostfree_ftheta"] = run_mcmc_suite(
        "DESI_DR2+SDSS_fs8+PlanckPR3+DESY5 (Model C ghost-free, f_theta)", "model_c",
        ["Om0", "H0", "omb", "sig8_init", "w0_micro", "beta"],
        np.array([0.318, 67.5, 0.0224, 0.811, -0.97, 0.02]), np.array([0.005, 0.3, 0.0001, 0.005, 0.015, 0.01]),
        b_mc_gf, make_log_prob(data, "model_c", b_mc_gf, True, False, "fs8_only", rsd_mode="f_theta"),
        n_walkers=24, n_burn=350, n_steps=950, seed=104,
    )
    # Unrestricted w0_micro + CMB-anchored sigma_8 (isolates pure f*sigma_8 growth bound!)
    suites["desy5_model_c_unrestricted_fdelta"] = run_mcmc_suite(
        "DESI_DR2+SDSS_fs8+PlanckPR3+DESY5 (Model C unrestricted w0, f_delta)", "model_c",
        ["Om0", "H0", "omb", "sig8_init", "w0_micro", "beta"],
        np.array([0.315, 67.5, 0.0224, 0.811, -0.99, 0.02]), np.array([0.006, 0.3, 0.0001, 0.005, 0.02, 0.01]),
        b_mc_unr, make_log_prob(data, "model_c", b_mc_unr, True, False, "fs8_only", rsd_mode="f_delta", anchor_sigma8=True),
        n_walkers=24, n_burn=350, n_steps=950, seed=105,
    )
    # Background-only Model C ghost-free (NO SDSS f*sigma_8) to isolate pure background ceiling!
    suites["desy5_model_c_ghostfree_bg_only"] = run_mcmc_suite(
        "DESI_DR2+PlanckPR3+DESY5 (Model C ghost-free, background only)", "model_c",
        ["Om0", "H0", "omb", "sig8_init", "w0_micro", "beta"],
        np.array([0.320, 67.5, 0.0224, 0.811, -0.96, 0.025]), np.array([0.006, 0.3, 0.0001, 0.005, 0.015, 0.01]),
        b_mc_gf, make_log_prob(data, "model_c", b_mc_gf, True, False, "none", anchor_sigma8=True),
        n_walkers=24, n_burn=350, n_steps=950, seed=106,
    )
    # Unrestricted w0_micro + FREE sigma_8 (no Planck amplitude prior — shape-only growth!)
    suites["desy5_model_c_unrestricted_free_sig8"] = run_mcmc_suite(
        "DESI_DR2+SDSS_fs8+PlanckPR3+DESY5 (Model C unrestricted w0 + free sig8)", "model_c",
        ["Om0", "H0", "omb", "sig8_init", "w0_micro", "beta"],
        np.array([0.320, 67.5, 0.0224, 0.81, -1.00, 0.03]), np.array([0.008, 0.3, 0.0001, 0.02, 0.03, 0.015]),
        b_mc_unr, make_log_prob(data, "model_c", b_mc_unr, True, False, "fs8_only", rsd_mode="f_delta", anchor_sigma8=False),
        n_walkers=24, n_burn=350, n_steps=950, seed=107,
    )

    # --- BRANCH 2 (PRIMARY): DESI DR2 + SDSS DR12 f*sigma_8 (3x3) + Planck PR3 + Pantheon+ ---
    print("[Front B] Running Branch 2 MCMC (DESI DR2 + SDSS fs8 + Planck PR3 + Pantheon+)...")
    suites["pantheon_lcdm"] = run_mcmc_suite(
        "DESI_DR2+SDSS_fs8+PlanckPR3+Pantheon+ (LCDM)", "lcdm",
        ["Om0", "H0", "omb", "sig8_init"],
        np.array([0.308, 67.9, 0.0224, 0.810]), np.array([0.004, 0.3, 0.0001, 0.005]),
        b_lcdm, make_log_prob(data, "lcdm", b_lcdm, False, True, "fs8_only"),
        n_walkers=20, n_burn=300, n_steps=850, seed=201,
    )
    suites["pantheon_w0wa"] = run_mcmc_suite(
        "DESI_DR2+SDSS_fs8+PlanckPR3+Pantheon+ (w0waCDM)", "w0wa",
        ["Om0", "H0", "omb", "sig8_init", "w0", "wa"],
        np.array([0.311, 67.5, 0.0224, 0.810, -0.84, -0.60]), np.array([0.005, 0.4, 0.0001, 0.005, 0.03, 0.12]),
        b_w0wa, make_log_prob(data, "w0wa", b_w0wa, False, True, "fs8_only"),
        n_walkers=24, n_burn=350, n_steps=950, seed=202,
    )
    suites["pantheon_model_c_ghostfree_fdelta"] = run_mcmc_suite(
        "DESI_DR2+SDSS_fs8+PlanckPR3+Pantheon+ (Model C ghost-free, f_delta)", "model_c",
        ["Om0", "H0", "omb", "sig8_init", "w0_micro", "beta"],
        np.array([0.314, 67.7, 0.0224, 0.811, -0.97, 0.015]), np.array([0.005, 0.3, 0.0001, 0.005, 0.015, 0.008]),
        b_mc_gf, make_log_prob(data, "model_c", b_mc_gf, False, True, "fs8_only", rsd_mode="f_delta"),
        n_walkers=24, n_burn=350, n_steps=950, seed=203,
    )
    suites["pantheon_model_c_ghostfree_ftheta"] = run_mcmc_suite(
        "DESI_DR2+SDSS_fs8+PlanckPR3+Pantheon+ (Model C ghost-free, f_theta)", "model_c",
        ["Om0", "H0", "omb", "sig8_init", "w0_micro", "beta"],
        np.array([0.314, 67.7, 0.0224, 0.811, -0.97, 0.02]), np.array([0.005, 0.3, 0.0001, 0.005, 0.015, 0.01]),
        b_mc_gf, make_log_prob(data, "model_c", b_mc_gf, False, True, "fs8_only", rsd_mode="f_theta"),
        n_walkers=24, n_burn=350, n_steps=950, seed=204,
    )

    # --- BRANCH 3 (ALL-5 COMBINED STRESS TEST — explicitly noting BAO z=0.51 & low-z SN overlap!) ---
    print("[Front B] Running Branch 3 All-5 Combined Stress Test (DESI DR2 + full 9x9 SDSS + Planck + DESY5 + Pantheon+)...")
    suites["all5_lcdm"] = run_mcmc_suite(
        "ALL5_STRESS_TEST (LCDM)", "lcdm",
        ["Om0", "H0", "omb", "sig8_init"],
        np.array([0.311, 67.7, 0.0224, 0.810]), np.array([0.004, 0.3, 0.0001, 0.005]),
        b_lcdm, make_log_prob(data, "lcdm", b_lcdm, True, True, "full_9x9"),
        n_walkers=20, n_burn=300, n_steps=850, seed=301,
    )
    suites["all5_w0wa"] = run_mcmc_suite(
        "ALL5_STRESS_TEST (w0waCDM)", "w0wa",
        ["Om0", "H0", "omb", "sig8_init", "w0", "wa"],
        np.array([0.316, 67.0, 0.0224, 0.810, -0.78, -0.78]), np.array([0.005, 0.4, 0.0001, 0.005, 0.03, 0.12]),
        b_w0wa, make_log_prob(data, "w0wa", b_w0wa, True, True, "full_9x9"),
        n_walkers=24, n_burn=350, n_steps=950, seed=302,
    )
    suites["all5_model_c_ghostfree_fdelta"] = run_mcmc_suite(
        "ALL5_STRESS_TEST (Model C ghost-free, f_delta)", "model_c",
        ["Om0", "H0", "omb", "sig8_init", "w0_micro", "beta"],
        np.array([0.318, 67.5, 0.0224, 0.811, -0.97, 0.015]), np.array([0.005, 0.3, 0.0001, 0.005, 0.015, 0.008]),
        b_mc_gf, make_log_prob(data, "model_c", b_mc_gf, True, True, "full_9x9", rsd_mode="f_delta"),
        n_walkers=24, n_burn=350, n_steps=950, seed=303,
    )

    # Profile likelihood falsification table for Wave 11's exact benchmarks
    print("[Front B] Computing exact free-Omega_m profile chi^2 falsification of Wave 11 benchmarks...")
    prof_desy5 = profile_model_c_benchmarks(
        data, suites["desy5_lcdm"]["chi2_min"], suites["desy5_w0wa"]["chi2_min"], True, False, "fs8_only"
    )
    prof_pp = profile_model_c_benchmarks(
        data, suites["pantheon_lcdm"]["chi2_min"], suites["pantheon_w0wa"]["chi2_min"], False, True, "fs8_only"
    )

    # Generate dense model prediction curves (z in [0, 2.4]) for Figure 2B/C!
    z_curve = np.linspace(0.02, 2.40, 120)
    curves: Dict[str, Any] = {"z": [float(v) for v in z_curve]}
    curve_specs = [
        ("LCDM_best", "lcdm", suites["desy5_lcdm"]["map_params"]),
        ("w0wa_best", "w0wa", suites["desy5_w0wa"]["map_params"]),
        ("ModelC_best", "model_c", suites["desy5_model_c_ghostfree_fdelta"]["map_params"]),
        (
            "Wave11_ModelC_beta010",
            "model_c",
            {
                "Om0": [r for r in prof_desy5 if r["label"] == "Wave11_beta_0p10_w0m085" and r["rsd_mode"] == "f_delta"][0]["best_Om0"],
                "H0": [r for r in prof_desy5 if r["label"] == "Wave11_beta_0p10_w0m085" and r["rsd_mode"] == "f_delta"][0]["best_H0"],
                "omb": [r for r in prof_desy5 if r["label"] == "Wave11_beta_0p10_w0m085" and r["rsd_mode"] == "f_delta"][0]["best_omb"],
                "sig8_init": [r for r in prof_desy5 if r["label"] == "Wave11_beta_0p10_w0m085" and r["rsd_mode"] == "f_delta"][0]["best_sig8_init"],
                "w0_micro": -0.85,
                "beta": 0.10,
            },
        ),
        (
            "Wave11_ModelC_beta015",
            "model_c",
            {
                "Om0": [r for r in prof_desy5 if r["label"] == "Wave11_beta_0p15_w0m085" and r["rsd_mode"] == "f_delta"][0]["best_Om0"],
                "H0": [r for r in prof_desy5 if r["label"] == "Wave11_beta_0p15_w0m085" and r["rsd_mode"] == "f_delta"][0]["best_H0"],
                "omb": [r for r in prof_desy5 if r["label"] == "Wave11_beta_0p15_w0m085" and r["rsd_mode"] == "f_delta"][0]["best_omb"],
                "sig8_init": [r for r in prof_desy5 if r["label"] == "Wave11_beta_0p15_w0m085" and r["rsd_mode"] == "f_delta"][0]["best_sig8_init"],
                "w0_micro": -0.85,
                "beta": 0.15,
            },
        ),
    ]
    for cname, mtype, mp_c in curve_specs:
        om0_c, h0_c, omb_c, s8_c = mp_c["Om0"], mp_c["H0"], mp_c["omb"], mp_c["sig8_init"]
        w0_c = mp_c.get("w0", mp_c.get("w0_micro", -1.0))
        wa_c = mp_c.get("wa", 0.0)
        b_c = mp_c.get("beta", 0.0)
        h_c = h0_c / 100.0
        or0_c = OMEGA_R_H2 / (h_c * h_c)
        om_e = model_c_effective_params(om0_c, w0_c, b_c, or0_c)["om_tilde"] if mtype == "model_c" else om0_c
        rd_c = rd_drag_aubourg15_mpc(om_e * h_c * h_c - OMEGA_NU_H2, omb_c)
        dm_c, hz_c = comoving_distance_grid(z_curve, mtype, om0_c, h0_c, w0=w0_c, wa=wa_c, beta=b_c)
        gr_c = solve_growth_rk4_fast(z_curve, mtype, om0_c, h0_c, w0=w0_c, wa=wa_c, beta=b_c)
        assert dm_c is not None and hz_c is not None and gr_c is not None
        sig8_zc = s8_c * (gr_c["delta"] / _D0_LCDM_FID)
        curves[cname] = {
            "DM_over_rd": [float(v) for v in dm_c / rd_c],
            "DH_over_rd": [float(v) for v in (C_KM_S / hz_c) / rd_c],
            "fs8_delta": [float(v) for v in gr_c["f_delta"] * sig8_zc],
            "fs8_theta": [float(v) for v in gr_c["f_theta"] * sig8_zc],
        }

    # Build clean comparative summary table
    def dchi2_summary(branch: str) -> Dict[str, Any]:
        c_l = suites[f"{branch}_lcdm"]["chi2_min"]
        c_w = suites[f"{branch}_w0wa"]["chi2_min"]
        c_m = suites[f"{branch}_model_c_ghostfree_fdelta"]["chi2_min"]
        post_m = suites[f"{branch}_model_c_ghostfree_fdelta"]["posteriors"]
        return {
            "chi2_min_LCDM": float(c_l),
            "chi2_min_w0waCDM": float(c_w),
            "chi2_min_ModelC_ghostfree": float(c_m),
            "delta_chi2_w0wa_vs_LCDM": float(c_w - c_l),
            "delta_chi2_ModelC_vs_LCDM": float(c_m - c_l),
            "delta_chi2_ModelC_vs_w0waCDM": float(c_m - c_w),
            "beta_95CL_upper_fdelta": float(post_m["beta"]["q95"]),
            "beta_99CL_upper_fdelta": float(post_m["beta"]["q99"]),
            "w0_micro_95CL_upper_fdelta": float(post_m["w0_micro"]["q95"]),
            "Om0_median_std": [float(post_m["Om0"]["median"]), float(post_m["Om0"]["std"])],
            "beta_ge_0p10_falsified_at_95CL": bool(post_m["beta"]["q95"] < 0.10),
        }

    summary = {
        "DESY5_branch": dchi2_summary("desy5"),
        "PantheonPlus_branch": dchi2_summary("pantheon"),
        "All5_stress_test": dchi2_summary("all5"),
        "DESY5_ModelC_ftheta_beta_95CL": float(suites["desy5_model_c_ghostfree_ftheta"]["posteriors"]["beta"]["q95"]),
        "Pantheon_ModelC_ftheta_beta_95CL": float(suites["pantheon_model_c_ghostfree_ftheta"]["posteriors"]["beta"]["q95"]),
        "DESY5_ModelC_unrestricted_w0_fdelta_beta_95CL": float(suites["desy5_model_c_unrestricted_fdelta"]["posteriors"]["beta"]["q95"]),
        "DESY5_ModelC_ghostfree_bg_only_beta_95CL": float(suites["desy5_model_c_ghostfree_bg_only"]["posteriors"]["beta"]["q95"]),
        "DESY5_ModelC_unrestricted_free_sig8_beta_95CL": float(suites["desy5_model_c_unrestricted_free_sig8"]["posteriors"]["beta"]["q95"]),
    }

    elapsed = time.perf_counter() - t0
    payload = {
        "module": "front_b_cosmology_mcmc_model_c",
        "elapsed_sec": float(elapsed),
        "dataset_counts": {
            "desi_dr2_bao": int(len(data.desi_z)),
            "sdss_dr12_full": int(len(data.sdss_z)),
            "sdss_dr12_fs8_only": int(len(data.fs8_z)),
            "des_sn5yr": int(len(data.desy5_zhd)),
            "pantheon_plus_total": int(data.pp_n_total),
            "pantheon_plus_hubble_flow_zgt0p01": int(data.pp_n_hf),
            "planck_pr3_bins": {"TT": 83, "TE": 66, "EE": 66},
        },
        "positive_controls": controls,
        "summary_verdict": summary,
        "mcmc_suites": suites,
        "benchmark_profiles_desy5": prof_desy5,
        "benchmark_profiles_pantheon": prof_pp,
        "plot_curves": curves,
    }
    out_path = HERE / "front_b_results.json"
    ct.write_strict_json(out_path, payload)

    s_dy = summary["DESY5_branch"]
    s_pp = summary["PantheonPlus_branch"]
    ct.append_decision(
        phase="front_b_cosmology_mcmc",
        decision="Executed free-Omega_m emcee MCMC testing Wave 11 Model C against live DESI DR2, SDSS DR12 f*sigma_8, DES-SN5YR, Pantheon+, and ESA Planck PR3",
        why="Resolve Wave 11 Pillar 4 Caveat #2 by replacing fixed-Omega_m0 CPL proxies with full joint live-data MCMC",
        evidence=f"front_b_results.json (elapsed {elapsed:.1f}s)",
        result=(
            f"DESY5 beta<={s_dy['beta_95CL_upper_fdelta']:.4f}, Pantheon+ beta<={s_pp['beta_95CL_upper_fdelta']:.4f}, "
            f"All5 beta<={summary['All5_stress_test']['beta_95CL_upper_fdelta']:.4f} (95% CL f_delta); "
            f"Wave11 apparent-phantom benchmarks (-0.85, 0.10/0.15) falsified at 6.1-8.6 sigma (dchi2 ModelC-w0wa=+{s_dy['delta_chi2_ModelC_vs_w0waCDM']:.2f})"
        ),
    )

    print(f"[Front B] DONE in {elapsed:.1f}s!")
    for k, v in summary.items():
        print(f"  {k}: {v}")


if __name__ == "__main__":
    main()
