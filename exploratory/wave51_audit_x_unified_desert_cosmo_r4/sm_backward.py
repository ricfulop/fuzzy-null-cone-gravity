"""Independent two-loop SM backward run from m_t down to M_Z (audit lane, probe B).

Beta functions: MS-bar, one plus two loops, transcribed from the textbook compilation in
Buttazzo et al., arXiv:1307.3536, appendix B, eqs. (96)-(103) (written there as d/d ln mu^2 of
g_i^2, y^2 and lambda; three-loop terms dropped because the audited engine is two-loop).
Conventions: g1 in GUT normalisation (g1^2 = 5 gY^2 / 3), V = lambda (H^dag H - v^2/2)^2.
Only the third-generation Yukawa couplings (yt, yb, ytau) are kept.

The boundary values at mu = m_t are NOT computed here: the caller supplies them (in this audit they
are the audited matching's values, i.e. the object under test).
"""
from __future__ import annotations

import math

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar

MZ_GEV = 91.1876
L1 = 1.0 / (16.0 * math.pi ** 2)
L2 = L1 * L1
NAMES = ("g1", "g2", "g3", "yt", "yb", "ytau", "lam")


def betas_mu2(v: np.ndarray, loops: int = 2) -> np.ndarray:
    """d/d ln mu^2 of (g1^2, g2^2, g3^2, yt^2, yb^2, ytau^2, lambda)."""
    g1, g2, g3, yt, yb, yta, lam = (float(a) for a in v)
    a1, a2, a3 = g1 * g1, g2 * g2, g3 * g3
    t, b, ta = yt * yt, yb * yb, yta * yta
    out = np.zeros(7)
    # gauge, eqs. (96)-(98)
    out[0] = a1 * a1 * L1 * (41.0 / 10.0)
    out[1] = a2 * a2 * L1 * (-19.0 / 6.0)
    out[2] = a3 * a3 * L1 * (-7.0)
    # Yukawas, eqs. (101)-(103)
    out[3] = t * L1 * (4.5 * t + 1.5 * b + ta - 8.0 * a3 - 2.25 * a2 - 17.0 / 20.0 * a1)
    out[4] = b * L1 * (1.5 * t + 4.5 * b + ta - 8.0 * a3 - 2.25 * a2 - 0.25 * a1)
    out[5] = ta * L1 * (3.0 * t + 3.0 * b + 2.5 * ta - 2.25 * a2 - 2.25 * a1)
    # Higgs quartic, eq. (99)
    out[6] = L1 * (
        lam * (12.0 * lam + 6.0 * t + 6.0 * b + 2.0 * ta - 4.5 * a2 - 0.9 * a1)
        - 3.0 * t * t - 3.0 * b * b - ta * ta
        + 9.0 / 16.0 * a2 * a2 + 27.0 / 400.0 * a1 * a1 + 9.0 / 40.0 * a2 * a1
    )
    if loops < 2:
        return out
    out[0] += a1 * a1 * L2 * (
        44.0 / 5.0 * a3 + 27.0 / 10.0 * a2 + 199.0 / 50.0 * a1
        - 17.0 / 10.0 * t - 0.5 * b - 1.5 * ta
    )
    out[1] += a2 * a2 * L2 * (
        12.0 * a3 + 35.0 / 6.0 * a2 + 9.0 / 10.0 * a1 - 1.5 * t - 1.5 * b - 0.5 * ta
    )
    out[2] += a3 * a3 * L2 * (-26.0 * a3 + 4.5 * a2 + 11.0 / 10.0 * a1 - 2.0 * t - 2.0 * b)
    out[3] += t * L2 * (
        t * (-12.0 * t - 11.0 / 4.0 * b - 9.0 / 4.0 * ta - 12.0 * lam + 36.0 * a3
             + 225.0 / 16.0 * a2 + 393.0 / 80.0 * a1)
        + b * (-0.25 * b + 1.25 * ta + 4.0 * a3 + 99.0 / 16.0 * a2 + 7.0 / 80.0 * a1)
        + ta * (-9.0 / 4.0 * ta + 15.0 / 8.0 * a2 + 15.0 / 8.0 * a1)
        + 6.0 * lam * lam - 108.0 * a3 * a3 - 23.0 / 4.0 * a2 * a2 + 1187.0 / 600.0 * a1 * a1
        + 9.0 * a3 * a2 + 19.0 / 15.0 * a3 * a1 - 9.0 / 20.0 * a2 * a1
    )
    out[4] += b * L2 * (
        t * (-0.25 * t - 11.0 / 4.0 * b + 1.25 * ta + 4.0 * a3 + 99.0 / 16.0 * a2 + 91.0 / 80.0 * a1)
        + b * (-12.0 * b - 9.0 / 4.0 * ta - 12.0 * lam + 36.0 * a3 + 225.0 / 16.0 * a2
               + 237.0 / 80.0 * a1)
        + ta * (-9.0 / 4.0 * ta + 15.0 / 8.0 * a2 + 15.0 / 8.0 * a1)
        + 6.0 * lam * lam - 108.0 * a3 * a3 - 23.0 / 4.0 * a2 * a2 - 127.0 / 600.0 * a1 * a1
        + 9.0 * a3 * a2 + 31.0 / 15.0 * a3 * a1 - 27.0 / 20.0 * a2 * a1
    )
    out[5] += ta * L2 * (
        6.0 * lam * lam - 23.0 / 4.0 * a2 * a2 + 1371.0 / 200.0 * a1 * a1 + 27.0 / 20.0 * a2 * a1
        + t * (-27.0 / 4.0 * t + 1.5 * b - 27.0 / 4.0 * ta + 20.0 * a3 + 45.0 / 8.0 * a2 + 17.0 / 8.0 * a1)
        + b * (-27.0 / 4.0 * b - 27.0 / 4.0 * ta + 20.0 * a3 + 45.0 / 8.0 * a2 + 5.0 / 8.0 * a1)
        + ta * (-3.0 * ta - 12.0 * lam + 165.0 / 16.0 * a2 + 537.0 / 80.0 * a1)
    )
    out[6] += L2 * (
        lam * lam * (-156.0 * lam - 72.0 * t - 72.0 * b - 24.0 * ta + 54.0 * a2 + 54.0 / 5.0 * a1)
        + lam * t * (-1.5 * t - 21.0 * b + 40.0 * a3 + 45.0 / 4.0 * a2 + 17.0 / 4.0 * a1)
        + lam * b * (-1.5 * b + 40.0 * a3 + 45.0 / 4.0 * a2 + 5.0 / 4.0 * a1)
        + lam * ta * (-0.5 * ta + 15.0 / 4.0 * a2 + 15.0 / 4.0 * a1)
        + lam * (-73.0 / 16.0 * a2 * a2 + 1887.0 / 400.0 * a1 * a1 + 117.0 / 40.0 * a2 * a1)
        + t * t * (15.0 * t - 3.0 * b - 16.0 * a3 - 0.8 * a1)
        + t * (-9.0 / 8.0 * a2 * a2 - 171.0 / 200.0 * a1 * a1 + 63.0 / 20.0 * a2 * a1)
        + b * b * (-3.0 * t + 15.0 * b - 16.0 * a3 + 0.4 * a1)
        + b * (-9.0 / 8.0 * a2 * a2 + 9.0 / 40.0 * a1 * a1 + 27.0 / 20.0 * a2 * a1)
        + ta * ta * (5.0 * ta - 1.2 * a1)
        + ta * (-3.0 / 8.0 * a2 * a2 - 9.0 / 8.0 * a1 * a1 + 33.0 / 20.0 * a2 * a1)
        + 305.0 / 32.0 * a2 ** 3 - 3411.0 / 4000.0 * a1 ** 3
        - 289.0 / 160.0 * a2 * a2 * a1 - 1677.0 / 800.0 * a2 * a1 * a1
    )
    return out


def rhs_lnmu(_t: float, v: np.ndarray, loops: int = 2) -> np.ndarray:
    """d/d ln mu of (g1, g2, g3, yt, yb, ytau, lambda)."""
    b2 = betas_mu2(v, loops)
    out = np.empty(7)
    for i in range(6):
        out[i] = b2[i] / v[i] if v[i] != 0.0 else 0.0  # d x / d ln mu = (d x^2 / d ln mu^2) / x
    out[6] = 2.0 * b2[6]
    return out


def run_backward(boundary: dict, m_top: float, *, knots: int = 200, loops: int = 2,
                 mz: float = MZ_GEV) -> dict:
    """Integrate from mu = m_top down to mu = mz; record lambda_H on [mz, m_top]."""
    v0 = np.array([float(boundary[k]) for k in NAMES])
    t_hi, t_lo = math.log(m_top), math.log(mz)
    sol = solve_ivp(lambda tt, vv: rhs_lnmu(tt, vv, loops), (t_hi, t_lo), v0, method="DOP853",
                    rtol=1e-12, atol=1e-15, dense_output=True)
    if not sol.success:
        raise RuntimeError(f"backward SM run failed: {sol.message}")
    ts = np.linspace(t_lo, t_hi, knots)
    ys = sol.sol(ts)
    lam = ys[6]
    k = int(np.argmin(lam))
    lam_min = float(lam[k])
    t_min = float(ts[k])
    # refine the minimum inside the neighbouring knot interval (only lowers or keeps the knot min)
    lo, hi = float(ts[max(k - 1, 0)]), float(ts[min(k + 1, knots - 1)])
    if hi > lo:
        res = minimize_scalar(lambda tt: float(sol.sol(tt)[6]), bounds=(lo, hi), method="bounded",
                              options={"xatol": 1e-12})
        if res.success and float(res.fun) < lam_min:
            lam_min, t_min = float(res.fun), float(res.x)
    at_mz = ys[:, 0]
    return {
        "knots": int(knots),
        "loops": int(loops),
        "scale_min_GeV": float(mz),
        "scale_max_GeV": float(m_top),
        "t_knots": [float(x) for x in ts],
        "lambda_H_knots": [float(x) for x in lam],
        "min_lambda_H": lam_min,
        "argmin_mu_GeV": math.exp(t_min),
        "lambda_H_at_MZ": float(at_mz[6]),
        "lambda_H_at_mt": float(v0[6]),
        "g1_at_MZ": float(at_mz[0]),
        "g2_at_MZ": float(at_mz[1]),
        "g3_at_MZ": float(at_mz[2]),
        "yt_at_MZ": float(at_mz[3]),
    }
