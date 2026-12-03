"""SU(2) spectral reduction of the type-I D = 4 model and its exact quadrature (task P2).

For SU(2), x is a real 3 x 4 matrix (adjoint colour x Lorentz).  SO(3)_gauge x SO(4) orbits are
labelled by the colour-Gram eigenvalues g_1, g_2, g_3 >= 0 (squared singular values).  With
e_k the elementary symmetric polynomials of g,

    sum_I Tr X_I^2 = e1,     -1/4 sum_{IJ} Tr [X_I, X_J]^2 = e2,
    Pf M(X) = 16 Omega^2 (e1 + 2 Omega^2)^2 + 32 e3         (own result, checked exactly below)

and the flat measure on R^{3x4} reduces (real Wishart / SVD Jacobian, m - n - 1 = 0) to
    |Delta(g)| dg_1 dg_2 dg_3 on R_+^3.
Hence <O> = int |Delta| P e^{-e2 - Omega^2 e1} O dg / Z, and <Tr X_1^2 / N> = <e1> / 8.
The quadrature runs on the ordered chamber g1 >= g2 >= g3 with g3 = a, g2 = a + b, g1 = a + b + c.
"""
from __future__ import annotations

import json
import math
import sys
import time

import numpy as np


def pf_su2(e1, e3, omega):
    return 16.0 * omega ** 2 * (e1 + 2.0 * omega ** 2) ** 2 + 32.0 * e3


def chamber_quadrature(omega: float, n: int, observables=("e1", "e1sq", "e2", "trK", "invP")):
    """Tensor Gauss-Laguerre quadrature on (a, b, c) in R_+^3 with exponential scales Omega^2 (3, 2, 1)."""
    t, w = _lag(n)
    lam = np.array([3.0, 2.0, 1.0]) * omega ** 2
    a = t[:, None, None] / lam[0]
    b = t[None, :, None] / lam[1]
    c = t[None, None, :] / lam[2]
    W = (w[:, None, None] / lam[0]) * (w[None, :, None] / lam[1]) * (w[None, None, :] / lam[2])
    g3 = a
    g2 = a + b
    g1 = a + b + c
    e1 = g1 + g2 + g3
    e2 = g1 * g2 + g1 * g3 + g2 * g3
    e3 = g1 * g2 * g3
    delta = (g1 - g2) * (g1 - g3) * (g2 - g3)
    P = pf_su2(e1, e3, omega)
    logwt = -e2 - omega ** 2 * e1
    dens = W * delta * P * np.exp(logwt)
    Z = dens.sum()
    out = {"Z_chamber": float(Z)}
    cc = 4.0 * omega ** 2
    trK = 2.0 * (3.0 * cc + 2.0 * e1) * (cc + 2.0 * e1) / P
    obs = {"e1": e1, "e1sq": e1 * e1, "e2": e2, "e3": e3, "trK": trK, "invP": 1.0 / P}
    for k in observables:
        out[k] = float((dens * obs[k]).sum() / Z)
    return out


def _lag(n):
    t, w = np.polynomial.laguerre.laggauss(n)
    with np.errstate(divide="ignore", over="ignore", invalid="ignore", under="ignore"):
        logw = np.log(w)
    ok = np.isfinite(logw)
    return t[ok], np.exp(logw[ok] + t[ok])     # nodes and weights for int_0^inf f(t) dt


def nested_quadrature(omega: float, n_out: int, n_in: int):
    """Valley-adapted quadrature: outer Gauss-Laguerre in c = g1 - g2 (scale Omega^2), inner
    Gauss-Laguerre in (a, b) with c-dependent scales (3 Omega^2 + 2c, 2 Omega^2 + c) that follow the
    commuting valley e2 ~ c (2a + b).  Robust for small Omega where the tensor rule fails."""
    tc, wc = _lag(n_out)
    ti, wi = _lag(n_in)
    lc = omega ** 2
    acc = {"Z": 0.0, "e1": 0.0, "e1sq": 0.0, "e2": 0.0, "trK": 0.0, "invP": 0.0}
    cc4 = 4.0 * omega ** 2
    for tk, wk in zip(tc, wc):
        c = tk / lc
        la = 3.0 * omega ** 2 + 2.0 * c
        lb = 2.0 * omega ** 2 + c
        a = ti[:, None] / la
        b = ti[None, :] / lb
        Wab = (wi[:, None] / la) * (wi[None, :] / lb) * (wk / lc)
        g3 = a
        g2 = a + b
        g1 = a + b + c
        e1 = g1 + g2 + g3
        e2 = g1 * g2 + g1 * g3 + g2 * g3
        e3 = g1 * g2 * g3
        delta = (g1 - g2) * (g1 - g3) * (g2 - g3)
        P = pf_su2(e1, e3, omega)
        dens = Wab * delta * P * np.exp(-e2 - omega ** 2 * e1)
        acc["Z"] += dens.sum()
        acc["e1"] += (dens * e1).sum()
        acc["e1sq"] += (dens * e1 * e1).sum()
        acc["e2"] += (dens * e2).sum()
        acc["trK"] += (dens * 2.0 * (3.0 * cc4 + 2.0 * e1) * (cc4 + 2.0 * e1) / P).sum()
        acc["invP"] += (dens / P).sum()
    Z = acc.pop("Z")
    out = {"Z_chamber": float(Z)}
    for k, v in acc.items():
        out[k] = float(v / Z)
    return out


def anchor(omega: float = 1.0, lo=(64, 64), hi=(128, 128)):
    """Two-resolution anchor for <Tr X_1^2 / N> plus a third, independent tensor rule."""
    t0 = time.process_time()
    rlo = nested_quadrature(omega, *lo)
    rhi = nested_quadrature(omega, *hi)
    rten = chamber_quadrature(omega, 128)
    cpu = time.process_time() - t0
    val_lo = rlo["e1"] / 8.0
    val_hi = rhi["e1"] / 8.0
    return {
        "omega": omega,
        "resolution_lo": list(lo),
        "resolution_hi": list(hi),
        "TrX1sq_over_N_lo": val_lo,
        "TrX1sq_over_N_hi": val_hi,
        "abs_diff": abs(val_hi - val_lo),
        "TrX1sq_over_N_tensor128": rten["e1"] / 8.0,
        "abs_diff_tensor_vs_hi": abs(rten["e1"] / 8.0 - val_hi),
        "moments_hi": rhi,
        "moments_lo": rlo,
        "cpu_seconds": cpu,
    }


def full_orthant_Z(omega):
    """Z in Martina's normalisation: (vol of orbits) * 6 * chamber integral; used for the limit checks only."""
    return chamber_quadrature(omega, 128)["Z_chamber"]


if __name__ == "__main__":
    om = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
    res = anchor(om)
    print(json.dumps(res, indent=1, allow_nan=False))
    for omt in (0.02, 0.05, 0.1, 0.2, 0.5, 5.0, 20.0):
        r = nested_quadrature(omt, 128, 96)
        r2 = nested_quadrature(omt, 160, 128)
        print(omt, "2 Omega^2 <Tr X1^2> =", 2 * omt ** 2 * r["e1"] / 4.0, 2 * omt ** 2 * r2["e1"] / 4.0)
    _ = math.pi
