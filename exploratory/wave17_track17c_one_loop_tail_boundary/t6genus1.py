"""Task 4: T6 genus-one coefficients in island coordinates (g0, g2, g3, g4), with g4 added.

Control point: type II on T6, every radius sqrt(alpha'), B = 0, g_s = 0.1 (16C's control).
M_s = 2/sqrt(alpha'), M_KK = 1/R = M_s/2, so M_gap = M_KK and every coefficient of mass power p
(g0: 6, g2: 10, g3: 12, g4: 14) is rescaled by (M_gap/M_s)^p (erratum 6).

Tree level (D'Hoker-Green-Vanhove 1502.06698 eq. 2.9, alpha'/4 = 1/M_s^2):
    f_tree = 3/sigma_3 + 2 zeta(3) + zeta(5) sigma_2 + (2/3) zeta(3)^2 sigma_3 + zeta(7)/2 sigma_2^2 + ...
    with sigma_3 = 3 stu: g0 = 2 zeta(3), g2 = zeta(5), g3 = 2 zeta(3)^2, g4 = zeta(7)/2.

Genus one: A_1 = 2 pi g_s^2 x int_F dmu Gamma_{6,6} sum_{p,q} j_(p,q) sigma_2^p sigma_3^q (16C's
normalization relative to tree, inherited from vendor16c/matching.py), with
    j_(0,0) = 1, j_(1,0) = E2, j_(0,1) = (5 E3 + zeta(3))/3          (16C torus_control)
    j_(2,0) = C_{2,1,1} - E4/2 + E2^2/2                               (DGV eq. 7.17, new here)
C_{2,1,1} is evaluated from its cusp expansion, DGV eqs. (5.6)-(5.7): constant term plus the
first Fourier mode; the omitted modes are O(|q|^2) = O(e^{-4 pi tau2}) <= 2e-5 relative on F.
Finite parts use 16C's keyhole convention: below tau2 = 1 the integrand is integrated as is;
above, the power-law Laurent terms of tau2 j^(0) are subtracted and their primitive at 1 is
added back, the log L term (coefficient c_log) is dropped (log 1 = 0). A change of the cusp
scale L -> e^rho L shifts a finite part by c_log rho: this is the scheme freedom that the
conversion to the finite-transfer scheme at mu = E fixes (report.md, Task 4).
"""
from __future__ import annotations

import sys
from math import pi
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import zeta

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "vendor16c"))
import matching as m16  # noqa: E402  (vendored 16C: eisenstein, torus_control)

Z3, Z5, Z7 = float(zeta(3)), float(zeta(5)), float(zeta(7))
POWERS = dict(g0=6, g2=10, g3=12, g4=14)
TREE_MS = dict(g0=2 * Z3, g2=Z5, g3=2 * Z3 ** 2, g4=Z7 / 2)


def c211(x, tau2):
    """C_{2,1,1} from DGV (5.6) + first Fourier mode (5.7); y = pi tau2."""
    y = pi * tau2
    c0 = 2 * y ** 4 / 14175 + Z3 * y / 45 + 5 * Z5 / (12 * y) - Z3 ** 2 / (4 * y * y) + 9 * Z7 / (16 * y ** 3)
    c1 = y / 45 + 1 / 3 + 11 / (12 * y) - Z3 / (2 * y * y) + 9 / (8 * y * y) + 9 / (16 * y ** 3)
    return c0 + 2 * c1 * np.exp(-2 * y) * np.cos(2 * pi * x)


def j20(x, tau2):
    E2, E4 = m16.eisenstein(2, x, tau2), m16.eisenstein(4, x, tau2)
    return c211(x, tau2) - E4 / 2 + E2 * E2 / 2


# Laurent (power) part of tau2 * j20^(0) in tau2, from the constant terms above:
A4 = 2 / 14175 - 1 / 9450 + 1 / (2 * 45 * 45)   # y^4 coefficient of j20^(0)
LAURENT_J20 = dict(p5=A4 * pi ** 4, p2=2 * pi * Z3 / 45, p0=5 * Z5 / (12 * pi), log=Z3 ** 2 / (4 * pi ** 2),
                   m2=Z7 / (4 * pi ** 3))


def lattice6(x, tau2, lattice=5):
    n = np.arange(-lattice, lattice + 1, dtype=float)
    m, ns = n[:, None], n[None, :]
    l2 = (np.exp(-pi * tau2[..., None, None] * (m * m + ns * ns)) * np.cos(2 * pi * x[..., None, None] * m * ns)).sum(axis=(-2, -1))
    return l2 ** 6


def finite_part_j20(cutoff=12.0, order=56, lattice=5):
    t, w = leggauss(order)
    x = (t / 2)[:, None]
    lower = np.sqrt(1 - x * x)
    total = 0.0
    for ya, yb in ((lower, np.ones_like(x)), (np.ones_like(x), np.full_like(x, cutoff))):
        y = ya + (yb - ya) * (1 + t) / 2
        weight = w[:, None] * w[None, :] * (yb - ya) / 4
        xx = np.broadcast_to(x, y.shape)
        integrand = y * lattice6(xx, y, lattice) * j20(xx, y)
        if np.all(ya == 1):
            L = LAURENT_J20
            integrand = integrand - (L["p5"] * y ** 5 + L["p2"] * y ** 2 + L["p0"] + L["log"] / y + L["m2"] / y ** 2)
        total += float((integrand * weight).sum())
    # tail of the subtracted integrand above the cutoff is exponentially small; Laurent primitives at 1
    L = LAURENT_J20
    prim1 = L["p5"] / 6 + L["p2"] / 3 + L["p0"] - L["m2"]
    return 2 * pi * (total - prim1)


def compute(g_s=0.1):
    ctl = m16.torus_control(g_s=g_s)
    ref = m16.torus_control(g_s=g_s, cutoff=14.0, order=68, lattice=6)
    E20 = finite_part_j20()
    E20r = finite_part_j20(cutoff=14.0, order=68, lattice=6)
    vals = ctl["modular_finite_parts"]
    genus1_ms = dict(g0=vals["E00"] * g_s ** 2, g2=vals["E10"] * g_s ** 2, g3=3 * vals["E01"] * g_s ** 2,
                     g4=E20 * g_s ** 2)
    ratio = 0.5
    tree_gap = {k: TREE_MS[k] * ratio ** POWERS[k] for k in POWERS}
    g1_gap = {k: genus1_ms[k] * ratio ** POWERS[k] for k in POWERS}
    # log-L (scheme) coefficients of the finite parts, times 2 pi g_s^2 and the sigma_3 -> stu factor
    logc_ms = dict(g0=0.0, g2=0.0, g3=3 * 2 * pi * (5 * Z5 / (4 * pi ** 2)) * g_s ** 2,
                   g4=2 * pi * LAURENT_J20["log"] * g_s ** 2)
    logc_gap = {k: logc_ms[k] * ratio ** POWERS[k] for k in POWERS}
    return dict(g_s=g_s, lambda_T6=g_s ** 2 / 8, M_gap_over_M_s=ratio,
                modular_finite_parts=dict(**vals, E20=E20),
                refined=dict(**ref["modular_finite_parts"], E20=E20r),
                tree_at_Ms=TREE_MS, genus1_modular_at_Ms=genus1_ms,
                tree_at_gap=tree_gap, genus1_modular_at_gap=g1_gap,
                log_scheme_coefficient_at_gap=logc_gap,
                total_modular_at_gap={k: tree_gap[k] + g1_gap[k] for k in POWERS})


if __name__ == "__main__":
    import json
    out = compute()
    (HERE / "results").mkdir(exist_ok=True)
    (HERE / "results" / "t6genus1.json").write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")
    print(json.dumps(out, indent=1))
