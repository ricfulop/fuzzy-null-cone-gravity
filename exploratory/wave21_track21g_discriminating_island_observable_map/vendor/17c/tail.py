"""Rigorous spin-tail bound for tail-summable separators (Track 17C, Task 1).

For a separator y in V (csmodel.separator_basis) and a mass node x, every continuum heavy row
pairing is a Wigner-d coefficient

    a_J^f(x) = int_{z_a}^{z_b} h_f(z) d^J_f(z) dz,  f in {eq: d^J_00 = P_J, opp: d^J_44, mix: d^J_04},

with z = 1 - 2p^2/x, p dp = (x/4)|dz| and (derivation in report.md, Task 1)

    h_eq  = (x/4) [Pi_b2 x/(x-q) - Pi_f2/x + Pi_b3/x^2]
    h_opp = (x/4) [Pi_b2 ((x-q)/x)^2 + Pi_f2/x + Pi_b3/(x(x-q))] / (1-q/x)^4
    h_mix = Pi_mix (2x-q) / (4 q (1-q/x)^2)

where Pi_r(p) = sum_k y_{r,k} T_k(2p/p_max-1)(p_max-p)^4. For y in V the unsmeared reference
terms cancel identically, so these are the complete pairings. Each d^J_f is an eigenfunction of
L_f = d/dz (1-z^2) d/dz - V_f(z) with eigenvalue -J(J+1), V_eq = 0, V_opp = 32/(1+z),
V_mix = 16/(1-z^2), and int d^J_f^2 dz = 2/(2J+1). If h_f and h_f' vanish at both ends of
[z_a, z_b] (order-2 vanishing of the smearing at p_min; (p_max-p)^4 at p_max), Green's identity
has no boundary term and Parseval gives

    sum_J (2J+1)/2 (J(J+1))^2 (a_J^f)^2 = int (L_f h_f)^2 dz =: N_f(x).

Cauchy-Schwarz with sum_{J > J_A} (2J+1)/(J(J+1))^2 = 1/(J_A+1)^2 (telescoping) then gives

    sum_{J > J_A} (2J+1) |a_J^f| <= sqrt(2 N_f(x)) / (J_A + 1).

In p, L_f h = (x/4)[(1-q/x) h'' + (1-3q/x) h'/p] - V_f h with V_opp = 16/(1-q/x),
V_mix = 4x/(q(1-q/x)), and dz = (4p/x) dp.
"""
from __future__ import annotations

from functools import lru_cache

import numpy as np
import sympy as sp
from numpy.polynomial import polynomial as Pw
from numpy.polynomial.legendre import leggauss

import csmodel as cs

_p, _x = sp.symbols("p x", positive=True)
_q = _p ** 2
_KERNELS = {
    "eq": {"b2": (_x / 4) * _x / (_x - _q), "f2": (_x / 4) * (-1 / _x), "b3": (_x / 4) / _x ** 2},
    "opp": {"b2": (_x / 4) * ((_x - _q) / _x) ** 2 / (1 - _q / _x) ** 4,
            "f2": (_x / 4) / _x / (1 - _q / _x) ** 4,
            "b3": (_x / 4) / (_x * (_x - _q)) / (1 - _q / _x) ** 4},
    "mix": {"mix": (2 * _x - _q) / (4 * _q * (1 - _q / _x) ** 2)},
}


@lru_cache(maxsize=None)
def _kernel_funcs(fam, r):
    k = _KERNELS[fam][r]
    return tuple(sp.lambdify((_p, _x), sp.simplify(e), "numpy") for e in (k, sp.diff(k, _p), sp.diff(k, _p, 2)))


def potential(fam, p, x):
    q = p * p
    if fam == "eq":
        return 0 * p
    if fam == "opp":
        return 16.0 / (1 - q / x)
    return 4 * x / (q * (1 - q / x))


def p_grid(x, p_min=0.01, p_max=cs.PMAX, panels=400, order=20):
    """Composite Gauss-Legendre grid in p, graded towards both ends (smooth integrands only)."""
    s, ws = leggauss(order)
    # map t in [0,1] -> p with clustering at both ends: p = p_min + (p_max-p_min)(1-cos(pi t))/2
    t = np.linspace(0, 1, panels + 1)
    edges = p_min + (p_max - p_min) * (1 - np.cos(np.pi * t)) / 2
    mid, half = (edges[:-1] + edges[1:]) / 2, (edges[1:] - edges[:-1]) / 2
    return (mid[:, None] + half[:, None] * s).ravel(), (half[:, None] * ws).ravel()


def h_and_L(y, x, p, fam):
    """Values of h_f and L_f h_f on nodes p for separator y (38-vector, assumed in V)."""
    polys = cs.family_polys(y)
    h = np.zeros_like(p); h1 = np.zeros_like(p); h2 = np.zeros_like(p)
    for r, kfun in (("mix", None),) if fam == "mix" else (("b2", None), ("f2", None), ("b3", None)):
        P = polys[r]
        if not np.any(P):
            continue
        P0, P1, P2 = Pw.polyval(p, P), Pw.polyval(p, Pw.polyder(P)), Pw.polyval(p, Pw.polyder(P, 2))
        k0, k1, k2 = (f(p, x) for f in _kernel_funcs(fam, r))
        h += P0 * k0
        h1 += P1 * k0 + P0 * k1
        h2 += P2 * k0 + 2 * P1 * k1 + P0 * k2
    q = p * p
    L = (x / 4) * ((1 - q / x) * h2 + (1 - 3 * q / x) * h1 / p) - potential(fam, p, x) * h
    return h, L


def norm_LL(y, x, fam, panels=400, order=20):
    """N_f(x) = int (L_f h_f)^2 dz (float, composite Gauss-Legendre in p)."""
    p, w = p_grid(x, panels=panels, order=order)
    _, L = h_and_L(y, x, p, fam)
    return float(np.sum(w * L * L * 4 * p / x))


def gram(Bcols, x, fam, panels=400, order=20):
    """Gram matrix G[i,j] = int (L h_i)(L h_j) dz for the columns of B (float)."""
    p, w = p_grid(x, panels=panels, order=order)
    Ls = np.array([h_and_L(Bcols[:, i], x, p, fam)[1] for i in range(Bcols.shape[1])])
    W = w * 4 * p / x
    return (Ls * W) @ Ls.T
