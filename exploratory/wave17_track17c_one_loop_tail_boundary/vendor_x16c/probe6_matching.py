"""Probe 6: audit of 16C's matching map (formulas, test vectors, T6 genus-one control).

(a) Formula checks: gap powers by dimensional analysis, the type-II tree rescaling,
    the synthetic KK tower test, the N=8 supertrace, and the KK-sum convergence condition.
(b) T6 genus-one control, recomputed with the audit's own code:
    - non-holomorphic Eisenstein E_s from the Chowla-Selberg expansion (mpmath K-Bessel),
      spot-checked against a brute-force lattice sum;
    - the self-dual circle lattice in its Lagrangian (Poisson-resummed) form,
      checked against the Hamiltonian form 16C uses;
    - the finite part FP = I_{F_L} - Prim(L) computed by direct integration up to y = L
      for two L values (L-independence check), with the 10D (d = 0) control against
      Zagier's theorem RN int_F E_s = 0 and RN int_F 1 = pi/3.

Usage: python probe6_matching.py
"""
from __future__ import annotations

import json
from math import gamma, pi, sqrt

import mpmath as mp
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import kv, zeta

import x16c_exact as X

Z3, Z5 = float(zeta(3)), float(zeta(5))


def eis_fourier(s, x, y, nmax=12):
    """E_s = sum' y^s / (pi^s |m + n tau|^{2s}) via Chowla-Selberg (own implementation)."""
    out = 2 * Z_(2 * s) * (y / pi) ** s + 2 * sqrt(pi) * gamma(s - .5) * Z_(2 * s - 1) * y ** (1 - s) / (pi ** s * gamma(s))
    acc = np.zeros_like(np.asarray(y, dtype=float))
    for n in range(1, nmax + 1):
        sig = sum(d ** (1 - 2 * s) for d in range(1, n + 1) if n % d == 0)
        acc = acc + n ** (s - .5) * sig * kv(s - .5, 2 * pi * n * y) * np.cos(2 * pi * n * x)
    return out + 8 * np.sqrt(y) * acc / gamma(s)


def Z_(s):
    return float(mp.zeta(s))


def eis_lattice(s, x, y, N=300):
    """Brute-force check (truncation error ~ N^{2-2s})."""
    m = np.arange(-N, N + 1)[:, None].astype(float)
    n = np.arange(-N, N + 1)[None, :].astype(float)
    a = (m + n * x) ** 2 + (n * y) ** 2
    a[N, N] = np.inf
    return float(np.sum(y ** s / (pi ** s * a ** s)))


def circle_hamiltonian(x, y, K=6):
    k = np.arange(-K, K + 1, dtype=float)
    p, w = k[:, None], k[None, :]
    return float(np.sum(np.exp(-pi * y * (p * p + w * w)) * np.cos(2 * pi * x * p * w)))


def circle_lagrangian(x, y, K=8):
    """Self-dual radius, alpha' = 1: Gamma_{1,1} = y^{-1/2} sum exp(-pi |m + n tau|^2 / y)."""
    k = np.arange(-K, K + 1, dtype=float)
    m, n = k[:, None], k[None, :]
    return float(np.sum(np.exp(-pi * ((m + n * x) ** 2 + (n * y) ** 2) / y)) / np.sqrt(y))


def finite_parts(d=6, L=6.0, nx=48, ny_low=40, ny_high=160, K=6):
    """FP of 2 pi int_F dmu Gamma_{d,d} B for B in {1, E2, (5E3 + zeta3)/3}; FP = I_{F_L} - Prim(L)."""
    t, w = leggauss(nx)
    xs = t / 2
    wx = w / 2
    k = np.arange(-K, K + 1, dtype=float)
    p2 = (k[:, None] ** 2 + k[None, :] ** 2)
    pw = k[:, None] * k[None, :]
    tot = np.zeros(3)
    # region A: sqrt(1-x^2) <= y <= 1 ; region B: 1 <= y <= L (several panels)
    ty, wy = leggauss(ny_low)
    for xi, wxi in zip(xs, wx):
        lo = np.sqrt(1 - xi * xi)
        segs = [(lo, 1.0)] + [(a, b) for a, b in zip(np.linspace(1, L, 9)[:-1], np.linspace(1, L, 9)[1:])]
        for a, b in segs:
            y = a + (b - a) * (ty + 1) / 2
            wyy = wy * (b - a) / 2
            lat = np.array([np.sum(np.exp(-pi * yy * p2) * np.cos(2 * pi * xi * pw)) for yy in y])
            gam = (np.sqrt(y) * lat) ** d  # Gamma_{d,d} = (sqrt(y) * Hamiltonian sum)^d
            e2, e3 = eis_fourier(2, xi, y), eis_fourier(3, xi, y)
            B = np.array([np.ones_like(y), e2, (5 * e3 + Z3) / 3])
            tot += (B * gam / y ** 2 * wyy).sum(axis=1) * wxi
    # cusp primitives at L of the power (and log) growth: Gamma -> y^{d/2}
    h = d / 2
    a2 = pi * pi / 45  # E2 ~ a2 y^2 + c2 / y
    c2 = Z3 / pi
    a3 = 2 * pi ** 3 / 945  # E3 ~ a3 y^3 + c3 / y^2
    c3 = 3 * Z5 / (4 * pi * pi)

    def prim(power, coef):  # int^L y^{power} dy, log for power = -1, constant dropped
        return coef * (np.log(L) if abs(power + 1) < 1e-12 else L ** (power + 1) / (power + 1))
    P0 = prim(h - 2, 1.0)
    P1 = prim(h, a2) + prim(h - 3, c2)
    P2 = prim(h + 1, 5 * a3 / 3) + prim(h - 4, 5 * c3 / 3) + prim(h - 2, Z3 / 3)
    return (2 * pi * (tot - np.array([P0, P1, P2]))).tolist()


def formula_checks():
    import matching as M16
    out = {}
    # (i) gap powers: coefficient of s^k t^l with k + l = n has mass dimension -(2n + 6) relative to 8 pi G/(stu)
    dims = dict(g0=0, g2=2, g3=3)  # polynomial degree in Mandelstams
    out["powers_from_dimension"] = {k: 2 * v + 6 for k, v in dims.items()}
    out["powers_16c"] = M16.POWERS
    out["powers_agree"] = all(M16.POWERS[k] == 2 * v + 6 for k, v in dims.items())
    out["type_II_g0_r01"] = 2 * Z3 * 0.1 ** 6
    out["type_II_g0_r05"] = 2 * Z3 * 0.5 ** 6
    out["synthetic_tower"] = 2 * 1.0 + 6 * 0.5 * 0.5 ** 6
    out["n8_supertrace"] = 2 + 70 + 2 * (28 - 56 - 8)
    out["sm_supertrace_with_graviton"] = 2 + 4 + 2 * (12 - 45 - 0)
    # (ii) KK sum convergence: Weyl law d_n ~ n^{k-1} for k compact dims, m_n ~ n: sum d_n k_n (M_gap/m_n)^p
    out["kk_convergence"] = {f"p={p}": dict(converges_for_const_residue=bool(p > 6), marginal=bool(p == 6))
                             for p in (4, 6, 10, 12)}
    out["kk_note"] = ("six compact dimensions: the per-state constant-residue sum converges only for p > 6; "
                      "g0 (p = 6) is log divergent and a3 (p = 4) power divergent unless residues decay")
    return out


def main():
    res = dict(formulas=formula_checks())
    pts = [(0.1, 1.2), (-0.3, 0.98), (0.45, 2.0)]
    res["eisenstein_spot"] = [dict(tau=[x, y], s=s, fourier=float(eis_fourier(s, x, np.array([y]))[0]),
                                   lattice=eis_lattice(s, x, y), rel=abs(float(eis_fourier(s, x, np.array([y]))[0]) - eis_lattice(s, x, y)) / eis_lattice(s, x, y))
                              for x, y in pts for s in (2, 3)]
    # Poisson resummation: Hamiltonian sum = y^{-1/2} sum exp(-pi|m+n tau|^2/y); Gamma_{1,1} = sqrt(y) * Hamiltonian
    res["circle_forms"] = [dict(tau=[x, y], hamiltonian=circle_hamiltonian(x, y), lagrangian=circle_lagrangian(x, y),
                                rel=abs(circle_hamiltonian(x, y) - circle_lagrangian(x, y)) / circle_lagrangian(x, y))
                           for x, y in pts]

    def gamma66(tau):
        return (np.sqrt(tau.imag) * circle_hamiltonian(tau.real, tau.imag)) ** 6
    res["modular_invariance"] = [dict(tau=[t.real, t.imag], gamma66=gamma66(t), gamma66_S=gamma66(-1 / t),
                                      gamma66_T=gamma66(t + 1)) for t in (complex(.1, 1.2), complex(-.3, .98), complex(.2, .7))]
    ten = finite_parts(d=0, L=6.0)
    res["d0_control"] = dict(values=ten, expected=[2 * pi * pi / 3, 0.0, 2 * pi * (Z3 / 3) * pi / 3])
    six_a = finite_parts(d=6, L=5.0)
    six_m = finite_parts(d=6, L=7.0)
    six_b = finite_parts(d=6, L=9.0, ny_low=48)
    res["d6_finite_parts"] = dict(L5=six_a, L7=six_m, L9=six_b, max_L_spread_7_9=float(np.max(np.abs(np.array(six_m) - np.array(six_b)))))
    c16 = X.load16c("matching_map.json")["torus_genus1"]["modular_finite_parts"]
    res["d6_16c"] = c16
    res["d6_max_abs_diff_vs_16c"] = float(np.max(np.abs(np.array(six_b) - np.array([c16["E00"], c16["E10"], c16["E01"]]))))
    p = X.HERE / "results" / "probe6_matching.json"
    p.write_text(json.dumps(res, indent=1, allow_nan=False) + "\n")
    print(json.dumps({k: res[k] for k in ("d0_control", "d6_finite_parts", "d6_16c", "d6_max_abs_diff_vs_16c")}, indent=1))


if __name__ == "__main__":
    main()
