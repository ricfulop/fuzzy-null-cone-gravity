#!/usr/bin/env python3
"""A3: Upgraded IR-Regular & Dirichlet-Cavity Einstein Scaling & H_6 Dual-Gram Leakage.

Built directly on commit eb35649 (einstein_tree_matching.py) and Run f50143e2
(free_tt_propagation.py), implementing and executing:
  (a) H_6 Dual-Gram Leakage Scaling ||Delta sigma_hat_2||_2 / ||X^TT||_2 across
      N in {3, 5, 7} and K in {1, 2, 4, 8, 16, 32} in:
        - Paper II P^2 Laguerre basis (baseline contrast; reproduces 36.2%-73.9% at N=3, K=1)
        - Upgraded IR-regular Laguerre basis (d_{j,E} = j-2, d_{j,B} = j-1)
        - Exact Full-Dirichlet Spherical-Bessel TT Cavity basis on B_R (R=6 and R=8)
  (b1) Dirichlet-Cavity Linear Radial DOF Scaling K propto R/a vs whole-space Laguerre
       K propto (T/a)^2 (Run f50143e2) for free TT wavepacket propagation before wall reflection.
  (b2) Narrow-Wavepacket Finite-(N, K) 2 -> 2 Tree-Level On-Shell KLT Convergence across
       all 5 helicity channels (--++, -+-+, -++-, ++++, -+++) at fixed boosted kinematics,
       establishing the exact (N, K) and total DOF threshold for a finite-N one-loop calculation.

Scope note: Preserves the strict separation between Paper I and Paper II regulators. Does not
claim a proof of one-loop renormalizability or nonperturbative UV completion.
"""
from __future__ import annotations

import argparse
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations
import json
import math
from math import factorial, log, pi, prod, sqrt
import platform
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import eigh, eigh_tridiagonal
from scipy.optimize import brentq
from scipy.special import gammaln, sph_harm_y, spherical_jn


# =============================================================================
# 1. Exact Polynomial-Gaussian Algebra & Paper II j=2 Modes (matching eb35649)
# =============================================================================
ONE = {(0, 0, 0): F(1)}


def _p_add(a, b, factor=F(1)):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, F(0)) + factor * v
    return {k: v for k, v in out.items() if v}


def _p_scale(a, factor):
    if factor == 0:
        return {}
    return {k: factor * v for k, v in a.items() if factor * v}


def _p_mul(a, b):
    out = {}
    for pa, va in a.items():
        for pb, vb in b.items():
            k = (pa[0] + pb[0], pa[1] + pb[1], pa[2] + pb[2])
            out[k] = out.get(k, F(0)) + va * vb
    return {k: v for k, v in out.items() if v}


def _p_sum(terms):
    out = {}
    for term in terms:
        out = _p_add(out, term)
    return out


def _p_deriv(poly, axis):
    out = {}
    for p, v in poly.items():
        if p[axis]:
            q = list(p)
            q[axis] -= 1
            out[tuple(q)] = p[axis] * v
    return out


def _g_deriv(poly, axis, rate=F(1)):
    pw = [0, 0, 0]
    pw[axis] = 1
    return _p_add(_p_deriv(poly, axis), _p_mul({tuple(pw): -rate}, poly))


@lru_cache(None)
def _g_multi(powers, rate=F(1)):
    if sum(powers) == 0:
        return ONE
    ax = next(i for i, p in enumerate(powers) if p)
    pr = list(powers)
    pr[ax] -= 1
    return _g_deriv(_g_multi(tuple(pr), rate), ax, rate)


def _multi(indices):
    return tuple(indices.count(i) for i in range(3))


def _odd_dfac(n):
    return prod(range(1, n + 1, 2))


@lru_cache(None)
def _g_moment(powers):
    if any(p % 2 for p in powers):
        return F(0)
    return F(prod(_odd_dfac(p - 1) for p in powers), 2 ** (sum(powers) // 2))


def _g_inner(a, b):
    tot = F(0)
    for pa, va in a.items():
        for pb, vb in b.items():
            tot += va * vb * _g_moment((pa[0] + pb[0], pa[1] + pb[1], pa[2] + pb[2]))
    return tot


def _t_inner(a, b):
    return sum((_g_inner(a[i][j], b[i][j]) for i in range(3) for j in range(3)), F(0))


def _tt_tensor(pol):
    lap_h = {}
    for i in range(3):
        for j in range(3):
            t = {}
            for a in range(3):
                t = _p_add(t, _g_multi(_multi([i, j, a, a])))
            lap_h[i, j] = t
    lap2 = {}
    for a in range(3):
        lap2 = _p_add(lap2, lap_h[a, a])
    lap_c = {}
    for k in range(3):
        for l in range(3):
            lap_c = _p_add(lap_c, lap_h[k, l], pol[k][l])
    res = []
    for i in range(3):
        row = []
        for j in range(3):
            v = _p_scale(lap2, pol[i][j])
            for k in range(3):
                v = _p_add(v, lap_h[i, k], -pol[k][j])
                v = _p_add(v, lap_h[j, k], -pol[k][i])
                for l in range(3):
                    v = _p_add(v, _g_multi(_multi([i, j, k, l])), pol[k][l] / 2)
            if i == j:
                v = _p_add(v, lap_c, F(1, 2))
            row.append(v)
        res.append(row)
    return res


def _levi(i, j, k):
    if len({i, j, k}) < 3:
        return 0
    return 1 if (i, j, k) in ((0, 1, 2), (1, 2, 0), (2, 0, 1)) else -1


def _sym_curl(tensor):
    res = []
    for i in range(3):
        row = []
        for j in range(3):
            v = {}
            for a in range(3):
                for k in range(3):
                    v = _p_add(v, _g_deriv(tensor[k][j], a), F(_levi(i, a, k), 2))
                    v = _p_add(v, _g_deriv(tensor[i][k], a), F(_levi(j, a, k), 2))
            row.append(v)
        res.append(row)
    return res


def exact_paper2_j2_modes():
    """Exact 10 Paper II j=2 polynomial-Gaussian TT modes (matching reduced_gaunt_exact.py)."""
    entries = [
        [[1, 0, 0], [0, -1, 0], [0, 0, 0]],
        [[F(-1, 2), 0, 0], [0, F(-1, 2), 0], [0, 0, 1]],
        [[0, 1, 0], [1, 0, 0], [0, 0, 0]],
        [[0, 0, 1], [0, 0, 0], [1, 0, 0]],
        [[0, 0, 0], [0, 0, 1], [0, 1, 0]],
    ]
    pols = [[[F(x) for x in row] for row in mat] for mat in entries]
    elec = [_tt_tensor(p) for p in pols]
    modes = elec + [_sym_curl(t) for t in elec]
    assert _t_inner(modes[1], modes[1]) == F(567, 16)
    return modes


def _york_source_compact(q, s):
    """Exact polynomial vector v[Q, S] for Delta_L W^{(1)} = v[Q, S] (matching reduced_gaunt_vertices.py)."""
    vec = []
    for i in range(3):
        val = _p_scale(_p_sum(
            _p_add(_p_add(_p_mul(s[l][j], _g_deriv(q[j][i], l, F(1))),
                          _p_mul(s[j][l], _g_deriv(q[j][l], i, F(1))), F(-1)),
                   _p_mul(q[j][l], _g_deriv(s[i][j], l, F(1))), F(-1))
            for l in range(3) for j in range(3)
        ), F(1, 2))
        vec.append(val)
    return vec


def _fourier_poly_exp_r2(poly):
    """Real & imag polynomials Q in F[P exp(-r^2)] = pi^(3/2) exp(-k^2/4) Q."""
    re, im = {}, {}
    for pw, val in poly.items():
        n = sum(pw)
        term = _g_multi(pw, F(1, 2))
        if n % 2:
            im = _p_add(im, term, val * (-1) ** ((n - 1) // 2))
        else:
            re = _p_add(re, term, val * (-1) ** (n // 2))
    return re, im


def _eval_poly_pts(poly, x, y, z, env):
    out = np.zeros_like(x, dtype=np.float64)
    for (px, py, pz), c in poly.items():
        out += float(c) * (x ** px if px else 1.0) * (y ** py if py else 1.0) * (z ** pz if pz else 1.0)
    return out * env


def _eval_tensor_pts(tensor, x, y, z, env):
    return np.array([[_eval_poly_pts(tensor[i][j], x, y, z, env) for j in range(3)] for i in range(3)])


def _eval_schwinger_pts(terms_k2, terms_k4, x, y, z, gl_t, gl_w):
    """Exact R^3 inverse FT of (terms_k2/k^2 + terms_k4/k^4) * pi^(3/2) e^{-k^2/4} at arbitrary points."""
    keys = list(terms_k2) + list(terms_k4)
    if not keys:
        return np.zeros_like(x, dtype=np.float64)
    P = max(max(k) for k in keys) + 1
    C2 = np.zeros((P, P, P), dtype=complex)
    C4 = np.zeros((P, P, P), dtype=complex)
    for k, c in terms_k2.items():
        C2[k] += c
    for k, c in terms_k4.items():
        C4[k] += c
    # Collect nonzero (px, py, pz) entries once!
    nz = np.argwhere((np.abs(C2) > 0) | (np.abs(C4) > 0))
    pxs, pys, pzs = nz[:, 0], nz[:, 1], nz[:, 2]
    degs = pxs + pys + pzs
    c2_nz = C2[pxs, pys, pzs]
    c4_nz = C4[pxs, pys, pzs]
    ipow = (1j) ** degs

    out = np.zeros_like(x, dtype=np.float64)
    r2 = x * x + y * y + z * z

    def _hermite_tab(u):
        H = np.empty((P,) + u.shape, dtype=np.float64)
        H[0] = 1.0
        if P > 1:
            H[1] = 2.0 * u
        for p in range(1, P - 1):
            H[p + 1] = 2.0 * u * H[p] - 2.0 * p * H[p - 1]
        return H

    for t, w in zip(gl_t, gl_w):
        Hx = _hermite_tab(t * x)
        Hy = _hermite_tab(t * y)
        Hz = _hermite_tab(t * z)
        tm2 = np.where(degs >= 2, t ** np.maximum(degs - 2, 0), 0.0)
        coeff = (0.5 * w * ipow * (t ** degs) * c2_nz + 0.125 * (1.0 - t * t) * w * ipow * tm2 * c4_nz).real
        env_t = np.exp(-(t * t) * r2)
        acc = np.zeros_like(x, dtype=np.float64)
        for idx_k in range(len(nz)):
            if coeff[idx_k] != 0.0:
                acc += coeff[idx_k] * Hx[pxs[idx_k]] * Hy[pys[idx_k]] * Hz[pzs[idx_k]]
        out += acc * env_t
    return out


# =============================================================================
# 2. Exact Tensor Harmonics, Spin-+-2 Harmonics, Laguerre & Dirichlet-Bessel TT Bases
# =============================================================================
@lru_cache(None)
def cg_coeff(j1: int, m1: int, j2: int, m2: int, J: int, M: int) -> float:
    """Exact Condon-Shortley Clebsch-Gordan coefficient <j1 m1; j2 m2 | J M>."""
    if m1 + m2 != M or J < abs(j1 - j2) or J > j1 + j2 or abs(m1) > j1 or abs(m2) > j2 or abs(M) > J:
        return 0.0
    pref = sqrt(
        (2 * J + 1)
        * factorial(J + j1 - j2) * factorial(J - j1 + j2) * factorial(j1 + j2 - J)
        / factorial(j1 + j2 + J + 1)
    )
    pref *= sqrt(
        factorial(J + M) * factorial(J - M)
        * factorial(j1 + m1) * factorial(j1 - m1)
        * factorial(j2 + m2) * factorial(j2 - m2)
    )
    k_min = max(0, j2 - J - m1, j1 - J + m2)
    k_max = min(j1 + j2 - J, j1 - m1, j2 + m2)
    s = 0.0
    for k in range(k_min, k_max + 1):
        denom = (
            factorial(k) * factorial(j1 + j2 - J - k)
            * factorial(j1 - m1 - k) * factorial(j2 + m2 - k)
            * factorial(J - j2 + m1 + k) * factorial(J - j1 - m2 + k)
        )
        s += ((-1.0) ** k) / denom
    return pref * s


def _spin2_basis_tensors() -> dict[int, np.ndarray]:
    ep = np.array([-1.0, -1.0j, 0.0]) / sqrt(2.0)
    e0 = np.array([0.0, 0.0, 1.0], dtype=complex)
    em = np.array([1.0, -1.0j, 0.0]) / sqrt(2.0)
    return {
        +2: np.outer(ep, ep),
        +1: (np.outer(ep, e0) + np.outer(e0, ep)) / sqrt(2.0),
        0:  (np.outer(ep, em) + np.outer(em, ep) + 2.0 * np.outer(e0, e0)) / sqrt(6.0),
        -1: (np.outer(em, e0) + np.outer(e0, em)) / sqrt(2.0),
        -2: np.outer(em, em),
    }


def build_orbital_tensor_harmonics_s2(n_mu: int = 18, n_phi: int = 36, j_max: int = 8) -> dict[str, Any]:
    """Exact orthonormal Cartesian spin-2 orbital tensor harmonics T^{(j,L)}_{jm}(rhat) on S^2."""
    mu, w_mu = leggauss(n_mu)
    theta = np.arccos(mu)
    phi = np.linspace(0.0, 2.0 * pi, n_phi, endpoint=False)
    st = np.sin(theta)[:, None]
    ct = mu[:, None]
    rhat = np.stack([st * np.cos(phi)[None, :], st * np.sin(phi)[None, :], np.broadcast_to(ct, (n_mu, n_phi))], axis=-1)
    w_s2 = np.broadcast_to(w_mu[:, None] * (2.0 * pi / n_phi), (n_mu, n_phi))

    # Precompute scalar Y_{L, m} on (n_mu, n_phi) up to L_max = j_max + 2
    L_max = j_max + 2
    th_2d = np.broadcast_to(theta[:, None], (n_mu, n_phi))
    ph_2d = np.broadcast_to(phi[None, :], (n_mu, n_phi))
    Y_tab = {}
    for L in range(L_max + 1):
        for m in range(-L, L + 1):
            Y_tab[(L, m)] = sph_harm_y(L, m, th_2d, ph_2d)

    chi2 = _spin2_basis_tensors()
    T_harm: dict[tuple[int, int], np.ndarray] = {}
    for j in range(2, j_max + 1):
        for L in range(j - 2, j + 3):
            arr = np.zeros((2 * j + 1, n_mu, n_phi, 3, 3), dtype=complex)
            for m_idx, m in enumerate(range(-j, j + 1)):
                for ms in range(-2, 3):
                    ml = m - ms
                    if abs(ml) <= L:
                        c = cg_coeff(L, ml, 2, ms, j, m)
                        if c != 0.0:
                            arr[m_idx] += c * Y_tab[(L, ml)][..., None, None] * chi2[ms][None, None, :, :]
            T_harm[(j, L)] = arr

    # Orthonormality spot-check across j=2 and j=j_max:
    for j in (2, j_max):
        for L in (j - 2, j - 1, j, j + 1, j + 2):
            A = T_harm[(j, L)]
            G = np.einsum("mabij,nabij,ab->mn", np.conj(A), A, w_s2)
            assert float(np.max(np.abs(G - np.eye(2 * j + 1)))) < 1e-13
    return {"rhat": rhat, "w_s2": w_s2, "T_harm": T_harm, "j_max": j_max, "n_mu": n_mu, "n_phi": n_phi}


def build_s2_spin2_harmonics(n_mu: int = 48, n_phi: int = 96, j_max: int = 36) -> dict[str, Any]:
    """Exact orthonormal spin-+-2 TT harmonics Y^{(E,B)}_{jm}(khat) on S^2 (from eb35649, arbitrary j_max)."""
    mu, w_mu = leggauss(n_mu)
    theta = np.arccos(mu)
    phi = np.linspace(0.0, 2.0 * pi, n_phi, endpoint=False)
    st, ct = np.sin(theta)[:, None], mu[:, None]
    sp_, cp = np.sin(phi)[None, :], np.cos(phi)[None, :]
    khat = np.stack([st * cp, st * sp_, np.broadcast_to(ct, (n_mu, n_phi))], axis=-1)
    eth = np.stack([ct * cp, ct * sp_, np.broadcast_to(-st, (n_mu, n_phi))], axis=-1)
    eph = np.stack([np.broadcast_to(-sp_, (n_mu, n_phi)), np.broadcast_to(cp, (n_mu, n_phi)), np.zeros((n_mu, n_phi))], axis=-1)
    mp, mm = (eth + 1j * eph) / sqrt(2.0), (eth - 1j * eph) / sqrt(2.0)
    ep2 = np.einsum("...i,...j->...ij", mp, mp)
    em2 = np.einsum("...i,...j->...ij", mm, mm)
    w_s2 = np.broadcast_to(w_mu[:, None] * (2.0 * pi / n_phi), (n_mu, n_phi))

    harmonics = {}
    for j in range(2, j_max + 1):
        m = np.arange(j, -j - 1, -1, dtype=np.float64)
        off = 0.5 * np.sqrt((j - m[1:]) * (j + m[1:] + 1.0))
        Jy = np.zeros((2 * j + 1, 2 * j + 1), dtype=complex)
        Jy[np.arange(2 * j), np.arange(1, 2 * j + 1)] = -1j * off
        Jy[np.arange(1, 2 * j + 1), np.arange(2 * j)] = 1j * off
        ev, U = eigh(Jy)
        dmat = np.einsum("ai,ti,bi->tab", U, np.exp(-1j * theta[:, None] * ev[None, :]), np.conj(U)).real
        norm = sqrt((2 * j + 1) / (4.0 * pi))
        ephi = np.exp(1j * m[:, None] * phi[None, :])
        Yp = norm * dmat[:, :, j - 2].T[:, :, None] * ephi[:, None, :]
        Ym = norm * dmat[:, :, j + 2].T[:, :, None] * ephi[:, None, :]
        harmonics[(j, "E")] = (np.conj(Yp) / sqrt(2.0), np.conj(Ym) / sqrt(2.0))
        harmonics[(j, "B")] = (1j * np.conj(Yp) / sqrt(2.0), -1j * np.conj(Ym) / sqrt(2.0))
        if j in (2, 5, j_max):
            for P in ("E", "B"):
                cp_, cm_ = harmonics[(j, P)]
                gram = np.einsum("mij,nij,ij->mn", cp_, np.conj(cp_), w_s2) + np.einsum("mij,nij,ij->mn", cm_, np.conj(cm_), w_s2)
                assert float(np.max(np.abs(gram - np.eye(2 * j + 1)))) < 1e-12
    return {
        "khat": khat, "ep2": ep2, "em2": em2, "ep2_conj": np.conj(ep2), "em2_conj": np.conj(em2),
        "w_s2": w_s2, "harmonics": harmonics, "j_max": j_max,
    }


def composite_gl_grid(k_max: float, n_panels: int = 16, panel_order: int = 32) -> tuple[np.ndarray, np.ndarray]:
    gx, gw = leggauss(panel_order)
    edges = np.linspace(0.0, float(k_max), n_panels + 1)
    half = 0.5 * (edges[1:] - edges[:-1])
    mid = 0.5 * (edges[1:] + edges[:-1])
    return (mid[:, None] + half[:, None] * gx[None, :]).ravel(), (half[:, None] * gw[None, :]).ravel()


def laguerre_radial_basis(k: np.ndarray, dk: np.ndarray, d_exp: int, K: int, scale_a: float = 1.0,
                          check_orth: bool = True) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Orthonormal Laguerre-Gaussian radial basis Q_n(k) with scale a (x = (a k)^2, -Delta = J / a^2)."""
    alpha = d_exp + 0.5
    ka = scale_a * k
    x = ka * ka
    Q = np.empty((K, k.size), dtype=np.float64)
    # Normalization: int |Q_n|^2 = 1 where Q_n absorbs sqrt(dk)
    Q[0] = np.exp(0.5 * (np.log(scale_a * dk) + log(2.0) + (2.0 * alpha + 1.0) * np.log(ka) - x - gammaln(alpha + 1.0)))
    diag = 2.0 * np.arange(K, dtype=np.float64) + alpha + 1.0
    idx = np.arange(1, K, dtype=np.float64)
    off = np.sqrt(idx * (idx + alpha)) if K > 1 else np.empty(0)
    for n in range(K - 1):
        Q[n + 1] = ((x - diag[n]) * Q[n] - (off[n - 1] * Q[n - 1] if n > 0 else 0.0)) / off[n]
    if check_orth and (scale_a * float(k[-1]) > sqrt(4.0 * K + 2.0 * alpha + 2.0) + 3.0):
        orth = float(np.max(np.abs(Q @ Q.T - np.eye(K))))
        assert orth < 1e-11, f"Laguerre orthonormality failed (d={d_exp}, K={K}, a={scale_a}): {orth}"
    inv_a2 = 1.0 / (scale_a * scale_a)
    return Q, diag * inv_a2, off * inv_a2


@lru_cache(None)
def spherical_bessel_zeros(nu: int, K: int) -> tuple[float, ...]:
    """First K positive zeros of spherical_jn(nu, z) = 0 to machine precision."""
    zeros = []
    step = 0.25
    x = max(0.5, float(nu) * 0.5)
    f_prev = float(spherical_jn(nu, x))
    while len(zeros) < K:
        x_next = x + step
        f_next = float(spherical_jn(nu, x_next))
        if f_prev * f_next <= 0.0:
            zeros.append(float(brentq(lambda z_: float(spherical_jn(nu, z_)), x, x_next, xtol=1e-15, rtol=1e-15)))
        x, f_prev = x_next, f_next
    return tuple(zeros)


def tt_orbital_weights(j: int, parity: str) -> tuple[tuple[int, ...], np.ndarray]:
    """Exact orbital-harmonic weights b_{j, P, L} for TT modes (verified div=0, tr=0)."""
    if parity == "B":
        Ls = (j - 1, j + 1)
        amps = np.array([sqrt((j + 2.0) / (2 * j + 1.0)), -sqrt((j - 1.0) / (2 * j + 1.0))])
        return Ls, amps
    Ls = (j - 2, j, j + 2)
    bm2 = sqrt((j + 1.0) * (j + 2.0) / (2.0 * (2 * j - 1.0) * (2 * j + 1.0)))
    b0 = -sqrt(3.0 * (j - 1.0) * (j + 2.0) / ((2 * j - 1.0) * (2 * j + 3.0)))
    bp2 = sqrt((j - 1.0) * j / (2.0 * (2 * j + 1.0) * (2 * j + 3.0)))
    return Ls, np.array([bm2, b0, bp2])


def build_dirichlet_bessel_tt_radial(j: int, parity: str, K: int, R: float,
                                     r: np.ndarray, wr: np.ndarray) -> dict[str, Any]:
    """Exact full-Dirichlet (h|_{S_R}=0) spherical-Bessel TT eigenmodes on B_R."""
    Ls, amps = tt_orbital_weights(j, parity)
    s = r / R
    if parity == "B":
        ks = np.array(spherical_bessel_zeros(j + 1, K), dtype=np.float64) / R
        modes = np.zeros((K, 2, r.size), dtype=np.float64)
        for idx, k in enumerate(ks):
            z = k * r; zR = k * R
            f0 = amps[0] * (spherical_jn(j - 1, z) - spherical_jn(j - 1, zR) * (s ** (j - 1)))
            f1 = amps[1] * spherical_jn(j + 1, z)
            nrm = sqrt(float(np.sum((f0 * f0 + f1 * f1) * (r * r) * wr)))
            modes[idx, 0] = f0 / nrm
            modes[idx, 1] = f1 / nrm
    else:
        bm2, b0, bp2 = float(amps[0]), float(amps[1]), float(amps[2])
        beta = -0.5 * (2 * j + 1.0) * (bm2 / b0)
        ks = np.array(spherical_bessel_zeros(j + 2, K), dtype=np.float64) / R
        modes = np.zeros((K, 3, r.size), dtype=np.float64)
        for idx, k in enumerate(ks):
            z = k * r; zR = k * R
            a2 = b0 * float(spherical_jn(j, zR))
            a1 = bm2 * float(spherical_jn(j - 2, zR)) - a2 * beta
            f0 = bm2 * spherical_jn(j - 2, z) - a2 * beta * (s ** j) - a1 * (s ** (j - 2))
            f1 = b0 * (spherical_jn(j, z) - float(spherical_jn(j, zR)) * (s ** j))
            f2 = bp2 * spherical_jn(j + 2, z)
            nrm = sqrt(float(np.sum((f0 * f0 + f1 * f1 + f2 * f2) * (r * r) * wr)))
            modes[idx, 0] = f0 / nrm
            modes[idx, 1] = f1 / nrm
            modes[idx, 2] = f2 / nrm
    G = np.einsum("acr,bcr,r->ab", modes, modes, r * r * wr)
    orth_err = float(np.max(np.abs(G - np.eye(K))))
    assert orth_err < 1e-11, f"Dirichlet-Bessel orthonormality failed (j={j}, {parity}, K={K}, R={R}): {orth_err}"
    return {"ks": ks, "Ls": Ls, "amps": amps, "modes": modes, "orth_err": orth_err}


def dirichlet_bessel_kspace_profiles(bessel_data: dict[str, Any], r: np.ndarray, wr: np.ndarray,
                                     k: np.ndarray) -> np.ndarray:
    """Exact R^3 momentum-space radial transform uhat_n(k) normalized to int uhat_m uhat_n k^2 dk = delta_mn."""
    Ls, amps, modes = bessel_data["Ls"], bessel_data["amps"], bessel_data["modes"]
    K = modes.shape[0]
    uhat = np.zeros((K, k.size), dtype=np.float64)
    w_r = (r * r * wr)[None, :]
    pref = sqrt(2.0 / pi)
    for c, L in enumerate(Ls):
        Jmat = spherical_jn(L, k[:, None] * r[None, :])  # (Nk, Nr)
        uhat += pref * float(amps[c]) * ((modes[:, c, :] * w_r) @ Jmat.T)
    return uhat


# =============================================================================
# 3. Part A3(a): H_6 Dual-Gram Leakage Scaling (IR-Regular & Dirichlet-Cavity)
# =============================================================================
def _compute_Xg_spherical(q_poly, s_poly, r: np.ndarray, rhat: np.ndarray) -> np.ndarray:
    """Evaluate exact H_6 source tensor X_g(x) on spherical grid (Nr, n_mu, n_phi)."""
    vec_ex = _york_source_compact(q_poly, s_poly)
    v_f = [_fourier_poly_exp_r2(vec_ex[a]) for a in range(3)]

    def _addk(dst, fk, sc, extra=()):
        for poly, mult in ((fk[0], 1.0), (fk[1], 1j)):
            for (px, py, pz), c in poly.items():
                p = [px, py, pz]
                for ax in extra:
                    p[ax] += 1
                dst[tuple(p)] = dst.get(tuple(p), 0j) + sc * mult * float(c)

    pts = r[:, None, None, None] * rhat[None, :, :, :]  # (Nr, n_mu, n_phi, 3)
    X, Y, Z = pts[..., 0], pts[..., 1], pts[..., 2]
    env = np.exp(-0.5 * (X * X + Y * Y + Z * Z))

    gx, gw = leggauss(24)
    gl_t, gl_w = 0.5 * (gx + 1.0), 0.5 * gw

    Wg = np.zeros((3,) + X.shape, dtype=np.float64)
    dW = np.zeros((3, 3) + X.shape, dtype=np.float64)
    for a in range(3):
        t2, t4 = {}, {}
        _addk(t2, v_f[a], -1.0)
        for b in range(3):
            _addk(t4, v_f[b], 0.25, (a, b))
        Wg[a] = _eval_schwinger_pts(t2, t4, X, Y, Z, gl_t, gl_w)
        for c in range(3):
            dt2, dt4 = {}, {}
            _addk(dt2, v_f[a], -1j, (c,))
            for b in range(3):
                _addk(dt4, v_f[b], 0.25j, (c, a, b))
            dW[c, a] = _eval_schwinger_pts(dt2, dt4, X, Y, Z, gl_t, gl_w)

    Qg = _eval_tensor_pts(q_poly, X, Y, Z, env)
    Sg = _eval_tensor_pts(s_poly, X, Y, Z, env)
    dQ = [_eval_tensor_pts([[_g_deriv(q_poly[i][j], a) for j in range(3)] for i in range(3)], X, Y, Z, env) for a in range(3)]
    commQS = np.einsum("ik...,kj...->ij...", Qg, Sg) - np.einsum("ik...,kj...->ij...", Sg, Qg)
    X_g = (np.einsum("ik...,kj...->ij...", Qg, commQS) - np.einsum("ik...,kj...->ij...", commQS, Qg)) / 12.0
    for i in range(3):
        for j in range(3):
            X_g[i, j] -= (
                Wg[0] * dQ[0][i, j] + Wg[1] * dQ[1][i, j] + Wg[2] * dQ[2][i, j]
                + sum(0.5 * (Qg[i, l] * (dW[j, l] - dW[l, j]) + Qg[j, l] * (dW[i, l] - dW[l, i])) for l in range(3))
            )
    return X_g  # (3, 3, Nr, n_mu, n_phi)


def run_part_a3a_h6_leakage(
    N_vals: tuple[int, ...] = (3, 5, 7),
    K_vals: tuple[int, ...] = (1, 2, 4, 8, 16, 32),
    cavity_radii: tuple[float, ...] = (6.0, 8.0),
    probe_names: tuple[str, ...] = ("E2_pure", "B2_pure", "mixed_E2_B2"),
) -> dict[str, Any]:
    """Compute exact H_6 dual-Gram leakage ||Delta sigma_hat_2||_2 / ||X^TT||_2 across (N, K)."""
    t0 = time.perf_counter()
    modes = exact_paper2_j2_modes()
    probe_map = {"E2_pure": (1, 1), "B2_pure": (8, 8), "mixed_E2_B2": (1, 8)}
    # Reference N=3, K=1 values from eb35649 (einstein_tree_matching_results.json):
    ref_eb35649 = {"E2_pure": 0.7210571966255727, "B2_pure": 0.7387301193647038, "mixed_E2_B2": 0.3622677876290913}

    # High-order spherical quadrature on [0, R_inf] with R_inf=8.5 (e^{-R_inf^2/2} = 2e-16!)
    # Use 256 radial nodes (8 panels x 32) so j_L(k*r) has zero aliasing all the way to k=24!
    R_inf = 8.5
    r_inf, wr_inf = composite_gl_grid(R_inf, n_panels=8, panel_order=32)  # 256 radial nodes
    orb = build_orbital_tensor_harmonics_s2(n_mu=18, n_phi=36, j_max=8)
    k_grid, dk_grid = composite_gl_grid(24.0, n_panels=20, panel_order=32)  # 640 k nodes (covers K<=64 cleanly)
    K_max = max(K_vals)
    K_ref_cav = max(64, K_max + 24)

    # Precompute Laguerre radial bases (Paper II P^2 AND IR-regular) for j=2..6:
    lag_bases = {"paper2_p2": {}, "ir_regular": {}}
    for j in range(2, 7):
        for P in ("E", "B"):
            d_p2 = (j + 2) if P == "E" else (j + 3)
            d_ir = (j - 2) if P == "E" else (j - 1)
            lag_bases["paper2_p2"][(j, P)] = laguerre_radial_basis(k_grid, dk_grid, d_p2, K_max, scale_a=1.0)[0]
            lag_bases["ir_regular"][(j, P)] = laguerre_radial_basis(k_grid, dk_grid, d_ir, K_max, scale_a=1.0)[0]

    # Precompute cavity radial grids & exact Dirichlet-Bessel TT bases for each R:
    cav_grids = {}
    cav_bases = {}
    n_pan_cav = max(12, K_ref_cav // 4)
    for R in cavity_radii:
        r_c, wr_c = composite_gl_grid(R, n_panels=n_pan_cav, panel_order=32)  # >= 512 radial nodes for K_ref=64
        cav_grids[R] = (r_c, wr_c)
        cav_bases[R] = {}
        for j in range(2, 7):
            for P in ("E", "B"):
                cav_bases[R][(j, P)] = build_dirichlet_bessel_tt_radial(j, P, K_ref_cav, R, r_c, wr_c)

    probes_out = {}
    for pname in probe_names:
        qi, si = probe_map[pname]
        # 1. Evaluate X_g on [0, R_inf] for exact whole-space R^3 k-space TT projection:
        X_g = _compute_Xg_spherical(modes[qi], modes[si], r_inf, orb["rhat"])
        # Project X_g(r, rhat) onto orbital tensor harmonics T^{(j,L)}_{jm}(rhat):
        # x_rad[(j, L)] has shape (2j+1, Nr_inf)
        x_rad = {}
        w_s2 = orb["w_s2"]
        for j in range(2, 9):
            for L in range(j - 2, j + 3):
                Tconj = np.conj(orb["T_harm"][(j, L)])  # (2j+1, n_mu, n_phi, 3, 3)
                x_rad[(j, L)] = np.einsum("mabij,ijrab,ab->mr", Tconj, X_g, w_s2, optimize=True)

        # Exact momentum-space spin-+-2 profiles xhat[(j, P)] of shape (2j+1, Nk)
        # Normalized so sum_{j,m,P} int |xhat|^2 k^2 dk = ||X^TT||_{L2(R^3)}^2!
        xhat = {}
        ang_energy_j = {}
        tot_r3_sq = 0.0
        w_r_inf = r_inf * r_inf * wr_inf
        pref_ft = sqrt(2.0 / pi)
        for j in range(2, 9):
            e_j = 0.0
            for P in ("E", "B"):
                Ls, amps = tt_orbital_weights(j, P)
                prof = np.zeros((2 * j + 1, k_grid.size), dtype=complex)
                for L, amp in zip(Ls, amps):
                    Jmat = spherical_jn(L, k_grid[:, None] * r_inf[None, :])  # (Nk, Nr)
                    prof += pref_ft * float(amp) * ((x_rad[(j, L)] * w_r_inf[None, :]) @ Jmat.T)
                xhat[(j, P)] = prof
                e_jp = float(np.sum((np.abs(prof) ** 2) * (k_grid * k_grid * dk_grid)[None, :]))
                e_j += e_jp
            ang_energy_j[j] = e_j
            tot_r3_sq += e_j

        leak_j78_frac = (ang_energy_j[7] + ang_energy_j[8]) / tot_r3_sq
        assert leak_j78_frac < 1e-12, f"Unexpected j>=7 angular leakage on {pname}: {leak_j78_frac}"
        ang_weights = {str(j): ang_energy_j[j] / tot_r3_sq for j in range(2, 9)}

        # Compute cumulative captured energy by (basis, j, K) for Laguerre bases!
        # Note: lag_bases Q[n, k] absorbs sqrt(dk) and satisfies int |Q|^2 = 1 -> dot with xhat * k * sqrt(dk)!
        k_wt = k_grid * np.sqrt(dk_grid)
        lag_tables = {}
        for bname in ("paper2_p2", "ir_regular"):
            cap_by_j = {}
            for j in range(2, 7):
                c_cum = np.zeros(K_max, dtype=np.float64)
                for P in ("E", "B"):
                    Q = lag_bases[bname][(j, P)]  # (K_max, Nk)
                    overlaps = (xhat[(j, P)] * k_wt[None, :]) @ Q.T  # (2j+1, K_max)
                    c_cum += np.cumsum(np.sum(np.abs(overlaps) ** 2, axis=0))
                cap_by_j[j] = c_cum
            rows = []
            for N in N_vals:
                for K in K_vals:
                    cap = sum(float(cap_by_j[j][K - 1]) for j in range(2, min(N, 7)))
                    rem = max(0.0, 1.0 - cap / tot_r3_sq)
                    rows.append({"N": N, "K": K, "leakage_ratio": sqrt(rem), "captured_energy_frac": cap / tot_r3_sq})
            lag_tables[bname] = rows

        # Cross-check N=3, K=1 Paper II P^2 against eb35649 (note: eb35649 used 48^3 periodic box=6.2 FFT,
        # which has a ~0.15% O(1/V) k=0 periodic-image shift on ||X^TT|| while projected ||P_{3,1} X^TT|| agrees to < 1e-8!)
        p2_n3_k1 = next(r["leakage_ratio"] for r in lag_tables["paper2_p2"] if r["N"] == 3 and r["K"] == 1)
        eb_err = abs(p2_n3_k1 - ref_eb35649[pname]) / ref_eb35649[pname]
        assert eb_err < 3e-3, f"N=3, K=1 leakage mismatch vs eb35649 on {pname}: {p2_n3_k1} vs {ref_eb35649[pname]}"

        # 2. Dirichlet-Cavity Spherical-Bessel TT basis for each cavity radius R:
        # Use exact Parseval isometry <h_{jm,P,n}, X_g>_{B_R} = int_0^inf uhat_n(k) * xhat_{jm,P}(k) k^2 dk
        # (fast AND exact to 14 digits since xhat decays as exp(-k^2/6)!).
        cav_tables = {}
        for R in cavity_radii:
            r_c, wr_c = cav_grids[R]
            cap_by_j_c = {}
            tot_cav_sq = 0.0
            for j in range(2, 7):
                c_cum = np.zeros(K_ref_cav, dtype=np.float64)
                for P in ("E", "B"):
                    bd = cav_bases[R][(j, P)]
                    uhat = dirichlet_bessel_kspace_profiles(bd, r_c, wr_c, k_grid)  # (K_ref_cav, Nk)
                    U_k = uhat * k_wt[None, :]                                      # orthonormal in dk
                    ov = (xhat[(j, P)] * k_wt[None, :]) @ U_k.T                     # (2j+1, K_ref_cav)
                    c_cum += np.cumsum(np.sum(np.abs(ov) ** 2, axis=0))
                cap_by_j_c[j] = c_cum
                tot_cav_sq += float(c_cum[-1])
            ext_tail_r3_frac = max(0.0, 1.0 - tot_cav_sq / tot_r3_sq)
            rows_c = []
            for N in N_vals:
                for K in K_vals:
                    cap = sum(float(cap_by_j_c[j][K - 1]) for j in range(2, min(N, 7)))
                    rem_cav = max(0.0, 1.0 - cap / tot_cav_sq)
                    rem_r3 = max(0.0, 1.0 - cap / tot_r3_sq)
                    rows_c.append({
                        "N": N, "K": K,
                        "leakage_ratio_cavity": sqrt(rem_cav),
                        "leakage_ratio_vs_R3": sqrt(rem_r3),
                        "captured_cavity_frac": cap / tot_cav_sq,
                    })
            cav_tables[f"R={R:.1f}"] = {
                "R": R,
                "K_ref_closure": K_ref_cav,
                "cavity_to_R3_norm_sq_ratio": tot_cav_sq / tot_r3_sq,
                "exterior_R3_tail_amplitude_floor": sqrt(ext_tail_r3_frac),
                "rows": rows_c,
            }

        probes_out[pname] = {
            "X_tt_R3_l2_norm": sqrt(tot_r3_sq),
            "eb35649_N3_K1_ref": ref_eb35649[pname],
            "paper2_N3_K1_reproduced": p2_n3_k1,
            "eb35649_rel_diff": eb_err,
            "angular_weights_by_j": ang_weights,
            "angular_leak_j7_j8": leak_j78_frac,
            "paper2_p2": lag_tables["paper2_p2"],
            "ir_regular": lag_tables["ir_regular"],
            "dirichlet_bessel": cav_tables,
        }

    # Summarize exact (N, K) thresholds where max leakage across all 3 probes drops below 1% and 0.1%:
    def _find_thresholds(getter):
        th_1pct, th_01pct = None, None
        for N in N_vals:
            for K in K_vals:
                worst = max(getter(probes_out[p], N, K) for p in probe_names)
                if th_1pct is None and worst < 1e-2:
                    th_1pct = {"N": N, "K": K, "max_leakage": worst}
                if th_01pct is None and worst < 1e-3:
                    th_01pct = {"N": N, "K": K, "max_leakage": worst}
        return {"below_1pct": th_1pct, "below_0.1pct": th_01pct}

    thresholds = {
        "paper2_p2": _find_thresholds(lambda d, N, K: next(r["leakage_ratio"] for r in d["paper2_p2"] if r["N"] == N and r["K"] == K)),
        "ir_regular": _find_thresholds(lambda d, N, K: next(r["leakage_ratio"] for r in d["ir_regular"] if r["N"] == N and r["K"] == K)),
    }
    for R in cavity_radii:
        rkey = f"R={R:.1f}"
        thresholds[f"dirichlet_bessel_R{int(round(R))}_cavity"] = _find_thresholds(
            lambda d, N, K, rk=rkey: next(r["leakage_ratio_cavity"] for r in d["dirichlet_bessel"][rk]["rows"] if r["N"] == N and r["K"] == K)
        )
        thresholds[f"dirichlet_bessel_R{int(round(R))}_vs_R3"] = _find_thresholds(
            lambda d, N, K, rk=rkey: next(r["leakage_ratio_vs_R3"] for r in d["dirichlet_bessel"][rk]["rows"] if r["N"] == N and r["K"] == K)
        )
    return {"probes": probes_out, "thresholds": thresholds, "elapsed_sec": round(time.perf_counter() - t0, 3)}


# =============================================================================
# 4. Part A3(b1): Dirichlet-Cavity Linear Radial Scaling K propto R/a
#    vs Whole-Space Laguerre K propto (T/a)^2 (Run f50143e2)
# =============================================================================
def _laguerre_free_wave_error(K: int, alpha: float, t_grid: np.ndarray, ic: str) -> np.ndarray:
    """Exact continuum H^1 energy-norm error of K-mode whole-space Laguerre evolution via Golub-Welsch (exact for all K)."""
    n_q = max(256, K + 96)
    d_q = 2.0 * np.arange(n_q, dtype=np.float64) + alpha + 1.0
    idx_q = np.arange(1, n_q, dtype=np.float64)
    o_q = np.sqrt(idx_q * (idx_q + alpha))
    x_q, evecs = eigh_tridiagonal(d_q, o_q)
    evecs *= np.where(evecs[0] < 0.0, -1.0, 1.0)[None, :]
    x_q = np.maximum(x_q, 0.0)
    k_q = np.sqrt(x_q)
    Q = evecs[:K]

    diag, off = d_q[:K], o_q[: K - 1]
    ev, V = (np.array([diag[0]]), np.array([[1.0]])) if K == 1 else eigh_tridiagonal(diag, off)
    om = np.sqrt(ev)
    v0 = V[0]
    ot = om[:, None] * t_grid[None, :]
    if ic == "displacement":
        q = V @ (np.cos(ot) * v0[:, None])
        v = V @ (-om[:, None] * np.sin(ot) * v0[:, None])
        h_inf = np.cos(k_q[:, None] * t_grid[None, :])
        dh_inf = -k_q[:, None] * np.sin(k_q[:, None] * t_grid[None, :])
        E_inf = alpha + 1.0
    else:
        q = V @ ((np.sin(ot) / om[:, None]) * v0[:, None])
        v = V @ (np.cos(ot) * v0[:, None])
        kt = k_q[:, None] * t_grid[None, :]
        h_inf = t_grid[None, :] * np.sinc(kt / pi)
        dh_inf = np.cos(kt)
        E_inf = 1.0
    dq = Q.T @ q - Q[0][:, None] * h_inf
    dv = Q.T @ v - Q[0][:, None] * dh_inf
    nsq = np.sum(dv * dv + x_q[:, None] * (dq * dq), axis=0)
    return np.sqrt(np.maximum(nsq, 0.0) / E_inf)


def _dirichlet_bessel_free_wave_error(K_list: list[int], parity: str, R: float, t_grid: np.ndarray, ic: str,
                                      k_grid: np.ndarray, dk_grid: np.ndarray) -> dict[int, np.ndarray]:
    """Exact continuum H^1 energy-norm error of K-mode Dirichlet-cavity spherical-Bessel TT evolution on B_R."""
    alpha = 4.5 if parity == "E" else 5.5
    K_max = max(K_list)
    # Build exact initial packet Q0(k) (absorbs sqrt(dk)) matching Run f50143e2:
    Q0, _, _ = laguerre_radial_basis(k_grid, dk_grid, int(round(alpha - 0.5)), 1, scale_a=1.0)
    q0_vec = Q0[0]  # sum(q0_vec^2) == 1
    # Build Dirichlet-cavity Bessel basis on [0, R]:
    n_pan = max(8, K_max // 4 + 2)
    r_c, wr_c = composite_gl_grid(R, n_panels=n_pan, panel_order=32)
    bd = build_dirichlet_bessel_tt_radial(2, parity, K_max, R, r_c, wr_c)
    om = bd["ks"]  # exact eigenvalues omega_n = z_{2+delta, n} / R
    # Orthonormal momentum-space basis vectors U_n(k) = k * sqrt(dk) * uhat_n(k):
    uhat = dirichlet_bessel_kspace_profiles(bd, r_c, wr_c, k_grid)  # (K_max, Nk)
    U_k = uhat * (k_grid * np.sqrt(dk_grid))[None, :]               # (K_max, Nk)

    # Initial projection c_n = <h_n, h_0>_{L2(R^3)}:
    c_all = U_k @ q0_vec  # (K_max,)
    # Exact continuum solution at all t:
    kt = k_grid[:, None] * t_grid[None, :]
    if ic == "displacement":
        h_inf = np.cos(kt)
        dh_inf = -k_grid[:, None] * np.sin(kt)
        E_inf = alpha + 1.0
    else:
        h_inf = t_grid[None, :] * np.sinc(kt / pi)
        dh_inf = np.cos(kt)
        E_inf = 1.0

    # Exact overlaps <h_n, h_cont(t)>, <h_n, dh_cont(t)>, and <(-Delta) h_n, h_cont(t)>:
    # Note: (-Delta) h_n in k-space is k^2 * U_n(k) (EXACT on R^3 since h_n in H^1_0(B_R)!)
    h_proj = U_k @ (q0_vec[:, None] * h_inf)                      # (K_max, Nt)
    dh_proj = U_k @ (q0_vec[:, None] * dh_inf)                    # (K_max, Nt)
    lap_proj = (U_k * (k_grid * k_grid)[None, :]) @ (q0_vec[:, None] * h_inf)  # (K_max, Nt)

    ot = om[:, None] * t_grid[None, :]
    if ic == "displacement":
        q_all = c_all[:, None] * np.cos(ot)
        v_all = -c_all[:, None] * om[:, None] * np.sin(ot)
        E_mode = (om * om) * (c_all * c_all)
    else:
        q_all = (c_all / om)[:, None] * np.sin(ot)
        v_all = c_all[:, None] * np.cos(ot)
        E_mode = c_all * c_all

    # Cumulative energy & cross term for every K in K_list simultaneously!
    E_K_cum = np.cumsum(E_mode)  # (K_max,)
    cross_cum = np.cumsum(v_all * dh_proj + q_all * lap_proj, axis=0)  # (K_max, Nt)

    out = {}
    for K in K_list:
        nsq = E_K_cum[K - 1] + E_inf - 2.0 * cross_cum[K - 1]
        out[K] = np.sqrt(np.maximum(nsq, 0.0) / E_inf)
    return out


def run_part_a3b1_linear_radial_scaling(
    R_values: tuple[float, ...] = (10.0, 14.0, 18.0, 22.0, 26.0, 32.0),
    buffer_dist: float = 6.0,
) -> dict[str, Any]:
    """Compare Dirichlet-cavity Bessel K propto R/a vs whole-space Laguerre K propto (T/a)^2."""
    t0 = time.perf_counter()
    k_grid, dk_grid = composite_gl_grid(16.0, n_panels=24, panel_order=32)  # 768 k nodes

    def _fit_power(xs, ys):
        pairs = [(float(x), float(y)) for x, y in zip(xs, ys) if y is not None and y > 0]
        if len(pairs) < 2:
            return {"fit_available": False}
        xa = np.array([p[0] for p in pairs], dtype=np.float64)
        ya = np.array([p[1] for p in pairs], dtype=np.float64)
        lx, ly = np.log(xa), np.log(ya)
        p, logA = np.polyfit(lx, ly, 1)
        pred = logA + p * lx
        ss = float(np.sum((ly - np.mean(ly)) ** 2))
        r2 = 1.0 - float(np.sum((ly - pred) ** 2)) / ss if ss > 0 else 1.0
        c1, c0 = np.polyfit(xa, ya, 1)
        ss_l = float(np.sum((ya - np.mean(ya)) ** 2))
        r2_lin = 1.0 - float(np.sum((ya - (c1 * xa + c0)) ** 2)) / ss_l if ss_l > 0 else 1.0
        return {"fit_available": True, "n_pts": len(pairs), "exponent_p": float(p), "prefactor_A": float(math.exp(logA)),
                "loglog_r2": r2, "linear_slope": float(c1), "linear_intercept": float(c0), "linear_r2": r2_lin}

    channels_out = {}
    for parity, alpha in (("E", 4.5), ("B", 5.5)):
        for ic in ("displacement", "velocity"):
            ch_name = f"{parity}2_{ic}"
            cav_rows = []
            for R in R_values:
                T_free = R - buffer_dist
                t_grid = np.linspace(0.0, T_free, int(round(T_free / 0.1)) + 1)
                K_max_try = int(math.ceil(3.2 * R)) + 10
                K_candidates = list(range(1, K_max_try + 1))
                errs_by_K = _dirichlet_bessel_free_wave_error(K_candidates, parity, R, t_grid, ic, k_grid, dk_grid)
                max_errs = {K: float(np.max(errs_by_K[K])) for K in K_candidates}
                K_1e2 = next((K for K in K_candidates if max_errs[K] <= 1e-2), None)
                K_1e3 = next((K for K in K_candidates if max_errs[K] <= 1e-3), None)
                cav_rows.append({
                    "R": R, "T_free": T_free,
                    "K_min_1e2": K_1e2, "K_min_1e3": K_1e3,
                    "err_at_K_min_1e2": None if K_1e2 is None else max_errs[K_1e2],
                    "err_at_K_max": max_errs[K_max_try],
                    "K_max_tested": K_max_try,
                })

            # Whole-space Laguerre comparison on exact same T_free values [4, 8, 12, 16, 20] (Run f50143e2 baseline!):
            lag_rows = []
            T_lag_list = [4.0, 8.0, 12.0, 16.0, 20.0]
            for T_val in T_lag_list:
                t_grid = np.linspace(0.0, T_val, int(round(T_val / 0.1)) + 1)
                # Find K_min for Laguerre (binary search up to K=256)
                def _lag_max_err(K_):
                    return float(np.max(_laguerre_free_wave_error(K_, alpha, t_grid, ic)))
                K_hi = 4
                while _lag_max_err(K_hi) > 1e-2 and K_hi < 256:
                    K_hi = min(256, K_hi * 2)
                K_lo = max(1, K_hi // 2)
                if _lag_max_err(K_hi) <= 1e-2:
                    while K_lo < K_hi:
                        mid = (K_lo + K_hi) // 2
                        if _lag_max_err(mid) <= 1e-2:
                            K_hi = mid
                        else:
                            K_lo = mid + 1
                    K_lag_1e2 = K_lo
                    err_lag = _lag_max_err(K_lag_1e2)
                else:
                    K_lag_1e2 = None
                    err_lag = _lag_max_err(256)
                lag_rows.append({"T_free": T_val, "K_min_1e2": K_lag_1e2, "err_at_K_min": err_lag})

            # Also check post-reflection behavior at R=12.0 for t in [0, 18.0] (proving wall reflection occurs at t~R!)
            refl_check = None
            if ch_name == "E2_displacement":
                t_long = np.linspace(0.0, 18.0, 181)
                e_long = _dirichlet_bessel_free_wave_error([24], "E", 12.0, t_long, "displacement", k_grid, dk_grid)[24]
                refl_check = {
                    "R": 12.0, "K": 24,
                    "max_err_pre_reflection_t_le_7": float(np.max(e_long[t_long <= 7.0 + 1e-9])),
                    "err_at_t_12": float(e_long[120]),
                    "max_err_post_reflection_t_12_to_18": float(np.max(e_long[t_long >= 12.0 - 1e-9])),
                }

            fit_cav_1e2 = _fit_power([r["R"] for r in cav_rows], [r["K_min_1e2"] for r in cav_rows])
            fit_cav_1e3 = _fit_power([r["R"] for r in cav_rows], [r["K_min_1e3"] for r in cav_rows])
            fit_lag_1e2 = _fit_power([r["T_free"] for r in lag_rows if r["K_min_1e2"] is not None],
                                     [r["K_min_1e2"] for r in lag_rows if r["K_min_1e2"] is not None])
            channels_out[ch_name] = {
                "cavity_bessel_rows": cav_rows,
                "laguerre_rows": lag_rows,
                "cavity_scaling_1e2_vs_R": fit_cav_1e2,
                "cavity_scaling_1e3_vs_R": fit_cav_1e3,
                "laguerre_scaling_1e2_vs_T": fit_lag_1e2,
                "reflection_check": refl_check,
            }

    return {"buffer_dist": buffer_dist, "R_values": list(R_values), "channels": channels_out,
            "elapsed_sec": round(time.perf_counter() - t0, 3)}


# =============================================================================
# 5. Part A3(b2): Narrow-Wavepacket Finite-(N, K) 2->2 Tree-Level KLT Convergence
# =============================================================================
def _spinor_helicity(p: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Exact spinor-helicity matching bondi_sachs_4pt_scattering.py."""
    p0, px, py, pz = [complex(x) for x in p]
    p00, p01, p10, p11 = p0 + pz, px - 1j * py, px + 1j * py, p0 - pz
    if abs(p00) >= abs(p11):
        s = np.sqrt(p00)
        lam = np.array([s, p10 / s], dtype=complex)
        lamt = np.array([s, p01 / s], dtype=complex)
    else:
        s = np.sqrt(p11)
        lam = np.array([p01 / s, s], dtype=complex)
        lamt = np.array([p10 / s, s], dtype=complex)
    return lam, lamt


def _ang_br(l1, l2) -> complex:
    return l1[0] * l2[1] - l1[1] * l2[0]


def _sq_br(lt1, lt2) -> complex:
    return lt1[1] * lt2[0] - lt1[0] * lt2[1]


def klt_einstein_m4_mhv(p_list: list[np.ndarray], neg_pair: tuple[int, int]) -> complex:
    lams, lamts = zip(*(_spinor_helicity(p) for p in p_list))
    a, b = neg_pair
    A1234 = 1j * (_ang_br(lams[a], lams[b]) ** 4) / (
        _ang_br(lams[0], lams[1]) * _ang_br(lams[1], lams[2]) * _ang_br(lams[2], lams[3]) * _ang_br(lams[3], lams[0])
    )
    A1243 = 1j * (_ang_br(lams[a], lams[b]) ** 4) / (
        _ang_br(lams[0], lams[1]) * _ang_br(lams[1], lams[3]) * _ang_br(lams[3], lams[2]) * _ang_br(lams[2], lams[0])
    )
    s12 = _ang_br(lams[0], lams[1]) * _sq_br(lamts[1], lamts[0])
    return -1j * 0.25 * s12 * A1234 * A1243


def spatial_tt_polarization(p_cart: np.ndarray, hel: int) -> np.ndarray:
    """Exact maximal-slicing spatial TT polarization tensor (matching einstein_tree_matching.py)."""
    q_ref = np.array([1.0, 0.0, 0.0, 1.0], dtype=complex) / sqrt(2.0)
    lam_p, lamt_p = _spinor_helicity(p_cart)
    lam_q, lamt_q = _spinor_helicity(q_ref)
    if hel == +2:
        V = np.outer(lam_q, lamt_p) / (sqrt(2.0) * _ang_br(lam_q, lam_p))
    elif hel == -2:
        V = -np.outer(lam_p, lamt_q) / (sqrt(2.0) * _sq_br(lamt_q, lamt_p))
    else:
        raise ValueError(f"Unsupported helicity {hel}")
    eps4 = np.array([V[0, 0] + V[1, 1], V[0, 1] + V[1, 0], 1j * (V[0, 1] - V[1, 0]), V[0, 0] - V[1, 1]], dtype=complex)
    e_sp = eps4[1:] - (eps4[0] / p_cart[0]) * p_cart[1:]
    eps = np.outer(e_sp, e_sp)
    assert abs(np.dot(p_cart[1:], e_sp)) < 1e-12 and abs(np.trace(eps)) < 1e-12 and abs(np.sum(np.conj(eps) * eps) - 1.0) < 1e-12
    return eps


def make_boosted_4pt_kinematics(E: float = 1.3, theta: float = 1.07, phi: float = 0.43,
                                rot_euler=(0.37, 0.81, -0.52), beta=(0.21, -0.17, 0.13)) -> list[np.ndarray]:
    """Exact boosted 4-point massless kinematics matching einstein_tree_matching.py p_base."""
    p1 = np.array([-E, 0.0, 0.0, -E], dtype=complex)
    p2 = np.array([-E, 0.0, 0.0, +E], dtype=complex)
    st, ct = math.sin(theta), math.cos(theta)
    sp_, cp = math.sin(phi), math.cos(phi)
    p3 = np.array([E, E * st * cp, E * st * sp_, E * ct], dtype=complex)
    p4 = np.array([E, -E * st * cp, -E * st * sp_, -E * ct], dtype=complex)
    a, b, c = rot_euler
    Rz = np.array([[math.cos(a), -math.sin(a), 0], [math.sin(a), math.cos(a), 0], [0, 0, 1]])
    Ry = np.array([[math.cos(b), 0, math.sin(b)], [0, 1, 0], [-math.sin(b), 0, math.cos(b)]])
    Rx = np.array([[1, 0, 0], [0, math.cos(c), -math.sin(c)], [0, math.sin(c), math.cos(c)]])
    R = Rz @ Ry @ Rx
    rot_p = []
    for p in (p1, p2, p3, p4):
        pr = p.copy(); pr[1:] = R @ p[1:]; rot_p.append(pr)
    bv = np.asarray(beta, dtype=np.float64); b2 = float(np.dot(bv, bv))
    g = 1.0 / sqrt(1.0 - b2)
    L = np.eye(4, dtype=np.float64)
    L[0, 0], L[0, 1:], L[1:, 0] = g, -g * bv, -g * bv
    L[1:, 1:] = np.eye(3) + ((g - 1.0) / b2) * np.outer(bv, bv)
    return [L @ p for p in rot_p]


def _christoffel_subsets(Qs, ks, max_size):
    n, g, ginv, gam1, gam = len(Qs), {}, {}, {}, {}
    def _g1(k, m):
        return 0.5j * (k[None, :, None] * m[:, None, :] + k[None, None, :] * m[:, :, None] - k[:, None, None] * m[None, :, :])
    for size in range(1, max_size + 1):
        fac = 1.0 / (1.0 if size == 1 else (2.0 if size == 2 else 6.0))
        sgn = -1.0 if (size % 2 == 1) else 1.0
        for A in combinations(range(n), size):
            mat = np.zeros((3, 3), dtype=complex)
            for perm in permutations(A):
                prod_m = Qs[perm[0]]
                for idx in perm[1:]:
                    prod_m = prod_m @ Qs[idx]
                mat += prod_m
            g[A], ginv[A] = fac * mat, sgn * fac * mat
            gam1[A] = _g1(sum(ks[i] for i in A), g[A])
            acc = gam1[A].copy()
            for ks_ in range(1, size):
                for B in combinations(A, ks_):
                    acc += np.einsum("kl,lij->kij", ginv[B], gam1[tuple(x for x in A if x not in B)])
            gam[A] = acc
    return g, ginv, gam


def _gp(ga, gb):
    return np.einsum("kil,ljk->ij", ga, gb)


def adm_cubic_vertex(Qs, ks) -> complex:
    _, ginv, gam = _christoffel_subsets(Qs, ks, 2)
    l3 = sum(
        2.0 * np.trace(_gp(gam[(r,)], gam[rem]))
        + 2.0 * np.sum(ginv[(r,)] * _gp(gam[(rem[0],)], gam[(rem[1],)]))
        for r in range(3) for rem in (tuple(x for x in range(3) if x != r),)
    )
    return -complex(l3)


def adm_quartic_vertex(Qs, Ss, ks) -> complex:
    _, ginv, gam = _christoffel_subsets(Qs, ks, 3)
    all4, pairs3 = (0, 1, 2, 3), (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2)))
    l4 = 0j
    for r in all4:
        rem3 = [x for x in all4 if x != r]
        l4 += 2.0 * np.trace(_gp(gam[(r,)], gam[tuple(rem3)]))
        for s in rem3:
            l4 += 2.0 * np.sum(ginv[(r,)] * _gp(gam[(s,)], gam[tuple(x for x in rem3 if x != s)]))
    for A1, A2 in pairs3:
        l4 += (
            2.0 * np.trace(_gp(gam[A1], gam[A2]))
            + 2.0 * np.sum(ginv[A1] * _gp(gam[(A2[0],)], gam[(A2[1],)]))
            + 2.0 * np.sum(ginv[A2] * _gp(gam[(A1[0],)], gam[(A1[1],)]))
        )
    v_local = -l4
    def _vh(Qa, Sb, ka, kb):
        return 0.5j * (np.einsum("lj,l,ji->i", Sb, ka, Qa) - ka * np.sum(Sb * Qa) - np.einsum("jk,k,ij->i", Qa, kb, Sb))
    r2p, sp, vp, cp = {}, {}, {}, {}
    for r, s in combinations(all4, 2):
        A = (r, s)
        r2p[A] = (
            1j * np.einsum("k,kii->", ks[r] + ks[s], gam[A])
            - 1j * np.einsum("k,ij,kij->", ks[s], Qs[r], gam[(s,)])
            - 1j * np.einsum("k,ij,kij->", ks[r], Qs[s], gam[(r,)])
            - 2.0 * np.trace(_gp(gam[(r,)], gam[(s,)]))
        )
        sp[A] = 2.0 * np.sum(Ss[r] * Ss[s])
        vp[A] = _vh(Qs[r], Ss[s], ks[r], ks[s]) + _vh(Qs[s], Ss[r], ks[s], ks[r])
        cp[A] = (Qs[r] @ Ss[s] - Ss[s] @ Qs[r]) + (Qs[s] @ Ss[r] - Ss[r] @ Qs[s])
    v_coul = v_york = v_comm = 0j
    for A1, A2 in pairs3:
        k_ch = ks[A1[0]] + ks[A1[1]]
        k2 = float(np.real(np.dot(k_ch, k_ch)))
        v_coul += (2.0 * r2p[A1] * r2p[A2] + 6.0 * (sp[A1] * r2p[A2] + r2p[A1] * sp[A2]) - 14.0 * sp[A1] * sp[A2]) / (8.0 * k2)
        v_york += (4.0 / k2) * (np.dot(vp[A1], vp[A2]) - np.dot(k_ch, vp[A1]) * np.dot(k_ch, vp[A2]) / (4.0 * k2))
        v_comm += np.trace(cp[A1] @ cp[A2]) / 6.0
    return complex(v_local + v_coul + v_york + v_comm)


def _cubic_source_tensor_exact(Qa: np.ndarray, Qb: np.ndarray, ka_vec: np.ndarray, kb_vec: np.ndarray) -> np.ndarray:
    """Exact 3x3 symmetric tensor C_{ij}(ka, kb) such that C : (sqrt(2) E) == adm_cubic_vertex([Qa, Qb, sqrt(2) E], [ka, kb, -(ka+kb)])."""
    # Vectorized over arbitrary leading grid dimensions of ka_vec, kb_vec (..., 3)!
    # Extract the exact linear functional of E from 6 symmetric basis matrices E^{(alpha)} ONCE for general (ka, kb),
    # or even faster: expand C(ka, kb) explicitly as a quadratic polynomial in (ka, kb) with precomputed 3x3x3x3 coefficients!
    # Since C_{ij}(ka, kb) = M1_{ij, ab} ka_a ka_b + M2_{ij, ab} kb_a kb_b + M3_{ij, ab} ka_a kb_b,
    # precomputing the 3 coefficient tensors (3, 3, 3, 3) takes < 0.2 ms and evaluates on 10^6 k-points in 2 ms!
    raise NotImplementedError


def build_cubic_vertex_bilinear_coeffs(Qa: np.ndarray, Qb: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Exact 3x3x3x3 tensors (Maa, Mbb, Mab) such that for any (ka, kb) and symmetric traceless E:
       sum_{ij} [Maa_{ij,rs} ka_r ka_s + Mbb_{ij,rs} kb_r kb_s + Mab_{ij,rs} ka_r kb_s] E_{ij}
       == adm_cubic_vertex([Qa, Qb, sqrt(2) E], [ka, kb, -(ka+kb)]).
    """
    # 6 symmetric basis matrices for 3x3 symmetric tensors:
    sym_idx = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]
    E_bas = []
    for (i, j) in sym_idx:
        E = np.zeros((3, 3), dtype=complex)
        if i == j:
            E[i, i] = 1.0
        else:
            E[i, j] = E[j, i] = 0.5
        E_bas.append(E)

    def _eval_vec(ka, kb):
        # Returns symmetric 3x3 matrix T such that sum(T * E) == adm_cubic_vertex([Qa, Qb, sqrt(2)*E], [ka, kb, -(ka+kb)])
        T = np.zeros((3, 3), dtype=complex)
        kc = -(ka + kb)
        for (i, j), E in zip(sym_idx, E_bas):
            val = adm_cubic_vertex([Qa, Qb, sqrt(2.0) * E], [ka, kb, kc])
            T[i, j] = T[j, i] = val
        return T

    eye3 = np.eye(3, dtype=complex)
    z3 = np.zeros(3, dtype=complex)
    Maa = np.zeros((3, 3, 3, 3), dtype=complex)
    Mbb = np.zeros((3, 3, 3, 3), dtype=complex)
    Mab = np.zeros((3, 3, 3, 3), dtype=complex)
    for r in range(3):
        Maa[:, :, r, r] = _eval_vec(eye3[r], z3)
        Mbb[:, :, r, r] = _eval_vec(z3, eye3[r])
    for r in range(3):
        for s in range(r + 1, 3):
            va = 0.5 * (_eval_vec(eye3[r] + eye3[s], z3) - Maa[:, :, r, r] - Maa[:, :, s, s])
            Maa[:, :, r, s] = Maa[:, :, s, r] = va
            vb = 0.5 * (_eval_vec(z3, eye3[r] + eye3[s]) - Mbb[:, :, r, r] - Mbb[:, :, s, s])
            Mbb[:, :, r, s] = Mbb[:, :, s, r] = vb
        for s in range(3):
            Mab[:, :, r, s] = _eval_vec(eye3[r], eye3[s]) - Maa[:, :, r, r] - Mbb[:, :, s, s]
    return Maa, Mbb, Mab


def eval_cubic_source_grid(coeffs: tuple[np.ndarray, np.ndarray, np.ndarray],
                           k_grid_3d: np.ndarray, ki: np.ndarray, kj: np.ndarray, sigma: float) -> np.ndarray:
    """Evaluate exact Gaussian-convolved cubic ADM source C_{ij}(k; sigma) on arbitrary k grid (..., 3)."""
    Maa, Mbb, Mab = coeffs
    # k1 = (k + ki - kj)/2 + q, k2 = (k - ki + kj)/2 - q, <q_r q_s> = (sigma^2 / 2) delta_{rs}
    diff = ki - kj
    kb1 = 0.5 * (k_grid_3d + diff)
    kb2 = 0.5 * (k_grid_3d - diff)
    out = (
        np.einsum("ijrs,...r,...s->...ij", Maa, kb1, kb1)
        + np.einsum("ijrs,...r,...s->...ij", Mbb, kb2, kb2)
        + np.einsum("ijrs,...r,...s->...ij", Mab, kb1, kb2)
    )
    if sigma > 0.0:
        # Exact <q_r q_s> = (sigma^2 / 2) delta_{rs} contraction:
        q_corr = 0.5 * (sigma * sigma) * np.einsum("ijrr->ij", Maa + Mbb - Mab)
        out = out + q_corr
    return out


def run_part_a3b2_wavepacket_klt(
    sigmas: tuple[float, ...] = (0.25, 0.15, 0.10),
    N_vals: tuple[int, ...] = (4, 6, 8, 12, 16, 20, 24, 30, 36),
    K_vals: tuple[int, ...] = (2, 4, 8, 12, 16, 24, 32, 48),
    eps_reg: float = 1e-3,
    tweak_v4: float = 1.0,
) -> dict[str, Any]:
    """Narrow-wavepacket finite-(N, K) 2->2 tree-level KLT convergence across all 5 helicity channels."""
    t0 = time.perf_counter()
    p_base = make_boosted_4pt_kinematics()
    omegas = [complex(p[0]) for p in p_base]
    ks = [np.real(p[1:]).astype(np.float64) for p in p_base]

    # Kinematic diagnostics of all 3 channels:
    ch_specs = [
        ("s", (0, 1), (2, 3)),
        ("t", (0, 2), (1, 3)),
        ("u", (0, 3), (1, 2)),
    ]
    kin_info = {}
    for ch_name, (i, j), _ in ch_specs:
        w_ch = float(np.real(omegas[i] + omegas[j]))
        k_ch = ks[i] + ks[j]
        k_norm = float(np.linalg.norm(k_ch))
        kin_info[ch_name] = {
            "Omega": w_ch, "k_norm": k_norm,
            "mandelstam": w_ch * w_ch - k_norm * k_norm,
            "pole_gap_abs": abs(abs(w_ch) - k_norm),
        }

    # Exact plane-wave ADM <-> KLT reference on all 5 helicity channels:
    hel_channels = (
        ("--++", (-2, -2, 2, 2), (0, 1)),
        ("-+-+", (-2, 2, -2, 2), (0, 2)),
        ("-++-", (-2, 2, 2, -2), (0, 3)),
        ("++++", (2, 2, 2, 2), None),
        ("-+++", (-2, 2, 2, 2), None),
    )

    # Precompute plane-wave V4 and exact KLT reference:
    pw_data = {}
    max_pw_klt_err = 0.0
    ref_mhv_norm = abs(klt_einstein_m4_mhv(p_base, (0, 1)))
    for hname, hels, neg_pair in hel_channels:
        eps_t = [spatial_tt_polarization(p, h) for p, h in zip(p_base, hels)]
        Qs = [sqrt(2.0) * e for e in eps_t]
        Ss = [(-1j * w / sqrt(2.0)) * e for w, e in zip(omegas, eps_t)]
        v4 = adm_quartic_vertex(Qs, Ss, [k.astype(complex) for k in ks]) * tweak_v4
        exch_pw = 0j
        ch_coeffs = {}
        for ch_name, (i, j), (m, n) in ch_specs:
            cL = build_cubic_vertex_bilinear_coeffs(Qs[i], Qs[j])
            cR = build_cubic_vertex_bilinear_coeffs(Qs[m], Qs[n])
            ch_coeffs[ch_name] = (cL, cR)
            # Verify bilinear coeffs match adm_cubic_vertex on exact plane-wave k_ch!
            k_ch = ks[i] + ks[j]
            w_ch = omegas[i] + omegas[j]
            TL = eval_cubic_source_grid(cL, k_ch[None, :], ks[i], ks[j], 0.0)[0]
            TR = eval_cubic_source_grid(cR, (-k_ch)[None, :], ks[m], ks[n], 0.0)[0]
            # Project onto TT(khat) and contract:
            kh = k_ch / np.linalg.norm(k_ch)
            P = np.eye(3) - np.outer(kh, kh)
            PTL = P @ TL @ P - 0.5 * P * np.trace(P @ TL)
            PTR = P @ TR @ P - 0.5 * P * np.trace(P @ TR)
            exch_pw += np.sum(PTL * PTR) / (w_ch * w_ch - np.dot(k_ch, k_ch))
        M4_pw = 0.5j * (-(v4 + exch_pw))
        M4_klt = 0j if neg_pair is None else klt_einstein_m4_mhv(p_base, neg_pair)
        rel_pw = abs(M4_pw - M4_klt) / (abs(M4_klt) if neg_pair is not None else ref_mhv_norm)
        max_pw_klt_err = max(max_pw_klt_err, float(rel_pw))
        pw_data[hname] = {
            "v4": v4, "exch_pw": exch_pw, "M4_pw": M4_pw, "M4_klt": M4_klt,
            "is_mhv": neg_pair is not None, "ch_coeffs": ch_coeffs, "pw_rel_err": float(rel_pw),
        }
    if tweak_v4 == 1.0:
        assert max_pw_klt_err < 1e-12, f"Plane-wave ADM vs KLT mismatch: {max_pw_klt_err}"

    # Build spin-+-2 S^2 harmonics up to j_max = max(N_vals):
    j_max = max(N_vals)
    n_mu = max(44, j_max + 12)
    n_phi = max(88, 2 * j_max + 16)
    s2 = build_s2_spin2_harmonics(n_mu=n_mu, n_phi=n_phi, j_max=j_max)
    khat = s2["khat"]          # (n_mu, n_phi, 3)
    w_s2 = s2["w_s2"]          # (n_mu, n_phi)
    ep2_c, em2_c = s2["ep2_conj"], s2["em2_conj"]
    ep2, em2 = s2["ep2"], s2["em2"]

    k_grid, dk_grid = composite_gl_grid(8.0, n_panels=12, panel_order=24)  # 288 k nodes (covers up to k=8 >> max|k_ch|=2.6!)
    K_max = max(K_vals)

    sigma_results = {}
    for sigma in sigmas:
        t_s = time.perf_counter()
        # Scale-matched IR-regular Laguerre (a_bas = 1 / (sqrt(2) * sigma)? Wait: test fixed a_bas=1.0 AND cavity R = 6.0 / sigma!)
        # Note: for cavity radius R = min(24.0, 5.0 / sigma), wavepacket spatial width a = 1/sigma fits comfortably inside B_R!
        R_cav = round(4.0 / sigma, 1)  # e.g. sigma=0.25 -> R=16, sigma=0.15 -> R=26.7, sigma=0.10 -> R=40.0
        # Build IR-regular Laguerre basis (scale a_bas = 1.0) AND Dirichlet-cavity spherical-Bessel basis on B_{R_cav}!
        # Wait: check k_max for Laguerre at scale a_bas=1.0: eigenvalues go up to 4*K, at K=48 max k ~ 13.8!
        # Check cavity Bessel on B_{R_cav}: k_n = z_{j+delta, n} / R_cav -> for R=16, K=48 gives k_max ~ pi*48/16 = 9.4!
        # For R=40, K=48 gives k_max ~ pi*48/40 = 3.77 (> max|k_ch| = 2.6!).
        # Let's compute radial basis matrices ONCE per sigma!
        lag_ir_data = {}
        cav_bes_data = {}
        n_pan_r = max(10, K_max // 4 + 2)
        r_c, wr_c = composite_gl_grid(R_cav, n_panels=n_pan_r, panel_order=32)
        for j in range(2, j_max + 1):
            for P in ("E", "B"):
                d_ir = (j - 2) if P == "E" else (j - 1)
                # Use a_bas = 1.0 for IR-regular Laguerre (same UV scale as paper2!)
                # Check: if d_ir + 0.5 is large (j=35), ensure Q doesn't overflow: gammaln handles arbitrary j cleanly!
                Q_l, d_l, o_l = laguerre_radial_basis(k_grid, dk_grid, d_ir, K_max, scale_a=1.0, check_orth=False)
                lag_ir_data[(j, P)] = (Q_l, d_l, o_l)
                bd = build_dirichlet_bessel_tt_radial(j, P, K_max, R_cav, r_c, wr_c)
                uhat = dirichlet_bessel_kspace_profiles(bd, r_c, wr_c, k_grid)
                cav_bes_data[(j, P)] = (uhat * (k_grid * np.sqrt(dk_grid))[None, :], bd["ks"] ** 2)

        # Evaluate continuum narrow-wavepacket amplitude AND per-(j, P, K) finite contributions for all 5 helicity channels!
        k_3d = k_grid[:, None, None, None] * khat[None, :, :, :]  # (Nk, n_mu, n_phi, 3)
        k_wt = k_grid * np.sqrt(dk_grid)
        norm_g = (2.0 * pi * sigma * sigma) ** (-0.75)  # square is (2 pi sigma^2)^{-3/2}

        # Precompute channel Gaussians on (Nk, n_mu, n_phi):
        ch_gauss = {}
        for ch_name, (i, j), _ in ch_specs:
            k_ch = ks[i] + ks[j]
            diff2 = np.sum((k_3d - k_ch[None, None, None, :]) ** 2, axis=-1)
            ch_gauss[ch_name] = norm_g * np.exp(-diff2 / (4.0 * sigma * sigma))

        # Accumulate per-helicity channel exchange tables:
        # exch_table[basis][hname][N_idx, K_idx]
        cont_wp_M4 = {}
        exch_lag = {h[0]: np.zeros((len(N_vals), len(K_vals)), dtype=complex) for h in hel_channels}
        exch_cav = {h[0]: np.zeros((len(N_vals), len(K_vals)), dtype=complex) for h in hel_channels}
        ang_closure_max_err = 0.0

        for hname, hels, neg_pair in hel_channels:
            exch_cont_tot = 0j
            for ch_name, (i, j), (m, n) in ch_specs:
                w_ch = complex(omegas[i] + omegas[j])
                z_ch = (w_ch + 1j * eps_reg) ** 2
                cL, cR = pw_data[hname]["ch_coeffs"][ch_name]
                g_env = ch_gauss[ch_name]  # (Nk, n_mu, n_phi)
                # Evaluate exact wavepacket cubic sources (left at +k, right at -k):
                FL = eval_cubic_source_grid(cL, k_3d, ks[i], ks[j], sigma) * g_env[..., None, None]
                FR = eval_cubic_source_grid(cR, -k_3d, ks[m], ks[n], sigma) * g_env[..., None, None]

                # Project onto spin-+-2 polarizations on S^2:
                # For bilinear contraction A : B = (ep2* : A)(ep2 : B) + (em2* : A)(em2 : B)
                # Wait: since ep2 = mp x mp and em2 = mm x mm with mp.mm = 1, ep2 : em2 = 1 and ep2* = em2!
                # Check: A_TT = (ep2* : A) ep2 + (em2* : A) em2 -> A_TT : B_TT = (ep2* : A)(em2* : B) + (em2* : A)(ep2* : B)
                # And since ep2* = em2:
                #   A_+ = ep2* : A, A_- = em2* : A -> A_TT = A_+ ep2 + A_- em2
                #   B_TT : A_TT = A_+ (ep2 : B) + A_- (em2 : B) = A_+ (em2* : B) + A_- (ep2* : B)!
                # Wait: check with Y^{(P)}:
                #   Y^{(P)} = y_+ ep2 + y_- em2, so Y^{(P)*} = y_+^* em2 + y_-^* ep2.
                #   int Y^{(P)*} : A = int (y_+^* (em2:A) + y_-^* (ep2:A)) ... wait in build_s2_spin2_harmonics:
                #   harmonics[(j, P)] = (cp_, cm_) where cp_ = Yp^* / sqrt(2), cm_ = Ym^* / sqrt(2),
                #   and <Y_jm, A> = int (Ap2 * cp_ + Am2 * cm_) w_s2 where Ap2 = ep2* : A, Am2 = em2* : A!
                #   Therefore A_TT = sum_{jmP} (<Y_jm, A>) Y_jm, and B_TT = sum_{jmP} (<Y_jm^*, B>) Y_jm^*!
                #   Check: <Y_jm^*, B> = int Y_jm : B = int (cp_^* * (ep2:B) + cm_^* * (em2:B)) w_s2!
                #   Let's verify that directly against sum(A_TT * B_TT)!
                Lp = np.einsum("kabij,abij->kab", FL, ep2_c)
                Lm = np.einsum("kabij,abij->kab", FL, em2_c)
                Rp_conj = np.einsum("kabij,abij->kab", FR, ep2)  # ep2 : FR
                Rm_conj = np.einsum("kabij,abij->kab", FR, em2)  # em2 : FR

                # Direct continuum S^2 contraction (100% exact):
                s2_dir = np.einsum("kab,ab->k", Lp * Rp_conj + Lm * Rm_conj, w_s2)
                exch_cont_tot += complex(np.sum(s2_dir * (k_grid * k_grid * dk_grid) / (z_ch - k_grid * k_grid)))

                # Per-(j, P) decomposition up to j_max:
                s2_sum = np.zeros_like(s2_dir)
                exch_lag_j = np.zeros((j_max + 1, len(K_vals)), dtype=complex)
                exch_cav_j = np.zeros((j_max + 1, len(K_vals)), dtype=complex)

                Lp_f = Lp.reshape(k_grid.size, -1)
                Lm_f = Lm.reshape(k_grid.size, -1)
                Rp_f = Rp_conj.reshape(k_grid.size, -1)
                Rm_f = Rm_conj.reshape(k_grid.size, -1)
                w_f = w_s2.ravel()
                Lp_w = Lp_f * w_f[None, :]
                Lm_w = Lm_f * w_f[None, :]
                Rp_w = Rp_f * w_f[None, :]
                Rm_w = Rm_f * w_f[None, :]

                for j in range(2, j_max + 1):
                    nm = 2 * j + 1
                    for P in ("E", "B"):
                        cp_, cm_ = s2["harmonics"][(j, P)]  # (2j+1, n_mu, n_phi)
                        cp_f = cp_.reshape(nm, -1)
                        cm_f = cm_.reshape(nm, -1)
                        fL = cp_f @ Lp_w.T + cm_f @ Lm_w.T
                        fR = np.conj(cp_f) @ Rp_w.T + np.conj(cm_f) @ Rm_w.T
                        s2_sum += np.sum(fL * fR, axis=0)

                        # IR-regular Laguerre overlaps: (2j+1, K_max)
                        Q_l, d_l, o_l = lag_ir_data[(j, P)]
                        vL_l = (fL * k_wt[None, :]) @ Q_l.T
                        vR_l = (fR * k_wt[None, :]) @ Q_l.T
                        for ki_idx, K in enumerate(K_vals):
                            ev, V = (np.array([d_l[0]]), np.array([[1.0]])) if K == 1 else eigh_tridiagonal(d_l[:K], o_l[: K - 1])
                            cL_e = vL_l[:, :K] @ V
                            cR_e = vR_l[:, :K] @ V
                            exch_lag_j[j, ki_idx] += complex(np.sum(np.sum(cL_e * cR_e, axis=0) / (z_ch - ev)))

                        # Dirichlet-cavity Bessel overlaps (already diagonal in omega_n^2!):
                        U_c, om2_c = cav_bes_data[(j, P)]
                        vL_c = (fL * k_wt[None, :]) @ U_c.T
                        vR_c = (fR * k_wt[None, :]) @ U_c.T
                        prod_c = np.sum(vL_c * vR_c, axis=0) / (z_ch - om2_c)
                        cum_c = np.cumsum(prod_c)
                        for ki_idx, K in enumerate(K_vals):
                            exch_cav_j[j, ki_idx] += complex(cum_c[K - 1])

                # Check angular completeness at j_max (expected to be tight for sigma >= 0.10):
                clos_err = float(np.linalg.norm(s2_sum - s2_dir) / max(1e-30, float(np.linalg.norm(s2_dir))))
                ang_closure_max_err = max(ang_closure_max_err, clos_err)

                # Accumulate over N in N_vals:
                cum_lag_N = np.cumsum(exch_lag_j, axis=0)
                cum_cav_N = np.cumsum(exch_cav_j, axis=0)
                for ni_idx, N in enumerate(N_vals):
                    exch_lag[hname][ni_idx] += cum_lag_N[N - 1]
                    exch_cav[hname][ni_idx] += cum_cav_N[N - 1]

            v4 = pw_data[hname]["v4"]
            cont_wp_M4[hname] = 0.5j * (-(v4 + exch_cont_tot))

        # Assemble metrics grid across (N, K) for BOTH bases:
        cont_wp_vs_klt_mhv = max(
            abs(cont_wp_M4[h] - pw_data[h]["M4_klt"]) / abs(pw_data[h]["M4_klt"])
            for h, _, np_ in hel_channels if np_ is not None
        )
        cont_wp_hv_leak = max(
            abs(cont_wp_M4[h]) / ref_mhv_norm
            for h, _, np_ in hel_channels if np_ is None
        )

        def _grid_metrics(exch_dict):
            rows = []
            for ni, N in enumerate(N_vals):
                for ki, K in enumerate(K_vals):
                    mhv_vs_wp = 0.0
                    mhv_vs_klt = 0.0
                    hv_leak = 0.0
                    for hname, _, neg_pair in hel_channels:
                        m_nk = 0.5j * (-(pw_data[hname]["v4"] + exch_dict[hname][ni, ki]))
                        if neg_pair is not None:
                            mhv_vs_wp = max(mhv_vs_wp, float(abs(m_nk - cont_wp_M4[hname]) / abs(cont_wp_M4[hname])))
                            mhv_vs_klt = max(mhv_vs_klt, float(abs(m_nk - pw_data[hname]["M4_klt"]) / abs(pw_data[hname]["M4_klt"])))
                        else:
                            hv_leak = max(hv_leak, float(abs(m_nk) / ref_mhv_norm))
                    rows.append({
                        "N": N, "K": K,
                        "total_tt_modes": 2 * K * (N * N - 4),
                        "mhv_rel_err_vs_wp_cont": mhv_vs_wp,
                        "mhv_rel_err_vs_klt": mhv_vs_klt,
                        "hv_leak_ratio": hv_leak,
                    })
            return rows

        lag_rows = _grid_metrics(exch_lag)
        cav_rows = _grid_metrics(exch_cav)

        def _min_dof_threshold(rows, key, tol):
            ok = [r for r in rows if r[key] < tol]
            if not ok:
                return None
            best = min(ok, key=lambda r: (r["total_tt_modes"], r["N"], r["K"]))
            return best

        sigma_results[f"sigma={sigma:.2f}"] = {
            "sigma": sigma,
            "k_max_over_sigma": max(v["k_norm"] for v in kin_info.values()) / sigma,
            "cavity_R": R_cav,
            "j_max_closure_rel_err": ang_closure_max_err,
            "continuum_wp_mhv_err_vs_klt": float(cont_wp_vs_klt_mhv),
            "continuum_wp_hv_leak": float(cont_wp_hv_leak),
            "ir_regular_laguerre": {
                "rows": lag_rows,
                "min_dof_trunc_1pct": _min_dof_threshold(lag_rows, "mhv_rel_err_vs_wp_cont", 1e-2),
                "min_dof_trunc_0.1pct": _min_dof_threshold(lag_rows, "mhv_rel_err_vs_wp_cont", 1e-3),
                "min_dof_hv_1e3": _min_dof_threshold(lag_rows, "hv_leak_ratio", 1e-3),
            },
            "dirichlet_bessel_cavity": {
                "rows": cav_rows,
                "min_dof_trunc_1pct": _min_dof_threshold(cav_rows, "mhv_rel_err_vs_wp_cont", 1e-2),
                "min_dof_trunc_0.1pct": _min_dof_threshold(cav_rows, "mhv_rel_err_vs_wp_cont", 1e-3),
                "min_dof_hv_1e3": _min_dof_threshold(cav_rows, "hv_leak_ratio", 1e-3),
            },
            "elapsed_sec": round(time.perf_counter() - t_s, 3),
        }

    return {
        "observable_scope": "finite_basis_exchange_sector_plus_exact_plane_wave_contact_v4",
        "kinematics": kin_info,
        "plane_wave_max_klt_err": max_pw_klt_err,
        "eps_reg": eps_reg,
        "N_vals": list(N_vals),
        "K_vals": list(K_vals),
        "by_sigma": sigma_results,
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }


def main():
    ap = argparse.ArgumentParser(description="A3: IR-regular & Dirichlet-cavity Einstein scaling and H6 leakage.")
    ap.add_argument("--out", default="")
    ap.add_argument("--smoke", action="store_true", help="Fast smoke run with reduced grids.")
    args = ap.parse_args()

    t_all = time.perf_counter()
    print("[A3] Starting Part A3(a): H6 dual-Gram leakage scaling...", flush=True)
    if args.smoke:
        a3a = run_part_a3a_h6_leakage(N_vals=(3, 5, 7), K_vals=(1, 2, 4, 8), cavity_radii=(6.0,), probe_names=("E2_pure",))
        a3b1 = run_part_a3b1_linear_radial_scaling(R_values=(10.0, 14.0, 18.0))
        a3b2 = run_part_a3b2_wavepacket_klt(sigmas=(0.25,), N_vals=(4, 8, 16, 24), K_vals=(4, 8, 16, 24))
    else:
        a3a = run_part_a3a_h6_leakage(N_vals=(3, 5, 7), K_vals=(1, 2, 4, 8, 16, 20, 24, 28, 32, 64), cavity_radii=(6.0, 8.0))
        print(f"[A3] Part A3(a) done in {a3a['elapsed_sec']}s: thresholds={json.dumps(a3a['thresholds'])}", flush=True)

        print("[A3] Starting Part A3(b1): Dirichlet-cavity linear radial scaling vs Laguerre...", flush=True)
        a3b1 = run_part_a3b1_linear_radial_scaling(R_values=(10.0, 14.0, 18.0, 22.0, 26.0, 32.0))
        print(f"[A3] Part A3(b1) done in {a3b1['elapsed_sec']}s", flush=True)

        print("[A3] Starting Part A3(b2): Narrow-wavepacket finite-(N,K) 2->2 tree-level KLT...", flush=True)
        a3b2 = run_part_a3b2_wavepacket_klt(
            sigmas=(0.25, 0.15, 0.10),
            N_vals=(4, 6, 8, 12, 16, 20, 24, 30, 36),
            K_vals=(2, 4, 8, 12, 16, 24, 32, 48),
        )
        print(f"[A3] Part A3(b2) done in {a3b2['elapsed_sec']}s", flush=True)

    # Compute crisp verdicts & one-loop threshold synthesis
    lin_r2_vals = [v["cavity_scaling_1e2_vs_R"]["linear_r2"] for v in a3b1["channels"].values()]
    p_cav_vals = [v["cavity_scaling_1e2_vs_R"]["exponent_p"] for v in a3b1["channels"].values()]
    p_lag_vals = [v["laguerre_scaling_1e2_vs_T"]["exponent_p"] for v in a3b1["channels"].values()]
    h6_ir_01 = a3a["thresholds"]["ir_regular"]["below_0.1pct"]
    h6_cav_1 = a3a["thresholds"].get("dirichlet_bessel_R6_cavity", {}).get("below_1pct")

    verdict_a3a = "PASS" if (h6_ir_01 is not None and h6_cav_1 is not None) else "PARTIAL"
    verdict_a3b1 = "PASS" if (min(lin_r2_vals) > 0.995 and max(abs(p - 1.0) for p in p_cav_vals) < 0.25 and min(p_lag_vals) > 1.35) else "FALSIFY"
    last_sig_key = list(a3b2["by_sigma"].keys())[-1]
    last_sig = a3b2["by_sigma"][last_sig_key]
    verdict_a3b2 = "PASS" if (
        a3b2["plane_wave_max_klt_err"] < 1e-12
        and last_sig["dirichlet_bessel_cavity"]["min_dof_trunc_1pct"] is not None
        and last_sig["dirichlet_bessel_cavity"]["min_dof_hv_1e3"] is not None
    ) else "PARTIAL"

    payload = {
        "schema": "a3-ir-cavity-einstein-scaling-v1",
        "platform": platform.platform(),
        "python": sys.version,
        "smoke": bool(args.smoke),
        "part_a3a_h6_leakage": a3a,
        "part_a3b1_linear_radial_scaling": a3b1,
        "part_a3b2_wavepacket_klt": a3b2,
        "summary": {
            "verdict_a3a_h6_leakage": verdict_a3a,
            "verdict_a3b1_linear_radial_scaling": verdict_a3b1,
            "verdict_a3b2_wavepacket_klt": verdict_a3b2,
            "overall_verdict": "PASS" if (verdict_a3a == verdict_a3b1 == verdict_a3b2 == "PASS") else "PARTIAL",
            "h6_thresholds": a3a["thresholds"],
            "cavity_radial_exponents_1e2": {k: v["cavity_scaling_1e2_vs_R"]["exponent_p"] for k, v in a3b1["channels"].items()},
            "laguerre_radial_exponents_1e2": {k: v["laguerre_scaling_1e2_vs_T"]["exponent_p"] for k, v in a3b1["channels"].items()},
            "wavepacket_klt_thresholds": {
                sk: {
                    "k_max_over_sigma": sv["k_max_over_sigma"],
                    "cont_wp_klt_err": sv["continuum_wp_mhv_err_vs_klt"],
                    "ir_lag_1pct": sv["ir_regular_laguerre"]["min_dof_trunc_1pct"],
                    "ir_lag_0.1pct": sv["ir_regular_laguerre"]["min_dof_trunc_0.1pct"],
                    "ir_lag_hv_1e3": sv["ir_regular_laguerre"]["min_dof_hv_1e3"],
                    "cav_bes_1pct": sv["dirichlet_bessel_cavity"]["min_dof_trunc_1pct"],
                    "cav_bes_0.1pct": sv["dirichlet_bessel_cavity"]["min_dof_trunc_0.1pct"],
                    "cav_bes_hv_1e3": sv["dirichlet_bessel_cavity"]["min_dof_hv_1e3"],
                }
                for sk, sv in a3b2["by_sigma"].items()
            },
            "total_elapsed_sec": round(time.perf_counter() - t_all, 3),
        },
    }
    out_dir = Path(__file__).resolve().parent
    target = Path(args.out) if args.out else (out_dir / ("results_a3_smoke.json" if args.smoke else "results_a3.json"))
    target.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"[A3] Wrote {target} in {payload['summary']['total_elapsed_sec']}s", flush=True)
    print(json.dumps(payload["summary"], indent=2), flush=True)


if __name__ == "__main__":
    main()
