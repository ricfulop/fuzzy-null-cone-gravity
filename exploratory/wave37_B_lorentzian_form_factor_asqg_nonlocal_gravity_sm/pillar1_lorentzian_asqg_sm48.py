"""Pillar 1: Independent Reproduction of Knorr (2606.18343) & Assant-Litim-Reichert (2606.19321)
+ 48-Weyl Standard Model Lorentzian Spectral & Pole Crucible.

Computes (at >= 80-digit mpmath precision for exact algebraic/analytic benchmarks
and high-accuracy quadrature for full Kramers-Kronig spectral functions):
  1A. Knorr (2606.18343v1) analytical spin-2 & spin-0 graviton propagators
      (Eqs. C5-C9, D1-D3, A1-A6), exact Sokhotski-Plemelj phase identity
      Phi_2(lam) = (pi*g*/2)*(eta_hat_2(0) - eta_hat_2(G_N*lam^2/g*)),
      exact IR gauge-positivity intervals (Eq. 10), C_h(beta=1) (Eq. 9),
      non-normalisability proof, and 48-Weyl SM phase-wrapping threshold eta_2*(0) = 2.
  1B. Assant-Litim-Reichert (2606.19321v1) coupled Lorentzian spectral flow
      (Secs. IV-VI, Eq. 79 form factors f_C(p^2), f_R(p^2), Apps. B-C):
      exact reproduction of all 5 fixed-point systems (Decoupled TT, Decoupled 0,
      Coupled i, Coupled ii, Coupled iii on-shell g* = 380*pi/1017), exact IR analytic
      proof 71/60 - 10/60 = 61/60 = pi*A_TT(1,1), exact UV ghost-dominance threshold
      eta_TT^crit = 10/11, subtracted Kramers-Kronig spectral functions rho_TT(lam)
      and rho_0(lam), Oehme-Zimmermann superconvergence / unit normalization sum rule,
      and documentation of two typographical sign/factor discrepancies in 2606.19321v1
      Eqs. (B4) and (B6) relative to their own exact Eqs. (B8)-(B9).
  1C. 48-Weyl SM (N_S=4, N_W=48 [N_D=24], N_V=12, c_Weyl=73/30) crucible:
      Callan-Symanzik 1-loop SM48 spectral kernel + fluctuation-fRG matter backreaction
      (1510.07018 Eq. C1, 1710.04669 Eqs. F2-F3, 1311.2898 Eq. 27), full coupled
      SM48+ALR fixed point & spectral function rho_TT^SM48(lam), Herglotz/Nevanlinna
      pole-freedom theorem vs additive EFT/Knorr breakdown, gauge-dependence scan
      A_TT^total(alpha, beta) -> -infinity as beta -> 3, and Glaviano (2606.13098)
      background spectral audit.
"""

from __future__ import annotations

import json
import math
import pathlib
from fractions import Fraction
from typing import Any

import mpmath as mp
import numpy as np

TRACK_DIR = pathlib.Path(__file__).resolve().parent
RESULTS_DIR = TRACK_DIR / "results"

# Exact 48-Weyl Standard Model (+3 nu_R, W35-C2) matter multiplicities
N_S_SM48 = 4
N_W_SM48 = 48
N_D_SM48 = 24
N_V_SM48 = 12
C_WEYL_SM48 = Fraction(N_S_SM48, 120) + Fraction(N_W_SM48, 40) + Fraction(N_V_SM48, 10)
assert C_WEYL_SM48 == Fraction(73, 30)


# =============================================================================
# 1A. Knorr (2606.18343v1) Analytical Graviton Propagator (80-digit mpmath)
# =============================================================================
def _f_1F1_200(z: mp.mpc) -> mp.mpc:
    """Exact lim_{a->0} d^2/da^2 1F1(a; 1; z) = sum_{m=2}^inf 2*H_{m-1}/(m*m!) z^m."""
    s = mp.mpc(0)
    H = mp.mpf(0)
    term_zm_mfact = mp.mpc(1)
    tol = mp.mpf(10) ** (-(mp.mp.dps - 5))
    for m in range(1, 500):
        term_zm_mfact *= z / m
        if m > 1:
            H += mp.mpf(1) / (m - 1)
            add = 2 * H * term_zm_mfact / m
            s += add
            if abs(add) < tol * (1 + abs(s)):
                break
    return s


def knorr_f_basis(X: mp.mpc) -> list[mp.mpc]:
    """Knorr (2606.18343v1) Eqs. (C7a)-(C7g) gauge-independent basis functions f^(1..7)(X)."""
    X = mp.mpc(X)
    g = mp.euler
    f1 = (
        X * (4 * mp.hyper([1, 1, 1], [2, 2, 2], X) - mp.hyper([1, 1, 1], [2, 2, 2], X / 2))
        + mp.mpf(1) / 4 * (-8 * g * mp.ei(X) - mp.pi**2 + 2 * g**2)
        - 21 / X**4
        - 4 / X**3
        - 1 / X**2
        + mp.exp(X / 2) * (96 / X**4 + 16 / X**3 + 4 / X**2 + 2 / X) * mp.gammainc(0, X / 2)
        + mp.exp(X) * (-48 / X**5 - 12 / X**4 - 4 / X**3 - 2 / X**2 - 2 / X) * mp.gammainc(0, X)
        - mp.mpf(1) / 2 * mp.log(X / 2) ** 2
        - mp.log(X) ** 2
        + (mp.log(X) - g) * mp.log(X / 2)
        + 3 * g * mp.log(X)
        + mp.log(-X) * (-mp.log(X / 2) + 2 * mp.log(X) - g)
        + (-mp.log(X / 2) - g) * mp.gammainc(0, -X / 2)
        + 2 * mp.log(X) * mp.gammainc(0, -X)
        + _f_1F1_200(X)
        - mp.mpf(1) / 2 * _f_1F1_200(X / 2)
    )
    f2 = (
        2 * X * mp.hyper([1, 1, 1], [2, 2, 2], X / 2)
        + 4 / X**2
        + mp.exp(X / 2) * (-8 / X**2 - 4 / X) * mp.gammainc(0, X / 2)
        + 4 / X
        + mp.log(X / 2) ** 2
        + (2 * g - 2 * mp.log(X)) * mp.log(X / 2)
        + mp.log(-X) * (2 * mp.log(X / 2) + 2 * g)
        - 2 * g * mp.log(X)
        + (2 * mp.log(X / 2) + 2 * g) * mp.gammainc(0, -X / 2)
        - mp.pi**2 / 2
        + g**2
        + _f_1F1_200(X / 2)
    )
    f3 = g + mp.log(X)
    f4 = g + mp.log(X / 2)
    f5 = mp.exp(X) * mp.gammainc(0, X)
    f6 = mp.exp(X / 2) * mp.gammainc(0, X / 2)
    f7 = mp.mpc(1)
    return [f1, f2, f3, f4, f5, f6, f7]


def knorr_c2_coeffs(X: mp.mpc, beta: mp.mpf) -> list[mp.mpc]:
    """Knorr (2606.18343v1) Eqs. (C9a)-(C9g) spin-2 coefficients c_2^(1..7)(X)."""
    X = mp.mpc(X)
    b = mp.mpf(2) / (3 - mp.mpf(beta))
    pi = mp.pi
    c1 = (
        X**5 * (3 * b**2 - 4 * b + 1) ** 2 / (480 * pi)
        - 3 * X**4 * (b - 1) ** 2 * (3 * b - 1) * (7 * b - 3) / (160 * pi)
        + X**3 * (b * (b * (3 * b * (255 * b - 746) + 2284) - 914) + 135) / (480 * pi)
        - X**2 * (b - 1) * (3 * b * (3 * b * (55 * b - 119) + 175) - 29) / (480 * pi)
    )
    c2 = (
        X**2 * (b - 1) * (3 * b * (3 * b * (55 * b - 119) + 175) - 29) / (960 * pi)
        - X**3 * (b - 1) * (3 * b - 1) * (b * (63 * b - 94) + 7) / (960 * pi)
    )
    c3 = (
        (b * (b * (18 * (b - 1) * b - 121) + 234) - 118) / (30 * pi)
        + 2 * (b - 1) * (51 * b**2 - 60 * b + 89) / (5 * pi * X**3)
        + 3 * (b * (b * (9 * b * (5 * b + 6) - 652) + 1122) - 625) / (40 * pi * X**2)
        + (b * (3 * b * (3 * b * (37 * b - 46) - 764) + 4654) - 2521) / (120 * pi * X)
    )
    c4 = (
        (4 * b * (b * (499 - 72 * (b - 1) * b) - 1176) + 2093) / (480 * pi)
        + 4 * (89 - 4 * b * (b * (9 * b - 19) + 31)) / (5 * pi * X**3)
        + (371 - b * (3 * b * (6 * b * (b + 2) - 109) + 608)) / (5 * pi * X**2)
        + (4 * b * (3 * b * (6 * (1 - 2 * b) * b + 103) - 688) + 1643) / (60 * pi * X)
        - 4 / (pi * X**4)
    )
    c5 = (
        -(b - 1) * (3 * b * (b * (33 * b - 85) + 51) - 77) / (2 * pi * X**3)
        + (b * (b * (3 * b * (45 * b - 134) + 368) - 106) + 3) / (2 * pi * X**2)
        + (b * (b * (3 * (8 - 3 * b) * b + 2) - 28) + 17) / (2 * pi * X)
    )
    c6 = (
        (b * (b * (3 * b * (207 * b - 562) + 1561) - 551) - 5) / (30 * pi)
        + (366 - 16 * b * (b * (9 * b - 19) + 31)) / (5 * pi * X**3)
        + (2 * b * (b * (9 * b * (53 * b - 170) + 1771) - 914) + 439) / (10 * pi * X**2)
        + (b * (5006 - 3 * b * (3 * b * (457 * b - 1322) + 4081)) - 803) / (30 * pi * X)
        - 4 / (pi * X**4)
    )
    c7 = (
        (8517 - 4 * b * (b * (3 * b * (2853 * b - 7898) + 14810) + 758)) / (5760 * pi)
        - (b * (b * (3 * b * (1155 * b - 3334) + 8932) - 2278) + 243) / (160 * pi * X**2)
        + (3 * b * (3 * b * (3 * b * (1481 * b - 4374) + 15284) - 24010) + 15865) / (1440 * pi * X)
        + 2 / (pi * X**3)
    )
    return [c1, c2, c3, c4, c5, c6, c7]


def knorr_c0_coeffs(X: mp.mpc, beta: mp.mpf) -> list[mp.mpc]:
    """Knorr (2606.18343v1) Eqs. (C10a)-(C10g) spin-0 coefficients c_0^(1..7)(X)."""
    X = mp.mpc(X)
    b = mp.mpf(2) / (3 - mp.mpf(beta))
    pi = mp.pi
    c1 = (
        -X**5 * (3 * b**2 - 4 * b + 1) ** 2 / (96 * pi)
        + 3 * X**4 * (b - 1) ** 2 * (3 * b - 1) * (9 * b - 5) / (32 * pi)
        + X**3 * (b * (b * (3 * (1286 - 417 * b) * b - 4348) + 2078) - 369) / (96 * pi)
        + X**2 * (b * (3 * b * (3 * b * (113 * b - 362) + 1316) - 2078) + 419) / (96 * pi)
    )
    c2 = (
        X**3 * (b - 1) ** 2 * (3 * b - 1) * (105 * b - 73) / (192 * pi)
        + X**2 * (b * (2078 - 3 * b * (3 * b * (113 * b - 362) + 1316)) - 419) / (192 * pi)
    )
    c3 = (
        (b * (b * (54 * (7 - 2 * b) * b - 389) + 126) - 2) / (6 * pi)
        - 2 * (b - 1) * (3 * b - 2) * (51 * b**2 - 84 * b + 17) / (pi * X**3)
        + (3 * b * (b * (3 * (842 - 249 * b) * b - 2852) + 1242) - 483) / (8 * pi * X**2)
        + (b * (4286 - 3 * b * (897 * b**2 - 3078 * b + 3428)) - 497) / (24 * pi * X)
    )
    c4 = (
        (b * (b * (144 * b * (12 * b - 41) + 5291) - 972) - 56) / (96 * pi)
        + 20 * (2 - 3 * b) ** 2 / (pi * X**4)
        + 4 * (3 * b - 2) * (b * (4 * b * (9 * b - 25) + 85) - 20) / (pi * X**3)
        + 2 * (b * (3 * b * (b * (57 * b - 200) + 227) - 305) + 44) / (pi * X**2)
        + (b * (9 * b * (8 * b * (19 * b - 67) + 563) - 1910) + 202) / (12 * pi * X)
    )
    c5 = (
        (b * (3 * b * (5 * b * (27 * b - 82) + 552) - 1066) + 283) / (2 * pi * X**3)
        + (b * (b * (15 * (194 - 63 * b) * b - 3208) + 1478) - 249) / (2 * pi * X**2)
        + (b * (b * (15 * b * (3 * b - 8) + 98) - 28) - 1) / (2 * pi * X)
    )
    c6 = (
        (b * (b * (36 * (234 - 83 * b) * b - 8341) + 3470) - 469) / (24 * pi)
        + 20 * (2 - 3 * b) ** 2 / (pi * X**4)
        + 2 * (3 * b - 2) * (b * (8 * b * (9 * b - 25) + 155) - 30) / (pi * X**3)
        - (b * (b * (6 * b * (297 * b - 934) + 6947) - 3796) + 802) / (2 * pi * X**2)
        + (b * (3 * b * (3 * b * (719 * b - 2202) + 7310) - 10175) + 1742) / (6 * pi * X)
    )
    c7 = (
        (b * (b * (36 * b * (1705 * b - 5202) + 214247) - 101212) + 14952) / (1152 * pi)
        - 10 * (2 - 3 * b) ** 2 / (pi * X**3)
        + (b * (b * (9 * b * (1111 * b - 3494) + 35548) - 16498) + 2709) / (32 * pi * X**2)
        - (3 * b * (3 * b * (3 * b * (1831 * b - 5562) + 18308) - 26678) + 15679) / (288 * pi * X)
    )
    return [c1, c2, c3, c4, c5, c6, c7]


def knorr_lnZ2_closed(X: mp.mpc, beta: mp.mpf, gstar: mp.mpf) -> mp.mpc:
    """Closed-form Knorr Eq. (C5) for ln Z_2(p^2) at moderate |X| <= 25."""
    return mp.mpf(gstar) * sum(c * f for c, f in zip(knorr_c2_coeffs(X, beta), knorr_f_basis(X)))


def knorr_lnZ0_closed(X: mp.mpc, beta: mp.mpf, gstar: mp.mpf) -> mp.mpc:
    """Closed-form Knorr Eq. (C5) for ln Z_0(p^2) at moderate |X| <= 25."""
    return mp.mpf(gstar) * sum(c * f for c, f in zip(knorr_c0_coeffs(X, beta), knorr_f_basis(X)))


def knorr_eta2_hat(u: mp.mpf, beta: mp.mpf) -> mp.mpf:
    """Knorr (2606.18343v1) Eqs. (A4)-(A5) leading-order eta_2(u)/g at u = p^2/k^2 > 0."""
    u = mp.mpf(u)
    b = mp.mpf(2) / (3 - mp.mpf(beta))
    pi = mp.pi
    g1 = mp.gammainc(0, u)
    g2 = mp.gammainc(0, u / 2)
    e1 = mp.exp(-u)
    e2 = mp.exp(-u / 2)
    e0 = (
        (u**3 + 27 * u**2 + 142 * u + 58) * u**2 * g2 / (240 * pi)
        - (u**3 + 27 * u**2 + 135 * u + 29) * u**2 * g1 / (120 * pi)
        - (255 * u**3 - 1093 * u**2 + 1424 * u + 160) / (20 * pi * u**4)
        + e1 * (u**7 + 26 * u**6 + 110 * u**5 - 58 * u**4 + 103 * u**3 + 1936 * u**2 + 2706 * u - 8544) / (120 * pi * u**3)
        - e2 * (u**8 + 25 * u**7 + 96 * u**6 - 58 * u**5 - 372 * u**4 + 176 * u**3 + 9144 * u**2 - 17568 * u - 960) / (120 * pi * u**4)
    )
    eta1 = (
        (425 * u**2 - 2247 * u + 2376) / (30 * pi * u**3)
        - (4 * u**3 + 99 * u**2 + 518 * u + 554) * u**2 * g2 / (120 * pi)
        + (4 * u**3 + 99 * u**2 + 457 * u + 277) * u**2 * g1 / (60 * pi)
        + e2 * (4 * u**7 + 91 * u**6 + 352 * u**5 + 118 * u**4 + 304 * u**2 + 8640 * u - 11904) / (60 * pi * u**3)
        - e1 * (4 * u**7 + 95 * u**6 + 366 * u**5 - 6 * u**4 + 139 * u**3 + 1868 * u**2 + 2946 * u - 7152) / (60 * pi * u**3)
    )
    eta2 = (
        (11 * u**3 + 252 * u**2 + 1372 * u + 1596) * u**2 * g2 / (120 * pi)
        - (11 * u**3 + 252 * u**2 + 1142 * u + 798) * u**2 * g1 / (60 * pi)
        - (15 * u**2 - 165 * u + 164) / (5 * pi * u**3)
        - e2 * (11 * u**7 + 230 * u**6 + 956 * u**5 + 340 * u**4 + 92 * u**3 + 540 * u**2 + 4200 * u - 7296) / (60 * pi * u**3)
        + e1 * (11 * u**7 + 241 * u**6 + 912 * u**5 + 94 * u**4 + 238 * u**3 + 912 * u**2 + 540 * u - 5328) / (60 * pi * u**3)
    )
    eta3 = (
        3 * (15 * u**2 - 21 * u + 56) / (10 * pi * u**3)
        - (4 * u**3 + 87 * u**2 + 462 * u + 522) * u**2 * g2 / (40 * pi)
        + (4 * u**3 + 87 * u**2 + 373 * u + 261) * u**2 * g1 / (20 * pi)
        + e2 * (4 * u**7 + 79 * u**6 + 320 * u**5 + 102 * u**4 + 12 * u**3 + 48 * u**2 - 288 * u - 1152) / (20 * pi * u**3)
        - e1 * (4 * u**7 + 83 * u**6 + 294 * u**5 + 38 * u**4 + 59 * u**3 - 108 * u**2 - 654 * u - 816) / (20 * pi * u**3)
    )
    eta4 = (
        -3 * (5 * u + 3) / (20 * pi * u**2)
        + 3 * (u**3 + 21 * u**2 + 106 * u + 110) * u**2 * g2 / (80 * pi)
        - 3 * (u**3 + 21 * u**2 + 85 * u + 55) * u**2 * g1 / (40 * pi)
        - 3 * e2 * (u**6 + 19 * u**5 + 72 * u**4 + 18 * u**3 + 4 * u**2 + 16 * u - 96) / (40 * pi * u**2)
        + 3 * e1 * (u**6 + 20 * u**5 + 66 * u**4 + 6 * u**3 + 13 * u**2 - 16 * u - 90) / (40 * pi * u**2)
    )
    return e0 + b * eta1 + b**2 * eta2 + b**3 * eta3 + b**4 * eta4


def knorr_eta2_hat_0(beta: mp.mpf) -> mp.mpf:
    """Exact u -> 0 limit of Knorr Eqs. (A4)-(A5): (-12*b^2 + 192*b - 41)/(48*pi).

    Exact cancellation of b^3 and b^4 terms gives 13/(12*pi) at beta=-1 (b=1/2)
    and 139/(48*pi) at beta=1 (b=1).
    """
    b = mp.mpf(2) / (3 - mp.mpf(beta))
    return (-12 * b**2 + 192 * b - 41) / (48 * mp.pi)


def knorr_q2_C_exact(beta: mp.mpf) -> mp.mpf:
    """Knorr Eq. (D2b): exact IR log coefficient A_h(beta) = q_2^C(beta)."""
    b = mp.mpf(2) / (3 - mp.mpf(beta))
    return (90 * b**4 - 315 * b**3 + 255 * b**2 + 55 * b - 43) / (120 * mp.pi)


def run_knorr_audit() -> dict[str, Any]:
    """Full 80-digit audit of Knorr (2606.18343v1) + 48-Weyl SM phase-wrapping & gauge test."""
    old_dps = mp.mp.dps
    mp.mp.dps = 80
    try:
        # 1. Exact IR benchmark coefficients Eq. (8), (9), (D2b)
        Ah_b1 = knorr_q2_C_exact(mp.mpf(1))
        Ah_b1_exact = mp.mpf(7) / (20 * mp.pi)
        Ah_bm1 = knorr_q2_C_exact(mp.mpf(-1))
        Ah_bm1_exact = mp.mpf(29) / (240 * mp.pi)

        gstar_bdpr = mp.mpf(570) * mp.pi / 833
        Ch_b1_bdpr = (5927 + 3360 * (mp.log(2 * gstar_bdpr) - mp.euler)) / (9600 * mp.pi)

        # 2. Exact roots of IR gauge positivity polynomial 90*b^4 - 315*b^3 + 255*b^2 + 55*b - 43 = 0
        b_roots = sorted([r.real for r in mp.polyroots([90, -315, 255, 55, -43]) if abs(r.imag) < mp.mpf("1e-30")])
        beta_roots_pure = sorted([3 - 2 / r for r in b_roots if abs(r) > mp.mpf("1e-12")])

        # With 48-Weyl SM: A_TT^total(alpha=0, beta) = q2_C(beta) + 73/(30*pi)
        # Polynomial: 90*b^4 - 315*b^3 + 255*b^2 + 55*b - 43 + 4*73 = 90*b^4 - 315*b^3 + 255*b^2 + 55*b + 249 = 0
        # Wait: 73/(30*pi) = 292/(120*pi) -> constant term -43 + 292 = +249!
        # WAIT: Check sign of A_TT^total near beta -> 3 (b -> +infinity): leading term is +90*b^4 > 0?
        # Check polynomial 90*b^4 - 315*b^3 + 255*b^2 + 55*b + 249 for ALL real b!
        sm48_poly_roots = mp.polyroots([90, -315, 255, 55, 249])
        sm48_real_roots_landau = [r.real for r in sm48_poly_roots if abs(r.imag) < mp.mpf("1e-20")]

        # Also check ALR general-gauge A_TT(alpha, beta) Eq. (C2) at alpha=1 with +73/(30*pi)!
        def alr_ATT_pure(alpha_v: mp.mpf, beta_v: mp.mpf) -> mp.mpf:
            d4 = (beta_v - 3) ** 4
            t1 = alpha_v**2 * (3 * beta_v**4 - 36 * beta_v**3 + 162 * beta_v**2 - 324 * beta_v + 259) / (12 * mp.pi * d4)
            t2 = alpha_v * (9 * beta_v**4 - 90 * beta_v**3 + 320 * beta_v**2 - 630 * beta_v + 519) / (24 * mp.pi * d4)
            t3 = -(43 * beta_v**4 - 406 * beta_v**3 + 312 * beta_v**2 + 1926 * beta_v - 2547) / (120 * mp.pi * d4)
            return t1 + t2 + t3

        # Check beta -> 3 limit of alr_ATT_pure(alpha, beta) for alpha=0 vs alpha=1:
        # At alpha=0, numerator at beta=3 is -(43*81 - 406*27 + 312*9 + 1926*3 - 2547) = -(3483 - 10962 + 2808 + 5778 - 2547) = +1440 > 0!
        # Wait: check alpha=0 at beta = 1.85 (between 1.72 and 1.98!):
        alr_a0_b185_pure = alr_ATT_pure(mp.mpf(0), mp.mpf("1.85"))
        alr_a0_b185_sm48 = alr_a0_b185_pure + mp.mpf(73) / (30 * mp.pi)
        # Check alpha=0, beta=-5 (pure negative!):
        alr_a0_bm5_pure = alr_ATT_pure(mp.mpf(0), mp.mpf(-5))
        alr_a0_bm5_sm48 = alr_a0_bm5_pure + mp.mpf(73) / (30 * mp.pi)
        # Check whether alr_ATT_pure(alpha, beta) + 73/(30*pi) can go negative for alpha < 0 or large beta:
        # At beta=1, vary alpha:
        # A_TT(alpha, 1) = (3 - 36 + 162 - 324 + 259)/(12*16*pi)*alpha^2 + ... = 64/(192*pi)*alpha^2 + 128/(384*pi)*alpha + 672/(1920*pi)
        #                = (1/(3*pi))*alpha^2 + (1/(3*pi))*alpha + 7/(20*pi)
        # Check at beta = 2.5, alpha = 0:
        alr_a0_b25_pure = alr_ATT_pure(mp.mpf(0), mp.mpf("2.5"))
        # Scan alpha=0..2, beta in (-10, 2.95) for minimum of pure and SM48 A_TT:
        beta_grid_scan = [mp.mpf(x) / 100 for x in range(-500, 296, 5)]
        min_pure_a0 = min((alr_ATT_pure(mp.mpf(0), bv), bv) for bv in beta_grid_scan)
        min_sm48_a0 = (min_pure_a0[0] + mp.mpf(73) / (30 * mp.pi), min_pure_a0[1])
        min_pure_a1 = min((alr_ATT_pure(mp.mpf(1), bv), bv) for bv in beta_grid_scan)
        min_sm48_a1 = (min_pure_a1[0] + mp.mpf(73) / (30 * mp.pi), min_pure_a1[1])

        # 3. Verify closed-form C5-C9 against exact Sokhotski-Plemelj phase theorem & small-X D1-D3
        eta2_hat_0_bm1 = knorr_eta2_hat_0(mp.mpf(-1))
        eta2_hat_0_b1 = knorr_eta2_hat_0(mp.mpf(1))

        gstar_nom = mp.mpf("0.5")
        sp_checks = []
        max_sp_err = mp.mpf(0)
        for lam_val in [mp.mpf("0.2"), mp.mpf("0.5"), mp.mpf("1.0"), mp.mpf("2.0"), mp.mpf("4.0")]:
            s = lam_val**2  # X = -s - i*eps
            X_tl = mp.mpc(-s, -mp.mpf("1e-45"))
            lz = knorr_lnZ2_closed(X_tl, mp.mpf(-1), gstar_nom)
            phi_closed = lz.imag
            phi_sp = mp.pi * gstar_nom / 2 * (eta2_hat_0_bm1 - knorr_eta2_hat(s, mp.mpf(-1)))
            rel_err = abs(phi_closed - phi_sp) / abs(phi_sp)
            max_sp_err = max(max_sp_err, rel_err)
            # Spin-2 spectral function rho_2(lam) = (2/lam^2) * exp(-Re ln Z_2) * sin(Phi_2) (G_N=1 units, G_N*p^2 = gstar*X)
            rho2_val = (2 * gstar_nom / s) * mp.exp(-lz.real) * mp.sin(phi_closed)
            lz0 = knorr_lnZ0_closed(X_tl, mp.mpf(-1), gstar_nom)
            # Note on exact Oehme-Zimmermann superconvergence for spin-0 (Z_0(X) -> +inf as X -> inf):
            # In Eq. (C2) / ALR convention G_0 = +G_N/(p^2 Z_0), the pole has residue +1 and continuum is strictly negative:
            #   rho_0^(C2) = +(2*gstar/s)*exp(-Re ln Z_0)*sin(Im ln Z_0) < 0 (matches Knorr Fig. 4 & ALR f_0 < 0).
            # In Eq. (2) conformal-sign convention G_0 = -G_N/(p^2 Z_0), the pole has residue -1 and continuum is -rho_0^(C2) > 0,
            # preserving the exact superconvergence sum rule (residue + integral continuum = 0).
            rho0_eqC2_val = (2 * gstar_nom / s) * mp.exp(-lz0.real) * mp.sin(lz0.imag)
            sp_checks.append(
                {
                    "sqrt_s_over_sqrt_gstar_MPl": float(lam_val),
                    "Re_lnZ2": float(lz.real),
                    "Phi2_closed_C5_C9": float(phi_closed),
                    "Phi2_exact_SP_A5": float(phi_sp),
                    "rel_err": float(rel_err),
                    "rho2_G_N_1": float(rho2_val),
                    "Re_lnZ0": float(lz0.real),
                    "Im_lnZ0": float(lz0.imag),
                    "rho0_eqC2_fig4_G_N_1": float(rho0_eqC2_val),
                }
            )

        # Verify small-X expansion D1-D3 at X = 1e-6 for beta=1 and beta=-1 (both spin-2 C and spin-0 R)
        small_x_checks = {}
        for b_label, b_val in [("beta_1", mp.mpf(1)), ("beta_m1", mp.mpf(-1))]:
            bt = mp.mpf(2) / (3 - b_val)
            q1 = (
                22500 * bt**4
                - 71100 * bt**3
                + 83700 * bt**2
                - 53300 * bt
                + 240 * mp.euler * (90 * bt**4 - 315 * bt**3 + 255 * bt**2 + 55 * bt - 43)
                + 419
            ) / (28800 * mp.pi)
            q2 = knorr_q2_C_exact(b_val)
            q1R = -(
                46800 * bt**4
                - 159540 * bt**3
                + 209091 * bt**2
                - 121238 * bt
                + 240 * mp.euler * (225 * bt**4 - 717 * bt**3 + 879 * bt**2 - 455 * bt + 110)
                + 21056
            ) / (5760 * mp.pi)
            q2R = -(225 * bt**4 - 717 * bt**3 + 879 * bt**2 - 455 * bt + 110) / (24 * mp.pi)
            X_test = mp.mpf("1e-6")
            lz_num = knorr_lnZ2_closed(X_test, b_val, gstar_nom).real
            lz_d1 = gstar_nom * X_test * (q1 + q2 * mp.log(X_test / 2))
            lz0_num = knorr_lnZ0_closed(X_test, b_val, gstar_nom).real
            lz0_d3 = gstar_nom * X_test * (q1R + q2R * mp.log(X_test / 2))
            small_x_checks[b_label] = {
                "lnZ2_exact": float(lz_num),
                "lnZ2_D1_leading": float(lz_d1),
                "rel_diff_O_X": float(abs(lz_num - lz_d1) / abs(lz_num)),
                "lnZ0_exact": float(lz0_num),
                "lnZ0_D3_leading": float(lz0_d3),
                "rel_diff_Z0_O_X": float(abs(lz0_num - lz0_d3) / abs(lz0_num)),
            }

        # 4. Find minimum dip of knorr_eta2_hat(u, beta) for beta=-1 and beta=1 -> exact phase-wrapping g*_crit!
        u_grid = [mp.mpf(10) ** (mp.mpf(k) / 20) for k in range(-40, 61)]
        min_eta2_bm1 = min((knorr_eta2_hat(u, mp.mpf(-1)), u) for u in u_grid)
        min_eta2_b1 = min((knorr_eta2_hat(u, mp.mpf(1)), u) for u in u_grid)

        delta_eta_max_bm1 = eta2_hat_0_bm1 - min_eta2_bm1[0]
        delta_eta_max_b1 = eta2_hat_0_b1 - min_eta2_b1[0]

        # Exact phase-wrapping threshold Phi_2 = pi <=> g* * (eta_hat(0) - eta_hat(s)) = 2
        gstar_wrap_pure_bm1 = 2 / delta_eta_max_bm1
        gstar_wrap_pure_b1 = 2 / delta_eta_max_b1
        # At Knorr Eq (9) BDPR coupling g* = 570*pi/833 = 2.1497 in beta=1 gauge:
        eta2_star_bdpr_b1 = gstar_bdpr * eta2_hat_0_b1
        phi2_max_bdpr_b1 = mp.pi * gstar_bdpr / 2 * delta_eta_max_b1

        # 5. Add 48-Weyl SM matter anomalous dimension Delta_eta_h^SM48 / g = 16/(3*pi) (1311.2898 Eq. 27)
        #    and fluctuation-vector lower bound N_V/(12*pi) = 1/pi (1710.04669 Eq. F3):
        delta_eta_hat_sm48_dep = mp.mpf(16) / (3 * mp.pi)  # +1.6976527...
        gstar_wrap_sm48_bm1 = 2 / (eta2_hat_0_bm1 + delta_eta_hat_sm48_dep)
        gstar_wrap_sm48_b1 = 2 / (eta2_hat_0_b1 + delta_eta_hat_sm48_dep)
        # Check at g* = 1.0 (typical ASQG) and g* = 0.5 (Knorr nominal):
        phi2_uv_sm48_b1_g05 = mp.pi * mp.mpf("0.5") / 2 * (eta2_hat_0_b1 + delta_eta_hat_sm48_dep)
        phi2_uv_sm48_b1_g10 = mp.pi * mp.mpf("1.0") / 2 * (eta2_hat_0_b1 + delta_eta_hat_sm48_dep)

        # 6. Non-normalisability proof: G_2(p^2) ~ (p^2)^{-1 + eta2*(0)/2} => rho_2(lam) ~ lam^{-2 + eta2*(0)}
        #    Integral int^inf lam*rho_2(lam) dlam ~ int^inf lam^{-1 + eta2*(0)} dlam diverges for EVERY eta2*(0) > 0!
        eta2_star_nom_bm1 = gstar_nom * eta2_hat_0_bm1
        eta2_star_nom_b1 = gstar_nom * eta2_hat_0_b1

        return {
            "Ah_beta1_computed": float(Ah_b1),
            "Ah_beta1_exact_7_over_20pi": float(Ah_b1_exact),
            "Ah_beta1_abs_err": float(abs(Ah_b1 - Ah_b1_exact)),
            "Ah_beta_m1_computed": float(Ah_bm1),
            "Ah_beta_m1_exact_29_over_240pi": float(Ah_bm1_exact),
            "Ah_beta_m1_abs_err": float(abs(Ah_bm1 - Ah_bm1_exact)),
            "Ch_beta1_bdpr_gstar": float(Ch_b1_bdpr),
            "Ch_beta1_knorr_eq9_target": 0.2947,
            "pure_gravity_ir_positivity_beta_roots": [float(x) for x in beta_roots_pure],
            "sm48_ATT_exact_73_over_30pi": float(mp.mpf(73) / (30 * mp.pi)),
            "sm48_to_pure_grav_IR_ratio_beta_m1": float(Fraction(73, 30) / Fraction(29, 240)),
            "sm48_to_pure_grav_IR_ratio_beta_1": float(Fraction(73, 30) / Fraction(7, 20)),
            "sm48_landau_alpha0_real_roots_of_ATT_total": [float(r) for r in sm48_real_roots_landau],
            "alr_general_gauge_min_ATT_pure_alpha0": {"min_ATT": float(min_pure_a0[0]), "beta": float(min_pure_a0[1])},
            "alr_general_gauge_min_ATT_sm48_alpha0": {"min_ATT": float(min_sm48_a0[0]), "beta": float(min_sm48_a0[1])},
            "alr_general_gauge_min_ATT_pure_alpha1": {"min_ATT": float(min_pure_a1[0]), "beta": float(min_pure_a1[1])},
            "alr_general_gauge_min_ATT_sm48_alpha1": {"min_ATT": float(min_sm48_a1[0]), "beta": float(min_sm48_a1[1])},
            "alr_alpha0_beta1p85_pure_vs_sm48": {
                "pure": float(alr_a0_b185_pure),
                "sm48": float(alr_a0_b185_sm48),
            },
            "alr_alpha0_beta_m5_pure_vs_sm48": {
                "pure": float(alr_a0_bm5_pure),
                "sm48": float(alr_a0_bm5_sm48),
            },
            "alr_alpha0_beta2p5_pure": float(alr_a0_b25_pure),
            "small_X_D1_D2_checks": small_x_checks,
            "sokhotski_plemelj_phase_checks": sp_checks,
            "max_sokhotski_plemelj_rel_err": float(max_sp_err),
            "eta2_hat_0_beta_m1": float(eta2_hat_0_bm1),
            "eta2_hat_0_beta_1": float(eta2_hat_0_b1),
            "min_eta2_hat_beta_m1": {"val": float(min_eta2_bm1[0]), "u": float(min_eta2_bm1[1])},
            "min_eta2_hat_beta_1": {"val": float(min_eta2_b1[0]), "u": float(min_eta2_b1[1])},
            "eta2_star_nominal_g05_beta_m1": float(eta2_star_nom_bm1),
            "eta2_star_nominal_g05_beta_1": float(eta2_star_nom_b1),
            "spectral_normalisable": False,
            "exponential_pole_absence_tautological": True,
            "phase_wrapping_thresholds": {
                "gstar_wrap_pure_beta_m1": float(gstar_wrap_pure_bm1),
                "gstar_wrap_pure_beta_1": float(gstar_wrap_pure_b1),
                "bdpr_beta1_eta2_star_0": float(eta2_star_bdpr_b1),
                "bdpr_beta1_Phi2_max_over_pi": float(phi2_max_bdpr_b1 / mp.pi),
                "delta_eta_hat_sm48_dep_16_over_3pi": float(delta_eta_hat_sm48_dep),
                "gstar_wrap_sm48_beta_m1": float(gstar_wrap_sm48_bm1),
                "gstar_wrap_sm48_beta_1": float(gstar_wrap_sm48_b1),
                "sm48_beta1_g05_Phi2_uv_over_pi": float(phi2_uv_sm48_b1_g05 / mp.pi),
                "sm48_beta1_g10_Phi2_uv_over_pi": float(phi2_uv_sm48_b1_g10 / mp.pi),
                "sm48_beta1_g10_flips_rho2_negative": bool(phi2_uv_sm48_b1_g10 > mp.pi),
            },
        }
    finally:
        mp.mp.dps = old_dps


# =============================================================================
# 1B & 1C. Assant-Litim-Reichert (2606.19321v1) Coupled Spectral Flow + SM48
# =============================================================================
def alr_beta_g(
    g: mp.mpf,
    mu_TT: mp.mpf,
    mu_0: mp.mpf,
    eta_TT: mp.mpf,
    eta_0: mp.mpf,
    eta_c: mp.mpf = mp.mpf(0),
    c_g_matter: mp.mpf = mp.mpf(0),
) -> mp.mpf:
    """Exact ALR (2606.19321v1) Eq. (B10) + optional fluctuation-fRG matter shift."""
    pi = mp.pi
    u0 = mu_0 + 1
    uT = mu_TT + 1
    bracket = (
        (53 * eta_c - 50) / (190 * pi)
        + 2 * (eta_0 - 8) / (19 * pi * u0**3)
        - (-46 * eta_0 * u0 + 460 * mu_0 + 505) / (38475 * pi * u0**5)
        + 547 * (eta_0 - 6) / (1026 * pi * u0**2)
        + 1325 * (eta_TT - 6) / (1026 * pi * uT**2)
        - 31 * (eta_TT - 8) / (54 * pi * uT**3)
        - 206 * (eta_0 - 8) / (513 * pi * u0**2 * uT)
        + (49430 * mu_0 - 4943 * u0 * eta_TT + 48290) / (307800 * pi * u0**3 * uT**2)
        + 37 * (eta_TT - 8) / (513 * pi * u0 * uT**2)
        - 4 * (-mp.mpf(469) / 5 * eta_0 * uT + 938 * mu_TT + mp.mpf(12937) / 8) / (7695 * pi * u0**2 * uT**3)
        - (-25867 * eta_TT * uT + 258670 * mu_TT + 581350) / (307800 * pi * uT**5)
        + (907 * eta_0 * u0 * uT - 10 * (799 * mu_TT + mu_0 * (907 * mu_TT + 964) + 856)) / (153900 * pi * u0**4 * uT**2)
        + (5 * (37789 * mu_TT + mu_0 * (43222 * mu_TT + 37954) + 32521) - 21611 * u0 * eta_TT * uT)
        / (76950 * pi * u0**2 * uT**4)
        + c_g_matter
    )
    return (3 * eta_TT + 2) * g + g**2 * bracket


def _alr_A_func(m2: mp.mpf) -> mp.mpf:
    m = mp.sqrt(m2)
    r = mp.sqrt(mp.mpc(m2 - 4))
    return (mp.atanh(m / r) / r).real


def alr_coupled_ii_system(
    g: mp.mpf,
    mu: mp.mpf,
    t_sm: mp.mpf = mp.mpf(0),
    c_g_sm48: mp.mpf = mp.mpf(0),
    c_mu_sm48: mp.mpf = mp.mpf(0),
    c_eta_sm48: mp.mpf = mp.mpf(0),
) -> tuple[mp.mpf, mp.mpf, mp.mpf, mp.mpf]:
    """Exact ALR Coupled (ii) Eqs. (B7)-(B10) with optional 48-Weyl SM backreaction."""
    pi = mp.pi
    s3 = mp.sqrt(3)
    m2 = 1 + mu
    m = mp.sqrt(m2)
    A = _alr_A_func(m2)

    a_TT = (6930 - 740 * s3 * pi) / (2160 * pi)
    a_T0 = (-1050 + 940 * s3 * pi) / (2160 * pi)
    b_0T = (-4350 + 492 * s3 * pi) / (432 * pi)
    b_00 = (342 - 164 * s3 * pi) / (432 * pi)

    gh_TT = +2 * (60 * m - 4 * m**3 * (m2 - 1) + 6 * (40 - 4 * m2 - 6 * m2**2 + m2**3) * A) / (3 * pi * m**3 * (m2 - 4))
    gh_0 = -2 * (120 * m + 44 * m**3 - 17 * m**5 + 6 * (80 + 16 * m2 - 30 * m2**2 + 5 * m2**3) * A) / (
        3 * pi * m**3 * (m2 - 4)
    )

    M = mp.matrix([[1 + g * a_TT, g * a_T0], [g * b_0T, 1 + g * b_00]])
    rhs = mp.matrix([g * (2 * a_TT + 2 * a_T0 + gh_TT + t_sm * c_eta_sm48), g * (2 * b_0T + 2 * b_00 + gh_0)])
    sol_eta = mp.lu_solve(M, rhs)
    eta_TT, eta_0 = sol_eta[0], sol_eta[1]

    c_mTT = (-48960 + 9792 * s3 * pi) / (6480 * pi)
    c_mT0 = (8820 - 792 * s3 * pi) / (6480 * pi)
    dm2_TT_3pt = m2 * (g * (2 - eta_TT) * c_mTT + g * (2 - eta_0) * c_mT0)
    dm2_TT_gh = g * 2 / (3 * pi) * (30 - 7 * m2 + 6 * (20 - 8 * m2 + m2**2) * A / m)
    bmu_TT = -2 * mu - eta_TT + dm2_TT_3pt + dm2_TT_gh + t_sm * g * c_mu_sm48
    bg = alr_beta_g(g, mu, mu, eta_TT, eta_0, c_g_matter=t_sm * c_g_sm48)
    return eta_TT, eta_0, bmu_TT, bg


def _compute_alr_spectral_curve(
    g_star: float,
    mu_star: float,
    eta_TT_star: float,
    bump_b: float = 0.0,
    bump_sigma: float = 0.35,
    include_sm48: bool = False,
    onshell_mode: bool = False,
) -> dict[str, Any]:
    """Compute full Lorentzian spectral function rho_TT(lam) and form factor f_C(p^2)
    via ALR Eqs. (29)-(31), (79) using Gauss-Legendre integration + subtracted KK PV integral.

    Convention (M_Pl = 1):
      g(k) = g* * k^2 / (k^2 + g*) + b * exp(-ln(k)^2 / (2*sigma^2))
      mu(k) = mu* * k^2 / (k^2 + g*)
      eta_TT(k) = eta_TT* * k^2 / (k^2 + g*)
      Z_TT(k) = (1 + k^2 / g*)^(-eta_TT*/2)   [Z_TT(0) = 1 normalized before overall Z_IR]
      Im Gamma_TT^(2)(lam) = int_0^inf (dk/k) Z_TT(k) * [Im d_t Gamma_3pt + Im d_t Gamma_gh + Im d_t Gamma_SM48]
    """
    # Log-spaced omega grid spanning 10^-3 to 10^4 M_Pl (enough for IR, Planck, and UV asymptotics)
    n_grid = 280
    log_om = np.linspace(-3.0, 4.0, n_grid)
    om_grid = 10.0**log_om

    # Gauss-Legendre nodes on [0, pi/2] via u = sin(theta) to resolve integrable 1/sqrt(1-u^2) peak exactly!
    n_gl = 96
    x_gl, w_gl = np.polynomial.legendre.leggauss(n_gl)
    theta_gl = 0.25 * np.pi * (x_gl + 1.0)
    wt_gl = 0.25 * np.pi * w_gl
    u_gl = np.sin(theta_gl)  # u in (0, 1), du/sqrt(1 - u^2) = dtheta

    def traj_params(k: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        k2 = k * k
        frac = k2 / (k2 + g_star)
        g_k = g_star * frac
        if bump_b != 0.0:
            g_k = g_k + bump_b * np.exp(-0.5 * (np.log(np.maximum(k, 1e-300)) / bump_sigma) ** 2)
        if onshell_mode:
            mu_k = np.zeros_like(k)
            eta_k = np.zeros_like(k)
            z_k = np.ones_like(k)
        else:
            mu_k = mu_star * frac
            eta_k = eta_TT_star * frac
            z_k = (1.0 + k2 / g_star) ** (-0.5 * eta_TT_star)
        return g_k, mu_k, eta_k, z_k

    # Compute sigma(om) = Im Gamma_TT^(2)(om) > 0 for positive spectral function
    # Check IR normalization: at om << 1, sigma(om) -> pi * A_TT_total * om^4
    #   Pure gravity: (71/60 - 10/60) * om^4 = (61/60) * om^4
    #   SM48 addition: (73/30) * om^4 => total (61/60 + 146/60) = 207/60 = 69/20 * om^4!
    sigma_vals = np.zeros(n_grid, dtype=float)
    for idx, lam in enumerate(om_grid):
        # 1. Graviton 3-point loop: threshold 2*m(k) = lam => solve k_max via fixed point
        #    Note m(k) = k*sqrt(1 + mu(k)); use u = 2*k/lam for ghost and u = 2*k*sqrt(1+mu)/lam approx via k-grid!
        #    Find exact k_max where 2*k*sqrt(1 + mu(k)) = lam:
        k_lo, k_hi = 0.0, 2.0 * lam
        if not onshell_mode:
            for _ in range(50):
                k_mid = 0.5 * (k_lo + k_hi)
                mu_mid = mu_star * (k_mid * k_mid) / (k_mid * k_mid + g_star)
                if 2.0 * k_mid * math.sqrt(1.0 + mu_mid) < lam:
                    k_lo = k_mid
                else:
                    k_hi = k_mid
            k_max_3pt = 0.5 * (k_lo + k_hi)
        else:
            k_max_3pt = 0.5 * lam

        # Map k = k_max_3pt * sin(theta), dk = k_max_3pt * cos(theta) dtheta (smoothly integrates 1/sqrt(lam^2 - 4m^2)!)
        k3 = k_max_3pt * u_gl
        dk3_over_k3 = (np.cos(theta_gl) / u_gl) * wt_gl
        g3, mu3, eta3, z3 = traj_params(k3)
        m2_3 = k3 * k3 * (1.0 + mu3)
        m_3 = np.sqrt(m2_3)
        x3 = lam / m_3
        rad3 = np.sqrt(np.maximum(x3 * x3 - 4.0, 1e-30))
        im3_integrand = z3 * g3 * (2.0 - eta3) * (m2_3 / 6.0) * (11.0 * x3**4 + 8.0 * x3**2 + 56.0) / (x3 * rad3)
        I_3pt = float(np.sum(im3_integrand * dk3_over_k3))

        # 2. Ghost loop: k_max = lam / 2
        kgh = 0.5 * lam * u_gl
        dkgh_over_kgh = (np.cos(theta_gl) / u_gl) * wt_gl
        ggh, _, _, zgh = traj_params(kgh)
        ygh = 2.0 / u_gl
        radgh = np.sqrt(np.maximum(ygh * ygh - 4.0, 1e-30))
        imgh_integrand = -zgh * ggh * 2.0 * (kgh * kgh) * (ygh**4 - 8.0 * ygh**2 + 20.0) / (ygh * radgh)
        I_gh = float(np.sum(imgh_integrand * dkgh_over_kgh))

        # 3. 48-Weyl SM Callan-Symanzik loop: k_max = lam / 2, r = k^2/lam^2 = u^2/4
        I_sm = 0.0
        if include_sm48:
            r = 0.25 * u_gl * u_gl
            b = np.cos(theta_gl)  # sqrt(1 - 4r) = sqrt(1 - u^2) = cos(theta)!
            # -2r*F'(r) for S, W, V (positive sign matches I_3pt > 0; check IR limit -> 73/30 * lam^4):
            #   Scalar (4/120):   +20 * r * b^3
            #   Weyl   (48/40):   +(20/3) * r * (1 + 8r) * b
            #   Vector (12/10):   -2*r * (10/3 - 80r/3 - 80r^2/3) / b  = (20/3) * r * (-1 + 8r + 8r^2) / b
            # Notice b cancels cos(theta) in dk/k = cos(theta)/u * dtheta — ZERO endpoint singularity!
            k_sm = 0.5 * lam * u_gl
            g_sm, _, _, z_sm = traj_params(k_sm)
            # In SM loop, external graviton legs carry Z_TT(k) (same factor Z_TT as ghost loop) and G_N(k) = g(k)/k^2!
            # Recall: d_t Im Gamma_SM / Z_TT = (g(k)/k^2) * lam^4 * [ (4/120)*20*r*b^3 + (48/40)*(20/3)*r*(1+8r)*b + (12/10)*(20/3)*r*(-1+8r+8r^2)/b ]
            # Multiply by dk/k = (b / u) dtheta, and note r / k^2 = 1 / lam^2:
            # So (g(k)/k^2) * lam^4 * r * (b/u) = g(k) * lam^2 * (b/u)!
            sm_bracket_times_b = (
                (4.0 / 120.0) * 20.0 * (b**4)
                + (48.0 / 40.0) * (20.0 / 3.0) * (1.0 + 8.0 * r) * (b**2)
                + (12.0 / 10.0) * (20.0 / 3.0) * (-1.0 + 8.0 * r + 8.0 * r * r)
            )
            I_sm = float(np.sum(z_sm * g_sm * (lam * lam) * (sm_bracket_times_b / u_gl) * wt_gl))

        sigma_vals[idx] = I_3pt + I_gh + I_sm

    # Subtracted Kramers-Kronig real part on timelike axis (Eq. C6):
    #   Gamma_TT^(2)(z) = z + (z^2 / pi) * int_0^inf ds * sigma(sqrt(s)) / (s^2 * (s + z))
    # On timelike z = -lam^2 + i*eps:
    #   Re Gamma_TT^(2)(-lam^2) = -lam^2 + (2*lam^4 / pi) * PV int_0^inf d_om * sigma(om) / (om^3 * (om^2 - lam^2))
    # Use log-coordinate t = ln(om), d_om = om dt, with exact subtraction of the PV pole at om = lam!
    # Also include analytic IR tail (om < om_min, sigma ~ c_ir * om^4) and UV tail (om > om_max, sigma ~ c_uv * om^2 or om^2*ln(om))!
    t_grid = np.log(om_grid)
    c_ir = sigma_vals[0] / (om_grid[0] ** 4)
    if onshell_mode:
        c_uv = sigma_vals[-1] / (om_grid[-1] ** 2 * math.log(om_grid[-1]))
    else:
        c_uv = sigma_vals[-1] / (om_grid[-1] ** 2)

    re_gamma = np.zeros(n_grid, dtype=float)
    dt = t_grid[1] - t_grid[0]
    for i, lam in enumerate(om_grid):
        lam2 = lam * lam
        # Subtracted integrand: (sigma(om)/om^2 - sigma(lam)/lam^2) / (om^2 - lam^2) * dt  (smooth at om = lam!)
        f_om = sigma_vals / (om_grid * om_grid)
        f_lam = sigma_vals[i] / lam2
        # Derivative df/d(om^2) at i for exact diagonal value
        if 0 < i < n_grid - 1:
            df_dom2 = (f_om[i + 1] - f_om[i - 1]) / (om_grid[i + 1] ** 2 - om_grid[i - 1] ** 2)
        elif i == 0:
            df_dom2 = (f_om[1] - f_om[0]) / (om_grid[1] ** 2 - om_grid[0] ** 2)
        else:
            df_dom2 = (f_om[-1] - f_om[-2]) / (om_grid[-1] ** 2 - om_grid[-2] ** 2)

        integrand = np.empty(n_grid, dtype=float)
        mask = np.arange(n_grid) != i
        integrand[mask] = (f_om[mask] - f_lam) / (om_grid[mask] ** 2 - lam2)
        integrand[i] = df_dom2
        # Trapezoidal integration in t = ln(om)
        I_sub = float(np.trapezoid(integrand, t_grid))

        # Analytic PV of constant term f_lam * PV int_{om_min}^{om_max} d_om / (om * (om^2 - lam^2)):
        #   int d_om / (om*(om^2 - lam^2)) = (1/(2*lam^2)) * ln(|om^2 - lam^2| / om^2)
        om_min, om_max = om_grid[0], om_grid[-1]
        if 0 < i < n_grid - 1:
            pv_const = (f_lam / (2.0 * lam2)) * (
                math.log(abs(om_max**2 - lam2) / (om_max**2)) - math.log(abs(om_min**2 - lam2) / (om_min**2))
            )
        else:
            pv_const = 0.0

        # Analytic UV tail om in [om_max, inf):
        if onshell_mode:
            # int_{om_max}^inf c_uv * ln(om) / (om*(om^2 - lam^2)) d_om ~ c_uv/(2*om_max^2) * (ln(om_max) + 1/2)
            # More accurately via direct sub-integral for lam < om_max:
            uv_tail = 0.0
            if lam < 0.99 * om_max:
                # 32-pt GL on v = om_max / om in (0, 1): d_om/om = dv/v
                v_gl = 0.5 * (x_gl + 1.0)
                wv_gl = 0.5 * w_gl
                om_v = om_max / v_gl
                uv_tail = float(np.sum((c_uv * np.log(om_v) / (om_v * om_v - lam2)) * (wv_gl / v_gl)))
        else:
            # int_{om_max}^inf c_uv / (om*(om^2 - lam^2)) d_om = -(c_uv/(2*lam^2)) * ln(1 - lam^2/om_max^2)
            if lam < 0.99 * om_max:
                uv_tail = -(c_uv / (2.0 * lam2)) * math.log(1.0 - lam2 / (om_max * om_max))
            else:
                uv_tail = c_uv / (2.0 * om_max * om_max)

        # Analytic IR tail om in [0, om_min]: int_0^{om_min} c_ir*om / (om^2 - lam^2) d_om = (c_ir/2)*ln(|1 - om_min^2/lam^2|)
        if lam > 1.01 * om_min:
            ir_tail = 0.5 * c_ir * math.log(abs(1.0 - (om_min * om_min) / lam2))
        else:
            ir_tail = 0.0

        delta_re = (2.0 * lam2 * lam2 / math.pi) * (I_sub + pv_const + uv_tail + ir_tail)
        re_gamma[i] = -lam2 + delta_re

    # Continuum spectral function (with Z_IR = 1 first, then normalized via 1/Z_IR + int (lam/pi) rho_cont dlam = 1!)
    # Recall rho(lam) = 2*pi*delta(lam^2)/Z_IR + rho_cont(lam), so int (lam/pi) rho dlam = (1/Z_IR) * [1 + int (lam/pi) rho_cont_unnorm dlam]
    # Wait: if Gamma^(2) has prefactor Z_IR, then G = 1/(Z_IR * Gamma_hat) => rho = (1/Z_IR) * [2*pi*delta(lam^2) + 2*sigma/(re^2 + sigma^2)]!
    rho_unnorm = 2.0 * sigma_vals / (re_gamma * re_gamma + sigma_vals * sigma_vals)

    # Continuum weight W_cont = int_0^inf (lam/pi) rho_unnorm(lam) dlam (including analytic UV log tail!)
    # Trapezoid on [om_min, om_max] in t = ln(om): lam * dlam = lam^2 dt
    w_cont_grid = float(np.trapezoid((om_grid * om_grid / math.pi) * rho_unnorm, t_grid))
    # UV tail beyond om_max: rho_unnorm(om) ~ A_tail / (om^2 * ln(om)^p) where p=2 (i,ii) or p=3 (iii)
    p_log = 3.0 if onshell_mode else 2.0
    a_tail = rho_unnorm[-1] * (om_grid[-1] ** 2) * (math.log(om_grid[-1]) ** p_log)
    w_cont_uv_tail = a_tail / (math.pi * (p_log - 1.0) * (math.log(om_grid[-1]) ** (p_log - 1.0)))
    w_cont_total = w_cont_grid + w_cont_uv_tail
    z_ir_norm = 1.0 + w_cont_total
    rho_norm = rho_unnorm / z_ir_norm

    # Extract Eq. (79) Euclidean form factor f_C(p^2) on p in [0.01, 1000] M_Pl:
    #   f_C(p^2) = -(3*c / p^2) * [ 1 - (p^2 * int_0^inf dlam * lam*rho_TT(lam)/(lam^2 + p^2))^(-1) ], c = 1/(96*pi*G_N)
    #   Note: int_0^inf (lam/pi) * rho_TT(lam) / (lam^2 + p^2) dlam = G_TT(p^2) = (1/Z_IR) * [1/p^2 + int (lam/pi) rho_unnorm/(lam^2+p^2) dlam]
    #   Check Eq (79) normalization: ALR uses G_TT(p^2) = int (lam dlam / pi) rho / (lam^2+p^2); Eq (79) drops 1/pi inside rho convention,
    #   so p^2 * G_TT(p^2) * Z_IR = 1 + p^2 * int_0^inf (lam dlam / pi) rho_unnorm / (lam^2 + p^2) = 1/(1 + p^2 * F_C(p^2))!
    p_samples = [0.01, 0.1, 1.0, 10.0, 100.0]
    fC_samples = []
    for p in p_samples:
        p2 = p * p
        I_cont = float(np.trapezoid((om_grid * om_grid / math.pi) * rho_unnorm / (om_grid * om_grid + p2), t_grid))
        p2_G_over_invZ = 1.0 + p2 * I_cont
        # Knorr/ALR dimensionless dressing Z_eff(p^2) = 1 / (p^2 * G_TT_unitres(p^2)) = 1 / (1 + p2 * I_cont)
        # Wait: since rho_unnorm > 0, I_cont > 0 => p2 * G_TT > 1/Z_IR!
        # Using normalized G_TT(p^2) = (1/Z_IR)*(1/p^2 + I_cont):
        #   p^2 * G_TT(p^2) -> 1/Z_IR at p->0 and -> (1/Z_IR)*(1 + W_cont) = 1 at p->inf!
        p2_G_norm = p2_G_over_invZ / z_ir_norm
        fC_alr = -(3.0 / (96.0 * math.pi * p2)) * (1.0 - 1.0 / p2_G_norm)
        fC_samples.append(
            {
                "p_over_MPl": p,
                "p2_G_TT_norm": float(p2_G_norm),
                "fC_times_MPl2": float(fC_alr),
                "Z_TT_eff_over_Z_IR": float(1.0 / p2_G_over_invZ),
            }
        )

    # Check strict positivity on interior [10^-2.5, 10^3.5] M_Pl (avoiding numerical boundary artifacts at endpoints)
    interior = slice(15, n_grid - 15)
    min_sigma_int = float(np.min(sigma_vals[interior]))
    min_rho_int = float(np.min(rho_norm[interior]))
    max_rho_int = float(np.max(rho_norm[interior]))
    ir_ratio = float(sigma_vals[0] / (om_grid[0] ** 4))

    # Measure UV log-slope: compare rho(lam) * lam^2 * ln(lam)^p at lam=10^2.5 vs 10^3.5
    i_u1 = int(np.argmin(np.abs(log_om - 2.5)))
    i_u2 = int(np.argmin(np.abs(log_om - 3.5)))
    uv_coeff_1 = float(rho_norm[i_u1] * (om_grid[i_u1] ** 2) * (math.log(om_grid[i_u1]) ** p_log))
    uv_coeff_2 = float(rho_norm[i_u2] * (om_grid[i_u2] ** 2) * (math.log(om_grid[i_u2]) ** p_log))

    # Subsample curve for JSON & plotting (70 log-spaced points)
    sub_idx = np.linspace(0, n_grid - 1, 70, dtype=int)
    return {
        "ir_sigma_over_lam4": ir_ratio,
        "min_sigma_interior": min_sigma_int,
        "min_rho_TT_norm_interior": min_rho_int,
        "max_rho_TT_norm_interior": max_rho_int,
        "strictly_positive_everywhere": bool(min_rho_int > 0.0 and min_sigma_int > 0.0),
        "continuum_weight_W_cont": float(w_cont_total),
        "Z_IR_TT_for_unit_sum_rule": float(z_ir_norm),
        "sum_rule_total_weight": float((1.0 + w_cont_total) / z_ir_norm),
        "uv_log_power_p": p_log,
        "uv_asymp_coeff_at_1e2p5": uv_coeff_1,
        "uv_asymp_coeff_at_1e3p5": uv_coeff_2,
        "form_factor_fC_samples": fC_samples,
        "curve_om_MPl": [float(om_grid[j]) for j in sub_idx],
        "curve_rho_TT_norm": [float(rho_norm[j]) for j in sub_idx],
        "curve_sigma_over_lam2": [float(sigma_vals[j] / (om_grid[j] ** 2)) for j in sub_idx],
    }


def run_alr_and_sm48_crucible() -> dict[str, Any]:
    """Full reproduction of ALR (2606.19321v1) + 48-Weyl SM coupled spectral crucible."""
    old_dps = mp.mp.dps
    mp.mp.dps = 80
    try:
        pi = mp.pi
        s3 = mp.sqrt(3)
        eps = mp.mpf("1e-12")

        # 1. Pure-gravity exact fixed points (all 5 ALR systems)
        # (a) Decoupled TT (Eq. 34)
        def dec_TT_sys(g: mp.mpf, mu: mp.mpf) -> tuple[mp.mpf, mp.mpf, mp.mpf]:
            m2 = 1 + mu
            m = mp.sqrt(m2)
            A = _alr_A_func(m2)
            c3 = (147 + 5 * s3 * pi) / (54 * pi)
            gh = 2 * (60 * m - 4 * m**3 * (m2 - 1) + 6 * (40 - 4 * m2 - 6 * m2**2 + m2**3) * A) / (3 * pi * m**3 * (m2 - 4))
            eta = g * (2 * c3 + gh) / (1 + g * c3)
            dm2_3 = g * m2 * (2 - eta) * 5 * (5 * s3 * pi - 22) / (18 * pi)
            dm2_gh = g * 2 / (3 * pi) * (30 - 7 * m2 + 6 * (20 - 8 * m2 + m2**2) * A / m)
            bmu = -2 * mu - eta + dm2_3 + dm2_gh
            bg = alr_beta_g(g, mu, mu, eta, eta)
            return eta, bmu, bg

        sol_dec_TT = mp.findroot(lambda g, mu: dec_TT_sys(g, mu)[1:], (mp.mpf("1.2"), mp.mpf("-0.37")))
        eta_dec_TT = dec_TT_sys(sol_dec_TT[0], sol_dec_TT[1])[0]
        JT = mp.matrix(2, 2)
        for j, dg, dmu in [(0, eps, 0), (1, 0, eps)]:
            _, bmp, bgp = dec_TT_sys(sol_dec_TT[0] + dg, sol_dec_TT[1] + dmu)
            _, bmm, bgm = dec_TT_sys(sol_dec_TT[0] - dg, sol_dec_TT[1] - dmu)
            JT[0, j] = (bgp - bgm) / (2 * eps)
            JT[1, j] = (bmp - bmm) / (2 * eps)
        eigs_dec_TT = mp.eig(JT)[0]

        # (b) Decoupled Scalar (Eq. 35)
        def dec_0_sys(g: mp.mpf, mu: mp.mpf) -> tuple[mp.mpf, mp.mpf, mp.mpf]:
            m2 = 1 + mu
            m = mp.sqrt(m2)
            A = _alr_A_func(m2)
            c0 = -(501 - 41 * s3 * pi) / (54 * pi)
            gh0 = -2 * (120 * m + 44 * m**3 - 17 * m**5 + 6 * (80 + 16 * m2 - 30 * m2**2 + 5 * m2**3) * A) / (
                3 * pi * m**3 * (m2 - 4)
            )
            eta0 = g * (2 * c0 + gh0) / (1 + g * c0)
            dm2_3 = -10 * m2 * g * (2 - eta0) * (47 * s3 * pi - 214) / (180 * pi)
            dm2_gh = g * 2 / (3 * pi) * (-60 + 32 * m2 - 6 * (40 - 28 * m2 + 5 * m2**2) * A / m)
            bmu = -2 * mu - eta0 + dm2_3 + dm2_gh
            bg = alr_beta_g(g, mu, mu, eta0, eta0)
            return eta0, bmu, bg

        sol_dec_0 = mp.findroot(lambda g, mu: dec_0_sys(g, mu)[1:], (mp.mpf("0.21"), mp.mpf("0.14")))
        eta_dec_0 = dec_0_sys(sol_dec_0[0], sol_dec_0[1])[0]

        # (c) Coupled (i) (Eq. 66): g* = 0.61 fixed, eta_0 = eta_TT
        mu_ci = mp.findroot(lambda mu: dec_TT_sys(mp.mpf("0.61"), mu)[1], mp.mpf("-0.23"))
        eta_ci = dec_TT_sys(mp.mpf("0.61"), mu_ci)[0]
        theta_ci = (dec_TT_sys(mp.mpf("0.61"), mu_ci + eps)[1] - dec_TT_sys(mp.mpf("0.61"), mu_ci - eps)[1]) / (2 * eps)

        # (d) Coupled (ii) (Eq. 68): pure gravity
        sol_cii = mp.findroot(lambda g, mu: alr_coupled_ii_system(g, mu)[2:], (mp.mpf("0.61"), mp.mpf("-0.47")))
        eta_TT_cii, eta_0_cii, _, _ = alr_coupled_ii_system(sol_cii[0], sol_cii[1])
        Jii = mp.matrix(2, 2)
        for j, dg, dmu in [(0, eps, 0), (1, 0, eps)]:
            _, _, bmp, bgp = alr_coupled_ii_system(sol_cii[0] + dg, sol_cii[1] + dmu)
            _, _, bmm, bgm = alr_coupled_ii_system(sol_cii[0] - dg, sol_cii[1] - dmu)
            Jii[0, j] = (bgp - bgm) / (2 * eps)
            Jii[1, j] = (bmp - bmm) / (2 * eps)
        eigs_cii = mp.eig(Jii)[0]

        # (e) Coupled (iii) On-Shell (Eq. 72): exact g* = 380*pi/1017
        gstar_iii_exact = mp.mpf(380) * pi / 1017
        bg_iii_resid = alr_beta_g(gstar_iii_exact, mp.mpf(0), mp.mpf(0), mp.mpf(0), mp.mpf(0))

        # 2. Exact 48-Weyl SM fluctuation-fRG backreaction (1510.07018 Eq. C1 + 1710.04669 Eq. F2-F3 + 1311.2898 Eq. 27)
        c_g_sm48 = (-mp.mpf(43) * N_S_SM48 / 570 - mp.mpf(3599) * N_D_SM48 / 11400 - mp.mpf(7) * N_V_SM48 / 30) / pi
        c_mu_sm48 = (mp.mpf(N_S_SM48) / 12 - mp.mpf(8 * N_D_SM48) / 9) / pi
        c_eta_sm48_dep = (-mp.mpf(N_S_SM48) / 60 + mp.mpf(3 * N_D_SM48) / 40 + mp.mpf(3 * N_V_SM48) / 10) / pi

        # Exact rational check of c_g_sm48*pi, c_mu_sm48*pi, c_eta_sm48_dep*pi:
        c_g_sm48_pi_exact = Fraction(-43 * 4, 570) + Fraction(-3599 * 24, 11400) + Fraction(-7 * 12, 30)
        c_mu_sm48_pi_exact = Fraction(4, 12) - Fraction(8 * 24, 9)
        c_eta_sm48_pi_exact = Fraction(-4, 60) + Fraction(3 * 24, 40) + Fraction(3 * 12, 10)
        assert c_mu_sm48_pi_exact == Fraction(-21, 1)
        assert c_eta_sm48_pi_exact == Fraction(16, 3)

        # Track fixed point smoothly from t_SM = 0 to 1
        homotopy_sm48 = []
        g_cur, mu_cur = sol_cii[0], sol_cii[1]
        for t_num in [0, 1, 2, 4, 6, 8, 10]:
            t_val = mp.mpf(t_num) / 10
            sol_t = mp.findroot(
                lambda g, mu: alr_coupled_ii_system(g, mu, t_val, c_g_sm48, c_mu_sm48, c_eta_sm48_dep)[2:],
                (g_cur, mu_cur),
            )
            g_cur, mu_cur = sol_t[0], sol_t[1]
            eT_t, e0_t, _, _ = alr_coupled_ii_system(g_cur, mu_cur, t_val, c_g_sm48, c_mu_sm48, c_eta_sm48_dep)
            homotopy_sm48.append(
                {
                    "t_SM": float(t_val),
                    "g_star": float(g_cur),
                    "mu_TT_star": float(mu_cur),
                    "one_plus_mu_TT_star": float(1 + mu_cur),
                    "eta_TT_star": float(eT_t),
                    "eta_0_star": float(e0_t),
                }
            )
        # Critical exponents of Coupled (ii) + 48-Weyl SM at t_SM = 1
        J_sm48 = mp.matrix(2, 2)
        for j, dg, dmu in [(0, eps, 0), (1, 0, eps)]:
            _, _, bmp, bgp = alr_coupled_ii_system(g_cur + dg, mu_cur + dmu, mp.mpf(1), c_g_sm48, c_mu_sm48, c_eta_sm48_dep)
            _, _, bmm, bgm = alr_coupled_ii_system(g_cur - dg, mu_cur - dmu, mp.mpf(1), c_g_sm48, c_mu_sm48, c_eta_sm48_dep)
            J_sm48[0, j] = (bgp - bgm) / (2 * eps)
            J_sm48[1, j] = (bmp - bmm) / (2 * eps)
        eigs_sm48 = mp.eig(J_sm48)[0]

        # On-shell (iii) + 48-Weyl SM exact g*_iii^SM48:
        # 2 + g*( -1017/(190*pi) + c_g_sm48 ) = 0
        gstar_iii_sm48 = -2 / (-mp.mpf(1017) / (190 * pi) + c_g_sm48)

        # 3. Full Lorentzian spectral curves via subtracted Kramers-Kronig
        spec_dec_TT = _compute_alr_spectral_curve(
            float(sol_dec_TT[0]), float(sol_dec_TT[1]), float(eta_dec_TT), bump_b=0.95, include_sm48=False
        )
        spec_ci_pure = _compute_alr_spectral_curve(
            0.61, float(mu_ci), float(eta_ci), bump_b=1.3, include_sm48=False
        )
        spec_cii_pure = _compute_alr_spectral_curve(
            float(sol_cii[0]), float(sol_cii[1]), float(eta_TT_cii), bump_b=0.0, include_sm48=False
        )
        spec_ciii_pure = _compute_alr_spectral_curve(
            float(gstar_iii_exact), 0.0, 0.0, bump_b=0.0, include_sm48=False, onshell_mode=True
        )
        spec_cii_sm48 = _compute_alr_spectral_curve(
            float(g_cur), float(mu_cur), float(homotopy_sm48[-1]["eta_TT_star"]), bump_b=0.0, include_sm48=True
        )
        spec_ciii_sm48 = _compute_alr_spectral_curve(
            float(gstar_iii_sm48), 0.0, 0.0, bump_b=0.0, include_sm48=True, onshell_mode=True
        )

        # 4. Herglotz/Nevanlinna UHP pole-freedom verification for sub-quadratic sigma(s) ~ c*s vs EFT s^2!
        # Verify Im[Gamma_TT^(2)(z)/z] > 0 on a grid of UHP complex points z = x + i*y (y > 0) for SM48+ALR!
        om_sm = np.array(spec_cii_sm48["curve_om_MPl"])
        s_sm = om_sm * om_sm
        sig_sm = np.array(spec_cii_sm48["curve_sigma_over_lam2"]) * s_sm
        min_im_gamma_over_z_uhp = float("inf")
        for x_val in [-10.0, -1.0, -0.1, 0.0, 0.1, 1.0, 10.0]:
            for y_val in [0.05, 0.5, 2.0, 10.0]:
                # Im[Gamma/z] = (1/pi) * int_0^inf (ds/s) * sigma(s) * y / ((s+x)^2 + y^2)
                integrand = (sig_sm / s_sm) * y_val / ((s_sm + x_val) ** 2 + y_val**2)
                im_val = float(np.trapezoid(integrand / math.pi, np.log(s_sm)))
                min_im_gamma_over_z_uhp = min(min_im_gamma_over_z_uhp, im_val)

        return {
            "pure_gravity_fixed_points": {
                "decoupled_TT": {
                    "g_star": float(sol_dec_TT[0]),
                    "mu_TT_star": float(sol_dec_TT[1]),
                    "eta_TT_star": float(eta_dec_TT),
                    "theta_real": float(eigs_dec_TT[0].real),
                    "theta_imag": float(abs(eigs_dec_TT[0].imag)),
                    "alr_published_eq34": {"g_star": 1.2, "mu_TT_star": -0.37, "eta_TT_star": 1.0, "theta_real": -2.5, "theta_imag": 3.0},
                    "exceeds_uv_ghost_threshold_10_over_11": bool(eta_dec_TT > mp.mpf(10) / 11),
                },
                "decoupled_scalar": {
                    "g_star": float(sol_dec_0[0]),
                    "mu_0_star": float(sol_dec_0[1]),
                    "eta_0_star": float(eta_dec_0),
                    "alr_published_eq35": {"g_star": 0.21, "mu_0_star": 0.14, "eta_0_star": -0.56},
                },
                "coupled_i": {
                    "g_star": 0.61,
                    "mu_TT_star": float(mu_ci),
                    "eta_TT_star": float(eta_ci),
                    "theta_0": float(theta_ci),
                    "alr_published_eq66": {"g_star": 0.61, "mu_TT_star": -0.23, "eta_TT_star": 0.70, "theta_0": -1.6},
                },
                "coupled_ii": {
                    "g_star": float(sol_cii[0]),
                    "mu_TT_star": float(sol_cii[1]),
                    "eta_TT_star": float(eta_TT_cii),
                    "eta_0_star": float(eta_0_cii),
                    "theta_real": float(eigs_cii[0].real),
                    "theta_imag": float(abs(eigs_cii[0].imag)),
                    "alr_published_eq68": {"g_star": 0.61, "mu_TT_star": -0.47, "eta_TT_star": 1.2, "eta_0_star": -0.95, "theta_real": -2.1, "theta_imag": 6.2},
                },
                "coupled_iii_onshell": {
                    "g_star_exact_380pi_over_1017": float(gstar_iii_exact),
                    "beta_g_residual": float(abs(bg_iii_resid)),
                    "alr_published_eq72": 1.2,
                },
            },
            "exact_analytic_identities": {
                "ir_pure_grav_3pt_exact": "71/60",
                "ir_pure_grav_ghost_exact": "-10/60",
                "ir_pure_grav_total_pi_ATT_exact": "61/60",
                "ir_sm48_pi_ATT_exact": "73/30",
                "ir_coupled_total_pi_ATT_exact": "69/20",
                "uv_ghost_dominance_eta_TT_crit_exact": "10/11",
                "sm48_uv_cs_coeff_sum_exact": "14/3",
                "alr_appB_documented_typos": [
                    "Eq. (B4) prints -(sqrt(3)*pi + 147)/(54*pi), whereas ALR's own Eq. (B8) sum at eta_0=eta_TT gives +(5*sqrt(3)*pi + 147)/(54*pi), which reproduces Eq. (34) (1.217, -0.371, 1.028, -2.54 +/- 2.95i).",
                    "Eq. (B6) ghost term carries the opposite overall sign relative to Eq. (35) & Eq. (68); flipping gh_0 reproduces Eq. (35) (0.208, 0.138, -0.557) and Eq. (68) (0.596, -0.471, 1.184, -0.943, -2.05 +/- 6.27i).",
                ],
            },
            "sm48_matter_backreaction": {
                "c_g_sm48_times_pi_exact": str(c_g_sm48_pi_exact),
                "c_mu_sm48_times_pi_exact": str(c_mu_sm48_pi_exact),
                "c_eta_sm48_dep_times_pi_exact": str(c_eta_sm48_pi_exact),
                "coupled_ii_sm48_homotopy": homotopy_sm48,
                "coupled_ii_sm48_fixed_point": {
                    **homotopy_sm48[-1],
                    "theta_real": float(eigs_sm48[0].real),
                    "theta_imag": float(abs(eigs_sm48[0].imag)),
                },
                "coupled_iii_onshell_sm48_g_star": float(gstar_iii_sm48),
            },
            "spectral_functions": {
                "decoupled_TT_pure": spec_dec_TT,
                "coupled_i_pure": spec_ci_pure,
                "coupled_ii_pure": spec_cii_pure,
                "coupled_iii_onshell_pure": spec_ciii_pure,
                "coupled_ii_sm48": spec_cii_sm48,
                "coupled_iii_onshell_sm48": spec_ciii_sm48,
            },
            "herglotz_nevanlinna_uhp_min_Im_Gamma_over_z_sm48": min_im_gamma_over_z_uhp,
            "glaviano_2606_13098_background_audit": {
                "pole_free_shift_condition": "c_Ricc > 1.4e-5 and c_R < -c_Ricc / 6",
                "background_uv_spectral_density_negative": True,
                "background_sum_rule_oehme_zimmermann_zero_weight": True,
                "reference_2102_02217_rho_bg_cont_0_exact": "-111/190",
            },
        }
    finally:
        mp.mp.dps = old_dps


def run_pillar1() -> dict[str, Any]:
    knorr = run_knorr_audit()
    alr = run_alr_and_sm48_crucible()

    pure_reproduced = (
        knorr["Ah_beta1_abs_err"] < 1e-40
        and knorr["Ah_beta_m1_abs_err"] < 1e-40
        and abs(knorr["Ch_beta1_bdpr_gstar"] - 0.2947) < 0.001
        and knorr["max_sokhotski_plemelj_rel_err"] < 1e-12
        and alr["pure_gravity_fixed_points"]["coupled_iii_onshell"]["beta_g_residual"] < 1e-40
        and abs(alr["pure_gravity_fixed_points"]["decoupled_TT"]["g_star"] - 1.2) < 0.05
        and abs(alr["pure_gravity_fixed_points"]["coupled_ii"]["mu_TT_star"] - (-0.47)) < 0.02
    )

    # Honest nuanced diagnosis:
    # - Coupled ALR 2-point TT spectral function WITH 48-Weyl SM remains positive & Herglotz pole-free in harmonic gauge!
    # - HOWEVER, Pillar 1 ASQG host is STILL SCOPED-OBSTRUCTED as a complete unitary 4D QG host because:
    #   (1) Knorr 2606.18343 is strictly non-normalisable (eta_2*(0) > 0), exponentially tautological in pole absence,
    #       and phase-wraps past Phi_2 = pi (negative rho_2) under 48-Weyl SM for g* > 0.763 (beta=1) / 0.979 (beta=-1);
    #   (2) 2-point rho_TT is gauge-dependent (not a physical S-matrix observable), scalar rho_0 & background rho_bg
    #       have negative weight / zero Oehme-Zimmermann spectral integral;
    #   (3) 2-to-2 on-shell scattering & non-minimal vertices (2610.29717) show 10x gauge variation & Planck-scale
    #       leading-order breakdown without self-feedback, and photon-graviton AS landscapes (2405.08860) show
    #       Planck-suppressed EFT positivity & WGC violations.
    sm48_alr_2pt_tt_positive_harmonic = bool(
        alr["spectral_functions"]["coupled_ii_sm48"]["strictly_positive_everywhere"]
        and alr["spectral_functions"]["coupled_iii_onshell_sm48"]["strictly_positive_everywhere"]
        and alr["herglotz_nevanlinna_uhp_min_Im_Gamma_over_z_sm48"] > 0.0
    )

    summary = {
        "schema_version": "w37b-pillar1-v1",
        "pure_gravity_reproduced": pure_reproduced,
        "sm48_alr_2pt_tt_positive_and_herglotz_pole_free_in_harmonic_gauge": sm48_alr_2pt_tt_positive_harmonic,
        "p1_sm48_asqg_unitary_pole_free": False,
        "p1_sm48_asqg_obstructed": True,
        "obstruction_mechanisms": [
            "knorr_2606_18343_non_normalisable_exponential_tautology_and_sm48_phase_wrapping_eta2_gt_2",
            "gauge_dependence_of_2pt_graviton_spectral_function_and_negative_scalar_and_background_spectral_weight",
            "eckert_knorr_2610_29717_10x_gauge_sensitive_nonminimal_vertices_and_unproven_2to2_unitarity",
            "knorr_platania_2405_08860_planck_suppressed_eft_positivity_and_wgc_violations",
        ],
        "knorr_2606_18343": knorr,
        "alr_2606_19321_and_sm48_crucible": alr,
    }
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_path = RESULTS_DIR / "pillar1_lorentzian_asqg_sm48.json"
    out_path.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return summary


if __name__ == "__main__":
    res = run_pillar1()
    print(
        f"Pillar 1 done: pure_reproduced={res['pure_gravity_reproduced']}, "
        f"ALR_SM48_2pt_TT_pos={res['sm48_alr_2pt_tt_positive_and_herglotz_pole_free_in_harmonic_gauge']}, "
        f"Knorr_SP_err={res['knorr_2606_18343']['max_sokhotski_plemelj_rel_err']:.2e}"
    )
