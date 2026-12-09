"""Full consistent 2-loop RGE engine for Wave 47 Track 3 (W47-DESERT-COMPLETE).

Implements:
  * Exact 2-loop MS-bar RGEs for SM48 + real singlet scalar portal S + arbitrary
    vector-like Dirac fermions (Q, U, D, L, E) + heavy complex scalar doublets
    (Phi_1, Phi_2 for Option N1) or complex flavon sigma + Type-I seesaw Yukawa
    (for Option N2), derived from Luo-Wang-Xiao (hep-ph/0211440 Eqs. 30, 35, 44)
    and cross-checked symbolically against Luo-Xiao (hep-ph/0207271) and Costa
    et al. (arXiv:1411.4048 App. B).
  * Complete 2-loop Pati-Salam SU(4)_C x SU(2)_L x SU(2)_R RGEs including gauge,
    third-family Yukawa, and bidoublet/triplet scalar quartic couplings.
  * Exact 200-bit Arb species-ceiling and Super-K proton-floor calculators.
"""
from __future__ import annotations

import math
from fractions import Fraction as Q
from typing import Any

import numpy as np
from flint import arb, ctx
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, root

PI = math.pi
LOOP = 16.0 * PI * PI
MZ = 91.1876
MP = 2.43536e18
SMG = 3.29e15
TOP = 172.57
TOP_SIGMA = 0.29
HIGGS = 125.20
HIGGS_SIGMA = 0.11
ALPHAS = 0.1180
AE_INV = 127.95
SIN2 = 0.23122
V_EW = 246.22

RTOL = 1e-10
TIGHT = 1e-12

BASE_WEIGHT = 292
ANCHOR_20P5 = Q("3.92231443625155e17")
ANCHOR_100P5 = Q("4.732563972775e16")

SM_B = np.array([41.0 / 10.0, -19.0 / 6.0, -7.0])
SM_B2 = np.array([
    [199.0 / 50.0, 27.0 / 10.0, 44.0 / 5.0],
    [9.0 / 10.0, 35.0 / 6.0, 12.0],
    [11.0 / 10.0, 9.0 / 2.0, -26.0],
])
GAUGE_Y = np.array([
    [17.0 / 10.0, 1.0 / 2.0, 3.0 / 2.0],
    [3.0 / 2.0, 3.0 / 2.0, 1.0 / 2.0],
    [2.0, 2.0, 0.0],
])
Y_G = np.array([
    [17.0 / 20.0, 9.0 / 4.0, 8.0],
    [1.0 / 4.0, 9.0 / 4.0, 8.0],
    [9.0 / 4.0, 9.0 / 4.0, 0.0],
])
SM_ADJOINT = np.array([0.0, 2.0, 3.0])

# Exact 2-loop gauge vacuum-polarization shift matrices for (yt, yb, ytau)
# derived from Luo-Wang-Xiao (hep-ph/0211440 Eq. 35).
# Note: in Wave 46 sm.py:66-70, y2b had +1/90 instead of -1/90, and l2 used
# Dirac-normalized fermion coefficients on Weyl S_2(F) (factor 2 excess).
YUK_SF = np.array([
    [29.0 / 90.0, 1.0 / 2.0, 40.0 / 9.0],
    [-1.0 / 90.0, 1.0 / 2.0, 40.0 / 9.0],
    [11.0 / 10.0, 1.0 / 2.0, 0.0],
])
YUK_SS = np.array([
    [2.0 / 9.0, 1.0 / 2.0, 22.0 / 9.0],
    [7.0 / 180.0, 1.0 / 2.0, 22.0 / 9.0],
    [13.0 / 20.0, 1.0 / 2.0, 0.0],
])

# Vector-like Dirac fermion representations: (color, weak, Y_exact, species_weight)
# Each Dirac pair = 2 * color * weak Weyl fermions => species weight W = 3 * 2 * color * weak.
VL_SPECS: dict[str, tuple[int, int, Q, int]] = {
    "Q": (3, 2, Q(1, 6), 36),
    "D": (3, 1, Q(-1, 3), 18),
    "U": (3, 1, Q(2, 3), 18),
    "L": (1, 2, Q(-1, 2), 12),
    "E": (1, 1, Q(-1), 6),
}


def species_ceiling_exact(weight: int, anchor: Q) -> tuple[float, str]:
    """Compute anchor * sqrt(292 / weight) using 200-bit Arb interval arithmetic."""
    ctx.prec = 200
    a_arb = arb(str(anchor.numerator)) / arb(str(anchor.denominator))
    val = a_arb * (arb(BASE_WEIGHT) / arb(weight)).sqrt()
    mid = float(val.mid())
    return mid, val.str(16)


def species_ceilings(weight: int) -> dict[str, Any]:
    """Return both alpha_max=20.5 and tightened alpha_max=100.5 species ceilings."""
    c20, s20 = species_ceiling_exact(weight, ANCHOR_20P5)
    c100, s100 = species_ceiling_exact(weight, ANCHOR_100P5)
    return {
        "W": int(weight),
        "c_W": str(Q(weight, 120)),
        "ceiling_alpha20p5_GeV": c20,
        "ceiling_alpha20p5_arb": s20,
        "ceiling_alpha100p5_GeV": c100,
        "ceiling_alpha100p5_arb": s100,
    }


def superk_proton_floor(alpha_u: float) -> float:
    """Super-K 90% CL benchmark mediator floor: M_X > 1e16 * (2.4 * (alpha_U/0.04)^2)^(1/4) GeV."""
    return 1e16 * (2.4 * (alpha_u / 0.04) ** 2) ** 0.25


def superk_tau_p_years(m_x: float, alpha_u: float) -> float:
    """Benchmark partial lifetime tau(p -> e+ pi0) = 1e34 yr * (0.04/alpha_U)^2 * (M_X/1e16 GeV)^4."""
    return 1e34 * (0.04 / alpha_u) ** 2 * (m_x / 1e16) ** 4


def matter_shift(
    ferm_list: tuple[tuple[int, int, Q, int], ...] = (),
    scalar_list: tuple[tuple[int, int, Q, int], ...] = (),
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Compute exact 1-loop & 2-loop pure-gauge + vacuum-polarization matter shifts.

    ferm_list: tuples (color, weak, Y_fraction, n_dirac_copies).
    scalar_list: tuples (color, weak, Y_fraction, n_complex_copies).
    Returns (db1, db2, delta_S2_Weyl_F, delta_S2_real_S).
    """
    db = np.zeros(3)
    db2 = np.zeros((3, 3))
    sf = np.zeros(3)
    ss = np.zeros(3)
    for col, wk, yf, nd in ferm_list:
        if nd == 0:
            continue
        cas = np.array([float(Q(3, 5) * yf * yf), 0.75 * (wk == 2), (4.0 / 3.0) * (col == 3)])
        # Total Weyl S_2(F) for nd Dirac pairs = 2 * nd * S_2(1 Weyl rep)
        dyn = np.array([cas[0] * col * wk, col * 0.5 * (wk == 2), wk * 0.5 * (col == 3)]) * (2 * nd)
        db += (2.0 / 3.0) * dyn
        db2 += np.diag((10.0 / 3.0) * SM_ADJOINT * dyn) + 2.0 * np.outer(dyn, cas)
        sf += dyn
    for col, wk, yf, nc in scalar_list:
        if nc == 0:
            continue
        cas = np.array([float(Q(3, 5) * yf * yf), 0.75 * (wk == 2), (4.0 / 3.0) * (col == 3)])
        # Total real S_2(S) for nc complex reps = 2 * nc * S_2(1 complex rep)
        dyn = np.array([cas[0] * col * wk, col * 0.5 * (wk == 2), wk * 0.5 * (col == 3)]) * (2 * nc)
        db += (1.0 / 6.0) * dyn
        db2 += np.diag((1.0 / 3.0) * SM_ADJOINT * dyn) + 2.0 * np.outer(dyn, cas)
        ss += dyn
    return db, db2, sf, ss


def add_shifts(
    s1: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray] | None,
    s2: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray] | None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray] | None:
    if s1 is None:
        return s2
    if s2 is None:
        return s1
    return (s1[0] + s2[0], s1[1] + s2[1], s1[2] + s2[2], s1[3] + s2[3])


def full_2loop_sm_singlet_rhs(
    _t: float,
    x: np.ndarray,
    shift: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray] | None = None,
    portal_active: bool = True,
    extra_yuk_sq: tuple[float, float] = (0.0, 0.0),
    n_active_nu_seesaw: int = 0,
    flavon_active: bool = False,
) -> np.ndarray:
    """Full consistent 2-loop RGEs for SM + real singlet S (+ optional seesaw y_nu, flavon sigma).

    State vector x (length 12):
      [0:3]  g1, g2, g3 (GUT-normalized g1^2 = 5/3 g_Y^2)
      [3:6]  yt, yb, ytau
      [6:9]  lH, lHS, lS  for V = lH |H|^4 + (1/2) lHS |H|^2 S^2 + (1/4) lS S^4
      [9]    y_nu (active Type-I seesaw effective Yukawa trace Tr(Y_nu^dag Y_nu)^(1/2) in Option N2)
      [10]   l_sig (complex flavon self-quartic V >= l_sig |sigma|^4 in Option N2; or heavy doublet l_Phi in N1)
      [11]   l_Hsig (portal V >= l_Hsig |H|^2 |sigma|^2 in Option N2; or heavy doublet portal in N1)

    extra_yuk_sq = (Tr(Y_nu^(Phi)dag Y_nu^(Phi)), Tr(Y_u^(Phi)dag Y_u^(Phi))) for active heavy
    Dirac-leptogenesis doublets Phi_a (enters 2-loop gauge beta via exact Y_4(F)).
    """
    gauge = x[:3]
    yuk = x[3:6]
    lH = x[6]
    lHS = x[7] if portal_active else 0.0
    lS = x[8] if portal_active else 0.0
    ynu = x[9] if n_active_nu_seesaw > 0 else 0.0
    lsig = x[10] if flavon_active else 0.0
    lHsig = x[11] if flavon_active else 0.0

    a, b, c = gs = gauge * gauge
    u, d, e = ys = yuk * yuk
    yn2 = ynu * ynu  # represents Tr(Y_nu^dag Y_nu) when n_active_nu_seesaw > 0
    # Degenerate split across n_active_nu_seesaw modes for Tr((Y_nu^dag Y_nu)^2):
    yn4 = (yn2 * yn2) / max(n_active_nu_seesaw, 1) if n_active_nu_seesaw > 0 else 0.0

    y2 = 3.0 * u + 3.0 * d + e + yn2
    h_tr = 3.0 * u * u + 3.0 * d * d + e * e + yn4
    y4 = (
        (Y_G[0] @ gs) * u
        + (Y_G[1] @ gs) * d
        + 0.75 * (a + b) * e
        + (3.0 / 20.0 * a + 3.0 / 4.0 * b) * yn2
    )
    chi = 2.25 * (h_tr - (2.0 / 3.0) * u * d - (2.0 / 3.0) * e * yn2)

    # 1-loop & 2-loop gauge
    g1_b = SM_B.copy()
    g2_b = SM_B2 @ gs - GAUGE_Y @ ys - np.array([3.0 / 10.0, 1.0 / 2.0, 0.0]) * yn2
    # Heavy Phi_a Yukawa contributions to 2-loop gauge beta (exact Y_4(F)):
    yn_phi_sq, yu_phi_sq = extra_yuk_sq
    if yn_phi_sq > 0.0 or yu_phi_sq > 0.0:
        g2_b = g2_b - np.array([3.0 / 10.0, 1.0 / 2.0, 0.0]) * yn_phi_sq
        g2_b = g2_b - np.array([17.0 / 10.0, 3.0 / 2.0, 2.0]) * yu_phi_sq

    # 1-loop & 2-loop Yukawas (including exact 2-loop scalar anomalous dimension +1/4 lHS^2 + 1/2 lHsig^2)
    y1 = 1.5 * np.array([u - d, d - u, e - yn2]) + y2 - Y_G @ gs
    y_common = -chi + 6.0 * lH * lH + 0.25 * lHS * lHS + 0.5 * lHsig * lHsig + 2.5 * y4
    y2t = (
        1.5 * u * u - 1.25 * u * d + 2.75 * d * d + y2 * (1.25 * d - 2.25 * u) - 12.0 * lH * u
        + (223.0 / 80.0 * a + 135.0 / 16.0 * b + 16.0 * c) * u
        - (43.0 / 80.0 * a - 9.0 / 16.0 * b + 16.0 * c) * d
        + (9.0 / 200.0 + 29.0 / 15.0) * a * a - 9.0 / 20.0 * a * b + 19.0 / 15.0 * a * c
        - 23.0 / 4.0 * b * b + 9.0 * b * c - 108.0 * c * c
    )
    y2b = (
        1.5 * d * d - 1.25 * u * d + 2.75 * u * u + y2 * (1.25 * u - 2.25 * d) - 12.0 * lH * d
        + (187.0 / 80.0 * a + 135.0 / 16.0 * b + 16.0 * c) * d
        - (79.0 / 80.0 * a - 9.0 / 16.0 * b + 16.0 * c) * u
        - (29.0 / 200.0 + 1.0 / 15.0) * a * a - 27.0 / 20.0 * a * b + 31.0 / 15.0 * a * c
        - 23.0 / 4.0 * b * b + 9.0 * b * c - 108.0 * c * c
    )
    y2e = (
        1.5 * e * e - 1.25 * e * yn2 + 2.75 * yn4 + y2 * (1.25 * yn2 - 2.25 * e) - 12.0 * lH * e
        + (387.0 / 80.0 * a + 135.0 / 16.0 * b) * e
        - (111.0 / 80.0 * a - 9.0 / 16.0 * b) * yn2
        + (51.0 / 200.0 + 33.0 / 5.0) * a * a + 27.0 / 20.0 * a * b - 23.0 / 4.0 * b * b
    )
    yuk2 = y_common + np.array([y2t, y2b, y2e])

    # 1-loop & 2-loop Higgs quartic lH (exact SM + real singlet S + complex singlet sigma + seesaw nu)
    lH1 = (
        24.0 * lH * lH + 0.5 * lHS * lHS + lHsig * lHsig
        + (4.0 * y2 - 9.0 / 5.0 * a - 9.0 * b) * lH
        - 2.0 * h_tr + 27.0 / 200.0 * a * a + 9.0 / 20.0 * a * b + 9.0 / 8.0 * b * b
    )
    lH2 = (
        -312.0 * lH ** 3 - 5.0 * lH * lHS * lHS - 2.0 * lHS ** 3
        - 10.0 * lH * lHsig * lHsig - 4.0 * lHsig ** 3
        + (108.0 * b + 108.0 / 5.0 * a - 48.0 * y2) * lH * lH
        + (
            -73.0 / 8.0 * b * b + 117.0 / 20.0 * a * b + 1887.0 / 200.0 * a * a
            + 10.0 * y4 - h_tr - 42.0 * u * d - 14.0 * e * yn2
        ) * lH
        + (
            (497.0 / 8.0 - 24.0) * b ** 3
            - (97.0 / 40.0 + 24.0 / 5.0) * b * b * a
            - (717.0 / 200.0 + 24.0 / 5.0) * b * a * a
            - (531.0 / 1000.0 + 72.0 / 25.0) * a ** 3
        ) / 2.0
        - 32.0 * c * (u * u + d * d)
        - 4.0 / 5.0 * a * (2.0 * u * u - d * d + 3.0 * e * e)
        - 3.0 / 4.0 * b * b * y2
        + a / 2.0 * (
            (63.0 / 5.0 * b - 171.0 / 50.0 * a) * u
            + (27.0 / 5.0 * b + 9.0 / 10.0 * a) * d
            + (33.0 / 5.0 * b - 9.0 / 2.0 * a) * e
            + (3.0 / 5.0 * b - 9.0 / 10.0 * a) * yn2
        )
        + 10.0 * (3.0 * u ** 3 + 3.0 * d ** 3 + e ** 3 + yn4 * yn2)
        - 6.0 * u * d * (u + d) - 2.0 * e * yn2 * (e + yn2)
    )

    # Full 2-loop real singlet portal lHS & self-quartic lS (verified vs LWX Eq. 44 & Costa et al.)
    if portal_active:
        lHS1 = lHS * (12.0 * lH + 4.0 * lHS + 6.0 * lS + 2.0 * y2 - 9.0 / 10.0 * a - 9.0 / 2.0 * b)
        lHS2 = lHS * (
            1671.0 / 400.0 * a * a + 9.0 / 8.0 * a * b - 145.0 / 16.0 * b * b
            + (72.0 / 5.0 * a + 72.0 * b - 24.0 * y2) * lH
            + (3.0 / 5.0 * a + 3.0 * b - 4.0 * y2) * lHS
            + 5.0 * y4 - 9.0 / 2.0 * h_tr - 21.0 * u * d - 7.0 * e * yn2
            - 60.0 * lH * lH - 72.0 * lH * lHS - 21.0 / 2.0 * lHS * lHS
            - 36.0 * lHS * lS - 30.0 * lS * lS - lHsig * lHsig
        )
        lS1 = 18.0 * lS * lS + 2.0 * lHS * lHS
        lS2 = (
            -204.0 * lS ** 3 - 20.0 * lHS * lHS * lS - 8.0 * lHS ** 3
            + (12.0 / 5.0 * a + 12.0 * b - 4.0 * y2) * lHS * lHS
        )
    else:
        lHS1 = lHS2 = lS1 = lS2 = 0.0

    # Full 2-loop active seesaw neutrino Yukawa y_nu (Option N2)
    if n_active_nu_seesaw > 0:
        yn_mode_sq = yn2 / n_active_nu_seesaw
        dy_nu1 = 1.5 * (yn_mode_sq - e) + y2 - (9.0 / 20.0 * a + 9.0 / 4.0 * b)
        dy_nu2 = (
            y_common + 1.5 * yn_mode_sq ** 2 - 1.25 * yn_mode_sq * e + 2.75 * e * e
            + y2 * (1.25 * e - 2.25 * yn_mode_sq) - 12.0 * lH * yn_mode_sq
            + (93.0 / 80.0 * a + 135.0 / 16.0 * b) * yn_mode_sq
            - (183.0 / 80.0 * a - 9.0 / 16.0 * b) * e
            + (35.0 / 200.0 + 3.0 / 10.0) * a * a - 27.0 / 20.0 * a * b - 23.0 / 4.0 * b * b
        )
        dynu_dt = ynu * (dy_nu1 + dy_nu2 / LOOP)
    else:
        dynu_dt = 0.0

    # Full 2-loop complex singlet flavon sigma (N_real=2, Costa et al. 1411.4048 App. B exact)
    if flavon_active:
        lsig1 = 20.0 * lsig * lsig + 2.0 * lHsig * lHsig
        lsig2 = (
            -240.0 * lsig ** 3 - 20.0 * lHsig * lHsig * lsig - 8.0 * lHsig ** 3
            + (12.0 / 5.0 * a + 12.0 * b - 4.0 * y2) * lHsig * lHsig
        )
        lHsig1 = lHsig * (12.0 * lH + 4.0 * lHsig + 8.0 * lsig + 2.0 * y2 - 9.0 / 10.0 * a - 9.0 / 2.0 * b)
        lHsig2 = lHsig * (
            1671.0 / 400.0 * a * a + 9.0 / 8.0 * a * b - 145.0 / 16.0 * b * b
            + (72.0 / 5.0 * a + 72.0 * b - 24.0 * y2) * lH
            + (3.0 / 5.0 * a + 3.0 * b - 4.0 * y2) * lHsig
            + 5.0 * y4 - 9.0 / 2.0 * h_tr - 21.0 * u * d
            - 60.0 * lH * lH - 72.0 * lH * lHsig - 11.0 * lHsig * lHsig
            - 48.0 * lHsig * lsig - 40.0 * lsig * lsig - 0.5 * lHS * lHS
        )
    else:
        lsig1 = lsig2 = lHsig1 = lHsig2 = 0.0

    # Exact 2-loop extra-matter gauge & vacuum-polarization shifts
    if shift is not None:
        db, db2, sf, ss = shift
        g1_b = g1_b + db
        g2_b = g2_b + db2 @ gs
        yuk2 = yuk2 + YUK_SF @ (sf * gs * gs) + YUK_SS @ (ss * gs * gs)
        s1f, s2f, _ = sf
        s1s, s2s, _ = ss
        lH2 += ((s1f + 11.0 / 20.0 * s1s) * a * a + (5.0 * s2f + 11.0 / 4.0 * s2s) * b * b) * lH
        lH2 -= (
            (6.0 / 25.0 * a ** 3 + 2.0 / 5.0 * a * a * b) * s1f
            + (2.0 * b ** 3 + 2.0 / 5.0 * a * b * b) * s2f
            + (21.0 / 200.0 * a ** 3 + 7.0 / 40.0 * a * a * b) * s1s
            + (7.0 / 8.0 * b ** 3 + 7.0 / 40.0 * a * b * b) * s2s
        )
        if portal_active:
            lHS2 += ((0.5 * s1f + 11.0 / 40.0 * s1s) * a * a + (2.5 * s2f + 11.0 / 8.0 * s2s) * b * b) * lHS
        if flavon_active:
            lHsig2 += ((0.5 * s1f + 11.0 / 40.0 * s1s) * a * a + (2.5 * s2f + 11.0 / 8.0 * s2s) * b * b) * lHsig

    return np.array([
        gauge[0] * a * (g1_b[0] + g2_b[0] / LOOP),
        gauge[1] * b * (g1_b[1] + g2_b[1] / LOOP),
        gauge[2] * c * (g1_b[2] + g2_b[2] / LOOP),
        yuk[0] * (y1[0] + yuk2[0] / LOOP),
        yuk[1] * (y1[1] + yuk2[1] / LOOP),
        yuk[2] * (y1[2] + yuk2[2] / LOOP),
        lH1 + lH2 / LOOP,
        lHS1 + lHS2 / LOOP,
        lS1 + lS2 / LOOP,
        dynu_dt,
        lsig1 + lsig2 / LOOP,
        lHsig1 + lHsig2 / LOOP,
    ]) / LOOP


def integrate_stage(
    rhs,
    t_lo: float,
    t_hi: float,
    y0: np.ndarray,
    rtol: float = RTOL,
    stop: bool = True,
):
    """Integrate one RGE segment with DOP853 and optional perturbativity event."""
    def cutoff(_t, v):
        max_alpha = float(np.max(v[:3] ** 2)) / (4.0 * PI)
        max_yuk2 = float(max(np.max(v[3:6] ** 2), v[9] ** 2))
        max_quart = float(max(np.max(np.abs(v[6:9])), np.max(np.abs(v[10:12]))))
        return min(1.0 - max_alpha, 4.0 * PI - max_yuk2, 4.0 * PI - max_quart)

    cutoff.terminal = True
    cutoff.direction = -1
    sol = solve_ivp(
        rhs,
        (t_lo, t_hi),
        y0,
        method="DOP853",
        rtol=rtol,
        atol=rtol / 100.0,
        max_step=0.5,
        dense_output=True,
        events=cutoff if stop else None,
    )
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol


def initial_sm(sigma: int = 0, higgs_sigma: int = 0, rtol: float = RTOL) -> tuple[float, np.ndarray]:
    """Match g1, g2 at MZ and g3, yt, yb, ytau, lH at Mt using Buttazzo et al. fits."""
    mt = TOP + TOP_SIGMA * sigma
    mh = HIGGS + HIGGS_SIGMA * higgs_sigma
    das = (ALPHAS - 0.1184) / 0.0007
    yt = 0.93690 + 0.00556 * (mt - 173.34) - 0.00042 * das
    lam = 0.12604 + 0.00206 * (mh - 125.15) - 0.00004 * (mt - 173.34)
    g3 = 1.1666 + 0.00314 * das - 0.00046 * (mt - 173.34)
    target = np.sqrt(4.0 * PI / AE_INV * np.array([5.0 / (3.0 * (1.0 - SIN2)), 1.0 / SIN2]))
    tail = np.array([g3, yt, 0.0156, 0.0100, lam, 0.0, 0.0, 0.0, 0.0, 0.0])

    def residual(g12: np.ndarray) -> np.ndarray:
        sol = integrate_stage(
            lambda t, y: full_2loop_sm_singlet_rhs(t, y, None, False),
            math.log(mt),
            math.log(MZ),
            np.r_[g12, tail],
            rtol=rtol,
            stop=False,
        )
        return sol.y[:2, -1] - target

    fit = root(residual, target, tol=1e-12)
    if np.max(np.abs(residual(fit.x))) > 1e-12:
        raise RuntimeError(f"SM matching failed: {fit.message}")
    return mt, np.r_[fit.x, tail]


def sm_baseline_flow(sigma: int = 0, higgs_sigma: int = 0, rtol: float = RTOL):
    mt, x0 = initial_sm(sigma, higgs_sigma, rtol)
    sol = integrate_stage(
        lambda t, y: full_2loop_sm_singlet_rhs(t, y, None, False),
        math.log(mt),
        math.log(MP),
        x0,
        rtol=rtol,
        stop=False,
    )
    return mt, sol


def find_roots(fn, lo: float, hi: float, spacing: float = 0.25) -> list[float]:
    grid = np.linspace(lo, hi, 2 + int(abs(hi - lo) / spacing))
    vals = [float(fn(t)) for t in grid]
    out: list[float] = []
    for i, (left, right) in enumerate(zip(grid, grid[1:])):
        if vals[i] == 0.0:
            out.append(float(left))
        elif vals[i] * vals[i + 1] < 0.0:
            out.append(float(brentq(fn, left, right, xtol=1e-12)))
    return out


# ---------------------------------------------------------------------------
# Complete 2-Loop Pati-Salam SU(4)_C x SU(2)_L x SU(2)_R Engine (Pillar C1-b)
# ---------------------------------------------------------------------------
PS_ADJ = np.array([4.0, 2.0, 2.0])


def ps_gauge_coeffs(
    scalars: list[tuple[list[float], list[float], int]],
) -> tuple[np.ndarray, np.ndarray, int, np.ndarray]:
    """Compute exact 1-loop & 2-loop gauge beta coefficients for G_422 + 3 chiral families + scalars."""
    b1 = (-11.0 / 3.0) * PS_ADJ
    b2 = np.diag((-34.0 / 3.0) * PS_ADJ ** 2)
    # 3 chiral generations: F_L = (4, 2, 1) and F_R^c = (4bar, 1, 2)
    for cas_l, dyn_l in [([15.0 / 8.0, 3.0 / 4.0, 0.0], [3.0, 6.0, 0.0]),
                         ([15.0 / 8.0, 0.0, 3.0 / 4.0], [3.0, 0.0, 6.0])]:
        cas = np.array(cas_l, dtype=float)
        dyn = np.array(dyn_l, dtype=float)
        b1 += (2.0 / 3.0) * dyn
        b2 += np.diag((10.0 / 3.0) * PS_ADJ * dyn) + 2.0 * np.outer(dyn, cas)
    n_real = 0
    s_tot = np.zeros(3)
    for cas_l, dyn_l, nr in scalars:
        cas = np.array(cas_l, dtype=float)
        dyn = np.array(dyn_l, dtype=float)
        b1 += (1.0 / 6.0) * dyn
        b2 += np.diag((1.0 / 3.0) * PS_ADJ * dyn) + 2.0 * np.outer(dyn, cas)
        n_real += nr
        s_tot += dyn
    return b1, b2, n_real, s_tot


def ps_full_2loop_rhs(
    _t: float,
    x: np.ndarray,
    b1: np.ndarray,
    b2: np.ndarray,
    s_tot: np.ndarray,
    n_delta_real: int = 60,
    n_phi_real: int = 4,
    c2_delta: tuple[float, float, float] = (4.5, 0.0, 2.0),
) -> np.ndarray:
    """Complete 2-loop Pati-Salam RGEs for (g4, gL, gR, yF, lPhi, lDel, lPD).

    Tracks the bidoublet Phi (n_phi_real=4 or 8), symmetry-breaking multiplet
    Delta_R (60 real) or chi_R (16 real), and their portal quartic lPD at full 2-loop.
    """
    g4, gL, gR, yF, lP, lD, lPD = x
    gs = np.array([g4 * g4, gL * gL, gR * gR])
    a4, aL, aR = gs
    yf2 = yF * yF

    # 1-loop & 2-loop gauge
    dg1 = b1
    dg2 = b2 @ gs - np.array([4.0, 4.0, 4.0]) * yf2

    # 1-loop & 2-loop unified third-generation Yukawa yF
    dy1 = 8.0 * yf2 - 45.0 / 4.0 * a4 - 9.0 / 4.0 * aL - 9.0 / 4.0 * aR

    def _yg4(cL: float, cR: float, cH: float, cG: float, sf: float, ss: float) -> float:
        return (
            -1.5 * (cL * cL + cR * cR) + 6.0 * cH * (cL + cR) - 10.5 * cH * cH
            + (-97.0 / 6.0 * cG + 5.0 / 3.0 * sf + 11.0 / 12.0 * ss) * (cL + cR)
            + (49.0 / 4.0 * cG - sf - 0.25 * ss) * cH
        )

    g4_4 = _yg4(15.0 / 8.0, 15.0 / 8.0, 0.0, 4.0, 6.0, float(s_tot[0]))
    g4_L = _yg4(0.75, 0.0, 0.75, 2.0, 6.0, float(s_tot[1]))
    g4_R = _yg4(0.0, 0.75, 0.75, 2.0, 6.0, float(s_tot[2]))
    g4_mix = (405.0 / 32.0) * a4 * (aL + aR) - (81.0 / 16.0) * aL * aR
    dy2 = (
        -21.5 * yf2 * yf2 - 12.0 * lP * yf2 + 6.0 * lP * lP + (n_delta_real / 4.0) * lPD * lPD
        + (45.0 * a4 + 135.0 / 8.0 * (aL + aR)) * yf2
        + g4_4 * a4 * a4 + g4_L * aL * aL + g4_R * aR * aR + g4_mix
    )

    # Scalar quartics in O(N_Phi) x O(N_Del) + exact gauge Casimir & Yukawa couplings
    c4D, cLD, cRD = c2_delta
    cD_sq = c4D * a4 + cLD * aL + cRD * aR
    cP_sq = 0.75 * aL + 0.75 * aR

    dlP1 = (
        2.0 * (n_phi_real + 8) * lP * lP + (n_delta_real / 2.0) * lPD * lPD
        + (32.0 * yf2 - 12.0 * cP_sq) * lP - 16.0 * yf2 * yf2
        + 9.0 / 8.0 * (aL * aL + aR * aR) + 3.0 / 4.0 * aL * aR
    )
    cL_l = -(35.0 / 3.0 * 2.0 - 10.0 / 3.0 * 3.0 - 11.0 / 12.0 * float(s_tot[1])) * 3.0 + 27.0 / 8.0 + 99.0 / 4.0
    cR_l = -(35.0 / 3.0 * 2.0 - 10.0 / 3.0 * 3.0 - 11.0 / 12.0 * float(s_tot[2])) * 3.0 + 27.0 / 8.0 + 99.0 / 4.0
    dlP2 = (
        -12.0 * (3 * n_phi_real + 14) * lP ** 3
        - 5.0 * n_delta_real * lP * lPD * lPD - 2.0 * n_delta_real * lPD ** 3
        + (108.0 * (aL + aR) - 384.0 * yf2) * lP * lP
        + (n_delta_real * cD_sq) * lPD * lPD
        + (
            cL_l * aL * aL + cR_l * aR * aR + 117.0 / 12.0 * aL * aR
            + (10.0 * 45.0 / 4.0 * a4 + 10.0 * 9.0 / 4.0 * (aL + aR)) * yf2
            - 50.0 * yf2 * yf2
        ) * lP
        + 80.0 * yf2 ** 3 - 90.0 * a4 * yf2 * yf2
    )

    # Symmetry-breaking scalar Delta_R / chi_R quartic
    # Gauge A_Del lower-bound invariant 3 A_{Del} = 3*(2/3 * c4D^2/15...):
    # For Delta_R(10bar, 1, 3): 27/2 a4^2 + 6 aR^2 + 18 a4 aR; for chi_R(4,1,2): 45/16 a4^2 + 9/8 aR^2 + 45/16 a4 aR
    if n_delta_real == 60:
        a_del_g4 = 27.0 / 2.0 * a4 * a4 + 6.0 * aR * aR + 18.0 * a4 * aR
        a_pd_g4 = 9.0 / 2.0 * aR * aR
    else:
        a_del_g4 = 45.0 / 16.0 * a4 * a4 + 9.0 / 8.0 * aR * aR + 45.0 / 16.0 * a4 * aR
        a_pd_g4 = 9.0 / 8.0 * aR * aR

    dlD1 = (
        2.0 * (n_delta_real + 8) * lD * lD + (n_phi_real / 2.0) * lPD * lPD
        - 12.0 * cD_sq * lD + a_del_g4
    )
    dlD2 = (
        -12.0 * (3 * n_delta_real + 14) * lD ** 3
        - 5.0 * n_phi_real * lD * lPD * lPD - 2.0 * n_phi_real * lPD ** 3
        + (144.0 * cD_sq) * lD * lD + (n_phi_real * 4.0 * cP_sq - 32.0 * yf2) * lPD * lPD
    )

    dlPD1 = lPD * (
        2.0 * (n_phi_real + 2) * lP + 2.0 * (n_delta_real + 2) * lD + 4.0 * lPD
        + 16.0 * yf2 - 6.0 * cP_sq - 6.0 * cD_sq
    ) + a_pd_g4
    dlPD2 = lPD * (
        -10.0 * (n_phi_real + 2) * lP * lP - 10.0 * (n_delta_real + 2) * lD * lD
        - 12.0 * (n_phi_real + 2) * lP * lPD - 6.0 * (n_delta_real + 2) * lD * lPD
        - (n_phi_real + n_delta_real + 6) * lPD * lPD
        + (72.0 * (aL + aR) - 192.0 * yf2) * lP + (120.0 * cD_sq) * lD
    )

    return np.array([
        g4 * a4 * (dg1[0] + dg2[0] / LOOP),
        gL * aL * (dg1[1] + dg2[1] / LOOP),
        gR * aR * (dg1[2] + dg2[2] / LOOP),
        yF * (dy1 + dy2 / LOOP),
        dlP1 + dlP2 / LOOP,
        dlD1 + dlD2 / LOOP,
        dlPD1 + dlPD2 / LOOP,
    ]) / LOOP
