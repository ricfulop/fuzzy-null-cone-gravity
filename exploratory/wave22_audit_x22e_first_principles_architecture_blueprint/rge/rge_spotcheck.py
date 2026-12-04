"""Independent spot-check of the tan(beta) = 1 Higgs matching scales.

Audit X22E, written from the sources without importing or copying the
22E pillar1 code.  Conventions and sources (all read through alphaXiv):

* SM: Buttazzo et al., arXiv:1307.3536.  V = -m^2|H|^2/2 + lambda|H|^4, so
  m_h^2 = 2 lambda v^2 with v = 246 GeV.  Couplings are evolved as squares
  in s = ln(mu^2), exactly in the form of App. B, Eqs. (96)-(103): two loops
  by default, with the printed three-loop (and four-loop g3) terms as an
  optional truncation check.  Weak-scale inputs are the NNLO fits of
  Eqs. (55), (57)-(60), including the M_W dependence.
* Split SUSY region: Giudice-Romanino, arXiv:hep-ph/0406088, App. Eqs.
  (39)-(42) two-loop gauge, (47)-(51) one-loop Yukawa, (56)-(60) one-loop
  gaugino couplings and (68) one-loop quartic, with the SM two-loop top and
  quartic pieces of 1307.3536 added (a hybrid; full two-loop split RGEs are
  in Binger hep-ph/0408240 and are not reproduced here).
* Matching: Bagnaschi-Giudice-Slavich-Strumia, arXiv:1407.4081, Eqs. (3),
  (9), (10) [heavy-Higgs sin^2 4beta term], (11) [degenerate limit, all
  loop functions = 1], (14), (25)-(26) and (35).  1407.4081 normalizes the
  quartic as lambda_BGSS = 2 lambda used here; every BGSS threshold is
  divided by two before use.
* MSSM above M_S: two-loop gauge and one-loop third-family Yukawas,
  hep-ph/0406088 Eqs. (43)-(44), (52)-(55); MS-bar to DR-bar gauge shift
  from 1407.4081 Eqs. (19)-(21) at a common mass (C = 0, 2, 3 over 12 pi).

Numerical only: nothing here is a certificate.  Run from any directory:
    python3 rge_spotcheck.py
It writes rge_spotcheck_results.json next to this file.
"""
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, root

L = (4 * math.pi) ** 2
RTOL, ATOL = 1e-11, 1e-14
M_SPLIT = 1000.0
MU_TOP = 2.4e18

# Input sets (pole masses in GeV).  'X22E' is the set 22E froze in its
# amendments; 'PDG2024' is the 2024 Review of Particle Physics central set as
# recalled by the auditor (not re-verified through a tool); 'BGSS2014' is the
# Table 2 set of 1307.3536 that 1407.4081 used, for the published comparison.
INPUTS = {
    "X22E": {"mt": 172.57, "alphas": 0.1180, "mh": 125.10, "mw": 80.384},
    "PDG2024": {"mt": 172.57, "alphas": 0.1180, "mh": 125.20, "mw": 80.3692},
    "BGSS2014": {"mt": 173.34, "alphas": 0.1184, "mh": 125.15, "mw": 80.384},
}
SIGMAS = {"mt_22E": 0.58, "mt_PDG2024": 0.29, "alphas": 0.0009,
          "mh_22E": 0.14, "mh_PDG2024": 0.11}
# Running b and tau Yukawas at mu = M_t from m_b(m_b) = 4.18 GeV run to
# m_b(M_t) ~ 2.73 GeV and M_tau = 1.777 GeV; both are negligible here.
YB_MT = math.sqrt(2) * 2.73 / 246.22
YTAU_MT = math.sqrt(2) * 1.777 / 246.22


def weak_scale(mt, alphas, mh, mw, yt_shift=0.0):
    """1307.3536 Eqs. (55), (57)-(60) at mu = M_t, returned as squares."""
    dm = mt - 173.34
    da = (alphas - 0.1184) / 0.0007
    dw = (mw - 80.384) / 0.014
    lam = 0.12604 + 0.00206 * (mh - 125.15) - 0.00004 * dm
    yt = 0.93690 + 0.00556 * dm - 0.00042 * da + yt_shift
    g3 = 1.1666 + 0.00314 * da - 0.00046 * dm
    g2 = 0.64779 + 0.00004 * dm + 0.00011 * dw
    gy = 0.35830 + 0.00011 * dm - 0.00020 * dw
    g1sq = 5.0 / 3.0 * gy * gy
    return np.array([g1sq, g2 * g2, g3 * g3, yt * yt, YB_MT ** 2, YTAU_MT ** 2, lam])


def sm_two_loop_pieces(x):
    """Two-loop brackets of 1307.3536 Eqs. (96)-(103), d/d ln mu^2."""
    G1, G2, G3, T, Bq, E, lam = x
    g1 = 44 / 5 * G3 + 27 / 10 * G2 + 199 / 50 * G1 - 17 / 10 * T - Bq / 2 - 3 / 2 * E
    g2 = 12 * G3 + 35 / 6 * G2 + 9 / 10 * G1 - 3 / 2 * T - 3 / 2 * Bq - E / 2
    g3 = -26 * G3 + 9 / 2 * G2 + 11 / 10 * G1 - 2 * T - 2 * Bq
    l2 = (lam ** 2 * (-156 * lam - 72 * T - 72 * Bq - 24 * E + 54 * G2 + 54 / 5 * G1)
          + lam * T * (-3 / 2 * T - 21 * Bq + 40 * G3 + 45 / 4 * G2 + 17 / 4 * G1)
          + lam * Bq * (-3 / 2 * Bq + 40 * G3 + 45 / 4 * G2 + 5 / 4 * G1)
          + lam * E * (-E / 2 + 15 / 4 * G2 + 15 / 4 * G1)
          + lam * (-73 / 16 * G2 ** 2 + 1887 / 400 * G1 ** 2 + 117 / 40 * G2 * G1)
          + T * T * (15 * T - 3 * Bq - 16 * G3 - 4 / 5 * G1)
          + T * (-9 / 8 * G2 ** 2 - 171 / 200 * G1 ** 2 + 63 / 20 * G2 * G1)
          + Bq * Bq * (-3 * T + 15 * Bq - 16 * G3 + 2 / 5 * G1)
          + Bq * (-9 / 8 * G2 ** 2 + 9 / 40 * G1 ** 2 + 27 / 20 * G2 * G1)
          + E * E * (5 * E - 6 / 5 * G1)
          + E * (-3 / 8 * G2 ** 2 - 9 / 8 * G1 ** 2 + 33 / 20 * G2 * G1)
          + 305 / 32 * G2 ** 3 - 3411 / 4000 * G1 ** 3
          - 289 / 160 * G2 ** 2 * G1 - 1677 / 800 * G2 * G1 ** 2)
    t2 = (T * (-12 * T - 11 / 4 * Bq - 9 / 4 * E - 12 * lam + 36 * G3 + 225 / 16 * G2 + 393 / 80 * G1)
          + Bq * (-Bq / 4 + 5 / 4 * E + 4 * G3 + 99 / 16 * G2 + 7 / 80 * G1)
          + E * (-9 / 4 * E + 15 / 8 * G2 + 15 / 8 * G1)
          + 6 * lam ** 2 - 108 * G3 ** 2 - 23 / 4 * G2 ** 2 + 1187 / 600 * G1 ** 2
          + 9 * G3 * G2 + 19 / 15 * G3 * G1 - 9 / 20 * G2 * G1)
    b2 = (T * (-T / 4 - 11 / 4 * Bq + 5 / 4 * E + 4 * G3 + 99 / 16 * G2 + 91 / 80 * G1)
          + Bq * (-12 * Bq - 9 / 4 * E - 12 * lam + 36 * G3 + 225 / 16 * G2 + 237 / 80 * G1)
          + E * (-9 / 4 * E + 15 / 8 * G2 + 15 / 8 * G1)
          + 6 * lam ** 2 - 108 * G3 ** 2 - 23 / 4 * G2 ** 2 - 127 / 600 * G1 ** 2
          + 9 * G3 * G2 + 31 / 15 * G3 * G1 - 27 / 20 * G2 * G1)
    e2 = (6 * lam ** 2 - 23 / 4 * G2 ** 2 + 1371 / 200 * G1 ** 2 + 27 / 20 * G2 * G1
          + T * (-27 / 4 * T + 3 / 2 * Bq - 27 / 4 * E + 20 * G3 + 45 / 8 * G2 + 17 / 8 * G1)
          + Bq * (-27 / 4 * Bq - 27 / 4 * E + 20 * G3 + 45 / 8 * G2 + 5 / 8 * G1)
          + E * (-3 * E - 12 * lam + 165 / 16 * G2 + 537 / 80 * G1))
    return g1, g2, g3, t2, b2, e2, l2


def sm_three_loop_pieces(x):
    """Three-loop brackets of 1307.3536 Eqs. (96)-(99), (101); four-loop g3."""
    G1, G2, G3, T, Bq, E, lam = x
    g1 = (T * (189 / 16 * T - 29 / 5 * G3 - 471 / 32 * G2 - 2827 / 800 * G1)
          + lam * (-9 / 5 * lam + 9 / 10 * G2 + 27 / 50 * G1)
          + 297 / 5 * G3 ** 2 + 789 / 64 * G2 ** 2 - 388613 / 24000 * G1 ** 2
          - 3 / 5 * G3 * G2 - 137 / 75 * G3 * G1 + 123 / 160 * G2 * G1)
    g2 = (T * (147 / 16 * T - 7 * G3 - 729 / 32 * G2 - 593 / 160 * G1)
          + lam * (-3 * lam + 3 / 2 * G2 + 3 / 10 * G1)
          + 81 * G3 ** 2 + 324953 / 1728 * G2 ** 2 - 5597 / 1600 * G1 ** 2
          + 39 * G3 * G2 - G3 * G1 / 5 + 873 / 160 * G2 * G1)
    g3 = (T * (15 * T - 40 * G3 - 93 / 8 * G2 - 101 / 40 * G1)
          + 65 / 2 * G3 ** 2 + 109 / 8 * G2 ** 2 - 523 / 120 * G1 ** 2
          + 21 * G3 * G2 + 77 / 15 * G3 * G1 - 3 / 40 * G2 * G1)
    l3 = (lam ** 3 * (6011.35 * lam + 873 * T - 387.452 * G2 - 77.490 * G1)
          + lam ** 2 * T * (1768.26 * T + 160.77 * G3 - 359.539 * G2 - 63.869 * G1)
          + lam ** 2 * (-790.28 * G2 ** 2 - 185.532 * G1 ** 2 - 316.64 * G2 * G1)
          + lam * T ** 2 * (-223.382 * T - 662.866 * G3 - 5.470 * G2 - 21.015 * G1)
          + lam * T * (356.968 * G3 ** 2 - 319.664 * G2 ** 2 - 74.8599 * G1 ** 2
                       + 15.1443 * G3 * G2 + 17.454 * G3 * G1 + 5.615 * G2 * G1)
          + lam * G2 ** 2 * (-57.144 * G3 + 865.483 * G2 + 79.638 * G1)
          + lam * G1 ** 2 * (-8.381 * G3 + 61.753 * G2 + 28.168 * G1)
          + T ** 3 * (-243.149 * T + 250.494 * G3 + 74.138 * G2 + 33.930 * G1)
          + T ** 2 * (-50.201 * G3 ** 2 + 15.884 * G2 ** 2 + 15.948 * G1 ** 2
                      + 13.349 * G3 * G2 + 17.570 * G3 * G1 - 70.356 * G2 * G1)
          + T * G3 * (16.464 * G2 ** 2 + 1.016 * G1 ** 2 + 11.386 * G2 * G1)
          + T * G2 ** 2 * (62.500 * G2 + 13.041 * G1)
          + T * G1 ** 2 * (10.627 * G2 + 11.117 * G1)
          + G3 * (7.536 * G2 ** 3 + 0.663 * G1 ** 3 + 1.507 * G2 ** 2 * G1 + 1.105 * G2 * G1 ** 2)
          - 114.091 * G2 ** 4 - 1.508 * G1 ** 4 - 37.889 * G2 ** 3 * G1
          + 6.500 * G2 ** 2 * G1 ** 2 - 1.543 * G2 * G1 ** 3)
    t3 = (T ** 2 * (58.6028 * T + 198 * lam - 157 * G3 - 1593 / 16 * G2 - 2437 / 80 * G1)
          + lam * T * (15 / 4 * lam + 16 * G3 - 135 / 2 * G2 - 127 / 10 * G1)
          + T * (363.764 * G3 ** 2 + 16.990 * G2 ** 2 - 24.422 * G1 ** 2
                 + 48.370 * G3 * G2 + 18.074 * G3 * G1 + 34.829 * G2 * G1)
          + lam ** 2 * (-36 * lam + 45 * G2 + 9 * G1)
          + lam * (-171 / 16 * G2 ** 2 - 1089 / 400 * G1 ** 2 + 117 / 40 * G2 * G1)
          - 619.35 * G3 ** 3 + 169.829 * G2 ** 3 + 16.099 * G1 ** 3
          + 73.654 * G3 ** 2 * G2 - 15.096 * G3 ** 2 * G1 - 21.072 * G3 * G2 ** 2
          - 22.319 * G3 * G1 ** 2 - 321 / 20 * G3 * G2 * G1
          - 4.743 * G2 ** 2 * G1 - 4.442 * G2 * G1 ** 2)
    return g1, g2, g3, t3, l3


def beta_sm(x, loops):
    G1, G2, G3, T, Bq, E, lam = x
    g1, g2, g3, t2, b2, e2, l2 = sm_two_loop_pieces(x)
    dG1 = G1 * G1 / L * (41 / 10 + g1 / L)
    dG2 = G2 * G2 / L * (-19 / 6 + g2 / L)
    dG3 = G3 * G3 / L * (-7 + g3 / L)
    t1 = 9 / 2 * T + 3 / 2 * Bq + E - 8 * G3 - 9 / 4 * G2 - 17 / 20 * G1
    b1 = 3 / 2 * T + 9 / 2 * Bq + E - 8 * G3 - 9 / 4 * G2 - G1 / 4
    e1 = 3 * T + 3 * Bq + 5 / 2 * E - 9 / 4 * G2 - 9 / 4 * G1
    l1 = (lam * (12 * lam + 6 * T + 6 * Bq + 2 * E - 9 / 2 * G2 - 9 / 10 * G1)
          - 3 * T * T - 3 * Bq * Bq - E * E + 9 / 16 * G2 ** 2 + 27 / 400 * G1 ** 2 + 9 / 40 * G2 * G1)
    dT = T / L * (t1 + t2 / L)
    dB = Bq / L * (b1 + b2 / L)
    dE = E / L * (e1 + e2 / L)
    dl = (l1 + l2 / L) / L
    if loops >= 3:
        h1, h2, h3, t3, l3 = sm_three_loop_pieces(x)
        dG1 += G1 * G1 * h1 / L ** 3
        dG2 += G2 * G2 * h2 / L ** 3
        dG3 += G3 * G3 * h3 / L ** 3 + G3 ** 5 * (-2472.28) / L ** 4
        dT += T * t3 / L ** 3
        dl += l3 / L ** 3
    return np.array([dG1, dG2, dG3, dT, dB, dE, dl])


B_SPLIT = np.array([[104 / 25, 18 / 5, 44 / 5], [6 / 5, 106 / 3, 12], [11 / 10, 9 / 2, 22]])
b_SPLIT = np.array([9 / 2, -7 / 6, -5])
D_U, D_D, D_E = np.array([17 / 10, 3 / 2, 2]), np.array([1 / 2, 3 / 2, 2]), np.array([3 / 2, 1 / 2, 0])
D_W, D_B = np.array([9 / 20, 11 / 4, 0]), np.array([3 / 20, 1 / 4, 0])


def beta_split(y, sm_two_loop=True):
    """State y = (g1^2, g2^2, g3^2, yt^2, yb^2, ytau^2, lambda, g'u, g'd, gu, gd)."""
    G = y[:3]
    G1, G2, G3 = G
    T, Bq, E, lam = y[3:7]
    p, q, r, s = y[7:]
    P, Q, R, S = p * p, q * q, r * r, s * s
    dG = G * G / L * (b_SPLIT + (B_SPLIT @ G - D_U * T - D_D * Bq - D_E * E
                                 - D_W * (R + S) - D_B * (P + Q)) / L)
    trace = 3 * T + 3 * Bq + E + 3 / 2 * (R + S) + 1 / 2 * (P + Q)
    # GR Eqs. (47)-(51): (4pi)^2 d ln h/dt; d h^2/ds = h^2 (d ln h/dt).
    lt = -3 * (17 / 60 * G1 + 3 / 4 * G2 + 8 / 3 * G3) + 3 / 2 * T - 3 / 2 * Bq + trace
    lb = -3 * (1 / 12 * G1 + 3 / 4 * G2 + 8 / 3 * G3) - 3 / 2 * T + 3 / 2 * Bq + trace
    le = -3 * (3 / 4 * G1 + 3 / 4 * G2) + 3 / 2 * E + trace
    # GR Eq. (68) with lambda_GR = 2 lambda; d lambda/ds = (1/4) * Eq.(68) / L.
    lg = 2 * lam
    gr68 = (12 * lg * lg
            + lg * (-9 * (G1 / 5 + G2) + 6 * (R + S) + 2 * (P + Q) + 4 * (3 * T + 3 * Bq + E))
            + 9 / 2 * (G2 * G2 / 2 + 3 * G1 * G1 / 50 + G1 * G2 / 5)
            - 5 * (R * R + S * S) - 2 * R * S - (P + Q) ** 2 - 2 * (r * p + s * q) ** 2
            - 4 * (3 * T * T + 3 * Bq * Bq + E * E))
    dT = T * lt / L
    dB = Bq * lb / L
    dE = E * le / L
    dl = gr68 / 4 / L
    if sm_two_loop:
        _, _, _, t2, _, _, l2 = sm_two_loop_pieces(y[:7])
        dT += T * t2 / L ** 2
        dl += l2 / L ** 2
    # GR Eqs. (56)-(60); d/ds = (1/2) d/dt.
    cw = 3 / 20 * G1 + 11 / 4 * G2
    cb = 3 / 20 * G1 + 3 / 4 * G2
    dr = -3 * r * cw + 5 / 4 * r ** 3 - r * S / 2 + r * P / 4 + s * q * p + r * trace
    ds = -3 * s * cw + 5 / 4 * s ** 3 - s * R / 2 + s * Q / 4 + r * p * q + s * trace
    dp = -3 * p * cb + 3 / 4 * p ** 3 + 3 / 2 * p * Q + 3 / 4 * p * R + 3 * q * s * r + p * trace
    dq = -3 * q * cb + 3 / 4 * q ** 3 + 3 / 2 * q * P + 3 / 4 * q * S + 3 * p * r * s + q * trace
    inos = np.array([dp, dq, dr, ds]) / 2 / L
    return np.concatenate([dG, [dT, dB, dE, dl], inos])


B_MSSM = np.array([[199 / 25, 27 / 5, 88 / 5], [9 / 5, 25, 24], [11 / 5, 9, 14]])
b_MSSM = np.array([33 / 5, 1, -3])
DU_M, DD_M, DE_M = np.array([26 / 5, 6, 4]), np.array([14 / 5, 6, 4]), np.array([18 / 5, 2, 0])


def beta_mssm(y):
    G = y[:3]
    G1, G2, G3 = G
    T, Bq, E = y[3:6]
    dG = G * G / L * (b_MSSM + (B_MSSM @ G - DU_M * T - DD_M * Bq - DE_M * E) / L)
    # GR Eqs. (52)-(55): (4pi)^2 d ln lambda/dt; d lambda^2/ds = lambda^2 (d ln/dt).
    dT = T * (6 * T + Bq - 13 / 15 * G1 - 3 * G2 - 16 / 3 * G3) / L
    dB = Bq * (6 * Bq + T + E - 7 / 15 * G1 - 3 * G2 - 16 / 3 * G3) / L
    dE = E * (4 * E + 3 * Bq - 9 / 5 * G1 - 3 * G2) / L
    return np.concatenate([dG, [dT, dB, dE]])


def run(fun, mu0, mu1, y0):
    sol = solve_ivp(lambda _s, y: fun(y), (2 * math.log(mu0), 2 * math.log(mu1)), y0,
                    method="DOP853", rtol=RTOL, atol=ATOL, dense_output=True)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol


def dl_chi1_degenerate(lam_bgss, p, q, r, s):
    """1407.4081 Eq. (11) at r1 = r2 = 1 and mu = m (all loop functions 1, log 0),
    in the BGSS normalization (twice ours), without the 1/(4pi)^2."""
    P, Q, R, S = p * p, q * q, r * r, s * s
    return (-7 / 12 * (Q * Q + P * P) - 9 / 4 * (S * S + R * R) - 3 / 2 * Q * P - 7 / 2 * S * R
            - 8 / 3 * q * p * s * r - 7 / 6 * (Q * S + P * R) - 1 / 6 * (Q * R + P * S)
            - 4 / 3 * (q * r + p * s) * (q * s + p * r)
            + 2 / 3 * q * p * (lam_bgss - 2 * (Q + P)) + 2 * s * r * (lam_bgss - 2 * (S + R))
            + 1 / 3 * lam_bgss * (Q + P) + lam_bgss * (S + R))


def tree_inos(G1, G2, tanb):
    beta = math.atan(tanb)
    sb, cb = math.sin(beta), math.cos(beta)
    gp = math.sqrt(3 / 5 * G1)
    g = math.sqrt(G2)
    return np.array([gp * sb, gp * cb, g * sb, g * cb])


def scalar_boundary(G1, G2, tanb):
    """Tree + 1407.4081 Eq. (9) + heavy-Higgs finite term of Eq. (10), BGSS units."""
    beta = math.atan(tanb)
    c2 = math.cos(2 * beta) ** 2
    s4 = math.sin(4 * beta) ** 2
    tree = (G2 + 3 / 5 * G1) / 4 * c2
    reg = -(9 / 100 * G1 ** 2 + 3 / 10 * G1 * G2 + (3 / 4 - c2 / 6) * G2 ** 2) / L
    heavy_higgs = -3 / 16 * (3 / 5 * G1 + G2) ** 2 * s4 / L
    return tree, reg + heavy_higgs


class Model:
    def __init__(self, inputs, loops=2, yt_shift=0.0, hss_inos=True,
                 split_two_loop_stop=True, split_low_thresholds=True, split_sm_two_loop=True,
                 m_split=M_SPLIT):
        self.inputs = dict(inputs)
        self.m_split = m_split
        self.loops = loops
        self.hss_inos = hss_inos
        self.split_two_loop_stop = split_two_loop_stop
        self.split_low_thresholds = split_low_thresholds
        self.split_sm_two_loop = split_sm_two_loop
        x0 = weak_scale(inputs["mt"], inputs["alphas"], inputs["mh"], inputs["mw"], yt_shift)
        self.mt = inputs["mt"]
        self.sm = run(lambda y: beta_sm(y, loops), self.mt, MU_TOP, x0)

    def sm_at(self, mu):
        return self.sm.sol(2 * math.log(mu))

    # ---- high-scale (all-heavy) SUSY ------------------------------------
    def hss_residual(self, ms, tanb):
        x = self.sm_at(ms)
        G1, G2 = x[0], x[1]
        tree, finite = scalar_boundary(G1, G2, tanb)
        ino = 0.0
        if self.hss_inos:
            ino = dl_chi1_degenerate(tree, *tree_inos(G1, G2, tanb)) / L
        return x[6] - 0.5 * (tree + finite + ino)

    # ---- split SUSY with all inos degenerate at m_split (default 1 TeV) --
    def split_state(self, ms, tanb):
        x1 = self.sm_at(self.m_split)

        def integrate(inos):
            y0 = x1.copy()
            if self.split_low_thresholds:
                p, q, r, s = inos
                # 1407.4081 Eqs. (25)-(26) and (14), degenerate inos at the matching scale.
                dgt = (-q * p / 6 - (p * p + q * q) / 12 - r * s / 2 - (r * r + s * s) / 4) / L
                y0[3] = x1[3] / (1 - dgt) ** 2
                y0[6] = x1[6] - dl_chi1_degenerate(2 * x1[6], *inos) / L / 2
            sol = run(lambda y: beta_split(y, self.split_sm_two_loop), self.m_split, ms,
                      np.concatenate([y0, inos]))
            return sol.y[:, -1]

        def mismatch(inos):
            top = integrate(inos)
            return top[7:] / tree_inos(top[0], top[1], tanb) - 1

        inos = tree_inos(x1[0], x1[1], tanb)
        for _ in range(3):
            top = integrate(inos)
            inos = inos * tree_inos(top[0], top[1], tanb) / top[7:]
        sol = root(mismatch, inos, method="hybr", options={"xtol": 1e-13})
        if np.max(np.abs(mismatch(sol.x))) > 1e-10:
            raise RuntimeError("split shooting did not converge")
        return integrate(sol.x)

    def split_residual(self, ms, tanb):
        top = self.split_state(ms, tanb)
        G1, G2, G3, T = top[:4]
        tree, finite = scalar_boundary(G1, G2, tanb)
        two_loop = -3 * G3 * T * T / (32 * math.pi ** 4) if self.split_two_loop_stop else 0.0
        return top[6] - 0.5 * (tree + finite + two_loop)

    # ---- roots ----------------------------------------------------------
    def roots(self, model, tanb, lo=3e3, hi=1e17, n=36):
        f = (lambda m: self.hss_residual(m, tanb)) if model == "high" else \
            (lambda m: self.split_residual(m, tanb))
        grid = np.linspace(math.log(lo), math.log(hi), n)
        vals = [f(math.exp(t)) for t in grid]
        out = []
        for a, b, fa, fb in zip(grid[:-1], grid[1:], vals[:-1], vals[1:]):
            if fa * fb < 0:
                out.append(math.exp(brentq(lambda t: f(math.exp(t)), a, b, xtol=1e-12)))
        return out

    def eft_at(self, model, ms, tanb):
        return self.sm_at(ms) if model == "high" else self.split_state(ms, tanb)

    def unification(self, model, ms, tanb):
        x = self.eft_at(model, ms, tanb)
        beta = math.atan(tanb)
        inv = 4 * math.pi / x[:3] - np.array([0, 2, 3]) / (12 * math.pi)
        G = 4 * math.pi / inv
        y0 = np.array([G[0], G[1], G[2], x[3] / math.sin(beta) ** 2,
                       x[4] / math.cos(beta) ** 2, x[5] / math.cos(beta) ** 2])
        sol = run(beta_mssm, ms, MU_TOP, y0)

        def inverse(t):
            g = sol.sol(t)[:3]
            return 4 * math.pi / g
        f = lambda t: inverse(t)[0] - inverse(t)[1]
        t0, t1 = 2 * math.log(ms), 2 * math.log(MU_TOP)
        grid = np.linspace(t0, t1, 200)
        vals = [f(t) for t in grid]
        for a, b, fa, fb in zip(grid[:-1], grid[1:], vals[:-1], vals[1:]):
            if fa * fb < 0:
                tc = brentq(f, a, b, xtol=1e-12)
                ia = inverse(tc)
                return {"M12_GeV": math.exp(tc / 2), "inverse_alpha_at_M12": [float(v) for v in ia],
                        "delta3": float(ia[2] - ia[0])}
        return {"M12_GeV": None, "inverse_alpha_at_M12": None, "delta3": None}


def gluino_lifetime_seconds(ms, mgluino, norm=1.0):
    """hep-ph/0506214 Eq. (63): tau = (4 s / N) (ms / 1e9 GeV)^4 (1 TeV / m_gluino)^5, N of order one."""
    return 4.0 / norm * (ms / 1e9) ** 4 * (1000.0 / mgluino) ** 5


def d6_lifetime_years(mx, alpha_gut, enhancement):
    """Illustrative p -> e+ pi0 partial lifetime for SU(5)-type X, Y bosons.

    Gamma = m_p/(32 pi) (1 - m_pi^2/m_p^2)^2 A^2 W0^2 (g^2/(2 M_X^2))^2
            [(1 + |V_ud|^2)^2 + 1]
    with W0 = 0.131 GeV^2 (lattice, |<pi0|(ud)u|p>|), |V_ud| = 0.974 and
    A = A_L A_R a stated range.  Order-of-magnitude only."""
    mp, mpi, w0, vud = 0.938272, 0.134977, 0.131, 0.974
    k2 = 4 * math.pi * alpha_gut / (2 * mx * mx)
    width = (mp / (32 * math.pi) * (1 - (mpi / mp) ** 2) ** 2 * enhancement ** 2 * w0 ** 2
             * k2 ** 2 * ((1 + vud ** 2) ** 2 + 1))
    hbar_gev_s = 6.582119569e-25
    return hbar_gev_s / width / 31557600


def main():
    out = {"description": "Auditor-independent tan(beta)=1 matching-scale spot-check (numerical)",
           "inputs": INPUTS, "sigmas": SIGMAS, "split_ino_mass_GeV": M_SPLIT, "results": {}}
    res = out["results"]

    # 1. Central configurations.
    central = {}
    for name, inp in INPUTS.items():
        for loops in (2, 3):
            m = Model(inp, loops=loops)
            key = f"{name}_loops{loops}"
            central[key] = {"high": m.roots("high", 1.0), "split": m.roots("split", 1.0)}
            central[key]["SM_lambda_zero_GeV"] = [
                math.exp(brentq(lambda t: m.sm_at(math.exp(t))[6], math.log(1e8), math.log(1e13)))]
    res["tanb1_central"] = central

    # 2. Variants at the 22E inputs, two loops.
    base = INPUTS["X22E"]
    variants = {
        "high_without_ino_finite_terms": Model(base, hss_inos=False).roots("high", 1.0),
        "split_without_two_loop_stop_term": Model(base, split_two_loop_stop=False).roots("split", 1.0),
        "split_without_1TeV_finite_thresholds": Model(base, split_low_thresholds=False).roots("split", 1.0),
        "split_one_loop_quartic_top_above_1TeV": Model(base, split_sm_two_loop=False).roots("split", 1.0),
        "split_all_inos_2p3TeV": Model(base, m_split=2300.0).roots("split", 1.0),
        "yt_with_estimated_four_loop_QCD_shift_minus_0p00244": {
            "high": Model(base, yt_shift=-0.00244).roots("high", 1.0),
            "split": Model(base, yt_shift=-0.00244).roots("split", 1.0)},
    }
    res["X22E_two_loop_variants"] = variants

    # 3. tan(beta) table at the 22E inputs, two loops (22E reported 1, 1.5, 2, 3).
    m22 = Model(base)
    res["X22E_two_loop_tanb_table"] = {str(tb): {"high": m22.roots("high", tb), "split": m22.roots("split", tb)}
                                       for tb in (1.0, 1.5, 2.0, 3.0)}

    # 4. Top-mass scan (alpha_s, m_h, M_W at the 22E values), two and three loops.
    scan = {}
    for loops in (2, 3):
        rows = []
        for mt in (171.41, 171.99, 172.28, 172.57, 172.86, 173.15, 173.34, 173.73):
            inp = dict(base, mt=mt)
            m = Model(inp, loops=loops)
            rows.append({"mt": mt, "high": m.roots("high", 1.0), "split": m.roots("split", 1.0)})
        scan[f"loops{loops}"] = rows
    res["mt_scan"] = scan

    def slope(rows, model):
        pts = [(r["mt"], math.log10(r[model][0])) for r in rows if len(r[model]) == 1]
        xs = np.array([p[0] for p in pts])
        ys = np.array([p[1] for p in pts])
        k = np.polyfit(xs, ys, 1)[0]
        return float(k)
    res["dlog10MS_dmt_per_GeV"] = {f"{loops}": {"high": slope(scan[f"loops{loops}"], "high"),
                                                "split": slope(scan[f"loops{loops}"], "split")}
                                   for loops in (2, 3)}

    # 5. Other one-sigma sensitivities at the 22E inputs, two loops.
    sens = {}
    for label, key, sig in (("alphas", "alphas", SIGMAS["alphas"]), ("mh_22E", "mh", SIGMAS["mh_22E"]),
                            ("mt_PDG2024", "mt", SIGMAS["mt_PDG2024"]), ("mt_22E", "mt", SIGMAS["mt_22E"])):
        rows = {}
        for sign in (-1, 1):
            inp = dict(base)
            inp[key] = inp[key] + sign * sig
            m = Model(inp)
            rows[str(sign)] = {"high": m.roots("high", 1.0), "split": m.roots("split", 1.0)}
        sens[label] = rows
    res["X22E_two_loop_one_sigma"] = sens

    # 6. Gauge unification at the central two-loop 22E crossings and at 1e9 GeV.
    uni = {}
    ms_high = central["X22E_loops2"]["high"][0]
    ms_split = central["X22E_loops2"]["split"][0]
    uni["high_at_crossing"] = dict(MS_GeV=ms_high, **m22.unification("high", ms_high, 1.0))
    uni["split_at_crossing"] = dict(MS_GeV=ms_split, **m22.unification("split", ms_split, 1.0))
    uni["high_at_1e9"] = dict(MS_GeV=1e9, **m22.unification("high", 1e9, 1.0))
    uni["split_at_1e9"] = dict(MS_GeV=1e9, **m22.unification("split", 1e9, 1.0))
    res["unification_tanb1"] = uni

    # 7. Illustrative d = 6 lifetimes with X bosons at M12 and alpha_GUT = alpha_1(M12).
    d6 = {}
    for key in ("high_at_crossing", "split_at_crossing"):
        u = uni[key]
        alpha = 1 / u["inverse_alpha_at_M12"][0]
        d6[key] = {"MX_GeV": u["M12_GeV"], "alpha_GUT": alpha,
                   "tau_years_A2": d6_lifetime_years(u["M12_GeV"], alpha, 2.0),
                   "tau_years_A3p5": d6_lifetime_years(u["M12_GeV"], alpha, 3.5)}
    d6["reference_MX_1e16_alpha_1over25_A2p5"] = d6_lifetime_years(1e16, 1 / 25, 2.5)
    # Smallest M_X allowed by Super-K tau > 2.4e34 yr (e+ pi0, 90% CL) with alpha = 1/25, A = 2.5.
    d6["MX_min_GeV_SuperK_2p4e34_alpha_1over25_A2p5"] = math.exp(brentq(
        lambda t: math.log(d6_lifetime_years(math.exp(t), 1 / 25, 2.5) / 2.4e34), math.log(1e13), math.log(1e17)))
    res["d6_proton_illustration"] = d6

    # 8. Gluino lifetime at the split matching scales (hep-ph/0506214 Eq. 63, N = 1).
    # ATLAS 2502.06694: detector-stable gluino R-hadrons excluded below 2.20 TeV (tau > 200 ns).
    glu = {}
    for label, ms, mg in (("split_1TeV_inos", ms_split, 1000.0),
                          ("split_2p3TeV_inos", variants["split_all_inos_2p3TeV"][0], 2300.0)):
        tau = gluino_lifetime_seconds(ms, mg)
        glu[label] = {"MS_GeV": ms, "m_gluino_GeV": mg, "tau_seconds_N1": tau,
                      "c_tau_metres_N1": tau * 299792458.0}
    glu["ATLAS_2502_06694_stable_Rhadron_limit_GeV"] = 2200.0
    res["gluino_lifetime"] = glu

    path = Path(__file__).with_name("rge_spotcheck_results.json")
    path.write_text(json.dumps(out, indent=2, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
