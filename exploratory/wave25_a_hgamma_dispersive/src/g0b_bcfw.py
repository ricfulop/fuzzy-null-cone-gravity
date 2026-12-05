"""A3b G0b: BCFW-shifted complex kinematics, contour residues of engine amplitudes, and kit 3-point factorization.

All outgoing spinors (mpmath). Shift [i, j>: lt_i -> lt_i + z lt_j, lam_j -> lam_j - z lam_i (momentum conserving,
on shell). s_ab = <ab>[ba]. Residue at a simple pole z0: (1/N) sum_n A(z0 + r w^n) r w^n (trapezoid on a circle,
error ~ (r/rho)^N with rho the distance to the next singularity).
"""
from __future__ import annotations

import mpmath as mp
import numpy as np

import treekit as T

ETA = (1, -1, -1, -1)


def ang(x, y):
    return x[0] * y[1] - x[1] * y[0]


def to_vec(P):
    return [(P[0][0] + P[1][1]) / 2, (P[0][1] + P[1][0]) / 2, (P[1][0] - P[0][1]) / (2 * mp.mpc(0, 1)),
            (P[0][0] - P[1][1]) / 2]


def momentum(l, lt):
    return to_vec([[l[a] * lt[b] for b in range(2)] for a in range(2)])


def polarization(l, lt, hel, ref):
    """Same convention as contact_basis.polarization (no 1/sqrt 2), contravariant."""
    mu, mut = ref
    if hel < 0:
        return [c / ang(lt, mut) for c in momentum(l, mut)]
    return [c / ang(mu, l) for c in momentum(mu, lt)]


def shift(lam, lt, i, j, z):
    lam = [list(v) for v in lam]
    lt = [list(v) for v in lt]
    lt[i] = [lt[i][k] + z * lt[j][k] for k in range(2)]
    lam[j] = [lam[j][k] - z * lam[i][k] for k in range(2)]
    return lam, lt


def sab(lam, lt, a, b):
    return ang(lam[a], lam[b]) * ang(lt[b], lt[a])


def externals(species, hels, lam, lt, refs):
    ext = []
    for i, (sp, h) in enumerate(zip(species, hels)):
        hv = h if sp == "g" else h // 2
        e = np.array([c * ETA[m] for m, c in enumerate(polarization(lam[i], lt[i], hv, refs[i]))], dtype=object)
        if sp == "h":
            e = np.outer(e, e)
        ext.append((sp, -np.array(momentum(lam[i], lt[i]), dtype=object), e))
    return ext


def residue(f, z0, r, N=8):
    tot = mp.mpc(0)
    for n in range(N):
        w = mp.expjpi(mp.mpf(2 * n) / N)
        tot += f(z0 + r * w) * r * w
    return tot / N


def factor_square(lam, lt, a, b):
    """On [ab] = 0 (lt_a = c lt_b): P = p_a + p_b = (c lam_a + lam_b) lt_b. Returns (lam_P, lt_P)."""
    k = 0 if abs(lt[b][0]) > abs(lt[b][1]) else 1
    c = lt[a][k] / lt[b][k]
    return [c * lam[a][m] + lam[b][m] for m in range(2)], list(lt[b])


def factor_angle(lam, lt, a, b):
    """On <ab> = 0 (lam_a = c lam_b): P = lam_b (c lt_a + lt_b)."""
    k = 0 if abs(lam[b][0]) > abs(lam[b][1]) else 1
    c = lam[a][k] / lam[b][k]
    return list(lam[b]), [c * lt[a][m] + lt[b][m] for m in range(2)]


def kit_cut(sp_left, h_left, legs_left, sp_right, h_right, legs_right, internal, lam, lt, lamP, ltP):
    """sum_h m3(left legs + P_L^h) m3(right legs + P_R^-h), P_L = -P (lt flipped), P_R = +P; kit kappa/2 = 1.
    The (lam, -lt) continuation matches the kit's |-p> = i|p>, |-p] = i|p] only up to i^(-2h): exact for an internal
    graviton (the only use, D46), -1 for an internal photon (D77; see g0b_beta_photon_pole.cuts)."""
    if internal != "h":
        raise ValueError("kit_cut uses the (lam, -lt) continuation, exact only for an internal graviton; an internal "
                         "photon needs the kit's i-continuation (see g0b_beta_photon_pole.cuts, D77)")
    hs = (2, -2)
    tot = mp.mpc(0)
    for h in hs:
        lL = [lam[i] for i in legs_left] + [lamP]
        tL = [lt[i] for i in legs_left] + [[-x for x in ltP]]
        lR = [lam[i] for i in legs_right] + [lamP]
        tR = [lt[i] for i in legs_right] + [ltP]
        tot += m3_safe(list(sp_left) + [internal], list(h_left) + [h], lL, tL) * \
            m3_safe(list(sp_right) + [internal], list(h_right) + [-h], lR, tR)
    return tot


def m3_safe(species, hels, l, lt):
    """Kit m3 on complex 3-point kinematics: where the square (angle) brackets vanish only the MHV (anti-MHV)
    branch is defined, and the other helicity sum gives 0."""
    eps = mp.mpf(10) ** (-mp.mp.dps // 2)
    scale = max(abs(x) for v in l + lt for x in v) ** 2
    sq0 = all(abs(ang(lt[a], lt[b])) < eps * scale for a, b in ((0, 1), (1, 2), (2, 0)))
    an0 = all(abs(ang(l[a], l[b])) < eps * scale for a, b in ((0, 1), (1, 2), (2, 0)))
    tot = sum(hels)
    if (sq0 and tot > 0) or (an0 and tot < 0):
        return mp.mpc(0)
    return T.m3(species, hels, l, lt)
