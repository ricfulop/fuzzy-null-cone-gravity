"""Exact KLT five-point closed-string amplitude at large complex energy.

The amplitude is the R2/R3 KLT sum
    M_T = sum_pairs (T/pi)^2 sin(pi s_{L0L1}/T) sin(pi s_{L2L3}/T) A_T(L) A~_T(R),
with the KLT pairs ((01234),(10324)) and ((02134),(20314)) of klt5_disk.PAIRS
and the open-superstring amplitude
    A_T(o) = F1(o/T) YM(o) + F2(o/T) YM(swap o)
in the MSS basis (klt5_disk.disk_coefficients).  The open amplitude is cyclic,
so each ordering is evaluated in the cyclic gauge whose fifth invariant is the
large negative channel s_{c,x} (x the neighbour of the central leg).  There the
disk integrals are the convergent 3F2(1) series
    I(A,B,C,D,E) = G(B)G(D-B)G(C)G(E-C)/(G(D)G(E)) 3F2(A,B,C;D,E;1),
which are summed exactly in log space (numpy/scipy, complex128) so that the
exponentially large sines and exponentially small Gamma prefactors combine
without overflow.  The SYM factors are the klt_five MHV components evaluated
on complex spinors of the double-Regge kinematics.
"""
import cmath
import math

import numpy as np
from scipy.special import loggamma

from klt_five import A_MINUS, A_PLUS, G_MINUS, G_PLUS, H_MINUS, H_PLUS, components
from klt5_disk import PAIRS, rule

# Physical roles of the all-outgoing labels: a, b incoming; p1, p2 forward; c central.
A, P1, B, P2, C = 0, 1, 2, 3, 4
ROLES = {"a": A, "p1": P1, "b": B, "p2": P2, "c": C}
# klt_five components reordered so that a->p1 is a helicity-conserving graviton
# line and b->p2 carries the matter pair (or a second graviton line): graviton
# Reggeons are exchanged in both t channels.  The first KLT pair then carries
# sin(pi t1) sin(pi t2); the second pair's Gamma prefactors carry exp(-pi Im s).
STATES = {
    "hhhhh": (H_MINUS, H_PLUS, H_MINUS, H_PLUS, H_PLUS),
    "hhh_gg": (H_MINUS, H_PLUS, G_MINUS, G_PLUS, H_PLUS),
    "hhh_psipsi": (H_MINUS, H_PLUS, A_MINUS, A_PLUS, H_PLUS),
}
CHUNK = 1 << 15
FLOOR = 39.0  # stop when the remainder is below e^-39 (1e-17) of the sum
CAP = 1 << 21  # beyond this length an algebraic tail needs only t_N below the floor
LIMIT = 1 << 28


def invariants(s, s1, s2, t1, t2):
    """All ten s_ij from the five double-Regge variables (massless legs)."""
    v = {(A, P1): t1, (B, P2): t2, (A, B): s, (P1, P2): s - s1 - s2, (P1, C): s1,
         (P2, C): s2, (A, C): t2 - t1 - s1, (B, C): t1 - s2 - t2, (A, P2): s1 - t2 - s,
         (P1, B): s2 - s - t1}
    out = [[0j] * 5 for _ in range(5)]
    for (i, j), x in v.items():
        out[i][j] = out[j][i] = complex(x)
    return out


def momenta(s, s1, s2, t1, t2, branch=1):
    """Light-cone momenta (p+, p-, px, py); a=(r,0,0,0), b=(0,r,0,0) incoming, r^2=s."""
    r = cmath.sqrt(s)
    p1p, p1m = (s - s2 + t1) / r, -t1 / r
    p2p, p2m = -t2 / r, (s - s1 + t2) / r
    cp, cm = (s2 - t1 + t2) / r, (s1 - t2 + t1) / r
    q1sq, q2sq = p1p * p1m, p2p * p2m
    dot = (cp * cm - q1sq - q2sq) / 2
    q1 = cmath.sqrt(q1sq)
    q2x = dot / q1
    q2y = branch * cmath.sqrt(q2sq - q2x * q2x)
    return {A: (-r, 0j, 0j, 0j), B: (0j, -r, 0j, 0j), P1: (p1p, p1m, q1, 0j),
            P2: (p2p, p2m, q2x, q2y), C: (cp, cm, -q1 - q2x, -q2y)}


def spinors(s, s1, s2, t1, t2, branch=1):
    """Complex spinors with P = [[p+, px+i py],[px-i py, p-]] = lambda lambda~^T."""
    lam, til = [None] * 5, [None] * 5
    for leg, (pp, pm, px, py) in momenta(s, s1, s2, t1, t2, branch).items():
        sign = 1
        if leg in (A, B):  # incoming: k = -P, flip lambda~
            pp, pm, px, py, sign = -pp, -pm, -px, -py, -1
        perp, bar = px + 1j * py, px - 1j * py
        if abs(pp) > abs(pm):
            root = cmath.sqrt(pp)
            lam[leg], til[leg] = (root, bar / root), (sign * root, sign * perp / root)
        else:
            root = cmath.sqrt(pm)
            lam[leg], til[leg] = (perp / root, root), (sign * bar / root, sign * root)
    return lam, til


def bracket(x, y):
    return x[0] * y[1] - x[1] * y[0]


def spinor_invariants(lam, til):
    return [[bracket(a, b) * bracket(c, d) for b, d in zip(lam, til)] for a, c in zip(lam, til)]


def logsinpi(z):
    z = complex(z)
    if z.imag > 2:
        return cmath.log(0.5j) - 1j * math.pi * z + cmath.log(1 - cmath.exp(2j * math.pi * z))
    if z.imag < -2:
        return cmath.log(-0.5j) + 1j * math.pi * z + cmath.log(1 - cmath.exp(-2j * math.pi * z))
    return cmath.log(cmath.sin(math.pi * z))


def log_hyp3f2(a, b, c, d, e):
    """log of the convergent 3F2(a,b,c;d,e;1) series, summed exactly in chunks.

    Once n exceeds every parameter the terms fall like n^-(1+sigma),
    sigma = d+e-a-b-c; the remainder sum_{n>=N} t_n = t_N (N/sigma + 1/2) is
    added (Euler-Maclaurin), with neglected size O(t_N) checked against FLOOR.
    """
    top, best, total, start = 0j, -np.inf, 0j, 0
    sigma = d + e - a - b - c
    floor = 4 * max(abs(a), abs(b), abs(c), abs(d), abs(e), 1.0)
    while True:
        n = np.arange(start, start + CHUNK, dtype=float)
        step = (np.log(a + n) + np.log(b + n) + np.log(c + n)
                - np.log(n + 1) - np.log(d + n) - np.log(e + n))
        logs = top + np.concatenate(([0j], np.cumsum(step)[:-1]))
        peak = logs.real.max()
        if peak > best:
            total *= math.exp(best - peak) if np.isfinite(best) else 0
            best = peak
        total += np.exp(logs - best).sum()
        top = logs[-1] + step[-1]
        start += CHUNK
        if start > floor and step[-1].real < 0:
            tail = cmath.exp(top - best) * (start / sigma + 0.5)
            scale = abs(total)
            if abs(tail) < math.exp(-FLOOR) * scale or (
                    start >= CAP and abs(cmath.exp(top - best)) < math.exp(-FLOOR) * scale):
                return best + cmath.log(total + tail), start
        if start > LIMIT:
            raise ArithmeticError("3F2 series did not converge")


def log_disk(v, tension):
    """log F1, log F2 of klt5_disk.disk_coefficients for cyclic invariants v."""
    a, b, c, d, e = (x / tension for x in v)
    i, j = d - a - b, e - b - c
    out, count = [], 0
    for coef, (pa, pb, pc, pd, pe) in ((a * c, (j, -a, 1 - d, 1 - a - b, 1 - c - d)),
                                       (i * j, (j + 1, 1 - a, 1 - d, 2 - a - b, 2 - c - d))):
        pref = (loggamma(pb) + loggamma(pd - pb) + loggamma(pc) + loggamma(pe - pc)
                - loggamma(pd) - loggamma(pe))
        series, n = log_hyp3f2(pa, pb, pc, pd, pe)
        out.append(cmath.log(coef) + complex(pref) + series)
        count += n
    return out, count


def gauge(order):
    """Cyclic rotation whose fifth invariant s_{last,first} joins c to a or b.

    That channel is -s1 or -s2 up to fixed transfers, so the 3F2 series
    converges with exponent 1+Re(s_j) and has no exponential cancellation.
    """
    k = order.index(C)
    if order[(k + 1) % 5] in (A, B):
        return order[k + 1:] + order[:k + 1]
    if order[k - 1] in (A, B):
        return order[k:] + order[:k]
    raise ValueError("central leg has no incoming neighbour")


def logsum(values):
    values = [v for v in values if np.isfinite(v.real)]
    top = max(v.real for v in values)
    return top + cmath.log(sum(cmath.exp(v - top) for v in values))


def log_open(order, s, ym, tension):
    rot = gauge(order)
    v = [s[x][y] for x, y in zip(rot, rot[1:] + rot[:1])]
    (f1, f2), count = log_disk(v, tension)
    swapped = (rot[0], rot[2], rot[1], rot[3], rot[4])
    return logsum([f1 + cmath.log(ym(rot)), f2 + cmath.log(ym(swapped))]), count


def log_closed(sector, s, s1, s2, t1, t2, tension=1.0, branch=1):
    """Complex log of the fixed-tension KLT amplitude and the series length used."""
    lam, til = spinors(s, s1, s2, t1, t2, branch)
    inv = invariants(s, s1, s2, t1, t2)
    left, right = components(lam, til, STATES[sector])
    pairs, count = [], 0
    for lo, ro in PAIRS:
        la, n1 = log_open(lo, inv, left, tension)
        ra, n2 = log_open(ro, inv, right, tension)
        sines = logsinpi(inv[lo[0]][lo[1]] / tension) + logsinpi(inv[lo[2]][lo[3]] / tension)
        pairs.append(2 * math.log(tension / math.pi) + sines + la + ra)
        count += n1 + n2
    return logsum(pairs), count


def smear_rule(size):
    return [(float(x.real), float(w.real)) for x, w in rule(size)]


def log_smeared(sector, s, s1, s2, t1, t2, size=32, branch=1):
    """Complex log of the bump-averaged amplitude sum_k w_k M_{T_k}."""
    terms, count = [], 0
    for tension, weight in smear_rule(size):
        value, n = log_closed(sector, s, s1, s2, t1, t2, tension, branch)
        terms.append(value + math.log(weight))
        count += n
    return logsum(terms), count
