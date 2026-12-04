"""X17D audit: independent re-implementation of the polarized IKKT localized integrand.

Source: Komatsu, Martina, Penedones, Vuignier, Zhao, arXiv:2411.18678 (v2, the version served on 2026-12-03; source and PDF
sha256 recorded in sources.tsv), Eqs. (1.6)-(1.8), (3.60)-(3.67), (4.35)-(4.36) and
App. C.5-C.6.  Written by the X17D auditor BEFORE reading any Track 17D code.

Conventions (all derived here, see report.md section "Normalization chain"):
  * A sector R is a partition of N into irreducible blocks of sizes N_s with
    multiplicities n_s.  Each block copy carries one real modulus m_a (a = 1..k,
    k = sum_s n_s).  We use y_a = 8 m_a (the paper's rescaled moduli times 8).
  * Pair factor (Eq. 1.7): f_ab(y) = prod_J [(2+3J)^2+y^2]^3 [(3J)^2+y^2]
                                      / ([(1+3J)^2+y^2]^3 [(3+3J)^2+y^2]),
    J = |N_a-N_b|/2, ..., (N_a+N_b)/2 - 1 (min(N_a,N_b) values), one factor per
    UNORDERED pair a<b (equivalently the square root over ordered pairs, Eq. 3.60).
  * Within-block constant h(a) = (1/a) prod_{J=1}^{a-1} ((3J+2)/(3J+1))^3.
  * Normalized SU(N) sector weight, in units of the Eq. (2.4) prefactor
        P_N = (2 pi)^{(10N+11)(N-1)/2} / (sqrt(N) prod_{k=1}^{N-1} k!):
        z_R(Omega) = (4/(3 pi))^{k-1} [prod_a h(N_a)] / [prod_s n_s!]
                     * exp(9 Omega^4 S / 2^15) * I_R(Omega),
        I_R = int_{R^{k-1}} d^{k-1}y  Z1(y) exp(-(3 Omega^4/2^13) Qw(y)),
        S = sum_s n_s (N_s^3 - N_s),  Qw(y) = sum_a N_a (y_a - ybar_w)^2,
        ybar_w = sum_a N_a y_a / N  (centre of mass of Tr M removed analytically).
  * Protected insertion (phi = (3 Omega/8) L_3 - i Omega (M - Tr M/N)):
        Tr phi^2 = (3 Omega/8)^2 S/12 - Omega^2 Qw(y)/64.
"""
from __future__ import annotations

import itertools
import math
from collections import Counter
from fractions import Fraction

import numpy as np

# ----------------------------------------------------------------------------
# Combinatorics
# ----------------------------------------------------------------------------

def partitions(n: int, maxpart: int | None = None):
    """Yield the partitions of n as non-increasing tuples."""
    if maxpart is None:
        maxpart = n
    if n == 0:
        yield ()
        return
    for first in range(min(n, maxpart), 0, -1):
        for rest in partitions(n - first, first):
            yield (first,) + rest


def label(part) -> str:
    """Paper-style label, ascending block sizes, e.g. (1,1,2)."""
    return "(" + ",".join(str(x) for x in sorted(part)) + ")"


def spins(a: int, b: int):
    """Spins J entering the (a,b) block pair: |a-b|/2, ..., (a+b)/2 - 1."""
    lo = Fraction(abs(a - b), 2)
    return [lo + j for j in range(min(a, b))]


def h_block(a: int) -> Fraction:
    val = Fraction(1, a)
    for J in range(1, a):
        val *= Fraction(3 * J + 2, 3 * J + 1) ** 3
    return val


def S_of(part) -> int:
    return sum(a ** 3 - a for a in part)


def sym_factor(part) -> int:
    out = 1
    for _, n in Counter(part).items():
        out *= math.factorial(n)
    return out


def prefactor_exact(part) -> tuple[Fraction, int]:
    """Return (rational r, k) with z_R = r * (4/(3 pi))^{k-1} * exp(...) * I_R."""
    r = Fraction(1, sym_factor(part))
    for a in part:
        r *= h_block(a)
    return r, len(part)


def prefactor_float(part) -> float:
    r, k = prefactor_exact(part)
    return float(r) * (4.0 / (3.0 * math.pi)) ** (k - 1)


def divisor_target(N: int) -> Fraction:
    return sum((Fraction(1, d * d) for d in range(1, N + 1) if N % d == 0), Fraction(0))


# ----------------------------------------------------------------------------
# Normalization chain from the paper (used only to CHECK prefactor_float)
# ----------------------------------------------------------------------------

def log_C_R_appendix(part) -> float:
    """log C_R from the App. C.6 factor chain (before the (2pi)/(64/3) merge)."""
    N = sum(part)
    k = len(part)
    val = (9 * N * N / 2 + (N * N + N) / 2 - k) * math.log(2 * math.pi)
    val -= sum(math.lgamma(j + 1) for j in range(1, N))
    val -= math.log(sym_factor(part))
    val += k * math.log(64.0 / 3.0)
    val += sum(math.log(float(h_block(a))) for a in part)
    return val


def log_C_R_eq362(part) -> float:
    N = sum(part)
    k = len(part)
    val = (5 * N * N + N / 2) * math.log(2 * math.pi)
    val -= sum(math.lgamma(j + 1) for j in range(1, N))
    val -= math.log(sym_factor(part))
    val += k * math.log(32.0 / (3.0 * math.pi))
    val += sum(math.log(float(h_block(a))) for a in part)
    return val


def log_P_N(N: int) -> float:
    return ((10 * N + 11) * (N - 1) / 2) * math.log(2 * math.pi) - 0.5 * math.log(N) - sum(
        math.lgamma(j + 1) for j in range(1, N))


def log_Z_U1(Omega: float) -> float:
    return 14 * math.log(2) + 5 * math.log(math.pi) - math.log(3 * math.sqrt(3) * Omega ** 2)


def log_prefactor_from_chain(part, Omega: float = 1.7) -> float:
    """Re-derive log[(4/(3pi))^{k-1} prod h / prod n!] from C_R, the c.o.m. Gaussian,
    the unimodular change of variables, Z_U(1), y = 8 m and P_N."""
    N = sum(part)
    k = len(part)
    logC = log_C_R_eq362(part)
    # int dc exp(-3 Omega^4 N c^2 / 2^7), c = sum_a N_a m_a / N, Jacobian |det| = 1
    log_com = 0.5 * math.log(math.pi * 2 ** 7 / (3 * N * Omega ** 4))
    log_rescale = -(k - 1) * math.log(8.0)          # dm = dy/8 per relative modulus
    return logC + log_com - log_Z_U1(Omega) + log_rescale - log_P_N(N)


# ----------------------------------------------------------------------------
# Pair factor (fast) and first-principles R_0 eigenvalue product (slow check)
# ----------------------------------------------------------------------------

def pair_factor_y2(y2, a: int, b: int):
    """f_ab evaluated at y^2 (numpy-vectorised)."""
    out = np.ones_like(y2, dtype=float)
    for J in spins(a, b):
        Jf = float(J)
        num = ((2 + 3 * Jf) ** 2 + y2) ** 3 * ((3 * Jf) ** 2 + y2)
        den = ((1 + 3 * Jf) ** 2 + y2) ** 3 * ((3 + 3 * Jf) ** 2 + y2)
        out = out * (num / den)
    return out


def log_abs_first_principles(sizes, m, Omega):
    """log | Delta * det1 det2 det3 det4 | from the R_0 eigenvalues of App. C.5.

    sizes[a] = block size of modulus a, m[a] = modulus in ORIGINAL (un-rescaled) units.
    Every ordered pair (a,b) (including a=b), every J in spins, every m-value; the
    J=0, a=b zero modes of (C, C~) and of the ghosts (a0~, b0) are omitted as in the
    paper's footnote; the Vandermonde Delta and det4 run over pairs in the same irrep
    type s (same block size).
    """
    k = len(sizes)
    logsum_sq = 0.0  # log of |ferm/bos| over ordered pairs (before the 1/2 power)
    for a in range(k):
        for b in range(k):
            # a == b: the J >= 1 zero eigenvalues of (C, C~) at mm = 0 and of B_1, B_1^dagger
            # at mm = -1, +1 cancel pairwise; a tiny regulator makes the cancellation explicit.
            d = (m[a] - m[b]) if a != b else 1e-9
            for J in spins(sizes[a], sizes[b]):
                twoJ = int(2 * J)
                for t in range(twoJ + 1):
                    mm = -float(J) + t
                    ferm = 0.0
                    bos = 0.0
                    # xi_{1,2,3} and daggers: r = -1/4, +1/4 (cubed)
                    ferm += 3 * math.log(abs(complex(Omega * (-0.25 + 0.375 * mm), -d)))
                    ferm += 3 * math.log(abs(complex(Omega * (0.25 + 0.375 * mm), -d)))
                    # C, C~ : r = 0 (skip the J=0, a=b zero modes)
                    if not (a == b and J == 0):
                        ferm += 2 * math.log(abs(complex(Omega * 0.375 * mm, -d)))
                    # B_{2,3,4} and daggers: r = +1/8, -1/8 (cubed)
                    bos += 3 * math.log(abs(complex(Omega * (0.125 + 0.375 * mm), -d)))
                    bos += 3 * math.log(abs(complex(Omega * (-0.125 + 0.375 * mm), -d)))
                    # B_1, B_1^dagger : r = +3/8, -3/8
                    bos += math.log(abs(complex(Omega * (0.375 + 0.375 * mm), -d)))
                    bos += math.log(abs(complex(Omega * (-0.375 + 0.375 * mm), -d)))
                    logsum_sq += ferm - bos
    # det4 = 1/det_{a0~, b0} R_0 = prod_{same type, a != b} 1/(-i d)^2.  The ghost zero
    # modes a0~, b0 belong to Z_b, so det4 sits INSIDE the (det_f/det_b)^{1/2}.
    # Delta = prod_{same type, a != b} |d| (Vandermonde of diagonalising M) sits outside.
    log_det4 = 0.0
    log_vdm = 0.0
    for a in range(k):
        for b in range(k):
            if a != b and sizes[a] == sizes[b]:
                d = abs(m[a] - m[b])
                log_det4 -= 2 * math.log(d)
                log_vdm += math.log(d)
    return log_vdm + 0.5 * (logsum_sq + log_det4)


def log_abs_closed_form(sizes, m, Omega):
    """log of (64/(3 Omega))^k prod_a h(N_a) prod_{a<b} f_ab(8 (m_a-m_b)/Omega)."""
    k = len(sizes)
    val = k * math.log(64.0 / (3.0 * Omega))
    val += sum(math.log(float(h_block(s))) for s in sizes)
    for a in range(k):
        for b in range(a + 1, k):
            y = 8.0 * (m[a] - m[b]) / Omega
            val += math.log(float(pair_factor_y2(np.array([y * y]), sizes[a], sizes[b])[0]))
    return val


# ----------------------------------------------------------------------------
# Gaussian frame and the integrand
# ----------------------------------------------------------------------------

class Sector:
    def __init__(self, part, anchor: int | None = None):
        self.part = tuple(part)
        self.N = sum(part)
        self.k = len(part)
        self.sizes = list(part)
        self.S = S_of(part)
        self.anchor = self.k - 1 if anchor is None else anchor
        self.rel = [a for a in range(self.k) if a != self.anchor]
        self.pairs = [(a, b) for a in range(self.k) for b in range(a + 1, self.k)]
        if self.k > 1:
            w = np.array([self.sizes[a] for a in self.rel], dtype=float)
            A = np.diag(w) - np.outer(w, w) / self.N
            lam, V = np.linalg.eigh(A)
            self.A = A
            self.lam = lam
            self.T = V @ np.diag(lam ** -0.5)   # y_rel = T u / sqrt(alpha)
            self.logdetA = float(np.sum(np.log(lam)))

    def Z1_and_Q(self, yrel):
        """yrel: (n, k-1) array of y_a - y_anchor for a in self.rel."""
        n = yrel.shape[0]
        y = np.zeros((n, self.k))
        for j, a in enumerate(self.rel):
            y[:, a] = yrel[:, j]
        Z1 = np.ones(n)
        for a, b in self.pairs:
            d = y[:, a] - y[:, b]
            Z1 = Z1 * pair_factor_y2(d * d, self.sizes[a], self.sizes[b])
        w = np.array(self.sizes, dtype=float)
        ybar = y @ w / self.N
        Q = ((y - ybar[:, None]) ** 2) @ w
        return Z1, Q

    def strip_widths(self, alpha):
        """Analyticity half-width of the integrand in each u-direction."""
        C = self.T / math.sqrt(alpha)   # y_rel = C u
        widths = []
        for j in range(self.k - 1):
            best = math.inf
            for a, b in self.pairs:
                ca = C[self.rel.index(a), j] if a != self.anchor else 0.0
                cb = C[self.rel.index(b), j] if b != self.anchor else 0.0
                c = abs(ca - cb)
                if c < 1e-300:
                    continue
                pmin = 1.0 + 3.0 * float(spins(self.sizes[a], self.sizes[b])[0])
                best = min(best, pmin / c)
            widths.append(best)
        return widths


def sector_steps(sec, alpha, log_eps=34.0):
    """Per-direction trapezoid steps: min(strip-limited 2 pi d / L, Gaussian-limited pi / sqrt(L))."""
    widths = sec.strip_widths(alpha)
    hg = math.pi / math.sqrt(log_eps)
    return [min(2 * math.pi * wd / log_eps, hg) for wd in widths]


def trapezoid_sector(part, Omega, *, log_eps=34.0, rcut=6.4, step_scale=1.0, anchor=None,
                     chunk=400000, steps=None):
    """Trapezoid rule on the full (unsorted) R^{k-1} in Gaussian eigen-coordinates.

    Returns dict with z (normalized sector weight), zins (z * <Tr phi^2>_R), npts.
    """
    sec = Sector(part, anchor)
    alpha = 3.0 * Omega ** 4 / 2 ** 13
    pref = prefactor_float(part) * math.exp(9.0 * Omega ** 4 * sec.S / 2 ** 15)
    trL = (3.0 * Omega / 8.0) ** 2 * sec.S / 12.0
    if sec.k == 1:
        return {"z": pref, "zins": pref * trL, "npts": 1, "steps": []}
    steps = sector_steps(sec, alpha, log_eps) if steps is None else list(steps)
    steps = [step_scale * h for h in steps]
    nd = sec.k - 1
    axes = []
    for h in steps:
        nmax = int(math.floor(rcut / h))
        axes.append(h * np.arange(-nmax, nmax + 1))
    jac = math.exp(-0.5 * sec.logdetA) * alpha ** (-0.5 * nd) * float(np.prod(steps))
    tot = 0.0
    totq = 0.0
    npts = 0
    C = sec.T / math.sqrt(alpha)
    if nd == 1:
        grids = [axes[0][:, None]]
    else:
        # iterate over the first axis, vectorise the rest
        rest = np.stack(np.meshgrid(*axes[1:], indexing="ij"), axis=-1).reshape(-1, nd - 1)
        rest_r2 = np.sum(rest ** 2, axis=1)
        grids = None
    def accumulate(U):
        nonlocal tot, totq, npts
        r2 = np.sum(U ** 2, axis=1)
        keep = r2 <= rcut * rcut
        U = U[keep]
        r2 = r2[keep]
        if U.shape[0] == 0:
            return
        yrel = U @ C.T
        Z1, Q = sec.Z1_and_Q(yrel)
        g = np.exp(-r2)
        tot += float(np.sum(Z1 * g))
        totq += float(np.sum(Z1 * g * Q))
        npts += U.shape[0]
    if nd == 1:
        accumulate(grids[0])
    else:
        for u1 in axes[0]:
            sel = rest_r2 <= rcut * rcut - u1 * u1
            if not np.any(sel):
                continue
            R = rest[sel]
            for start in range(0, R.shape[0], chunk):
                block = R[start:start + chunk]
                U = np.concatenate([np.full((block.shape[0], 1), u1), block], axis=1)
                accumulate(U)
    I = jac * tot
    IQ = jac * totq
    z = pref * I
    zins = pref * (trL * I - Omega ** 2 * IQ / 64.0)
    return {"z": z, "zins": zins, "npts": npts, "steps": steps}


def sector_table(N, Omega, **kw):
    rows = []
    for part in partitions(N):
        r = trapezoid_sector(part, Omega, **kw)
        r["part"] = part
        rows.append(r)
    return rows


def totals(rows):
    Z = sum(r["z"] for r in rows)
    ins = sum(r["zins"] for r in rows) / Z
    return Z, ins
