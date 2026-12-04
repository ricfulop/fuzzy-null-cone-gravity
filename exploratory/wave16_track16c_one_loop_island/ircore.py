# Source: ea6b3ae:exploratory/wave15_audit_x15b_one_loop/ircore.py (adapted below).

"""Independent rebuild of the finite-transfer one-loop graviton moment system.

Audit X15B. Nothing here imports Track 15B or Gate 2 code. The definitions are
re-derived from main's Attack 1 MHV kernels (exact_sum_rules_4d.py, SUSY/MHV
branch) generalised to a finite reference transfer q0, as documented in the
Wave 14 Gate 2 report:

  rows per smearing function phi_k(p) = T_k(2p/p_max-1)(p_max-p)^4, measure p dp
    b2(q)  = oint f(s,-q) s^2/(s-q) ds/2pi i  - q^3 I(q)
    f2(q)  = -oint f(s,-q) ds/2pi i
    b3(q)  = oint f(s,-q)/s ds/2pi i          - q   I(q)
    mixed  = (1/2) oint (2s-q) g ds/2pi i     (smeared with phi_k p^2)
    cf3    = oint f(s,-q0)/s   ds/2pi i
    cf5    = oint f(s,-q0)/s^3 ds/2pi i
  with I(q) = oint_ref f(s,-q0)/(s(s-q)) ds/2pi i on the reference circle.

s joins the equal-helicity legs, t=-q is held fixed and u=q-s. Units: heavy
threshold M=1 and 8 pi G stripped. Every quadrature, special-function
recurrence and amplitude transcription below is written afresh.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from fractions import Fraction
from functools import lru_cache
from math import comb, factorial, pi, sqrt

import numpy as np
from numpy.polynomial import Polynomial
from numpy.polynomial.legendre import leggauss
from scipy.special import jv

LAM = 0.02173661619638152  # G_N M^2 benchmark used by Gate 2 / 15B
SM = dict(scalars=4, weyl=45, vectors=12, gravitinos=0)


# ----------------------------------------------------------------------------
# quadrature and smearing
# ----------------------------------------------------------------------------

def _panels(edges, order):
    x, w = leggauss(order)
    a, b = np.asarray(edges[:-1]), np.asarray(edges[1:])
    mid, half = (a + b) / 2, (b - a) / 2
    return (mid[:, None] + half[:, None] * x).ravel(), (half[:, None] * w).ravel()


def p_rule(p_min=0.01, p_max=0.995, order=24):
    """Own composite rule: 24 geometric panels below 0.1, 80 uniform above."""
    edges = np.unique(np.r_[np.geomspace(p_min, 0.1, 25), np.linspace(0.1, p_max, 81)])
    return _panels(edges, order)


def chebyshev_rows(p, p_max, r):
    """T_k(2p/p_max-1)(p_max-p)^4, k=0..r, by the three-term recurrence."""
    x = 2 * p / p_max - 1
    rows = [np.ones_like(x), x.copy()]
    for _ in range(2, r + 1):
        rows.append(2 * x * rows[-1] - rows[-2])
    return np.array(rows[: r + 1]) * (p_max - p) ** 4


@dataclass
class Smearing:
    r: int = 8
    p_min: float = 0.01
    gate2: bool = False
    p_max: float = 0.995
    order: int = 24
    p: np.ndarray = field(init=False)
    w: np.ndarray = field(init=False)

    def __post_init__(self):
        if self.gate2:
            edges = np.unique(np.r_[np.geomspace(self.p_min, 0.1, 13), np.linspace(0.1, self.p_max, 49)])
            self.p, self.w = _panels(edges, 28)
        else:
            self.p, self.w = p_rule(self.p_min, self.p_max, self.order)
        self.q = self.p ** 2
        self.phi = chebyshev_rows(self.p, self.p_max, self.r) * (self.p * self.w)
        self.phi2 = self.phi * self.q

    @property
    def width(self):
        return self.r + 1


# ----------------------------------------------------------------------------
# orthogonal polynomials (own recurrences)
# ----------------------------------------------------------------------------

def jacobi_iter(nmax, a, b, z):
    """Yield (n, P_n^{(a,b)}(z)) for n=0..nmax using the standard recurrence."""
    p0 = np.ones_like(z)
    yield 0, p0
    if nmax == 0:
        return
    p1 = (a - b) / 2 + (a + b + 2) / 2 * z
    yield 1, p1
    for n in range(1, nmax):
        c = 2 * n + a + b
        d = 2 * (n + 1) * (n + a + b + 1) * c
        p2 = ((c + 1) * (a * a - b * b) + c * (c + 1) * (c + 2) * z) * p1 - 2 * (n + a) * (n + b) * (c + 2) * p0
        p2 = p2 / d
        p0, p1 = p1, p2
        yield n + 1, p1


def jacobi_value(n, a, b, z):
    out = None
    for k, v in jacobi_iter(n, a, b, np.asarray(z)):
        out = v
    return out


# ----------------------------------------------------------------------------
# heavy support grid (same node choices as Gate 2 so rows can be compared)
# ----------------------------------------------------------------------------

def stretched(breaks, counts, factor, geometric=True):
    out = []
    for a, b, n in zip(breaks[:-1], breaks[1:], counts):
        pts = np.geomspace(a, b, n * factor + 1) if geometric else np.linspace(a, b, n * factor + 1)
        out.append(pts[:-1])
    out.append([breaks[-1]])
    return np.concatenate(out)


def mass_nodes(factor):
    x = stretched([1.0, 1.4, 30.0, 4000.0], [5, 9, 4], factor)
    edges = np.r_[x[0], np.sqrt(x[1:] * x[:-1]), x[-1]]
    return x, np.diff(edges)


def spin_nodes(factor):
    return sorted(set(range(12 * factor + 1)) | {16, 24, 40, 60, 80, 81})


def impact_nodes(factor):
    return stretched([0.0, 15.0, 60.0, 500.0], [12, 12, 20], factor, geometric=False)


@dataclass
class Rays:
    nn: np.ndarray        # scalar rays (n_s, rows)
    psd: np.ndarray       # blocks (n_b, 3, rows): equal diag, opposite diag, off-diagonal
    cn: np.ndarray        # scalar caps (already divided by LAM)
    cp: np.ndarray        # block caps (inf for Bessel tail)
    bn: np.ndarray        # impact 2J/sqrt(x) of scalar rays
    bp: np.ndarray        # impact of block rays
    meta_n: list          # (kind, J, x) per scalar ray
    meta_b: list          # (kind, J, x) per block ray


def cap_value(j, dx, x, power=4):
    """Gate 2 cap 2(2J+1)dx/(pi lam x^power); power=3 is the audit's derivation."""
    return 2 * (2 * j + 1) * dx / (pi * LAM * x ** power)


def heavy_rays(sm, q0, factor, tail=True, cap_power=4, spins=None):
    x, dx = mass_nodes(factor)
    js = spin_nodes(factor) if spins is None else spins
    jmax = max(js)
    q = sm.q
    X = x[:, None]
    z = 1 - 2 * q[None, :] / X
    z0 = 1 - 2 * q0 / x
    nrow = 4 * sm.width + 2
    scal, scal_cap, scal_b, meta_n = [], [], [], []
    blocks, block_cap, block_b, meta_b = [], [], [], []
    w = sm.width

    def equal_rows(a, ref):
        sub = ref[:, None] / (X * X * (X - q))
        b2 = a * X / (X - q) - q ** 3 * sub
        f2 = -a / X
        b3 = a / X ** 2 - q * sub
        out = np.zeros((len(x), nrow))
        out[:, :w] = b2 @ sm.phi.T
        out[:, w:2 * w] = f2 @ sm.phi.T
        out[:, 2 * w:3 * w] = b3 @ sm.phi.T
        out[:, 4 * w] = ref / x ** 2
        out[:, 4 * w + 1] = ref / x ** 4
        return out

    def opposite_rows(a, ref):
        c = (q0 - x)[:, None]
        sub = ref[:, None] / (X * c * (c - q))
        b2 = a * ((X - q) / X) ** 2 + q ** 3 * sub
        f2 = a / X
        b3 = a / (X * (X - q)) + q * sub
        out = np.zeros((len(x), nrow))
        out[:, :w] = b2 @ sm.phi.T
        out[:, w:2 * w] = f2 @ sm.phi.T
        out[:, 2 * w:3 * w] = b3 @ sm.phi.T
        cc = q0 - x
        out[:, 4 * w] = -ref / (x * cc)
        out[:, 4 * w + 1] = -ref / (x * cc ** 3)
        return out

    jset = set(js)
    gens = dict(leg=jacobi_iter(jmax, 0, 0, z), leg0=jacobi_iter(jmax, 0, 0, z0))
    if jmax >= 4:
        gens.update(opp=jacobi_iter(jmax - 4, 0, 8, z), opp0=jacobi_iter(jmax - 4, 0, 8, z0),
                    mix=jacobi_iter(jmax - 4, 4, 4, z))
    cur = {}
    for j in range(jmax + 1):
        cur["leg"] = next(gens["leg"])[1]
        cur["leg0"] = next(gens["leg0"])[1]
        if j >= 4:
            for key in ("opp", "opp0", "mix"):
                cur[key] = next(gens[key])[1]
        if j not in jset:
            continue
        cap = cap_value(j, dx, x, cap_power)
        imp = 2 * j / np.sqrt(x)
        if j < 4:
            if j % 2 == 0:
                scal.append(equal_rows(cur["leg"], cur["leg0"]))
                scal_cap.append(cap); scal_b.append(imp)
                meta_n += [("eq", j, xi) for xi in x]
        elif j % 2:
            scal.append(opposite_rows(cur["opp"], cur["opp0"]))
            scal_cap.append(cap); scal_b.append(imp)
            meta_n += [("opp", j, xi) for xi in x]
        else:
            pref = sqrt((j + 1) * (j + 2) * (j + 3) * (j + 4) / ((j - 3) * (j - 2) * (j - 1) * j))
            off = np.zeros((len(x), nrow))
            off[:, 3 * w:4 * w] = (pref * cur["mix"] * (2 * X - q) / X ** 3) @ sm.phi2.T
            blocks.append(np.stack([equal_rows(cur["leg"], cur["leg0"]),
                                    opposite_rows(cur["opp"], cur["opp0"]), off], axis=1))
            block_cap.append(cap); block_b.append(imp)
            meta_b += [("pair", j, xi) for xi in x]
    if tail:
        b = impact_nodes(factor)
        el = np.zeros((len(b), nrow))
        el[:, :w] = jv(0, b[:, None] * sm.p[None, :]) @ sm.phi.T
        cr = np.zeros((len(b), nrow))
        cr[:, 3 * w:4 * w] = (jv(4, b[:, None] * sm.p[None, :]) * 2 / q ** 2) @ sm.phi2.T
        blocks.append(np.stack([el, el, cr], axis=1))
        block_cap.append(np.full(len(b), np.inf)); block_b.append(b)
        meta_b += [("tail", None, bi) for bi in b]
    return Rays(np.vstack(scal), np.concatenate(blocks), np.concatenate(scal_cap),
                np.concatenate(block_cap), np.concatenate(scal_b), np.concatenate(block_b),
                meta_n, meta_b)


# ----------------------------------------------------------------------------
# lower arcs
# ----------------------------------------------------------------------------

THETA_EDGES = np.array([0.0, 0.002, 0.006, 0.015, 0.03, 0.06, 0.12, 0.25, 0.45, 0.75, 1.1,
                        1.5, 1.9, 2.3, 2.65, 2.9, 3.03, 3.1, 3.13, pi])


@lru_cache(maxsize=None)
def theta_rule(order=20):
    return _panels(THETA_EDGES, order)


def arc(q, order=20):
    """Upper half circle through 1 and q-1 (center q/2). Returns s and ds/(2 pi i) weights
    such that Re sum(w F(s)) = full-circle contour integral by hermitian analyticity."""
    th, wt = theta_rule(order)
    q = np.asarray(q, dtype=float)[..., None]
    rad = (1 - q / 2) * np.exp(1j * th)
    return q / 2 + rad, rad * wt / pi


def arc_rows(sm, q0, f, order=20, g=None):
    """Project amplitude f(s,t) (and optional mixed g(s,t)) onto the six row families."""
    q = sm.q
    s, w = arc(q, order)
    s0, w0 = arc(np.array([q0]), order)
    s0, w0 = s0[0], w0[0]
    F = f(s, -q[:, None])
    F0 = f(s0, -q0 + 0 * s0)
    improve = np.real(((w0 * F0)[None, :] / (s0[None, :] * (s0[None, :] - q[:, None]))).sum(axis=1))
    b2 = np.real((w * F * s * s / (s - q[:, None])).sum(axis=1)) - q ** 3 * improve
    f2 = -np.real((w * F).sum(axis=1))
    b3 = np.real((w * F / s).sum(axis=1)) - q * improve
    mixed = np.zeros_like(q)
    if g is not None:
        mixed = 0.5 * np.real((w * (2 * s - q[:, None]) * g(s, -q[:, None])).sum(axis=1))
    cf3 = np.real((w0 * F0 / s0).sum())
    cf5 = np.real((w0 * F0 / s0 ** 3).sum())
    w_ = sm.width
    out = np.zeros(4 * w_ + 2)
    out[:w_] = b2 @ sm.phi.T
    out[w_:2 * w_] = f2 @ sm.phi.T
    out[2 * w_:3 * w_] = b3 @ sm.phi.T
    out[3 * w_:4 * w_] = mixed @ sm.phi2.T
    out[4 * w_] = cf3
    out[4 * w_ + 1] = cf5
    return out


# ----------------------------------------------------------------------------
# amplitudes (BKZ arXiv:2103.12728 eq. F35, transcribed in BKZ variables)
# ----------------------------------------------------------------------------

def _logs(s, t, E):
    u = -s - t
    return u, np.log(-s), np.log(-t + 0j), np.log(-u), 2 * np.log(E)


def gr_one_loop_parts(s, t, E):
    """Stripped one-loop pure-GR MHV amplitude f = M/(8 pi G <..>^4[..]^4).

    BKZ write M(1+2-3-4+) with equal-helicity channel t_B. Rename t_B -> s (ours),
    s_B -> t, u_B -> u. Prefactor (kappa/2)^2 stu M_tree/(4 pi)^2 -> (G/2pi) x [..].
    The 2/eps IR pole is dropped with mu -> E (resolution scale).
    Returns (soft double-log part, hard remainder), each already times G/(2 pi)=lam/(2pi)
    in units of G; caller multiplies by lam."""
    u, Ls, Lt, Lu, l2E = _logs(s, t, E)
    # BKZ variables
    sB, tB, uB = t, s, u
    LsB, LtB, LuB = Lt - l2E, Ls - l2E, Lu - l2E
    soft = 2 * (uB * LtB * LsB + tB * LsB * LuB + sB * LtB * LuB) / (sB * tB * uB)
    lsu = np.log(-sB + 0j) - np.log(-uB + 0j)
    poly8 = (4 * sB ** 6 + 14 * sB ** 5 * uB + 28 * sB ** 4 * uB ** 2 + 35 * sB ** 3 * uB ** 3
             + 28 * sB ** 2 * uB ** 4 + 14 * sB * uB ** 5 + 4 * uB ** 6)
    poly7 = (sB - uB) * (261 * sB ** 4 + 809 * sB ** 3 * uB + 1126 * sB ** 2 * uB ** 2
                         + 809 * sB * uB ** 3 + 261 * uB ** 4)
    poly6 = (1682 * sB ** 4 + 5303 * sB ** 3 * uB + 7422 * sB ** 2 * uB ** 2 + 5303 * sB * uB ** 3
             + 1682 * uB ** 4)
    hard = poly8 / tB ** 8 * (lsu ** 2 + pi ** 2) + poly7 / (30 * tB ** 7) * lsu + poly6 / (180 * tB ** 6)
    return soft / (2 * pi), hard / (2 * pi)


def matter_one_loop(s, t, counts=SM):
    """Massless minimally coupled matter loops, Dunbar-Norridge (hep-th/9408014) forms
    as organised by BKZ's supersymmetric decomposition; overall chiral sign fixed by the
    positive Weyl cut. Returns the stripped amplitude in units of G (times 1/(2 pi))."""
    u = -s - t
    lt, lu = np.log(-t + 0j), np.log(-u)
    d = lt - lu
    box = d * d + pi ** 2
    tu = t * u
    s2 = s * s
    sc = ((t - u) * (s2 * s2 + 5 * tu * s2 + 30 * tu * tu) * d / (30 * s ** 7)
          + (2 * s2 * s2 + 15 * tu * s2 + 180 * tu * tu) / (180 * s ** 6) - tu ** 3 * box / s ** 8)
    n1 = -(-(s2 + 12 * tu) / (24 * s2 * s2) + tu * tu * box / (2 * s ** 6)
           - (t - u) * (s2 + 6 * tu) * d / (12 * s ** 5))
    n4 = ((t - u) * s * d - tu * box + s2) / (2 * s2 * s2)
    n6 = -box / (2 * s2)
    tot = (counts["scalars"] * sc / 2 + counts["weyl"] * (n1 - sc)
           + counts["vectors"] * (n4 - 4 * n1 + sc)
           + counts["gravitinos"] * (n6 - 6 * n4 + 9 * n1 - sc))
    return tot / (2 * pi)


def bose_minus_fermi(counts=SM):
    return 2 + counts["scalars"] + 2 * (counts["vectors"] - counts["weyl"] - counts["gravitinos"])


# ----------------------------------------------------------------------------
# contacts, Born eigenvalues and the reconstructed interference cut
# ----------------------------------------------------------------------------

def harmonic_frac(n):
    return sum((Fraction(1, k) for k in range(1, n + 1)), Fraction(0))


def beta_frac(a, b):
    return Fraction(factorial(a - 1) * factorial(b - 1), factorial(a + b - 1))


def born_equal(j):
    """Finite equal-helicity Born eigenvalue: int_{-1}^{1} (P_J(z)-1)/(1-z) dz = -2 H_J."""
    return -2 * harmonic_frac(j)


def born_opposite(n):
    """Finite opposite-helicity eigenvalue (J=n+4), claimed -H_n-H_{n+8}+(-1)^n B(8,n+1)."""
    return -harmonic_frac(n) - harmonic_frac(n + 8) + (-1) ** n * beta_frac(8, n + 1)


def _poly_mul(a, b):
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def legendre_shifted(n):
    """Coefficients (in y) of P_n(2y-1) = sum_k (-1)^{n+k} C(n,k) C(n+k,k) y^k."""
    return [Fraction((-1) ** (n + k) * comb(n, k) * comb(n + k, k)) for k in range(n + 1)]


def jacobi08_shifted(n):
    """Coefficients (in y) of P_n^{(0,8)}(2y-1), from the explicit sum
    P_n^{(a,b)}(x) = sum_k C(n+a,n-k) C(n+b,k) ((x-1)/2)^k ((x+1)/2)^{n-k} with x=2y-1."""
    out = [Fraction(0)] * (n + 1)
    for k in range(n + 1):
        c = Fraction(comb(n, n - k) * comb(n + 8, k))
        term = [Fraction(1)]
        for _ in range(k):
            term = _poly_mul(term, [Fraction(-1), Fraction(1)])  # (y-1)
        for _ in range(n - k):
            term = _poly_mul(term, [Fraction(0), Fraction(1)])   # y
        for i, v in enumerate(term):
            out[i] += c * v
    return out


def contact_poly_y(name):
    """Contact polynomial at energy 1 and transfer y-1 (u=-y), as y-coefficients.
    Crossing-symmetric 15B/Gate 2 basis plus the general t<->u symmetric extras."""
    # s=1, t=y-1, u=-y ; sum x^2 = 1 + (y-1)^2 + y^2 ; stu = (y-1)(-y)
    k = [Fraction(2), Fraction(-2), Fraction(2)]
    stu = [Fraction(0), Fraction(1), Fraction(-1)]
    table = {"g0": [Fraction(1)], "g2": k, "g3": stu, "g4": _poly_mul(k, k)}
    return table[name]


def _integrate01(poly):
    return sum((c / (i + 1) for i, c in enumerate(poly)), Fraction(0))


@lru_cache(maxsize=None)
def wave_coefficients(name, equal):
    """Exact expansion coefficients of the contact in P_n(2y-1) (weight 1) or
    P_n^{(0,8)}(2y-1) (weight y^8)."""
    P = contact_poly_y(name)
    deg = len(P) - 1
    out = []
    for n in range(deg + 1):
        if equal:
            num = _integrate01(_poly_mul(P, legendre_shifted(n)))
            out.append((2 * n + 1) * num)
        else:
            w = [Fraction(0)] * 8 + [Fraction(1)]
            num = _integrate01(_poly_mul(_poly_mul(P, jacobi08_shifted(n)), w))
            out.append((2 * n + 9) * num)
    return tuple(out)


DEGREE = {"g0": 0, "g2": 2, "g3": 3, "g4": 4}
NAMES = ("g0", "g2", "g3", "g4")


def contact_value(name, s, t):
    u = -s - t
    k = s * s + t * t + u * u
    return {"g0": 1 + 0 * s, "g2": k, "g3": s * t * u, "g4": k * k}[name]


def H_channel(name, x, other, equal):
    """H_x[P]: angular coefficients of P in channel x multiplied by the finite Born eigenvalues.
    The channel angle obeys z = 1 + 2*other/x."""
    z = 1 + 2 * other / x
    val = 0 * z
    for n, c in enumerate(wave_coefficients(name, equal)):
        if c == 0:
            continue
        h = born_equal(n) if equal else born_opposite(n)
        val = val + float(c * h) * jacobi_value(n, 0, 0 if equal else 8, z)
    return x ** DEGREE[name] * val


def cut_matched(name, s, t, E):
    """F_cut = -(lam/pi)[P/2 sum_x x L_x^2 + sum_x x L_x H_x[P]], in units of lam."""
    u = -s - t
    L = [np.log(-v + 0j) - 2 * np.log(E) for v in (s, t, u)]
    P = contact_value(name, s, t)
    fin = s * L[0] * H_channel(name, s, t, True) + t * L[1] * H_channel(name, t, s, False) \
        + u * L[2] * H_channel(name, u, s, False)
    return -(P * (s * L[0] ** 2 + t * L[1] ** 2 + u * L[2] ** 2) / 2 + fin) / pi


def soft_dressing(name, s, t, E):
    u = -s - t
    ls, lt, lu = [np.log(-v + 0j) - 2 * np.log(E) for v in (s, t, u)]
    return contact_value(name, s, t) * (s * lt * lu + t * ls * lu + u * ls * lt) / pi


def bare_contact_rows(sm, q0, P):
    """Exact residue evaluation of a polynomial contact P(s,t) (callable on floats)."""
    q = sm.q
    b2 = q * q * (P(q, -q) - P(q, -q0 + 0 * q) + P(0 * q, -q0 + 0 * q))
    b3 = P(0 * q, -q) - P(q, -q0 + 0 * q) + P(0 * q, -q0 + 0 * q)
    cf3 = P(0.0, -q0)
    poly = P(Polynomial([0.0, 1.0]), -q0)
    poly = poly if isinstance(poly, Polynomial) else Polynomial([poly])
    coef = np.r_[poly.coef, 0.0, 0.0, 0.0]
    cf5 = coef[2]
    w = sm.width
    out = np.zeros(4 * w + 2)
    out[:w] = b2 @ sm.phi.T
    out[2 * w:3 * w] = b3 @ sm.phi.T
    out[4 * w] = cf3
    out[4 * w + 1] = cf5
    return out


GENERAL_EXTRA = {
    "s1": lambda s, t: s + 0 * t,
    "s2": lambda s, t: s * s + 0 * t,
    "s3": lambda s, t: s ** 3 + 0 * t,
    "s4": lambda s, t: s ** 4 + 0 * t,
    "s2tu": lambda s, t: s * s * t * (-s - t),
}


def select(rays, cut):
    """Causal-diamond projection (Paper II bootstrap truncation): drop every ray with 2J/sqrt(x) > cut
    and every Bessel-tail ray with b > cut. Caps of surviving rays are unchanged."""
    if cut is None:
        return rays
    kn, kb = rays.bn <= cut, rays.bp <= cut
    return Rays(rays.nn[kn], rays.psd[kb], rays.cn[kn], rays.cp[kb], rays.bn[kn], rays.bp[kb],
                [m for m, k in zip(rays.meta_n, kn) if k], [m for m, k in zip(rays.meta_b, kb) if k])


def complete_spins(jmax):
    """Every spin through jmax (the Gate 2 rule keeps 12*factor plus fixed anchors)."""
    return list(range(jmax + 1))


def build(r=8, q0=1e-4, E=0.01, p_min=0.01, factor=8, tail=True, cap_power=4, order=20,
          modes=("none", "cut_matched"), extra=(), spins=None, cut=None, p_order=24, gate2=False, rays=None):
    sm = Smearing(r=r, p_min=p_min, order=p_order, gate2=gate2)
    if rays is None:
        rays = select(heavy_rays(sm, q0, factor, tail=tail, cap_power=cap_power, spins=spins), cut)
    w = sm.width
    pole = np.zeros(4 * w + 2)
    pole[:w] = (1 / sm.q) @ sm.phi.T
    soft = arc_rows(sm, q0, lambda s, t: LAM * gr_one_loop_parts(s, t, E)[0], order)
    hard = arc_rows(sm, q0, lambda s, t: LAM * gr_one_loop_parts(s, t, E)[1], order)
    matter = arc_rows(sm, q0, lambda s, t: LAM * matter_one_loop(s, t), order)
    rational = np.zeros(4 * w + 2)
    rational[3 * w:4 * w] = (LAM * bose_minus_fermi() / (720 * pi * sm.q ** 2)) @ sm.phi2.T
    source = pole + soft + hard + matter + rational
    bare = np.column_stack([bare_contact_rows(sm, q0, lambda s, t, n=n: contact_value(n, s, t))
                            for n in NAMES])
    cols = {}
    for mode in modes:
        if mode == "none":
            cols[mode] = bare
        elif mode == "cut_matched":
            cols[mode] = bare + np.column_stack([arc_rows(sm, q0, lambda s, t, n=n: LAM * cut_matched(n, s, t, E), order)
                                                 for n in NAMES])
        elif mode == "soft":
            cols[mode] = bare + np.column_stack([arc_rows(sm, q0, lambda s, t, n=n: LAM * soft_dressing(n, s, t, E), order)
                                                 for n in NAMES])
    extras = np.column_stack([bare_contact_rows(sm, q0, GENERAL_EXTRA[k]) for k in extra]) if extra else None
    parts = dict(pole=pole, soft=soft, hard=hard, matter=matter, rational=rational)
    return dict(sm=sm, rays=rays, source=source, cols=cols, extras=extras, parts=parts,
                config=dict(r=r, q0=q0, E=E, p_min=p_min, factor=factor, tail=tail, cap_power=cap_power,
                            jmax=max(spins) if spins else max(spin_nodes(factor)), cut=cut))


def wave_rows(lam=LAM, channels=("equal",), energies=(0.5, 0.75, 1.0)):
    """Tree contact partial waves a_J(s) per unit Wilson coefficient (16 pi convention).
    equal: J=0,2,4 ; opposite: J=4..8 (n=0..4)."""
    rows, labels = [], []
    for ch in channels:
        eq = ch == "equal"
        js = (0, 2, 4) if eq else (4, 5, 6, 7, 8)
        for s in energies:
            for j in js:
                n = j if eq else j - 4
                row = []
                for name in NAMES:
                    c = wave_coefficients(name, eq)
                    cj = c[n] if n < len(c) else Fraction(0)
                    row.append(lam * float(cj) / (2 * (2 * j + 1)) * s ** (DEGREE[name] + 4))
                rows.append(row)
                labels.append((ch, s, j))
    return np.array(rows), labels
