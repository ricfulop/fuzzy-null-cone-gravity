# Provenance: verbatim copy of f82aad1:exploratory/wave21_track21c_rigid_e7_proton_safety/geometry.py (Wave 21 Track 21C, read with git show; this line added).
"""Exact toric geometry of the Li-Taylor rigid E7 base (arXiv:2401.00040, section 5).

X is a toric 4-fold (an iterated P1-bundle over the toric dP2), B a divisor in X,
Sigma = B.sigma_A the E7 gauge divisor (dP6) and C56 = B.sigma_A.(F_E1 + 4F_E2 + 4F_F).

Two independent intersection rings are built (erratum 20 cross-check):
  * route 1 (fan): distinct-ray cones have intersection 1/|det| (= 1, smooth), repeated
    rays are removed with linear equivalences;
  * route 2 (bundle): H*(dP2) with sigma^2 = -sigma c1 and sigma_A^2 = -sigma_A(4 sigma + 3 e1),
    normalized by int_X sigma_A sigma pt = 1.
All arithmetic is exact (Fraction / int).
"""
from __future__ import annotations

import itertools
from fractions import Fraction as Fr
from functools import lru_cache

# ---------------------------------------------------------------- fan data (G001)
RAYS = {
    1: (1, 0, 0, 0),
    2: (0, 1, 0, 0),
    3: (-1, -1, -1, 0),
    4: (-1, 0, -1, -3),
    5: (0, -1, -1, 0),
    6: (0, 0, -1, -4),
    7: (0, 0, 1, 0),
    8: (0, 0, 0, -1),
    9: (0, 0, 0, 1),
}
DP2_CYCLE = (1, 2, 4, 3, 5)          # cyclic order of the dP2 rays
ADJ = {frozenset((DP2_CYCLE[i], DP2_CYCLE[(i + 1) % 5])) for i in range(5)}
MAX_CONES = sorted(
    tuple(sorted((*pair, f, g))) for pair in ADJ for f in (6, 7) for g in (8, 9)
)

# Basis of Pic(X): (s, e1, e2, f, a) = (F_sigma, F_E1, F_E2, F_F, sigma_A) = (D6, D4, D5, D3, D8)
BASIS = ("s", "e1", "e2", "f", "a")
CLASS = {  # divisor class of each ray in BASIS coordinates (paper's list)
    1: (0, 1, 0, 1, 0),
    2: (0, 0, 1, 1, 0),
    3: (0, 0, 0, 1, 0),
    4: (0, 1, 0, 0, 0),
    5: (0, 0, 1, 0, 0),
    6: (1, 0, 0, 0, 0),
    7: (1, 1, 1, 1, 0),
    8: (0, 0, 0, 0, 1),
    9: (4, 3, 0, 0, 1),
}
B_CLASS = (5, 5, 2, 3, 1)            # sigma_A + 5F_sigma + 5F_E1 + 2F_E2 + 3F_F
SIGMA_A = (0, 0, 0, 0, 1)
RESTRICTED = ("s", "e1", "e2", "f")  # restricted basis on Sigma, order (sigma, E1, E2, F)
D56 = (0, 1, 4, 4, 0)                # F_E1 + 4F_E2 + 4F_F
# Kahler generators (paper): t1..t5
KAHLER_GENS = (
    (0, 1, 0, 1, 0),   # F_E1 + F_F
    (0, 0, 1, 1, 0),   # F_E2 + F_F
    (0, 1, 1, 1, 0),   # F_E1 + F_E2 + F_F
    (1, 1, 1, 1, 0),   # F_sigma + F_E1 + F_E2 + F_F
    (4, 4, 4, 4, 1),   # sigma_A + 4F_sigma + 4F_E1 + 4F_E2 + 4F_F
)


def det(m):
    m = [list(map(Fr, r)) for r in m]
    n = len(m)
    d = Fr(1)
    for c in range(n):
        p = next((r for r in range(c, n) if m[r][c] != 0), None)
        if p is None:
            return Fr(0)
        if p != c:
            m[c], m[p] = m[p], m[c]
            d = -d
        d *= m[c][c]
        for r in range(c + 1, n):
            f = m[r][c] / m[c][c]
            for k in range(c, n):
                m[r][k] -= f * m[c][k]
    return d


def check_fan():
    """Linear relations reproduce the paper's classes; all maximal cones are smooth."""
    for j in range(4):
        tot = [0] * 5
        for r, v in RAYS.items():
            for k in range(5):
                tot[k] += v[j] * CLASS[r][k]
        assert tot == [0] * 5, (j, tot)
    for cone in MAX_CONES:
        assert abs(det([RAYS[r] for r in cone])) == 1
    return True


# ---------------------------------------------------------------- route 1: fan
@lru_cache(maxsize=None)
def _ray_product(rays: tuple) -> Fr:
    """int_X prod D_rho for a multiset of 4 rays (sorted tuple)."""
    support = set(rays)
    cone = next((c for c in MAX_CONES if support <= set(c)), None)
    if cone is None:
        return Fr(0)
    if len(support) == 4:
        return Fr(1)
    # replace one copy of a repeated ray using the dual-basis element m of the cone:
    # <m, v_rep> = 1 and <m, v_r> = 0 for the other rays of the cone, so the number of
    # repeated copies drops by one at every step (termination).
    rep = next(r for r in rays if rays.count(r) > 1)
    basis = [RAYS[r] for r in cone]
    inv = _inverse([list(map(Fr, row)) for row in basis])   # rows of basis . m_cols = I
    m = [inv[i][cone.index(rep)] for i in range(4)]
    for r in cone:
        assert sum(m[i] * RAYS[r][i] for i in range(4)) == (1 if r == rep else 0)
    rest = list(rays)
    rest.remove(rep)
    total = Fr(0)
    for r, w in RAYS.items():          # D_rep = -sum_{r != rep} <m, v_r> D_r
        if r == rep:
            continue
        c = sum(m[i] * w[i] for i in range(4))
        if c:
            total -= c * _ray_product(tuple(sorted(rest + [r])))
    return total


def _inverse(m):
    """Exact inverse of a square Fraction matrix (Gauss-Jordan)."""
    n = len(m)
    a = [row[:] + [Fr(int(i == j)) for j in range(n)] for i, row in enumerate(m)]
    for c in range(n):
        p = next(r for r in range(c, n) if a[r][c] != 0)
        a[c], a[p] = a[p], a[c]
        pv = a[c][c]
        a[c] = [x / pv for x in a[c]]
        for r in range(n):
            if r != c and a[r][c] != 0:
                f = a[r][c]
                a[r] = [x - f * y for x, y in zip(a[r], a[c])]
    return [row[n:] for row in a]


def _basis_to_rays():
    """Each basis divisor as a single ray: s=D6, e1=D4, e2=D5, f=D3, a=D8."""
    return {0: 6, 1: 4, 2: 5, 3: 3, 4: 8}


@lru_cache(maxsize=None)
def int4_fan(i: int, j: int, k: int, l: int) -> Fr:
    b2r = _basis_to_rays()
    return _ray_product(tuple(sorted((b2r[i], b2r[j], b2r[k], b2r[l]))))


# ---------------------------------------------------------------- route 2: bundle
# H*(dP2) basis f, e1, e2; f^2 = e1^2 = e2^2 = -1, f.e1 = f.e2 = 1, e1.e2 = 0.
DP2_FORM = {(0, 0): -1, (1, 1): -1, (2, 2): -1, (0, 1): 1, (1, 0): 1,
            (0, 2): 1, (2, 0): 1, (1, 2): 0, (2, 1): 0}


def _poly_mul(p, q):
    out = {}
    for m1, c1 in p.items():
        for m2, c2 in q.items():
            m = tuple(x + y for x, y in zip(m1, m2))
            out[m] = out.get(m, 0) + c1 * c2
    return {m: c for m, c in out.items() if c}


def _reduce(p):
    """Reduce monomials s^i a^j f^x e1^y e2^z using a^2 = -a(4s+3e1), s^2 = -s(f+e1+e2)."""
    p = dict(p)
    changed = True
    while changed:
        changed = False
        for m, c in list(p.items()):
            s_, a_, f_, e1_, e2_ = m
            if a_ >= 2:
                del p[m]
                for dm, dc in (((1, -1, 0, 0, 0), -4), ((0, -1, 0, 1, 0), -3)):
                    mm = tuple(x + y for x, y in zip(m, dm))
                    p[mm] = p.get(mm, 0) + c * dc
                changed = True
            elif s_ >= 2:
                del p[m]
                for dm in ((-1, 0, 1, 0, 0), (-1, 0, 0, 1, 0), (-1, 0, 0, 0, 1)):
                    mm = tuple(x + y for x, y in zip(m, dm))
                    p[mm] = p.get(mm, 0) - c
                changed = True
        p = {m: c for m, c in p.items() if c}
    return p


def _integrate(p):
    tot = Fr(0)
    for (s_, a_, f_, e1_, e2_), c in _reduce(p).items():
        if s_ == 1 and a_ == 1 and f_ + e1_ + e2_ == 2:
            idx = [0] * f_ + [1] * e1_ + [2] * e2_
            tot += c * DP2_FORM[(idx[0], idx[1])]
    return tot


_GEN = {0: (1, 0, 0, 0, 0), 1: (0, 0, 0, 1, 0), 2: (0, 0, 0, 0, 1), 3: (0, 0, 1, 0, 0), 4: (0, 1, 0, 0, 0)}
# basis index -> monomial exponent in (s, a, f, e1, e2)


@lru_cache(maxsize=None)
def int4_bundle(i, j, k, l):
    p = {(0, 0, 0, 0, 0): 1}
    for b in (i, j, k, l):
        p = _poly_mul(p, {_GEN[b]: 1})
    return _integrate(p)


# ---------------------------------------------------------------- multilinear helpers
def int4(d1, d2, d3, d4, ring=int4_fan) -> Fr:
    tot = Fr(0)
    for i, j, k, l in itertools.product(range(5), repeat=4):
        c = d1[i] * d2[j] * d3[k] * d4[l]
        if c:
            tot += c * ring(i, j, k, l)
    return tot


def e(i):
    v = [0] * 5
    v[i] = 1
    return tuple(v)


def lin(*terms):
    """lin((c, vec), ...) -> sum c*vec."""
    out = [Fr(0)] * 5
    for c, v in terms:
        for k in range(5):
            out[k] += Fr(c) * v[k]
    return tuple(out)


K_X = lin(*[(-1, CLASS[r]) for r in RAYS])


def restricted_vec(name):
    return e(BASIS.index(name))


def gram_sigma(ring=int4_fan):
    """M_{alpha beta} = B.sigma_A.D_alpha.D_beta on (sigma, E1, E2, F)."""
    R = [restricted_vec(n) for n in RESTRICTED]
    return [[int4(B_CLASS, SIGMA_A, x, y, ring) for y in R] for x in R]


def k_sigma_pairings(ring=int4_fan):
    """D_alpha . K_Sigma with K_Sigma = (K_X + B + sigma_A).B.sigma_A (adjunction twice)."""
    KS = lin((1, K_X), (1, B_CLASS), (1, SIGMA_A))
    return [int4(KS, B_CLASS, SIGMA_A, restricted_vec(n), ring) for n in RESTRICTED], KS


def paper_minus_k_sigma_pairings(ring=int4_fan):
    """Paper: -K_Sigma = sigma_A (2 Fs FE1 + 2 Fs FE2 + 3 Fs FF + 3 FE1 FF), paired with D."""
    s, e1, e2, f, a = (e(i) for i in range(5))
    out = []
    for n in BASIS:
        D = restricted_vec(n)
        v = (2 * int4(a, s, e1, D, ring) + 2 * int4(a, s, e2, D, ring)
             + 3 * int4(a, s, f, D, ring) + 3 * int4(a, e1, f, D, ring))
        out.append(v)
    return out


def kahler_class(t):
    return lin(*[(t[i], KAHLER_GENS[i]) for i in range(5)])


def walls():
    """3-dimensional cones (torus-invariant curves)."""
    ws = set()
    for c in MAX_CONES:
        for sub in itertools.combinations(c, 3):
            ws.add(sub)
    return sorted(ws)


def curve_pairing(D, wall, ring=int4_fan):
    """D . C_wall with C_wall = D_a D_b D_c (smooth fan)."""
    a, b, c = (CLASS[r] for r in wall)
    return int4(D, a, b, c, ring)


def nef_check():
    """Each Kahler generator is nef; the generators are a Z-basis of Pic(X)."""
    for g in KAHLER_GENS:
        assert all(curve_pairing(g, w) >= 0 for w in walls()), g
    assert abs(det(KAHLER_GENS)) == 1
    # the five generators span the nef cone: every wall curve class has a dual
    # generator pairing; record the pairing matrix (curves x generators)
    return [[curve_pairing(g, w) for g in KAHLER_GENS] for w in walls()]


def volumes(t):
    """tau_Sigma, Vol(B), tau of each toric divisor of B, volume of each wall curve."""
    J = kahler_class(t)
    tau_sigma = Fr(1, 2) * int4(J, J, B_CLASS, SIGMA_A)
    vol_b = Fr(1, 6) * int4(J, J, J, B_CLASS)
    tau_div = {r: Fr(1, 2) * int4(J, J, B_CLASS, CLASS[r]) for r in RAYS}
    curves = {w: curve_pairing(J, w) for w in walls()}
    return tau_sigma, vol_b, tau_div, curves


def primitivity_weights(t):
    """w_alpha = J.B.sigma_A.D_alpha; a flux row phi is primitive iff sum phi_alpha w_alpha = 0."""
    J = kahler_class(t)
    return [int4(J, B_CLASS, SIGMA_A, restricted_vec(n)) for n in RESTRICTED]


def summary():
    check_fan()
    # cross-check the two rings on every basis 4-tuple
    mism = [(q, int4_fan(*q), int4_bundle(*q)) for q in itertools.combinations_with_replacement(range(5), 4)
            if int4_fan(*q) != int4_bundle(*q)]
    M = gram_sigma()
    M2 = gram_sigma(int4_bundle)
    kp, KS = k_sigma_pairings()
    KSigma2 = int4(KS, KS, B_CLASS, SIGMA_A)
    pk = paper_minus_k_sigma_pairings()
    mk = [-int4(KS, B_CLASS, SIGMA_A, restricted_vec(n)) for n in BASIS]
    m56 = [int4(B_CLASS, SIGMA_A, D56, restricted_vec(n)) for n in RESTRICTED]
    c56_sq = int4(B_CLASS, SIGMA_A, D56, D56)
    c56_k = int4(KS, B_CLASS, SIGMA_A, D56)
    genus56 = (c56_sq + c56_k) / 2 + 1
    return {
        "ring_mismatches": len(mism),
        "gram_M": [[int(x) for x in r] for r in M],
        "gram_M_bundle_route_equal": M == M2,
        "K_Sigma_dot_D": [int(x) for x in kp],
        "K_Sigma_squared": int(KSigma2),
        "minus_K_Sigma_matches_paper": pk == mk,
        "C56_dot_D": [int(x) for x in m56],
        "C56_squared": int(c56_sq),
        "genus_C56": int(genus56),
        "chi_O_Sigma_check": int(KSigma2),
    }


if __name__ == "__main__":
    import json
    print(json.dumps(summary(), indent=1))
    pm = nef_check()
    print("walls", len(walls()), "nef ok")
    t = (Fr(3), Fr(3) - 3 * Fr(1, 2), Fr(3) - Fr(1, 2), Fr(1), Fr(1, 2))
    print("primitivity weights", primitivity_weights(t))
