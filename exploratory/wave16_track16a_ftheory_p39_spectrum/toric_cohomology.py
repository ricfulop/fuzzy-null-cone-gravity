"""Exact line-bundle cohomology on the smooth complete toric threefold P39.

Cox-Little-Schenck Thm 9.1.3: for D = sum a_r D_r,
  H^i(X, O(D))_m  =  reduced H^{i-1}( Sigma|_{N(m)} ),   N(m) = {r : <m,v_r> < -a_r},
where Sigma|_N is the full subcomplex of the (simplicial, complete) fan on the
ray set N (the empty complex has reduced H^{-1} = Q).  Contributing m are
grouped by sign pattern N; for each N with nonzero reduced cohomology we
count lattice points of the polyhedron P_N = {m : <m,v_r> <= -a_r-1 (r in N),
<m,v_r> >= -a_r (r not in N)}.  Boundedness of every contributing P_N is
verified exactly (recession cone {0}) before counting.
"""
from __future__ import annotations

from fractions import Fraction as Fr
from functools import lru_cache
from itertools import combinations, product

import p39_base as pb
import toric_core as tc

RAYS = pb.RAYS
N = len(RAYS)


@lru_cache(None)
def faces():
    fs = set()
    for c in pb.cones():
        for r in range(1, 4):
            for s in combinations(c, r):
                fs.add(frozenset(s))
    return fs


def reduced_betti(Nset):
    """Reduced Betti numbers (over Q) of the full subcomplex on Nset (1-based ray labels)."""
    if not Nset:
        return {-1: 1}
    simp = {k: sorted([tuple(sorted(s)) for s in faces() if len(s) == k + 1 and s <= Nset]) for k in range(3)}
    # boundary matrices d_k: C_k -> C_{k-1}
    idx = {k: {s: i for i, s in enumerate(simp[k])} for k in range(3)}

    def rank_d(k):
        if k == 0:
            return 1 if simp[0] else 0          # augmentation C_0 -> Q
        rows = []
        for s in simp[k]:
            row = [0] * len(simp[k - 1])
            for t in range(len(s)):
                face = s[:t] + s[t + 1:]
                row[idx[k - 1][face]] = (-1) ** t
            rows.append(row)
        if not rows or not simp[k - 1]:
            return 0
        return tc.rank_q(rows, len(simp[k - 1]))

    ranks = {k: rank_d(k) for k in range(3)}
    ranks[3] = 0
    out = {}
    for k in range(3):
        dimc = len(simp[k])
        b = dimc - ranks[k] - ranks[k + 1]
        if b:
            out[k] = b
    return out


@lru_cache(None)
def betti_of_mask(mask):
    Ns = frozenset(r + 1 for r in range(N) if (mask >> r) & 1)
    return reduced_betti(Ns)


def _vertices_bound(a, mask):
    """Exact max |coordinate| over feasible vertices of P_mask, and boundedness flag."""
    signed = []
    rhs = []
    for r in range(N):
        v = RAYS[r]
        if (mask >> r) & 1:
            signed.append(tuple(-x for x in v))       # <m,-v> >= a_r + 1
            rhs.append(a[r] + 1)
        else:
            signed.append(tuple(v))                   # <m,v> >= -a_r
            rhs.append(-a[r])
    # recession cone {u : <u,w> >= 0 all w} == {0} ?
    if tc.rank_q([list(w) for w in signed], 3) < 3:
        return None, False
    bounded = True
    for i, j in combinations(range(N), 2):
        u = (signed[i][1] * signed[j][2] - signed[i][2] * signed[j][1],
             signed[i][2] * signed[j][0] - signed[i][0] * signed[j][2],
             signed[i][0] * signed[j][1] - signed[i][1] * signed[j][0])
        if u == (0, 0, 0):
            continue
        for uu in (u, tuple(-x for x in u)):
            if all(tc.dot(uu, w) >= 0 for w in signed):
                bounded = False
    if not bounded:
        return None, False
    best = 0
    for i, j, k in combinations(range(N), 3):
        M = [[Fr(x) for x in signed[t]] + [Fr(rhs[t])] for t in (i, j, k)]
        R, piv = tc.rref(M, 4)
        if piv != [0, 1, 2]:
            continue
        m = [R[0][3], R[1][3], R[2][3]]
        if all(sum(mm * w for mm, w in zip(m, signed[t])) >= rhs[t] for t in range(N)):
            best = max(best, max(abs(x) for x in m))
    return best, True


class _BoxTooSmall(RuntimeError):
    def __init__(self, need):
        super().__init__(f"box too small: need {need}")
        self.need = need


def cohomology(a, want_points=False):
    """h^i(P39, O(sum a_r D_r)), i = 0..3, exact (see module docstring).
    The enumeration box starts at 6 + 3 max|a_r| and grows until every contributing
    polyhedron has all its vertices strictly inside it."""
    B = 6 + 3 * max(1, max(abs(int(x)) for x in a))
    while True:
        try:
            return _cohomology_box(a, B, want_points)
        except _BoxTooSmall as exc:
            B = exc.need + 2


def _cohomology_box(a, B, want_points):
    import numpy as np
    a = list(map(int, a))
    rng = np.arange(-B, B + 1, dtype=np.int64)
    M = np.stack(np.meshgrid(rng, rng, rng, indexing="ij"), axis=-1).reshape(-1, 3)
    V = np.array(RAYS, dtype=np.int64).T            # 3 x N
    vals = M @ V                                      # points x N
    neg = vals < -np.array(a, dtype=np.int64)[None, :]
    masks = (neg.astype(np.int64) * (1 << np.arange(N, dtype=np.int64))[None, :]).sum(axis=1)
    uniq, counts = np.unique(masks, return_counts=True)
    h = [0, 0, 0, 0]
    pts = {0: [], 1: [], 2: [], 3: []}
    for mk, cnt in zip(uniq.tolist(), counts.tolist()):
        betti = betti_of_mask(mk)
        if not betti:
            continue
        bound, bounded = _vertices_bound(a, mk)
        if not bounded:
            raise RuntimeError(f"unbounded contributing pattern {mk:011b}")
        if bound >= B:
            raise _BoxTooSmall(int(bound))
        for k, b in betti.items():
            h[k + 1] += b * cnt
        if want_points:
            sel = M[masks == mk]
            for k, b in betti.items():
                pts[k + 1].extend((tuple(int(x) for x in m), mk, b) for m in sel.tolist())
    # completeness: every pattern with nonzero reduced cohomology whose polyhedron has a feasible
    # vertex outside the box would have been missed; check all patterns that are bounded & nonempty
    if want_points:
        return h, pts
    return h


def completeness_check(a):
    """Exhaustive check over all 2^11 patterns with nonzero reduced cohomology: each such polyhedron
    is bounded and its vertices lie strictly inside the enumeration box."""
    a = list(map(int, a))
    B = 6 + 3 * max(1, max(abs(x) for x in a))
    bad = []
    for mk in range(1 << N):
        if not betti_of_mask(mk):
            continue
        bound, bounded = _vertices_bound(a, mk)
        if bounded and bound is not None and bound >= B:
            bad.append(mk)
        if not bounded:
            # unbounded polyhedra must be empty for finite cohomology; record
            bad.append(("unbounded", mk))
    return bad


def chi_HRR(a):
    """Euler characteristic by Hirzebruch-Riemann-Roch on B (exact)."""
    Dp = tc.p_add(*[pb.D(i, c) for i, c in enumerate(a, start=1) if c]) if any(a) else {}
    K = pb.Kbar()
    c2 = pb.c2()
    # td = 1 + c1/2 + (c1^2+c2)/12 + c1 c2/24 ; ch = 1 + D + D^2/2 + D^3/6
    def I(p):
        return pb.integrate(p)
    D2 = tc.p_mul(Dp, Dp) if Dp else {}
    D3 = tc.p_mul(D2, Dp) if Dp else {}
    val = (I(D3) / 6 + I(tc.p_mul(D2, K)) / 4 + I(tc.p_mul(Dp, tc.p_add(tc.p_mul(K, K), c2))) / 12
           + I(tc.p_mul(K, c2)) / 24) if Dp else I(tc.p_mul(K, c2)) / 24
    return val


def divisor_vector(**kw):
    a = [0] * N
    for k, v in kw.items():
        a[int(k[1:]) - 1] += v
    return a


KBAR = [1] * N
