"""Independent re-implementation (erratum 20) of the Gamma-equivariant line-bundle cohomology on
the tetraquadric, used to cross-check results/cohomology_exact.json.

Run:  uv run --isolated --no-project --with python-flint==0.7.1 python -I -B xcheck_independent.py

Independence from ambient.py / koszul.py:
  * H^0(P1, O(d)) action: general GL2 substitution x_j -> sum_l M[j][l] x_l, expanded binomially.
  * H^1(P1, O(-n)) is never built from Laurent substitution.  It is the Serre dual of
    H^0(P1, O(n-2)) twisted by det^{-1}:  rho_1(g) = det(g)^{-1} * rho_0(g^{-1})^T, and
    multiplication by a monomial on H^1 is the transpose of multiplication on the dual H^0.
  * Ambient (P1)^4 groups are Kronecker products; isotypic ranks come from the Reynolds projector
    4 P_chi = sum_g chi(g) rho(g); all ranks are python-flint nmod_mat ranks modulo 998244353.
Input: the seed polynomial stored in results/geometry_checks.json (coefficients), rebuilt here
from the invariant monomial orbits and re-checked for Gamma-invariance with the general action.
"""
from __future__ import annotations

import json
import os
import sys
from fractions import Fraction
from itertools import product
from math import comb

HERE = os.path.dirname(os.path.abspath(__file__))
PRIME = 998244353

import flint  # noqa: E402

# Gamma on each P1 as 2x2 integer matrices (rows: images of x0, x1 as combos of x0, x1)
E = ((1, 0), (0, 1))
G1 = ((1, 0), (0, -1))
G2 = ((0, 1), (1, 0))


def mmul(a, b):
    return tuple(tuple(sum(a[i][k] * b[k][j] for k in range(2)) for j in range(2)) for i in range(2))


def det(a):
    return a[0][0] * a[1][1] - a[0][1] * a[1][0]


def inv(a):
    d = det(a)
    return ((Fraction(a[1][1], d), Fraction(-a[0][1], d)), (Fraction(-a[1][0], d), Fraction(a[0][0], d)))


ELEMENTS = [E, G1, G2, mmul(G1, G2)]
CHARS = {(0, 0): [1, 1, 1, 1], (1, 0): [1, -1, 1, -1], (0, 1): [1, 1, -1, -1], (1, 1): [1, -1, -1, 1]}


def h0_basis(d):
    return [(i, d - i) for i in range(d + 1)]  # x0^i x1^(d-i)


def poly_mul(p, q):
    out = {}
    for (a, b), c in p.items():
        for (e, f), g in q.items():
            out[(a + e, b + f)] = out.get((a + e, b + f), 0) + c * g
    return out


def poly_pow(p, n):
    r = {(0, 0): 1}
    for _ in range(n):
        r = poly_mul(r, p)
    return r


def rho0(M, d):
    """Matrix of the substitution action on H^0(O(d)) in basis h0_basis(d): column j = image of basis j."""
    basis = h0_basis(d)
    idx = {m: i for i, m in enumerate(basis)}
    lin0 = {(1, 0): M[0][0], (0, 1): M[0][1]}
    lin1 = {(1, 0): M[1][0], (0, 1): M[1][1]}
    mat = [[Fraction(0)] * len(basis) for _ in basis]
    for j, (i0, i1) in enumerate(basis):
        img = poly_mul(poly_pow(lin0, i0), poly_pow(lin1, i1))
        for mono, c in img.items():
            if c:
                mat[idx[mono]][j] += c
    return mat


def transpose(m):
    return [list(r) for r in zip(*m)] if m else []


def factor_rep(M, d):
    """(type, matrix) of the action of M on the unique nonzero cohomology of O(d) on P1."""
    if d >= 0:
        return 0, rho0(M, d)
    if d <= -2:
        n = -d
        Minv = inv(M)
        r = rho0(Minv, n - 2)
        dt = Fraction(1, det(M))
        return 1, [[dt * x for x in row] for row in transpose(r)]
    return None, []


def factor_dim(d):
    if d >= 0:
        return d + 1
    if d <= -2:
        return -d - 1
    return 0


def factor_mult(c, src_d, tgt_d):
    """Multiplication by the monomial x0^c x1^(e) (degree tgt_d - src_d) on one P1 factor."""
    deg = tgt_d - src_d
    e = deg - c
    if src_d >= 0 and tgt_d >= 0:
        sb, tb = h0_basis(src_d), h0_basis(tgt_d)
        tidx = {m: i for i, m in enumerate(tb)}
        mat = [[0] * len(sb) for _ in tb]
        for j, (a, b) in enumerate(sb):
            mat[tidx[(a + c, b + e)]][j] = 1
        return mat
    if src_d <= -2 and tgt_d <= -2:
        # dual: multiplication H^0(O(-tgt_d-2)) -> H^0(O(-src_d-2)), then transpose
        dual = factor_mult(c, -tgt_d - 2, -src_d - 2)
        return transpose(dual)
    return None


def kron(a, b):
    ra, ca = len(a), len(a[0]) if a else 0
    rb, cb = len(b), len(b[0]) if b else 0
    out = [[0] * (ca * cb) for _ in range(ra * rb)]
    for i in range(ra):
        for j in range(ca):
            x = a[i][j]
            if x:
                for k in range(rb):
                    row = out[i * rb + k]
                    bk = b[k]
                    for l in range(cb):
                        if bk[l]:
                            row[j * cb + l] += x * bk[l]
    return out


def kron_all(ms):
    out = [[1]]
    for m in ms:
        out = kron(out, m)
    return out


def ambient(k):
    """(q, dim, group matrices) for H^*((P1)^4, O(k)); q None if zero."""
    q = 0
    for d in k:
        if d == -1:
            return None, 0, None
        if d <= -2:
            q += 1
    dim = 1
    for d in k:
        dim *= factor_dim(d)
    mats = []
    for g in ELEMENTS:
        mats.append(kron_all([factor_rep(g, d)[1] for d in k]))
    return q, dim, mats


def mult_matrix(poly, src_k, tgt_k):
    total = None
    for mono, c in poly.items():
        parts = []
        for (e0, e1), sd, td in zip(mono, src_k, tgt_k):
            m = factor_mult(e0, sd, td)
            if m is None:
                return None
            parts.append(m)
        km = kron_all(parts)
        if total is None:
            total = [[c * x for x in row] for row in km]
        else:
            for i, row in enumerate(km):
                for j, x in enumerate(row):
                    if x:
                        total[i][j] += c * x
    return total


def to_mod(m):
    out = []
    for row in m:
        r = []
        for x in row:
            x = Fraction(x)
            r.append(int(x.numerator) * pow(int(x.denominator), -1, PRIME) % PRIME)
        out.append(r)
    return out


def rank(m):
    if not m or not m[0]:
        return 0
    mm = to_mod(m)
    return flint.nmod_mat(len(mm), len(mm[0]), [x for r in mm for x in r], PRIME).rank()


def matmul(a, b):
    n, kdim, p = len(a), len(b), len(b[0]) if b else 0
    out = [[0] * p for _ in range(n)]
    for i in range(n):
        ai = a[i]
        for k in range(kdim):
            x = ai[k]
            if x:
                bk = b[k]
                for j in range(p):
                    if bk[j]:
                        out[i][j] += x * bk[j]
    return out


def projector(mats, chi):
    n = len(mats[0])
    P = [[0] * n for _ in range(n)]
    for c, m in zip(chi, mats):
        for i in range(n):
            for j in range(n):
                if m[i][j]:
                    P[i][j] += c * m[i][j]
    return P


def cohomology(k, poly):
    tk = tuple(k)
    sk = tuple(x - 2 for x in k)
    qs, ds, ms = ambient(sk)
    qt, dt, mt = ambient(tk)
    M = mult_matrix(poly, sk, tk) if (qs is not None and qt is not None and qs == qt) else None
    out = {}
    for lab, chi in CHARS.items():
        h = [0, 0, 0, 0]
        ns = rank(projector(ms, chi)) if ds else 0
        nt = rank(projector(mt, chi)) if dt else 0
        r = rank(matmul(M, projector(ms, chi))) if (M is not None and ds) else 0
        if qt is not None and dt and qt <= 3:
            h[qt] += nt - r
        if qs is not None and ds and qs >= 1:
            h[qs - 1] += ns - r
        out[f"{lab[0]},{lab[1]}"] = h
    return out


def act_poly(poly, g):
    """Apply the substitution g on every factor to a polynomial in (P1)^4 (general expansion)."""
    out = {}
    for mono, c in poly.items():
        terms = {tuple(): c}
        for (e0, e1) in mono:
            lin0 = {(1, 0): g[0][0], (0, 1): g[0][1]}
            lin1 = {(1, 0): g[1][0], (0, 1): g[1][1]}
            f = poly_mul(poly_pow(lin0, e0), poly_pow(lin1, e1))
            new = {}
            for t, tc in terms.items():
                for m, fc in f.items():
                    if fc:
                        key = t + (m,)
                        new[key] = new.get(key, 0) + tc * fc
            terms = new
        for t, tc in terms.items():
            if tc:
                out[t] = out.get(t, 0) + tc
    return {m: c for m, c in out.items() if c}


def load_poly():
    """Rebuild the seed polynomial from the exact table input (monomial dict saved by reproduce)."""
    with open(os.path.join(HERE, "results", "seed_polynomial.json")) as fh:
        d = json.load(fh)
    poly = {}
    for item in d["terms"]:
        mono = tuple(tuple(x) for x in item["mono"])
        poly[mono] = item["c"]
    return poly


def main():
    poly = load_poly()
    inv_ok = all(act_poly(poly, g) == poly for g in ELEMENTS)
    with open(os.path.join(HERE, "results", "cohomology_exact.json")) as fh:
        ref = json.load(fh)["table"]
    mism = []
    for key, v in ref.items():
        k = tuple(int(x) for x in key.split(","))
        got = cohomology(k, poly)
        if got != v["chars"]:
            mism.append({"k": key, "independent": got, "primary": v["chars"]})
    # group relations in the independent representation on a few spaces
    rel_ok = True
    for k in [(1, 1, 0, 0), (-3, 1, 0, 2), (2, -2, 0, 0), (-2, -2, -2, -2)]:
        q, d, mats = ambient(k)
        if not d:
            continue
        for a in mats:
            for b in mats:
                ab = matmul(a, b)
                if ab not in mats:
                    rel_ok = False
    res = {"prime": PRIME, "n_bundles": len(ref), "poly_invariant": inv_ok, "group_relations": rel_ok,
           "mismatches": mism, "agree": (not mism) and inv_ok and rel_ok}
    with open(os.path.join(HERE, "results", "xcheck_independent.json"), "w") as fh:
        json.dump(res, fh, indent=1, sort_keys=True, allow_nan=False)
    print(json.dumps({k: res[k] for k in ("n_bundles", "poly_invariant", "group_relations", "agree")}),
          "mismatches", len(mism))


if __name__ == "__main__":
    main()
