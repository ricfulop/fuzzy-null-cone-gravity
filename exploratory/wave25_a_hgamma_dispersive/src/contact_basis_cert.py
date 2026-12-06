"""A3b G0c certificate (D59, @swift-basalt #1662/#1784): exact global ranks of the dimension-8 gamma gamma h h
contact basis, as an upper and lower bound at once.

Slice. In one helicity sector every Bose-symmetrized bracket monomial f has the same Lorentz weight (invariant) and
the same little-group weights. Generic on-shell kinematics (<12>, [12], <34> != 0 and lambda_3, lambda_4 with nonzero
first components) is mapped by SL(2)_L x SL(2)_R and the four little-group scalings onto the slice
  lam1 = (1, 0), lam2 = (0, 1), lam3 = (1, x), lam4 = (1, y), lt1 = (1, 0), lt2 = (0, z),
with lt3, lt4 fixed by momentum conservation (lt3 = (y, -z)/(x - y), lt4 = (-x, z)/(x - y)). Each f transforms by the
same character on the orbit, so sum_i c_i f_i vanishes on the slice iff it vanishes on a Zariski-dense set of
kinematics, i.e. identically. Hence the rank of {f_i} as functions equals the rank of their restrictions to the slice.
On the slice (x - y)^K f_i is a polynomial in x, y, z (checked), so that rank is the exact rank of the coefficient
matrix over Q. No sampling enters.
"""
from __future__ import annotations

import sympy as sp

import contact_basis as CB

x, y, z = sp.symbols("x y z")
LAM = [(1, 0), (0, 1), (1, x), (1, y)]
LT = [(1, 0), (0, z), (y / (x - y), -z / (x - y)), (-x / (x - y), z / (x - y))]
K = 12  # at most 6 square brackets, each with at most one 1/(x - y) per leg 3 or 4 spinor: 12 bounds it


def br(a, b):
    return a[0] * b[1] - a[1] * b[0]


def momentum_residual():
    """sum_i lam_i^a lt_i^b on the slice (must be the zero matrix)."""
    return [[sp.simplify(sum(LAM[i][a] * LT[i][b] for i in range(4))) for b in range(2)] for a in range(2)]


def mono_on_slice(mono, perm):
    an, sq = mono
    v = sp.Integer(1)
    for (i, j), n in an.items():
        v *= br(LAM[perm[i]], LAM[perm[j]]) ** n
    for (i, j), n in sq.items():
        v *= br(LT[perm[i]], LT[perm[j]]) ** n
    return v


def poly_rows(exprs):
    """(x - y)^K expr as polynomials; returns (coefficient rows over a common monomial list, all_polynomial)."""
    polys, ok = [], True
    for e in exprs:
        num = sp.cancel(sp.together(e * (x - y) ** K))
        n, d = sp.fraction(num)
        ground = sp.Poly(d, x, y, z).is_ground
        ok &= ground
        polys.append(sp.Poly(sp.expand(n / d) if ground else sp.expand(n), x, y, z))
    keys = sorted({m for p in polys for m in p.as_dict()})
    return [[p.as_dict().get(k, 0) for k in keys] for p in polys], ok


def exact_rank(rows):
    return sp.Matrix(rows).rank() if rows and rows[0] else 0


def sector_rank(hel, bose=True):
    perms = CB.bose_perms(hel) if bose else [(0, 1, 2, 3)]
    exprs = [sum(mono_on_slice(m, p) for p in perms) for m in CB.monomials(hel)]
    if not exprs:
        return 0, True
    rows, ok = poly_rows(exprs)
    return exact_rank(rows), ok


def basalt_allminus_in_span():
    hm = (-1, -1, -2, -2)
    perms = CB.bose_perms(hm)
    exprs = [sum(mono_on_slice(m, p) for p in perms) for m in CB.monomials(hm)]
    a = lambda i, j: br(LAM[i], LAM[j])  # noqa: E731
    extra = a(2, 3) ** 2 * (a(0, 2) ** 2 * a(1, 3) ** 2 + a(0, 3) ** 2 * a(1, 2) ** 2)
    rows, _ = poly_rows(exprs + [extra])
    return exact_rank(rows) == exact_rank(rows[:-1])


def certify():
    sectors, all_poly = {}, True
    for hel in CB.helicities():
        r, ok = sector_rank(hel)
        all_poly &= ok
        sectors["%+d%+d%+d%+d" % hel] = r
    r_unsym, _ = sector_rank((-1, -1, -2, -2), bose=False)
    return {"sectors": sectors, "total": sum(sectors.values()), "all_polynomial_on_slice": bool(all_poly),
            "allminus_unsymmetrized": r_unsym, "basalt_beta2_allminus_in_span": basalt_allminus_in_span(),
            "momentum_conservation_on_slice": momentum_residual() == [[0, 0], [0, 0]]}
