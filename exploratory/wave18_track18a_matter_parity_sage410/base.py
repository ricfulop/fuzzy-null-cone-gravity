"""Sage-indexed Kreuzer–Skarke base fan and exact unit-stretch certificates."""
import json
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, permutations, product
from math import gcd
from pathlib import Path

from sympy import Matrix, lcm

from polytopes3d import boundary_points, facet_normals
from toric3d import SmoothFan, dot, inv3_int

HERE = Path(__file__).resolve().parent
HITS = {row["polytope_index_sage"]: row for row in json.loads(
    (HERE / "inputs/hit_bases.json").read_text())}
KS = json.loads((HERE / "inputs/ks_vertices.json").read_text())
COEFF = (1, 2, 3, 5, 6, 7, 8, 9, 10)


def unit(i, n=9):
    return tuple(int(j == i) for j in range(n))


def add(*v):
    return tuple(map(sum, zip(*v, strict=True)))


def scale(x, v):
    return tuple(x*a for a in v)


@cache
def fan(index):
    h = HITS[index]
    vertices = [tuple(v) for v in KS[str(index)]]
    assert sorted(boundary_points(vertices)) == list(map(tuple, h["points"]))
    base = SmoothFan(h["points"], h["cones"])
    normals = [u for u, _ in facet_normals(vertices)]
    assert all(any(all(dot(u, base.rays[i]) == -1 for i in c) for u in normals)
               for c in base.cones)
    return base


def monomials(rays, divisor, cones):
    # Any vertex of this bounded section polytope satisfies three independent
    # ray inequalities with equality. Fan-cone vertices alone would need nefness.
    return _monomials(tuple(rays), tuple(divisor))


@cache
def _monomials(rays, divisor):
    from toric3d import det3
    vertices = []
    for inds in combinations(range(len(rays)), 3):
        a, b, c = [rays[i] for i in inds]
        den = det3(a, b, c)
        if not den:
            continue
        rhs = tuple(-divisor[i] for i in inds)
        cols = list(zip(a, b, c))
        vertices.append(tuple(Q(det3(*(rhs if i == j else cols[i] for i in range(3))), den)
                              for j in range(3)))
    bounds = [range(min(v[i] for v in vertices).__ceil__(),
                    max(v[i] for v in vertices).__floor__()+1) for i in range(3)]
    return tuple(sorted(e for m in product(*bounds)
                        if min(e := add(divisor, tuple(dot(r, m) for r in rays))) >= 0))


def degrees(w2, w3, s7=None, s9=None):
    k = (1,)*9
    s7 = k if s7 is None else s7
    s9 = k if s9 is None else s9
    return dict(zip(COEFF, [
        add(scale(3,k), scale(-1,s7), scale(-1,s9), scale(-1,w2)),
        add(scale(2,k), scale(-1,s9), scale(-1,w2), scale(-1,w3)),
        add(k, s7, scale(-1,s9), scale(-1,w2), scale(-2,w3)),
        add(scale(2,k), scale(-1,s7)), k, add(s7, scale(-1,w3)),
        add(k, s9, scale(-1,s7)), s9, add(s7,s9,scale(-1,k),scale(-1,w3)),
    ], strict=True))


@cache
def stretch(index):
    b = fan(index)
    h = HITS[index]
    basis, change = b.picard_basis()
    assert basis == h["basis_rays"]
    mori = sorted({tuple(c[i] for i in basis) for _,c in b.walls()})
    claimed = list(map(tuple, h["mori"]))
    # Prove the omitted wall rows are positive combinations of claimed rays.
    # For the small target cones use exact conical Caratheodory enumeration.
    def conical(row, others):
        for k in range(1, 7):
            for cols in combinations(others, k):
                a = Matrix(cols).T
                try:
                    v, parameters = a.gauss_jordan_solve(Matrix(row))
                except ValueError:
                    continue
                if not parameters.rows and all(t >= 0 for t in v):
                    return [list(cols), list(map(str, v))]
        return None

    dropped = {c: conical(c, claimed) for c in mori if c not in claimed}
    assert all(dropped.values()) and all(c in mori for c in claimed)
    # Irredundancy follows from one separating vector per retained wall row.
    from scipy.optimize import linprog
    separation = []
    for c in claimed:
        others = [d for d in claimed if d != c]
        r = linprog([0]*6, A_ub=[scale(-1,d) for d in others] + [c],
                    b_ub=[0]*len(others)+[-1], bounds=[(None,None)]*6, method="highs")
        v = tuple(Q(float(a)).limit_denominator(10000) for a in r.x)
        assert dot(c,v) < 0 and all(dot(d,v) >= 0 for d in others)
        separation.append(v)

    vertices = set()
    for subset in combinations(claimed, 6):
        m = Matrix(subset)
        if m.det():
            j = tuple(Q(t) for t in m.inv()*Matrix.ones(6,1))
            if all(dot(c,j) >= 1 for c in claimed):
                vertices.add(j)
    vertices = sorted(vertices)
    jstar = tuple(map(Q, h["J_basis"]))
    assert jstar in vertices and all(dot(c,jstar) >= 1 for c in mori)
    embed = lambda j: tuple(j[basis.index(i)] if i in basis else Q(0) for i in range(9))
    return basis, change, claimed, mori, vertices, embed, jstar, dropped, separation


def screen(index):
    b = fan(index)
    basis, change, mori, walls, verts, embed, jstar, dropped, separation = stretch(index)
    table = {}
    for i in range(10):
        d = unit(i) if i < 9 else (1,)*9
        # For feasible J = sum a_v J_v + N (nef N), all cross terms
        # against N and an effective d are nonnegative by nef intersection.
        mixed = [[Q(b.integrate_cubic([embed(j),embed(k),d]),2)
                  for k in verts] for j in verts]
        table[i] = mixed

    rows = []
    for a,bidx in permutations(range(9),2):
        if not any({a,bidx} <= set(c) for c in b.cones):
            continue
        ds = degrees(unit(a),unit(bidx))
        support = {i: monomials(b.rays, d, b.cones) for i,d in ds.items()}
        fixed = {i: [min(m[j] for m in s) for j in range(9)] for i,s in support.items() if s}
        va, vb = table[a], table[bidx]
        lower = max(min(map(min,va)),min(map(min,vb)))
        equal = [va[r][r] for r in range(len(verts)) if va[r][r] == vb[r][r]]
        rows.append({"stacks": [a,bidx],"h0": [len(s) for s in support.values()],
                     "fixed": fixed, "eq_lower": str(lower),
                     "vertex_eq_upper": str(min(equal)) if equal else None,
                     "at_QSM_J": [str(t[verts.index(jstar)][verts.index(jstar)]) for t in (va,vb)]})
    return {"index":index,"h11":len(basis),"Kbar3":b.kbar3(),"c1c2":b.c1c2(),
            "mori":mori,"all_walls":walls,"basis":basis,"basis_change":change,
            "dropped_wall_certificates":[[list(k),v] for k,v in dropped.items()],
            "mori_separators":[list(map(str,v)) for v in separation],
            "vertices":[list(map(str,v)) for v in verts],
            "J_star":list(map(str,embed(jstar))),
            "tau_star":str(min(map(min,table[9]))),
            "mixed_stack_volumes":{i:[list(map(str,r)) for r in t] for i,t in table.items()},
            "candidate_rows":rows}


if __name__ == "__main__":
    print(json.dumps(screen(410), indent=2, allow_nan=False))
