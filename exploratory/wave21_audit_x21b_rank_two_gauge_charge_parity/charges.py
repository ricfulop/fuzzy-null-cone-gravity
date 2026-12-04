"""Auditor's charge tables, hypercharge embeddings, height pairings and exact equality LP.

Independent of Track 21B's code: heights come from the closed-form base part plus
Cartan corrections (not from toric localization), and the LP is solved by exact
vertex and recession-ray enumeration with Fractions.
"""
from fractions import Fraction as Fr
from itertools import combinations
from math import gcd, lcm

from lw_data import (CARTAN, COEFFS, DOUBLETS, MODELS, QCHARGE, SHIODA_L, SINGLETS,
                     TOP_EXP, TRIPLETS, TWIST, split)

# A base class is a vector over (Kbar, alpha, beta, W2, W3).
BASIS = ("Kbar", "alpha", "beta", "W2", "W3")


def vec(k=0, a=0, b=0, w2=0, w3=0):
    return tuple(Fr(x) for x in (k, a, b, w2, w3))


def add(*vs):
    return tuple(sum(c) for c in zip(*vs))


def scale(s, v):
    return tuple(Fr(s) * x for x in v)


def coefficient_class(name):
    x, y = TWIST[name]
    return vec(1, x, y)


def base_orders(model):
    """Vanishing orders (along W2, along W3) = exponent of the affine node of each top."""
    weak, colour = split(model)
    return {g: (TOP_EXP[weak][g][0], TOP_EXP[colour][g][0]) for g in COEFFS}


def residual_class(model, g):
    o2, o3 = base_orders(model)[g]
    return add(coefficient_class(g), vec(0, 0, 0, -o2, -o3))


def cartan_term(top, m, n):
    lm, ln, C = SHIODA_L[top][m], SHIODA_L[top][n], CARTAN[top]
    return sum(lm[i] * C[i][j] * ln[j] for i in range(len(lm)) for j in range(len(ln)))


def heights(model):
    """b_mn = base part - sum over stacks of l_m^T C l_n [W].

    Base part: b11 = 2Kbar, b12 = Kbar + [c1 res] - [c2 res], b22 = 2Kbar + 2[c1 res].
    """
    weak, colour = split(model)
    c1, c2 = residual_class(model, "c1"), residual_class(model, "c2")
    base = {(0, 0): vec(2), (0, 1): add(vec(1), c1, scale(-1, c2)), (1, 1): add(vec(2), scale(2, c1))}
    out = {}
    for (m, n), b in base.items():
        corr = vec(0, 0, 0, cartan_term(weak, m, n), cartan_term(colour, m, n))
        out[(m, n)] = add(b, scale(-1, corr))
    return out


def inventory(model):
    """Every locus with its (q1, q2): Q, doublets, triplets, singlets."""
    weak, colour = split(model)
    rows = [("Q", "Q", QCHARGE[model], "W2.W3")]
    rows += [(n, "D", q, loc) for n, q, loc in DOUBLETS[weak]]
    rows += [(n, "T", q, loc) for n, q, loc in TRIPLETS[colour]]
    rows += [(n, "S", q, loc) for n, q, loc in SINGLETS]
    return rows


def det2(a, b):
    return a[0] * b[1] - a[1] * b[0]


def embeddings(model):
    """All (a, b) with Y = a q1 + b q2, Y(Q) = 1/6 and some doublet independent of Q at Y = +-1/2."""
    q = QCHARGE[model]
    out = set()
    for name, kind, d, _ in inventory(model):
        if kind != "D" or det2(q, d) == 0:
            continue
        for target in (Fr(1, 2), Fr(-1, 2)):
            # Solve [q; d] (a, b)^T = (1/6, target).
            D = det2(q, d)
            a = (Fr(1, 6) * d[1] - q[1] * target) / D
            b = (q[0] * target - Fr(1, 6) * d[0]) / D
            out.add((a, b))
    return sorted(out)


def hyper(model, y):
    """b_YY as a base class for Y = a w1 + b w2."""
    a, b = y
    h = heights(model)
    return add(scale(a * a, h[(0, 0)]), scale(2 * a * b, h[(0, 1)]), scale(b * b, h[(1, 1)]))


# ---------------------------------------------------------------- exact LP on v(Kbar), v(alpha), v(beta)
def volume_row(cls):
    """v(cls) as an affine function of x = (v(Kbar), v(alpha), v(beta)) with v(W2) = v(W3) = 1."""
    return (cls[0], cls[1], cls[2], cls[3] + cls[4])


def solve3(rows):
    """Solve three affine equations r.x + r[3] = 0 exactly; None if singular."""
    M = [list(r[:3]) + [-r[3]] for r in rows]
    n = 3
    for c in range(n):
        p = next((i for i in range(c, n) if M[i][c] != 0), None)
        if p is None:
            return None
        M[c], M[p] = M[p], M[c]
        for i in range(n):
            if i != c and M[i][c] != 0:
                f = M[i][c] / M[c][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[c])]
    return tuple(M[i][3] / M[i][i] for i in range(n))


def ev(row, x):
    return sum(r * xi for r, xi in zip(row[:3], x)) + row[3]


def cross(u, v):
    return (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])


def ineq_rows(model):
    """Effectivity of every residual coefficient class, plus v(Kbar) >= 0 (Kbar effective)."""
    rows = {g: volume_row(residual_class(model, g)) for g in COEFFS}
    rows["Kbar"] = (Fr(1), Fr(0), Fr(0), Fr(0))
    return rows


def face(model, y, target=Fr(5, 6)):
    """Polyhedron {ineqs >= 0, v(b_YY) = target}: vertices, recession rays, forced-zero rows."""
    rows = ineq_rows(model)
    eq = volume_row(hyper(model, y))
    eq = (eq[0], eq[1], eq[2], eq[3] - target)
    verts = set()
    for a, b in combinations(list(rows.values()), 2):
        x = solve3([eq, a, b])
        if x is not None and all(ev(r, x) >= 0 for r in rows.values()):
            verts.add(x)
    rays = set()
    for r in rows.values():
        d = cross(eq[:3], r[:3])
        if d == (0, 0, 0):
            continue
        for s in (1, -1):
            dd = tuple(s * v for v in d)
            if all(sum(a * b for a, b in zip(rr[:3], dd)) >= 0 for rr in rows.values()):
                m = max(abs(v) for v in dd)
                rays.add(tuple(v / m for v in dd))
    forced = sorted(g for g, r in rows.items() if verts and all(ev(r, x) == 0 for x in verts)
                    and all(sum(a * b for a, b in zip(r[:3], d)) == 0 for d in rays))
    return {"vertices": sorted(verts), "rays": sorted(rays), "forced_zero": forced}


def min_hyper(model, y):
    """Exact minimum of v(b_YY) over the effectivity polyhedron (None if unbounded below)."""
    rows = ineq_rows(model)
    obj = volume_row(hyper(model, y))
    verts = []
    for a, b, c in combinations(list(rows.values()), 3):
        x = solve3([a, b, c])
        if x is not None and all(ev(r, x) >= 0 for r in rows.values()):
            verts.append(x)
    # Unbounded below iff a recession direction d (rows.d >= 0) has obj.d < 0.
    for a, b in combinations(list(rows.values()), 2):
        d = cross(a[:3], b[:3])
        if d == (0, 0, 0):
            continue
        for s in (1, -1):
            dd = tuple(s * v for v in d)
            if all(sum(p * q for p, q in zip(r[:3], dd)) >= 0 for r in rows.values()):
                if sum(p * q for p, q in zip(obj[:3], dd)) < 0:
                    return None, verts
    return min(ev(obj, x) for x in verts), verts


def equality_faces():
    out = []
    for model in MODELS:
        for y in embeddings(model):
            f = face(model, y)
            out.append({"model": model, "Y": y, "has_equality": bool(f["vertices"] or f["rays"]), **f})
    return out


# ---------------------------------------------------------------- U(1)' and SM charges
def primitive_kernel(model, y):
    """Primitive integral generator of {charge vectors with Y = 0}, in units where all locus
    charges are integral (sixths)."""
    a, b = y
    # Y(q) = a q1 + b q2 = 0 -> q proportional to (b, -a), scaled to the sixths lattice.
    k = (b, -a)
    den = lcm(*(x.denominator for x in k))
    ki = tuple(int(x * den) for x in k)
    g = gcd(*ki)
    return tuple(x // g for x in ki)


def qprime_functional(model, y):
    """A linear functional on charge vectors (sixths) that is 1 on the primitive kernel; it is
    canonical on Y-neutral combinations up to an overall sign."""
    k = primitive_kernel(model, y)
    # Bezout: find (s, t) integers with s k0 + t k1 = 1.
    def egcd(a, b):
        if b == 0:
            return (a, 1, 0)
        g, x, yy = egcd(b, a % b)
        return (g, yy, x - (a // b) * yy)
    g, s, t = egcd(k[0], k[1])
    if g < 0:
        s, t = -s, -t
    assert s * k[0] + t * k[1] == 1
    return (s, t)


def table(model, y):
    """(Y, q') for every locus; q' measured with the functional above on sixths."""
    s, t = qprime_functional(model, y)
    out = {}
    for name, kind, q, loc in inventory(model):
        Y = y[0] * q[0] + y[1] * q[1]
        sixths = (q[0] * 6, q[1] * 6)
        assert all(v.denominator == 1 for v in sixths)
        qp = Fr(int(s * sixths[0] + t * sixths[1]))
        out[name] = {"kind": kind, "q": q, "Y": Y, "qp_raw": qp, "locus": loc}
    return out


if __name__ == "__main__":
    for m in MODELS:
        print(m, {k: tuple(str(x) for x in v) for k, v in heights(m).items()})
        print("  embeddings", [tuple(str(x) for x in e) for e in embeddings(m)])
    faces = equality_faces()
    print(len([f for m in MODELS for f in embeddings(m)]), "embeddings;",
          sum(f["has_equality"] for f in faces), "equality faces")
    for f in faces:
        if f["has_equality"]:
            print(f["model"], tuple(str(x) for x in f["Y"]), "verts",
                  [tuple(str(x) for x in v) for v in f["vertices"]],
                  "rays", [tuple(str(x) for x in r) for r in f["rays"]], "forced", f["forced_zero"])
