"""Pure-Python toric ambient for the matter-parity row (n2, n3, s7, s9) = (3, 1, 5, 1).

Provenance.
  * Cone construction: Track 17A, commit 25897e0,
    exploratory/wave17_track17a_matter_parity_p3/geometry.py:fan()
    (three twisted projective lines over P^3, subdivided along (e0,t)->e1,
    (f0,y)->f1, (f1,t)->f2).  Re-typed here; 17A code is not imported.
  * Twist ray c = (-1,-1,-1,-n2, 4-s9, 4-s7): Audit X17A, commit 1ab4db9,
    exploratory/wave17_audit_x17a_matter_parity_p3/ambient_twist.py:c_ray.
  * det_int / check_fan / stanley_reisner: X17A commit 1ab4db9,
    toric_fan.py (copied with minor renaming).
Everything else (Cox degrees, homogeneity, covering test) is written for this
track.  Lattice coordinates: (w, a, b, e0|z, x|t, y|s); the base ray w is
called f0 after the blow-ups, as in 17A.
"""
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
import random

ROW = (3, 1, 5, 1)  # (n2, n3, s7, s9)
NAMES = ("a", "b", "c", "f0", "f1", "f2", "e0", "e1", "z", "x", "t", "y", "s")
PIC_BASIS = ("a", "x", "y", "e1", "f1", "f2", "z")   # Z-basis of Pic(X); a = H
# Fibre monomials of eq. (3.7) of arXiv:1807.01320 (d4 absent); terms without
# e0 carry one factor z in the full Cox ring.
MONOMIALS = {
    1: "x x y y e0 f1", 2: "x x s y e0 f0 f1", 3: "x x s s e0 f0 f0 f1",
    5: "x t y y f1 f2", 6: "x t s y", 7: "x t s s f0",
    8: "t t y y e1 f1 f2 f2", 9: "t t s y e1 f2", 10: "t t s s e1 f0 f2"}


def coefficient_degrees(n2=3, n3=1, s7=5, s9=1):
    """Degrees of d1..d10 on P^3 from (3.4) and (3.8) of arXiv:1807.01320 (K = 4H)."""
    k = 4
    return {1: 3 * k - s7 - s9 - n2, 2: 2 * k - s9 - n2 - n3, 3: k + s7 - s9 - n2 - 2 * n3,
            5: 2 * k - s7, 6: k, 7: s7 - n3, 8: k + s9 - s7, 9: s9, 10: s7 + s9 - k - n3}


DEGREES = coefficient_degrees(*ROW)


def c_ray(n2, n3, s7, s9):
    assert n3 == 1, "the toric-plane ambient needs W3 = H"
    return (-1, -1, -1, -n2, 4 - s9, 4 - s7)


def build_fan(row=ROW, ray=None):
    rays = {
        "f0": (1, 0, 0, 0, 0, 0), "a": (0, 1, 0, 0, 0, 0), "b": (0, 0, 1, 0, 0, 0),
        "c": tuple(ray) if ray is not None else c_ray(*row),
        "e0": (0, 0, 0, 1, 0, 0), "z": (0, 0, 0, -1, 0, 0),
        "x": (0, 0, 0, 0, 1, 0), "t": (0, 0, 0, 0, -1, 0),
        "y": (0, 0, 0, 0, 0, 1), "s": (0, 0, 0, 0, 0, -1)}
    cones = [set((*b, v, u, w)) for b, v, u, w in product(
        combinations(("f0", "a", "b", "c"), 3), ("e0", "z"), ("x", "t"), ("y", "s"))]
    for i, j, new in (("e0", "t", "e1"), ("f0", "y", "f1"), ("f1", "t", "f2")):
        rays[new] = tuple(p + q for p, q in zip(rays[i], rays[j]))
        cones = [c for cone in cones for c in
                 ((cone - {i} | {new}, cone - {j} | {new}) if {i, j} <= cone else (cone,))]
    cones = sorted((frozenset(c) for c in cones), key=lambda c: tuple(sorted(c)))
    return {n: rays[n] for n in NAMES}, cones


def det_int(m):
    """Exact integer determinant by fraction-free Bareiss elimination."""
    m = [list(r) for r in m]
    n = len(m)
    sign, prev = 1, 1
    for k in range(n - 1):
        if m[k][k] == 0:
            swap = next((i for i in range(k + 1, n) if m[i][k] != 0), None)
            if swap is None:
                return 0
            m[k], m[swap] = m[swap], m[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                m[i][j] = (m[i][j] * m[k][k] - m[i][k] * m[k][j]) // prev
        prev = m[k][k]
    return sign * m[n - 1][n - 1]


def check_fan(rays, cones):
    """Unimodularity plus closed-pseudomanifold test with opposite-sign walls."""
    for c in cones:
        assert abs(det_int([rays[r] for r in sorted(c)])) == 1, c
    walls = {}
    for c in cones:
        for r in c:
            walls.setdefault(c - {r}, []).append(r)
    for wall, opp in walls.items():
        assert len(opp) == 2, (wall, opp)
        base = sorted(wall)
        d1 = det_int([rays[r] for r in base] + [rays[opp[0]]])
        d2 = det_int([rays[r] for r in base] + [rays[opp[1]]])
        assert d1 * d2 < 0, wall
    return True


def stanley_reisner(rays, cones):
    names = sorted(rays)
    faces = set()
    for c in cones:
        for k in range(len(c) + 1):
            faces.update(map(frozenset, combinations(sorted(c), k)))
    gens = []
    for k in range(2, len(next(iter(cones))) + 2):
        for sub in map(frozenset, combinations(names, k)):
            if sub in faces or any(g <= sub for g in gens):
                continue
            if all(frozenset(s) in faces for s in combinations(sorted(sub), k - 1)):
                gens.append(sub)
    return sorted(tuple(sorted(g)) for g in gens)


def _solve(mat, rhs):
    """Exact solve of a square rational system."""
    n = len(mat)
    a = [[Fraction(v) for v in r] + [Fraction(b)] for r, b in zip(mat, rhs)]
    for col in range(n):
        piv = next(i for i in range(col, n) if a[i][col] != 0)
        a[col], a[piv] = a[piv], a[col]
        a[col] = [v / a[col][col] for v in a[col]]
        for i in range(n):
            if i != col and a[i][col]:
                f = a[i][col]
                a[i] = [v - f * w for v, w in zip(a[i], a[col])]
    return [a[i][n] for i in range(n)]


def covering_counts(rays, cones, n=200, seed=7):
    """Number of maximal cones containing each of n random integer vectors."""
    rng = random.Random(seed)
    hits = []
    for _ in range(n):
        vec = [rng.randint(-10**6, 10**6) for _ in range(6)]
        count = 0
        for c in cones:
            basis = sorted(c)
            mat = [[rays[r][i] for r in basis] for i in range(6)]
            lam = _solve(mat, vec)
            if all(v >= 0 for v in lam):
                count += 1
        hits.append(count)
    return hits


def cox_degrees(rays):
    """Class of every toric divisor in the Z-basis PIC_BASIS of Pic(X).

    The linear relations sum_r <m, v_r> D_r = 0 (m = e_i^*) are solved for the
    six non-basis divisors; integrality of the result shows PIC_BASIS is a
    Z-basis (the relation matrix on the non-basis columns is unimodular)."""
    others = [n for n in NAMES if n not in PIC_BASIS]
    mat = [[rays[n][i] for n in others] for i in range(6)]
    assert abs(det_int(mat)) == 1
    out = {n: tuple(int(i == j) for j in range(len(PIC_BASIS))) for i, n in enumerate(PIC_BASIS)}
    for k, b in enumerate(PIC_BASIS):
        rhs = [-rays[b][i] for i in range(6)]
        sol = _solve(mat, rhs)
        for n, v in zip(others, sol):
            assert v.denominator == 1
            out.setdefault(n, [0] * len(PIC_BASIS))
            out[n] = list(out[n])
            out[n][k] = int(v)
    return {n: tuple(v) for n, v in out.items()}


def monomial_class(deg, exps):
    """Class (in PIC_BASIS coordinates) of a Cox monomial {name: exponent}."""
    out = [0] * len(PIC_BASIS)
    for n, e in exps.items():
        for i, v in enumerate(deg[n]):
            out[i] += e * v
    return tuple(out)


def base_monomials(degree):
    for combo in combinations_with_replacement(range(4), degree):
        e = [0, 0, 0, 0]
        for i in combo:
            e[i] += 1
        yield tuple(e)


def cox_exponent(base_e, fibre):
    """Cox exponents of w^e0 a^e1 b^e2 c^e3 * fibre with w = f0 f1 f2."""
    e = dict.fromkeys(NAMES, 0)
    for n, k in zip(("a", "b", "c"), base_e[1:]):
        e[n] += k
    for n in ("f0", "f1", "f2"):
        e[n] += base_e[0]
    for n in fibre:
        e[n] += 1
    return e


def homogeneity(deg, row=ROW):
    """Every monomial of Q = e0 e1 - z W2 and of P (all base monomials of the
    right degree) has a single class in Pic(X)."""
    n2 = row[0]
    dg = coefficient_degrees(*row)
    q = {monomial_class(deg, cox_exponent((0, 0, 0, 0), ["e0", "e1"]))}
    q |= {monomial_class(deg, cox_exponent(b, ["z"])) for b in base_monomials(n2)}
    p = set()
    count = 0
    for i, mono in MONOMIALS.items():
        fib = mono.split() + ([] if "e0" in mono.split() else ["z"])
        for b in base_monomials(dg[i]):
            p.add(monomial_class(deg, cox_exponent(b, fib)))
            count += 1
    return {"Q_homogeneous": len(q) == 1, "P_homogeneous": len(p) == 1,
            "Q_class": list(next(iter(q))), "P_class": list(next(iter(p))),
            "n_P_monomials": count}


def anticanonical(deg):
    out = [0] * len(PIC_BASIS)
    for n in NAMES:
        for i, v in enumerate(deg[n]):
            out[i] += v
    return out


def summary(row=ROW):
    rays, cones = build_fan(row)
    check_fan(rays, cones)
    hits = covering_counts(rays, cones)
    sr = stanley_reisner(rays, cones)
    deg = cox_degrees(rays)
    hom = homogeneity(deg, row)
    k = anticanonical(deg)
    cy = [a + b for a, b in zip(hom["Q_class"], hom["P_class"])] == k
    return {"row": list(row), "rays": {n: list(v) for n, v in rays.items()},
            "n_cones": len(cones), "maximal_cones": [sorted(c) for c in cones],
            "covering_counts": sorted(set(hits)), "stanley_reisner": [list(g) for g in sr],
            "pic_basis": list(PIC_BASIS), "cox_degrees": {n: list(v) for n, v in deg.items()},
            "homogeneity": hom, "Q_plus_P_is_anticanonical": cy,
            "coefficient_degrees": {str(i): d for i, d in DEGREES.items()}}


if __name__ == "__main__":
    import json
    s = summary()
    print(json.dumps({k: v for k, v in s.items() if k != "maximal_cones"}, indent=1))
