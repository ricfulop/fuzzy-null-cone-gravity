"""Explicit integer members of row (3, 1, 5, 1) (pure Python, deterministic).

Base coordinates (w, a, b, c) of P^3, W3 = {w = 0}, w = f0 f1 f2 in the Cox ring.
Polynomials are dicts {exponent tuple over (w, a, b, c): integer coefficient}.

Untuned coefficients follow 17A's sparse SHA-256 pattern (pure powers plus
u_i^(d-1) u_j; 17A geometry.py:section_terms) with the new tag "18B", so every
coefficient is reproducible from this file alone.

MEMBER "gen" (the explicit smooth member of Task 1):
    W2 = L1 A2 + L2 B2 contains the rational line l = {L1 = L2 = 0}; every
    smooth cubic surface contains 27 lines, so this only makes one of them
    defined over Q.  d1..d10 untuned.
MEMBER "tun" (tuned member carrying every graph surface at once):
    T_x  d9 = -d8 l - w m + p0 L9,  d10 = l m + p0 L10        (X17A's graph tuning;
         row 43 has m, L9, L10 constant and d8 constant)
    T_t  d3 = -lam^2 d1 - lam d2 + pt R3                       (t-bisection splits over pt)
    T_s  d5 = -mu d1 - d8 W2 / mu + ps R5   (mu = +-1)          (s-bisection splits over ps)
    T_y  d7 = -d3 d10 - W2 w + py R7,  l' = d10                 (y-bisection splits over py)
    W2 = L1 A2 + L2 B2 as in "gen".
MEMBER "e1s" (section tuning inside E1 over the line l of W2):
    d1 = L1 A1 + L2 B1,  d5 = L1 A5 + L2 B5  (A, B dense quadrics), so d1 and d5
    vanish on l; then P restricted to {e1 = 0} over l is x s g'' and the surface
    S = {e1 = L1 = L2 = s = 0} lies in Y.  Everything else untuned.
MEMBER "e0y" (section tuning inside E0 over l):
    d10 = 3 L1 - 2 L2,  d7 = L1 A7 + L2 B7  (A7, B7 dense cubics), so d7 and d10
    vanish on l and S = {e0 = L1 = L2 = y = 0} lies in Y.
"""
from hashlib import sha256
from itertools import combinations, combinations_with_replacement

from toric43 import DEGREES

ROW = (3, 1, 5, 1)


def mono(i, d):
    return tuple(d if k == i else 0 for k in range(4))


def sparse(tag, index, degree):
    """17A pattern: pure powers plus u_i^(d-1) u_j, coefficients 1..19 from SHA-256."""
    if degree == 0:
        return {(0, 0, 0, 0): 1 + sha256(f"{tag}:{index}:const".encode()).digest()[0] % 19}
    terms = {}
    for i in range(4):
        p = mono(i, degree)
        terms[p] = 1 + sha256(f"{tag}:{index}:{p}".encode()).digest()[0] % 19
    for a, b in combinations(range(4), 2):
        p = tuple(degree - 1 if k == a else 1 if k == b else 0 for k in range(4))
        terms[p] = 1 + sha256(f"{tag}:{index}:{p}".encode()).digest()[0] % 19
    return terms


def dense(tag, index, degree, lo=-3, hi=3):
    """All monomials of the degree, coefficients in [lo, hi] from SHA-256."""
    out = {}
    for combo in combinations_with_replacement(range(4), degree):
        e = [0, 0, 0, 0]
        for i in combo:
            e[i] += 1
        e = tuple(e)
        h = sha256(f"{tag}:{index}:{e}".encode()).digest()[0]
        out[e] = lo + h % (hi - lo + 1)
    return {e: c for e, c in out.items() if c}


def lin(t):
    return {tuple(int(i == k) for i in range(4)): t[k] for k in range(4) if t[k]}


def const(c):
    return {(0, 0, 0, 0): c} if c else {}


def mul(p, q):
    out = {}
    for e1, c1 in p.items():
        for e2, c2 in q.items():
            e = tuple(a + b for a, b in zip(e1, e2))
            out[e] = out.get(e, 0) + c1 * c2
    return {e: c for e, c in out.items() if c}


def add(*ps):
    out = {}
    for p in ps:
        for e, c in p.items():
            out[e] = out.get(e, 0) + c
    return {e: c for e, c in out.items() if c}


def scale(p, s):
    return {e: s * c for e, c in p.items() if s * c}


def degree(p):
    ds = {sum(e) for e in p}
    assert len(ds) <= 1, ds
    return ds.pop() if ds else None


def evaluate(p, pt):
    tot = 0
    for e, c in p.items():
        term = c
        for v, k in zip(pt, e):
            term *= v ** k
        tot += term
    return tot


def divisible_on_plane(p, plane):
    """Is p = 0 on the plane {plane = 0}?  Exact test: substitute a rational
    parametrisation of the plane and check the polynomial vanishes identically
    (pure Python, evaluates at enough integer points to determine a polynomial
    of degree deg p in three variables)."""
    from fractions import Fraction
    k = next(i for i in range(4) if plane[i])
    d = degree(p) or 0
    pts = []
    for combo in combinations_with_replacement(range(d + 2), 3):
        pts.append(combo)
    for u in pts:
        free = [i for i in range(4) if i != k]
        pt = [Fraction(0)] * 4
        for i, val in zip(free, u):
            pt[i] = Fraction(val + 1 + 3 * i)
        pt[k] = -sum(plane[i] * pt[i] for i in free) / plane[k]
        if evaluate(p, pt) != 0:
            return False
    return True


# ---- fixed linear data -------------------------------------------------------
W = lin((1, 0, 0, 0))
LINE = ((1, 2, -1, 1), (0, 1, 1, -2))       # L1, L2: the rational line of W2
P0 = (1, 1, 1, 1)          # T_x plane (17A / X17A)
ELL = (0, 1, 2, 3)         # T_x graph form l (17A / X17A)
M_X, L9_X, L10_X = 2, 7, 19                 # constants m, L9, L10 on row 43
PT, LAM = (1, -1, 2, 1), 1                 # T_t plane and root
PS, MU = (2, 1, -1, 1), 1                  # T_s plane and root
PY = (1, 3, 1, -1)                         # T_y plane (l' = d10)


def w2_cubic(tag):
    L1, L2 = (lin(t) for t in LINE)
    A2, B2 = dense(tag, "A2", 2), dense(tag, "B2", 2)
    return add(mul(L1, A2), mul(L2, B2))


def member(name):
    if name == "gen":
        tag = "18B-gen"
        d = {i: sparse(tag, i, DEGREES[i]) for i in DEGREES}
        return {"name": name, "W2": w2_cubic(tag), "d": d, "tunings": [],
                "line": [list(t) for t in LINE]}
    if name == "tun":
        tag = "18B-tun"
        W2 = w2_cubic(tag)
        d = {i: sparse(tag, i, DEGREES[i]) for i in (1, 2, 6, 8)}
        ell, p0 = lin(ELL), lin(P0)
        d[9] = add(scale(mul(d[8], ell), -1), scale(W, -M_X), scale(p0, L9_X))
        d[10] = add(scale(ell, M_X), scale(p0, L10_X))
        d[3] = add(scale(d[1], -LAM * LAM), scale(d[2], -LAM), mul(lin(PT), dense(tag, "R3", 2)))
        assert MU in (1, -1)
        d[5] = add(scale(d[1], -MU), scale(mul(d[8], W2), -MU), mul(lin(PS), dense(tag, "R5", 2)))
        d[7] = add(scale(mul(d[3], d[10]), -1), scale(mul(W2, W), -1), mul(lin(PY), dense(tag, "R7", 3)))
        return {"name": name, "W2": W2, "d": d, "line": [list(t) for t in LINE],
                "tunings": ["T_x", "T_t", "T_s", "T_y"],
                "planes": {"p0": list(P0), "pt": list(PT), "ps": list(PS), "py": list(PY)},
                "graph_data": {"ell": list(ELL), "m": M_X, "L9": L9_X, "L10": L10_X,
                               "lam": LAM, "mu": MU, "ell_prime": "d10"}}
    if name == "e1s":
        tag = "18B-e1s"
        L1, L2 = (lin(t) for t in LINE)
        d = {i: sparse(tag, i, DEGREES[i]) for i in DEGREES}
        d[1] = add(mul(L1, dense(tag, "A1", 2)), mul(L2, dense(tag, "B1", 2)))
        d[5] = add(mul(L1, dense(tag, "A5", 2)), mul(L2, dense(tag, "B5", 2)))
        return {"name": name, "W2": w2_cubic(tag), "d": d, "line": [list(t) for t in LINE],
                "tunings": ["T_e1s"], "vanish_on_line": [1, 5]}
    if name == "e0y":
        tag = "18B-e0y"
        L1, L2 = (lin(t) for t in LINE)
        d = {i: sparse(tag, i, DEGREES[i]) for i in DEGREES}
        d[10] = add(scale(L1, 3), scale(L2, -2))
        d[7] = add(mul(L1, dense(tag, "A7", 3)), mul(L2, dense(tag, "B7", 3)))
        return {"name": name, "W2": w2_cubic(tag), "d": d, "line": [list(t) for t in LINE],
                "tunings": ["T_e0y"], "vanish_on_line": [7, 10]}
    raise KeyError(name)


def checks(mem):
    """Pure-Python identities: degrees, the line in W2, and every tuning."""
    d, W2 = mem["d"], mem["W2"]
    out = {"degrees_ok": all(degree(d[i]) == DEGREES[i] for i in DEGREES) and degree(W2) == 3}
    L1, L2 = (tuple(t) for t in mem["line"])
    # line in W2: W2 vanishes on {L1 = L2 = 0}; parametrise the line exactly
    from fractions import Fraction
    import itertools
    sols = []
    for u, v in itertools.product(range(-3, 4), repeat=2):
        # points of the line: solve L1 = L2 = 0 with two free coordinates (b, c) = (u, v)
        a11, a12 = L1[0], L1[1]
        a21, a22 = L2[0], L2[1]
        det = a11 * a22 - a12 * a21
        r1 = -(L1[2] * u + L1[3] * v)
        r2 = -(L2[2] * u + L2[3] * v)
        w_ = Fraction(r1 * a22 - a12 * r2, det)
        a_ = Fraction(a11 * r2 - a21 * r1, det)
        sols.append((w_, a_, Fraction(u), Fraction(v)))
    out["line_in_W2"] = all(evaluate(W2, pt) == 0 for pt in sols)
    for i in mem.get("vanish_on_line", []):
        out[f"d{i}_vanishes_on_line"] = all(evaluate(d[i], pt) == 0 for pt in sols)
    if "T_x" in mem["tunings"]:
        g = mem["graph_data"]
        q = add(mul(d[8], mul(lin(ELL), lin(ELL))), mul(d[9], lin(ELL)), mul(d[10], W))
        out["T_x_quadratic_vanishes_on_p0"] = divisible_on_plane(q, P0)
    if "T_t" in mem["tunings"]:
        q = add(scale(d[1], LAM * LAM), scale(d[2], LAM), d[3])
        out["T_t_cubic_vanishes_on_pt"] = divisible_on_plane(q, PT)
    if "T_s" in mem["tunings"]:
        q = add(scale(d[1], MU * MU), scale(d[5], MU), mul(d[8], W2))
        out["T_s_cubic_vanishes_on_ps"] = divisible_on_plane(q, PS)
    if "T_y" in mem["tunings"]:
        lp = d[10]
        q = add(mul(d[3], mul(lp, lp)), mul(d[7], lp), mul(d[10], mul(W2, W)))
        out["T_y_quintic_vanishes_on_py"] = divisible_on_plane(q, PY)
    return out


def serial(mem):
    def ser(p):
        return [[*e, c] for e, c in sorted(p.items())]
    out = {k: v for k, v in mem.items() if k not in ("W2", "d")}
    out["W2"] = ser(mem["W2"])
    out["coefficients"] = {str(i): ser(p) for i, p in sorted(mem["d"].items())}
    return out


if __name__ == "__main__":
    import json
    from pathlib import Path
    out = {}
    for name in ("gen", "tun", "e1s", "e0y"):
        m = member(name)
        rec = serial(m)
        rec["checks"] = checks(m)
        out[name] = rec
        print(name, rec["checks"], {i: len(p) for i, p in m["d"].items()}, len(m["W2"]))
    (Path(__file__).resolve().parent / "members43.json").write_text(
        json.dumps(out, indent=1, sort_keys=True, allow_nan=False) + "\n")
