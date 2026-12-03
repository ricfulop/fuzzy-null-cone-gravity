"""Exact Cox intersection and divisor-product lattice.

Localization and Hermite image adapted from 6a4e603,
exploratory/wave16_audit_x16a_ftheory_p39_spectrum/flux.py.
Independent linear/SR reduction uses the defining constraints from ddc1b73,
exploratory/wave16_track16a_ftheory_p39_spectrum/toric_core.py:top_intersections.
"""
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, combinations_with_replacement
from math import prod

from sympy import Matrix, ZZ
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form

from geometry import BASIS, CONES, NAMES, RAYS


def monomial(*names):
    return tuple(sorted(names))


def divisor(name):
    return {(name,): Q(1)}


def scale(a, k):
    return {m: k*c for m, c in a.items() if k*c}


def add(*args):
    out = {}
    for a in args:
        for m, c in a.items():
            out[m] = out.get(m, 0) + c
    return {m: c for m, c in out.items() if c}


def mul(a, b, *rest):
    out = {}
    for m, c in a.items():
        for n, d in b.items():
            key = monomial(*m, *n)
            out[key] = out.get(key, 0) + c*d
    return mul(out, *rest) if rest else {m: c for m, c in out.items() if c}


@cache
def cone_duals():
    out = []
    for cone in CONES:
        basis = Matrix.hstack(*(Matrix(RAYS[i]) for i in cone))
        assert abs(basis.det()) == 1
        inverse = basis.inv()
        out.append((cone, inverse))
    return tuple(out)


@cache
def localization(weight):
    out = []
    for cone, inverse in cone_duals():
        coords = tuple(map(int, inverse * Matrix(weight)))
        assert all(coords)
        out.append((dict(zip(cone, coords, strict=True)), prod(coords)))
    return out


@cache
def ambient(m, weight=(11, 29, 83, 137, 239, 401)):
    assert len(m) == 6
    return sum(Q(prod(w.get(i, 0) for i in m), e) for w, e in localization(weight))


@cache
def chow_top(m):
    """Eliminate a repeat with a character dual to that ray on a containing cone."""
    support = set(m)
    containing = next(((c, i) for c, i in cone_duals() if support <= set(c)), None)
    if containing is None:
        return 0
    if len(support) == 6:
        return 1
    cone, inverse = containing
    repeated = next(n for n in support if m.count(n) > 1)
    reduced = list(m)
    reduced.remove(repeated)
    char = inverse[cone.index(repeated), :]
    return -sum(int((char*Matrix(RAYS[n]))[0])*chow_top(monomial(*reduced, n))
                for n in NAMES if n not in cone and (char*Matrix(RAYS[n]))[0])


def integrate(a, functional):
    return sum(c*functional(m) for m, c in a.items())


def elementary(k):
    return {m: Q(1) for m in map(lambda xs: monomial(*xs), combinations(NAMES, k))}


def lin(terms):
    return add(*(scale(divisor(n), c) for n, c in terms.items()))


QCLASS = lin({"z": 1, "a": 2})
PCLASS = add(elementary(1), scale(QCLASS, -1))
YCLASS = mul(QCLASS, PCLASS)


@cache
def on_y(m):
    return integrate(mul({m: 1}, YCLASS), ambient)


def chern():
    # c(TY) (1+Q)(1+P)=c(TX)
    classes = [{(): Q(1)}, {}]
    for k in range(2, 5):
        classes.append(add(elementary(k), scale(mul(elementary(1), classes[k-1]), -1),
                           scale(mul(YCLASS, classes[k-2]), -1)))
    return classes


def p2(text):
    coeffs = {}
    for term in text.split():
        coeff, name = term.split(":")
        mon = monomial(*name.split("*"))
        coeffs[mon] = coeffs.get(mon, 0) + Q(coeff)
    return {m: c for m, c in coeffs.items() if c}


def flux_data():
    # Table A.1 and Eq. (3.18). H=a, K=4H, W2=2H, W3=H, S7=5H, S9=2H.
    surfaces = {k: p2(v) for k, v in {
        "22": "5:e1*a 2:f2*a -4:a*a -2:a*x 2:e1*y",
        "31": "1:f2*f2 -1:f2*a -1:e1*a 2:a*a 1:a*x",
        "32": "-1:e1*f1 1:f2*f2 4:f1*a -1:f2*a 1:a*y",
        "33": "-2:f1*f2 -1:f2*f2 5:f2*a",
        "34": "1:e1*f1 2:f1*f2 1:f2*f2 -7:f1*a -6:f2*a 5:a*a -1:a*x 1:a*y",
        "Q": "1:e1*f0",
        "11": "-2:f1*f2 -1:f2*f2 1:e1*a 3:f1*a 6:f2*a 1:a*a -4:a*x 2:e1*y 6:a*y -4:x*y",
    }.items()}
    # Residual surface over the common root of the three x,t quadratics.
    a = lin({"x": 2, "e0": 1, "a": 3})
    c = lin({"x": 2, "e0": 1, "f0": 1, "f1": 1, "a": 3})
    surfaces["12"] = add(mul(a, c), scale(mul(divisor("y"), a), -1),
                         scale(mul(divisor("s"), c), -1), p2("-1:t*f0"))
    # Residual E0-surface over a common root of the two y,s quadratics.
    surfaces["21"] = mul(lin({"a": 2, "e1": -1}),
                         lin({"a": 3, "y": 2, "f1": 1, "f2": 1, "e1": -1}))
    hyper = lin({"x": 1, "y": -1, "e1": Q(-1, 2), "f1": Q(-1, 3),
                 "f2": Q(-2, 3), "a": Q(19, 6)})
    # Eq. (3.11): the Cartan term is -(F1+2F2)/3.
    kk = lin({"x": 1, "f1": Q(2, 3), "f2": Q(1, 3)})
    ansatz = [
        add(surfaces["22"], p2("-7:e1*a")),
        add(surfaces["32"], p2("-2:f1*a 2:f2*a -2:a*a")),
        add(surfaces["34"], p2("3:f1*a 6:f2*a -6:a*a")),
        add(surfaces["Q"], p2("2/3:f1*a 4/3:f2*a -1/2:e1*a -1/3:a*a")),
        surfaces["12"],
        mul(hyper, divisor("a")),
    ]
    coeffs = list(map(Q, ("1/12", "7/24", "-1/48", "-5/6", "1/48", "5/24")))
    g = add(*(scale(a, c) for a, c in zip(ansatz, coeffs, strict=True)))
    order = ("21", "22", "31", "32", "33", "34", "Q", "11", "12")
    return {k: surfaces[k] for k in order}, hyper, kk, ansatz, g


def lattice():
    names = BASIS[:-1]  # z is nowhere zero on Y, hence its class vanishes
    products = tuple(monomial(*m) for m in combinations_with_replacement(names, 2))
    gram = Matrix([[int(on_y(monomial(*a, *b))) for b in products] for a in products])
    hermite = hermite_normal_form(gram)
    smith = smith_normal_form(gram, domain=ZZ)
    pivots = list(hermite.T.rref()[1])
    inverse = hermite[pivots, :].inv()

    def pairings(poly):
        return Matrix([integrate(mul(poly, {a: 1}), on_y) for a in products])

    def coords(poly):
        v = pairings(poly)
        c = inverse*v[pivots, :]
        assert hermite*c == v
        return c

    return products, gram, hermite, smith, pairings, coords
