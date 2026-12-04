"""Audit X19B: chart-by-chart smoothness of the complete intersection over GF(p).

Method (independent of Track 19B's charts.py):
  * every maximal cone sigma whose rays avoid the compensators z, v gives an
    affine chart A^n with the Cox coordinates of sigma as coordinates and all
    other Cox coordinates set to 1;
  * a combinatorial cover test shows these charts contain every point of Y
    (Y misses V(z) and V(v) by the SR pairs);
  * in each chart, an equation of the form c*u + g (c a nonzero constant, g free
    of u) is used to eliminate u (the chart is then the graph of u over the
    remaining coordinates, so Jacobian rank drops by exactly one); the remaining
    equations plus ALL maximal minors of their Jacobian must be the unit ideal
    (no overlap guard: every chart is checked on its whole affine space).
The empty special singular locus lifts to characteristic zero by properness of
the projective family over Spec Z (localized): the image of the closed singular
scheme is closed, so it cannot contain the generic point without the prime.
"""
import json
import time
from math import prod

from sage.all__sagemath_singular import GF, QQ, PolynomialRing, matrix

from model import Y31


def evaluate(terms, coords):
    return sum(t[-1] * prod(x ** e for x, e in zip(coords, t[:-1], strict=True)) for t in terms)


def check_member_degrees(data, model):
    row = model.row
    degs = model.degrees
    assert set(map(int, data["coefficients"])) == set(degs)
    blocks = [(row[0], data["W2"])] + ([(row[1], data["W3"])] if model.lifted else [])
    blocks += [(degs[int(i)], t) for i, t in data["coefficients"].items()]
    for d, terms in blocks:
        assert all(len(t) == 5 and sum(t[:4]) == d and min(t[:4]) >= 0 for t in terms)
        assert len({tuple(t[:4]) for t in terms}) == len(terms)
    d8 = data["coefficients"]["8"]
    return {"degrees_ok": True, "d8_constant": degs[8] == 0,
            "d8_nonzero": any(t[-1] != 0 for t in d8)}


def equations(data, model, coord):
    """Q2, [Q3,] P in Cox coordinates (dict name -> ring element)."""
    if model.lifted:
        base = [coord[k] for k in ("a", "b", "c", "d")]
    else:
        base = [coord["f0"] * coord["f1"] * coord["f2"], coord["a"], coord["b"], coord["c"]]
    eqs = [coord["e0"] * coord["e1"] - coord["z"] * evaluate(data["W2"], base)]
    if model.lifted:
        eqs.append(coord["f0"] * coord["f1"] * coord["f2"] - coord["v"] * evaluate(data["W3"], base))
    P = 0
    for i, names in model.monomials.items():
        P += evaluate(data["coefficients"][str(i)], base) * prod(coord[k] for k in names)
    eqs.append(P)
    return eqs


def good_charts(model):
    C = model.C
    bad = set(model.compensators)
    charts = [c for c in C.cones if bad.isdisjoint(c)]
    covered = all(any(set(c) - bad <= set(g) for g in charts) for c in C.cones)
    return charts, covered


def eliminate_unit_pivots(eqs, variables):
    """Repeatedly solve an equation c*u + g = 0 (c constant != 0) for u."""
    eqs = list(eqs)
    variables = list(variables)
    eliminated = []
    while True:
        hit = None
        for j, f in enumerate(eqs):
            for u in variables:
                df = f.derivative(u)
                if df.is_constant() and df != 0:
                    hit = (j, u, df.constant_coefficient())
                    break
            if hit:
                break
        if hit is None:
            return eqs, variables, eliminated
        j, u, c = hit
        f = eqs.pop(j)
        repl = u - f / c
        assert repl.derivative(u) == 0
        eqs = [g.subs({u: repl}) for g in eqs]
        variables.remove(u)
        eliminated.append(str(u))
        if not eqs:
            return eqs, variables, eliminated


def chart_singular_ideal(data, model, cone, field, eliminate=True):
    n = len(cone)
    R = PolynomialRing(field, [f"u{i}" for i in range(n)], order="degrevlex")
    coord = {k: R.one() for k in model.C.rays}
    coord.update(dict(zip(cone, R.gens())))
    eqs = equations(data, model, coord)
    variables = list(R.gens())
    eliminated = []
    if eliminate:
        eqs, variables, eliminated = eliminate_unit_pivots(eqs, variables)
    if not eqs:
        return R, R.ideal(1), eliminated
    jac = matrix(R, [[f.derivative(g) for g in variables] for f in eqs])
    return R, R.ideal(eqs + list(jac.minors(len(eqs)))), eliminated


def smoothness(data, model, prime, verbose=False, eliminate=True):
    info = check_member_degrees(data, model)
    charts, covered = good_charts(model)
    assert covered
    field = GF(prime)
    out = []
    t0 = time.time()
    for cone in charts:
        t = time.time()
        R, J, elim = chart_singular_ideal(data, model, cone, field, eliminate)
        gb = J.groebner_basis(algorithm="libsingular:slimgb")
        unit = list(gb) == [1]
        out.append({"cone": list(cone), "eliminated_chart_coordinates": elim,
                    "unit_ideal": unit, "seconds": round(time.time() - t, 2)})
        if verbose:
            print(cone, unit, round(time.time() - t, 1), flush=True)
        if not unit:
            break
    return {"prime": prime, "row": list(model.row), "charts_checked": len(out),
            "charts_unit": sum(r["unit_ideal"] for r in out), "cover_ok": covered,
            "all_maximal_cones": len(model.C.cones), **info,
            "method": ("unit-pivot elimination then full maximal minors, no overlap guard"
                       if eliminate else "full Jacobian maximal minors, no elimination, no overlap guard"),
            "charts": out, "total_seconds": round(time.time() - t0, 1)}


def surface_in_charts(data, model, generators_fn, field=QQ):
    """Exact test that V(generators) lies in Y; returns nonempty chart records."""
    rec = []
    for cone in model.C.cones:
        n = len(cone)
        R = PolynomialRing(field, [f"u{i}" for i in range(n)], order="degrevlex")
        coord = {k: R.one() for k in model.C.rays}
        coord.update(dict(zip(cone, R.gens())))
        gens = generators_fn(coord)
        I = R.ideal(gens)
        gb = list(I.groebner_basis())
        if gb == [1]:
            continue
        eqs = equations(data, model, coord)
        contained = all(f.reduce(gb) == 0 for f in eqs)
        linear = all(g.total_degree() == 1 for g in gb)
        rec.append({"cone": list(cone), "dimension": int(I.dimension()), "contained_in_Y": contained,
                    "linear_generators": linear, "prime_ideal": bool(I.is_prime())})
    return rec
