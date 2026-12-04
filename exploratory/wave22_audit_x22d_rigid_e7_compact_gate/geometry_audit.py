"""Own Cox sections, fan refinements and second-prime Jacobian certificates."""

import itertools
from fractions import Fraction
from math import prod
import json
import random
from pathlib import Path

from sage.all__sagemath_singular import GF, PolynomialRing, ideal, matrix

HERE = Path(__file__).resolve().parent
PRIME = 31991
SEED = 22173
RAYS = dict(zip(
    ("u1", "u2", "u3", "u4", "u5", "u6", "u7", "zA", "wA"),
    [(1, 0, 0, 0), (0, 1, 0, 0), (-1, -1, -1, 0), (-1, 0, -1, -3),
     (0, -1, -1, 0), (0, 0, -1, -4), (0, 0, 1, 0), (0, 0, 0, -1), (0, 0, 0, 1)],
))
CYCLE = ("u1", "u2", "u4", "u3", "u5")
ORDERS = {"L1": (1, 2, 3), "L2": (3, 1, 2), "L3": (1, 3, 2)}
FACE = {1: ("wA", "u6"), 2: ("wA", "r1"), 3: ("wA", "u4"),
        4: ("wA", "r2"), 5: ("wA", "r3")}
FIBRE = (("x", "y", "zA"), ("y", "e1"), ("x", "e2"), ("y", "e3"),
         ("e2", "e3"), ("e2", "e4"), ("e4", "e5"))


def sections(d6, d4, d5, d3):
    """All lattice points m with e_r = d_r + <m,r> >= 0, d_zA = 1."""
    divisor = {"zA": 1, "u6": d6, "u4": d4, "u5": d5, "u3": d3}
    for m4 in range(2):
        for m3 in range(d6 - 4*m4 + 1):
            for m1 in range(d4 - m3 - 3*m4 + 1):
                for m2 in range(min(d5 - m3, d3 - m1 - m3) + 1):
                    m = (m1, m2, m3, m4)
                    yield {k: divisor.get(k, 0) + sum(a*b for a, b in zip(m, v))
                           for k, v in RAYS.items()}


def refine(charts, face, new_ray):
    face_set = set(face)
    return {frozenset((chart - {r}) | {new_ray})
            for chart in charts if face_set <= chart for r in face
            } | {chart for chart in charts if not face_set <= chart}


def proper(terms, face, name, divide):
    valuations = [sum(e.get(r, 0) for r in face) for _, e in terms]
    common = min(valuations) if divide else 0
    return [(a, dict(e, **{name: v-common})) for (a, e), v in zip(terms, valuations)], common


def chart_ring(chart):
    names = sorted(chart)
    ring = PolynomialRing(GF(PRIME), names, order="degrevlex")
    return ring, dict(zip(names, ring.gens()))


def polynomial(ring, variables, terms):
    result = ring(0)
    for a, e in terms:
        monomial = ring(a)
        for r, x in variables.items():
            if e.get(r):
                monomial *= x ** e[r]
        result += monomial
    return result


def lift_charts():
    return {frozenset((a, CYCLE[(i+1) % 5], s, z))
            for i, a in enumerate(CYCLE) for s in ("u6", "u7") for z in ("wA", "zA")}


def euler_base_and_fourfold(charts, order):
    """Fixed-point equivariant localization and Esole–Jefferson–Kang Table 10."""
    from sympy import Matrix

    initial_rays = dict(RAYS)
    b_coeff = {"zA":1,"u6":5,"u4":5,"u5":2,"u3":3}
    for step in order:
        a,b = FACE[step]
        r = f"r{step}"
        initial_rays[r] = tuple(x+y for x,y in zip(initial_rays[a],initial_rays[b]))
        b_coeff[r] = b_coeff.get(a,0)+b_coeff.get(b,0)-1

    def evaluate(one_parameter_subgroup):
        tris = [Fraction(0)]*5
        for chart in sorted(map(sorted, charts)):
            cone = Matrix([initial_rays[k] for k in chart]).T
            assert abs(cone.det()) == 1
            wt = dict(zip(chart, map(int, cone.inv()*Matrix(one_parameter_subgroup))))
            eq = sum(b_coeff.get(k,0)*v for k,v in wt.items())
            sigma = wt.get("zA",0)
            amb1 = sum(wt.values())
            amb2 = sum(x*y for x,y in itertools.combinations(wt.values(),2))
            c1 = amb1-eq
            c2 = amb2-amb1*eq+eq**2
            for i,part in enumerate((c1*c2,c1**3,c1**2*sigma,c1*sigma**2,sigma**3)):
                tris[i] += Fraction(eq*part, prod(wt.values()))
        assert all(t.denominator == 1 for t in tris)
        return list(map(int,tris))
    tris = evaluate((1,17,71,193))
    assert tris == evaluate((13,59,173,241))
    chi = 6*sum(a*b for a,b in zip((2,60,-135,100,-24),tris))
    return {"base_intersections":tris,"chi_EJK":chi}


def smooth_base(charts, terms):
    nonunit = []
    for chart in sorted(map(sorted, charts)):
        ring, x = chart_ring(chart)
        eq = polynomial(ring, x, terms)
        jac = ideal([eq, *[eq.derivative(v) for v in x.values()]])
        if jac.dimension() >= 0:
            assert jac.dimension() == 0
            hessian = matrix(ring, [[eq.derivative(v).derivative(w) for v in x.values()]
                                     for w in x.values()]).det()
            assert (jac + ideal(hessian)).dimension() < 0
            nonunit.append({"chart": chart, "nodes": int(jac.vector_space_dimension())})
    return nonunit


def branch_transversality(p, q, base_charts):
    """Check smooth Q and the intersections of Q with the factors of P on A."""
    r = [(a, dict(e, u6=e["u6"]-3, u4=e["u4"]-2)) for a, e in p]
    samples = {s: [] for s in ("u6/u4", "u6/R", "u4/R")}
    for chart in sorted({tuple(sorted(c - {"zA", "wA"})) for c in base_charts}):
        assert all(any(all(e[k] == 0 for k in chart) for _, e in terms) for terms in (q,r))
        ring, x = chart_ring(chart)
        qeq, req = (polynomial(ring, x, f) for f in (q, r))
        assert ideal([qeq, *[qeq.derivative(v) for v in x.values()]]).dimension() < 0
        for f in (req, x.get("u6",ring(1)), x.get("u4",ring(1))):
            minors = matrix(ring, [[g.derivative(v) for v in x.values()] for g in (qeq,f)]).minors(2)
            assert ideal([qeq,f,*minors]).dimension() < 0
        for k, left, right in (("u6/u4", x.get("u6", ring(1)), x.get("u4", ring(1))),
                               ("u6/R", x.get("u6", ring(1)), req),
                               ("u4/R", x.get("u4", ring(1)), req)):
            inter = ideal(qeq, left, right)
            if inter.dimension() < 0:
                continue
            assert inter.dimension() == 0
            det = matrix(ring, [[f.derivative(v) for v in x.values()]
                                for f in (qeq, left, right)]).det()
            assert (inter + ideal(det)).dimension() < 0
            extra = {"u6/u4": req, "u6/R": x.get("u4", ring(1)),
                     "u4/R": x.get("u6", ring(1))}[k]
            assert (inter + ideal(extra)).dimension() < 0
            samples[k].append([list(chart), int(inter.vector_space_dimension())])
    return samples


def jacobian_sample(chart, b, w, slice_name, slice_polynomial=None):
    ring, x = chart_ring(chart)
    b, w = (polynomial(ring, x, terms) for terms in (b, w))
    extra = x.get(slice_name) if slice_polynomial is None else polynomial(ring, x, slice_polynomial)
    equations = [b, w] + ([] if extra is None else [extra])
    incidence = ideal(equations).dimension()
    minors = matrix(ring, [[f.derivative(v) for v in x.values()] for f in (b, w)]).minors(2)
    return {"chart": sorted(chart), "slice": slice_name, "incidence_dimension": int(incidence),
            "unit": ideal(equations + minors).dimension() < 0}


def weierstrass(f3, g5):
    return ([(1, {"y": 2, "z": 1}), (-1, {"x": 3})]
            + [(-a, dict(e, zA=e["zA"]+3, x=1, z=2)) for a, e in f3]
            + [(-a, dict(e, zA=e["zA"]+5, z=3)) for a, e in g5])


def run():
    rng = random.Random(SEED)
    systems = [list(sections(*d)) for d in ((5,5,2,3), (4,4,4,4), (6,6,6,6))]
    b0, f0, g0 = [[(rng.choice(tuple(range(-50, 0)) + tuple(range(1, 51))), e) for e in support]
                 for support in systems]
    initial = lift_charts()
    p = [(a, e) for a, e in b0 if e["zA"]]
    q = [(a, e) for a, e in b0 if e["wA"]]
    factors = {k: min(e[k] for _, e in p) for k in RAYS if k not in ("zA", "wA")}
    assert min(e["u6"] for _, e in q) == min(e["u4"] for _, e in q) == 0
    results = {"prime": PRIME, "seed": SEED, "system_sizes": list(map(len, systems)),
               "P_factors": factors, "Q_and_R_basepoint_free": True, "branch_checks": branch_transversality(p, q, initial),
               "lifts": {}, "fourfold_samples": []}
    for lift, order in ORDERS.items():
        charts, b, f3, g5 = initial, b0, f0, g0
        multiplicities = []
        for step in (*order, 4, 5):
            face, name = FACE[step], f"r{step}"
            charts = refine(charts, face, name)
            b, m = proper(b, face, name, True)
            f3, _ = proper(f3, face, name, False)
            g5, _ = proper(g5, face, name, False)
            multiplicities.append(m)
            if len(multiplicities) >= 3:
                label = lift + {3:"", 4:" after r4", 5:"+"}[len(multiplicities)]
                results["lifts"][label] = dict(charts=len(charts), mult=multiplicities[:],
                                                bad=smooth_base(charts, b))
                if len(multiplicities) == 5:
                    results["lifts"][label].update(euler_base_and_fourfold(charts, (*order,4,5)))
        if lift == "L1":
            w = weierstrass(f3, g5)
            for base_chart, divisor in [(("u2", "wA", "r4", "r5"), "r4"),
                                         (("u2", "wA", "r4", "r5"), "r5"),
                                         (("u1", "u2", "r1", "r2"), "r1")]:
                assert frozenset(base_chart) in charts
                results["fourfold_samples"].append(jacobian_sample(set(base_chart) | {"x", "y"}, b, w, divisor))
            control_chart = {"r4","r5","u2","wA","x","y"}
            results["fourfold_negative_control"] = jacobian_sample(
                control_chart, b, [(1,{"y":2}),(-1,{"x":3})], "r4")
            fibre_charts = {frozenset(("x", "y", "zA"))}
            total_s = [(1, {"zA": 1})]
            for i, face in enumerate(FIBRE, 1):
                e = f"e{i}"
                fibre_charts = refine(fibre_charts, face, e)
                b, _ = proper(b, face, e, False)
                w, _ = proper(w, face, e, True)
                total_s, _ = proper(total_s, face, e, False)
            for face in (("e4","e6","e7"), ("e1","e3","e5"), ("zA","e3","e7"), ("y","e6","e7")):
                if frozenset(face) in fibre_charts:
                    results["fourfold_samples"].append(
                        jacobian_sample(set(face) | {"u1","u2","u6"}, b, w, "total zA", total_s))
    return results


if __name__ == "__main__":
    output = run()
    (HERE / "geometry.json").write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")
