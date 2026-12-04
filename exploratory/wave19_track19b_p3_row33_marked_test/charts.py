"""Chart Jacobian certificates for the proper double lift."""
import json
from math import prod
from pathlib import Path

from sage.all__sagemath_singular import GF, QQ, PolynomialRing, matrix

from fan import ROW33, cox_terms, fan, sr_ideal
from paper_classes import coefficient_degrees

HERE = Path(__file__).resolve().parent


def evaluate(terms, coords):
    return sum(term[-1]*prod(x**power for x,power in zip(coords, term[:-1], strict=True)) for term in terms)


def member():
    """Read the frozen coefficient tuples and check homogeneous degrees."""
    data = json.loads((HERE/"trial33.json").read_text())
    check_member(data)
    return data


def check_member(data, row=ROW33):
    degrees = coefficient_degrees(*row)
    assert set(map(int, data["coefficients"])) == set(degrees)
    for degree, terms in [
        (row[0], data["W2"]), *([(row[1], data["W3"])] if row[1] != 1 else []),
        *((degree, data["coefficients"][str(i)]) for i,degree in degrees.items()),
    ]:
        assert all(len(t) == 5 and sum(t[:4]) == degree and min(t[:4]) >= 0 for t in terms)
        assert len({tuple(t[:4]) for t in terms}) == len(terms)
    assert data["coefficients"]["8"][0][-1] != 0


def cover(row=ROW33):
    lift = row[1] != 1
    rays, cones = fan(row, lift)
    sr = sr_ideal(rays, cones)
    assert ("e0","z") in sr and ("e1","z") in sr
    excluded = {"z"}
    if lift:
        assert all((f,"v") in sr for f in ("f0","f1","f2"))
        excluded.add("v")
    charts = [c for c in cones if excluded.isdisjoint(c)]
    assert all(any(set(c)-excluded <= set(good) for good in charts) for c in cones)
    return rays, charts


def equations(data, coord, lift=True):
    e = coord
    base = [e[k] for k in "abcd"] if lift else [e["f0"]*e["f1"]*e["f2"], *(e[k] for k in "abc")]
    coefs = {int(i): evaluate(terms, base) for i,terms in data["coefficients"].items()}
    eq = [e["e0"]*e["e1"] - e["z"]*evaluate(data["W2"], base)]
    if lift:
        eq.append(e["f0"]*e["f1"]*e["f2"] - e["v"]*evaluate(data["W3"], base))
    eq.append(sum(coefs[i]*prod(e[k] for k in term) for i,term in cox_terms(lift)))
    return coefs, eq


def is_unit(ideal):
    return list(ideal.groebner_basis()) == [1]


def singular_locus(ring, equations, fixed_zero):
    variables = list(ring.gens())
    equations = list(equations)
    eliminated = []
    while equations:
        pivots = ((j, variable, equation.derivative(variable))
                  for j,equation in enumerate(equations) for variable in variables if variable not in fixed_zero)
        pivot = next((p for p in pivots if p[2].is_constant() and p[2] != 0), None)
        if pivot is None:
            break
        j, variable, derivative = pivot
        replacement = variable - equations.pop(j)/derivative.constant_coefficient()
        equations = [f.subs({variable: replacement}) for f in equations]
        variables.remove(variable)
        eliminated.append(str(variable))
    if not equations:
        return ring.ideal(1), eliminated
    substitutions = dict.fromkeys(fixed_zero, ring.zero())
    jacobian = matrix(ring, [[f.derivative(k).subs(substitutions) for k in variables] for f in equations])
    ideal = ring.ideal([*(f.subs(substitutions) for f in equations),
                        *jacobian.minors(len(equations)), *fixed_zero])
    return ideal, eliminated


def smoothness(data, prime, verbose=False, row=ROW33):
    check_member(data, row)
    lift = row[1] != 1
    rays, pending = cover(row)
    field = GF(prime)
    ring = PolynomialRing(field, [f"u{i}" for i in range(len(pending[0]))], order="degrevlex")
    certified = []
    records = []

    def covered_complements(cone):
        return sorted({next(iter(diff)) for c in certified if len(diff := set(cone)-set(c)) == 1})

    while pending:
        cone = max(pending, key=lambda c: (len(covered_complements(c)), c))
        pending.remove(cone)
        coord = dict.fromkeys(rays, ring.one()) | dict(zip(cone, ring.gens(), strict=True))
        _, eq = equations(data, coord, lift=lift)
        boundary = covered_complements(cone)
        bad, eliminated = singular_locus(ring, eq, [coord[k] for k in boundary])
        passed = is_unit(bad)
        result = {"cone": list(cone), "boundary": boundary, "eliminated": eliminated, "unit": passed}
        records.append(result)
        if verbose:
            print(result, flush=True)
        if passed:
            certified.append(cone)
        else:
            result["bad_basis"] = list(map(str, bad.groebner_basis()))
            break

    p3 = PolynomialRing(field, list("abcd"))
    base = p3.gens()
    w2 = evaluate(data["W2"], base)
    w3 = evaluate(data["W3"], base) if lift else base[0]

    def hypersurface_checks(f):
        return [is_unit(p3.ideal([f, *(f.derivative(k) for k in base), chart-1])) for chart in base]

    gauge = (w2,w3)
    transverse = matrix(p3, [[f.derivative(k) for k in base] for f in gauge]).minors(2)
    crossing = [is_unit(p3.ideal([*gauge,*transverse,chart-1])) for chart in base]
    return {"prime": prime, "charts": records, "certified": len(certified), "total": len(records)+len(pending),
            "W2_smooth": hypersurface_checks(w2), "W3_smooth": hypersurface_checks(w3),
            "W2_intersection_W3_smooth": crossing}


def rational_surfaces(reference, tuned):
    """Check the witness and a coordinate graph independently over QQ."""
    rays, cones = cover()
    ring = PolynomialRing(QQ, [f"u{i}" for i in range(7)], order="degrevlex")
    result = {"point_fibre": [], "t_y_graph": []}
    for cone in cones:
        coord = dict.fromkeys(rays, ring.one()) | dict(zip(cone, ring.gens(), strict=True))
        for name, data in (("point_fibre", tuned), ("t_y_graph", reference)):
            coefs, eq = equations(data, coord)
            if name == "point_fibre":
                generators = [coord["a"], coord["b"], coord["c"]+coord["d"], coord["e1"], coord["f1"]]
            else:
                generators = [*eq[:2], coord["t"], coord["y"], coefs[3]]
            ideal = ring.ideal(generators)
            basis = list(ideal.groebner_basis())
            if basis == [1]:
                continue
            in_y = all(f.reduce(basis) == 0 for f in eq)
            # A fixed base point can make a linear homogeneous equation a
            # nonzero constant on a chart. Nonempty witness charts have
            # exactly five independent affine-linear equations.
            singular, _ = singular_locus(ring, generators, [])
            result[name].append({"cone": list(cone), "dimension": int(ideal.dimension()),
                                 "contained": in_y, "smooth": is_unit(singular),
                                 "linear": all(g.total_degree() == 1 for g in basis)})
    assert result["point_fibre"] and all(r["dimension"] == 2 and r["contained"] and
                                       r["smooth"] and r["linear"] for r in result["point_fibre"])
    assert result["t_y_graph"] and all(r["dimension"] == 2 and r["contained"] for r in result["t_y_graph"])
    return result


def row43_point_surface(data, row):
    rays, cones = cover(row)
    ring = PolynomialRing(QQ,[f"u{i}" for i in range(6)], order="degrevlex")
    result = []
    for cone in cones:
        coord = dict.fromkeys(rays,ring.one()) | dict(zip(cone,ring.gens(),strict=True))
        _,eq = equations(data,coord,lift=False)
        ideal = ring.ideal([coord[k] for k in ("a","b","e1","f1")])
        basis = list(ideal.groebner_basis())
        if basis == [1]:
            continue
        assert len(basis) == 4 and all(f.total_degree() == 1 for f in basis)
        assert all(f.reduce(basis) == 0 for f in eq)
        result.append(list(cone))
    assert len(result) == 4
    return result


def rational_bisection_graph(data):
    rays, cones = cover()
    ring = PolynomialRing(QQ,[f"u{i}" for i in range(7)],order="degrevlex")
    base_ring = PolynomialRing(QQ,list("abcd"),order="degrevlex")
    base_variables = base_ring.gens()
    exceptional = base_ring.ideal([evaluate(terms,base_variables)
        for terms in (data["member"]["W3"],data["plane"],data["ell"])])
    assert int(exceptional.dimension()) == 1
    result = {"first":[],"second":[]}
    for cone in cones:
        coord = dict.fromkeys(rays,ring.one()) | dict(zip(cone,ring.gens(),strict=True))
        coefs,eq = equations(data["member"],coord)
        base = [coord[k] for k in "abcd"]
        plane,ell = [evaluate(data[k],base) for k in ("plane","ell")]
        common = [*eq[:2],coord["x"],plane]
        factors = [coord["f1"]*coord["f2"]*coord["y"]-ell*coord["s"],
                   coefs[8]*coord["y"]-data["m"]*coord["f0"]*coord["s"]]
        for name,factor in zip(result,factors,strict=True):
            generators = [*common,factor]
            ideal = ring.ideal(generators)
            basis = list(ideal.groebner_basis())
            if basis == [1]:
                continue
            assert int(ideal.dimension()) == 2
            assert all(f.reduce(basis) == 0 for f in eq)
            bad,_ = singular_locus(ring,generators,[])
            result[name].append({"cone":list(cone),"smooth":is_unit(bad)})
    assert all(result.values())
    return result


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--prime", type=int, default=32009)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    result = smoothness(member(), args.prime, verbose=True)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    assert result["certified"] == result["total"] and all(result["W3_smooth"])
