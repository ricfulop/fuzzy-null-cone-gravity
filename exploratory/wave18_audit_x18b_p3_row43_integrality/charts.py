"""Independent chart certificates over a finite field and over Q."""
import argparse
import json
from pathlib import Path

from sage.all__sagemath_singular import GF, QQ, PolynomialRing, matrix

from fan import ROW33, ROW43, cox_terms, evaluate_terms, fan, sr_ideal

HERE = Path(__file__).resolve().parent


def unit(ideal):
    return list(ideal.groebner_basis()) == [1]


def chart(ring, cone, mem, lift):
    coords = dict.fromkeys((*"abcd", "e0", "e1", "f0", "f1", "f2",
                            "z", "v", "t", "s", "x", "y"), ring.one())
    coords.update(zip(cone, ring.gens(), strict=True))
    v = coords
    base = tuple(v[n] for n in "abcd") if lift else (v["f0"]*v["f1"]*v["f2"], *(v[n] for n in "abc"))
    d = {int(k): evaluate_terms(p, base) for k, p in mem["coefficients"].items()}
    eq = [v["e0"]*v["e1"] - v["z"]*evaluate_terms(mem["W2"], base)]
    if lift:
        eq.append(v["f0"]*v["f1"]*v["f2"] - v["v"]*evaluate_terms(mem["W3"], base))
    P = sum(d[i]*ring.prod(v[k] for k in names) for i, names in cox_terms(lift))
    return v, base, d, [*eq, P]


def singular_ideal(ring, equations, zero=()):
    original_variables = ring.gens()
    variables = list(original_variables)
    # Eliminate a variable only via a constant, invertible derivative.
    # Variables marking the uncovered boundary survive the elimination.
    elim = []
    while equations:
        pivot = next(((k, x, f.derivative(x)) for k, f in enumerate(equations)
                      for x in variables if x not in zero and f.derivative(x).is_constant()
                      and f.derivative(x) != 0), None)
        if pivot is None:
            break
        k, x, derivative = pivot
        equation = equations[k]
        value = x-equation*(ring(derivative).constant_coefficient()**-1)
        equations = [f.subs({x: value}) for j, f in enumerate(equations) if j != k]
        variables.remove(x)
        elim.append(str(x))
    if not equations:
        return ring.ideal(1), elim
    substitution = dict.fromkeys(zero, ring.zero())
    jacobian = matrix(ring, [[f.derivative(x).subs(substitution) for x in variables] for f in equations])
    return ring.ideal([f.subs(substitution) for f in equations] +
                      list(jacobian.minors(len(equations))) + list(zero)), elim


def check_cubic(field, monomials):
    ring = PolynomialRing(field, "a,b,c,d", order="degrevlex")
    f = evaluate_terms(monomials, ring.gens())
    return all(unit(ring.ideal([f, *(f.derivative(x) for x in ring.gens()), x-1])) for x in ring.gens())


def available_charts(row, lift):
    rays, cones = fan(row, lift)
    sr = sr_ideal(rays, cones)
    missing = {"z", "v"} if lift else {"z"}
    assert ("e0", "z") in sr and ("e1", "z") in sr
    if lift:
        assert all(tuple(sorted((k, "v"))) in sr for k in ("f0", "f1", "f2"))
    charts = [cone for cone in cones if missing.isdisjoint(cone)]
    for cone in cones:
        # The affine opens for the face left after inverting the missing
        # coordinates are contained in at least one of the retained charts.
        assert any((set(cone)-missing) <= set(other) for other in charts)
    return charts


def smoothness(mem, row, prime):
    lift = row == ROW33
    pending = available_charts(row, lift)
    ring = PolynomialRing(GF(prime), [f"u{i}" for i in range(len(pending[0]))], order="degrevlex")
    certified = []
    records = []
    while pending:
        # A certified chart with precisely one extra coordinate turned
        # nonzero covers that entire open part of the current chart.
        def boundary(cone):
            coords = set(cone)
            return sorted({next(iter(diff)) for previous in certified
                           if len(diff := coords-set(previous)) == 1})

        current = max(pending, key=lambda cone: (len(boundary(cone)), cone))
        pending.remove(current)
        coords, _, _, equations = chart(ring, current, mem, lift)
        guards = boundary(current)
        ideals, elim = singular_ideal(ring, equations, [coords[k] for k in guards])
        record = {"cone": current, "boundary_zero": guards, "eliminated": elim, "unit": unit(ideals)}
        records.append(record)
        print(json.dumps(record), flush=True)
        if not record["unit"]:
            reduced = ideals.groebner_basis()
            record["nonunit_basis"] = list(map(str, reduced))
            break
        certified.append(current)
    return {"prime": prime, "chart_count": len(records)+len(pending), "charts": records,
            "all_unit": len(certified) == len(records)+len(pending)}


def surface_checks(mem, row, prime=None, matter=True):
    lift = row == ROW33
    charts = available_charts(row, lift)
    field = QQ if prime is None else GF(prime)
    ring = PolynomialRing(field, [f"u{i}" for i in range(len(charts[0]))], order="degrevlex")
    names = list(mem["sections"]) if lift else ["e1", "residual"]
    if lift and matter:
        names += ["g32_x", "g32_y"]
    output = {k: {"nonempty_charts": 0, "contained": True, "smooth": True, "dimension_two": True}
              for k in names}
    for cone in charts:
        v, base, d, equations = chart(ring, cone, mem, lift)
        specs = {}
        if lift:
            for k in mem["sections"]:
                a, b = (sum(x*c for x, c in zip(base, line)) for line in mem["lines"][k])
                specs[k] = [v[k], v["y"], a, b, equations[1 if k.startswith("e") else 0]]
            if matter:
                xn = v["e1"]*v["f2"]*v["t"]
                yn = v["f0"]*v["s"]
                specs.update({"g32_x": [*equations[:2], v["f1"], d[6]*v["x"]+d[9]*xn, d[7]*v["x"]+d[10]*xn],
                              "g32_y": [*equations[:2], v["f1"], d[6]*v["y"]+d[7]*yn, d[9]*v["y"]+d[10]*yn]})
        else:
            a, b = (sum(x*c for x, c in zip(base, line)) for line in mem["line"])
            residual = (v["e0"]*v["f0"]*v["f1"]*v["x"]*(d[2]*v["y"]+d[3]*v["f0"]*v["s"])
                        +v["z"]*v["t"]*(d[6]*v["y"]+d[7]*v["f0"]*v["s"]))
            specs = {"e1": [v["e1"], a, b, v["s"]], "residual": [v["e1"], a, b, residual]}
        for name in names:
            eqs = [ring(f) for f in specs[name]]
            ideal = ring.ideal(eqs)
            basis = ideal.groebner_basis()
            if list(basis) == [1]:
                continue
            entry = output[name]
            entry["nonempty_charts"] += 1
            entry["contained"] &= all(f.reduce(basis) == 0 for f in equations)
            entry["dimension_two"] &= ideal.dimension() == 2
            jac = matrix(ring, [[f.derivative(u) for u in ring.gens()] for f in eqs])
            entry["smooth"] &= unit(ideal + ring.ideal(jac.minors(len(eqs))))
        print("checked surfaces on", ",".join(cone), flush=True)
    return output


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("member")
    parser.add_argument("--prime", type=int, default=32003)
    parser.add_argument("--output", required=True)
    parser.add_argument("--surfaces", action="store_true")
    args = parser.parse_args()
    input43 = json.loads((HERE/"members_input.json").read_text())
    if args.member in input43:
        mem, row = input43[args.member], ROW43
    else:
        mem, row = json.loads(Path(args.member).read_text()), ROW33
    out = {"member": args.member, "smoothness": smoothness(mem, row, args.prime)}
    cubic = mem["W2" if row == ROW43 else "W3"]
    out["gauge_cubic_smooth_mod_p"] = check_cubic(GF(args.prime), cubic)
    print("cubic smooth", out["gauge_cubic_smooth_mod_p"], flush=True)
    if args.surfaces:
        out["surfaces_QQ" if row == ROW43 else "surfaces_mod_p"] = surface_checks(
            mem, row, None if row == ROW43 else args.prime)
    Path(args.output).write_text(json.dumps(out, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
