"""Audit X18A probe 3 (smoothness replay at one prime) and C1/C5 containment.

Run inside an isolated passagemath-singular environment (see reproduce.py):
    uv run --isolated --no-project --python 3.12 --with passagemath-singular==10.8.15 \
        python smooth_check.py <geometry json> <prime> <graph ray | toric:a,b,c> <out json>

The audit builds the fivefold fan and the hypersurface polynomial itself (fivefold.py);
only the integer coefficient table is read from 18A's committed geometry JSON (data).
Every term is checked to be an anticanonical monomial of the audit's own polytope.
Each of the maximal-cone charts is certified by a Groebner basis {1} for
(P, dP/dz_1..5, forced zeros) over GF(p); a forced zero z_rho = 0 is used only when
U_sigma minus {z_rho = 0} lies in an already certified chart (sigma minus rho is a
face of a certified cone).
"""
import json
import sys
import time

from sage.all__sagemath_singular import GF, QQ, PolynomialRing

from fivefold import B_EXC, B_FIBER, Model


def build(geom, R, v, model):
    names = model.fan.names
    allowed = {tuple(model.cox_exponents(p)[n] for n in names) for p in model.anticanonical_points()}
    P = R.zero()
    used = set()
    fib = dict(zip(("x", "t", "y", "s"), range(4)))
    for key, terms in geom["coefficients"].items():
        i = int(key)
        for base_exp, coef in terms:
            e = {n: 0 for n in names}
            for j, a in enumerate(base_exp):
                for n in model.pull[j]:
                    e[n] += a
            for n, k in fib.items():
                e[n] += B_FIBER[i][k]
            for n, k in B_EXC[i].items():
                e[n] += k
            vec = tuple(e[n] for n in names)
            assert vec in allowed, (i, base_exp)
            assert vec not in used
            used.add(vec)
            mono = R.one()
            for n in names:
                mono *= v[n] ** e[n]
            P += coef * mono
    return P, len(used), len(allowed)


def main():
    geom_path, prime, graph_ray, out_path = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]
    geom = json.load(open(geom_path))
    w2, w3 = geom["W2_W3"]
    if "tuned_face" in geom:
        out_extra = {"tuned_face": geom["tuned_face"], "seed": geom["seed"], "switched_off": geom["switched_off"]}
    else:
        out_extra = {}
    model = Model(w2, w3, geom["index"])
    names = model.fan.names
    # cross-check 18A's fan against the audit fan
    mine = {frozenset(c) for c in model.fan.cones}
    theirs = {frozenset(c) for c in geom["cones"]}
    rays_ok = all(tuple(geom["rays"][n]) == tuple(model.fan.rays[n]) for n in names)
    out = {"geometry": geom_path.split("/")[-1], "prime": prime, "fan_matches_18A": mine == theirs and rays_ok,
           "n_cones": len(mine), **out_extra}
    # containment of the graph surface C = V(u, x, y f1 f2 - s) over QQ
    RQ = PolynomialRing(QQ, names)
    vq = dict(zip(names, RQ.gens()))
    PQ, nterms, nall = build(geom, RQ, vq, model)
    out["n_terms"], out["n_anticanonical_monomials"] = nterms, nall
    if graph_ray.startswith("toric:"):
        face = graph_ray.split(":")[1].split(",")
        red = PQ.subs({vq[n]: 0 for n in face})
        out["graph_surface"] = "V(" + ",".join(face) + ")"
    else:
        red = PQ.subs({vq[graph_ray]: 0, vq["x"]: 0, vq["s"]: vq["y"] * vq["f1"] * vq["f2"]})
        out["graph_surface"] = f"V({graph_ray},x,y*f1*f2-s)"
    out["P_vanishes_identically_on_graph_surface"] = red == 0
    if red != 0:
        out["graph_surface_residual_terms"] = len(red.monomials())
    # charts over GF(p)
    covered, charts = [], []
    pending = sorted(model.fan.cones, key=lambda c: sorted(c))
    t0 = time.time()
    while pending:
        def forced(cone):
            return sorted({n for n in cone for c in covered if len(cone - c) == 1 and n in cone - c})
        cone = max(pending, key=lambda c: (len(forced(c)), sorted(c)))
        pending.remove(cone)
        var = sorted(cone)
        R = PolynomialRing(GF(prime), var, order="degrevlex")
        g = dict(zip(var, R.gens()))
        sub = {n: (g[n] if n in cone else R.one()) for n in names}
        P, _, _ = build(geom, R, sub, model)
        fz = forced(cone)
        gens = [g[n] for n in fz] + [P] + [P.derivative(g[n]) for n in var]
        gb = R.ideal(gens).groebner_basis(algorithm="libsingular:slimgb")
        unit = list(gb) == [1]
        charts.append({"cone": var, "forced_zero": fz, "unit": unit})
        if unit:
            covered.append(cone)
        print(len(charts), var, fz, unit, round(time.time() - t0, 1), flush=True)
    out["charts"] = charts
    out["n_certified"] = sum(c["unit"] for c in charts)
    out["all_charts_certified"] = out["n_certified"] == len(charts)
    out["seconds"] = round(time.time() - t0, 1)
    json.dump(out, open(out_path, "w"), indent=1, allow_nan=False, sort_keys=True)
    print(json.dumps({k: v for k, v in out.items() if k != "charts"}))


if __name__ == "__main__":
    main()
