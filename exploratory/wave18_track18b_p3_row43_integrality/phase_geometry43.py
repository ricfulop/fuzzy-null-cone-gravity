"""Transport of the flux and of the obstruction to the adjacent fibred toric phases.

For each valid fibration-preserving flip of phases43.json (circuit side Z+ in
the present fan replaced by Z-):
  1. Disjointness (QQ, chart by chart on the member that carries the surface):
     a certified surface T misses the flop locus V(Z+) iff J_T + (Z+ coords)
     is the unit ideal on every z-free chart.  A surface missing V(Z+) lies in
     X \\ V(Z+) = X' \\ V(Z-), so it is untouched by the flop.
  2. Flux transport: the flop correspondence Gamma is the identity on the
     common open set, so the transported flux G' satisfies G'.T = G.T for every
     T from step 1; with the phase-independent conditions G'.H.D = 0 this is a
     linear system on L' (x) Q.  We record its rank, its consistency and, when
     G' is pinned, G'^2, N_D3', the order of x' = G' + c2'/2 and x'.S for the
     obstruction surface S = E1s_section (whose class is recomputed in X').
  3. The Table A.1 matter classes are NOT reused in the flopped phases (the
     direct flux system with them has no solution there, phases43 record).
Writes phase_geometry43.json (passagemath-singular).
"""
import json
from pathlib import Path

from sage.all__sagemath_singular import QQ, PolynomialRing, ZZ, matrix, vector

from chow43 import Row43, chern_parts
from geometry43 import classes, surfaces
from members43 import member
from surfaces43 import SPECS, chart_env, evaluate
from toric43 import build_fan

HERE = Path(__file__).resolve().parent


def avoids(name, side):
    mem_name, exprs = SPECS[name]
    mem = member(mem_name)
    _, cones = build_fan()
    ring = PolynomialRing(QQ, [f"u{i}" for i in range(6)], order="degrevlex")
    for cone in sorted(tuple(sorted(c)) for c in cones if "z" not in c):
        env = chart_env(ring, cone, mem)
        gens = [ring(evaluate(e, env)) for e in exprs] + [env[n] for n in side]
        if list(ring.ideal(gens).groebner_basis()) != [1]:
            return False
    return True


def class_of(g, spec):
    ch = g.ch
    cls = ch.R.zero()
    for item in spec:
        sgn, gens = item if isinstance(item, tuple) else (1, item)
        cls += sgn * ch.mul(*gens)
    return ch.nf(cls)


def main():
    geo = json.loads((HERE / "geometry43.json").read_text())
    ph = json.loads((HERE / "phases43.json").read_text())
    g0 = Row43()
    G0 = g0.ch.nf(sum(QQ(s) * p for s, p in zip(geo["G_coefficients"], g0.prods)))
    out = {}
    for p in ph["phases"]:
        if not p["valid_smooth_complete"] or p["breaks_fibration"]:
            continue
        key = "+".join(p["remove"]) + "->" + "+".join(p["insert"])
        side = p["remove"]
        g = Row43(cones=[frozenset(c) for c in p["cones"]])
        ch, c = g.ch, classes(g)
        specs = surfaces(classes(g0))
        specs_new = surfaces(c)
        avoid = {s: avoids(s, side) for s in SPECS}
        rows, rhs = [], []
        for d in g.basis_names:
            rows.append(g.vec(ch.mul(g.H, g.basis[d])))
            rhs.append(QQ(0))
        used = []
        for s, ok in avoid.items():
            if ok and s != "E1s_section" and s != "E1s_residual":
                rows.append(g.svec(class_of(g, specs_new[s][0])))
                rhs.append(g0.ch.integrate(g0.ch.mul(class_of(g0, specs[s][0]), G0)))
                used.append(s)
        A = matrix(QQ, rows)
        gram = matrix(QQ, [g.vec(pp) for pp in g.prods])
        free = gram.right_kernel().dimension()
        rec = {"flop_locus": side, "surfaces_avoiding_locus": sorted(s for s, ok in avoid.items() if ok),
               "surfaces_meeting_locus": sorted(s for s, ok in avoid.items() if not ok),
               "conditions_used": used, "rank_conditions": int(A.rank()),
               "rank_L_prime": int(gram.rank())}
        cY = g.cY
        chi = g.onY(cY[4])
        rec["chi"] = int(chi)
        D, _, _ = gram.change_ring(ZZ).smith_form()
        rec["smith"] = [int(D[i, i]) for i in range(int(gram.rank()))]
        try:
            sol = A.solve_right(vector(QQ, rhs))
            rec["consistent"] = True
        except ValueError:
            rec["consistent"] = False
            out[key] = rec
            print(key, rec, flush=True)
            continue
        pinned = A.right_kernel().dimension() == free
        rec["G_pinned"] = bool(pinned)
        if pinned:
            G = ch.nf(sum(s * pp for s, pp in zip(sol, g.prods)))
            x = G + cY[2] / 2
            S = class_of(g, specs_new["E1s_section"][0])
            G2 = g.onY(ch.mul(G, G))
            rec.update(G_squared=str(G2), N_D3=str(chi / 24 - G2 / 2),
                       G_S=str(ch.integrate(ch.mul(S, G))), c2_S=str(ch.integrate(ch.mul(S, cY[2]))),
                       x_S=str(ch.integrate(ch.mul(S, x))),
                       S_S=str(ch.integrate(ch.mul(S, chern_parts(ch, specs_new["E1s_section"][0][0],
                                                                    [g.Q, g.P], 2)[2]))),
                       x_pairings=[str(a) for a in g.vec(x)],
                       gram=[[int(a) for a in r] for r in gram.rows()],
                       S_pairings=[str(a) for a in g.svec(S)])
        out[key] = rec
        print(key, {k: v for k, v in rec.items() if k not in ("x_pairings", "gram", "S_pairings")},
              flush=True)
    (HERE / "phase_geometry43.json").write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
