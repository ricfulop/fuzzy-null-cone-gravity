"""Audit X19B: point-fibre surfaces V(e_i, f_j) over a base point and their marks.

For a base point p in W2 n W3 and a pair (e_i, f_j) spanning a cone, the
surface S = V(e_i, f_j) over p lies in Y exactly when every monomial of P that
avoids both e_i and f_j has a coefficient d_k vanishing at p (the lifts Q2, Q3
vanish automatically on e_i = 0 resp. f_j = 0 over W2 n W3).  Its ambient class
is H^3 E_i F_j (lifted rows) or H^2 E_i F_j (n3 = 1 rows, where f_j = 0 forces
the base point onto the toric plane W3).
Three independent evaluations of each pairing are provided:
  (a) Groebner-ring integration of  class * [S]  on the ambient;
  (b) restriction to the toric orbit surface (toricsurface.py);
  (c) for c2, the normal-bundle sequence 0 -> N_{S/Y} -> N_{S/X} -> N_{Y/X}|_S -> 0.
"""
from fractions import Fraction

from model import to_fraction
from toricsurface import OrbitSurface, add, scale


def base_tau(model):
    return ("a", "b", "c") if model.lifted else ("a", "b")


def surface_class(model, ei, fj):
    C = model.C
    k = 3 if model.lifted else 2
    return C.H ** k * C.D[ei] * C.D[fj]


def needed_coefficients(model, ei, fj):
    return [i for i, names in model.monomials.items() if ei not in names and fj not in names]


def restrict_poly_deg2(poly, surf, chow):
    """Integrate a degree-two ring element over the orbit surface."""
    gens = chow.R.gens()
    restr = {str(g): surf.restriction(str(g)) for g in gens}
    total = Fraction(0)
    for c, mon in zip(poly.coefficients(), poly.monomials()):
        if mon.degree() != 2:
            continue
        exps = mon.exponents()[0]
        factors = []
        for g, e in zip(gens, exps):
            factors += [restr[str(g)]] * e
        total += to_fraction(c) * surf.product(factors[0], factors[1])
    return total


def surface_records(model, flux_classes, pairs=None):
    """flux_classes: dict name -> degree-two ring element (e.g. G, c2)."""
    C = model.C
    out = {}
    if pairs is None:
        pairs = [(e, f) for e in ("e0", "e1") for f in ("f0", "f1", "f2")]
    for ei, fj in pairs:
        tau = base_tau(model) + (ei, fj)
        if not C.is_face(tau):
            out[f"{ei},{fj}"] = {"cone": False}
            continue
        cls = surface_class(model, ei, fj)
        rec = {"cone": True, "needed_d": needed_coefficients(model, ei, fj)}
        rec["needs_d8"] = 8 in rec["needed_d"]
        surf = OrbitSurface(C.rays, C.cones, tau)
        rec["star_cycle"] = surf.order
        rec["self_intersections_in_surface"] = {k: str(v) for k, v in surf.selfint.items()}
        for name, f in flux_classes.items():
            a = C.integrate(f * cls)
            b = restrict_poly_deg2(C.reduce(f), surf, C)
            rec[name + "_groebner"] = str(a)
            rec[name + "_toric_restriction"] = str(b)
            assert a == b, (ei, fj, name, a, b)
        # normal-bundle route for c2 and the self-intersection S.S in Y
        u = {r: surf.restriction(r) for r in C.rays}
        cS1 = {}
        for r in surf.order:
            cS1 = add(cS1, {r: Fraction(1)})
        # c(TS) = prod (1 + u_r) over the surface divisors
        c2S = sum((surf.pairing(r1, r2) for i, r1 in enumerate(surf.order)
                   for r2 in surf.order[i + 1:]), Fraction(0))
        # N_{S/X} = O(E_i) + O(F_j) + trivial ; N_{Y/X} = O(Q2) + [O(Q3)] + O(P)
        nsx = [u[ei], u[fj]]
        nyx = []
        for q in model.normal:
            vec = {}
            for g, coeff in zip(q.monomials(), q.coefficients()):
                vec = add(vec, scale(u[str(g)], to_fraction(coeff)))
            nyx.append(vec)
        # total Chern class of N_{S/Y} = (1+a)(1+b) / prod(1+n): degree 1 and 2 parts
        c1N = add(add(nsx[0], nsx[1]), scale(sum_vec(nyx), -1))
        # degree 2: e2(nsx) - (sum nsx)(sum nyx) + h2(nyx) where h2 = complete symmetric
        e2 = surf.product(nsx[0], nsx[1])
        s_nyx = sum_vec(nyx)
        h2 = sum(surf.product(nyx[i], nyx[j]) for i in range(len(nyx)) for j in range(i, len(nyx)))
        c2N = e2 - surf.product(add(nsx[0], nsx[1]), s_nyx) + h2
        c2_normal = c2S + surf.product(cS1, c1N) + c2N
        rec["c2_normal_bundle"] = str(c2_normal)
        rec["S_dot_S_in_Y"] = str(c2N)
        rec["c1_TS_plus_c1_N_is_zero"] = all(v == 0 for v in add(cS1, c1N).values())
        rec["euler_S"] = str(c2S)
        rec["wu_parity_ok"] = (c2N - c2_normal) % 2 == 0
        out[f"{ei},{fj}"] = rec
    return out


def sum_vec(vs):
    out = {}
    for v in vs:
        out = add(out, v)
    return out
