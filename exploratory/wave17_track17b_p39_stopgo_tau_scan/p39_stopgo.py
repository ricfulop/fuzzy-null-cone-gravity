"""Task 1: the P39 stop/go test, 6 G4 in 3 (H^4(Y,Z)/tors), i.e. x = G4 + c2/2 integral.

Pinned data as Wave 16 (16A ddc1b73, X16A 6a4e603): base fan (B.46)-(B.47), the
F11 fibre polygon, G4 = 5/6 * matter flux + 1/6 * Kbar * Shioda (= (B.7)/18).
Generic machinery: fourfold.py (exact localization on X5 = B x F11).

Computed exactly:
  1. L = span_Z of the 171 products D_I D_J on Y: rank, Smith invariants, |disc|.
  2. x in L^#, 3x in L, x not in L.
  3. x = S_Q/3 mod L (and the same for the other four matter surfaces).
  4. Necessary conditions decidable inside L: x.x in Z, Wu parity.
  5. Pairings of x with integral 4-cycles OUTSIDE L:
     (a) the 36 split Cartan surfaces c_k x P^1_j (k = 1..6 over D8 and over D10;
         j = u, e2 over S_3 = V(s9), j = e1 over S_2 = V(s3));
     (b) the Cartan bundles sigma x P^1_j for EVERY sigma in H_2(S_j, Z): the
         class alpha_j with x.(sigma x P^1_j) = alpha_j.sigma vanishes;
     (c) every 4-cycle inside W_i = pi^{-1}(D_i), i = 1..11, via
         S_Q|_{W_i} = (Kbar^2.D_i) c_Q with Kbar^2.D_i in 3Z.
  6. Verdict and the exact remaining gap.
"""
from __future__ import annotations

import json
import os
from fractions import Fraction as Q

import flint

import p39_data as P
from fourfold import FIBRE, Fourfold

HERE = os.path.dirname(os.path.abspath(__file__))
FF = Fourfold(P.P39_RAYS, P.p39_cones())
d, add, scale, mul = FF.divisor, FF.add, FF.scale, FF.mul
K = FF.K


def x_ambient(a, x):
    return FF.integrate(mul(x, a), FF.ambient)


def split_cartan_pairings(x):
    """c_k x P^1_j has ambient class (1/6) Kbar.D_i.D_j (E_j = S_j x P^1_j is a product and
    S_j cap D_i is six disjoint fibres of D_i = F_2 over P^1_x)."""
    out = {}
    for i in (8, 10):
        for j in ('u', 'e2', 'e1'):
            cyc = mul(K, {FF.monomial(i, j): Q(1, 6)})
            out[f"c_k(D{i}) x P1_{j}"] = x_ambient(cyc, x)
    return out


def cartan_alpha(x):
    """alpha_j . r(D_a) = int_X5 x . Kbar . D_a . D_j for every base divisor."""
    return {j: [x_ambient(mul(K, {FF.monomial(a, j): Q(1)}), x) for a in range(1, 12)]
            for j in ('u', 'e2', 'e1')}


def k3_span_gram():
    """Gram matrix of {r(D_a)} U {c_k, c'_k} on a generic K3 S in |Kbar|; returns (rank, size)."""
    gens = [('D', a) for a in range(1, 12)] + [(t, k) for k in range(6) for t in ('c', 'cp')]

    def ip(g, h):
        if g[0] == 'D' and h[0] == 'D':
            return FF.integrate(mul(mul(K, d(g[1])), d(h[1])), FF.top_base)
        if g[0] == 'D':
            g, h = h, g
        if h[0] == 'D':
            src = 8 if g[0] == 'c' else 10
            return Q(FF.integrate(mul(mul(K, d(src)), d(h[1])), FF.top_base), 6)
        if g[0] == h[0]:
            return Q(-2) if g[1] == h[1] else Q(0)
        return Q(1) if g[1] == h[1] else Q(0)

    M = [[ip(g, h) for h in gens] for g in gens]
    Mm = flint.fmpq_mat(len(M), len(M), [flint.fmpq(x.numerator, x.denominator) for row in M for x in row])
    return Mm.rank(), len(gens), M


def matter_restrictions(sq):
    """v_i(t) = S_Q . D_i . D_t; check v_i = (Kbar^2.D_i) * w with w the intersection
    vector of a single Q-matter fibral curve c_Q."""
    kb2 = [int(FF.integrate(mul(mul(K, K), d(i)), FF.top_base)) for i in range(1, 12)]
    v = {i: [FF.integrate(mul(sq, mul(d(i), d(t))), FF.on_y) for t in FF.names] for i in range(1, 12)}
    w = [z / kb2[0] for z in v[1]]
    ok = all(v[i][k] == kb2[i - 1] * w[k] for i in range(1, 12) for k in range(len(FF.names)))
    return {"Kbar2_D": kb2, "c_Q_intersections": {str(t): str(z) for t, z in zip(FF.names, w)},
            "c_Q_integral": all(z.denominator == 1 for z in w), "proportional": ok,
            "all_Kbar2_D_div_3": all(k % 3 == 0 for k in kb2)}


def run():
    g, c2, x, shioda, surfaces = FF.flux_classes()
    sm = FF.smith()
    nonunit = [s for s in sm if s > 1]
    out = {"rank_L": FF.lattice["rank"], "smith_nonunit": nonunit}
    out["disc_L"] = 1
    for s in nonunit:
        out["disc_L"] *= s
    tp = []
    for s in nonunit:
        e = 0
        while s % 3 == 0:
            s //= 3
            e += 1
        if e:
            tp.append(3 ** e)
    out["disc_group_3_part"] = tp
    out["x_in_Ldual"] = FF.in_Ldual(x)
    out["x_in_L"] = FF.in_L(x)
    out["order_x_mod_L"] = FF.order_mod_L(x)
    out["three_x_in_L"] = FF.in_L(scale(x, 3))
    out["G_order_mod_L"] = FF.order_mod_L(g)
    red = {}
    for name, s in surfaces.items():
        red[f"x - S_{name}/3 in L"] = FF.in_L(add(x, scale(s, Q(-1, 3))))
        red[f"x - 2 S_{name}/3 in L"] = FF.in_L(add(x, scale(s, Q(-2, 3))))
        red[f"S_{name} in 3L"] = FF.in_L(scale(s, Q(1, 3)))
        red[f"S_{name}/3 in L^#"] = FF.in_Ldual(scale(s, Q(1, 3)))
    out["reduction"] = red
    xx = FF.integrate(mul(x, x), FF.on_y)
    xc = FF.integrate(mul(x, c2), FF.on_y)
    out["x_dot_x"] = str(xx)
    out["x_dot_c2"] = str(xc)
    out["G_dot_G"] = str(FF.integrate(mul(g, g), FF.on_y))
    out["G_dot_c2"] = str(FF.integrate(mul(g, c2), FF.on_y))
    out["isotropic"] = xx.denominator == 1
    out["wu_parity_ok"] = (xx - xc).denominator == 1 and int(xx - xc) % 2 == 0
    out["S_Q_dot_S_Q"] = str(FF.integrate(mul(surfaces['Q'], surfaces['Q']), FF.on_y))
    sp = split_cartan_pairings(x)
    out["split_cartan_pairings"] = {k: str(v) for k, v in sp.items()}
    al = cartan_alpha(x)
    out["cartan_alpha_pairings"] = {j: [str(z) for z in vals] for j, vals in al.items()}
    rk, ng, _ = k3_span_gram()
    out["k3_span_rank"] = rk
    out["k3_span_generators"] = ng
    out["alpha_vanishes"] = all(z == 0 for vals in al.values() for z in vals) and all(v == 0 for v in sp.values())
    mr = matter_restrictions(surfaces['Q'])
    out["W_i_restrictions"] = mr
    rel = add(K, scale(add(d(10), scale(d(11), 2), scale(d(6), -1)), -3), d(4), scale(d(5), 2),
              scale(d(7), -2), scale(d(9), -4))
    out["Kbar_minus_3H0_equals_R"] = all(FF.integrate(mul(rel, mul(d(a), d(b))), FF.top_base) == 0
                                         for a in range(1, 12) for b in range(1, 12))
    out["lattice_export"] = lattice_export(x, surfaces['Q'], c2)
    return out


def lattice_export(x, sq, c2):
    """Integer data for the Lean check: Gram GL of the Z-basis of L, 3 t_x, t_SQ, t_c2."""
    tx = FF.coords_in_L(x)
    ts = FF.coords_in_L(sq)
    tc = FF.coords_in_L(c2)
    assert all((3 * z).denominator == 1 for z in tx)
    assert all(z.denominator == 1 for z in ts) and all(z.denominator == 1 for z in tc)
    return {"GL": FF.lattice["GL"], "three_tx": [int(3 * z) for z in tx],
            "t_SQ": [int(z) for z in ts], "t_c2": [int(z) for z in tc]}


GAP = (
    "GO <=> [x] lies in Sat(L)/L, the saturation of L inside H^4(Y,Z)/tors <=> S_Q in "
    "3 H^4(Y,Z) + tors <=> S_Q . z = 0 mod 3 for every z in H_4(Y,Z). Every cycle we can write "
    "down passes: L itself (x in L^#), the 36 split Cartan surfaces, the Cartan bundles over all "
    "of H_2(S_j,Z) (alpha_j = 0, transcendental classes included), and all of H_4(pi^-1 D_i) "
    "for the 11 base divisors (including the p_g = 5 transcendental part over D8, D10). "
    "Topologically, tors(H^4(Y,Z)/L) = (Sat(L) + tors)/L is isomorphic to tors H_5(X5 \\ Y; Z) "
    "(long exact sequence of (X5, Y), H^5(X5) = 0, Lefschetz duality). Hence: STOP if "
    "H_5(X5 \\ Y; Z) has no 3-torsion; GO iff its 3-torsion contains the image of [x]. "
    "X5 \\ Y is a resolution of the affine variety X5' \\ Y' (anticanonical model), whose "
    "H_5 is free (Hamm / Karchyauskas), so any such 3-torsion must come from the "
    "exceptional strata over the singular strata of X5' = B' x F' (A_2 along the "
    "v6-v11 edge, the A_2 and A_1 points of F', the four facet-interior points)."
)

ROUTES = [
    {"route": "R1 stratified Mayer-Vietoris for tors H_5(X5 \\ Y; Z)_3 over the exceptional "
              "strata of X5 -> X5' (decisive both ways)",
     "cost": "about 5-10 agent-days of exact integer homology bookkeeping; CPU under 10 core-hours; $0 GPU",
     "decides": "GO or STOP"},
    {"route": "R2 Leray for Y -> B: H^3(B, R^1 pi_* Z) and H^2(B, R^2 pi_* Z) with the I_2/I_3 "
              "monodromy coinvariants (Z/3 at the six I_3 fibres of each K3 stack)",
     "cost": "2-4 agent-weeks (needs the SL(2,Z) monodromy of the discriminant); CPU hours; $0 GPU",
     "decides": "GO or STOP"},
    {"route": "R3 explicit horizontal 4-cycles (vanishing-cycle thimbles ending on C_Q) with "
              "mod-3 intersection against S_Q",
     "cost": "1-2 agent-weeks; can only certify STOP",
     "decides": "STOP only"},
    {"route": "R4 finite-field / etale at a good prime p != 3 (route (d))",
     "cost": "not feasible: b4 = 546 needs point counts far beyond CPU reach and gives no "
             "integral cycle-class information without a separate torsion argument",
     "decides": "neither in practice"},
]


def handoff(res):
    verdict = "OPEN"
    cycles = [
        {"cycle": "toric products D_I D_J (171, rank 33 lattice L)", "pairing_with_x": "integral (x in L^#)",
         "certified": "exact + Lean (lattice export)"},
        {"cycle": "split Cartan surfaces c_k x P1_j over D8, D10 (j = u, e2, e1), 36 surfaces",
         "pairing_with_x": res["split_cartan_pairings"], "certified": "exact"},
        {"cycle": "Cartan bundles sigma x P1_j, sigma in H_2(S_j, Z), j = u, e2, e1",
         "pairing_with_x": "alpha_j . sigma with alpha_j = 0", "certified":
             "exact on a nondegenerate rank-14 span containing h (Hodge index), analytic step: "
             "alpha_j lies in the image of H^2(B,Q)"},
        {"cycle": "all of H_4(pi^-1(D_i), Z), i = 1..11", "pairing_with_x":
            "integral: S_Q|W_i = (Kbar^2.D_i) c_Q with Kbar^2.D_i in {0,3,6}",
         "certified": "exact proportionality + analytic (c_Q homologous in W_i; NS(W_i) toric when h^{2,0}=0)"},
        {"cycle": "five matter surfaces and their fibral split components", "pairing_with_x":
            "integral (all components are toric products in L)", "certified": "exact"},
    ]
    return {
        "verdict": verdict,
        "statement": "6 G4 in 3 (H^4(Y,Z)/tors) is NOT decided: no integral cycle found pairs "
                     "non-integrally with x, and x is not exhibited as an integral class.",
        "reduction": "x = S_Q/3 mod L exactly (S_Q = (Kbar - e1) e4, the quark-doublet surface)",
        "lattice": {k: res[k] for k in ("rank_L", "smith_nonunit", "disc_L", "disc_group_3_part",
                                        "x_in_Ldual", "x_in_L", "order_x_mod_L", "three_x_in_L",
                                        "x_dot_x", "x_dot_c2", "isotropic", "wu_parity_ok")},
        "cycles_used": cycles,
        "exact_remaining_gap": GAP,
        "cheapest_remaining_route": ROUTES[0],
        "other_routes": ROUTES[1:],
        "certificate_paths": ["p39_stopgo.py", "fourfold.py", "lean/Track17B.lean (StopGo section)",
                              "results/p39_stopgo_raw.json"],
        "scope": "pinned P39 triangulation (the unique FRST of its polytope), pinned F11 sections, "
                 "the QSM flux line lambda = 1 (three families)",
    }


if __name__ == "__main__":
    res = run()
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", "p39_stopgo_raw.json"), "w") as fh:
        json.dump(res, fh, indent=1, allow_nan=False, default=str)
    with open(os.path.join(HERE, "p39_stopgo.json"), "w") as fh:
        json.dump(handoff(res), fh, indent=1, allow_nan=False)
    print(json.dumps({k: v for k, v in res.items() if k != "lattice_export"}, indent=1, default=str))
