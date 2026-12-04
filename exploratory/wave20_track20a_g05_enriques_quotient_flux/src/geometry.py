"""Task 1 geometry: fixed points, freeness on S, the base points of the skew
system, Tate orders there, Lefschetz/h^{1,1} invariants, matter-curve classes,
and the polynomial systems handed to Singular for the two-prime smoothness
certificates (smooth_singular.py).  Exact arithmetic throughout.
"""
import sympy as sp

from common import write_json
import model as M

t, mu, lam = sp.symbols("t mu lam")


def tate_invariants(z, a5, a4, a3, a2, a0):
    A1, A2, A3, A4, A6 = -a5, a4 * z, -a3 * z**2, a2 * z**3, a0 * z**5
    b2 = A1**2 + 4 * A2
    b4 = A1 * A3 + 2 * A4
    b6 = A3**2 + 4 * A6
    b8 = A1**2 * A6 + 4 * A2 * A6 - A1 * A3 * A4 + A2 * A3**2 - A4**2
    c4 = b2**2 - 24 * b4
    c6 = -b2**3 + 36 * b2 * b4 - 216 * b6
    D = -b2**2 * b8 - 8 * b4**3 - 27 * b6**2 + 9 * b2 * b4 * b6
    return c4, c6, D


def _trunc_order(expr_in_lam, cap):
    """Lowest power of lam with nonzero coefficient, scanning up to cap."""
    p = sp.Poly(sp.expand(expr_in_lam), lam)
    degs = [m[0] for m, c in zip(p.monoms(), p.coeffs()) if c != 0]
    low = min(degs) if degs else None
    return low if (low is not None and low <= cap) else ("> %d" % cap if low is None or low > cap else low)


def fixed_points(mem):
    R = mem["R"]
    z = mem["z"]
    out = {}
    out["R(1,0,0)"] = str(R.subs({M.n: 1, M.m1: 0, M.m2: 0}))
    out["R(0,0,1)"] = str(R.subs({M.n: 0, M.m1: 0, M.m2: 1}))
    r0 = sp.Poly(R.subs({M.n: 0, M.m1: 1, M.m2: mu}), mu)
    out["R0_degree"] = r0.degree()
    out["disc_R0"] = str(sp.discriminant(r0))
    res = {}
    disc_ok = []
    for eps in (1, -1):
        zf = sp.Poly(sp.expand(z.subs({M.u0: 1, M.v0: eps, M.n: 0, M.m1: 1, M.m2: mu})), mu)
        res["z_eps%+d" % eps] = str(sp.resultant(zf.as_expr(), r0.as_expr(), mu))
        c4, c6, D = tate_invariants(*(mem[k].subs({M.u0: 1, M.v0: eps, M.n: 0, M.m1: 1, M.m2: mu})
                                       for k in ("z", "a5", "a4", "a3", "a2", "a0")))
        res["Delta_eps%+d" % eps] = str(sp.resultant(sp.expand(D), r0.as_expr(), mu))
        # invariant sections vanish at fixed points
        disc_ok.append(all(sp.expand(f.subs({M.u0: 1, M.v0: eps, M.n: 0})) == 0
                           for f in M.inv_basis()))
    out["resultants"] = res
    out["inv_sections_vanish_at_fixed_points"] = all(disc_ok)
    out["n_fixed_points_B3"] = 2 * r0.degree()
    out["free_on_S"] = all(sp.Integer(v) != 0 for k, v in res.items() if k.startswith("z_"))
    out["fixed_fibres_smooth"] = all(sp.Integer(v) != 0 for k, v in res.items() if k.startswith("Delta"))
    # differential: P1 part t -> 1/t at t = +-1 has derivative -1; B2 part in chart
    # m1 = 1 is (n, m2, s) -> (-n, m2, -s) and the tangent plane is {dm2 = 0}
    # because R is even in n (R_n = 0 at n = 0) and R_{m2} != 0 at a simple root.
    Rn = sp.diff(R, M.n).subs(M.n, 0)
    out["R_n_vanishes_on_n0"] = sp.expand(Rn) == 0
    out["simple_roots"] = sp.Integer(out["disc_R0"]) != 0
    out["d_beta3_is_minus_identity"] = out["R_n_vanishes_on_n0"] and out["simple_roots"]
    return out


def base_points(mem, cap_f=4, cap_g=6, cap_D=12):
    """Common zeros of the 5-dim skew system: u0^2 = v0^2, m1 = m2 = 0,
    s^2 = R(1,0,0).  All a_j and z vanish there; compute the vanishing
    orders of (a5, ..., z) and of c4 ~ f, c6 ~ g, Delta at each point."""
    R = mem["R"]
    out = {"R(1,0,0)": str(R.subs({M.n: 1, M.m1: 0, M.m2: 0}))}
    pts = {}
    for eps in (1, -1):
        sub = {M.u0: 1, M.v0: eps + lam * t, M.n: 1, M.m1: lam * M.m1, M.m2: lam * M.m2}
        loc = {k: sp.expand(mem[k].xreplace(sub)) for k in ("z", "a5", "a4", "a3", "a2", "a0")}
        orders = {k: _trunc_order(v, 3) for k, v in loc.items()}
        allskew0 = all(sp.expand(f.xreplace({M.u0: 1, M.v0: eps, M.m1: 0, M.m2: 0})) == 0
                       for f in M.skew_basis())
        # Every coefficient has order >= 1, so the Tate coefficient A_k has order
        # >= k and c4, c6, Delta (weights 4, 6, 12) have orders >= 4, 6, 12.  Their
        # lam^4, lam^6, lam^12 coefficients only involve the linear parts, so the
        # orders are exactly 4, 6, 12 iff the leading forms below are nonzero.
        lin = {k: sp.Poly(v, lam).coeff_monomial(lam) for k, v in loc.items()}
        c4, c6, D = tate_invariants(*(lin[k] for k in ("z", "a5", "a4", "a3", "a2", "a0")))
        def low(e, weight):
            e = sp.expand(e)
            if e == 0:
                return "> %d" % weight
            p = sp.Poly(e, t, M.m1, M.m2)
            assert p.is_homogeneous and p.total_degree() == weight
            return weight
        pts["eps%+d" % eps] = {"coefficient_orders": orders, "all_skew_vanish": allskew0,
                               "ord_f": low(c4, cap_f), "ord_g": low(c6, cap_g),
                               "ord_Delta": low(D, cap_D)}
    out["points"] = pts
    out["n_points_on_cover"] = 4  # two values of s = +-sqrt(R(1,0,0)) for each eps
    out["n_points_on_quotient"] = 2  # beta3 swaps s -> -s at fixed u0 = eps v0
    out["non_minimal"] = all(p["ord_f"] == 4 and p["ord_g"] == 6 and p["ord_Delta"] == 12
                             for p in pts.values())
    return out


def higgs_node_check(mem):
    """Higgs curve h = a4 a3 + a5 (a3 + a0) on S: order of h at the base points
    and the Hessian of h restricted to S (node test)."""
    out = {}
    h = sp.expand(mem["a4"] * mem["a3"] + mem["a5"] * (mem["a3"] + mem["a0"]))
    for eps in (1, -1):
        sub = {M.u0: 1, M.v0: eps + lam * t, M.n: 1, M.m1: lam * M.m1, M.m2: lam * M.m2}
        hz = sp.expand(h.xreplace(sub))
        zz = sp.expand(mem["z"].xreplace(sub))
        ordh = _trunc_order(hz, 2)
        # restrict quadratic part of h to the tangent plane of S (linear part of z)
        q2 = sp.Poly(hz, lam).coeff_monomial(lam**2)
        l1 = sp.Poly(zz, lam).coeff_monomial(lam)
        # eliminate one variable using l1 = 0
        var = t if sp.diff(l1, t) != 0 else M.m1
        sol = sp.solve(sp.Eq(l1, 0), var)[0]
        q2S = sp.expand(q2.subs(var, sol))
        others = [v for v in (t, M.m1, M.m2) if v != var]
        a = sp.Poly(q2S, *others)
        A = a.coeff_monomial(others[0]**2)
        B = a.coeff_monomial(others[0] * others[1])
        C = a.coeff_monomial(others[1]**2)
        disc = sp.expand(B**2 - 4 * A * C)
        out["eps%+d" % eps] = {"ord_h": ordh, "tangent_quadratic_discriminant": str(disc),
                               "ordinary_node": ordh == 2 and disc != 0}
    return out


def numerics_b3():
    """Intersection numbers of B3 = P1 x dP2 from the factors."""
    # h = point class of P1 (h^2 = 0), k = -K_dP2 (k^2 = 2), e = c2(dP2) = 10 pts
    c1_cubed = 3 * 2 * 2          # (2h + k)^3 = 3 (2h) k^2
    c1c2 = 2 * 10 + 2 * 2         # (2h + k)(2h k + e) = 2 h e + 2 h k^2
    h0_L = 3 * 3
    return {"c1^3": c1_cubed, "c1c2": c1c2, "chi(O_B3)": c1c2 // 24, "h0(-K)": h0_L,
            "h11(B3)": 1 + 8}


def lefschetz_and_h11():
    n_fix_B2 = 4
    tr_H2_dP2 = n_fix_B2 - 2          # L = 1 + tr + 1 for isolated fixed points of index +1
    inv_H2_dP2 = (8 + tr_H2_dP2) // 2
    inv_H2_B3 = 1 + inv_H2_dP2
    L_beta3 = 1 + (1 + tr_H2_dP2) + (1 + tr_H2_dP2) + 1
    # holomorphic Lefschetz on L = -K: dim inv - dim skew = sum_P tr/det(1 - d sigma)
    hol = sp.Rational(-1, 8) * 8
    cover_h11 = 9 + 1 + 4 + 1     # base + zero section + Cartan + Mordell-Weil (tau)
    quot_h11 = inv_H2_B3 + 1 + 2  # base invariants + (zeta + tau) + invariant fibral
    return {"tr_beta2_H2_dP2": tr_H2_dP2, "inv_H2_dP2": inv_H2_dP2, "inv_H2_B3": inv_H2_B3,
            "L(beta3)": L_beta3, "n_fixed_B3": 8, "lefschetz_matches": L_beta3 == 8,
            "holomorphic_lefschetz_inv_minus_skew": int(hol), "inv_minus_skew_from_bases": 4 - 5,
            "h11_cover": cover_h11, "h11_quotient": quot_h11,
            "gauge_rank_quotient": quot_h11 - inv_H2_B3 - 1}


def matter_curves():
    c1_cubed = 12
    out = {}
    for name, mult in (("10 {a5=z=0}", 1), ("5bar(41) {a420=z=0}", 1), ("Higgs 5bar(44) {h=z=0}", 2)):
        C2 = mult * mult * c1_cubed     # (mult L|_S)^2 = mult^2 L^2 . S = mult^2 L^3
        out[name] = {"class": "%d L|_S" % mult, "self_intersection_on_K3": C2,
                     "arithmetic_genus": 1 + C2 // 2}
    out["Higgs geometric genus (4 nodes, cover)"] = out["Higgs 5bar(44) {h=z=0}"]["arithmetic_genus"] - 4
    out["Higgs arithmetic genus on quotient"] = (out["Higgs 5bar(44) {h=z=0}"]["arithmetic_genus"] - 1) // 2 + 1
    out["Higgs geometric genus on quotient (2 nodes)"] = out["Higgs arithmetic genus on quotient"] - 2
    return out


# --------------------------------------------------------------- Singular I/O
def chart_systems(mem):
    """Affine charts of B3: P1 chart u0=1 (v0 = T) or v0=1 (u0 = T); P(1,1,1,2)
    charts n=1, m1=1, m2=1.  Returns polynomial systems (as strings) for:
    R smooth, B3 smooth, S smooth, 10-curve smooth, 41-curve smooth, and the
    Higgs-curve singular locus supported on the base points."""
    T = sp.Symbol("T")
    R = mem["R"]
    Q = M.s**2 - R
    z = mem["z"]
    a420 = sp.expand(mem["a4"] + mem["a2"] + mem["a0"])
    h = sp.expand(mem["a4"] * mem["a3"] + mem["a5"] * (mem["a3"] + mem["a0"]))
    systems = []
    # plane quartic R
    for ch in ("n", "m1", "m2"):
        sub = {getattr(M, ch): 1}
        vs = [v for v in (M.n, M.m1, M.m2) if v != getattr(M, ch)]
        Rc = sp.expand(R.subs(sub))
        systems.append({"name": "R_smooth_%s" % ch, "vars": [str(v) for v in vs],
                        "polys": [str(Rc)] + [str(sp.diff(Rc, v)) for v in vs], "test": "unit"})
    for pch in ("u0", "v0"):
        psub = {M.u0: 1, M.v0: T} if pch == "u0" else {M.u0: T, M.v0: 1}
        for ch in ("n", "m1", "m2"):
            sub = dict(psub)
            sub[getattr(M, ch)] = 1
            vs = [T] + [v for v in (M.n, M.m1, M.m2) if v != getattr(M, ch)] + [M.s]
            loc = lambda e: sp.expand(e.xreplace(sub))
            Qc, zc, a5c, a420c, hc = loc(Q), loc(z), loc(mem["a5"]), loc(a420), loc(h)
            def minors(eqs):
                J = sp.Matrix([[sp.diff(e, v) for v in vs] for e in eqs])
                k = len(eqs)
                from itertools import combinations
                return [sp.expand(J.extract(list(range(k)), list(cols)).det())
                        for cols in combinations(range(len(vs)), k)]
            tag = "%s_%s" % (pch, ch)
            systems.append({"name": "B3_smooth_" + tag, "vars": [str(v) for v in vs],
                            "polys": [str(e) for e in [Qc] + minors([Qc])], "test": "unit"})
            systems.append({"name": "S_smooth_" + tag, "vars": [str(v) for v in vs],
                            "polys": [str(e) for e in [Qc, zc] + minors([Qc, zc])], "test": "unit"})
            systems.append({"name": "C10_smooth_" + tag, "vars": [str(v) for v in vs],
                            "polys": [str(e) for e in [Qc, zc, a5c] + minors([Qc, zc, a5c])],
                            "test": "unit"})
            systems.append({"name": "C41_smooth_" + tag, "vars": [str(v) for v in vs],
                            "polys": [str(e) for e in [Qc, zc, a420c] + minors([Qc, zc, a420c])],
                            "test": "unit"})
            # Higgs curve singular locus: must be nonempty and contained in the
            # base locus {m1 = m2 = 0 (or n = 0 never), u0^2 = v0^2}
            bl = [loc(f) for f in M.skew_basis()]
            systems.append({"name": "Higgs_singular_" + tag, "vars": [str(v) for v in vs],
                            "polys": [str(e) for e in [Qc, zc, hc] + minors([Qc, zc, hc])],
                            "test": "support_in", "support": [str(e) for e in bl]})
            # base locus of the skew system: the 4 points
            systems.append({"name": "skew_base_locus_" + tag, "vars": [str(v) for v in vs],
                            "polys": [str(e) for e in [Qc] + bl], "test": "count"})
    return systems


def main():
    res = {"B3_numbers": numerics_b3(), "lefschetz_h11": lefschetz_and_h11(),
           "matter_curves": matter_curves(), "members": {}}
    for name in M.MEMBERS:
        mem = M.member(name)
        res["members"][name] = {
            "R": str(mem["R"]), "z": str(mem["z"]), "a5": str(mem["a5"]),
            "a4": str(mem["a4"]), "a3": str(mem["a3"]), "a2": str(mem["a2"]),
            "a0": str(mem["a0"]),
            "fixed_points": fixed_points(mem), "base_points": base_points(mem),
            "higgs_nodes": higgs_node_check(mem)}
    write_json("t1_geometry.json", res)
    systems = {name: chart_systems(M.member(name)) for name in M.MEMBERS}
    write_json("singular_systems.json", systems)
    return res


if __name__ == "__main__":
    import json
    r = main()
    print(json.dumps(r, indent=1, sort_keys=True)[:6000])
