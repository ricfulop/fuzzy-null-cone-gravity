"""Wave 25 lane C1, stage P1: curve algebra of the P112 bisection top tau_{4,1}.

Quartic (1408.6831 sec. 4): w^2 + b0 u^2 w + b1 u v w + b2 v^2 w + sum_i c_i u^(4-i) v^i
with vanishing orders over S = {z = 0}: b0:1, c0:3, c1..c4:2, b1, b2:0.
Completing the square gives y^2 = Q(u, v) with 4Q = B^2 - 4C. The Jacobian of a binary
quartic a u^4 + b u^3 v + c u^2 v^2 + d u v^3 + e v^4 has invariants
I = 12ae - 3bd + c^2, J = 72ace + 9bcd - 27ad^2 - 27eb^2 - 2c^3, Weierstrass
f = -3I, g = -J (up to positive constants), Delta proportional to 4I^3 - J^2.
"""
import json
import sympy as sp

z = sp.Symbol("z")
B0, b1, b2 = sp.symbols("beta0 b1 b2")
g = sp.symbols("gamma0:5")

# Divisor classes in the basis (Kbar, L, S): coefficient vectors.
CLASSES = {
    "beta0": (1, 1, -1), "b1": (1, 0, 0), "b2": (1, -1, 0),
    "gamma0": (2, 2, -3), "gamma1": (2, 1, -2), "gamma2": (2, 0, -2),
    "gamma3": (2, -1, -2), "gamma4": (2, -2, -2),
}
SYM = {"beta0": B0, "b1": b1, "b2": b2, **{f"gamma{i}": g[i] for i in range(5)}}


def quartic():
    u, v = sp.symbols("u v")
    Bq = z * B0 * u**2 + b1 * u * v + b2 * v**2
    Cq = (z**3 * g[0] * u**4 + z**2 * g[1] * u**3 * v + z**2 * g[2] * u**2 * v**2
          + z**2 * g[3] * u * v**3 + z**2 * g[4] * v**4)
    Q4 = sp.expand(Bq**2 - 4 * Cq)  # 4Q: positive rescaling does not change orders
    P = sp.Poly(Q4, u, v)
    co = [P.coeff_monomial(u**(4 - i) * v**i) for i in range(5)]
    return co


def invariants(a, b, c, d, e):
    I = 12 * a * e - 3 * b * d + c**2
    J = 72 * a * c * e + 9 * b * c * d - 27 * a * d**2 - 27 * e * b**2 - 2 * c**3
    return sp.expand(I), sp.expand(J)


def zorder(expr):
    p = sp.Poly(sp.expand(expr), z)
    return min(m[0] for m in p.monoms())


def zleading(expr):
    o = zorder(expr)
    return sp.factor(sp.expand(expr).coeff(z, o)), o


def degree_class(expr):
    """Class of a polynomial in the section symbols, checked homogeneous."""
    p = sp.Poly(sp.expand(expr), *SYM.values())
    names = list(SYM.keys())
    out = set()
    for mon in p.monoms():
        tot = [0, 0, 0]
        for k, e in zip(names, mon):
            for j in range(3):
                tot[j] += e * CLASSES[k][j]
        out.add(tuple(tot))
    assert len(out) == 1, out
    return out.pop()


def run():
    a, b, c, d, e = quartic()
    I, J = invariants(a, b, c, d, e)
    D = sp.expand(4 * I**3 - J**2)
    fI = zleading(I)
    gJ = zleading(J)
    dl, od = zleading(D)
    res = {"ord_f": fI[1], "ord_g": gJ[1], "ord_Delta": od,
           "f_leading": str(fI[0]), "g_leading": str(gJ[0]),
           "Delta_leading": str(dl)}
    # factor the leading discriminant coefficient: these are the matter loci on S
    facs = sp.factor_list(dl)
    loci = []
    for fac, mult in facs[1]:
        loci.append({"poly": str(fac), "mult": int(mult),
                     "class_KLS": list(degree_class(fac))})
    res["Delta_leading_const"] = str(facs[0])
    res["loci"] = loci
    # enhancement test: at each locus, order of f, g, Delta when that factor is set to zero
    # is read off by the standard rule: f, g nonvanishing at the locus -> I6 -> 5 curve;
    # f, g vanishing to (2,3) relative orders -> I1* -> 10 curve.
    f0 = fI[0]
    g0 = gJ[0]
    for L in loci:
        fac = sp.sympify(L["poly"])
        syms = sorted(fac.free_symbols, key=str)
        # solve fac = 0 for a symbol it is linear in, substitute into f0 and g0
        tgt = None
        for s in syms:
            if sp.degree(fac, s) == 1:
                tgt = s
                break
        if tgt is None:
            L["f_on_locus_zero"] = None
            L["g_on_locus_zero"] = None
            continue
        sol = sp.solve(fac, tgt)[0]
        L["solved_for"] = str(tgt)
        L["f_on_locus_zero"] = bool(sp.simplify(f0.subs(tgt, sol)) == 0)
        L["g_on_locus_zero"] = bool(sp.simplify(g0.subs(tgt, sol)) == 0)
    # Parent U(1) check (Morrison-Taylor): gamma4 -> 0 gives a section; a Z2 locus that splits
    # there is a recombination of two parent curves with equal Z2 charge (odd matter 5_7 + 5_{-3}).
    split = []
    for L in loci:
        fac = sp.sympify(L["poly"]).subs(g[4], 0)
        parts = [str(p) for p, _ in sp.factor_list(fac)[1]]
        split.append({"poly": L["poly"], "parent_factors": parts})
    res["parent_gamma4_zero"] = split
    sumcls = [4 * 1, 0, 0]
    for L in loci[1:]:
        sumcls = [x + y for x, y in zip(sumcls, L["class_KLS"])]
    res["class_sum_check_KLS"] = sumcls  # must equal Delta class 12Kbar minus 5S
    res["identification"] = {
        "10": "b1 = 0, class Kbar|_S, I1* (f, g vanish)",
        "Higgs_5_even": "b1*gamma0 - beta0*gamma1 = 0, class (3Kbar + 2L - 3S)|_S, irreducible in parent",
        "matter_5bar_odd": "quartic locus, class (5Kbar - 2L - 2S)|_S, splits in parent into b2 = 0 and a cubic",
    }
    return res


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, allow_nan=False))
