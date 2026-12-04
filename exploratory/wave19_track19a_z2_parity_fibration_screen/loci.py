"""Wave 19 Track 19A: classes of the codimension-two matter loci of a top over F2 and
their evaluation at a chosen coefficient-class point (own code, sympy elimination).

A toric split of node a sits at W . {d_m = 0}, class [d_m].  A Minkowski split
F_a = F' + F'' sits at W . {R = 0}, R the irreducible polynomial in the node
coefficients {d_m : m in F_a} cutting out the factorisation locus (elimination of
the factor coefficients).  Every monomial prod d_m^e_m of R has the same class
sum_m e_m [d_m] (the coefficient classes are affine in m and R is torus
semi-invariant), which is the class of the locus.
The node coefficients on W carry the other top's factor w'^ord'(m); every monomial of R
then has a power of w', and the minimal power over the monomials is a common factor whose
zero set is the collision curve W2 . W3 (bifundamental locus), not the matter curve.  The
matter curve is the residual: class = monomial class - (common power) W'.
At the F5-type canonical point (W2 = W3 = Kbar, S7 = 2 Kbar, S9 = 0) many [d_m]
are trivial: a locus whose residual class at the point is 0 is empty for generic
constant coefficients (the residual polynomial is then a nonzero constant).
"""
from fractions import Fraction as Fr
import sympy as sp

import matter
import tops


def factor_locus(F, Fp, Fpp):
    """Implicit equation of {sum_F c_m x^m = (sum_F' a x^f)(sum_F'' b x^g)}."""
    F = sorted(F)
    c = {m: sp.Symbol("c_%d_%d" % (m[0] + 5, m[1] + 5)) for m in F}
    a = {f: sp.Symbol("a%d" % i) for i, f in enumerate(sorted(Fp))}
    b = {g: sp.Symbol("b%d" % i) for i, g in enumerate(sorted(Fpp))}
    f0 = sorted(Fp)[0]
    eqs = []
    for m in F:
        s = sum(a[f] * b[g] for f in Fp for g in Fpp if (f[0] + g[0], f[1] + g[1]) == m)
        eqs.append(c[m] - s)
    eqs = [e.subs(a[f0], 1) for e in eqs]
    unknowns = [v for k, v in a.items() if k != f0] + list(b.values())
    G = sp.groebner(eqs, *unknowns, *[c[m] for m in F], order="lex")
    elim = [g for g in G.exprs if not (g.free_symbols & set(unknowns))]
    assert len(elim) == 1, elim
    R = sp.factor(elim[0])
    return R, c


def own_class(m, Q2, Q3, which):
    """Class of the node coefficient b_m / w^ord_own(m) relevant on W (the other top's
    vanishing order is part of the coefficient away from the collision)."""
    trivial = ((0, 0),)
    return tops.d_class(m, Q2, trivial) if which == "e" else tops.d_class(m, trivial, Q3)


def monomial_class(R, c, Q2, Q3, which):
    """Class (Kbar, S7, S9, W2, W3) of the monomials of R (asserted equal)."""
    poly = sp.Poly(sp.expand(R), *c.values())
    inv = {v: k for k, v in c.items()}
    classes = set()
    for mono in poly.monoms():
        tot = [Fr(0)] * 5
        for e, sym in zip(mono, c.values()):
            if e:
                dc = own_class(inv[sym], Q2, Q3, which)
                for k in range(5):
                    tot[k] += e * Fr(dc[k])
        classes.add(tuple(tot))
    assert len(classes) == 1, classes
    return classes.pop()


def other_order(m, Q2, Q3, which):
    """Vanishing order of b_m along the other top's divisor."""
    return tops.ord_q(Q3, m) if which == "e" else tops.ord_q(Q2, m)


def common_other_power(R, c, Q2, Q3, which):
    """Minimal power of the other top's w over the monomials of R (a common factor)."""
    poly = sp.Poly(sp.expand(R), *c.values())
    inv = {v: k for k, v in c.items()}
    return min(sum(e * other_order(inv[sym], Q2, Q3, which) for e, sym in zip(mono, c.values()))
               for mono in poly.monoms())


def residual(cls, power, which):
    """Remove `power` copies of the other top's divisor (W3 for which = 'e', W2 for 'f')."""
    k = 4 if which == "e" else 3
    out = list(cls)
    out[k] -= power
    return tuple(out)


def loci(Q2, Q3, which, lvals):
    Q = Q2 if which == "e" else Q3
    ms = matter.matter_of_top(Q, which, lvals)
    out = []
    for x in ms:
        if x["type"] == "toric":
            m = [mm for mm in tops.MS if tops.LABEL[mm] == x["locus_b_label"]][0]
            cls = tuple(Fr(v) for v in own_class(m, Q2, Q3, which))
            pw = other_order(m, Q2, Q3, which)
            out.append(dict(x, locus="d%d" % x["locus_b_label"], cls=cls, other_power=pw,
                            residual_cls=residual(cls, pw, which)))
        elif x["type"] == "minkowski" and x["codim"] == 1:
            pass
    # Minkowski loci: recompute the decompositions per node to get the polynomial
    fan, _ = tops.blowup_sequence(Q, which)
    seen = set()
    for x in ms:
        if x["type"] != "minkowski" or x["codim"] != 1:
            continue
        a = x["node"]
        F = matter.node_polygon(fan, a)
        Fp = frozenset(tuple(p) for p in x["polygon"])
        # partner: the other summand recorded next to it
        for y in ms:
            if y is x or y["type"] != "minkowski" or y["node"] != a or y.get("codim") != 1:
                continue
            Fpp = frozenset(tuple(p) for p in y["polygon"])
            shifts = [(mm[0] - (min(Fp)[0] + min(Fpp)[0]), mm[1] - (min(Fp)[1] + min(Fpp)[1])) for mm in [min(F)]]
            s = shifts[0]
            Fpp_t = frozenset((g[0] + s[0], g[1] + s[1]) for g in Fpp)
            if matter.minkowski(Fp, Fpp_t) != F:
                continue
            key = (a, frozenset((Fp, Fpp)))
            if key in seen:
                continue
            seen.add(key)
            R, c = factor_locus(F, Fp, Fpp_t)
            cls = monomial_class(R, c, Q2, Q3, which)
            pw = common_other_power(R, c, Q2, Q3, which)
            for comp in (x, y):
                out.append(dict(comp, locus=str(R), cls=cls, other_power=pw, residual_cls=residual(cls, pw, which)))
    return out


def evaluate(cls, point):
    """point: (Kbar, S7, S9, W2, W3) expressed as multiples of Kbar."""
    return sum(Fr(c) * Fr(p) for c, p in zip(cls, point))


CANONICAL_F5 = (1, 2, 0, 1, 1)   # Kbar, S7 = 2 Kbar, S9 = 0, W2 = W3 = Kbar (in units of Kbar)


if __name__ == "__main__":
    import f2_engine
    r = f2_engine.analyze(tops.Y31["Q2"], tops.Y31["Q3"])
    for which in ("e", "f"):
        for x in loci(tops.Y31["Q2"], tops.Y31["Q3"], which, r["l"]):
            print(which, x["node"], x["type"], str(x["charge"]), [str(w) for w in x["weights"]],
                  x["locus"], [str(c) for c in x["cls"]], "w' power", x["other_power"],
                  "residual at canonical F5 point:", evaluate(x["residual_cls"], CANONICAL_F5))
