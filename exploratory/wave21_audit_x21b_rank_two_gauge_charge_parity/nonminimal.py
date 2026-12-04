"""Non-minimal (4,6,12) screen from the Weierstrass model of the F5 hypersurface.

f and g are Lin-Weigand (sec-map1)-(sec-map2), quoted from Borchmann et al. 1307.2902.
Each combined model replaces a coefficient g by g'' w2^o2 w3^o3 with the base orders of
charges.base_orders. The screen computes the multiplicity (lowest total degree) of f, g and
Delta at codimension-two and codimension-three loci of the form
  {w2 = w3 = 0},  {w2 = w3 = x = 0},  {w_i = x = y = 0}
for residual coefficients x, y, with every other residual coefficient a generic symbol.
"""
from itertools import combinations

import sympy as sp

from charges import base_orders
from lw_data import COEFFS, MODELS

b0, b1, b2, c1, c2, d0, d1, d2 = SYM = sp.symbols("b0 b1 b2 c1 c2 d0 d1 d2")
w2, w3, t = sp.symbols("w2 w3 t")


def weierstrass():
    Td = b1**2 + 8*b0*b2 - 4*c1*d0 - 4*c2*d1
    X = b0*b2**2 - b2*c1*d0 + c1**2*d2
    Tc = -sp.Rational(4) / c1 * X
    Te_num = (2*c1*(b0*(b1*c1*d1 - b1**2*b2 + 2*b2*c1*d0 + 2*b2*c2*d1 - 2*c1**2*d2))
              + 2*c1*(-2*b0**2*b2**2 + c2*(b1*b2*d0 + b1*c1*d2 - 2*b2*c2*d2 - 2*c1*d0*d1)))
    Te = Te_num / X
    Tk = c1**2 * (b0*b1*b2 - b0*c1*d1 - b2*c2*d0 + c1*c2*d2)**2 / X**2
    f = sp.cancel(-Td**2/3 + Tc*Te)
    g = sp.cancel(-f*(Td/3) - (Td/3)**3 + Tc**2*Tk)
    f, g = sp.expand(f), sp.expand(g)
    # Polynomiality: no coefficient symbol survives in a denominator.
    assert not (sp.denom(sp.together(f)).free_symbols or sp.denom(sp.together(g)).free_symbols)
    sp.Poly(f, *SYM), sp.Poly(g, *SYM)
    return f, g


def low_order(expr, var=t, cap=None):
    """Lowest power of var in a polynomial expression (cap: stop expanding above it)."""
    p = sp.Poly(sp.expand(expr), var)
    return min(m[0] for m in p.monoms()) if not p.is_zero else sp.oo


def truncated_disc_order(fp, gp, cap=13):
    """Order in t of 4 f^3 + 27 g^2 using truncated series (exact below cap)."""
    def trunc(p):
        return {k: v for k, v in p.items() if k < cap}

    def mul(a, b):
        out = {}
        for i, x in a.items():
            for j, y in b.items():
                if i + j < cap:
                    out[i + j] = out.get(i + j, 0) + x * y
        return out

    def coeffs(expr):
        p = sp.Poly(sp.expand(expr), t)
        out = {}
        for (k,), c in zip(p.monoms(), p.coeffs()):
            if k < cap:
                out[k] = out.get(k, 0) + c
        return out

    F, G = coeffs(fp), coeffs(gp)
    F3 = mul(mul(F, F), F)
    G2 = mul(G, G)
    for k in range(cap):
        v = sp.expand(4 * F3.get(k, 0) + 27 * G2.get(k, 0))
        if v != 0:
            return k
    return cap  # >= cap


def model_fg(model, f, g):
    o = base_orders(model)
    sub = {s: s * w2**o[str(s)][0] * w3**o[str(s)][1] for s in SYM}
    return sp.expand(f.subs(sub, simultaneous=True)), sp.expand(g.subs(sub, simultaneous=True))


def orders_at(fm, gm, scaled):
    sub = {v: t * v for v in scaled}
    fp, gp = sp.expand(fm.subs(sub, simultaneous=True)), sp.expand(gm.subs(sub, simultaneous=True))
    return (low_order(fp), low_order(gp), truncated_disc_order(fp, gp))


def screen():
    f, g = weierstrass()
    out = {}
    for model in MODELS:
        fm, gm = model_fg(model, f, g)
        rows = {"W2.W3": orders_at(fm, gm, (w2, w3))}
        for x in SYM:
            rows[f"W2.W3.{x}"] = orders_at(fm, gm, (w2, w3, x))
        for wi, wn in ((w2, "W2"), (w3, "W3")):
            for x, y in combinations(SYM, 2):
                rows[f"{wn}.{x}.{y}"] = orders_at(fm, gm, (wi, x, y))
        nonmin = sorted(k for k, (a, b, c) in rows.items() if a >= 4 and b >= 6 and c >= 12)
        out[model] = {"W2.W3": rows["W2.W3"], "nonminimal": nonmin,
                      "codim3_W2W3": {k: v for k, v in rows.items() if k.startswith("W2.W3.")}}
    return out


if __name__ == "__main__":
    r = screen()
    for m, v in r.items():
        print(m, "W2.W3", v["W2.W3"], "nonminimal:", v["nonminimal"])
        print("   ", {k: v2 for k, v2 in v["codim3_W2W3"].items()})
