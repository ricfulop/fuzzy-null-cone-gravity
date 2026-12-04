"""Euler characteristic of the resolved G05 cover by Chern-class push-forward.

Ambient X0 = P(O + L^2 + L^3) over B3 with H = c1(O(1)); coordinates
w in O(1), x in O(1) L^2, y in O(1) L^3, so H (H + 2L)(H + 3L) = 0 and
c(TX0) = c(TB) (1 + H)(1 + H + 2L)(1 + H + 3L).  Y0 = 3H + 6L.

Blow-up along a complete intersection Z1..Zd with exceptional E:
  c(TX') = (1 + E) prod_i (1 + Z_i - E)/(1 + Z_i) . c(TX),
  [Y'] = [Y] - m E,
  f_* E^k = (-1)^(d-1) (Z1...Zd) h_{k-d}(Z)  (k >= 1),  f_* 1 = 1
(Esole-Jefferson-Kang 1703.00905, Thm 1.8, written with complete
homogeneous symmetric polynomials).  Projective bundle:
  pi_* H^k = h_{k-2}(0, -2L, -3L)  (k >= 2),  pi_* H^0 = pi_* H^1 = 0.

The model is the U(1)-restricted SU(5) Tate form obtained from G05 by the
shift x -> x + z^2 w, y -> y + z^3 w that moves tau to (x, y) = (0, 0).
A small exact truncated polynomial algebra (dict of exponent tuples to
Fractions) is used instead of sympy for speed.
"""
from fractions import Fraction as Fr
from itertools import combinations_with_replacement

from common import write_json

VARS = ["H", "L", "S", "c1", "c2", "c3", "E1", "E2", "E3", "E4", "E5", "E6"]
WT = [1, 1, 1, 1, 2, 3, 1, 1, 1, 1, 1, 1]
IDX = {v: i for i, v in enumerate(VARS)}
NV = len(VARS)
TOP = 5


def wdeg(e):
    return sum(a * b for a, b in zip(e, WT))


class P:
    __slots__ = ("t",)

    def __init__(self, t=None):
        self.t = {k: v for k, v in (t or {}).items() if v != 0}

    @staticmethod
    def const(c):
        return P({(0,) * NV: Fr(c)})

    @staticmethod
    def var(name, c=1):
        e = [0] * NV
        e[IDX[name]] = 1
        return P({tuple(e): Fr(c)})

    def __add__(self, o):
        o = o if isinstance(o, P) else P.const(o)
        t = dict(self.t)
        for k, v in o.t.items():
            t[k] = t.get(k, 0) + v
        return P(t)

    __radd__ = __add__

    def __neg__(self):
        return P({k: -v for k, v in self.t.items()})

    def __sub__(self, o):
        return self + (-(o if isinstance(o, P) else P.const(o)))

    def __rsub__(self, o):
        return P.const(o) - self

    def mul(self, o, top=TOP):
        o = o if isinstance(o, P) else P.const(o)
        t = {}
        for k1, v1 in self.t.items():
            d1 = wdeg(k1)
            for k2, v2 in o.t.items():
                if top is not None and d1 + wdeg(k2) > top:
                    continue
                k = tuple(a + b for a, b in zip(k1, k2))
                t[k] = t.get(k, 0) + v1 * v2
        return P(t)

    __mul__ = mul

    def __rmul__(self, c):
        return P({k: v * Fr(c) for k, v in self.t.items()})

    def part(self, d):
        return P({k: v for k, v in self.t.items() if wdeg(k) == d})

    def __pow__(self, n):
        r = P.const(1)
        for _ in range(n):
            r = r.mul(self)
        return r

    def by_power(self, name):
        i = IDX[name]
        out = {}
        for k, v in self.t.items():
            kk = list(k)
            p = kk[i]
            kk[i] = 0
            out.setdefault(p, {})
            out[p][tuple(kk)] = out[p].get(tuple(kk), 0) + v
        return {p: P(t) for p, t in out.items()}

    def __eq__(self, o):
        return isinstance(o, P) and self.t == o.t

    def __str__(self):
        terms = []
        for k in sorted(self.t, reverse=True):
            mon = "*".join("%s^%d" % (VARS[i], a) if a > 1 else VARS[i]
                           for i, a in enumerate(k) if a)
            terms.append("%s%s" % (self.t[k], ("*" + mon) if mon else ""))
        return " + ".join(terms) if terms else "0"


V = {name: P.var(name) for name in VARS}


def inv_one_plus(Z):
    out = P.const(0)
    term = P.const(1)
    for _ in range(TOP + 1):
        out = out + term
        term = term.mul(-Z)
    return out


def hcomplete(m, Zs):
    if m < 0:
        return P.const(0)
    out = P.const(0)
    for c in combinations_with_replacement(range(len(Zs)), m):
        term = P.const(1)
        for i in c:
            term = term.mul(Zs[i], top=None)
        out = out + term
    return out


def push_blowup(expr, Ename, Zs):
    d = len(Zs)
    prodZ = P.const(1)
    for Z in Zs:
        prodZ = prodZ.mul(Z, top=None)
    out = P.const(0)
    for k, coeff in expr.by_power(Ename).items():
        if k == 0:
            out = out + coeff
        else:
            out = out + ((-1) ** (d - 1)) * coeff.mul(prodZ.mul(hcomplete(k - d, Zs), top=None), top=None)
    return out


def push_bundle(expr):
    out = P.const(0)
    roots = [P.const(0), -2 * V["L"], -3 * V["L"]]
    for k, coeff in expr.by_power("H").items():
        if k >= 2:
            out = out + coeff.mul(hcomplete(k - 2, roots), top=None)
    return out


def euler(blowups):
    cls = {"x": V["H"] + 2 * V["L"], "y": V["H"] + 3 * V["L"], "w": V["H"], "e0": V["S"]}
    cT = (1 + V["c1"] + V["c2"] + V["c3"]).mul(1 + V["H"]).mul(1 + V["H"] + 2 * V["L"]).mul(
        1 + V["H"] + 3 * V["L"])
    Y = 3 * V["H"] + 6 * V["L"]
    centers = []
    for k, (names, mult) in enumerate(blowups):
        En = "E%d" % (k + 1)
        Ek = V[En]
        Zs = [cls[nm] for nm in names]
        centers.append((En, Zs))
        fac = 1 + Ek
        for Z in Zs:
            fac = fac.mul(1 + Z - Ek).mul(inv_one_plus(Z))
        cT = fac.mul(cT)
        Y = Y - mult * Ek
        for nm in names:
            cls[nm] = cls[nm] - Ek
        cls["e%d" % (k + 1)] = Ek
    integrand = cT.mul(Y).mul(inv_one_plus(Y)).part(TOP)
    for En, Zs in reversed(centers):
        integrand = push_blowup(integrand, En, Zs)
    chi = push_bundle(integrand).part(3)
    c1Y = cT.part(1) - Y
    return chi, c1Y


def subs_L_c1(p):
    """Substitute L -> c1 (Calabi-Yau condition)."""
    t = {}
    iL, ic = IDX["L"], IDX["c1"]
    for k, v in p.t.items():
        kk = list(k)
        kk[ic] += kk[iL]
        kk[iL] = 0
        t[tuple(kk)] = t.get(tuple(kk), 0) + v
    return P(t)


def evaluate(p, S_equals_c1=True, c1_cubed=12, c1c2=24):
    tot = Fr(0)
    for k, v in p.t.items():
        kk = list(k)
        if S_equals_c1:
            kk[IDX["c1"]] += kk[IDX["S"]]
            kk[IDX["S"]] = 0
        key = (kk[IDX["c1"]], kk[IDX["c2"]], kk[IDX["c3"]])
        if key == (3, 0, 0):
            tot += v * c1_cubed
        elif key == (1, 1, 0):
            tot += v * c1c2
        else:
            raise ValueError("unexpected monomial %s" % (key,))
    return tot


SEQ_SU5 = [(("x", "y", "e0"), 2), (("y", "e1"), 1), (("x", "e2"), 1), (("y", "e3"), 1)]
SEQ_SU5_U1 = SEQ_SU5 + [(("x", "y"), 1)]
# alternative order: U(1) small resolution first, then the SU(5) sequence
SEQ_U1_FIRST = [(("x", "y"), 1), (("x", "y", "e0"), 1), (("y", "e2"), 1), (("x", "e3"), 1),
                (("y", "e4"), 1)]


def poly_from_terms(terms):
    out = P.const(0)
    for coeff, mon in terms:
        term = P.const(coeff)
        for name, power in mon:
            for _ in range(power):
                term = term.mul(V[name], top=None)
        out = out + term
    return out


def main():
    out = {}
    chiW, c1W = euler([])
    chiW = subs_L_c1(chiW)
    target_W = poly_from_terms([(12, [("c1", 1), ("c2", 1)]), (360, [("c1", 3)])])
    out["smooth_weierstrass"] = {"chi": str(chiW), "c1(Y)": str(c1W),
                                 "matches_12c1c2_plus_360c1^3": chiW == target_W}
    chi5, c15 = euler(SEQ_SU5)
    chi5 = subs_L_c1(chi5)
    out["su5_tate"] = {"chi": str(chi5), "c1(Y)": str(c15)}
    chiU, c1U = euler(SEQ_SU5_U1)
    chiU = subs_L_c1(chiU)
    paper = 6 * poly_from_terms([(24, [("c1", 3)]), (2, [("c1", 1), ("c2", 1)]),
                                  (-44, [("c1", 2), ("S", 1)]), (27, [("c1", 1), ("S", 2)]),
                                  (-5, [("S", 3)])])
    out["su5_u1_restricted"] = {"chi": str(chiU), "c1(Y)": str(c1U),
                                "matches_1206.6132_eq_5.19": chiU == paper,
                                "difference_from_5.19": str(chiU - paper)}
    out["G05_cover_chi_generic_formula"] = int(evaluate(chiU))
    out["G05_cover_chi_su5_tate_only"] = int(evaluate(chi5))
    out["G05_cover_chi_smooth_weierstrass"] = int(evaluate(chiW))
    chi_cover = out["G05_cover_chi_generic_formula"]
    orb = Fr(chi_cover, 2) + 48
    out["orbifold_chi_quotient"] = {
        "formula": "chi/2 + 8*6 (32 C4/Z2 points, each -1/16 M2 charge)",
        "value": str(orb), "N_D3_if_G2_zero": str(orb / 24)}
    write_json("t1_euler.json", out)
    return out


if __name__ == "__main__":
    import json
    print(json.dumps(main(), indent=1, sort_keys=True))
