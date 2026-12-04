"""Symbolic surface invariants over the row parameters and the parity formula (passagemath-singular).

The seven-dimensional engine (engine7.py, X17A's fan) has the same cones for
every row; only the twisted ray u3 = (-1, -1, -1, -n2, -n3, 4 - s9, 4 - s7)
depends on (n2, n3, s7, s9), and every maximal cone stays unimodular.  We
therefore build the Chow ring over the parameter field QQ(n2, n3, s7, s9)
(Groebner basis of the Stanley-Reisner ideal plus the parametric linear
relations) and integrate symbolically.  Every surface invariant
(c2.S, S.S, chi_top(S), K_S^2) becomes an explicit polynomial; the parity
question is then a statement about integer-valued polynomials, decided by
evaluating them on all residues modulo 16 (their denominators divide 8).

PROVENANCE: the fan is engine7.build_fan (X17A engine.py, commit 1ab4db9);
the Chow class mirrors chow43.Chow; the parametric field and the parity
analysis are new for Track 18B.  The X17A parity formula under test is
c2.C = s7 (s9 + n3) (mod 2) for the x-graph surface C.
Writes parity43.json.
"""
import json
from fractions import Fraction
from itertools import product
from pathlib import Path

from sage.all__sagemath_singular import QQ, FractionField, PolynomialRing

from engine7 import build_fan
from toric43 import stanley_reisner

HERE = Path(__file__).resolve().parent
PARAMS = ("n2", "n3", "s7", "s9")


def parametric_chow():
    B = PolynomialRing(QQ, PARAMS)
    F = FractionField(B)
    n2, n3, s7, s9 = (F(t) for t in B.gens())
    rays_num, cones = build_fan(2, 1, 5, 2)          # combinatorics only
    names = sorted(rays_num)
    rays = dict(rays_num)
    rays["u3"] = (-1, -1, -1, -n2, -n3, 4 - s9, 4 - s7)
    # subdivided rays e1, f1, f2 are sums of rays other than u3: no parameters
    assert all(rays_num[n] == rays[n] for n in names if n != "u3")
    R = PolynomialRing(F, names, order="degrevlex")
    v = dict(zip(names, R.gens()))
    sr = stanley_reisner(rays_num, cones)
    lin = [sum(F(rays[n][k]) * v[n] for n in names) for k in range(7)]
    G = R.ideal([R.prod(v[n] for n in g) for g in sr] + lin).groebner_basis()
    top = R.prod(v[n] for n in sorted(cones[0])).reduce(G)
    assert len(top.monomials()) == 1
    return B, F, (n2, n3, s7, s9), R, v, G, top.monomials()[0], top.monomial_coefficient(top.monomials()[0])


class PChow:
    def __init__(self):
        (self.B, self.F, self.p, self.R, self.v, self.G, self.top_mono, self.top_coeff) = parametric_chow()

    def nf(self, f):
        return self.R(f).reduce(self.G)

    def mul(self, *fs):
        out = self.R.one()
        for f in fs:
            out = self.nf(out * f)
        return out

    def integrate(self, f):
        g = self.nf(f)
        if g == 0:
            return self.F(0)
        assert g.monomials() == [self.top_mono], g
        return g.monomial_coefficient(self.top_mono) / self.top_coeff


def trunc(ch, f, deg):
    parts = [ch.R.zero() for _ in range(deg + 1)]
    for c, m in zip(f.coefficients(), f.monomials()):
        if m.degree() <= deg:
            parts[m.degree()] += c * m
    return parts


def chern(ch, numer, denoms, deg):
    tot = ch.R.one()
    for r in numer:
        tot = sum(trunc(ch, ch.mul(tot, 1 + r), deg))
    for a in denoms:
        inv, term = ch.R.one(), ch.R.one()
        for _ in range(deg):
            term = ch.mul(term, -a)
            inv += term
        tot = sum(trunc(ch, ch.mul(tot, inv), deg))
    return trunc(ch, tot, deg)


def to_poly(ch, val):
    num, den = val.numerator(), val.denominator()
    assert den.is_constant(), val
    return ch.B(num) / QQ(den)


def surface_gens(ch):
    v = ch.v
    n2, n3, s7, s9 = ch.p
    H = v["u3"]
    Q2, Q3 = v["e0"] + v["e1"], v["f0"] + v["f1"] + v["f2"]
    P = sum(v.values()) - Q2 - Q3
    k = 4
    d1 = 3 * k - s7 - s9 - n2                     # toric43.coefficient_degrees
    d3 = k + s7 - s9 - n2 - 2 * n3
    X, T, Yd, S = v["x"], v["t"], v["y"], v["s"]
    E0, E1, F0, F1, F2 = v["e0"], v["e1"], v["f0"], v["f1"], v["f2"]
    return H, Q2, Q3, P, {
        "C_x": [Q2, Q3, H, X, Yd + F1 + F2],
        "C_t": [Q2, Q3, H, T, Yd],
        "C_s": [Q2, Q3, H, S, E0 + X],
        "C_y": [Q2, Q3, H, Yd, E0 + F0 + F1 + X],
        "C_t_sheet2": [Q2, Q3, H, T, d1 * H + Yd],
        "C_s_sheet2": [Q2, Q3, H, S, d1 * H + X],
        "C_y_sheet2": [Q2, Q3, H, Yd, d3 * H + X],
        # sections of fibral divisors over a line of a non-planar gauge divisor
        "sec_e0|y": [E0, H, H, Yd, Q3], "sec_e1|t": [E1, H, H, T, Q3],
        "sec_e1|y": [E1, H, H, Yd, Q3], "sec_e1|s": [E1, H, H, S, Q3],
        "sec_f0|t": [F0, H, H, T, Q2], "sec_f1|x": [F1, H, H, X, Q2],
        "sec_f1|y": [F1, H, H, Yd, Q2], "sec_f2|t": [F2, H, H, T, Q2], "sec_f2|y": [F2, H, H, Yd, Q2],
    }


def parity_table(poly, B):
    """Residues r in (Z/16)^4 where poly(r) is odd; poly is integer-valued."""
    gens = B.gens()
    coeffs = [(Fraction(int(c.numerator()), int(c.denominator())), m.exponents()[0])
              for c, m in zip(poly.coefficients(), poly.monomials())] if poly != 0 else []
    odd = set()
    for r in product(range(16), repeat=4):
        val = Fraction(0)
        for c, e in coeffs:
            term = c
            for ri, ei in zip(r, e):
                term *= ri ** ei
            val += term
        assert val.denominator == 1, (poly, r)
        if int(val) % 2:
            odd.add(r)
    return odd


def main():
    ch = PChow()
    H, Q2, Q3, P, gens = surface_gens(ch)
    divisors = list(ch.v.values())
    c2 = chern(ch, divisors, [Q2, Q3, P], 2)[2]
    target_odd = {r for r in product(range(16), repeat=4) if (r[2] * (r[3] + r[1])) % 2}
    out = {"parameters": list(PARAMS), "surfaces": {}}
    for name, gl in gens.items():
        cls = ch.mul(*gl)
        c2S = to_poly(ch, ch.integrate(ch.mul(cls, c2)))
        nY = chern(ch, gl, [Q2, Q3, P], 2)
        SS = to_poly(ch, ch.integrate(ch.mul(cls, nY[2])))
        tS = chern(ch, divisors, gl, 2)
        chi = to_poly(ch, ch.integrate(ch.mul(cls, tS[2])))
        K2 = to_poly(ch, ch.integrate(ch.mul(cls, tS[1], tS[1])))
        odd = parity_table(c2S, ch.B)
        rec = {"c2_S": str(c2S), "S_S": str(SS), "chi_top": str(chi), "K_S_squared": str(K2),
               "adjunction_identity": bool(c2S == chi - K2 + SS),
               "wu_identity_mod2": not parity_table(c2S - SS, ch.B),
               "always_even": not odd,
               "equals_s7_s9_plus_n3_mod2": odd == target_odd}
        if odd and odd != target_odd:
            bad = sorted(odd ^ target_odd)[0]
            rec["first_residue_mismatch_mod16"] = list(bad)
        out["surfaces"][name] = rec
        print(name, rec, flush=True)
    (HERE / "parity43.json").write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
