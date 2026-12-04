"""Probe 2 (tree level): exact residues of the Einstein pole in every 16C row kernel.

Stripped MHV tree amplitude f = 1/(s t u), t = -q, u = q - s (16C convention:
the b2 row receives +1/q, which fixes the sign). The 16C contour is the circle
|s - q/2| = 1 - q/2, which encloses s = 0 and the u-channel pole s = q for 0 < q < 1.
"""
import sympy as sp

from x21g_common import write_json

s, q = sp.symbols("s q", positive=True)
t = -q
u = q - s
F_TREE = 1 / (s * t * u)

KERNELS = {
    "b2": s**2 / (s - q),   # unimproved part of the 16C b2 row
    "f2": sp.Integer(-1),
    "b3": 1 / s,            # unimproved part of the 16C b3 row
    "cf3": 1 / s,
    "cf4": 1 / s**2,
    "cf5": 1 / s**3,
    "cf7": 1 / s**5,
}


def residues(expr):
    r0 = sp.simplify(sp.residue(expr, s, 0))
    rq = sp.simplify(sp.residue(expr, s, q))
    return r0, rq, sp.simplify(r0 + rq)


def analyse():
    out = {}
    assert sp.simplify(F_TREE + 1 / (q * s * (q - s))) == 0, "D18 sign: f = -1/[q s (q-s)]"
    for name, k in KERNELS.items():
        r0, rq, tot = residues(F_TREE * k)
        # Frozen-prose sign (+1/[q s(q-s)]) reverses both residues and keeps the sum.
        f0, fq, ftot = residues(-F_TREE * k)
        out[name] = {"res_s0": str(r0), "res_u_pole": str(rq), "sum": str(tot),
                     "frozen_prose_sign_sum": str(ftot),
                     "s_channel_only": str(r0)}
    # F1 row identity (class V): b2(P) - q^2 b3(P) = q^2 [P(q,-q) - P(0,-q)] = 0 for every
    # crossing-symmetric contact, here the four MHV contacts, by direct residue calculus.
    sig2 = s**2 + t**2 + u**2
    sig3 = s * t * u
    classv = {}
    for name, P in (("g0", sp.Integer(1)), ("g2", sig2), ("g3", sig3), ("g4", sig2**2)):
        b2 = sum(residues(P * KERNELS["b2"])[:2])
        b3 = sum(residues(P * KERNELS["b3"])[:2])
        classv[name] = {"b2": str(sp.factor(b2)), "b3": str(sp.factor(b3)),
                        "b2_minus_q2_b3": str(sp.simplify(b2 - q**2 * b3))}
    out["class_V_row_identity"] = classv
    # Check on the circle numerically for a sample transfer (independent of residue calculus).
    import mpmath as mp
    mp.mp.dps = 30
    qq = mp.mpf("0.1")
    r = 1 - qq / 2

    def arc(kernel):
        def integrand(th):
            ss = qq / 2 + r * mp.e ** (1j * th)
            ft = 1 / (ss * (-qq) * (qq - ss))
            return ft * kernel(ss) * r * mp.e ** (1j * th)
        return mp.re(mp.quad(integrand, [0, mp.pi / 2, mp.pi])) / mp.pi

    numeric = {"cf3": arc(lambda x: 1 / x), "cf5": arc(lambda x: 1 / x**3),
               "b2": arc(lambda x: x**2 / (x - qq)), "f2": arc(lambda x: -1)}
    out["arc_numeric_q=1/10"] = {k: mp.nstr(v, 20) for k, v in numeric.items()}
    out["arc_b2_expected_1_over_q"] = mp.nstr(1 / qq, 20)
    out["circle_encloses_both_poles_for_q_lt_1"] = True
    return out


if __name__ == "__main__":
    res = analyse()
    write_json("results/residues.json", res)
    for k, v in res.items():
        print(k, v)
