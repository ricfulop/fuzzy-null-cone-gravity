"""A3b G2 preflight (D98): frozen HMRV Example-1 functional on the Compton heavy kernels. Not a G2 grade.

Frozen G2 object (a3b/design_gate.json): apply the HMRV Example-1 phi(p) class with the frozen c1 ladder of ce4c83f to
I_Ch. phi(p) = (M-p)^3 (c1 p/M + (2100-51 c1)/8 (p/M)^2 + 63 (c1-60)/8 (p/M)^3), Lambda1[f] = int_{m_IR}^M phi f dp,
t = -p^2, ladder c1 in {28.0033, 28.01, 28.1, 29, 30}. Units M = 1.

Item 1 (@cipher #9615): heavy kernels derived by Cauchy residues, independent of the D34 cut-formula bookkeeping.
  F = A / P with the D32 stripped prefactor P = s^3 u (u = -s-t); on the s cut P = -s^4 cos^2(theta_s/2) and on the
  u cut P = -u^4 cos^6(theta_u/2), the two |P_JW| of D32 with P_JW < 0. One heavy state of spin J and mass m with
  residue g^2 > 0 (Im a^J >= 0) in the lambda = -1 s channel, A = (2J+1) g^2 d^J_{11}(theta_s)/(m^2 - s), or in the
  lambda = 3 u channel, A = (2J+1) g^2 d^J_{33}(theta_u)/(m^2 - u), with d^J_{ll} = cos^{2l}(theta/2) P^{(0,2l)}_{J-l}.
  For K_a = s + a and an amplitude whose arc at infinity vanishes (the D33 Regge premise), the residue theorem gives
  low side (residues at s = 0 and u = 0) = - (heavy residues). So each heavy state enters the low side as
  -(2J+1) g^2 H with
    H_m1 = (m^2 + a) P^{(0,2)}_{J-1}(1 + 2t/m^2) / m^8,   H_3 = (m^2 + t - a) P^{(0,6)}_{J-3}(1 + 2t/m^2) / m^8.
  The low side of K_a is 1/t + 4 a beta^2 < 0 at beta = 0 (G1, D41), so a beta^2 bound needs Lambda1[H] >= 0 on every
  heavy state. a = alpha (M^2 - p^2), 0 <= alpha <= 1, keeps both weights nonnegative and gives Lambda1[a] = alpha M^6
  exactly, because the frozen phi has int phi p^2 = 0 (ce4c83f G0b).
Item 2: exact negative enclosures of Lambda1[H_3] at every ladder value (m = M, alpha = 0, J = 5, 7) and the strictly
  interior witness of @pumice #9598 (J = 5, m = 101/100, all alpha in [0, 1]; bilinear in (c1, alpha)).
Item 3 (positive control): the impact-parameter limit of both kernels is J_0(b p) (Mehler-Heine), and the large-b
  coefficient of int_0^1 phi(p) J_0(b p) dp is 75 (c1 - 28)/8 b^-3, the ce4c83f G0d value, so both channels share the
  HMRV c1 = 28 large-b threshold. Float check of the lambda = -1 sign change between c1 = 27.9 and 28.0033 at
  J = 180, m = 4.42 (b = 81.4), the point found by the #9581 scan.
"""
from __future__ import annotations

import os
import sys

import mpmath
import sympy as sp

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "src"))
import strict_json  # noqa: E402

OUT = os.path.join(HERE, "results", "a3b_g2_preflight.json")
LADDER = ("28.0033", "28.01", "28.1", "29", "30")
p, c1, al, s, t, a, m = sp.symbols("p c1 alpha s t a m")
PHI = (1 - p) ** 3 * (c1 * p + (2100 - 51 * c1) / sp.Integer(8) * p ** 2 + 63 * (c1 - 60) / sp.Integer(8) * p ** 3)


def prefactor(ss, tt):
    """D32 stripped prefactor P(s, t) = s^3 u, u = -s - t."""
    return ss ** 3 * (-ss - tt)


def kernel(lam, J, mm, tt, aa):
    x = 1 + 2 * tt / mm ** 2
    if lam == -1:
        return (mm ** 2 + aa) * sp.jacobi(J - 1, 0, 2, x) / mm ** 8
    return (mm ** 2 + tt - aa) * sp.jacobi(J - 3, 0, 6, x) / mm ** 8


def heavy_contribution(lam, J, P=prefactor):
    """One heavy state's contribution to the low side, -(residue of F K_a at its pole), per (2J+1) g^2, by sympy.
    The low side is the sum of the residues at s = 0 and u = 0 (D33 convention), so with no arc at infinity it equals
    minus the heavy residues; this should equal -kernel()."""
    u = -s - t
    if lam == -1:
        c2 = 1 + t / s
        A = c2 * sp.jacobi(J - 1, 0, 2, 1 + 2 * t / s) / (m ** 2 - s)
        pole = m ** 2
    else:
        c2 = 1 + t / u
        A = c2 ** 3 * sp.jacobi(J - 3, 0, 6, 1 + 2 * t / u) / (m ** 2 - u)
        pole = -m ** 2 - t
    expr = A / P(s, t) * (s + a)
    return sp.simplify(-sp.residue(expr, s, pole))


def lam1(expr, lower=0):
    return sp.integrate(sp.expand(PHI * expr), (p, lower, 1))


def build():
    d = {"unit": "A3b G2 preflight (D98): frozen HMRV Example-1 Lambda1 on the Compton heavy kernels; not a G2 grade",
         "ladder": list(LADDER)}
    # frozen-functional identities (ce4c83f G0a, G0b)
    d["phi_norm"] = str(sp.simplify(lam1(1)))
    d["phi_p2_moment"] = str(sp.simplify(lam1(p ** 2)))
    # item 1: prefactor moduli and residue-derived kernels
    sc, uc = sp.symbols("s_c u_c", positive=True)
    d["prefactor_s_cut_identity"] = bool(sp.simplify(prefactor(s, t) - (-(s ** 4) * (1 + t / s))) == 0)
    d["prefactor_u_cut_identity"] = bool(sp.simplify(prefactor(-sc - t, t) - (-(sc ** 4) * (1 + t / sc) ** 3)) == 0)
    rows = []
    for lam, Js in ((-1, (1, 2, 3, 4, 5)), (3, (3, 4, 5, 6, 7))):
        for J in Js:
            ok = bool(sp.simplify(heavy_contribution(lam, J) + kernel(lam, J, m, t, a)) == 0)
            rows.append({"lambda": lam, "J": J, "contribution_equals_minus_kernel": ok})
    d["kernel_residue_rows"] = rows
    # the low side in the same residue convention, from the G1 stripped function F = 4 beta^2/s - 1/(s t u) (D32)
    beta = sp.symbols("beta")
    F1 = 4 * beta ** 2 / s - 1 / (s * t * (-s - t))
    low = sum(sp.residue(F1 * (s + a), s, q) for q in (0, -t))
    d["low_side_K_a"] = str(sp.simplify(low))
    d["low_side_matches_G1"] = bool(sp.simplify(low - (1 / t + 4 * a * beta ** 2)) == 0)
    d["kernel_formulas"] = {"lambda_-1": "(m^2 + a) P^(0,2)_{J-1}(1 + 2t/m^2)/m^8",
                            "lambda_3": "(m^2 + t - a) P^(0,6)_{J-3}(1 + 2t/m^2)/m^8"}
    # item 2: exact negative enclosures
    t_p = -p ** 2
    enc = {}
    for J in (5, 7):
        L = sp.factor(lam1(kernel(3, J, 1, t_p, 0)))
        enc[f"J{J}_m1_alpha0"] = {"Lambda1": str(L), "values": {c: str(L.subs(c1, sp.Rational(c))) for c in LADDER},
                                  "c1_zero": str(sp.solve(L, c1)[0])}
    mw = sp.Rational(101, 100)
    Lw = sp.expand(lam1(kernel(3, 5, mw, t_p, al * (1 - p ** 2))))
    corners = {f"{c}|{A}": str(Lw.subs({c1: sp.Rational(c), al: A})) for c in (LADDER[0], LADDER[-1]) for A in (0, 1)}
    poly = sp.Poly(Lw, c1, al)
    enc["J5_m101_100_alpha_family"] = {"bilinear_degrees": [int(x) for x in poly.degree_list()],
                                       "corners": corners, "max_corner": str(max(sp.Rational(v) for v in corners.values()))}
    d["negative_enclosures"] = enc
    d["all_ladder_negative_J5_m1"] = all(sp.Rational(v) < 0 for v in enc["J5_m1_alpha0"]["values"].values())
    d["all_corners_negative_m101"] = all(sp.Rational(v) < 0 for v in corners.values())
    d["bilinear_in_c1_alpha"] = poly.degree_list() == (1, 1) and all(e[0] <= 1 and e[1] <= 1 for e in poly.as_dict())
    # item 3: positive control
    p2coef = sp.expand(PHI).coeff(p, 2)
    mellin_s3 = sp.Integer(2) ** 2 * sp.gamma(sp.Rational(3, 2)) / sp.gamma(-sp.Rational(1, 2))  # int p^2 J0(bp) = this/b^3
    d["control_large_b_coefficient"] = str(sp.factor(sp.simplify(p2coef * mellin_s3)))
    d["control_matches_G0d"] = bool(sp.simplify(p2coef * mellin_s3 - sp.Rational(75, 8) * (c1 - 28)) == 0)
    mpmath.mp.dps = 30
    J, mm = 180, mpmath.mpf("4.42")

    def lam1_float(c, lam):
        f = lambda q: ((1 - q) ** 3 * (c * q + (2100 - 51 * c) / 8 * q ** 2 + 63 * (c - 60) / 8 * q ** 3)
                       * (mm ** 2) * mpmath.jacobi(J - 1, 0, 2, 1 - 2 * q ** 2 / mm ** 2) / mm ** 8)
        return mpmath.quad(f, mpmath.linspace(0, 1, 41)) * mm ** 6
    d["control_lambda_m1_J180_m4p42"] = {c: mpmath.nstr(lam1_float(mpmath.mpf(c), -1), 6) for c in ("27.9", "28.0033")}
    d["control_sign_change"] = (lam1_float(mpmath.mpf("27.9"), -1) < 0 < lam1_float(mpmath.mpf("28.0033"), -1))
    mpmath.mp.dps = 15
    d["preflight_label"] = ("NEGATIVE_ENCLOSURE_AT_EVERY_LADDER_VALUE" if d["all_ladder_negative_J5_m1"]
                            and d["all_corners_negative_m101"] and d["low_side_matches_G1"]
                            and all(r["contribution_equals_minus_kernel"] for r in rows)
                            else "NO_NEGATIVE_ENCLOSURE")
    d["scope"] = ("tree-level heavy kernels of the K_a = s + a rule (G1 D41) with a = alpha (M^2 - p^2); assumes the "
                  "D33 Regge premise (arc at infinity vanishes); preflight only, the G2 grade (FAIL vs KERNEL_MISMATCH) "
                  "is a dual-key decision; a raised ladder or a new phi would be a separate preregistered amendment")
    return d


if __name__ == "__main__":
    d = build()
    with open(OUT, "w") as f:
        strict_json.dump(d, f, indent=2, sort_keys=True)
        f.write("\n")
    print(strict_json.dumps({k: d[k] for k in ("preflight_label", "control_sign_change", "control_matches_G0d")}))
