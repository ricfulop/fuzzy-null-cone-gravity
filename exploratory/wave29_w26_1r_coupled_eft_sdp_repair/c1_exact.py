"""C1 exact layer: the Compton residue weight, the beta^2 coefficient and the corrected h-gamma diagonals.

Independent sympy re-derivation (not an import of the A3b code):

  * one heavy state of spin J, mass m in the lambda = -1 s channel or the lambda = 3
    u channel, with F = A / (s^3 u) and the subtraction K_a = s + a, contributes
    -(residue) = -H to the low side, where
        H_{-1} = (m^2 + a) P^(0,2)_{J-1}(1 + 2t/m^2) / m^8,
        H_{3}  = (m^2 + t - a) P^(0,6)_{J-3}(1 + 2t/m^2) / m^8;
  * the low side of K_a from F = 4 beta^2/s - 1/(s t u) is 1/t + 4 a beta^2;
  * with a = alpha (M^2 - p^2), alpha = 3/4, M = 1, t = -p^2 and phi_univ, the smeared
    beta^2 coefficient is 4 alpha (mu0 - mu2) = 1759/660 (the constant a = alpha gives 3);
  * per m^-6 with x = M^2/m^2 and y = x p^2 the diagonals decompose exactly as
        d1 = (1/4 + 3x/4) I2 + (3/4) K2,   d3 = (1/4) K3 + (3/4)(1 - x) I3;
  * exact positivity of d1 (J = 1..12) and d3 (J = 3..14) on x in [0, 1] by Sturm counts;
  * the pre-registered weight rule applied to all four witnesses;
  * the Wave 26 W1 negative-control labels I3 = -43/77 and K3 = -61/572.
"""
from __future__ import annotations

import sys
import time
from fractions import Fraction as Q
from pathlib import Path

import sympy as sp

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))
import verdict as V  # noqa: E402

s, t, a, m, p, x, beta = sp.symbols("s t a m p x beta")


def jac(n: int, al: int, be: int, z):
    return sp.jacobi(n, al, be, z) if n >= 0 else sp.Integer(0)


def kernel(lam: int, J: int):
    z = 1 + 2 * t / m ** 2
    if lam == -1:
        return (m ** 2 + a) * jac(J - 1, 0, 2, z) / m ** 8
    return (m ** 2 + t - a) * jac(J - 3, 0, 6, z) / m ** 8


def heavy_residue(lam: int, J: int):
    """-(residue of A/(s^3 u) * (s + a)) at the heavy pole, per (2J+1) g^2.

    d^J_{11}(theta_s) = cos^2(theta_s/2) P^(0,2)_{J-1}(cos theta_s), cos theta_s = 1 + 2t/s;
    d^J_{33}(theta_u) = cos^6(theta_u/2) P^(0,6)_{J-3}(cos theta_u), cos theta_u = 1 + 2t/u,
    cos^2(theta/2) = 1 + t/s (s channel) or 1 + t/u (u channel)."""
    u = -s - t
    if lam == -1:
        amp = (1 + t / s) * jac(J - 1, 0, 2, 1 + 2 * t / s) / (m ** 2 - s)
        pole = m ** 2
    else:
        amp = (1 + t / u) ** 3 * jac(J - 3, 0, 6, 1 + 2 * t / u) / (m ** 2 - u)
        pole = -m ** 2 - t
    expr = sp.together(amp / (s ** 3 * u) * (s + a))
    # simple pole: residue = lim (s - pole) expr
    res = sp.cancel(sp.together((s - pole) * expr)).subs(s, pole)
    return sp.simplify(-res)


PHI_UNIV = sp.expand((1 - p) ** 6 * (23 * p + 30 * p ** 2 + 395 * p ** 3))


def smear(expr, phi=PHI_UNIV):
    return sp.integrate(sp.expand(phi * expr), (p, 0, 1))


def diag_poly(kind: str, J: int, a_expr) -> sp.Poly:
    """Exact polynomial in x of the smeared h-gamma diagonal (per m^-6), with a(p) = a_expr."""
    y = x * p ** 2
    if kind == "d1":
        integrand = (1 + a_expr * x) * jac(J - 1, 0, 2, 1 - 2 * y)
    else:
        integrand = (1 - y - a_expr * x) * jac(J - 3, 0, 6, 1 - 2 * y)
    return sp.Poly(sp.expand(smear(sp.expand(integrand))), x)


def positive_on_unit_interval(poly: sp.Poly) -> bool:
    if poly.is_zero:
        return False
    if poly.count_roots(0, 1) != 0:
        return False
    return bool(poly.eval(sp.Rational(1, 2)) > 0)


def build() -> dict:
    """Every C1 exact check.  The record holds no timing: gate_bounds.py pins its SHA-256."""
    out: dict = {"unit": "W26-1R C1 exact layer (sympy, exact rationals)"}
    # 1. Residue-derived kernels for symbolic a.
    rows = []
    for lam, Js in ((-1, range(1, 7)), (3, range(3, 9))):
        for J in Js:
            ok = bool(sp.simplify(heavy_residue(lam, J) + kernel(lam, J)) == 0)
            rows.append({"lambda": lam, "J": J, "minus_residue_equals_kernel": ok})
    F1 = 4 * beta ** 2 / s - 1 / (s * t * (-s - t))
    low = sp.simplify(sum(sp.residue(F1 * (s + a), s, q) for q in (0, -t)))
    low_ok = bool(sp.simplify(low - (1 / t + 4 * a * beta ** 2)) == 0)
    out["residue_rows"] = rows
    out["low_side"] = str(low)
    out["low_side_equals_inv_t_plus_4a_beta2"] = low_ok
    a_p = sp.Rational(3, 4) * (1 - p ** 2)
    per_m6 = {
        "lambda_-1": bool(sp.simplify(kernel(-1, 4).subs({a: a_p, t: -p ** 2, m: 1 / sp.sqrt(x)}) / x ** 3
                                      - (1 + a_p * x) * jac(3, 0, 2, 1 - 2 * x * p ** 2)) == 0),
        "lambda_3": bool(sp.simplify(kernel(3, 6).subs({a: a_p, t: -p ** 2, m: 1 / sp.sqrt(x)}) / x ** 3
                                     - (1 - x * p ** 2 - a_p * x) * jac(3, 0, 6, 1 - 2 * x * p ** 2)) == 0),
    }
    out["per_m_minus6_reduction"] = per_m6
    out["C1.residue_weight_symbolic"] = all(r["minus_residue_equals_kernel"] for r in rows) and low_ok and all(per_m6.values())

    # 2. beta^2 coefficient.
    mu0, mu2 = smear(1), smear(p ** 2)
    coeff_ap = sp.nsimplify(smear(4 * a_p))
    coeff_const = sp.nsimplify(smear(4 * sp.Rational(3, 4)))
    c1u = sp.Poly(PHI_UNIV, p).coeff_monomial(p)
    out["phi_univ"] = {"mu0": str(mu0), "mu2": str(mu2), "c1": str(c1u), "minus_p2_coeff": str(-sp.Poly(PHI_UNIV, p).coeff_monomial(p ** 2))}
    out["beta2_coefficient_a_of_p"] = str(coeff_ap)
    out["beta2_coefficient_constant_a"] = str(coeff_const)
    out["single_channel_log_coefficient"] = str(sp.Rational(c1u) / coeff_ap)
    const = V.exact_constants()
    out["C1.beta2_coefficient_exact"] = (Q(str(coeff_ap)) == Q(1759, 660) == const["beta2_a_of_p"] and Q(str(coeff_const)) == 3
                                         and Q(str(sp.Rational(c1u) / coeff_ap)) == Q(15180, 1759))

    # 3. Constant-a envelope failure at J = 3, x = 1.
    d3_const_31 = diag_poly("d3", 3, sp.Rational(3, 4)).eval(1)
    d3_ap_31 = diag_poly("d3", 3, a_p).eval(1)
    K3_31 = smear(1 - p ** 2)
    out["J3_x1"] = {"d3_constant_a": str(d3_const_31), "d3_a_of_p": str(d3_ap_31), "quarter_K3": str(K3_31 / 4)}
    out["C1.constant_a_envelope_failure_reproduced"] = (Q(str(d3_const_31)) == Q(137, 990) and Q(str(K3_31 / 4)) == Q(1759, 7920)
                                                        and Q(str(d3_const_31)) < Q(str(K3_31 / 4)) and d3_ap_31 == K3_31 / 4)

    # 4. Decomposition identities (pointwise in p and x, hence for every J).
    y = x * p ** 2
    id1 = sp.expand((1 + a_p * x) - ((sp.Rational(1, 4) + sp.Rational(3, 4) * x) + sp.Rational(3, 4) * (1 - y)))
    id3 = sp.expand((1 - y - a_p * x) - (sp.Rational(1, 4) * (1 - y) + sp.Rational(3, 4) * (1 - x)))
    spot = []
    for J in (2, 3, 4, 7):
        d1 = diag_poly("d1", J, a_p).as_expr()
        i2 = sp.expand(smear(jac(J - 1, 0, 2, 1 - 2 * y)))
        k2 = sp.expand(smear((1 - y) * jac(J - 1, 0, 2, 1 - 2 * y)))
        spot.append(bool(sp.expand(d1 - ((sp.Rational(1, 4) + sp.Rational(3, 4) * x) * i2 + sp.Rational(3, 4) * k2)) == 0))
        if J >= 3:
            d3 = diag_poly("d3", J, a_p).as_expr()
            k3 = sp.expand(smear((1 - y) * jac(J - 3, 0, 6, 1 - 2 * y)))
            i3 = sp.expand(smear(jac(J - 3, 0, 6, 1 - 2 * y)))
            spot.append(bool(sp.expand(d3 - (k3 / 4 + sp.Rational(3, 4) * (1 - x) * i3)) == 0))
    out["decomposition"] = {"d1_integrand_identity": id1 == 0, "d3_integrand_identity": id3 == 0, "smeared_spot_checks": spot}
    out["C1.diagonal_decomposition_identities"] = bool(id1 == 0 and id3 == 0 and all(spot))

    # 5. Exact low-spin positivity of the corrected diagonals on x in [0, 1].
    low_rows = []
    for kind, Js in (("d1", range(1, 13)), ("d3", range(3, 15))):
        for J in Js:
            poly = diag_poly(kind, J, a_p)
            low_rows.append({"diag": kind, "J": J, "positive_on_0_1": positive_on_unit_interval(poly),
                             "value_x0": str(poly.eval(0)), "value_x1": str(poly.eval(1)),
                             "poly_x": str(poly.as_expr()) if J <= 4 or (kind == "d3" and J <= 5) else None})
    out["low_spin_rows"] = low_rows
    out["C1.low_spin_exact_positivity"] = all(r["positive_on_0_1"] for r in low_rows)

    # 6. The pre-registered weight rule on the four witnesses.
    gate = V.load_strict_json(LANE / "design_gate.json")
    wit = {}
    for wid, spec in sorted(gate["witnesses"].items()):
        gamma = Q(spec["gamma_gg"])
        w0 = Q(spec["w26_1_weights"]["w_hg"])
        w = V.resolve_w_hg(gamma, w0)
        extra = sum((Q(spec["w26_1_weights"].get(k, "0")) for k in ("w_hh", "w_psipsi", "w_hpsi")), Q(0))
        c1 = Q(spec["c1_gg"]) + 23 * (w + extra)
        wit[wid] = {"w_hg_pinned": str(w0), "w_hg_resolved": str(w), "net_beta2_pinned": str(V.net_beta2(gamma, w0)),
                    "net_beta2_resolved": str(V.net_beta2(gamma, w)), "net_float": float(V.net_beta2(gamma, w)),
                    "c1_tot": str(c1), "c1_tot_float": float(c1),
                    "previous_step_positive": V.net_beta2(gamma, w - V.W_STEP) > 0 if w != w0 else None}
    out["weights"] = wit

    # 7. Wave 26 W1 negative-control labels (HMRV Example-1 phi at c1 = 30, J = 5, z = 1).
    c1s = sp.Integer(30)
    phi30 = sp.expand((1 - p) ** 3 * (c1s * p + (2100 - 51 * c1s) / sp.Integer(8) * p ** 2 + 63 * (c1s - 60) / sp.Integer(8) * p ** 3))
    I3 = smear(jac(2, 0, 6, 1 - 2 * p ** 2), phi30)
    K3 = smear((1 - p ** 2) * jac(2, 0, 6, 1 - 2 * p ** 2), phi30)
    out["w1_negative_control"] = {"I3": str(I3), "K3": str(K3)}
    out["labels_exact"] = (Q(str(I3)) == Q(-43, 77) and Q(str(K3)) == Q(-61, 572))

    return out


def main() -> int:
    t0 = time.time()
    res = build()
    print(f"c1_exact built in {time.time() - t0:.1f}s")
    (LANE / "results").mkdir(exist_ok=True)
    (LANE / "results" / "c1_exact.json").write_text(V.dump_strict_json(res), encoding="utf-8")
    keys = [k for k in res if k.startswith("C1.")] + ["labels_exact"]
    for k in keys:
        print(f"{k}: {res[k]}")
    for wid, w in res["weights"].items():
        print(wid, w["w_hg_resolved"], w["net_beta2_resolved"], w["c1_tot_float"])
    return 0 if all(res[k] is True for k in keys) else 1


if __name__ == "__main__":
    raise SystemExit(main())
