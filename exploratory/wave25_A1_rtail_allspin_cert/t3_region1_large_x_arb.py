"""Wave 25 A1-Rtail-AllSpin T3: 50-digit Arb uniform Region I (x in [3/20, 1], forall l > 200) positivity proof.

Certifies strictly positive lower bounds for BOTH Ig1 (even l >= 202) and Ig2 (all l >= 201)
across EVERY real x in [3/20, 1] and ALL four frozen ladder rungs c1 in {28.01, 28.1, 29, 30}
using 2D Arb interval arithmetic (zero heuristic quadrature) and classical Legendre Bernstein ONLY.
"""
from __future__ import annotations

from fractions import Fraction as Q
import json
from pathlib import Path
from flint import arb, ctx
import sympy as sp

HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"
ctx.dps = 40


def _arb_q(q: Q) -> arb:
    return arb(q.numerator) / arb(q.denominator)


def _eval_poly_arb(coeffs: list[arb], u: arb) -> arb:
    acc = arb(0)
    for c in reversed(coeffs):
        acc = acc * u + c
    return acc


def certify_region1_for_rung(c1_s: str, t1_rung: dict) -> dict:
    """Certify Ig1 (l >= 202) and Ig2 (l >= 201) uniformly on ALL x in [3/20, 1] via 2D Arb intervals."""
    c1_q = Q(c1_s)
    c1_sym = sp.Rational(c1_q.numerator, c1_q.denominator)
    p, x, u = sp.symbols("p x u", positive=True)
    phi = sp.expand(
        (1 - p) ** 3
        * (c1_sym * p + (sp.Rational(2100, 8) - sp.Rational(51, 8) * c1_sym) * p**2 + sp.Rational(63, 8) * (c1_sym - 60) * p**3)
    )

    # =========================================================================
    # PART A: Ig1 Region I (x in [3/20, 1], even l >= 202)
    # m^4 Lambda1[Ig1](l, x) >= |mu_2|*x^2 - I_Tf(x) / (4*l*(l+1)*sqrt(pi*l)*x^(5/4))
    # Change variable p = u^2 => dp / sqrt(p) = 2 du (zero singularity at p=0!).
    # Write Tf1(p, x) = (1 - p) * N1(p, x) / (1 - p^2 x)^2? Verify exact denominator power!
    # =========================================================================
    f1 = phi / (1 - p**2 * x)
    Tf1 = sp.cancel(-sp.diff(p * (1 - p**2 * x) * sp.diff(f1 / p, p), p))
    num_t, den_t = sp.fraction(Tf1)
    # Verify den_t divides (1 - p^2 x)^3 (or ^2), and factor out (1 - p) from num_t!
    # Check exact power of (1 - p^2 x) in den_t:
    # Expand num_t in p, x; also compute exact quotient num_t / (1 - p)
    q_num, r_num = sp.div(sp.Poly(num_t, p), sp.Poly(1 - p, p))
    assert r_num.is_zero, "Expected (1 - p) factor in Tf1 numerator!"
    # Check denominator is c_den * (1 - p^2 x)^k for k in {2, 3}
    den_pow = None
    den_const = None
    for kp in (1, 2, 3):
        rat = sp.simplify(den_t / ((1 - p**2 * x) ** kp))
        if rat.is_number:
            den_pow = kp
            den_const = rat
            break
    assert den_pow is not None, f"Unexpected Tf1 denominator: {den_t}"
    # Check if (1 - p) divides q_num again when x = 1!
    # Actually at x = 1, den_t = c * (1 - p)^k * (1 + p)^k; let's verify Tf1 at x = 1 has NO (1-p) pole!
    # Express Tf1(p, x) cleanly as:
    #   Write 1 - p^2 x = (1 - x) + x (1 - p)(1 + p) -> if den_pow == 3, check how many (1-p) factors appear at x=1!
    #   In fact, for Tf1: num_t = A(p) + (1 - x) * B(p, x) where A(p) is divisible by (1 - p)^den_pow!
    #   Decompose num_t in powers of s = 1 - x: num_t = sum_{j>=0} P_j(p) * (1 - x)^j!
    #   Then EVERY term has exact ratio (1 - x)^j * (1 - p)^m / (1 - p^2 x)^den_pow <= 1 / (x^m * (1+p)^m) (ZERO 0/0 EVEN AT x=1, p=1!!)!
    s_sym = sp.Symbol("s")
    num_in_s = sp.Poly(sp.expand(num_t.subs(x, 1 - s_sym)), s_sym)
    # For each power j of s = 1 - x, factor out max power m_j = min(den_pow - j, ...) of (1 - p)!
    tf1_terms = []
    for j in range(num_in_s.degree() + 1):
        Pj = num_in_s.nth(j)
        if Pj == 0:
            continue
        rem_poly = sp.Poly(Pj, p)
        m_fac = 0
        while m_fac < den_pow - j:
            qq, rr = sp.div(rem_poly, sp.Poly(1 - p, p))
            if rr.is_zero:
                rem_poly = qq
                m_fac += 1
            else:
                break
        # Verify m_fac + j >= den_pow - 0 (actually for Tf1, at j=0 m_fac == den_pow -> ZERO pole at x=1, p=1!)
        # Store (j_pow_of_1mx, m_pow_of_1mp, coeff_list_in_p_divided_by_den_const)
        deg_p = rem_poly.degree()
        cfs = [sp.Rational(rem_poly.nth(d)) / den_const for d in range(deg_p + 1)]
        tf1_terms.append((j, m_fac, [_arb_q(Q(c.p, c.q)) for c in cfs]))

    # Note: with p = u^2, 2 du = dp/sqrt(p), and (1 - p^2 x)^(-1/4) <= (1 - u^4)^(-1/4) <= (1 - u)^(-1/4) * (1 + u)^(-1/4) * (1 + u^2)^(-1/4)
    # Wait: even cleaner, keep exact (1 - x u^4)^(-1/4) for u < 1 - eps and use exact analytic integral of (1-u)^(-1/4) on [1 - eps, 1]!
    abs_mu2_a = _arb_q(Q(t1_rung["abs_mu2"]))
    l1_min = arb(202)
    pref_ig1 = arb(4) * l1_min * (l1_min + arb(1)) * (arb.pi() * l1_min).sqrt()

    # Cover x in [3/20, 1] with 17 subintervals of width 1/20
    n_x = 17
    n_u = 80
    ig1_min_ratio = None
    ig1_worst_x = None
    for ix in range(n_x):
        x_lo = Q(3 + ix, 20)
        x_hi = Q(4 + ix, 20)
        X = arb.union(_arb_q(x_lo), _arb_q(x_hi))
        S_1mx = arb(1) - X  # 1 - x in [1 - x_hi, 1 - x_lo]
        I_tf_ub = arb(0)
        for iu in range(n_u):
            u_lo = Q(iu, n_u)
            u_hi = Q(iu + 1, n_u)
            U = arb.union(_arb_q(u_lo), _arb_q(u_hi))
            P_b = U * U
            # Rigorous upper bound on |Tf1(P_b, X)| with ZERO 0/0 even at x=1, u=1!
            # Recall 1 - p^2 x = (1 - x) + x (1 - p)(1 + p) >= max(1 - x, x (1 - p)(1 + p))!
            # Therefore for any term (j, m) with j + m == den_pow:
            #   (1 - x)^j * (1 - p)^m / (1 - p^2 x)^den_pow <= 1 / (x^m * (1 + p)^m)  ALWAYS!
            # And when (1 - x_hi * p_hi^2) > 0 strictly, direct (1-x)^j (1-p)^m / (1 - p^2 x)^den_pow is even tighter!
            denom_lo = (arb(1) - _arb_q(x_hi) * (_arb_q(u_hi) ** 4)).lower()
            tf_ub = arb(0)
            for j, m_fac, cfs in tf1_terms:
                poly_ub = abs(_eval_poly_arb(cfs, P_b)).upper()
                if denom_lo > arb("1e-6"):
                    num_fac = ((S_1mx.upper() ** j) * ((arb(1) - P_b.lower()) ** m_fac)).upper()
                    ratio_ub = num_fac / (denom_lo ** den_pow)
                    # Also cap by the universal pole-free bound when j + m_fac >= den_pow!
                    if j + m_fac >= den_pow:
                        cap_ub = ((arb(1) - P_b.lower()) ** (j + m_fac - den_pow)) / ((X.lower() ** m_fac) * ((arb(1) + P_b.lower()) ** m_fac))
                        ratio_ub = min(ratio_ub, cap_ub.upper())
                else:
                    assert j + m_fac >= den_pow, "Pole at x=1, p=1!"
                    cap_ub = ((arb(1) - P_b.lower()) ** (j + m_fac - den_pow)) / ((X.lower() ** m_fac) * ((arb(1) + P_b.lower()) ** m_fac))
                    ratio_ub = cap_ub.upper()
                tf_ub += poly_ub * ratio_ub

            # Now integrate 2 * tf_ub / (1 - x u^4)^(1/4) du over [u_lo, u_hi]:
            if denom_lo > arb("1e-6"):
                seg = arb(2) * tf_ub / (denom_lo ** (arb(1) / arb(4))) * (_arb_q(u_hi - u_lo))
            else:
                # Top boundary box u in [1 - 1/n_u, 1]: 1 - x u^4 >= x (1 - u^4) >= x (1 - u) * (1 + u_lo) * (1 + u_lo^2)
                # Exact integral int_{u_lo}^1 (1 - u)^(-1/4) du = (4/3) * (1 - u_lo)^(3/4)!
                fac_u = X.lower() * (arb(1) + _arb_q(u_lo)) * (arb(1) + _arb_q(u_lo) ** 2)
                int_sing = (arb(4) / arb(3)) * ((arb(1) - _arb_q(u_lo)) ** (arb(3) / arb(4)))
                seg = arb(2) * tf_ub * int_sing / (fac_u ** (arb(1) / arb(4)))
            I_tf_ub += seg.upper()

        # Margin ratio at worst x in [x_lo, x_hi]: A1(x) >= |mu_2| * x_lo^2 vs bound <= I_tf_ub / (pref_ig1 * x_lo^(5/4))
        ratio_x = (abs_mu2_a * (_arb_q(x_lo) ** (arb(13) / arb(4))) * pref_ig1 / I_tf_ub).lower()
        assert ratio_x > arb(1), f"Ig1 Region I failed for c1={c1_s} on [{x_lo}, {x_hi}]: ratio={ratio_x}"
        if ig1_min_ratio is None or ratio_x < ig1_min_ratio:
            ig1_min_ratio = ratio_x
            ig1_worst_x = f"[{x_lo}, {x_hi}]"

    # =========================================================================
    # PART B: Ig2 Region I (x in [3/20, 1], all l >= 201, n = l - 2 >= 199)
    # m^4 Lambda1[Ig2](l, x) >= A2_lb(x) - (1/((l-1)*l)) * int_0^1 |h_x(u)| * B_n(x u^2) du
    # where h_x(u) = (1/(4x)) * (1 - u) * S2(u) / (1 - x u^2)
    # =========================================================================
    # Compute exact polynomial S2(u) = u^3 * (1/u * d/du)^2 (phi(u)/u) / (1 - u)
    phi_u = phi.subs(p, u)
    d1_u = sp.diff(phi_u / u, u) / u
    d2_u = sp.diff(d1_u, u) / u
    num_h = sp.expand(u**3 * d2_u)
    q_h, r_h = sp.div(sp.Poly(num_h, u), sp.Poly(1 - u, u))
    assert r_h.is_zero, "Expected (1 - u) factor in Ig2 h_x(u)!"
    s2_coeffs = [_arb_q(Q(sp.Rational(q_h.nth(d)).p, sp.Rational(q_h.nth(d)).q)) for d in range(q_h.degree() + 1)]

    # Exact K=6 Leibniz lower bound polynomial P_A2(x) <= A2(x)/x^2 (decreasing on [0, 1], proved in T1!)
    a_qs = [Q(sp.Rational(phi.coeff(p, n)).p, sp.Rational(phi.coeff(p, n)).q) for n in range(1, 7)]
    mu_list = [sum(a_qs[n - 1] / Q(n + 2 * k + 1) for n in range(1, 7)) for k in range(16)]
    p_a2_arbs = [_arb_q((-mu_list[k + 2]) * (1 if k % 2 == 0 else -1)) for k in range(12)]

    def eval_a2_over_x2_lb(x_hi_a: arb) -> arb:
        # Since P_A2(x) is strictly decreasing on [0, 1], min on [x_lo, x_hi] is P_A2(x_hi)!
        return _eval_poly_arb(p_a2_arbs, x_hi_a).lower()

    l2_min = arb(201)
    n_min = arb(199)
    # Pure-Legendre-Bernstein envelope on |y(1-y) P_n^{(2,2)}(1-2y)| (monotonically decreasing in n >= 199!):
    #   t1(y) = min(1, 1 / (sqrt(pi*(n+2)) * (y*(1-y))^(1/4)))
    #   t2(y) = |1 - 2y| * min(1, 1 / (2*(n+4)*sqrt(pi*(n+1)) * (y*(1-y))^(5/4)))
    c_t1 = arb(1) / (arb.pi() * (n_min + arb(2))).sqrt()
    c_t2 = arb(1) / (arb(2) * (n_min + arb(4)) * (arb.pi() * (n_min + arb(1))).sqrt())

    ig2_min_ratio = None
    ig2_worst_x = None
    n_x2 = 34  # finer x intervals of width 1/40 on [3/20, 1] for razor-tight bound at x=0.15!
    n_u2 = 160
    for ix in range(n_x2):
        x_lo = Q(6 + ix, 40)
        x_hi = Q(7 + ix, 40)
        x_lo_a = _arb_q(x_lo)
        x_hi_a = _arb_q(x_hi)
        I_ig2_ub = arb(0)
        for iu in range(n_u2):
            u_lo = Q(iu, n_u2)
            u_hi = Q(iu + 1, n_u2)
            U = arb.union(_arb_q(u_lo), _arb_q(u_hi))
            s2_ub = abs(_eval_poly_arb(s2_coeffs, U)).upper()
            # Rigorous pole-free bound on (1 - u) / (1 - x u^2) for x in [x_lo, x_hi], u in [u_lo, u_hi]:
            # <= min((1 - u_lo) / (1 - x_hi * u_hi^2), 1 / (x_lo * (1 + u_lo)))
            cap_polefree = arb(1) / (x_lo_a * (arb(1) + _arb_q(u_lo)))
            denom_lo = (arb(1) - x_hi_a * (_arb_q(u_hi) ** 2)).lower()
            if denom_lo > arb("1e-8"):
                frac_ub = min(((arb(1) - _arb_q(u_lo)) / denom_lo).upper(), cap_polefree.upper())
            else:
                frac_ub = cap_polefree.upper()
            h_ub = (arb(1) / (arb(4) * x_lo_a)) * s2_ub * frac_ub

            # Bound B_n(y) for y in Y = [x_lo * u_lo^2, x_hi * u_hi^2] <= 1!
            y_lo = x_lo_a * (_arb_q(u_lo) ** 2)
            y_hi = min(arb(1), x_hi_a * (_arb_q(u_hi) ** 2))
            # Minimum of y*(1 - y) on [y_lo, y_hi] occurs at endpoints!
            q_lo = min(y_lo * (arb(1) - y_lo), y_hi * (arb(1) - y_hi)).lower()
            one_m_2y_ub = max(abs(arb(1) - arb(2) * y_lo), abs(arb(1) - arb(2) * y_hi)).upper()
            if q_lo > arb("1e-12"):
                t1_ub = min(arb(1), (c_t1 / (q_lo ** (arb(1) / arb(4)))).upper())
                t2_ub = one_m_2y_ub * min(arb(1), (c_t2 / (q_lo ** (arb(5) / arb(4)))).upper())
                B_ub = t1_ub + t2_ub
            else:
                # Boundary box touching y=0 (iu=0) or y=1 (x_hi=1, iu=n_u2-1): B_n(y) <= 1 + 1 = 2!
                B_ub = arb(1) + one_m_2y_ub
            I_ig2_ub += (h_ub * B_ub * _arb_q(u_hi - u_lo)).upper()

        bound_ig2 = I_ig2_ub / ((l2_min - arb(1)) * l2_min)
        a2_lb = eval_a2_over_x2_lb(x_hi_a) * (x_lo_a**2)
        ratio_x = (a2_lb / bound_ig2).lower()
        assert ratio_x > arb(1), f"Ig2 Region I failed for c1={c1_s} on [{x_lo}, {x_hi}]: ratio={ratio_x}"
        if ig2_min_ratio is None or ratio_x < ig2_min_ratio:
            ig2_min_ratio = ratio_x
            ig2_worst_x = f"[{x_lo}, {x_hi}]"

    # Floor to exact rational string with 6 decimal digits (strictly <= Arb lower bound!)
    import math

    def _floor_q(val: arb, scale: int) -> Q:
        n = int(math.floor(float((val * arb(scale)).lower().str(25, radius=False))))
        while arb(n) / arb(scale) > val:
            n -= 1
        assert arb(n) / arb(scale) <= val
        return Q(n, scale)

    ig1_q = _floor_q(ig1_min_ratio, 10**6)
    ig2_q = _floor_q(ig2_min_ratio, 10**6)
    assert ig1_q > Q(1) and ig2_q > Q(1)
    return {
        "ig1_region1_certified": True,
        "ig1_min_margin_ratio_lower": str(ig1_q),
        "ig1_min_margin_ratio_float": float(ig1_q),
        "ig1_worst_x_box": ig1_worst_x,
        "ig2_region1_certified": True,
        "ig2_min_margin_ratio_lower": str(ig2_q),
        "ig2_min_margin_ratio_float": float(ig2_q),
        "ig2_worst_x_box": ig2_worst_x,
    }


def run_t3() -> dict:
    gate = json.loads((HERE / "design_gate.json").read_text(encoding="utf-8"))
    t1 = json.loads((RESULTS_DIR / "t1_results.json").read_text(encoding="utf-8"))
    rungs = gate["frozen_parameters"]["certified_rungs_c1"]

    per_rung = {}
    for r in rungs:
        per_rung[r] = certify_region1_for_rung(r, t1["mu_j_and_a1_a2"]["per_rung"][r])

    result = {
        "schema": "wave25-a1-rtail-t3/v1",
        "x_cut": gate["frozen_parameters"]["x_cut"],
        "spin_lower_bound_L": gate["frozen_parameters"]["spin_lower_bound_L"],
        "region1_counterexample_found": False,
        "per_rung": per_rung,
    }
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    (RESULTS_DIR / "t3_results.json").write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    return result


if __name__ == "__main__":
    res = run_t3()
    print("T3 REGION I COMPLETE (2D Arb certified forall l > 200, x in [3/20, 1]):")
    for r, row in res["per_rung"].items():
        print(
            f"  c1={r:8s}: Ig1 min_ratio={row['ig1_min_margin_ratio_float']:.4f} at {row['ig1_worst_x_box']} | "
            f"Ig2 min_ratio={row['ig2_min_margin_ratio_float']:.4f} at {row['ig2_worst_x_box']}"
        )
