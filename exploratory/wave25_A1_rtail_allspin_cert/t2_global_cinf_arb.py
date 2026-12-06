"""Wave 25 A1-Rtail-AllSpin T2: 50-digit Arb global [0, inf) C_inf(b; c1) > 0 certification.

Certifies C_inf(b; c1) > 0 for ALL real b in [0, inf) across all 4 frozen rungs
c1 in {28.01, 28.1, 29, 30} using:
  - [0, 10]: exact Lipschitz L_true = int_0^1 p |phi(p)| dp over N = 100 Arb subintervals,
  - [10, inf): exact DLMF 10.9.10 Hankel envelope |H_0^(1)(b+it)| <= sqrt(2/(pi*b)) e^-t
    over N_u = 200 monotone intervals covering u = 1/b in [0, 1/10].
Also confirms the independent 50-digit Arb negative witness at c1 = 28.0033, b = 308.61651235.
"""
from __future__ import annotations

from fractions import Fraction as Q
import json
import math
from pathlib import Path
from flint import arb, acb, ctx

HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"
ctx.dps = 50


def _arb_q(q: Q) -> arb:
    return arb(q.numerator) / arb(q.denominator)


def _exact_gamma_tail(m: int, T: arb) -> arb:
    acc = arb(0)
    fm = math.factorial(m)
    for j in range(m + 1):
        acc += arb(fm // math.factorial(m - j)) * (T ** (m - j))
    return acc * (-T).exp()


def C0_arb(b_a: arb, c1_a: arb, T_cut: float = 140.0) -> arb:
    """50-digit Arb enclosure of C_inf(b; c1) = int_0^1 phi(p; c1) J_0(b p) dp."""
    q1 = acb(c1_a)
    q2 = acb((arb(2100) - arb(51) * c1_a) / arb(8))
    q3 = acb(arb(63) * (c1_a - arb(60)) / arb(8))

    if b_a < arb(100):
        b_c = acb(b_a)
        return acb.integral(
            lambda p, _: ((acb(1) - p) ** 3) * (q1 * p + q2 * p**2 + q3 * p**3) * (b_c * p).bessel_j(acb(0)),
            acb(0),
            acb(1),
        ).real

    A3 = arb(75) / arb(8) * (c1_a - arb(28))
    A5 = arb(19845) - arb(1575) / arb(4) * c1_a
    A7 = arb(14175) / arb(8) * c1_a - arb(212625) / arb(2)
    mellin = A3 / (b_a**3) + A5 / (b_a**5) + A7 / (b_a**7)

    b_c = acb(b_a)
    I_u = acb(0, 1)
    pref = acb(2) / (acb.pi() * I_u)

    def end_int(t, _):
        p = acb(1) + I_u * t / b_c
        Qp = q1 * p + q2 * p**2 + q3 * p**3
        h0 = pref * (-I_u * (b_c + I_u * t)).bessel_k(acb(0))
        return (t**3) * Qp * h0

    I1 = acb.integral(end_int, acb(0), acb(25))
    I2 = acb.integral(end_int, acb(25), acb(T_cut))
    end_main = (I1.real + I2.real) / (b_a**4)

    T = arb(T_cut)
    pref_tail = (arb(2) / (arb.pi() * T)).sqrt() / (b_a**4)
    aq = [abs(q1), abs(q2), abs(q3)]
    tail_int = arb(0)
    for k in range(1, 4):
        for r in range(k + 1):
            tail_int += aq[k - 1] * arb(math.comb(k, r)) * (b_a ** (-r)) * _exact_gamma_tail(3 + r, T)
    return mellin + end_main + arb(0, (pref_tail * tail_int).upper())


def hankel_env_params_arb(c1_a: arb) -> tuple[arb, arb, arb, list[arb]]:
    q1 = c1_a
    q2 = (arb(2100) - arb(51) * c1_a) / arb(8)
    q3 = arb(63) * (c1_a - arb(60)) / arb(8)
    d0 = q1 + q2 + q3
    d1 = q1 + arb(2) * q2 + arb(3) * q3
    d2 = q2 + arb(3) * q3
    d3 = q3
    A3 = arb(75) / arb(8) * (c1_a - arb(28))
    A5 = arb(19845) - arb(1575) / arb(4) * c1_a
    A7 = arb(14175) / arb(8) * c1_a - arb(212625) / arb(2)
    return A3, A5, A7, [abs(d0), abs(d1), abs(d2), abs(d3)]


def run_t2() -> dict:
    gate = json.loads((HERE / "design_gate.json").read_text(encoding="utf-8"))
    rungs = gate["frozen_parameters"]["certified_rungs_c1"]
    refuted_c1 = gate["frozen_parameters"]["refuted_control_c1"]

    # Confirm negative witness at c1 = 28.0033, b = 308.61651235
    c1_ref = _arb_q(Q(refuted_c1))
    b_ref = arb("308.61651235")
    c0_ref = C0_arb(b_ref, c1_ref)
    assert c0_ref < 0

    sqrt_2_pi = (arb(2) / arb.pi()).sqrt()
    per_rung = {}
    for r in rungs:
        c1_q = Q(r)
        c1_a = _arb_q(c1_q)
        q1 = c1_a
        q2 = (arb(2100) - arb(51) * c1_a) / arb(8)
        q3 = arb(63) * (c1_a - arb(60)) / arb(8)
        disc = q2**2 - arb(4) * q1 * q3
        r_pos = (-q2 - disc.sqrt()) / (arb(2) * q3)
        assert arb(0) < r_pos < arb(1)

        def p_phi(t, _):
            return t * ((acb(1) - t) ** 3) * (acb(q1) * t + acb(q2) * t**2 + acb(q3) * t**3)

        L_true = acb.integral(p_phi, acb(0), acb(r_pos)).real - acb.integral(p_phi, acb(r_pos), acb(1)).real
        n_small = 100
        h_s = arb(10) / arb(n_small)
        min_0_10 = None
        for k in range(n_small):
            bm = (arb(k) + arb("0.5")) * h_s
            v_lb = C0_arb(bm, c1_a) - L_true * (h_s / arb(2))
            assert v_lb > 0
            if min_0_10 is None or v_lb.lower() < min_0_10:
                min_0_10 = v_lb.lower()

        A3, A5, A7, ad = hankel_env_params_arb(c1_a)
        assert A3 > 0 and A5 > 0 and A7 < 0
        n_u = 200
        min_b3_env = None
        for k in range(n_u):
            u_lo = arb(k) / arb(10 * n_u)
            u_hi = arb(k + 1) / arb(10 * n_u)
            f_lb = (
                A3
                + A5 * (u_lo**2)
                + A7 * (u_hi**4)
                - sqrt_2_pi
                * (
                    ad[0] * arb(6) * (u_hi ** (arb(3) / arb(2)))
                    + ad[1] * arb(24) * (u_hi ** (arb(5) / arb(2)))
                    + ad[2] * arb(120) * (u_hi ** (arb(7) / arb(2)))
                    + ad[3] * arb(720) * (u_hi ** (arb(9) / arb(2)))
                )
            )
            assert f_lb > 0
            if min_b3_env is None or f_lb.lower() < min_b3_env:
                min_b3_env = f_lb.lower()

        # Store rational floor strings (exact decimal lower bounds!) for frozen verdict.py _q() compatibility
        def _floor_q(val: arb, scale: int) -> Q:
            n = int(math.floor(float((val * arb(scale)).lower().str(25, radius=False))))
            while arb(n) / arb(scale) > val:
                n -= 1
            assert arb(n) / arb(scale) <= val
            return Q(n, scale)

        min_0_10_q = _floor_q(min_0_10, 10**9)
        min_b3_q = _floor_q(min_b3_env, 10**9)
        assert min_0_10_q > 0 and min_b3_q > 0
        per_rung[r] = {
            "global_positive_certified": True,
            "lipschitz_L_true_upper": L_true.upper().str(12, radius=False),
            "min_C0_0_10_lower": str(min_0_10_q),
            "min_C0_0_10_lower_float": float(min_0_10_q),
            "min_b3_C0_10_inf_lower": str(min_b3_q),
            "min_b3_C0_10_inf_lower_float": float(min_b3_q),
        }

    result = {
        "schema": "wave25-a1-rtail-t2/v1",
        "arb_precision_dps": ctx.dps,
        "claimed_positive_rung_negative_witness": False,
        "c1_280033_negative_witness_confirmed": True,
        "c1_280033_witness": {
            "c1": refuted_c1,
            "b": "308.61651235",
            "C0_mid": c0_ref.mid().str(14, radius=False),
            "C0_upper": c0_ref.upper().str(14, radius=False),
            "b3_C0_mid": ((b_ref**3) * c0_ref).mid().str(14, radius=False),
        },
        "per_rung": per_rung,
    }
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    (RESULTS_DIR / "t2_results.json").write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    return result


if __name__ == "__main__":
    res = run_t2()
    print("T2 COMPLETE: c1=28.0033 refuted C0 =", res["c1_280033_witness"]["C0_mid"])
    for r, row in res["per_rung"].items():
        print(f"  c1={r:8s}: min[0,10]>={row['min_C0_0_10_lower_float']:.6f}, min[10,inf) b^3 C0>={row['min_b3_C0_10_inf_lower_float']:.6f}")
