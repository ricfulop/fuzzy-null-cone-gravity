"""Independent spot check of the G1 R_tail numbers posted in swarm #337 (cipher, commit f87b5c8).

Not a gated audit. It uses the same paper-form phi as source_audit.py, evaluated by direct
composite Gauss-Legendre quadrature in double precision. It does not use cipher's closed
Bessel/Struve form.

Computed:
  T(b; c1) = b^3 * I(b; c1),  I(b; c1) = int_0^1 phi(p) J_0(b p) dp, M = 1.
  Its large-b behaviour: T -> 75 (c1-28)/8, and the non-oscillatory Mellin terms
  (n = 4 with M_4 phi_4 = 9 phi_4) and the p = 1 endpoint term matter at finite b.
"""
import json
import math
import pathlib

import numpy as np

import source_audit as sa

HERE = pathlib.Path(__file__).resolve().parent
C1_VALUES = (28.0033, 28.002, 28.001, 28.0)


def T_of(b, c1, panels=2000):
    return b ** 3 * sa.integral_I(b, c1, panels)


def scan(c1, b_lo=150.0, b_hi=350.0, step=0.25):
    bs = np.arange(b_lo, b_hi + 1e-9, step)
    vals = np.array([T_of(b, c1) for b in bs])
    k = int(np.argmin(vals))
    neg = [float(bs[i]) for i in range(len(bs)) if vals[i] < 0]
    first_neg = neg[0] if neg else None
    # refine around the global minimum
    lo, hi = max(b_lo, bs[k] - 0.5), min(b_hi, bs[k] + 0.5)
    fine = np.arange(lo, hi + 1e-9, 0.005)
    fvals = np.array([T_of(b, c1) for b in fine])
    j = int(np.argmin(fvals))
    return {
        "scan_step": step,
        "scan_min_b": float(bs[k]),
        "scan_min_T": float(vals[k]),
        "first_negative_b_on_scan": first_neg,
        "n_negative_on_scan": len(neg),
        "refined_min_b": float(fine[j]),
        "refined_min_T": float(fvals[j]),
    }


def two_term_check(c1, b=289.75, panels=2000):
    """Compare T(b) with the Mellin part plus the leading endpoint term and the sine term."""
    M = sa.moments_M()
    h = sa.h1_float(c1)
    a9 = sa.a_pred_from_h(h)
    A = (2100 - 51 * c1) / 8
    B = 63 * (c1 - 60) / 8
    hp = c1 + 2 * A + 3 * B
    s11 = math.sqrt(2.0 / math.pi) * (51.0 / 4.0 * h - 24.0 * hp)
    ph = b - math.pi / 4
    mellin_T = b ** 3 * sa.series_S(b, c1, M)
    endpoint_T = b ** 3 * (a9 * math.cos(ph) * b ** -4.5 + s11 * math.sin(ph) * b ** -5.5)
    exact_T = T_of(b, c1, panels)
    return {
        "b": b,
        "c1": c1,
        "exact_T": exact_T,
        "mellin_part_T": mellin_T,
        "endpoint_leading_plus_sine_T": endpoint_T,
        "two_term_residual_T": exact_T - (mellin_T + endpoint_T),
        "leading_75_c1_minus_28_over_8": 75.0 * (c1 - 28.0) / 8.0,
    }


def fine_min(c1, b_lo=289.70, b_hi=289.80, step=0.0005, panels=2000):
    bs = np.arange(b_lo, b_hi + 1e-9, step)
    vals = np.array([T_of(b, c1, panels) for b in bs])
    k = int(np.argmin(vals))
    return float(bs[k]), float(vals[k])


def three_term_scaling(c1=28.0033, bs=(200.0, 289.75, 400.0, 600.0, 800.0), panels=2000):
    """Residual of T = b^3 I after the Mellin part and the endpoint terms through b^-13/2.

    Analytic cos b^-13/2 coefficient of I (derived in the report from the endpoint expansion):
        c13 = sqrt(2/pi) [ -60 h'' + 93 h' - (27/64 + 9/2 + 45 + 3/2*... ) h ]  ->  computed below
    using  c13 = sqrt(2/pi) * (-60 (h'' - 3/2 h' + 3/4 h) + 3 (h' - 3/2 h) - (27/64) h).
    If the next order is b^-15/2, the T-residual should scale as b^-4.5.
    """
    M = sa.moments_M()
    h = sa.h1_float(c1)
    A = (2100 - 51 * c1) / 8
    B = 63 * (c1 - 60) / 8
    hp = c1 + 2 * A + 3 * B
    hpp = 2 * A + 6 * B
    s11 = math.sqrt(2.0 / math.pi) * (51.0 / 4.0 * h - 24.0 * hp)
    c13p = -60.0 * (hpp - 1.5 * hp + 0.75 * h) + 3.0 * (hp - 1.5 * h) - (27.0 / 64.0) * h
    c13 = math.sqrt(2.0 / math.pi) * c13p
    a9 = sa.a_pred_from_h(h)
    rows = []
    for b in bs:
        ph = b - math.pi / 4
        exact = T_of(b, c1, panels)
        mellin = b ** 3 * sa.series_S(b, c1, M)
        two = b ** 3 * (a9 * math.cos(ph) * b ** -4.5 + s11 * math.sin(ph) * b ** -5.5)
        three = two + b ** 3 * c13 * math.cos(ph) * b ** -6.5
        rows.append({"b": b, "residual_after_two_terms_T": exact - mellin - two,
                     "residual_after_three_terms_T": exact - mellin - three,
                     "analytic_c13_term_T": b ** 3 * c13 * math.cos(ph) * b ** -6.5})
    res3 = [r["residual_after_three_terms_T"] for r in rows]
    slope = []
    for i in range(1, len(rows)):
        if res3[i - 1] != 0 and res3[i] != 0 and rows[i]["b"] != rows[i - 1]["b"]:
            slope.append(math.log(abs(res3[i] / res3[i - 1])) / math.log(rows[i]["b"] / rows[i - 1]["b"]))
    return {"c1": c1, "c13_coefficient_I": c13, "rows": rows,
            "empirical_power_of_b_between_consecutive_points": slope}


def threshold_check():
    """Fine-grid minimum of T at two c1 values, a panel-convergence check, and the c1 at which the
    minimum reaches zero (linear interpolation between the two c1 values)."""
    b1, t1 = fine_min(28.0033, panels=2000)
    b1p, t1p = fine_min(28.0033, panels=4000)
    b2, t2 = fine_min(28.0034, panels=2000)
    slope = (t2 - t1) / (28.0034 - 28.0033)
    c1_star = 28.0033 - t1 / slope
    return {
        "c1=28.0033": {"min_b_panels2000": b1, "min_T_panels2000": t1,
                       "min_b_panels4000": b1p, "min_T_panels4000": t1p},
        "c1=28.0034": {"min_b_panels2000": b2, "min_T_panels2000": t2},
        "slope_dT_dc1_numeric": slope,
        "c1_star_where_min_T_is_zero_linear": c1_star,
        "HMRV_delta_0.0033_gives_c1": 28.0033,
        "margin_in_c1_at_0.0033": 28.0033 - c1_star,
    }


def main():
    out = {
        "schema": "wave25_tail_spotcheck_v1",
        "scope": "independent quadrature spot check of cipher #337 numbers; NOT a gated audit",
        "quadrature": "composite Gauss-Legendre, 24 nodes, 2000 panels, double precision",
        "claims_under_test_from_337": {
            "c1=28.0033 min T near b=289.75 (cipher: 4.77e-5)": None,
            "c1=28.002 first negative near b=208": None,
            "c1=28.001 first negative near b=189.25": None,
            "c1=28 first negative near b=176.5": None,
        },
        "scan_150_350": {str(c1): scan(c1) for c1 in C1_VALUES},
        "two_term_check_b289.75_c1_28.0033": two_term_check(28.0033),
        "large_b_sanity_b3000_c1_28.0033": {
            "T": T_of(3000.0, 28.0033),
            "leading_75_c1_minus_28_over_8": 75.0 * (28.0033 - 28.0) / 8.0,
        },
        "fine_minimum_and_threshold_near_b289.75": threshold_check(),
        "three_term_endpoint_scaling_POST_HOC_c1_28.0033": three_term_scaling(),
    }
    text = json.dumps(out, indent=2, sort_keys=True, allow_nan=False) + "\n"
    (HERE / "tail_spotcheck.json").write_text(text, encoding="utf-8")
    for c1 in C1_VALUES:
        r = out["scan_150_350"][str(c1)]
        print(f"c1={c1}: min T={r['refined_min_T']:.6e} at b={r['refined_min_b']:.3f}; "
              f"first negative on scan={r['first_negative_b_on_scan']}; n_neg={r['n_negative_on_scan']}")
    t = out["two_term_check_b289.75_c1_28.0033"]
    print("two-term check at b=289.75: exact", f"{t['exact_T']:.6e}", "residual", f"{t['two_term_residual_T']:.3e}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
