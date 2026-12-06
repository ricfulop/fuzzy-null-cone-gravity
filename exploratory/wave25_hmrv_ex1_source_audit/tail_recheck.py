"""Recheck of the R_tail claims after argon's cross-family audit (X25-A-HMRV, #691). Not a gated audit.

Three checks, all in double-precision quadrature of I(b) = int_0^1 phi(p) J_0(bp) dp, M = 1:

1. Dense sign scan of T(b) = b^3 I(b) on [296, 322] (step 0.02) at c1 = 28.0033 and c1 = 28.01.
   The 0.25-step scan in tail_spotcheck.py is aliased and must not be used for sign claims.
2. Local minimum of T near b = 308.6165 (golden section) at c1 in {28.00331446, 28.00331447, 28.0033, 28.01}.
3. Three-term endpoint residuals with two candidate b^{-13/2} coefficients:
     mine:   c13' = 66081.09375 - 1090.4296875 c1        (in tail_spotcheck.py)
     argon:  c13' = 2971395/32 - 185175 c1/128            (reported in #691, HMRV02)
   The difference is exactly -30 h'(1), with h'(1) = 11.875 c1 - 892.5. Overall factor sqrt(2/pi).
"""
import json
import math
import pathlib

import numpy as np

import source_audit as sa

HERE = pathlib.Path(__file__).resolve().parent
PANELS = 2000


def T_of(b, c1):
    return b ** 3 * sa.integral_I(b, c1, PANELS)


def golden_min(f, a, b, tol=1e-7):
    gr = (5 ** 0.5 - 1) / 2
    c = b - gr * (b - a)
    d = a + gr * (b - a)
    fc, fd = f(c), f(d)
    while (b - a) > tol:
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - gr * (b - a)
            fc = f(c)
        else:
            a, c, fc = c, d, fd
            d = a + gr * (b - a)
            fd = f(d)
    x = 0.5 * (a + b)
    return x, f(x)


def sign_scan(c1, lo=296.0, hi=322.0, step=0.02):
    bs = np.arange(lo, hi + 1e-9, step)
    vals = np.array([T_of(float(b), c1) for b in bs])
    neg = bs[vals < 0]
    changes = int(np.sum(np.diff(np.sign(vals)) != 0))
    return {
        "c1": c1,
        "window": [lo, hi],
        "step": step,
        "n_points": int(len(bs)),
        "n_negative": int(len(neg)),
        "sign_changes": changes,
        "first_negative_b": float(neg[0]) if len(neg) else None,
        "last_negative_b": float(neg[-1]) if len(neg) else None,
        "min_T_on_scan": float(vals.min()),
        "b_at_scan_min": float(bs[int(np.argmin(vals))]),
    }


def residual_three_terms(c1, b, c13_prime):
    M = sa.moments_M()
    h = sa.h1_float(c1)
    A = (2100 - 51 * c1) / 8
    B = 63 * (c1 - 60) / 8
    hp = c1 + 2 * A + 3 * B
    s11 = math.sqrt(2.0 / math.pi) * (51.0 / 4.0 * h - 24.0 * hp)
    a9 = sa.a_pred_from_h(h)
    c13 = math.sqrt(2.0 / math.pi) * c13_prime
    ph = b - math.pi / 4
    T = T_of(b, c1)
    mellin = b ** 3 * sa.series_S(b, c1, M)
    terms = b ** 3 * (a9 * math.cos(ph) * b ** -4.5 + s11 * math.sin(ph) * b ** -5.5
                      + c13 * math.cos(ph) * b ** -6.5)
    return T - mellin - terms


def main():
    out = {"schema": "wave25_tail_recheck_v1", "panels": PANELS,
           "scope": "recheck of argon #691 claims; double precision; not a gated audit"}
    out["scans"] = {str(c1): sign_scan(c1) for c1 in (28.0033, 28.01)}
    mins = {}
    for c1 in (28.00331446, 28.00331447, 28.0033, 28.01):
        x, v = golden_min(lambda bb: T_of(bb, c1), 308.50, 308.75)
        mins[str(c1)] = {"b_min": x, "min_T": v}
    out["local_minima_near_308.6"] = mins
    c1 = 28.0033
    c13_mine = 66081.09375 - 1090.4296875 * c1
    c13_argon = 2971395 / 32 - 185175 * c1 / 128
    res = {}
    for b in (296.0, 308.6165, 321.0):
        res[str(b)] = {"mine_residual": residual_three_terms(c1, b, c13_mine),
                       "argon_residual": residual_three_terms(c1, b, c13_argon)}
    out["three_term_residuals_c1_28.0033"] = res
    out["c13_prime_mine"] = c13_mine
    out["c13_prime_argon"] = c13_argon
    text = json.dumps(out, indent=1, sort_keys=True, allow_nan=False) + "\n"
    (HERE / "tail_recheck.json").write_text(text, encoding="utf-8")
    for k, v in out["scans"].items():
        print(f"scan c1={k}: negatives={v['n_negative']} sign_changes={v['sign_changes']} "
              f"first={v['first_negative_b']} last={v['last_negative_b']} min={v['min_T_on_scan']:.6e} "
              f"at b={v['b_at_scan_min']:.2f}")
    for k, v in mins.items():
        print(f"min c1={k}: b={v['b_min']:.6f} T={v['min_T']:.6e}")
    for k, v in res.items():
        print(f"residual b={k}: mine={v['mine_residual']:.3e} argon={v['argon_residual']:.3e}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
