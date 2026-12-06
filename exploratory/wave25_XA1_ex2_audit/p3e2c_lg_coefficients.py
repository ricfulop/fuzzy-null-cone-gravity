"""X-A1-Ex2 audit P3e-2c: check E2's Liouville-Green series (_make_Q_series_coeffs) against the channel ODEs.

Zero target imports. E2's T3 remainder (compute_rigorous_K4_and_growth) evaluates q_s(u) = sum (2m+1) C_m u^(2m) and
Q_s(u)/u = sum C_m u^(2m), with C_m = -q_m/(2m+1), q_m = a_k/4 (s=1) or (1 - 64/4^k) a_k/4 (s=2), k = m+1,
a_k = (-1)^(k-1) 2^(2k) B_2k/(2k)!  (formula as printed in the target, rebuilt here from that text).
The ODEs: w = sqrt(sin u / u) P_l(cos u) (s=1) and w = sqrt(sin u / u) cos^4(u/2) P_{l-2}^(0,4)(cos u) = sqrt(sin u/u) d^l_22
(s=2) satisfy w'' + w'/u + (nu^2 + q_s) w = 0, nu = l + 1/2, with
    q_1 = (1/sin^2 u - 1/u^2)/4,   q_2 = q_1 - 4/cos^2(u/2)          (Jacobi alpha=0, beta=4: (1/4-beta^2)/(16 cos^2) -> -63/16)
and first-order Liouville-Green (phase) coefficient f_s(u) = (1/2) int_0^u q_s:  w = J0(nu u) - f_s(u) J1(nu u)/nu + O(nu^-2).
Checks: (1) exact Taylor coefficients of q_s (sympy) against E2's q series; (2) the leading constants against E2's own
W_s^tot c0 = 1/12, -47/12 (which equal q_s(0)); (3) mpmath l = 2000/8000 numerics confirm f_s, and E2's u Q_s(u)/u is not
a fixed multiple of f_s (ratio drifts with u, and differs between s = 1 and s = 2).
Run: PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 uv run --isolated --no-project --with python-flint==0.9.0 \
       --with mpmath --with sympy python p3e2c_lg_coefficients.py
"""
import json
import math
from fractions import Fraction as Fr
from pathlib import Path

import mpmath as mp
import sympy as sp

import p2b_e1_exact_layer as P2B

HERE = Path(__file__).resolve().parent
NT = 8


def bern(n):
    B = [Fr(0)] * (n + 1)
    B[0] = Fr(1)
    for m in range(1, n + 1):
        B[m] = -sum(Fr(math.comb(m + 1, k)) * B[k] for k in range(m)) / Fr(m + 1)
    return B


def e2_C(s, n=NT):
    B = bern(2 * n + 4)
    out = []
    for m in range(n):
        k = m + 1
        a = Fr((-1) ** (k - 1) * 2 ** (2 * k)) * B[2 * k] / Fr(math.factorial(2 * k))
        qm = a / 4 if s == 1 else (1 - Fr(64, 2 ** (2 * k))) * a / 4
        out.append(-qm / (2 * m + 1))
    return out


def true_q_coeffs(s, n=NT):
    u = sp.symbols("u")
    q = (1 / sp.sin(u) ** 2 - 1 / u**2) / 4
    if s == 2:
        q -= 4 / sp.cos(u / 2) ** 2
    ser = sp.series(q, u, 0, 2 * n).removeO()
    return [Fr(str(sp.nsimplify(ser.coeff(u, 2 * m)))) for m in range(n)]


def numerics():
    mp.mp.dps = 40
    rows = []
    for s in (1, 2):
        C = [float(c) for c in e2_C(s, 18 if False else NT)]
        for th in ("0.2", "0.4", "0.6"):
            t = mp.mpf(th)
            qf = (lambda f: (1 / mp.sin(f) ** 2 - 1 / f**2) / 4) if s == 1 else \
                (lambda f: (1 / mp.sin(f) ** 2 - 1 / f**2) / 4 - 4 / mp.cos(f / 2) ** 2)
            f_true = mp.quad(qf, [0, t]) / 2
            est = []
            for l in (2000, 8000):
                nu = mp.mpf(l) + mp.mpf(1) / 2
                w = mp.legendre(l, mp.cos(t)) if s == 1 else mp.cos(t / 2) ** 4 * mp.jacobi(l - 2, 0, 4, mp.cos(t))
                r = mp.sqrt(mp.sin(t) / t) * w - mp.besselj(0, nu * t)
                est.append(-r * nu / mp.besselj(1, nu * t))
            e2_val = float(t) * sum(c * float(t) ** (2 * m) for m, c in enumerate(C))
            rows.append({"s": s, "u": th, "f_numeric_l2000": float(est[0]), "f_numeric_l8000": float(est[1]),
                         "f_true": float(f_true), "e2_uQ_over_u": e2_val, "ratio_e2_over_f": e2_val / float(f_true)})
    return rows


def main():
    out = {"schema": "wave25_XA1_ex2_audit_p3e2c_v1", "target_commit": P2B.TCOMMIT, "terms": NT, "channels": {}}
    for s in (1, 2):
        e2q = [(2 * m + 1) * c for m, c in enumerate(e2_C(s))]
        tq = true_q_coeffs(s)
        out["channels"][f"s{s}"] = {"e2_q_coeffs": [str(v) for v in e2q], "true_q_coeffs": [str(v) for v in tq],
                                    "ratio_e2_over_true": [str(a / b) for a, b in zip(e2q, tq)],
                                    "match": e2q == tq, "match_up_to_sign": e2q == [-v for v in tq]}
    out["W_tot_c0_from_target_text"] = {"s1": "1/12", "s2": "-47/12"}
    out["true_q0"] = {"s1": out["channels"]["s1"]["true_q_coeffs"][0], "s2": out["channels"]["s2"]["true_q_coeffs"][0]}
    out["numerics"] = numerics()
    out["finding"] = not (out["channels"]["s1"]["match_up_to_sign"] and out["channels"]["s2"]["match_up_to_sign"])
    (HERE / "p3e2c_results.json").write_text(json.dumps(out, indent=1, sort_keys=True, allow_nan=False) + "\n")
    for s in ("s1", "s2"):
        c = out["channels"][s]
        print(s, "e2", c["e2_q_coeffs"][:4], "true", c["true_q_coeffs"][:4], "ratio", c["ratio_e2_over_true"][:4])
    for r in out["numerics"]:
        print(r)
    print("finding", out["finding"])


if __name__ == "__main__":
    main()
