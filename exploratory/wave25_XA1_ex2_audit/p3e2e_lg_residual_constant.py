"""X-A1-Ex2 audit P3e-2e: rigorous LG residual constant M_s = sup_{0<=u<=th0} |r_s(u)/u| with the exact potential.

Zero target imports. With Q_s = int_0^u q_s (q_1 = (csc^2 u - u^-2)/4, q_2 = q_1 - 4 sec^2(u/2)), w_* = J0(nu u) - Q J1(nu u)/(2 nu)
leaves the J1 residual r = Q'' - Q'/u + Q/u^2 + q Q (sign convention-free, @basalt #5168 / @swift-krypton #5184).
Q/u = sum_m b_m u^(2m), b_m = a_k c_{s,k}/4 (k = m+1, a_k = 2 zeta(2k)/pi^(2k), c_1 = 1, c_2 = 64/4^k - 63), so
  r/u = sum_m 4 m^2 b_m u^(2m-2) + (sum_m (2m+1) b_m u^(2m)) (sum_m b_m u^(2m)).
Exact Bernoulli b_m for m < N, tail |b_m| <= |c| / pi^(2m+2) (a_k < 4/pi^(2k), @pumice #5124, @xenon #5157), enclosed in arb on
400 u-panels. Also the Gronwall integral int_0^th0 |q_s| and the exact @pumice #5265 b >= 36 floor arithmetic.
Run: PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 uv run --isolated --no-project --with python-flint==0.9.0 python p3e2e_lg_residual_constant.py
"""
import json
import math
from fractions import Fraction as Fr
from pathlib import Path

import flint

HERE = Path(__file__).resolve().parent
N, NPAN = 30, 400


def bern(n):
    B = [Fr(0)] * (n + 1)
    B[0] = Fr(1)
    for m in range(1, n + 1):
        B[m] = -sum(Fr(math.comb(m + 1, k)) * B[k] for k in range(m)) / Fr(m + 1)
    return B


def coeffs(s):
    B = bern(2 * N + 2)
    out = []
    for m in range(N):
        k = m + 1
        a = Fr((-1) ** (k - 1) * 2 ** (2 * k)) * B[2 * k] / Fr(math.factorial(2 * k))
        out.append(a * (1 if s == 1 else Fr(64, 4**k) - 63) / 4)
    return out


def series(bs, w, u2, tail_c, u2max):
    """sum_m w(m) b_m u2^m (exact part) plus a ball for sum_{m>=N} w(m) |c|/pi^(2m+2) u2max^m."""
    val = flint.arb(0)
    for m, b in enumerate(bs):
        if w(m):
            val += flint.arb(w(m)) * flint.arb(b.numerator) / b.denominator * u2**m
    pi2 = flint.arb.pi() ** 2
    rho = flint.arb(u2max) / pi2
    # sum_{m>=N} w(m) rho^m with w(m) <= 4 (m+1)^2: crude geometric majorant (rho <= 0.05)
    tail = flint.arb(tail_c) / pi2 * 4 * (N + 1) ** 2 * rho**N / (1 - 4 * rho)
    return val + flint.arb(0, tail.upper())


def run(s, th0):
    flint.ctx.dps = 40
    bs = coeffs(s)
    cmax = 1 if s == 1 else 63
    M = flint.arb(0)
    intq = flint.arb(0)
    th = flint.arb(th0.numerator) / th0.denominator
    u2max = (th * th).upper()
    for j in range(NPAN):
        ua, ub = th * j / NPAN, th * (j + 1) / NPAN
        u = (ua + ub) / 2 + flint.arb(0, ((ub - ua) / 2).upper())
        u2 = u * u
        if True:   # shifted index 4 m^2 b_m u^(2m-2), m >= 1 (no ball division by u^2)
            lin = flint.arb(0)
            for m in range(1, N):
                lin += flint.arb(4 * m * m) * flint.arb(bs[m].numerator) / bs[m].denominator * u2 ** (m - 1)
            pi2 = flint.arb.pi() ** 2
            rho = flint.arb(u2max) / pi2
            lin += flint.arb(0, (flint.arb(cmax) / pi2**2 * 4 * (N + 1) ** 2 * rho ** (N - 1) / (1 - 4 * rho)).upper())
        q = series(bs, lambda m: 2 * m + 1, u2, cmax, u2max)
        Qu = series(bs, lambda m: 1, u2, cmax, u2max)
        r = abs(lin + q * Qu)
        M = max(M, flint.arb(r.upper()), key=lambda v: float(v))
        intq += flint.arb(abs(q).upper()) * (ub - ua)
    return {"M_r_over_u_ub": float(M.upper()), "int_abs_q_ub": float(intq.upper()),
            "r_over_u_at_0": str(4 * bs[1] + bs[0] * bs[0])}


def main():
    out = {"schema": "wave25_XA1_ex2_audit_p3e2e_v1", "N_terms": N, "panels": NPAN, "rows": {}}
    for th0 in (Fr(2, 3), Fr(19, 50)):
        for s in (1, 2):
            out["rows"][f"s{s}_th0_{th0}"] = run(s, th0)
            print(s, th0, out["rows"][f"s{s}_th0_{th0}"], flush=True)
    # @pumice #5265: D / b^6 floor at b = 36 with c6 > 1/45000, c4 > -491/100000, K_tot < 110 (36^4.5 = 6^9)
    floor = Fr(1, 45000) - Fr(491, 100000) / 36**2 - Fr(110, 6**9)
    out["pumice_5265_D_over_b6_floor"] = str(floor)
    out["pumice_5265_floor_matches"] = floor == Fr(236777, 31492800000)
    out["pumice_5265_compact_shift"] = str(Fr(75 * 216) * Fr(2, 403) ** 4)
    out["pumice_5265_shift_matches"] = Fr(75 * 216) * Fr(2, 403) ** 4 == Fr(259200, 26376683281)
    (HERE / "p3e2e_results.json").write_text(json.dumps(out, indent=1, sort_keys=True, allow_nan=False) + "\n")
    print(json.dumps({k: v for k, v in out.items() if k != "rows"}))


if __name__ == "__main__":
    main()
