"""X-A1-Ex2 audit P3e-2a: C_inf(b) = int_0^1 phi_g(p) J0(b p) dp > 0 for ALL b >= 0, on all five repaired rays.

C_inf is the l -> infinity limit of K1 and K2 at fixed b (the leading term of E2's T3 tier). Zero target imports;
an independent route from E2's band/derivative panels:
  Band b in [0, 36]: with beta = b^2/4, C_inf = sum_k (-1)^k m_{2k} beta^k / (k!)^2, m_j = int phi_g p^j (exact
    rationals). Truncate at K = 160 with tail <= Mabs beta1^K / (K!)^2 / (1 - beta1/(K+1)^2), Mabs = sum |phi_g coeffs|;
    certify (poly - tail) > 0 on beta in [0, 324] by exact Bernstein subdivision.
  Tail b >= 36: exact reduction I_n = int_0^b t^n J0 = b^n J1 + (n-1) b^(n-1) J0 - (n-1)^2 I_(n-2), I_0 = S = int_0^b J0,
    I_1 = b J1, gives C_inf = G(b) S + Bl(b) J1 + Al(b) J0 with exact Laurent polynomials in 1/b. Using
    S = 1 + J1 - U, U = int_b^oo J1/t = J0(b)/b - int_b^oo J0/t^2 (so |U| <= (5/3) c0 b^-3/2):
      C_inf = G (1 - U) + (Bl + G) J1 + Al J0,
    where G = (3c1 - c2)/b^3 + ..., the b^-3 terms of Bl + G cancel exactly (asserted), Al = O(b^-4).
    sqrt(t)|J0(t)| <= sqrt(2/pi) (t (J0^2 + Y0^2) increases to 2/pi) and sqrt(t)|J1(t)| <= sqrt(36 (J1^2 + Y1^2)(36))
    for t >= 36 (t (J1^2 + Y1^2) decreases; Nicholson, Watson 13.74), the latter from a python-flint arb ball.
    Then b^3 C_inf >= g_lo - (5/3) c0 g_hi b^-3/2 - c0 a_hi b^-3/2 - c1 bg_hi b^-5/2, evaluated at b = 36 (all exact).
Run: PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 uv run --isolated --no-project --with python-flint==0.9.0 \
       --with mpmath --with sympy --with numpy python p3e2a_cinf_positive.py
"""
import json
import time
from fractions import Fraction as Fr
from math import factorial
from pathlib import Path

import flint
import mpmath as mp

import p2b_e1_exact_layer as P2B
import p3a_repaired_exact_and_k1_rlow as P3A

HERE = Path(__file__).resolve().parent
Q, QP = flint.fmpq, flint.fmpq_poly
B1, K_TERMS = 36, 160
RAYS = ("pi/2", "5pi/8", "3pi/4", "7pi/8", "pi")


def band(c):
    a = P3A.phig_coeffs(c)
    beta1 = Fr(B1 * B1, 4)
    coeffs = [(-1) ** k * P3A.M(c, 2 * k) * beta1**k / factorial(k) ** 2 for k in range(K_TERMS)]  # in s = beta/beta1
    mabs = sum(abs(v) for v in a)
    tail = mabs * beta1**K_TERMS / factorial(K_TERMS) ** 2 / (1 - beta1 / (K_TERMS + 1) ** 2)
    poly = QP([Q(v.numerator, v.denominator) for v in coeffs]) - Q(tail.numerator, tail.denominator)
    r = P3A.certify(poly, maxd=40)
    return {"b_range": [0, B1], "taylor_terms": K_TERMS, "tail_bound": float(tail),
            "certified": r is not None, "bernstein_leaves": r[0] if r else None,
            "min_leaf_coeff_lb": float(Fr(int(r[1].p), int(r[1].q))) if r else None}


def reduction(nmax):
    I = {0: ({}, {}, Fr(1)), 1: ({}, {1: Fr(1)}, Fr(0))}
    for n in range(2, nmax + 1):
        a, b, g = I[n - 2]
        k = Fr((n - 1) ** 2)
        A = {pw: -k * v for pw, v in a.items()}
        B = {pw: -k * v for pw, v in b.items()}
        A[n - 1] = A.get(n - 1, Fr(0)) + (n - 1)
        B[n] = B.get(n, Fr(0)) + 1
        I[n] = (A, B, -k * g)
    return I


def tail(c, c0, c1):
    a = P3A.phig_coeffs(c)
    I = reduction(len(a))
    Al, Bl, G = {}, {}, {}                                     # Laurent coefficients of b^-k
    for n, an in enumerate(a):
        if not an:
            continue
        A_, B_, g = I[n]
        for pw, v in A_.items():
            Al[n + 1 - pw] = Al.get(n + 1 - pw, Fr(0)) + an * v
        for pw, v in B_.items():
            Bl[n + 1 - pw] = Bl.get(n + 1 - pw, Fr(0)) + an * v
        if g:
            G[n + 1] = G.get(n + 1, Fr(0)) + an * g
    BG = {k: Bl.get(k, Fr(0)) + G.get(k, Fr(0)) for k in set(Bl) | set(G)}
    assert min(k for k, v in G.items() if v) == 3 and G[3] == 3 * c[0] - c[1]
    assert all(v == 0 for k, v in BG.items() if k < 5) and all(k >= 4 for k, v in Al.items() if v)
    Bq = Fr(B1)
    g_lo = G[3] + sum(min(Fr(0), v) * Bq ** (3 - k) for k, v in G.items() if k > 3)
    g_hi = sum(abs(v) * Bq ** (3 - k) for k, v in G.items())
    a_hi = sum(abs(v) * Bq ** (4 - k) for k, v in Al.items())
    bg_hi = sum(abs(v) * Bq ** (5 - k) for k, v in BG.items())
    inv32, inv52 = Fr(1, 216), Fr(1, 7776)                      # 36^-3/2, 36^-5/2 exactly
    lb = g_lo - Fr(5, 3) * c0 * g_hi * inv32 - c0 * a_hi * inv32 - c1 * bg_hi * inv52
    return {"b_range": [B1, "inf"], "A_3c1_minus_c2": str(G[3]), "g_lo": float(g_lo), "g_hi": float(g_hi),
            "a_hi": float(a_hi), "bg_hi": float(bg_hi), "b3_Cinf_lb": float(lb), "certified": lb > 0,
            "laurent_G": {str(k): str(v) for k, v in sorted(G.items()) if v},
            "laurent_Al": {str(k): str(v) for k, v in sorted(Al.items()) if v},
            "laurent_BlplusG": {str(k): str(v) for k, v in sorted(BG.items()) if v}}


def bessel_constants():
    flint.ctx.dps = 50
    b = flint.arb(B1)
    m1 = (b * (b.bessel_j(1) ** 2 + b.bessel_y(1) ** 2)).sqrt()
    c0 = Fr(399, 500)                                           # sqrt(2/pi) = 0.79788... < 0.798
    assert (2 / flint.arb.pi()).sqrt() < flint.arb(0.798)
    c1 = Fr(int((m1.upper() * 10**6).ceil().unique_fmpz()), 10**6)
    assert m1 < flint.arb(c1.numerator) / c1.denominator
    return c0, c1, float(m1.mid())


def spot(c, b):
    mp.mp.dps = 40
    a = P3A.phig_coeffs(c)
    f = lambda p: sum(mp.mpf(v.numerator) / v.denominator * p**k for k, v in enumerate(a)) * mp.besselj(0, b * p)
    return float(mp.quad(f, mp.linspace(0, 1, 2 + int(b))))


def main():
    t0 = time.time()
    c0, c1, m1 = bessel_constants()
    out_rays = {}
    for name in RAYS:
        tr = time.time()
        c, _, _, _ = P3A.build(name)
        bd, tl = band(c), tail(c, c0, c1)
        sp_ = {str(b): spot(c, b) for b in (0, 5, 18, 36, 123.3, 500)}
        out_rays[name] = {"band": bd, "tail": tl, "spot_quadrature": sp_, "certified": bd["certified"] and tl["certified"],
                          "sec": round(time.time() - tr, 1)}
        print(name, bd, {k: v for k, v in tl.items() if not k.startswith("laurent")}, sp_, flush=True)
    res = {"schema": "wave25_XA1_ex2_audit_p3e2a_v1", "target_commit": P2B.TCOMMIT,
           "bessel_bounds": {"c0_sqrt_t_J0_ub": str(c0), "c1_sqrt_t_J1_ub_t_ge_36": str(c1), "c1_mid": m1},
           "rays": out_rays, "elapsed_sec": round(time.time() - t0, 1),
           "P3e2a_pass": bool(all(v["certified"] for v in out_rays.values()))}
    (HERE / "p3e2a_results.json").write_text(json.dumps(res, indent=1, sort_keys=True, allow_nan=False) + "\n")
    print("P3e2a_pass", res["P3e2a_pass"], res["elapsed_sec"])


if __name__ == "__main__":
    main()
