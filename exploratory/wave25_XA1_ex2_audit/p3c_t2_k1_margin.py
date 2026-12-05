"""X-A1-Ex2 audit P3c: independent exact-rational replay of E2's T2 margin for K1 (even l >= 202, x in [1/10, 1]).

Zero target imports. From P3c-0 (identities verified): for even l,
  K1 = N1 + Osc,  N1 = l(l+1) x^3 M1(x) + A1(x),  |Osc| <= int_0^1 |H| dp / (4 x l(l+1))   (|P_l| <= 1),
  M1 = int p^6 (-phi0)/s,  A1 = x^2 int p^4 [ -phi_g/s + (2 - x p^2) phi0/s^2 ],  s = 1 - x p^2,
  H  = Hg - H0 (printed two-IBP kernel, equal to d/dp[p s d/dp(F/p)] by P3c-0).
Every 1/s^k comes with (1-p)^k from phi's (1-p)^3, so each term is t(p) x^e r^k with r = (1-p)/s, and
  dr/dx = (1-p) p^2 / s^2 >= 0,   dr/dp = -[(1-x) + x(1-p)^2] / s^2 <= 0   (sympy-checked here),
so on a box [pa,pb] x [xa,xb], r lies in [r(pb, xa), r(pa, xb)] (with r(1, 1) := 1/2).
Polynomial ranges on p-panels come from exact Bernstein coefficients; all interval arithmetic is in Fractions.
If M1 > 0 on [x0, 1] then l(l+1) x^3 M1 grows and the Osc bound shrinks with l, so l = 202 is the worst case.
Panels whose margin is not positive are bisected in x (adaptive), up to a depth cap.
Run: PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 uv run --isolated --no-project --with python-flint==0.9.0 \
       --with mpmath --with sympy python p3c_t2_k1_margin.py
"""
import json
import time
from fractions import Fraction as Fr
from math import comb
from pathlib import Path

import sympy as sp

import p2b_e1_exact_layer as P2B
import p3a_repaired_exact_and_k1_rlow as P3A

HERE = Path(__file__).resolve().parent
p, x = sp.symbols("p x")
NP, NX, L_MIN, X0 = 256, 72, 202, Fr(1, 10)


def to_sym(cs):
    return sum(sp.Rational(c.numerator, c.denominator) * p**k for k, c in enumerate(cs))


def coeffs(expr):
    P = sp.Poly(sp.expand(expr), p)
    out = [Fr(0)] * (P.degree() + 1)
    for (k,), v in P.terms():
        out[k] = Fr(int(v.p), int(v.q))
    return out


def div1mp(expr, k):
    q, r = sp.div(sp.Poly(sp.expand(expr), p), sp.Poly((1 - p) ** k, p))
    assert r.is_zero, "not divisible by (1-p)^k"
    return q.as_expr()


def terms(name):
    """Return lists of (t_coeffs, e, k) for M1, A1 and H: integrand = sum t(p) x^e r^k."""
    c, d, _, _ = P3A.build(name)
    phg, ph0 = to_sym(P3A.phig_coeffs(c)), to_sym(P3A.phig_coeffs(d))
    Pg, P2 = sp.cancel(phg / p), p * ph0
    D = lambda f: sp.diff(f, p)
    M1 = [(coeffs(div1mp(p**6 * (-ph0), 1)), 0, 1)]
    A1 = [(coeffs(div1mp(-p**4 * phg, 1)), 2, 1), (coeffs(div1mp(2 * p**4 * ph0, 2)), 2, 2),
          (coeffs(div1mp(-p**6 * ph0, 2)), 3, 2)]
    H = [(coeffs(D(p * D(Pg))), 0, 0), (coeffs(div1mp(2 * D(p**2 * Pg), 1)), 1, 1),
         (coeffs(div1mp(4 * p**3 * Pg, 2)), 2, 2),
         (coeffs(div1mp(-D(p * D(P2)), 1)), 1, 1), (coeffs(div1mp(-2 * p**2 * D(P2), 2)), 2, 2),
         (coeffs(div1mp(-4 * D(p**2 * P2), 2)), 2, 2), (coeffs(div1mp(-16 * p**3 * P2, 3)), 3, 3)]
    # symbolic check: sum of H terms equals the P3c-0 kernel d/dp[p s d/dp(F/p)]
    s = 1 - x * p**2
    r = (1 - p) / s
    rebuilt = sum(sum(sp.Rational(v.numerator, v.denominator) * p**i for i, v in enumerate(t)) * x**e * r**k
                  for t, e, k in H)
    F = phg / s - x * p**2 * ph0 / s**2
    Hk = sp.diff(p * s * sp.diff(sp.cancel(F / p), p), p)
    assert sp.simplify(sp.together(rebuilt - Hk)) == 0
    return M1, A1, H


def monotone_lemma():
    r = (1 - p) / (1 - x * p**2)
    ok_x = sp.simplify(sp.diff(r, x) - (1 - p) * p**2 / (1 - x * p**2) ** 2) == 0
    ok_p = sp.simplify(sp.diff(r, p) + ((1 - x) + x * (1 - p) ** 2) / (1 - x * p**2) ** 2) == 0
    return bool(ok_x and ok_p)


def poly_range(cs, a, b):
    """Exact enclosure of a polynomial on [a, b] from its Bernstein coefficients."""
    n = len(cs) - 1
    h = b - a
    # coefficients of q(t) = P(a + h t)
    q = [Fr(0)] * (n + 1)
    for k, ck in enumerate(cs):
        if ck:
            for j in range(k + 1):
                q[j] += ck * comb(k, j) * a ** (k - j) * h**j
    bern = [sum((q[j] * Fr(comb(i, j), comb(n, j)) for j in range(i + 1)), Fr(0)) for i in range(n + 1)]
    return min(bern), max(bern)


def imul(A, B):
    v = (A[0] * B[0], A[0] * B[1], A[1] * B[0], A[1] * B[1])
    return min(v), max(v)


def r_at(pv, xv):
    if pv == 1 and xv == 1:
        return Fr(1, 2)
    return (1 - pv) / (1 - xv * pv * pv)


def box_sum(tlist, ranges, pa, pb, xa, xb):
    """Interval enclosure of sum t(p) x^e r^k on the box."""
    rlo, rhi = r_at(pb, xa), r_at(pa, xb)
    lo = hi = Fr(0)
    for idx, (t, e, k) in enumerate(tlist):
        T = ranges[idx]
        X = (xa**e, xb**e)
        R = (rlo**k, rhi**k)
        v = imul(imul(T, X), R)
        lo, hi = lo + v[0], hi + v[1]
    return lo, hi


def panel(name, tl, rng, xa, xb):
    hp = Fr(1, NP)
    M1lo = A1lo = Habs = Fr(0)
    M1, A1, H = tl
    for j in range(NP):
        pa, pb = j * hp, (j + 1) * hp
        m = box_sum(M1, rng["M1"][j], pa, pb, xa, xb)
        a = box_sum(A1, rng["A1"][j], pa, pb, xa, xb)
        h = box_sum(H, rng["H"][j], pa, pb, xa, xb)
        M1lo += m[0] * hp
        A1lo += a[0] * hp
        Habs += max(abs(h[0]), abs(h[1])) * hp
    LL = L_MIN * (L_MIN + 1)
    margin = LL * xa**3 * M1lo + A1lo - Habs / (4 * xa * LL) if M1lo > 0 else None
    return M1lo, A1lo, Habs, margin


def run_ray(name):
    tl = terms(name)
    hp = Fr(1, NP)
    rng = {key: [[poly_range(t, j * hp, (j + 1) * hp) for t, _, _ in lst] for j in range(NP)]
           for key, lst in zip(("M1", "A1", "H"), tl)}
    stack = [(X0 + (1 - X0) * Fr(i, NX), X0 + (1 - X0) * Fr(i + 1, NX), 0) for i in range(NX)]
    done, minm, minM1, maxdepth, failed = 0, None, None, 0, []
    while stack:
        xa, xb, dep = stack.pop()
        M1lo, A1lo, Habs, margin = panel(name, tl, rng, xa, xb)
        if margin is not None and margin > 0:
            done += 1
            minm = margin if minm is None else min(minm, margin)
            minM1 = M1lo if minM1 is None else min(minM1, M1lo)
            maxdepth = max(maxdepth, dep)
        elif dep < 6:
            mid = (xa + xb) / 2
            stack += [(xa, mid, dep + 1), (mid, xb, dep + 1)]
        else:
            failed.append([str(xa), str(xb)])
    return {"x_panels_certified": done, "max_bisection_depth": maxdepth, "failed_panels": failed,
            "min_margin_lb": float(minm) if minm is not None else None,
            "min_M1_lb": float(minM1) if minM1 is not None else None, "certified": not failed and minM1 > 0}


def main():
    t0 = time.time()
    tgt = json.loads(P2B.git_show("results/e2_allspin_certification.json"))["rays"]
    lemma = monotone_lemma()
    rays = {}
    for name in ("pi/2", "pi"):
        tr = time.time()
        r = run_ray(name)
        r["E2_ig1_min_margin"] = tgt[name]["T2"]["ig1_min_margin_on_x0_to_1"]
        r["E2_ig1_min_M1_over_x3_lb"] = tgt[name]["T2"]["ig1_min_M1_over_x3_lb"]
        r["sec"] = round(time.time() - tr, 1)
        rays[name] = r
        print(name, r, flush=True)
    out = {"schema": "wave25_XA1_ex2_audit_p3c_v1", "target_commit": P2B.TCOMMIT, "l_min": L_MIN, "x0": str(X0),
           "grid": {"p_panels": NP, "x_panels_initial": NX}, "monotone_r_lemma": lemma, "rays": rays,
           "elapsed_sec": round(time.time() - t0, 1),
           "P3c_pass": bool(lemma and all(v["certified"] for v in rays.values()))}
    (HERE / "p3c_results.json").write_text(json.dumps(out, indent=1, sort_keys=True, allow_nan=False) + "\n")
    print("P3c_pass", out["P3c_pass"], out["elapsed_sec"])


if __name__ == "__main__":
    main()
