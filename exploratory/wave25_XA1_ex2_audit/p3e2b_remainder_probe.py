"""X-A1-Ex2 audit P3e-2b (NUMERICAL grade): probe E2's T3 remainder claim on the residual box left by P3e-1.

E2's T3 inequality (certify_ex2_allspin.py, compute_rigorous_K4_and_growth / certify_T3_1D_band), with
b = 2 nu arcsin(sqrt x), nu = l + 1/2, lam = 1/nu^2:
    K_s(l, x) >= A(b) + B_s(b) lam + (c6 b^6 + c4 b^4 - K_tot b^(3/2)) lam^2,
    A = int phi_g J0(b p) dp,  B_s = int W_s J0(b p) dp  (W_s from E2's get_W_tot_polys formula, rebuilt here).
Equivalently R := [A + B_s lam - K_s] / lam^2 + c6 b^6 + c4 b^4 <= K_tot b^(3/2). This script evaluates K_s by composite
Gauss-Legendre (80-digit arb, python-flint arb Legendre/Jacobi values) on the residual box b^2 < 42 nu (P3e-1 seam,
@krypton #4713) for several spins, and reports R / b^(3/2) against E2's K_tot. It is a soundness probe, not a proof.
Caveats: K_rad covers arb rounding only, not Gauss truncation; where arb Jacobi balls blow up (K2, b >~ 90) the
node value comes from mpmath jacobi at dps 60 as a point value (spot-checked against dps 250: |diff| <= 2.3e-63).
Run: PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 uv run --isolated --no-project --with python-flint==0.9.0 \
       --with mpmath --with sympy --with numpy python p3e2b_remainder_probe.py
"""
import json
import time
from fractions import Fraction as Fr
from pathlib import Path

import flint
import mpmath as mp
import sympy as sp

import p2b_e1_exact_layer as P2B
import p3a_repaired_exact_and_k1_rlow as P3A

HERE = Path(__file__).resolve().parent
p = sp.symbols("p")
GL = 20
FALLBACK = [0]


def W_polys(phig, phi0):
    """E2's W_s^tot, rebuilt from its printed formula (lines 556-572) with sympy."""
    g = sum(sp.Rational(v.numerator, v.denominator) * p**k for k, v in enumerate(phig))
    z = sum(sp.Rational(v.numerator, v.denominator) * p**k for k, v in enumerate(phi0))
    D = lambda f: sp.diff(f, p)
    bop0 = D(p * D(p * z))
    out = {}
    for s, m_s, c0, sg in ((1, 5, sp.Rational(1, 12), sp.Rational(1, 4)), (2, 11, sp.Rational(-47, 12), sp.Rational(-1, 4))):
        phi_s1 = sp.expand(D(g) * (p / 6 - p**3 / 6) + g * (sp.Rational(1, 6) + sp.Rational(m_s, 6) * p**2))
        gg = sp.cancel(phi_s1 / p)
        out[s] = sp.expand(-D(p * D(gg)) / 4 - c0 / 2 * D(p * g) + sg * bop0)
    return out


def gauss_nodes(n):
    mp.mp.dps = 45
    xs, ws = [], []
    for k in range(1, n + 1):
        r = mp.cos(mp.pi * (k - mp.mpf(1) / 4) / (n + mp.mpf(1) / 2))
        for _ in range(60):
            p0, p1 = mp.mpf(1), r
            for j in range(2, n + 1):
                p0, p1 = p1, ((2 * j - 1) * r * p1 - (j - 1) * p0) / j
            dp = n * (r * p1 - p0) / (r * r - 1)
            dr = p1 / dp
            r -= dr
            if abs(dr) < mp.mpf(10) ** -42:
                break
        xs.append(r)
        ws.append(2 / ((1 - r * r) * dp * dp))
    return xs, ws


def composite(f, npieces, nodes):
    xs, ws = nodes
    tot = flint.arb(0)
    h = flint.arb(1) / npieces
    for i in range(npieces):
        a = h * i
        for xv, wv in zip(xs, ws):
            pv = a + h * (1 + flint.arb(str(xv))) / 2
            tot += f(pv) * flint.arb(str(wv)) * h / 2
    return tot


def jac04(n, t):
    """P_n^(0,4)(t) by the standard three-term recurrence (as in p2c jacobi04_rec), in arb."""
    a, b = 0, 4
    p0, p1 = flint.arb(1), (a + 1) + (a + b + 2) * (t - 1) / 2
    if n == 0:
        return p0
    for k in range(1, n):
        s_ = 2 * k + a + b
        c0 = 2 * (k + 1) * (k + a + b + 1) * s_
        c1 = (s_ + 1) * ((s_ + 2) * s_ * t + a * a - b * b)
        c2 = 2 * (k + a) * (k + b) * (s_ + 2)
        p0, p1 = p1, (c1 * p1 - c2 * p0) / c0
    return p1


def K_value(s, l, xq, phig, phi0, npieces, nodes):
    pg = lambda q: sum(flint.arb(v.numerator) / v.denominator * q**k for k, v in enumerate(phig))
    p0 = lambda q: sum(flint.arb(v.numerator) / v.denominator * q**k for k, v in enumerate(phi0))

    def f(q):
        y = xq * q * q
        t = 1 - 2 * y
        if s == 1:
            P = t.legendre_p(l)
            return pg(q) * (P - y) / (1 - y) - p0(q) * (l * (l + 1) * y * y / (1 - y) - y * (1 - P) / (1 - y) ** 2)
        J = t.jacobi_p(l - 2, 0, 4)
        if J.rad() > flint.arb("1e-45"):                    # arb's jacobi_p can cancel badly; try the recurrence
            J2 = jac04(l - 2, t)                             # (its balls inflate near t = 1): keep the tighter
            J = J2 if J2.rad() < J.rad() else J
        if J.rad() > flint.arb("1e-45"):                    # last resort (numerical): mpmath hyp2f1 with its own
            mp.mp.dps = 60                                   # cancellation-adaptive precision; ball radius dropped
            J = flint.arb(mp.nstr(mp.jacobi(l - 2, 0, 4, mp.mpf(t.mid().str(70, radius=False))), 60))
            FALLBACK[0] += 1
        return pg(q) * (J + y / (1 + y)) - p0(q) * (-l * (l + 1) * y * y / (1 + y) + y * (1 + 7 * y - (1 + y) * J) / (1 + y))
    return composite(f, npieces, nodes)


def J0_transform(poly_expr, b, npieces, nodes):
    cs = sp.Poly(poly_expr, p).all_coeffs()[::-1]
    return composite(lambda q: sum(flint.arb(int(c.p)) / int(c.q) * q**k for k, c in enumerate(cs)) * (b * q).bessel_j(0),
                     npieces, nodes)


def main():
    t0 = time.time()
    nodes = gauss_nodes(GL)
    flint.ctx.dps = 80                 # arb jacobi_p loses ~40 digits near t = 1 at l ~ 2000
    tgt = json.loads(P2B.git_show("results/e2_allspin_certification.json"))["rays"]
    rows, summary = [], {}
    for name in ("pi/2", "pi"):
        c, d, _, _ = P3A.build(name)
        phig, phi0 = P3A.phig_coeffs(c), P3A.phig_coeffs(d)
        W = W_polys(phig, phi0)
        gexpr = sum(sp.Rational(v.numerator, v.denominator) * p**k for k, v in enumerate(phig))
        for s, ch in ((1, "ig1"), (2, "ig2")):
            k4 = tgt[name]["T3"][ch]["K4_and_growth"]
            c6, c4, Ktot = k4["c6_lb"], k4["c4_lb"], k4["K_tot_ub"]
            worst = float("-inf")
            for l0 in (201, 401, 1001, 2001):
                l = l0 + (1 if s == 1 else 0)
                nu = flint.arb(l) + flint.arb(1) / 2
                bmax = float((42 * nu).sqrt()) * 0.99
                for bf in (0.5, 2.0, 5.0, 10.0, 20.0, 40.0, bmax):
                    if bf > bmax:
                        continue
                    b = flint.arb(str(bf))
                    xq = ((b / (2 * nu)).sin()) ** 2
                    npc = 24 + int(bf * 1.5)
                    FALLBACK[0] = 0
                    K = K_value(s, l, xq, phig, phi0, npc, nodes)
                    dps_used = 80
                    while K.rad() > flint.arb("1e-30") and dps_used < 160:   # arb jacobi_p cancellation: retry
                        dps_used *= 2
                        flint.ctx.dps = dps_used
                        K = K_value(s, l, xq, phig, phi0, npc, nodes)
                    flint.ctx.dps = 80
                    assert K.rad() < flint.arb("1e-30"), (name, ch, l, bf)
                    A = J0_transform(gexpr, b, npc, nodes)
                    B = J0_transform(W[s], b, npc, nodes)
                    lam = 1 / (nu * nu)
                    R = (A + B * lam - K) / (lam * lam) + c6 * b**6 + c4 * b**4
                    ratio = float((R / b ** flint.arb(1.5)).mid())
                    worst = max(worst, ratio)
                    rows.append({"ray": name, "ch": ch, "l": l, "b": bf, "x": float(xq.mid()), "K": float(K.mid()), "K_rad": float(K.rad()), "dps": dps_used, "mp_jacobi_fallback_nodes": FALLBACK[0],
                                 "A_plus_Blam": float((A + B * lam).mid()), "R_over_b32": ratio, "E2_K_tot": Ktot})
                    print(rows[-1], flush=True)
            summary[f"{name}:{ch}"] = {"max_R_over_b32": worst, "E2_K_tot": Ktot, "within": worst <= Ktot}
    out = {"schema": "wave25_XA1_ex2_audit_p3e2b_probe_v1", "grade": "NUMERICAL", "target_commit": P2B.TCOMMIT,
           "box": "b^2 < 42 nu (0.99 b_max)", "rows": rows, "summary": summary, "elapsed_sec": round(time.time() - t0, 1)}
    (HERE / "p3e2b_probe_results.json").write_text(json.dumps(out, indent=1, sort_keys=True, allow_nan=False) + "\n")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
