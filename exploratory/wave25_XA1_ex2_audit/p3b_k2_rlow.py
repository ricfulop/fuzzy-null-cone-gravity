"""X-A1-Ex2 audit P3b: exact-rational K2 = Lambda[Ig2 - I02] R_low certificate on pi/2 and pi, all 2 <= l <= 200.

Zero target imports. With y = x p^2, J = P_{l-2}^{(0,4)}(1-2y) = 2F1(2-l, l+3; 1; y) and the (3.10) kernels (P2b),
the identities y/(1+y) = 1 - 1/(1+y), y^2/(1+y) = y - 1 + 1/(1+y), y(1+7y)/(1+y) = 7y - 6 + 6/(1+y) give exactly
  K2(l, x) = Poly_l(x) + S_l(x),
  Poly_l = int phi_g J + int phi0 y J + mu0 + l(l+1) int phi0 (y - 1) - int phi0 (7y - 6)      (exact fmpq poly in x)
  S_l(x) = int_0^1 w(p) / (1 + x p^2) dp,   w = -phi_g + (l(l+1) - 6) phi0.
S_l is replaced by its degree-N Taylor polynomial at x = 1/2. Its coefficients
  S^(n)(1/2)/n! = (-1)^n int w p^(2n) / (1 + p^2/2)^(n+1) dp
are exact rational combinations of 1, L = ln(3/2) and A = sqrt2 atan(1/sqrt2), via
  H(k, 0) = 1/(k+1),  H(k+2, j) = 2 H(k, j-1) - 2 H(k, j),  H(1, 1) = L,  H(1, j) = ((3/2)^(1-j) - 1)/(1-j),
  H(0, 1) = A,  H(0, j+1) = (2/3)^j / (2j) + (2j-1)/(2j) H(0, j),     H(k, j) = int_0^1 p^k (1 + p^2/2)^(-j) dp.
L and A are enclosed as python-flint arb balls (dps 400); midpoints are taken as exact dyadics. The Lagrange remainder
is bounded by 2^-(N+1) sum_k |w_k| / (k + 2N + 3) (since |d^n/dx^n (1+xp^2)^-1| <= n! p^(2n) for x >= 0). The
polynomial Poly + T_N - E, with E = remainder + sum_n rad_n 2^-n, is certified > 0 on [0, 1] by exact Bernstein
subdivision. Spot values are cross-checked against direct quadrature (p2c route) at sample (l, x).
Run: PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 uv run --isolated --no-project --with python-flint==0.9.0 \
       --with mpmath --with numpy --with sympy python p3b_k2_rlow.py [--pilot]
"""
import json
import sys
import time
from fractions import Fraction as Fr
from math import comb
from pathlib import Path

import flint
import mpmath as mp

import p2b_e1_exact_layer as P2B
import p3a_repaired_exact_and_k1_rlow as P3A

HERE = Path(__file__).resolve().parent
Q, QP = flint.fmpq, flint.fmpq_poly
N_TAYLOR = 110
mom = P2B.mom


def fq(f):
    return Q(f.numerator, f.denominator)


def H_table(kmax, jmax):
    """Exact triples (rational, coeff of L, coeff of A) for H(k, j), 0 <= k <= kmax, 0 <= j <= jmax."""
    H = {}
    for j in range(jmax + 1):
        if j == 0:
            H[(0, 0)], H[(1, 0)] = (Fr(1), Fr(0), Fr(0)), (Fr(1, 2), Fr(0), Fr(0))
        elif j == 1:
            H[(0, 1)], H[(1, 1)] = (Fr(0), Fr(0), Fr(1)), (Fr(0), Fr(1), Fr(0))
        else:
            r, a_l, a_a = H[(0, j - 1)]
            m = j - 1
            f = Fr(2 * m - 1, 2 * m)
            H[(0, j)] = (Fr(2, 3) ** m / (2 * m) + f * r, f * a_l, f * a_a)
            H[(1, j)] = ((Fr(3, 2) ** (1 - j) - 1) / (1 - j), Fr(0), Fr(0))
    for k in range(kmax + 1):
        H[(k, 0)] = (Fr(1, k + 1), Fr(0), Fr(0))
    for j in range(1, jmax + 1):
        for k in range(2, kmax + 1):
            a, b = H[(k - 2, j - 1)], H[(k - 2, j)]
            H[(k, j)] = tuple(2 * u - 2 * v for u, v in zip(a, b))
    return H


def taylor_coeffs(wpoly, H, N):
    """Exact triples t_n = (-1)^n sum_k w_k H(k + 2n, n + 1), n = 0..N."""
    out = []
    for n in range(N + 1):
        acc = [Fr(0)] * 3
        for k, wk in enumerate(wpoly):
            if wk:
                h = H[(k + 2 * n, n + 1)]
                for i in range(3):
                    acc[i] += wk * h[i]
        out.append(tuple(v * (-1) ** n for v in acc))
    return out


def iv_consts():
    flint.ctx.dps = 400
    return (flint.arb(3) / 2).log(), flint.arb(2).sqrt() * (1 / flint.arb(2).sqrt()).atan()


def _dy(man, exp):
    return Q(man) * (Q(2) ** exp if exp >= 0 else Q(1, 2 ** (-exp)))


def to_dyadic(ball):
    """Midpoint of an arb ball as an exact fmpq (dyadic) and its radius as an exact fmpq upper bound."""
    qm = _dy(*ball.mid().man_exp())
    r = ball.rad()
    qr = _dy(*r.man_exp()) if r != 0 else Q(0)
    return qm, qr


def phi(coefs):
    return P3A.phig_coeffs(coefs)


def poly_part(l, c, d):
    """Exact fmpq polynomial in x: int phi_g J + int phi0 y J + mu0 + l(l+1)(x psi2 - psi0) - 7 x psi2 + 6 psi0."""
    Mg = lambda n: fq(P3A.M(c, n))
    M0 = lambda n: fq(P3A.M(d, n))
    n = l - 2
    Jc = [Q(_poch(2 - l, j) * _poch(l + 3, j), _fact(j) ** 2) for j in range(n + 1)]
    co = [Q(0)] * (n + 3)
    for j, a in enumerate(Jc):
        co[j] += a * Mg(2 * j)
        co[j + 1] += a * M0(2 * j + 2)
    L = l * (l + 1)
    co[0] += Mg(0) - L * M0(0) + 6 * M0(0)
    co[1] += L * M0(2) - 7 * M0(2)
    return QP(co)


def _poch(a, j):
    r = 1
    for i in range(j):
        r *= a + i
    return r


def _fact(j):
    r = 1
    for i in range(2, j + 1):
        r *= i
    return r


def build_ray(name, N=N_TAYLOR):
    c, d, mu0, mu1 = P3A.build(name)
    phg, ph0 = phi(c), phi(d)
    H = H_table(len(phg) + 2 * N + 2, N + 2)
    tg = taylor_coeffs([-v for v in phg], H, N)
    t0 = taylor_coeffs(ph0, H, N)
    return {"c": c, "d": d, "mu0": mu0, "phg": phg, "ph0": ph0, "tg": tg, "t0": t0}


def k2_cert_poly(l, R, consts, N=N_TAYLOR):
    Liv, Aiv = consts
    s = l * (l + 1) - 6
    tq, radsum = [], Q(0)
    for n in range(N + 1):
        tr = tuple(a + s * b for a, b in zip(R["tg"][n], R["t0"][n]))
        val = flint.arb(fq(tr[0])) + flint.arb(fq(tr[1])) * Liv + flint.arb(fq(tr[2])) * Aiv
        qm, qr = to_dyadic(val)
        tq.append(qm)
        radsum += qr * Q(1, 2 ** n)
    w = [-a + s * b for a, b in zip(R["phg"], R["ph0"])]
    rem = Q(1, 2 ** (N + 1)) * sum((fq(abs(wk)) * Q(1, k + 2 * N + 3) for k, wk in enumerate(w) if wk), Q(0))
    # T_N(x) = sum t_n (x - 1/2)^n as an fmpq polynomial in x
    T = QP([0])
    shift = QP([Q(-1, 2), 1])
    for n in reversed(range(N + 1)):
        T = T * shift + tq[n]
    E = rem + radsum
    return poly_part(l, R["c"], R["d"]) + T - E, E


def spot_value(l, x, R):
    """Direct mpmath quadrature of K2 (dps 30) for a cross-check."""
    mp.mp.dps = 30
    xm = mp.mpf(x)
    pg = lambda p: sum(mp.mpf(v.numerator) / v.denominator * p**k for k, v in enumerate(R["phg"]))
    p0 = lambda p: sum(mp.mpf(v.numerator) / v.denominator * p**k for k, v in enumerate(R["ph0"]))

    def f(p):
        y = xm * p * p
        J = mp.jacobi(l - 2, 0, 4, 1 - 2 * y)
        return pg(p) * (J + y / (1 + y)) - p0(p) * (-l * (l + 1) * y * y / (1 + y) + y * (1 + 7 * y - (1 + y) * J) / (1 + y))
    return mp.quad(f, mp.linspace(0, 1, 9))


def main():
    pilot = "--pilot" in sys.argv
    t0 = time.time()
    consts = iv_consts()
    tgt = json.loads(P2B.git_show("results/e2_allspin_certification.json"))["rays"]
    out_rays, spot = {}, []
    for name in ("pi/2", "pi"):
        R = build_ray(name)
        tb = time.time()
        # cross-check the decomposition against direct quadrature
        for l, x in ((2, "0.3"), (17, "0.85"), (60, "1"), (200, "0.42")):
            p, E = k2_cert_poly(l, R, consts)
            v_cert = float(p(Q(*_frac(x)))) + float(E)
            v_quad = float(spot_value(l, x, R))
            spot.append({"ray": name, "l": l, "x": x, "poly_plus_T": v_cert, "quad": v_quad,
                         "abs_diff": abs(v_cert - v_quad), "E": float(E)})
        ls = (2, 3, 100, 199, 200) if pilot else range(2, 201)
        leaves, minlb, fails, maxE = 0, None, [], Q(0)
        for l in ls:
            p, E = k2_cert_poly(l, R, consts)
            maxE = max(maxE, E)
            r = P3A.certify(p)
            if r is None:
                fails.append(l)
                continue
            leaves += r[0]
            minlb = r[1] if minlb is None else min(minlb, r[1])
            if pilot:
                print(name, l, p.degree(), r, float(E), round(time.time() - tb, 1), flush=True)
        out_rays[name] = {"l_range": [min(ls), max(ls)], "l_count": len(list(ls)), "all_certified": not fails,
                          "failed_l": fails, "bernstein_leaves": leaves,
                          "min_leaf_coeff_lb_after_E": float(minlb) if minlb is not None else None,
                          "max_error_budget_E": float(maxE), "E2_ig2_min_lb": tgt[name]["R_low"]["ig2_min_lb"],
                          "sec": round(time.time() - tb, 1)}
        print(name, out_rays[name], flush=True)
    spot_ok = all(s["abs_diff"] < 1e-20 for s in spot)
    p3b_pass = (not pilot) and spot_ok and all(v["all_certified"] and v["l_count"] == 199 for v in out_rays.values())
    res = {"schema": "wave25_XA1_ex2_audit_p3b_v1", "target_commit": P2B.TCOMMIT, "taylor_degree": N_TAYLOR,
           "taylor_center": "1/2", "consts_dps": 400, "spot_checks": spot, "spot_ok": spot_ok, "rays": out_rays,
           "elapsed_sec": round(time.time() - t0, 1), "P3b_pass": bool(p3b_pass)}
    if not pilot:
        (HERE / "p3b_results.json").write_text(json.dumps(res, indent=1, sort_keys=True, allow_nan=False) + "\n")
    print(json.dumps(spot, indent=0)[:1500])
    print("P3b_pass", p3b_pass, res["elapsed_sec"])


def _frac(s):
    f = Fr(s)
    return f.numerator, f.denominator


if __name__ == "__main__":
    main()
