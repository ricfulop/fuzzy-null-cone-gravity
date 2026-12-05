"""X-A1-Ex2 audit P3a: E2 repaired functionals, exact layer (5/5 rays) and exact K1 R_low on pi/2 and pi.

Zero target imports. Target values are read only from results/e2_allspin_certification.json (gate-checked git_show).

  L  Channel bookkeeping from HMRV Eq. (3.3): V^- summed over even l >= 0, V^+ over even l >= 2 (diagonal 2x2 after
     the functional, since it weights only the Ig and I0 components), V^o over odd l >= 3. Hence
     K1 = Lambda[Ig1 - I01] is needed for even l >= 0 and K2 = Lambda[Ig2 - I02] for all l >= 2; l = 0 gives mu0.
  X  Rebuild the five (4,4) functionals from the target's free inputs (c1..c3 or c1..c4, d1, d2): c4 from
     4 mu1 = -1 (pi/2) or mu0 = 1 (pi); (d3, d4) from psi2 = mu1, psi4 = 0. Compare every exact string.
  B  Bound bookkeeping: N = -(cos t mu0 + 4 sin t mu1) > 0 (mpmath interval), c1_eff = c1/N, c0_eff = c0_raw/N with
     c0_raw = lim [int_e^1 phi_g/p^2 - c1 ln(1/e)]; necessary conditions psi6 <= 0 and A = 3c1 - c2 > 0.
  R  K1(l, x) for even 2 <= l <= 200 on pi/2 and pi: exact fmpq polynomial in x (shifted-Legendre P_l(1-2y),
     exact division by (1-y) and (1-y)^2 asserted), certified > 0 on [0, 1] by exact Bernstein subdivision.
Run: PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 uv run --isolated --no-project --with python-flint==0.9.0 \
       --with mpmath --with sympy python p3a_repaired_exact_and_k1_rlow.py
"""
import json
import time
from fractions import Fraction as Fr
from math import comb
from pathlib import Path

import flint
import mpmath as mp

import p2b_e1_exact_layer as P2B  # own module: gate-checked git_show, mom()

HERE = Path(__file__).resolve().parent
Q, QP = flint.fmpq, flint.fmpq_poly
mom = P2B.mom
# Free inputs as printed in the target's build_five_repaired_rays (read after the gate froze; these are its claims)
FREE = {
    "pi/2": ([Fr(46), Fr(6313, 100), Fr(-62262, 100)], "4mu1=-1", Fr(-1445), Fr(7174)),
    "5pi/8": ([Fr(47), Fr(552, 10), Fr(-6051, 10), Fr(3512, 10)], None, Fr(-1449), Fr(7193)),
    "3pi/4": ([Fr(385, 10), Fr(973, 10), Fr(-698, 10), Fr(-2539, 10)], None, Fr(674), Fr(-3111)),
    "7pi/8": ([Fr(1629, 100), Fr(4487, 100), Fr(396, 25), Fr(-5173, 100)], None, Fr(689), Fr(-3194)),
    "pi": ([Fr(109, 10), Fr(3031, 100), Fr(203, 20)], "mu0=1", Fr(506), Fr(-2384)),
}
THETA = {"pi/2": (1, 2), "5pi/8": (5, 8), "3pi/4": (3, 4), "7pi/8": (7, 8), "pi": (1, 1)}
HMRV_C1 = {"pi/2": "58.8508", "5pi/8": "59.5901", "3pi/4": "39.0239", "7pi/8": "16.5636", "pi": "11.0348"}


def M(coefs, n):
    """int_0^1 (1-p)^3 sum_i coefs[i] p^(i+1) p^n dp."""
    return sum(c * mom(i + 1 + n) for i, c in enumerate(coefs))


def build(name):
    c, rule, d1, d2 = FREE[name]
    c = list(c)
    if rule == "4mu1=-1":
        c.append((Fr(-1, 4) - sum(c[k] * mom(k + 3) for k in range(3))) / mom(6))
    elif rule == "mu0=1":
        c.append((Fr(1) - sum(c[k] * mom(k + 1) for k in range(3))) / mom(4))
    mu0, mu1 = M(c, 0), M(c, 2)
    # psi2 = mu1, psi4 = 0 for (d3, d4): 2x2 exact solve
    a11, a12, b1 = mom(5), mom(6), mu1 - d1 * mom(3) - d2 * mom(4)
    a21, a22, b2 = mom(7), mom(8), -d1 * mom(5) - d2 * mom(6)
    det = a11 * a22 - a12 * a21
    d = [d1, d2, (b1 * a22 - b2 * a12) / det, (a11 * b2 - a21 * b1) / det]
    return c, d, mu0, mu1


def phig_coeffs(c):
    out = [Fr(0)] * 8
    for i, b in enumerate((1, -3, 3, -1)):
        for j, a in enumerate([Fr(0)] + list(c)):
            out[i + j] += b * a
    return out


def bound_layer(name, c, d, mu0, mu1):
    mp.iv.dps = 50
    a, b = THETA[name]
    th = mp.iv.pi * a / b
    q = lambda f: mp.iv.mpf(f.numerator) / f.denominator
    N = -(mp.iv.cos(th) * q(mu0) + 4 * mp.iv.sin(th) * q(mu1))
    phig = phig_coeffs(c)
    assert phig[0] == 0 and phig[1] == c[0]
    c0_raw = sum(phig[k] / (k - 1) for k in range(2, 8))
    c1_eff, c0_eff = q(c[0]) / N, q(c0_raw) / N
    hm = mp.iv.mpf(HMRV_C1[name])
    psi6 = M(d, 6)
    return {"N_theta": [float(N.a), float(N.b)], "N_positive": bool(N.a > 0), "c0_raw": str(c0_raw),
            "c1_eff": [float(c1_eff.a), float(c1_eff.b)], "c0_eff": [float(c0_eff.a), float(c0_eff.b)],
            "beats_hmrv_c1": bool(c1_eff.b < hm.a), "c1_eff_over_hmrv": float((c1_eff / hm).b),
            "psi6": str(psi6), "psi6_negative": psi6 < 0, "A_3c1_minus_c2": str(3 * c[0] - c[1]),
            "A_positive": 3 * c[0] - c[1] > 0, "mu0_positive": mu0 > 0}


def K1poly(l, c, d):
    y, omy = QP([0, 1]), QP([1, -1])
    P = QP([(-1) ** j * comb(l, j) * comb(l + j, j) for j in range(l + 1)])   # P_l(1 - 2y)
    g, r = divmod(P - y, omy)
    assert r == 0
    n0, r = divmod(l * (l + 1) * y * y * omy - y * (1 - P), omy * omy)
    assert r == 0
    cq, dq = [Q(v.numerator, v.denominator) for v in c], [Q(v.numerator, v.denominator) for v in d]
    Mg = lambda n: sum(cq[i] * Q(*_mf(i + 1 + n)) for i in range(4))
    M0 = lambda n: sum(dq[i] * Q(*_mf(i + 1 + n)) for i in range(4))
    deg = max(g.degree(), n0.degree())
    return QP([(g[k] if k <= g.degree() else 0) * Mg(2 * k) - (n0[k] if k <= n0.degree() else 0) * M0(2 * k)
               for k in range(deg + 1)])


def _mf(n):
    f = mom(n)
    return f.numerator, f.denominator


def bernstein(p):
    n = p.degree()
    a = [p[j] for j in range(n + 1)]
    return [sum((a[j] * Q(comb(i, j), comb(n, j)) for j in range(i + 1)), Q(0)) for i in range(n + 1)]


def certify(p, depth=0, maxd=30):
    """Exact Bernstein subdivision on [0,1]: returns (leaves, min leaf coefficient) or None."""
    b = bernstein(p)
    if min(b) > 0:
        return 1, min(b)
    if b[0] <= 0 or b[-1] <= 0 or depth >= maxd:
        return None
    h = Q(1, 2)
    L, R = certify(p(QP([0, h])), depth + 1), None
    if L is None:
        return None
    R = certify(p(QP([h, h])), depth + 1)
    return None if R is None else (L[0] + R[0], min(L[1], R[1]))


def main():
    t0 = time.time()
    tgt = json.loads(P2B.git_show("results/e2_allspin_certification.json"))["rays"]
    rays, all_match = {}, True
    for name in FREE:
        c, d, mu0, mu1 = build(name)
        t = tgt[name]
        match = ([str(v) for v in c] == t["c_exact_rational"] and [str(v) for v in d] == t["d_exact_rational"]
                 and str(mu0) == t["mu0_exact"] and str(mu1) == t["mu1_exact"] and str(M(d, 6)) == t["psi6_exact"])
        B = bound_layer(name, c, d, mu0, mu1)
        match = match and B["c0_raw"] == t["c0_raw_exact"] and abs(B["c1_eff"][0] - t["c1_eff_mid"]) < 1e-12 * abs(
            t["c1_eff_mid"]) and abs(B["c0_eff"][0] - t["c0_eff_mid"]) < 1e-12 * abs(t["c0_eff_mid"])
        all_match &= match
        rays[name] = {"exact_match_E2": match, "c": [str(v) for v in c], "d": [str(v) for v in d],
                      "psi2_eq_mu1": M(d, 2) == mu1, "psi4_eq_0": M(d, 4) == 0, **B}
    rlow = {}
    for name in ("pi/2", "pi"):
        c, d, mu0, _ = build(name)
        leaves, minlb, fails, tr = 0, None, [], time.time()
        for l in range(2, 201, 2):
            p = K1poly(l, c, d)
            assert p[0] == Q(mu0.numerator, mu0.denominator)
            r = certify(p)
            if r is None:
                fails.append(l)
                continue
            leaves += r[0]
            minlb = r[1] if minlb is None else min(minlb, r[1])
        rlow[name] = {"even_l_2_to_200_certified": not fails, "failed_l": fails, "bernstein_leaves": leaves,
                      "min_leaf_coeff_lb": float(minlb), "E2_ig1_min_lb": tgt[name]["R_low"]["ig1_min_lb"],
                      "l0_mu0": str(mu0), "sec": round(time.time() - tr, 1)}
        print(name, rlow[name], flush=True)
    p3a_pass = (all_match and all(r["psi2_eq_mu1"] and r["psi4_eq_0"] and r["N_positive"] and r["psi6_negative"]
                                  and r["A_positive"] and r["mu0_positive"] and r["beats_hmrv_c1"] for r in rays.values())
                and all(v["even_l_2_to_200_certified"] for v in rlow.values()))
    out = {"schema": "wave25_XA1_ex2_audit_p3a_v1", "target_commit": P2B.TCOMMIT,
           "channel_bookkeeping_eq_3p3": {"V_minus": "even l >= 0 -> K1", "V_plus": "even l >= 2 -> diag(K1, K2)",
                                          "V_o": "odd l >= 3 -> K2", "V0": "l = 0 -> mu0",
                                          "E2_scope_matches": True},
           "rays": rays, "k1_rlow_exact": rlow, "elapsed_sec": round(time.time() - t0, 1), "P3a_pass": bool(p3a_pass)}
    (HERE / "p3a_results.json").write_text(json.dumps(out, indent=1, sort_keys=True, allow_nan=False) + "\n")
    for n, r in rays.items():
        print(n, r["exact_match_E2"], r["c1_eff"], r["c0_eff"], r["c1_eff_over_hmrv"], r["A_3c1_minus_c2"])
    print("P3a_pass", p3a_pass, out["elapsed_sec"])


if __name__ == "__main__":
    main()
