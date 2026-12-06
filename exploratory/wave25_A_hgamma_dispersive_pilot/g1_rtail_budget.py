"""R_tail proof-plan budget (NUMERICAL sizing, no certificate), c1 = 28.01, open region l > 200, x < 0.1214.

Decomposition (M = 1, x = (b/(2l+1))^2, y = p^2 x, nu = l + 1/2):
  Ig1:  Lambda1 = int phi (P_l(1-2y) - y)/(1-y) = C_inf(b) + A1(x) + R1,   A1 = -int phi y/(1-y) = -sum_{j>=2} mu_j x^j
  Ig2:  Lambda2 = int phi (F_l(y) + y/(1+y))    = C_inf(b) + A2(x) + R2,   A2 =  int phi y/(1+y) = sum_{j>=2} (-1)^(j+1) mu_j x^j
  (mu_1 = 0 by G0b.)  Lemma A (Ig1): A1 >= |mu_2| x^2.  @vertex 442bddf (Ig2): A2 >= (|mu_2| - |mu_3| x) x^2.
Plan: prove |R_i| <= K_i(b)/nu^2 uniformly in l > 200.  Then Lambda_i >= C_inf - K t + q t^2 with t = 1/nu^2,
q = c_i b^4/16, c1 = |mu_2|, c2 = |mu_2| - 0.1214 |mu_3|, on t in (0, t_max(b)], t_max = min(1/200.5^2, 4*0.1214/b^2)
(the large-x part x >= 0.1214 is @vertex's theorem).  Positivity for all such t iff K < K_req(b) where
  K_req = min_{0<t<=t_max} (C_inf/t + q t)  = 2 sqrt(C_inf q) if sqrt(C_inf/q) <= t_max, else C_inf/t_max + q t_max.
This script measures K_num = nu^2 |R_i| on sampled (l, b) with float64 Gauss-Legendre and reports K_num/K_req.
Ratio << 1 everywhere => the plan has slack; it does not certify anything.  Output g1_rtail_budget_28.01.json.
"""
import json
import sys
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np
from scipy.special import eval_jacobi, eval_legendre, roots_legendre

import c_inf_closed as ci
import g1_exact_ig1 as ig1

X_GAP = 0.1214


def phi(c1, p):
    return (1 - p) ** 3 * (c1 * p + (2100 - 51 * c1) / 8 * p**2 + 63 * (c1 - 60) / 8 * p**3)


def run(c1s="28.01", ells=(202, 600, 2000), step=0.5):
    mp.mp.dps = 30
    c1 = float(c1s)
    mu = ig1.moments(Fr(c1s), 4)
    m2, m3 = abs(float(mu[2])), abs(float(mu[3]))
    cc = {"Ig1": m2, "Ig2": m2 - X_GAP * m3}
    cinf_cache = {}
    rows = []
    worst = {"Ig1": None, "Ig2": None}
    for l in ells:
        nu = l + 0.5
        t, w = roots_legendre(l + 64)
        p, w = (t + 1) / 2, w / 2
        ph = phi(c1, p) * w
        bmax = np.sqrt(X_GAP) * (2 * l + 1)
        for b in np.arange(step, bmax, step):
            b = round(float(b), 6)
            if b not in cinf_cache:
                cinf_cache[b] = float(ci.c_inf(c1s, mp.mpf(str(b))))
            C = cinf_cache[b]
            x = (b / (2 * l + 1)) ** 2
            y = p * p * x
            lam1 = np.dot(ph, (eval_legendre(l, 1 - 2 * y) - y) / (1 - y))
            lam2 = np.dot(ph, eval_jacobi(l - 2, 0, 4, 1 - 2 * y) + y / (1 + y))
            A1 = -np.dot(ph, y / (1 - y))
            A2 = np.dot(ph, y / (1 + y))
            tmax = min(1 / 200.5**2, 4 * X_GAP / b**2)
            for name, lam, A in (("Ig1", lam1, A1), ("Ig2", lam2, A2)):
                q = cc[name] * b**4 / 16
                ts = np.sqrt(C / q) if C > 0 else 0.0
                kreq = 2 * np.sqrt(C * q) if ts <= tmax else C / tmax + q * tmax
                knum = nu**2 * abs(lam - C - A)
                r = {"l": l, "b": b, "kernel": name, "C_inf": C, "K_num": float(knum), "K_req": float(kreq),
                     "ratio": float(knum / kreq), "Lambda": float(lam)}
                if worst[name] is None or r["ratio"] > worst[name]["ratio"]:
                    worst[name] = r
                rows.append(r)
        print(l, {k: (v["ratio"], v["b"], v["l"]) for k, v in worst.items()}, flush=True)
    by_l = {}
    for r in rows:
        k = f'{r["kernel"]}|{r["l"]}'
        if k not in by_l or r["ratio"] > by_l[k]["ratio"]:
            by_l[k] = r
    return {"label": "NUMERICAL sizing of the R_tail proof plan (no certificate)", "c1": c1s, "x_gap": X_GAP,
            "c_coeffs": cc, "ells": list(ells), "b_step": step, "n_points": len(rows),
            "worst": worst, "worst_by_kernel_l": by_l,
            "min_Lambda": {k: min(r["Lambda"] for r in rows if r["kernel"] == k) for k in ("Ig1", "Ig2")}}


if __name__ == "__main__":
    c1s = sys.argv[1] if len(sys.argv) > 1 else "28.01"
    out = run(c1s)
    with open(f"g1_rtail_budget_{c1s}.json", "w") as fh:
        json.dump(out, fh, indent=2, allow_nan=False)
    print(json.dumps(out["worst"], indent=1))
