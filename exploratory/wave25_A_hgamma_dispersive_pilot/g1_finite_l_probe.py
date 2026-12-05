"""NUMERICAL probe (no certificate): finite-spin functional vs its l = infinity limit at fixed impact parameter.

For spin l and b, x = (b/(2l+1))^2 (so P_l(1 - 2 p^2 x) ~ J0(b p)), M = 1:
  m^4 Lambda1[Ig1](l, b) = int_0^1 phi(p) (P_l(1-2y) - y)/(1-y) dp,           y = p^2 x  (even l: exact polynomial)
  m^4 Lambda1[Ig2](l, b) = int_0^1 phi(p) (P^{(0,4)}_{l-2}(1-2y) + y/(1+y)) dp  (2F1(2-l,l+3;1;y) = Jacobi)
Gauss-Legendre with N = l + 64 nodes (exact for the Ig1 polynomial; Ig2's y/(1+y) is entire on [0,1]).
Compares with C_inf(b) (closed form, mpmath) on a dense b grid (step 0.01) over the trough window where C_inf
is smallest, and reports nu^2 (Lambda - C_inf), nu = l + 1/2: the size of the finite-l budget a rigorous
R_tail bound must absorb.  Purpose: quantify @vertex F-R2-01 (C2 < 0) at c1 = 28.01.  Output g1_finite_l_probe.json.
"""
import json
import sys

import mpmath as mp
import numpy as np
from scipy.special import eval_jacobi, eval_legendre, roots_legendre

import c_inf_closed as ci


def phi(c1, p):
    return (1 - p) ** 3 * (c1 * p + (2100 - 51 * c1) / 8 * p**2 + 63 * (c1 - 60) / 8 * p**3)


def lam(c1, l, bs):
    t, w = roots_legendre(l + 64)
    p, w = (t + 1) / 2, w / 2
    ph = phi(c1, p) * w
    out1, out2 = np.empty(len(bs)), np.empty(len(bs))
    for i, b in enumerate(bs):
        x = (b / (2 * l + 1)) ** 2
        y = p * p * x
        out1[i] = np.dot(ph, (eval_legendre(l, 1 - 2 * y) - y) / (1 - y))
        out2[i] = np.dot(ph, eval_jacobi(l - 2, 0, 4, 1 - 2 * y) + y / (1 + y))
    return out1, out2


def main(c1s="28.01", lo=280.0, hi=330.0, step=0.01, ells=(202, 300, 500, 1000, 2000)):
    mp.mp.dps = 30
    c1 = float(c1s)
    bs = np.round(np.arange(lo, hi + step / 2, step), 6)
    cinf = np.array([float(ci.c_inf(c1s, mp.mpf(str(b)))) for b in bs])
    res = {"label": "NUMERICAL (float64 Gauss-Legendre, no certificate)", "c1": c1s, "b_window": [lo, hi],
           "b_step": step, "C_inf_min": float(cinf.min()), "C_inf_argmin_b": float(bs[cinf.argmin()]), "rows": []}
    for l in ells:
        if l % 2:
            raise ValueError("even l only (Ig1 polynomial identity)")
        a1, a2 = lam(c1, l, bs)
        nu2 = (l + 0.5) ** 2
        row = {"l": l}
        for name, a in (("Ig1", a1), ("Ig2", a2)):
            d = nu2 * (a - cinf)
            row[name] = {"min_value": float(a.min()), "argmin_b": float(bs[a.argmin()]),
                         "min_nu2_diff": float(d.min()), "max_nu2_diff": float(d.max()),
                         "argmin_nu2_diff_b": float(bs[d.argmin()]), "all_positive": bool((a > 0).all())}
        res["rows"].append(row)
        print(json.dumps(row), flush=True)
    return res


def c2_fit(c1s, bs=(289.75, 308.6165, 327.47), ells=(1000, 2000, 4000, 8000)):
    """Fit Lambda - C_inf = C2/nu^2 + C4/nu^4 (+ C6/nu^6) at fixed b.  C4 is compared with the closed form
    |mu_4| b^4/16, mu_4 = (c1-126)/2772 (@vertex F-R2-01).  C2 is only bounded in size: the 2- and 3-term fits
    disagree in sign at float64 precision, so we report max |C2| over both fits and the implied worst overshoot
    max_nu (-C2/nu^2 - C4/nu^4) <= C2^2/(4 C4)."""
    mp.mp.dps = 30
    rows = []
    nu = [l + 0.5 for l in ells]
    for b in bs:
        C = float(ci.c_inf(c1s, mp.mpf(str(b))))
        diffs = [np.array(lam(float(c1s), l, np.array([b]))).ravel() - C for l in ells]
        for k, name in ((0, "Ig1"), (1, "Ig2")):
            y = np.array([d[k] for d in diffs])
            c3 = np.linalg.solve(np.array([[v**-2, v**-4, v**-6] for v in nu[1:]]), y[1:])
            c2t = np.linalg.solve(np.array([[v**-2, v**-4] for v in nu[2:]]), y[2:])
            c4_pred = abs((float(c1s) - 126) / 2772) * b**4 / 16
            c2max = max(abs(c3[0]), abs(c2t[0]))
            rows.append({"b": b, "kernel": name, "C_inf": C, "C2_fit3": float(c3[0]), "C2_fit2": float(c2t[0]),
                         "C4_fit3": float(c3[1]), "C4_closed_form": c4_pred,
                         "C4_rel_err": float(abs(c3[1] - c4_pred) / c4_pred), "C2_abs_max": float(c2max),
                         "worst_overshoot_bound": float(c2max**2 / (4 * c4_pred)),
                         "C_inf_over_overshoot": float(C / (c2max**2 / (4 * c4_pred)))})
            print(json.dumps(rows[-1]), flush=True)
    return rows


if __name__ == "__main__":
    c1s = sys.argv[1] if len(sys.argv) > 1 else "28.01"
    if "--fit-only" in sys.argv:
        prev = json.loads(open(f"g1_finite_l_probe_{c1s}.json").read())
        prev["c2_fit"] = c2_fit(c1s)
        with open(f"g1_finite_l_probe_{c1s}.json", "w") as fh:
            json.dump(prev, fh, indent=2, allow_nan=False)
        sys.exit(0)
    r = main(c1s)
    r["c2_fit"] = c2_fit(c1s)
    with open(f"g1_finite_l_probe_{c1s}.json", "w") as fh:
        json.dump(r, fh, indent=2, allow_nan=False)
    print("C_inf min", r["C_inf_min"], "at", r["C_inf_argmin_b"])
