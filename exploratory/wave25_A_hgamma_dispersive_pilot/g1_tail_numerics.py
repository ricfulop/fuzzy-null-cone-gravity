"""G1 R_tail NUMERICAL evidence (no certification claim). Writes g1_tail_numerics.json.

(1) l -> infinity limit C_inf(b) = int_0^1 phi J0(b p) dp (closed Bessel/Struve form), scanned on
    b in [150, 450] step 1/4 for c1 in {28.0033, 28.002, 28.001, 28}.
(2) finite-l exact values of m^4 Lambda1[Ig1] and of the Ig2 lower bound at b in [270, 310] step 1,
    l in {250, 400, 800, 1200}, compared with C_inf.
"""
import json
from fractions import Fraction as Fr

import mpmath as mp

import c_inf_closed as ci
import g1_exact_ig1 as b1
import g1_exact_ig2 as b2
import g1_tail_scan as ts


def cinf_scan(c1s):
    worst, firstneg = None, None
    b = mp.mpf(150)
    while b <= 450:
        v = ci.c_inf(c1s, b)
        w = float(v * b**3)
        if worst is None or w < worst[0]:
            worst = (w, float(b))
        if v < 0 and firstneg is None:
            firstneg = float(b)
        b += mp.mpf("0.25")
    return {"min_Cinf_times_b3": worst[0], "argmin_b": worst[1], "first_negative_b": firstneg,
            "lead_coeff_75(c1-28)/8": float(mp.mpf(75) * (mp.mpf(c1s) - 28) / 8)}


def finite_l(c1s, ells):
    c1 = Fr(c1s)
    mu = b1.moments(c1, max(ells) + 70)
    rows = []
    for l in ells:
        p1, p2 = b1.lambda_poly(l, mu), b2.lower_poly(l, mu, c1, 60)
        vals = []
        for bi in range(270, 311):
            bq = Fr(bi)
            x = bq * bq / (4 * l * l)
            vals.append((float(ts.eval_exact(p1, x) * bq**3), float(ts.eval_exact(p2, x) * bq**3), bi))
        rows.append({"l": l, "min_Ig1_times_b3": min(v[0] for v in vals),
                     "min_Ig2lower_times_b3": min(v[1] for v in vals)})
    return rows


if __name__ == "__main__":
    mp.mp.dps = 40
    out = {"label": "NUMERICAL", "cinf": {}, "finite_l_c1_28.0033": finite_l("28.0033", [250, 400, 800, 1200])}
    for s in ["28.0033", "28.002", "28.001", "28"]:
        out["cinf"][s] = cinf_scan(s)
        print(s, out["cinf"][s], flush=True)
    print(out["finite_l_c1_28.0033"])
    with open("g1_tail_numerics.json", "w") as fh:
        json.dump(out, fh, indent=2, allow_nan=False)
