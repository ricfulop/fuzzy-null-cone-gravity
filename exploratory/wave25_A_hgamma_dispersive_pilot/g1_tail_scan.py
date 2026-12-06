"""G1 R_tail NUMERICAL scan (no certification claim).

For spins l > 200 the functional values m^4 Lambda1[Ig1](l, x) and the exact
polynomial lower bound of m^4 Lambda1[Ig2](l, x) are evaluated EXACTLY (Python
integers) at rational points x = b^2/(4 l^2) on a log grid in the impact
parameter b = 2 l M/m, b in [1, 2l].  Also the l -> infinity Bessel limit
C_inf(b) = int_0^1 phi(p) J0(b p) dp is evaluated with mpmath (numerical).
Output: g1_tail_scan.json.  Everything here is labelled NUMERICAL for R_tail
because only finitely many (l, b) points are evaluated.
"""
from fractions import Fraction as Fr
import json
import math
import sys

import mpmath as mp

import g1_exact_ig1 as b1
import g1_exact_ig2 as b2


def eval_exact(a, x):
    # plain Horner on Fraction (exact)
    val = Fr(0)
    for c in reversed(a):
        val = val * x + c
    return val


def c_inf(c1f, bval):
    ph = lambda p: (1 - p) ** 3 * (c1f * p + (2100 - 51 * c1f) / 8 * p**2 + 63 * (c1f - 60) / 8 * p**3)
    npieces = max(4, int(bval / 2))
    pts = [mp.mpf(i) / npieces for i in range(npieces + 1)]
    return mp.quad(lambda p: ph(p) * mp.besselj(0, bval * p), pts)


def scan(c1s, ells, npts):
    c1 = Fr(c1s)
    lmax = max(ells)
    mu = b1.moments(c1, lmax + 70)
    out = []
    for l in ells:
        polys = {}
        if l % 2 == 0:
            p1 = b1.lambda_poly(l, mu)
            polys["Ig1"] = p1
        polys["Ig2_lower"] = b2.lower_poly(l, mu, c1, 60)
        bmax = 2 * l
        row = {"l": l, "points": []}
        for i in range(npts):
            bb = math.exp(math.log(1.0) + (math.log(bmax) - math.log(1.0)) * i / (npts - 1))
            bq = Fr(bb).limit_denominator(1000)
            x = bq * bq / (4 * l * l)
            if x > 1:
                x = Fr(1)
            pt = {"b": float(bq)}
            for name, poly in polys.items():
                v = eval_exact(poly, x)
                pt[name] = float(v)
                pt[name + "_times_b3"] = float(v * bq**3)
            row["points"].append(pt)
        for name in polys:
            vals = [(p[name], p["b"]) for p in row["points"]]
            mn = min(vals)
            row["min_" + name] = mn[0]
            row["argmin_b_" + name] = mn[1]
            row["min_" + name + "_times_b3"] = min(p[name + "_times_b3"] for p in row["points"] if p["b"] >= 20)
        del row["points"]
        out.append(row)
        print(c1s, l, {k: v for k, v in row.items() if k.startswith("min")}, flush=True)
    return out


if __name__ == "__main__":
    mp.mp.dps = 30
    npts = int(sys.argv[1]) if len(sys.argv) > 1 else 120
    ells = [202, 203, 250, 251, 300, 400, 401, 600, 800, 801, 1200]
    res = {"label": "NUMERICAL", "npts_per_l": npts, "ells": ells, "scan": {}, "c_inf": {}}
    for c1s in ["28.0033", "28.1", "30"]:
        res["scan"][c1s] = scan(c1s, ells, npts)
        bgrid = [5, 10, 20, 50, 100, 150, 200, 300, 500, 1000, 2000]
        res["c_inf"][c1s] = [{"b": bb, "C_inf": float(c_inf(mp.mpf(c1s), bb)),
                              "C_inf_times_b3": float(c_inf(mp.mpf(c1s), bb) * bb**3),
                              "lead_75(c1-28)/8": float(mp.mpf(75) * (mp.mpf(c1s) - 28) / 8)} for bb in bgrid]
        print(c1s, "C_inf", res["c_inf"][c1s], flush=True)
    with open("g1_tail_scan.json", "w") as fh:
        json.dump(res, fh, indent=2, allow_nan=False)
