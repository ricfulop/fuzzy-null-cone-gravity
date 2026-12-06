"""G1 region R_low, Ig2 part: exact sufficient-condition certification, l = 2..L.

M = 1, x = 1/m^2, y = p^2 x, u = -p^2:
  m^4 Ig2 = F_l(y) + y/(1+y),   F_l(y) = 2F1(2-l, l+3; 1; y)   (polynomial, degree l-2).
The y/(1+y) piece is replaced by an exact polynomial LOWER bound of its Lambda1-image:
  y/(1+y) = sum_{k=1}^{K} (-1)^(k+1) y^k + R_K,  R_K = (-1)^K y^(K+1)/(1+y) in [0, y^(K+1)] (K even),
  int phi R_K dp >= -x^(K+1) int phi_minus p^(2K+2) dp >= -x^(K+1) B_K,
  B_K = int_0^1 psi(p) p^(2K+2) dp,  psi = (1-p)^3 (|a1| p + |a2| p^2 + |a3| p^3) >= |phi|.
If the exact polynomial lower bound is > 0 on [0,1] (Descartes/VCA), Lambda1[Ig2] > 0 for all m >= M.
"""
from fractions import Fraction as Fr
import json
import sys

import g1_exact_ig1 as base


def hyp_poly(l):
    a, b = 2 - l, l + 3
    coeffs = [Fr(1)]
    term = Fr(1)
    for k in range(0, max(l - 2, 0)):
        term = term * (a + k) * (b + k) / ((k + 1) ** 2)
        coeffs.append(term)
    return coeffs


def psi_moment(c1, n):
    inner = [Fr(0), abs(c1), abs((Fr(2100) - 51 * c1) / 8), abs(Fr(63) * (c1 - 60) / 8)]
    cube = [Fr(1), Fr(-3), Fr(3), Fr(-1)]
    tot = Fr(0)
    for i, a in enumerate(cube):
        for j, b in enumerate(inner):
            tot += a * b / (i + j + n + 1)
    return tot


def lower_poly(l, mu, c1, K):
    f = hyp_poly(l)
    deg = max(len(f) - 1, K + 1)
    out = [Fr(0)] * (deg + 1)
    for k, fk in enumerate(f):
        out[k] += fk * mu[k]
    for k in range(1, K + 1):
        out[k] += (-1) ** (k + 1) * mu[k]
    out[K + 1] -= psi_moment(c1, 2 * K + 2)
    return out


def run(c1, L, K=60):
    mu = base.moments(c1, max(L, K + 1) + 1)
    rows = []
    for l in range(2, L + 1):
        a = base.to_int_poly(lower_poly(l, mu, c1, K))
        v, info = base.certify_positive_01(a)
        rows.append({"l": l, "verdict": v, "info": str(info)})
    first = next((r["l"] for r in rows if r["verdict"] != "POS"), None)
    return rows, first


if __name__ == "__main__":
    L = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    K = 60
    ladder = ["28.0033", "28.01", "28.1", "29", "30"]
    out = {"L": L, "K_remainder": K, "method": "exact polynomial lower bound + Descartes/VCA", "ladder": {}}
    for s in ladder:
        rows, first = run(Fr(s), L, K)
        npos = sum(r["verdict"] == "POS" for r in rows)
        out["ladder"][s] = {"n_spins": len(rows), "n_certified_positive": npos, "first_failure_l": first,
                            "failures": [r for r in rows if r["verdict"] != "POS"][:10]}
        print(s, npos, "/", len(rows), "first failure", first, flush=True)
    with open(f"g1_ig2_results_L{L}.json", "w") as fh:
        json.dump(out, fh, indent=2, allow_nan=False)
