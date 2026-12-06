"""NUMERICAL observation for G0d (not a gate, not certified).

Compares I(b) = int_0^1 phi(p) J0(b p) dp, evaluated by composite Gauss-Legendre
quadrature in double precision, with the p=0 Mellin series
    S(b) = sum_n M_n phi_n b^-(n+1),  n = 0..6,
whose coefficients come from g0_independent.py (exact rationals).

The p=1 endpoint contributes oscillatory terms. Because phi has a (1-p)^3 zero there,
they scale roughly as b^-9/2 and are not part of S(b). This script reports the size of
I(b) - S(b) against the leading b^-3 term, and nothing more.
"""
import json
import pathlib
import sys

import numpy as np
from scipy.special import j0

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import g0_independent as g0  # noqa: E402  (exact rational module in this folder)

C1_VALUES = [29.0, 30.0]
B_VALUES = [100.0, 200.0, 400.0, 800.0, 1600.0]


def phi_numeric(p, c1):
    return (1.0 - p) ** 3 * (c1 * p + (2100.0 - 51.0 * c1) / 8.0 * p**2
                             + 63.0 * (c1 - 60.0) / 8.0 * p**3)


def integral_I(b, c1, panels=4000, nodes=24):
    x, w = np.polynomial.legendre.leggauss(nodes)
    edges = np.linspace(0.0, 1.0, panels + 1)
    left = edges[:-1][:, None]
    width = (edges[1:] - edges[:-1])[:, None]
    p = left + width * (x[None, :] + 1.0) / 2.0
    weights = (width / 2.0) * w[None, :]
    return float(np.sum(weights * phi_numeric(p, c1) * j0(b * p)))


def mellin_series_S(b, c1, exact_phi_and_mellin):
    total = 0.0
    for n, (a, bb) in exact_phi_and_mellin.items():
        coeff = float(a) + float(bb) * c1
        total += coeff * b ** (-(n + 1))
    return total


def main():
    res, _ = g0.evaluate()
    # Mellin coefficients b^-(n+1): exact (a, b) pairs, n = 0..6
    mel = g0.mellin_series(g0.expand_phi(), 6)
    out = {
        "label": "NUMERICAL observation (not a gate, not certified)",
        "integral": "I(b) = int_0^1 phi(p) J0(b p) dp, composite Gauss-Legendre in double precision",
        "series": "S(b) = sum_n M_n phi_n b^-(n+1), n = 0..6, exact coefficients",
        "rows": [],
    }
    for c1 in C1_VALUES:
        for b in B_VALUES:
            i_val = integral_I(b, c1)
            s_val = mellin_series_S(b, c1, mel)
            d_val = i_val - s_val
            lead = 75.0 * (c1 - 28.0) / 8.0 * b ** -3
            out["rows"].append({
                "c1": c1,
                "b": b,
                "I_times_b3": i_val * b**3,
                "S_times_b3": s_val * b**3,
                "leading_coefficient_75_c1_minus_28_over_8": 75.0 * (c1 - 28.0) / 8.0,
                "difference_I_minus_S_times_b3": d_val * b**3,
                "difference_over_leading_term": d_val / lead if lead != 0 else None,
            })
    text = json.dumps(out, indent=2, allow_nan=False, sort_keys=True) + "\n"
    (HERE / "g0d_numeric_check.json").write_text(text, encoding="utf-8")
    for row in out["rows"]:
        print(f"c1={row['c1']:>5} b={row['b']:>7}  I*b^3={row['I_times_b3']: .6f}  "
              f"S*b^3={row['S_times_b3']: .6f}  diff/lead={row['difference_over_leading_term']: .3e}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
