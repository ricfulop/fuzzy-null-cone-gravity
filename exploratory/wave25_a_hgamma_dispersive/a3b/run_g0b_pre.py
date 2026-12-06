"""A3b G0b-pre (float precision): beta-order structure of gamma h -> gamma h and gamma gamma -> h h.

Adds HMRV's beta W F F term to the G0a engine and splits each tree amplitude as A0 + beta A1 + beta^2 A2
(exact at tree level; verified by a fourth beta value). Reports which helicity configurations carry
linear and quadratic beta terms, and checks that A1 and A2 do not depend on the graviton gauge parameter.
This is a float-precision preliminary; the frozen G0b factorization test (1e-20 at 60 digits) is not run here.
Writes results/a3b_g0b_pre.json (single thread, about 30 CPU-min).
"""
from __future__ import annotations

import os
import sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "src"))
import strict_json  # noqa: E402

import compton_feynman as C  # noqa: E402

P1 = (1.1, 0.9, 0.4)
P2 = (0.9, 2.6, 1.1)
TOL = 1e-10


def split(P, sp, lam):
    a = {}
    for b in (0.0, 1.0, -1.0, 2.0):
        C.BETA = b
        a[b] = C.amplitude(*P, sp, lam)
    C.BETA = 0.0
    a1 = (a[1.0] - a[-1.0]) / 2
    a2 = (a[1.0] + a[-1.0]) / 2 - a[0.0]
    return a[0.0], a1, a2, abs(a[0.0] + 2 * a1 + 4 * a2 - a[2.0])


def jw(sp, lam):
    """Jacob-Wick helicity differences (lambda_in, lambda_out) of the physical helicities."""
    return lam[0] - lam[1], lam[2] - lam[3]


def jz_total(lam):
    """Helicity sums (in, out); with jw this separates the gamma gamma -> h h like-helicity states (D29)."""
    return lam[0] + lam[1], lam[2] + lam[3]


def build():
    rows, quad, gauge, p2 = [], 0.0, 0.0, 0.0
    for sp in (("g", "h", "g", "h"), ("g", "g", "h", "h")):
        for lam in C._lams(sp):
            a0, a1, a2, q = split(P1, sp, lam)
            quad = max(quad, q / max(1.0, abs(a2)))
            row = {"channel": "".join(sp), "lam_phys": list(lam), "lambda_in_out": list(jw(sp, lam)), "helicity_sum_in_out": list(jz_total(lam)),
                   "abs_A0": abs(a0), "abs_A1": abs(a1), "abs_A2": abs(a2)}
            if max(abs(a1), abs(a2)) > TOL:
                C.XI = 3.7
                try:
                    _, b1, b2, _ = split(P1, sp, lam)
                finally:
                    C.XI = 1.0
                gauge = max(gauge, abs(b1 - a1) / max(1.0, abs(a1)), abs(b2 - a2) / max(1.0, abs(a2)))
                _, c1, c2, q2 = split(P2, sp, lam)
                p2 = max(p2, q2 / max(1.0, abs(c2)))
                row["abs_A1_P2"], row["abs_A2_P2"] = abs(c1), abs(c2)
            rows.append(row)

    def nz(key, ch):
        return sorted({tuple(r["lambda_in_out"]) for r in rows if r["channel"] == ch and r[key] > TOL})

    out = {
        "unit": "A3b G0b-pre: beta-order structure (float precision, preliminary to frozen G0b)",
        "point_P1": list(P1), "point_P2": list(P2), "nonzero_tol": TOL,
        "rows": rows,
        "quadratic_in_beta_max_rel_residual": max(quad, p2),
        "gauge_xi_3p7_max_rel_err_A1_A2": gauge,
        "linear_beta_lambda_pairs": {ch: [list(x) for x in nz("abs_A1", ch)] for ch in ("ghgh", "gghh")},
        "quadratic_beta_lambda_pairs": {ch: [list(x) for x in nz("abs_A2", ch)] for ch in ("ghgh", "gghh")},
        "scope": "tree level, modulus only; beta sign convention: HMRV mostly-plus, engine mostly-minus (W lower flips sign)",
    }
    return out


if __name__ == "__main__":
    data = build()
    with open(os.path.join(HERE, "results", "a3b_g0b_pre.json"), "w") as f:
        strict_json.dump(data, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    print(strict_json.dumps({k: v for k, v in data.items() if k != "rows"}, indent=2, sort_keys=True))
