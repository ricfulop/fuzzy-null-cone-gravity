"""X17D Probe 1 adjudication at Omega = 8, where 17D's tensor-rule error estimates (~1e-12) are smaller
than its deviation from the audit's primary trapezoid (up to 1.8e-10).  Recompute every multi-modulus
sector at Omega = 8 with finer trapezoid steps (x0.8, x0.65) and, for the one-dimensional (1,2) and
(1,3), (2,2) sectors, with a 40-digit mpmath quadrature.  Writes results/refine_omega8.json.
"""
from __future__ import annotations

import json
import os
import subprocess
import csv
import io
import math

import mpmath as mp

import ikkt_core as c

HERE = os.path.dirname(os.path.abspath(__file__))
COMMIT = "7b7c4ac1a5a345471edb6777768ae80fc818e019"
FOLDER = "exploratory/wave17_track17d_ikkt_polarized_localization"


def load_json(path):
    with open(path) as fh:
        return json.load(fh)


def P(N):
    return (2 * math.pi) ** ((10 * N + 11) * (N - 1) / 2) / (math.sqrt(N) * math.prod(math.factorial(k) for k in range(1, N)))


def mp_two_block(part, Om):
    """z for a two-block sector: prefactor * int dy f_ab(y) exp(-alpha w y^2), w = N_a N_b / N."""
    a, b = part
    N = a + b
    with mp.workdps(40):
        alpha = 3 * mp.mpf(Om) ** 4 / 2 ** 13
        w = mp.mpf(a * b) / N

        def f(y):
            y2 = y * y
            v = mp.mpf(1)
            for J in c.spins(a, b):
                J = mp.mpf(J.numerator) / J.denominator
                v *= ((2 + 3 * J) ** 2 + y2) ** 3 * ((3 * J) ** 2 + y2) / (((1 + 3 * J) ** 2 + y2) ** 3 * ((3 + 3 * J) ** 2 + y2))
            return v * mp.exp(-alpha * w * y2)

        width = 1 / mp.sqrt(alpha * w)
        I = 2 * mp.quad(f, [0, width / 4, width / 2, width, 2 * width, 4 * width, 8 * width, mp.inf])
        r, k = c.prefactor_exact(part)
        pref = mp.mpf(r.numerator) / r.denominator * (4 / (3 * mp.pi)) ** (k - 1)
        S = c.S_of(part)
        return float(pref * mp.exp(9 * mp.mpf(Om) ** 4 * S / 2 ** 15) * I)


def main():
    top = subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=HERE, capture_output=True, text=True,
                         check=True).stdout.strip()
    tsv = subprocess.run(["git", "show", f"{COMMIT}:{FOLDER}/sectors.tsv"], cwd=top, capture_output=True, text=True,
                         check=True).stdout
    g17 = {}
    for r in csv.DictReader(io.StringIO(tsv), delimiter="\t"):
        if float(r["omega"]) == 8.0 and r["method"] == "gauss":
            lab = "(" + ",".join(sorted(r["partition"].split("+"), key=int)) + ")"
            g17[(int(r["N"]), lab)] = (float(r["Z_SU"]) / P(int(r["N"])), float(r["Z_estimated_abs_error"]) / P(int(r["N"])))
    prim = {(s["N"], s["sector"]): s["z"] for s in load_json(os.path.join(HERE, "results", "trapezoid.json"))["sectors"]
            if s["omega"] == 8.0}
    rows = []
    for N in (3, 4):
        for part in c.partitions(N):
            if len(part) == 1:
                continue
            lab = c.label(part)
            full = {sc: c.trapezoid_sector(part, 8.0, step_scale=sc) for sc in (0.8, 0.65)}
            fine = {sc: full[sc]["z"] for sc in full}
            row = {"N": N, "sector": lab, "z_primary_step1": prim[(N, lab)], "z_step0p8": fine[0.8],
                   "z_step0p65": fine[0.65], "zins_step0p65": full[0.65]["zins"],
                   "trphi2_step0p65": full[0.65]["zins"] / full[0.65]["z"],
                   "z_17d_gauss": g17[(N, lab)][0], "z_17d_gauss_err": g17[(N, lab)][1]}
            ref = fine[0.65]
            if len(part) == 2:
                row["z_mpmath_40dps"] = mp_two_block(tuple(sorted(part)), 8.0)
                ref = row["z_mpmath_40dps"]
            row["reference"] = "mpmath" if len(part) == 2 else "trapezoid x0.65"
            for key in ("z_primary_step1", "z_step0p8", "z_step0p65", "z_17d_gauss"):
                row["rel_" + key + "_vs_ref"] = abs(row[key] / ref - 1)
            rows.append(row)
            print(N, lab, {k: (f"{v:.2e}" if isinstance(v, float) else v) for k, v in row.items() if k.startswith("rel_")},
                  flush=True)
    with open(os.path.join(HERE, "results", "refine_omega8.json"), "w") as fh:
        json.dump({"omega": 8.0, "rows": rows}, fh, indent=1, allow_nan=False)


if __name__ == "__main__":
    main()
