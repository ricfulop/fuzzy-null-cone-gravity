"""Fixed numerical grids and resolved-eigenvalue diagnostics."""
from decimal import Decimal
from pathlib import Path
import json

import numpy as np

from model import B, C, MP_GEV, M_SMG, MU2, blocks, ir_residue_hh, scores, waves
from verdict import DESIGN


def grid(start, stop, step):
    a, b, h = map(Decimal, (start, stop, step))
    return [float(a + h*i) for i in range(int((b-a)/h)+1)]


def alpha_grid():
    near = grid(*DESIGN["domain"]["near_threshold_grid"])
    high = grid(*DESIGN["domain"]["high_energy_grid"])
    middle = [1e-8, 1e-6, 1e-4, 0.001, 0.01, 0.05, 0.1, 0.25, 0.5, 0.7]
    middle += grid("1.5", "34.5", "0.5")
    onset = grid("36.60", "36.80", "0.01")
    return sorted(set(near + high + middle + onset))


def compare(alpha, mechanism, limit=120):
    x = (M_SMG / MP_GEV)**2
    measures = []
    for level in (0, 1):
        record = {}
        for name, j, (a, b) in blocks(waves(alpha, mechanism, level, limit)):
            T = x*a + x*x*b
            record[name, j] = scores(T), np.max(np.abs(T.imag)), np.max(np.abs(T))**2
        measures.append(record)
    for (name, j), (values, lin_scale, nl_scale) in measures[1].items():
        errors = abs(values - measures[0][name, j][0]) + 1e-15*np.array([lin_scale, lin_scale+nl_scale])
        yield name, j, values, errors


def scalar(x):
    return float(f"{x:.9e}")


def scan(mechanism):
    alphas = alpha_grid()
    rows = []
    for a in alphas:
        failures = [[], []]
        j2 = None
        count = 0
        for name, j, value, err in compare(a, mechanism):
            count += 1
            if name == "gg_parity" and j == 4:
                j2 = [scalar(value[0]), scalar(err[0])]
            for k in range(2):
                if value[k] < -10 * err[k]:
                    failures[k].append([name, j, scalar(value[k]), scalar(err[k])])
        rows.append({"alpha": a, "blocks": count, "gg_parity_J2": j2,
                     "linear_failures": failures[0], "nonlinear_failures": failures[1]})
    ir = []
    for r in (0.5, 0.9, 0.99, 0.999999, 1.000001, 1.01, 1.5, 2, 3, 3.99, 4.01, 4.2, 4.5, 4.9, 5, 10, 100, 1000, 10000):
        checks = list(compare(r*MU2, mechanism, 8))
        ir.append({"s_over_mu2": r, "minimum": scalar(min(v[1] for _, _, v, _ in checks)),
                   "nonlinear_failures": sum(int(v[1] < -10*e[1]) for _, _, v, e in checks)})
    onset = next((r for r in rows if r["nonlinear_failures"]), None)
    return {"rows": rows, "ir": ir, "hh_J0_reduced_IR_residue": scalar(ir_residue_hh()),
            "first_nonlinear_failure": None if onset is None else {
                "alpha": onset["alpha"], "minimum_twoJ": min(r[1] for r in onset["nonlinear_failures"]),
                "rows": onset["nonlinear_failures"]}}


if __name__ == "__main__":
    import sys
    name = sys.argv[1]
    print(json.dumps(scan(name), sort_keys=True, indent=2, allow_nan=False))
