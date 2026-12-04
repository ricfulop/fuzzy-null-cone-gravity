"""Task 1 quadrature convergence test for the explicit rows (J <= J_A(x), up to J_A = 18974).

The explicit rows are model data computed on the theta-uniform fine rule (csmodel.fine_rule,
per_period = 1, order 24: each Gauss-Legendre panel spans at most one oscillation period of
the largest retained spin). The test recomputes them, for every J <= J_A(x) at sample mass nodes,
on a reference rule (per_period 1/2, order 32) and a finer rule (per_period 1/4, order 40), and
reports for each outside certificate y

    rho(y) = max over states |y . (row_other - row)| / sum_i |y_i| |row_i|,

the ratio the robust variant controls (outside.REL). If rule-vs-reference and reference-vs-finer
differences are of the same size, the rows sit at their float64 floor (summation with cancellation
at J ~ 10^4), not at a quadrature truncation error; REL must then exceed that floor.

    python quadconv.py [--nodes ...]   -> results/quadconv.json
"""
from __future__ import annotations

import argparse
import glob
import json
import time
from fractions import Fraction as F
from pathlib import Path

import numpy as np

import csmodel as cs
import separator as sep

ic = cs.ic
HERE = Path(__file__).resolve().parent


def node_rows(xv, ja, per_period, order):
    p, w = cs.fine_rule(xv, ja, p_min=sep.CASE["p_min"], per_period=per_period, order=order)
    js = list(range(ja + 1))
    out = cs.rows_at_mass(xv, js, cs.Smear(p, w, r=sep.CASE["r"]), sep.CASE["q0"])
    s_eq, s_op, blk = cs.helicity_states(js)
    rows = [out["eq"][j] for j in s_eq] + [out["opp"][j] for j in s_op]
    for j in blk:
        rows += [out["eq"][j], out["opp"][j], out["mix"][j]]
    return np.array(rows), len(p)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nodes", default="0,18,36,54,60,64,68,70,71,72")
    ap.add_argument("--beta", type=float, default=300.0)
    ap.add_argument("--j0", type=int, default=1000)
    a = ap.parse_args()
    x, dx = ic.mass_nodes(sep.CASE["factor"])
    ys = {}
    for p in sorted(glob.glob(str(HERE / "certs" / "outside_b300_j1000_*.json"))):
        rec = json.loads(Path(p).read_text())
        if "y" in rec:
            ys[Path(p).stem.split("outside_b300_j1000_")[1]] = np.array([float(F(v)) for v in rec["y"]])
    res = []
    for k in [int(v) for v in a.nodes.split(",")]:
        ja = sep.j_cut(x[k], a.beta, a.j0)
        t0 = time.time()
        R0, n0 = node_rows(x[k], ja, 1.0, 24)
        R1, n1 = node_rows(x[k], ja, 0.5, 32)
        R2, n2 = node_rows(x[k], ja, 0.25, 40)
        scale = np.max(np.abs(R0), axis=1)
        den = np.abs(R0)
        pairs = {}
        for lab, A, B in (("rule_vs_reference", R0, R1), ("reference_vs_finer", R1, R2), ("rule_vs_finer", R0, R2)):
            D = B - A
            ent = float(np.max(np.abs(D).max(axis=1) / np.where(scale > 0, scale, 1)))
            rho = {}
            for name, y in ys.items():
                d = den @ np.abs(y)
                rho[name] = float(np.max(np.abs(D @ y) / np.where(d > 0, d, 1)))
            pairs[lab] = dict(max_entry_rel_to_row_max=ent, rho_max=max(rho.values()) if rho else None)
        rmax = max(v["rho_max"] for v in pairs.values())
        res.append(dict(node=k, x=float(x[k]), J_A=int(ja), n_p=[n0, n1, n2], states=int(R0.shape[0]), pairs=pairs,
                        rho_max_over_certificates=rmax, seconds=round(time.time() - t0, 1)))
        print(json.dumps({kk: res[-1][kk] for kk in ("node", "x", "J_A", "pairs", "seconds")}), flush=True)
    rmax = max(r["rho_max_over_certificates"] for r in res)
    import outside as od
    out = dict(rule=dict(per_period=1.0, order=24), reference=dict(per_period=0.5, order=32),
               finer=dict(per_period=0.25, order=40), robust_rel=od.REL,
               nodes=res, rho_max=rmax, covered_by_robust_variant=bool(rmax <= od.REL))
    (HERE / "results").mkdir(exist_ok=True)
    (HERE / "results" / "quadconv.json").write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
