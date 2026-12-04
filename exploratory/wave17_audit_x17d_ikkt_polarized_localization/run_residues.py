"""X17D Probe 4: exact residue test, prescription sensitivity, deformation limit.

1. Default anchor (last modulus), default order: exact sector values for N = 2, 3, 4.
2. ALL spanning trees of K_k x ALL elimination orders x ALL edge orientations for every
   sector at N = 3, 4 (k <= 4): record every distinct exact value.
3. Pole-splitting deformation (every pole of every pair factor split into distinct
   simple poles c -> c (1 + eps rho), rho in 1..97), eps = 10^-8, 10^-10, 10^-12, three
   seeds and two coordinate choices; record |z(eps) - z(0)| (exact rationals), the
   ratio of deviations (linear convergence gives 100) and a Richardson extrapolation.
Writes results/residues.json.
"""
from __future__ import annotations

import itertools
import json
import os
import time
from fractions import Fraction as Fr

import residues as R
from ikkt_core import partitions, label, divisor_target

HERE = os.path.dirname(os.path.abspath(__file__))


def frac_str(x: Fr) -> str:
    return f"{x.numerator}/{x.denominator}"


def main():
    out = {"default": {}, "sensitivity": {}, "deformation": {}, "cpu": {}}
    t0 = time.process_time()
    for N in (2, 3, 4):
        vals = {}
        for part in partitions(N):
            z = R.sector_residue(part)
            z = z if isinstance(z, R.GQ) else R.GQ(z)
            assert z.im == 0
            vals[label(part)] = z.re
        tot = sum(vals.values(), Fr(0))
        out["default"][str(N)] = {"sectors": {k: frac_str(v) for k, v in vals.items()},
                                  "total": frac_str(tot), "target_sum_1_over_d2": frac_str(divisor_target(N)),
                                  "match": tot == divisor_target(N)}
    out["cpu"]["default"] = time.process_time() - t0
    # 2. all trees x orders x orientations
    t1 = time.process_time()
    for N in (3, 4):
        for part in partitions(N):
            k = len(part)
            if k == 1:
                continue
            seen = {}
            count = 0
            for edges in R.spanning_trees(k):
                for order in itertools.permutations(range(k - 1)):
                    for orient in itertools.product((1, -1), repeat=k - 1):
                        z = R.sector_residue(part, edges=edges, order=list(order), orient=list(orient))
                        key = (z.re, z.im)
                        seen[key] = seen.get(key, 0) + 1
                        count += 1
            out["sensitivity"][f"N{N}{label(part)}"] = {
                "n_choices": count, "n_trees": len(R.spanning_trees(k)),
                "distinct_values": [{"re": frac_str(a), "im": frac_str(b), "count": c} for (a, b), c in seen.items()]}
            print(N, label(part), count, len(seen), flush=True)
    out["cpu"]["sensitivity"] = time.process_time() - t1
    # 3. deformation limit
    t2 = time.process_time()
    for N in (3, 4):
        for part in partitions(N):
            k = len(part)
            if k == 1:
                continue
            z0 = R.sector_residue(part).re
            rows = []
            coord_choices = [(None, None)]
            trees = R.spanning_trees(k)
            if len(trees) > 1:
                coord_choices.append((trees[-1], list(reversed(range(k - 1)))))
            for (edges, order) in coord_choices:
                for seed in (1, 2, 3):
                    zs = {}
                    for e in (8, 10, 12):
                        eps = Fr(1, 10 ** e)
                        z = R.sector_residue(part, edges=edges, order=order, eps=eps, seed=seed)
                        assert z.im == 0
                        zs[e] = z.re
                        rows.append({"edges": str(edges), "order": str(order), "seed": seed, "eps": f"1e-{e}",
                                     "rel_dev": float(abs(z.re - z0) / abs(z0))})
                    # Richardson (linear in eps) from eps = 1e-10, 1e-12
                    rich = (zs[12] * 100 - zs[10]) / 99
                    rows.append({"edges": str(edges), "order": str(order), "seed": seed, "eps": "richardson(1e-10,1e-12)",
                                 "rel_dev": float(abs(rich - z0) / abs(z0)),
                                 "slope_ratio_8_over_10": float((zs[8] - z0) / (zs[10] - z0)) if zs[10] != z0 else None})
            out["deformation"][f"N{N}{label(part)}"] = {"z0": frac_str(z0), "rows": rows}
            print("deform", N, label(part), max(r["rel_dev"] for r in rows if r["eps"].startswith("rich")), flush=True)
    out["cpu"]["deformation"] = time.process_time() - t2
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", "residues.json"), "w") as fh:
        json.dump(out, fh, indent=1, allow_nan=False)
    print(json.dumps(out["cpu"]))


if __name__ == "__main__":
    main()
