"""X17D auditor extension of Probe 4: exact residues at N = 5 and (CPU-capped) N = 6.

Same engine and prescription as run_residues.py (Omega -> 0, each relative modulus closed in the upper
half-plane, colliding poles expanded together on a common enclosing contour).  N = 5: default
coordinates plus two further (tree, order, orientation) choices for every sector with k >= 3.
N = 6: default coordinates only, sectors in increasing k; a CPU-time profiling timer stops the run
cleanly at CAP_N6_S and the JSON records which sectors finished.  Writes results/residues_high.json
after every sector.
"""
from __future__ import annotations

import json
import os
import signal
import time
from fractions import Fraction as Fr

import residues as R
from ikkt_core import divisor_target, label, partitions

HERE = os.path.dirname(os.path.abspath(__file__))
CAP_N6_S = 1200.0
OUT = os.path.join(HERE, "results", "residues_high.json")


class CpuCap(Exception):
    pass


def _on_prof(signum, frame):
    raise CpuCap


def fs(x: Fr) -> str:
    return f"{x.numerator}/{x.denominator}"


def value(part, **kw):
    z, stats = R.sector_residue(part, return_stats=True, **kw)
    z = z if isinstance(z, R.GQ) else R.GQ(z)
    assert z.im == 0
    return z.re, stats


def dump(out):
    with open(OUT, "w") as fh:
        json.dump(out, fh, indent=1, allow_nan=False)


def main():
    out = {"cap_N6_cpu_s": CAP_N6_S, "N5": {"sectors": {}, "alt_coordinates": {}}, "N6": {"sectors": {}}}
    t0 = time.process_time()
    vals = {}
    for part in sorted(partitions(5), key=len):
        t = time.process_time()
        z, st = value(part)
        vals[label(part)] = z
        out["N5"]["sectors"][label(part)] = {"z": fs(z), "cpu_s": time.process_time() - t,
                                             "terms_by_stage": st.get("terms", [])}
        k = len(part)
        if k >= 3:
            alts = []
            trees = R.spanning_trees(k)
            for edges, order, orient in ((trees[0], list(reversed(range(k - 1))), [1] * (k - 1)),
                                         (trees[len(trees) // 2], list(range(k - 1)), [(-1) ** i for i in range(k - 1)])):
                za, _ = value(part, edges=edges, order=order, orient=orient)
                alts.append({"edges": str(edges), "order": str(order), "orient": str(orient), "z": fs(za),
                             "equal_default": za == z})
            out["N5"]["alt_coordinates"][label(part)] = alts
        dump(out)
    tot5 = sum(vals.values(), Fr(0))
    out["N5"].update({"total": fs(tot5), "target": fs(divisor_target(5)), "match": tot5 == divisor_target(5),
                      "cpu_s": time.process_time() - t0})
    dump(out)
    print("N5", fs(tot5), tot5 == divisor_target(5), flush=True)
    # N = 6 under a CPU cap
    t6 = time.process_time()
    signal.signal(signal.SIGPROF, _on_prof)
    signal.setitimer(signal.ITIMER_PROF, CAP_N6_S)
    vals6 = {}
    try:
        for part in sorted(partitions(6), key=len):
            t = time.process_time()
            z, st = value(part)
            vals6[label(part)] = z
            out["N6"]["sectors"][label(part)] = {"z": fs(z), "cpu_s": time.process_time() - t,
                                                 "terms_by_stage": st.get("terms", [])}
            dump(out)
            print("N6", label(part), fs(z), round(time.process_time() - t, 2), flush=True)
        complete = True
    except CpuCap:
        complete = False
    finally:
        signal.setitimer(signal.ITIMER_PROF, 0)
    out["N6"]["complete"] = complete
    out["N6"]["cpu_s"] = time.process_time() - t6
    out["N6"]["n_partitions"] = len(list(partitions(6)))
    if complete:
        tot6 = sum(vals6.values(), Fr(0))
        out["N6"].update({"total": fs(tot6), "target": fs(divisor_target(6)), "match": tot6 == divisor_target(6)})
        print("N6 total", fs(tot6), tot6 == divisor_target(6), flush=True)
    else:
        missing = [label(p) for p in partitions(6) if label(p) not in vals6]
        out["N6"]["unfinished_sectors"] = missing
        print("N6 stopped at CPU cap; unfinished:", missing, flush=True)
    dump(out)


if __name__ == "__main__":
    main()
