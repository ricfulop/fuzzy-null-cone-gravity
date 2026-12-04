"""Task 3: Gamma-equivariant cohomology tables for every bundle entering the spectra.

  python3 -B cohomology_tables.py exact     -> results/cohomology_exact.json  (QQ, seed 20261203)
                                               and results/seed_polynomial.json
  python3 -B cohomology_tables.py stability -> results/cohomology_stability.json
       (mod 2147483629 and mod 1000000007, at seeds 20261204 and 20261205)

Tables use the natural linearization; keys are the line-bundle multidegrees "k1,k2,k3,k4" and
characters "p,q".  Every entry is [h0, h1, h2, h3].
"""
from __future__ import annotations

import json
import os
import sys
import time

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from candidates import AGLP_7862_Z2Z2, BCL_V0  # noqa: E402
from spectrum import required_bundles  # noqa: E402
import tetraquadric as tq  # noqa: E402

SEED = 20261203
STAB_SEEDS = (20261204, 20261205)
STAB_PRIMES = (2147483629, 1000000007)


def all_models():
    m = dict(AGLP_7862_Z2Z2)
    m["bcl_v0"] = BCL_V0
    return m


def needed_bundles():
    ks = set()
    for name, lbs in all_models().items():
        for label, k in required_bundles(lbs).items():
            ks.add(tuple(k))
    return sorted(ks)


def kkey(k):
    return ",".join(str(x) for x in k)


def ckey(c):
    return f"{c[0]},{c[1]}"


def table_for(poly, exact, prime=None):
    out = {}
    t0 = time.time()
    for k in needed_bundles():
        r = tq.line_cohomology(k, poly, exact=exact, prime=prime)
        chi = sum((-1) ** q * x for q, x in enumerate(r["h"]))
        if chi != tq.euler_char(k):
            raise RuntimeError(f"HRR mismatch at {k}")
        for lab, hc in r["h_chi"].items():
            if 4 * sum((-1) ** q * x for q, x in enumerate(hc)) != chi:
                raise RuntimeError(f"free-action character rule fails at {k} {lab}")
            if sum(1 for _ in hc) != 4:
                raise RuntimeError("bad length")
        tot = [sum(r["h_chi"][lab][q] for lab in r["h_chi"]) for q in range(4)]
        if tot != r["h"]:
            raise RuntimeError(f"characters do not add up at {k}")
        out[kkey(k)] = {"h": r["h"], "chars": {ckey(lab): v for lab, v in r["h_chi"].items()},
                        "map_rank": r["map_rank"], "map_needed": r["map_needed"]}
    return out, time.time() - t0


def write_seed_polynomial(poly):
    """The seed polynomial as a monomial list; xcheck_independent.py rebuilds it from this file."""
    terms = [{"mono": [list(x) for x in m], "c": c} for m, c in sorted(poly.items())]
    with open(os.path.join(HERE, "results", "seed_polynomial.json"), "w") as fh:
        json.dump({"seed": SEED, "n_terms": len(terms), "terms": terms}, fh, indent=0, sort_keys=True,
                  allow_nan=False)


def main(mode):
    if mode == "exact":
        poly, coeffs = tq.random_invariant_poly(SEED)
        write_seed_polynomial(poly)
        tab, dt = table_for(poly, exact=True)
        res = {"seed": SEED, "field": "QQ", "n_bundles": len(tab), "seconds": round(dt, 1), "table": tab}
        path = os.path.join(HERE, "results", "cohomology_exact.json")
    elif mode == "stability":
        runs = {}
        for seed in STAB_SEEDS:
            poly, _ = tq.random_invariant_poly(seed)
            for p in STAB_PRIMES:
                tab, dt = table_for(poly, exact=False, prime=p)
                runs[f"seed{seed}_p{p}"] = {"seconds": round(dt, 1), "table": tab}
        res = {"runs": runs}
        path = os.path.join(HERE, "results", "cohomology_stability.json")
    else:
        raise SystemExit("mode must be exact or stability")
    with open(path, "w") as fh:
        json.dump(res, fh, indent=0, sort_keys=True, allow_nan=False)
    print(mode, "bundles", len(needed_bundles()), "written", path)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "exact")
