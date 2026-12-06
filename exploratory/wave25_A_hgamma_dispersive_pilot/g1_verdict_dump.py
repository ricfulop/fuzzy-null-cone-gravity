"""Per-polynomial R_low verdicts for independent replication (@swift-pyrite P4 request #1004).

Rows: functional (Ig1 even l = 0..L; Ig2 exact lower bound l = 2..L with K = 60), l, c1, verdict, degree, and the
sha256 of the primitive integer coefficient list (ascending powers of x, content removed), so a replicator can
compare at polynomial level as well as verdict level.  Writes g1_per_poly_verdicts_L200.json.
"""
import hashlib
import json
import math
import sys
from collections import Counter
from fractions import Fraction as Fr

import g1_exact_ig1 as ig1
import g1_exact_ig2 as ig2

LADDER = ["28.0033", "28.01", "28.1", "29", "30"]


def poly_sha(a):
    g = 0
    for c in a:
        g = math.gcd(g, c)
    prim = [c // g for c in a] if g else a
    return hashlib.sha256(",".join(str(c) for c in prim).encode()).hexdigest()


def main(L=200, K=60):
    rows = []
    for s in LADDER:
        c1 = Fr(s)
        mu = ig1.moments(c1, max(L, K + 1) + 1)
        for l in range(0, L + 1, 2):
            a = ig1.to_int_poly(ig1.lambda_poly(l, mu))
            rows.append({"functional": "Ig1", "l": l, "c1": s, "verdict": ig1.certify_positive_01(a)[0],
                         "degree": len(a) - 1, "int_poly_sha256": poly_sha(a)})
        for l in range(2, L + 1):
            a = ig1.to_int_poly(ig2.lower_poly(l, mu, c1, K))
            rows.append({"functional": "Ig2_lower_K60", "l": l, "c1": s, "verdict": ig1.certify_positive_01(a)[0],
                         "degree": len(a) - 1, "int_poly_sha256": poly_sha(a)})
    return {"L": L, "K_remainder": K, "n_rows": len(rows), "rows": rows}


if __name__ == "__main__":
    out = main(int(sys.argv[1]) if len(sys.argv) > 1 else 200)
    with open(f"g1_per_poly_verdicts_L{out['L']}.json", "w") as fh:
        json.dump(out, fh, indent=1, allow_nan=False)
    print(out["n_rows"], dict(Counter((r["functional"], r["verdict"]) for r in out["rows"])))
