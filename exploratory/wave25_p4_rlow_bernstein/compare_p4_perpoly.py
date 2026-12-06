"""Polynomial-level comparison of P4 with the builder's per-polynomial dump (commit f15297a).

Usage: python3 -B compare_p4_perpoly.py <p4_results.json> <g1_per_poly_verdicts_L200.json>

Ig1 rows: the builder's Q1 polynomial and P4's Q1 polynomial are both integerized (positive common
denominator). The hash uses the builder's convention: divide out the content, then sha256 of the
comma-joined ascending integers. Hash and verdict are compared.

Ig2 rows: the builder's lower bound uses K = 60 and subtracts its remainder moment at x^(K+1). P4's
lower bound uses K = 200 and subtracts its constant bound Psi at x^0. The two polynomials differ by
construction, so hashes cannot match. Verdicts are compared (builder POS against P4 CERTIFIED at
K = 200), and the hash of P4's K = 60 lower polynomial is reported for the record.

Prints strict JSON only. Read-only. Uses exact Fractions through p4_core.
"""
import hashlib
import json
import math
import pathlib
import sys
from fractions import Fraction as F

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import p4_core as core  # noqa: E402

VERDICT_MAP = {"POS": "CERTIFIED"}
MAX_LISTED = 5


def poly_sha(coeffs):
    """Builder convention: remove the content, then hash the comma-joined ascending integers."""
    g = 0
    for c in coeffs:
        g = math.gcd(g, c)
    prim = [c // g for c in coeffs] if g else list(coeffs)
    return hashlib.sha256(",".join(str(c) for c in prim).encode()).hexdigest()


def compare(p4_path, dump_path):
    p4_bytes = pathlib.Path(p4_path).read_bytes()
    dump_bytes = pathlib.Path(dump_path).read_bytes()
    p4 = json.loads(p4_bytes.decode("utf-8"))
    dump = json.loads(dump_bytes.decode("utf-8"))
    ours = {}
    for key, block in p4["ladder"].items():
        for r in block["records"]:
            ours[(r["functional"], r["l"], F(key))] = r["verdict"]
    stats = {name: {"rows": 0, "verdict_match": 0, "degree_match": 0, "hash_match": 0, "mismatches": []}
             for name in ("Ig1", "Ig2_lower_K60")}
    for row in dump["rows"]:
        name = row["functional"]
        c1 = F(row["c1"])
        l = row["l"]
        st = stats[name]
        st["rows"] += 1
        if name == "Ig1":
            ints, _ = core.integerize(core.Q1_coeffs(l, c1))
            p4_verdict = ours[("Q1", l, c1)]
        else:
            ints, _ = core.integerize(core.Q2_bounds(l, c1, K=60)[0])
            p4_verdict = ours[("Q2", l, c1)]
        verdict_ok = VERDICT_MAP.get(row["verdict"]) == p4_verdict
        degree_ok = len(ints) - 1 == row["degree"]
        hash_ok = poly_sha(ints) == row["int_poly_sha256"]
        st["verdict_match"] += int(verdict_ok)
        st["degree_match"] += int(degree_ok)
        st["hash_match"] += int(hash_ok)
        if not (verdict_ok and degree_ok and hash_ok) and len(st["mismatches"]) < MAX_LISTED:
            st["mismatches"].append({"l": l, "c1": row["c1"], "builder_verdict": row["verdict"],
                                     "p4_verdict": p4_verdict, "verdict_ok": verdict_ok,
                                     "degree_ok": degree_ok, "hash_ok": hash_ok})
    return {
        "schema": "wave25_p4_perpoly_compare_v1",
        "p4_results_sha256": hashlib.sha256(p4_bytes).hexdigest(),
        "builder_dump_sha256": hashlib.sha256(dump_bytes).hexdigest(),
        "builder_dump_commit": "f15297a",
        "stats": stats,
        "notes": [
            "Ig1: P4 Q1 polynomial against the builder's Ig1 polynomial, same hash convention.",
            "Ig2_lower_K60: different constructions (remainder at x^(K+1) with K = 60 against a constant "
            "bound at x^0 with K = 200). Hashes and degrees are expected to differ; verdicts are compared.",
        ],
    }


def main(argv):
    if len(argv) != 3:
        sys.stderr.write("usage: compare_p4_perpoly.py <p4_results.json> <builder_dump.json>\n")
        return 2
    out = compare(argv[1], argv[2])
    sys.stdout.write(json.dumps(out, indent=1, sort_keys=True, allow_nan=False) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
