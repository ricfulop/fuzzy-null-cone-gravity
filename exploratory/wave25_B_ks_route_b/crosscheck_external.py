"""External cross-checks of the B3 catalogue census (lane B, wave 25).

Three references, each pinned by sha256 in inputs/ and read offline:

  1. The published Kreuzer-Skarke Hodge list (alltoric.spec.gz, 30,108 pairs,
     header #spec=30108). Its distinct (h11, h12) set must equal the census set
     exactly, and every row must satisfy chi = 2 (h11 - h12).
  2. The audited 23G count record (ks_count.json, sha256 pinned). At
     h11 >= 2 and h21 - h11 >= 275 it lists 112 Hodge pairs and 429 polytopes,
     with witness (h11, h21) = (11, 491) and chi = -960.
  3. Two groups of board facts, each a lower bound on the census row count:
     the TU Wien CGI probe in board post 63 (rows (43,3) and (45,3) twice), and
     the Route-b cohort drawn in board post 256 (4 rows at (60,4), 4 at (61,4),
     1 at (69,3)).

Writes crosscheck_external.json (RFC-8259, allow_nan=False).
"""

from __future__ import annotations

import gzip
import hashlib
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import census_stage0 as cs  # noqa: E402

INPUTS = os.path.join(HERE, "inputs")
ALLTORIC = os.path.join(INPUTS, "alltoric.spec.gz")
X23G = os.path.join(INPUTS, "x23g_ks_count.json")
PAIRS = os.path.join(HERE, "census_hodge_pairs.json")
OUT = os.path.join(HERE, "crosscheck_external.json")

ALLTORIC_SHA256 = "5101f5a8f98b664c70424b2aaf9846c15121207bea4d57e389adf98984fd0038"
X23G_SHA256 = "f26ec783f38f847dcedd9502da85b014d147a75946b6e0d5f8c8e5751550128f"

PUBLISHED_ROWS = 30108
PUBLISHED_HEADER = ["#spec=30108"]
TAIL_MIN_H11 = 2
TAIL_MIN_GAP = 275
TAIL_EXPECT_PAIRS = 112
TAIL_EXPECT_POLYTOPES = 429
WITNESS = (11, 491)
WITNESS_CHI = -960

# Board post 63 (pulsar): the live TU Wien probe returned three polytopes, (43,3), (45,3), (45,3).
CGI_ROWS_MIN = {(43, 3): 1, (45, 3): 2}
# Board post 256 (pulsar): Route-b cohort, polytopes drawn per Hodge pair.
COHORT_ROWS_MIN = {(60, 4): 4, (61, 4): 4, (69, 3): 1}
X23G_PINS = {
    "catalogue_hodge_pairs": 30108,
    "hodge_pairs": 112,
    "reflexive_polytopes": 429,
    "witness_hodge": [11, 491],
    "witness_chi": -960,
    "filters": {"min_h11": 2, "min_h21_minus_h11": 275},
    "database_grade": "PASS",
}


def sha256_file(path: str) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _strict_load(path: str):
    def refuse(constant):
        raise ValueError("non-RFC-8259 constant %s in %s" % (constant, path))

    with open(path, "r", encoding="utf-8") as handle:
        return json.load(handle, parse_constant=refuse)


def read_alltoric(path: str):
    with gzip.open(path, "rt", encoding="ascii") as handle:
        lines = handle.read().splitlines()
    header = [ln for ln in lines if ln.startswith("#")]
    rows = []
    for ln in lines:
        if not ln or ln.startswith("#"):
            continue
        fields = ln.split()
        if len(fields) != 3:
            raise ValueError("malformed published row: %r" % ln)
        rows.append((int(fields[0]), int(fields[1]), int(fields[2])))
    return rows, header


def census_pairs(table: np.ndarray) -> set:
    return {(int(a), int(b)) for a, b in np.argwhere(table > 0)}


def tail_counts(table: np.ndarray, min_h11: int, min_gap: int) -> dict:
    """Distinct pairs and polytope rows with h11 >= min_h11 and h12 - h11 >= min_gap."""
    rows_idx = np.arange(table.shape[0])[:, None]
    cols_idx = np.arange(table.shape[1])[None, :]
    mask = (rows_idx >= min_h11) & (cols_idx - rows_idx >= min_gap)
    selected = table[mask]
    return {"distinct_pairs": int(np.count_nonzero(selected)), "rows": int(selected.sum())}


def run_checks(table: np.ndarray, alltoric_rows: list, alltoric_header: list, x23g: dict) -> list:
    checks: list = []

    def add(name: str, passed: bool, observed, expected) -> None:
        checks.append({"name": name, "pass": bool(passed), "observed": observed, "expected": expected})

    census = census_pairs(table)
    published = {(a, b) for a, b, _chi in alltoric_rows}
    add(
        "published_list_pair_set_equal",
        census == published,
        {
            "census_pairs": len(census),
            "published_pairs": len(published),
            "census_only": len(census - published),
            "published_only": len(published - census),
        },
        {"census_only": 0, "published_only": 0},
    )
    add("published_list_row_count", len(alltoric_rows) == PUBLISHED_ROWS, len(alltoric_rows), PUBLISHED_ROWS)
    add("published_list_header", alltoric_header == PUBLISHED_HEADER, alltoric_header, PUBLISHED_HEADER)
    chi_bad = [(a, b, c) for a, b, c in alltoric_rows if c != 2 * (a - b)]
    add("published_chi_equals_2_h11_minus_h12", not chi_bad, {"bad_rows": len(chi_bad)}, {"bad_rows": 0})

    record_mismatch = {k: x23g.get(k) for k, v in X23G_PINS.items() if x23g.get(k) != v}
    add("x23g_record_matches_pins", not record_mismatch, record_mismatch, {})

    tail = tail_counts(table, TAIL_MIN_H11, TAIL_MIN_GAP)
    add("x23g_tail_distinct_pairs", tail["distinct_pairs"] == TAIL_EXPECT_PAIRS, tail["distinct_pairs"],
        TAIL_EXPECT_PAIRS)
    add("x23g_tail_polytope_rows", tail["rows"] == TAIL_EXPECT_POLYTOPES, tail["rows"], TAIL_EXPECT_POLYTOPES)

    witness_rows = int(table[WITNESS[0], WITNESS[1]])
    add(
        "x23g_witness_row_present_with_chi",
        witness_rows >= 1 and 2 * (WITNESS[0] - WITNESS[1]) == WITNESS_CHI,
        witness_rows,
        ">= 1 row and chi %d" % WITNESS_CHI,
    )
    for (h11, h12), need in sorted(CGI_ROWS_MIN.items()):
        got = int(table[h11, h12])
        add("board_cgi_probe_rows_%d_%d" % (h11, h12), got >= need, got, ">= %d" % need)
    for (h11, h12), need in sorted(COHORT_ROWS_MIN.items()):
        got = int(table[h11, h12])
        add("route_b_cohort_rows_%d_%d" % (h11, h12), got >= need, got, ">= %d" % need)
    return checks


def build_document(table: np.ndarray, alltoric_rows: list, alltoric_header: list, x23g: dict) -> dict:
    checks = run_checks(table, alltoric_rows, alltoric_header, x23g)
    decision = "PASS" if all(c["pass"] for c in checks) else "HOLD"
    return {
        "schema": "wave25_B_crosscheck_external/1",
        "decision": decision,
        "checks": checks,
        "pinned_inputs": {
            "alltoric_spec_gz_sha256": ALLTORIC_SHA256,
            "x23g_ks_count_json_sha256": X23G_SHA256,
        },
        "scope": "Set equality with the published Hodge list, the audited 23G tail, and board-quoted lower bounds. "
                 "No polytope identity is matched, because the census carries Hodge pairs only.",
    }


def main(argv: list | None = None) -> int:
    for path, pin in ((ALLTORIC, ALLTORIC_SHA256), (X23G, X23G_SHA256)):
        got = sha256_file(path)
        if got != pin:
            raise SystemExit("sha256 mismatch for %s: %s" % (path, got))
    alltoric_rows, alltoric_header = read_alltoric(ALLTORIC)
    x23g = _strict_load(X23G)
    table = cs.table_from_pairs(_strict_load(PAIRS))
    doc = build_document(table, alltoric_rows, alltoric_header, x23g)
    with open(OUT, "w", encoding="utf-8") as handle:
        json.dump(doc, handle, indent=1, allow_nan=False, ensure_ascii=False)
        handle.write("\n")
    failed = [c["name"] for c in doc["checks"] if not c["pass"]]
    print("crosscheck", doc["decision"], "| checks", len(doc["checks"]), "| failed", len(failed))
    for name in failed:
        print("FAILED", name)
    return 0 if doc["decision"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
