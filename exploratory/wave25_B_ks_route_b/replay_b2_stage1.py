"""Independent B3 replay of the B2 Stage 1 export (pulsar, commit e0375d0).

Reads the exported JSON, copied to inputs/ with a sha256 pin, and the B2 handoff v2 of commit
79f0d31, copied to inputs/ with a sha256 pin. No code from the B2 branch is imported. Every
check uses exact rational arithmetic.

Replayed (exact identities and bookkeeping):
  - Q_PFV = -1/2 * M.K_pub for each exported control and PFV;
  - K_std = -K_pub;
  - K_std.p = 0 (perturbative flatness, the exported K_dot_p field);
  - L_budget = (2 + h11 + h21)/2 and chi = 2 (h11 - h21), the Erratum 64 benchmark;
  - margin_L_minus_Q = L - Q, and Q <= L for every exported admissible PFV;
  - min_Q_PFV equals the minimum Q over the exported lowest-Q list, and
    max_margin equals L - min_Q_PFV;
  - the all-even flags of the controls, and the search-box bounds of the lowest-Q and
    cone-margin lists, with integer entries that refuse booleans;
  - the certified-PFV total and the polytope counts;
  - the two X24K regression controls (orome, published pairs at L = 50 and 51)
    and the DKMMR positive control (det N 107648, Q 56 of 60, from X24K);
  - the Lefschetz split of the B2 handoff v2 for the polytopes it names: L_true = L_budget
    - h21_plus in exact arithmetic, the net margin at L_true, and the admissibility of every
    exported PFV under the sourced bound.

Sourced, not replayed (recorded with their source, never reported as passes):
  - h21_plus = 1 for ks_h60_4_a4c5f7b3b568 (the B1 sign-flip audit, handoff v2);
  - h21_plus >= 2 for ks_h61_4_2f7f7313ad51 (prism #652: min n_even = 3 forces it);
  - the other seven polytopes have no sourced h21_plus, so their L_budget is only an upper
    bound on L_true, because h21_plus >= 0.

Not replayable from the export (reported as NOT_REPLAYED, not as failures):
  - det N and p = N^{-1} K, because N is not exported;
  - the cone-margin definition, since the DKMMR control has a negative p
    coordinate with a positive cone margin 43/116, so it is not min_i p_i;
  - minimality of min_Q over the full PFV set, since only the lowest-Q and
    cone-margin top-k lists are exported;
  - FRST, Sp(2d+2, Z) monodromy and Hodge-index certificates.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
INPUT = os.path.join(HERE, "inputs", "pulsar_e0375d0_stage1_pfv_results.json")
HANDOFF = os.path.join(HERE, "inputs", "pulsar_79f0d31_b2_handoff.json")
OUTPUT = os.path.join(HERE, "b2_stage1_replay.json")
SOURCE = "exploratory/wave25_B2_ks_pfv_chirality/stage1_pfv_results.json at commit e0375d0"
HANDOFF_SOURCE = "exploratory/wave25_B2_ks_pfv_chirality/b2_handoff.json at commit 79f0d31 (wave25_B2_handoff_v2)"
EXPECTED_INPUT_SHA256 = "de5a7a8efadb7baf43b19c8c50b7ccf378a2f5c89cc83175661355896b8fd4df"
EXPECTED_GIT_BLOB = "5ee79d6da7f2bfaae5b45bd768dc267b3baddab5"  # git hash-object of the e0375d0 file
EXPECTED_HANDOFF_SHA256 = "44d133ce7a0f0cdfc1c086bd0a770d00407c0e3dbc2eab7534d9d8bc0432abdf"
EXPECTED_HANDOFF_GIT_BLOB = "04ea14e8bd8ca845b707c828868d3cba6ee2e779"  # blob of the 79f0d31 handoff

# h21_plus lower bounds that a B1 audit reports and the pinned handoff does not carry.
# prism #652 on ks_h61_4_2f7f7313ad51: smooth single-parity orientifolds obstruct the pair, and
# min n_even = 3 forces h21_plus >= 2. Recorded as sourced, not replayed.
SOURCED_H21_PLUS_LOWER_BOUND = {"ks_h61_4_2f7f7313ad51": 2}


def _int(value) -> int:
    """A JSON integer. Python's bool is an int subclass, so booleans are refused first."""
    if isinstance(value, bool):
        raise TypeError("boolean where an integer is expected")
    if isinstance(value, int):
        return value
    if isinstance(value, str) and re.fullmatch(r"-?[0-9]+", value):
        return int(value)
    raise TypeError("unexpected integer type %s" % type(value).__name__)


def _frac(value) -> Fraction:
    if isinstance(value, bool):
        raise TypeError("boolean where a number is expected")
    if isinstance(value, int):
        return Fraction(value)
    if isinstance(value, str):
        return Fraction(value)
    raise TypeError("unexpected numeric type %s" % type(value).__name__)


def _ints(values) -> list[int]:
    return [_int(v) for v in values]


def _vec(values) -> list[Fraction]:
    return [_frac(v) for v in values]


def _dot(a, b) -> Fraction:
    if len(a) != len(b):
        raise ValueError("length mismatch")
    return sum((x * y for x, y in zip(a, b)), Fraction(0))


def _q(rec: dict) -> Fraction:
    """Q_PFV = -1/2 * M.K_pub for an exported record."""
    return -Fraction(1, 2) * _dot(_ints(rec["M"]), _ints(rec["K_pub"]))


def sha256_file(path: str) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _strict_load(path: str):
    def refuse(constant):
        raise ValueError("non-RFC-8259 constant %s" % constant)

    with open(path, "r", encoding="utf-8") as handle:
        return json.load(handle, parse_constant=refuse)


class Report:
    def __init__(self):
        self.checks: list[dict] = []
        self.not_replayed: list[dict] = []

    def check(self, name: str, passed: bool, detail: str = "") -> None:
        self.checks.append({"name": name, "pass": bool(passed), "detail": detail})

    def skip(self, name: str, reason: str) -> None:
        self.not_replayed.append({"name": name, "reason": reason})


def replay_vector_record(rep: Report, label: str, rec: dict, budget: Fraction | None,
                         expect_admissible: bool = True) -> dict:
    """Replay one exported PFV record (a control or a top-k entry).

    expect_admissible is True for an accepted PFV (Q <= L) and False for the
    negative regression control, which the L = 50 budget must reject.
    """
    M = _ints(rec["M"])
    K_pub = _ints(rec["K_pub"])
    K_std = _ints(rec["K_std"])
    p = _vec(rec["p"])
    q_recorded = _frac(rec["Q_PFV"])
    q_replayed = -Fraction(1, 2) * _dot(M, K_pub)
    rep.check("%s: Q_PFV = -1/2 M.K_pub" % label, q_replayed == q_recorded,
              "replayed %s, exported %s" % (q_replayed, q_recorded))
    rep.check("%s: K_std = -K_pub" % label, all(a == -b for a, b in zip(K_std, K_pub)), "")
    kdp = _dot(K_std, p)
    rep.check("%s: K_std.p = 0" % label, kdp == 0, "replayed %s" % kdp)
    if "K_dot_p" in rec:
        rep.check("%s: exported K_dot_p agrees" % label, _frac(rec["K_dot_p"]) == kdp, "")
    if "cone_margin" in rec:
        cm = _frac(rec["cone_margin"])
        rep.check("%s: cone margin is positive" % label, cm > 0, "cone_margin %s" % cm)
    if budget is not None:
        L = budget
        margin = L - q_replayed
        rep.check("%s: admissibility (Q <= L) as expected" % label,
                  (q_replayed <= L) == expect_admissible,
                  "Q %s, L %s, expected admissible %s" % (q_replayed, L, expect_admissible))
        if "margin_L_minus_Q" in rec:
            rep.check("%s: margin = L - Q" % label, _frac(rec["margin_L_minus_Q"]) == margin,
                      "replayed %s, exported %s" % (margin, rec["margin_L_minus_Q"]))
    return {"M": M, "K_pub": K_pub, "Q": q_replayed, "all_even_M": all(x % 2 == 0 for x in M),
            "all_even_K": all(x % 2 == 0 for x in K_pub)}


def git_blob_sha1(path: str) -> str:
    """The git object id of a file: sha1 over 'blob <size>\\0' plus the bytes."""
    with open(path, "rb") as handle:
        payload = handle.read()
    return hashlib.sha1(b"blob %d\x00" % len(payload) + payload).hexdigest()


def lefschetz_split(polys: list, handoff: dict) -> dict:
    """For each polytope: the benchmark L, the h21_plus that a source fixes, and the split L.

    A polytope with no sourced h21_plus keeps h21_plus >= 0, so its benchmark L bounds L_true
    from above. The benchmark stays the L_budget field of the export; this table sits beside it.
    """
    blocks = handoff["b1_orientifold_updates"]
    table = {}
    for poly in polys:
        pid = poly["id"]
        L0 = _frac(poly["L_budget"])
        block = blocks.get(pid)
        exact = None
        if block is not None and block.get("h21_plus_B1_sign_flip") is not None:
            exact = _int(block["h21_plus_B1_sign_flip"])
        if exact is not None:
            lower = exact
            source = "handoff v2 (79f0d31) b1_orientifold_updates, h21_plus_B1_sign_flip"
        elif pid in SOURCED_H21_PLUS_LOWER_BOUND:
            lower = SOURCED_H21_PLUS_LOWER_BOUND[pid]
            source = "prism #652: min n_even = 3 forces h21_plus >= 2 (not in the pinned handoff)"
        else:
            lower = 0
            source = "not established: h21_plus >= 0"
        table[pid] = {
            "L_benchmark": str(L0),
            "h21_plus_exact": exact,
            "h21_plus_lower_bound": lower,
            "L_true_exact": None if exact is None else str(L0 - exact),
            "L_true_upper_bound": str(L0 - lower),
            "source": source,
        }
    return table


def replay(path: str, handoff_path: str = HANDOFF) -> dict:
    data = _strict_load(path)
    rep = Report()
    input_sha = sha256_file(path)
    rep.check("input is the pinned copy of the e0375d0 export (sha256)", input_sha == EXPECTED_INPUT_SHA256,
              "sha256 %s" % input_sha)
    rep.check("input is the pinned git blob of the e0375d0 export", git_blob_sha1(path) == EXPECTED_GIT_BLOB,
              "blob %s" % git_blob_sha1(path))
    handoff_sha = sha256_file(handoff_path)
    rep.check("handoff is the pinned copy of the 79f0d31 handoff (sha256)",
              handoff_sha == EXPECTED_HANDOFF_SHA256, "sha256 %s" % handoff_sha)
    rep.check("handoff is the pinned git blob of the 79f0d31 handoff",
              git_blob_sha1(handoff_path) == EXPECTED_HANDOFF_GIT_BLOB,
              "blob %s" % git_blob_sha1(handoff_path))
    handoff = _strict_load(handoff_path)
    rep.check("handoff names the pinned Stage 1 export", handoff["stage1_results_sha256"] == EXPECTED_INPUT_SHA256,
              "stage1_results_sha256 %s" % handoff["stage1_results_sha256"])

    # ---- controls -----------------------------------------------------------------
    controls = data["controls"]
    dkmmr = controls["positive_dkmmr"]
    replay_vector_record(rep, "DKMMR control", dkmmr, _frac(dkmmr["L_budget"]))
    rep.check("DKMMR control: Q = 56 and L = 60 (X24K audited values)",
              _frac(dkmmr["Q_PFV"]) == 56 and _frac(dkmmr["L_budget"]) == 60,
              "Q %s, L %s" % (dkmmr["Q_PFV"], dkmmr["L_budget"]))
    rep.check("DKMMR control: det N = 107648 (X24K audited value, N not exported)",
              _int(dkmmr["det_N"]) == 107648, "exported %s" % dkmmr["det_N"])
    rep.skip("DKMMR control: det N and p = N^-1 K", "N is not exported")

    for key, expected_L in (("regression_orome_L50", 50), ("regression_orome_L51", 51)):
        ctl = controls[key]
        # L = 50 must reject the published pair (Q = 51); L = 51 must accept it.
        info = replay_vector_record(rep, key, ctl, _frac(ctl["L_budget"]),
                                    expect_admissible=(expected_L == 51))
        rep.check("%s: L = %d" % (key, expected_L), _frac(ctl["L_budget"]) == expected_L, "")
        rep.check("%s: published pair has Q = 51 (X24K F02)" % key, info["Q"] == 51, "Q %s" % info["Q"])
        rep.check("%s: all-even M flag" % key, info["all_even_M"] == bool(ctl["all_even_M"]), "")

    rep.check("regression: L=50 rejects and L=51 accepts the same pair",
              _frac(controls["regression_orome_L50"]["margin_L_minus_Q"]) < 0
              and _frac(controls["regression_orome_L51"]["margin_L_minus_Q"]) >= 0, "")

    # ---- polytopes ----------------------------------------------------------------------
    total_certified = 0
    polytopes_with_pfv = 0
    by_id = {}
    for poly in data["polytopes"]:
        pid = poly["id"]
        by_id[pid] = poly
        h11, h21 = _int(poly["h11"]), _int(poly["h21"])
        L = _frac(poly["L_budget"])
        rep.check("%s: L = (2 + h11 + h21)/2" % pid, L == Fraction(2 + h11 + h21, 2),
                  "L %s, h11 %d, h21 %d" % (L, h11, h21))
        rep.check("%s: chi = 2(h11 - h21)" % pid, _int(poly["chi"]) == 2 * (h11 - h21),
                  "chi %s" % poly["chi"])
        total_certified += _int(poly["certified_pfv_count"])
        if _int(poly["certified_pfv_count"]) > 0:
            polytopes_with_pfv += 1
        box = poly["search_box"]
        lowest = poly["top_pfv_by_lowest_Q"]
        cone = poly["top_pfv_by_cone_margin"]
        for label, records in (("lowest-Q", lowest), ("cone", cone)):
            for idx, rec in enumerate(records):
                replay_vector_record(rep, "%s %s[%d]" % (pid, label, idx), rec, L)
                rep.check("%s %s[%d]: |M_i| <= M_max_abs" % (pid, label, idx),
                          max(abs(x) for x in _ints(rec["M"])) <= _int(box["M_max_abs"]), "")
                rep.check("%s %s[%d]: |K_i| <= K_max_abs" % (pid, label, idx),
                          max(abs(x) for x in _ints(rec["K_pub"])) <= _int(box["K_max_abs"]), "")
        if lowest:
            qs = [_frac(r["Q_PFV"]) for r in lowest]
            rep.check("%s: lowest-Q list is sorted by Q" % pid, qs == sorted(qs), "")
            rep.check("%s: min_Q_PFV equals the minimum over the exported lowest-Q list" % pid,
                      _frac(poly["pfv_summary"]["min_Q_PFV"]) == min(qs),
                      "summary %s, exported min %s" % (poly["pfv_summary"]["min_Q_PFV"], min(qs)))
            rep.check("%s: max margin equals L - min_Q_PFV" % pid,
                      _frac(poly["pfv_summary"]["max_margin_L_minus_Q"]) == L - min(qs),
                      "summary %s, replay %s" % (poly["pfv_summary"]["max_margin_L_minus_Q"], L - min(qs)))
        rep.check("%s: exported PFV list length <= certified count" % pid,
                  len(lowest) <= _int(poly["certified_pfv_count"])
                  and len(cone) <= _int(poly["certified_pfv_count"]),
                  "")
        rep.skip("%s: minimality of min_Q_PFV over all PFVs" % pid,
                 "only the lowest-Q top-k list is exported")
        rep.skip("%s: det N and p = N^-1 K" % pid, "N is not exported")

    rep.check("total certified PFVs = 409", total_certified == 409, "sum %d" % total_certified)
    rep.check("polytopes with a PFV = 6", polytopes_with_pfv == 6, "count %d" % polytopes_with_pfv)
    rep.check("polytopes scanned = 9", _int(data["polytopes_scanned_count"]) == 9, "")
    rep.check("expected cohort count = scanned count",
              _int(data["expected_cohort_count"]) == _int(data["polytopes_scanned_count"]), "")

    # ---- the Lefschetz split of the handoff (sourced, checked against the export) ---------
    split = lefschetz_split(data["polytopes"], handoff)
    top = {e["id"]: e for e in handoff["top_polytopes_for_B1_orientifold_promotion"]}
    for pid, block in sorted(handoff["b1_orientifold_updates"].items()):
        poly = by_id.get(pid)
        rep.check("%s: handoff block names an exported polytope" % pid, poly is not None, "")
        if poly is None:
            continue
        L0 = _frac(poly["L_budget"])
        entry = top.get(pid)
        rep.check("%s: handoff L_benchmark equals the exported L_budget" % pid,
                  entry is not None and _frac(entry["L_benchmark"]) == L0,
                  "exported %s" % poly["L_budget"])
        if entry is None:
            continue
        q_all = _frac(entry["all_even_Q_PFV"])
        records = poly["top_pfv_by_lowest_Q"] + poly["top_pfv_by_cone_margin"]
        even_qs = [_q(r) for r in records if all(x % 2 == 0 for x in _ints(r["M"]))]
        rep.check("%s: an exported all-even PFV has Q = %s" % (pid, q_all), q_all in even_qs,
                  "all-even Q values %s" % sorted(set(str(q) for q in even_qs)))
        upper = _frac(split[pid]["L_true_upper_bound"])
        max_q = max((_q(r) for r in records), default=None)
        rep.check("%s: every exported PFV has Q <= the L_true upper bound %s" % (pid, upper),
                  max_q is None or max_q <= upper, "max Q %s" % max_q)
        if block.get("h21_plus_B1_sign_flip") is not None:
            exact = _int(block["h21_plus_B1_sign_flip"])
            rep.check("%s: L_true = L_budget - h21_plus (h21_plus %d)" % (pid, exact),
                      _frac(block["L_true_B1_sign_flip"]) == L0 - exact,
                      "handoff %s, exported L %s" % (block["L_true_B1_sign_flip"], poly["L_budget"]))
            net_bench = _frac(entry["net_margin_all_even_after_SU7xSO3"])
            residual = L0 - q_all - net_bench
            rep.check("%s: net margin at L_true = L_true - Q - residual (residual %s)" % (pid, residual),
                      _frac(block["adjusted_all_even_net_margin_at_L32"]) == (L0 - exact) - q_all - residual,
                      "handoff %s" % block["adjusted_all_even_net_margin_at_L32"])
            rep.skip("%s: h21_plus = %d is a B1 sign-flip audit result" % (pid, exact),
                     "sourced from the handoff, not replayed")
        else:
            rep.check("%s: L_true is not established in the handoff (null)" % pid,
                      block.get("L_true_B1_sign_flip") is None, "")
            lower = SOURCED_H21_PLUS_LOWER_BOUND.get(pid)
            rep.check("%s: h21_plus >= %s (prism #652) gives L_true <= %s" % (pid, lower, upper),
                      lower is not None and split[pid]["L_true_upper_bound"] == str(L0 - lower), "")
            rep.skip("%s: h21_plus >= %s is prism #652" % (pid, lower),
                     "sourced from the board, not replayed")
    rep.skip("h21_plus for the other seven polytopes",
             "not established; their L_budget is only an upper bound on L_true")

    passed = sum(1 for c in rep.checks if c["pass"])
    failed = [c for c in rep.checks if not c["pass"]]
    return {
        "schema": "wave25_B_b2_stage1_replay/1",
        "replays": SOURCE,
        "input_sha256": input_sha,
        "handoff": {"file": "inputs/pulsar_79f0d31_b2_handoff.json", "sha256": handoff_sha,
                    "source": HANDOFF_SOURCE},
        "exported_stage1_verdict": data["stage1_verdict"],
        "checks_total": len(rep.checks),
        "checks_passed": passed,
        "checks_failed": len(failed),
        "failed": failed,
        "not_replayed": rep.not_replayed,
        "lefschetz_split": split,
        "decision": "IDENTITIES_REPLAYED_PARTIAL" if not failed else "REPLAY_FAILED",
        "scope": ("Exact definitional identities and bookkeeping only. Lattice existence, FRST and monodromy "
                  "certificates, det N and the cone-margin definition are not replayed here. The Lefschetz "
                  "split is copied from the handoff and checked against the export; its h21_plus values are "
                  "sourced, not derived here."),
    }


def main(argv: list[str] | None = None) -> int:
    path = INPUT
    result = replay(path)
    with open(OUTPUT, "w", encoding="utf-8") as handle:
        json.dump(result, handle, indent=1, allow_nan=False, ensure_ascii=False)
        handle.write("\n")
    print("checks", result["checks_total"], "passed", result["checks_passed"], "failed", result["checks_failed"])
    print("decision", result["decision"], "| not replayed", len(result["not_replayed"]))
    return 0 if result["checks_failed"] == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
