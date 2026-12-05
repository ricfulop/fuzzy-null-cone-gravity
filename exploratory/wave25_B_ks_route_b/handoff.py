"""Build and verify the lane B input-inventory handoff (wave25_B_handoff.json).

The handoff pins the sha256 of every data file it summarises and repeats the
headline numbers of the census, the external cross-check, the B2 replay and the
Lean status. verify() recomputes the headline numbers from the pinned files,
checks the pins, and reports every mismatch. build() writes the handoff.
"""

from __future__ import annotations

import hashlib
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import census_stage0 as cs  # noqa: E402
import crosscheck_external as xc  # noqa: E402
import replay_b2_stage1 as rb  # noqa: E402

HANDOFF = os.path.join(HERE, "wave25_B_handoff.json")
PINNED_FILES = [
    "design_gate.json",
    "census_stage0.json",
    "census_hodge_pairs.json",
    "crosscheck_external.json",
    "b2_stage1_replay.json",
    "lean/lean_status.json",
    "inputs/hf_tree_polytopes4d.json",
    "inputs/alltoric.spec.gz",
    "inputs/x23g_ks_count.json",
    "inputs/pulsar_e0375d0_stage1_pfv_results.json",
    "inputs/pulsar_79f0d31_b2_handoff.json",
    "inputs/b1_catalog_table_57e4b969.tsv",
    "inputs/prism_b1v2_b1_to_b2_handoff.json",
    "inputs/prism_b1b_to_b2_handoff.json",
    "inputs/prism_b1b_handoff_summary.json",
    "inputs/prism_b1b_sl4z_bridge_ks74_4_04.json",
    "inputs/prism_b1b_case1_p2_marks.json",
    "scan_reconciliation.json",
]


def sha256_file(path: str) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _strict(path: str):
    def refuse(constant):
        raise ValueError("non-RFC-8259 constant %s in %s" % (constant, path))

    with open(path, "r", encoding="utf-8") as handle:
        return json.load(handle, parse_constant=refuse)


def headline(census: dict, crosscheck: dict, replay: dict, lean: dict) -> dict:
    primary = census["windows"]["primary"]
    checks = census["checks"]
    return {
        "census_decision": census["decision"],
        "total_rows": census["total_rows"],
        "distinct_hodge_pairs": checks["C1_distinct_hodge_pairs"]["observed"],
        "primary_window": {
            "h11_min": primary["h11_min"],
            "h12_max": primary["h12_max"],
            "rows": primary["rows"],
            "distinct_pairs": primary["distinct_pairs"],
            "odd_sum_rows": primary["parity"]["odd_sum_rows"],
        },
        "sensitivity_rows": {
            ("h12_le_%d" % w["h12_max"]): w["rows"] for w in census["windows"]["sensitivity"]
        },
        "control_rows": {
            "seed_93_5": checks["C2_positive_control_seed_93_5"]["observed_rows"],
            "mirror_101_1": checks["C3_positive_control_mirror_quintic"]["observed_rows"]["(101,1)"],
            "mirror_1_101": checks["C3_positive_control_mirror_quintic"]["observed_rows"]["(1,101)"],
        },
        "crosscheck_decision": crosscheck["decision"],
        "crosscheck_checks": len(crosscheck["checks"]),
        "b2_replay_decision": replay["decision"],
        "b2_replay_checks_total": replay["checks_total"],
        "b2_replay_checks_failed": replay["checks_failed"],
        "b2_replay_not_replayed": len(replay["not_replayed"]),
        "lean_compiles": lean["checks"]["compiles"],
        "lean_mutants_killed": lean["mutants_killed"],
    }


def _load_all() -> tuple:
    census = _strict(os.path.join(HERE, "census_stage0.json"))
    pairs = _strict(os.path.join(HERE, "census_hodge_pairs.json"))
    crosscheck = _strict(os.path.join(HERE, "crosscheck_external.json"))
    replay = _strict(os.path.join(HERE, "b2_stage1_replay.json"))
    lean = _strict(os.path.join(HERE, "lean", "lean_status.json"))
    return census, pairs, crosscheck, replay, lean


def build(path: str = HANDOFF) -> dict:
    census, pairs, crosscheck, replay, lean = _load_all()
    problems = cs.verify_document(census, pairs)
    if problems:
        raise SystemExit("census does not verify: %s" % problems)
    live_replay = rb.replay(os.path.join(HERE, "inputs", "pulsar_e0375d0_stage1_pfv_results.json"))
    doc = {
        "schema": "wave25_B_handoff/1",
        "lane": "B (Link 3 route b, Kreuzer-Skarke catalogue)",
        "role": "B3 shared input inventory, replay harness and verification",
        "baseline": "origin/main 70cee3f",
        "headline": headline(census, crosscheck, live_replay, lean),
        "pinned_sha256": {name: sha256_file(os.path.join(HERE, name)) for name in PINNED_FILES},
        "replay": "python3 -I reproduce.py --offline (no network). --live re-runs the census and rebuilds the pins.",
        "scope": "Inventory, external cross-check, identity replay and scan reconciliation only. No stage 1 to stage 3 result and no C1 claim.",
    }
    with open(path, "w", encoding="utf-8") as handle:
        json.dump(doc, handle, indent=1, allow_nan=False, ensure_ascii=False)
        handle.write("\n")
    return doc


def verify(path: str = HANDOFF) -> list:
    doc = _strict(path)
    census, pairs, crosscheck, replay_committed, lean = _load_all()
    problems = list(cs.verify_document(census, pairs))
    live_replay = rb.replay(os.path.join(HERE, "inputs", "pulsar_e0375d0_stage1_pfv_results.json"))
    expected = headline(census, crosscheck, live_replay, lean)
    if doc.get("headline") != expected:
        differing = sorted(k for k in expected if doc.get("headline", {}).get(k) != expected[k])
        problems.append("headline fields differ from the pinned files: %s" % ", ".join(differing))
    if replay_committed["checks_total"] != live_replay["checks_total"] or \
            replay_committed["checks_failed"] != live_replay["checks_failed"]:
        problems.append("committed b2 replay does not match a fresh replay")
    for name, digest in doc.get("pinned_sha256", {}).items():
        if sha256_file(os.path.join(HERE, name)) != digest:
            problems.append("sha256 changed: %s" % name)
    if sorted(doc.get("pinned_sha256", {})) != sorted(PINNED_FILES):
        problems.append("pinned file list differs from PINNED_FILES")
    return problems


if __name__ == "__main__":
    if "--build" in sys.argv:
        built = build()
        print("handoff written; census", built["headline"]["census_decision"],
              "| crosscheck", built["headline"]["crosscheck_decision"],
              "| b2 replay", built["headline"]["b2_replay_decision"])
    issues = verify()
    for line in issues:
        print("MISMATCH", line)
    print("handoff verify:", "PASS" if not issues else "FAIL (%d)" % len(issues))
    raise SystemExit(1 if issues else 0)
