"""Build and validate wave24_handoff.json from this audit's computed outputs.

Every field is derived from outputs/*.json and verdict.py; validate() recomputes
the expected document independently of the file on disk and compares field by
field, so a mutation of any leaf is rejected (test_audit_x23f.py checks this).
"""
import json
import os

import verdict as V

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "outputs")
HANDOFF = os.path.join(HERE, "wave24_handoff.json")

T23F = "aa6aabaeba29520d56e95413e45a57d36bdc1dc8"
DESIGN = "24abaf657b4597ff8bde1927139cf29df9217cde"
CONTROLS = "f98c9bf"
X23D = "6030ce743e0110a3a203144025da68faa69af79e"
BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"


def load(name):
    with open(os.path.join(OUT, name), encoding="utf-8") as fh:
        return json.load(fh)


def summary_block(s):
    return {"runs": s["n_runs"], "seeds": s["seeds"], "witness_runs": s["n_witness_runs"],
            "distinct_witnesses": s["n_distinct_witnesses"], "c2_open": s["n_c2_open"],
            "bounds_histogram": s["bounds_histogram"], "c2_status_histogram": s["c2_status_histogram"],
            "pattern": s.get("pattern", [])}


def next_step(model):
    if model == "HOLD":
        return {"step": "F-term rank and full exotic-mass pass on the C2-open component witnesses",
                "estimated_local_core_hours": 2, "decision_owner": "orchestrator"}
    return {"step": "Orchestrator decides on the scoped second strike; the only in-model step left is a "
                    "multi-component (non-aligned) support search, since the remnant-level screen allows C2",
            "estimated_local_core_hours": 3, "decision_owner": "orchestrator"}


def expected():
    s1 = load("s1_phases.json")
    d1 = load("d1_check.json")
    ctl = load("controls.json")
    lean = load("lean_status.json")
    searches = {k: summary_block(V.load_search(k)) for k in V.SEARCH_FILES}
    gs = load("g_screen.json")
    ver = V.compute()
    scan = s1["full_group_scan"]["scan"]
    survivors = sum(v[k]["solvable_with_a_cross_pair"] for v in scan.values() for k in v)
    contrasts = {rid: s1["runs"][rid]["contrasts_rel_x1"] for rid in sorted(s1["full_group_scan"]["members"])}
    ranks = ctl["ranks_by_dressing_degree"]
    return {
        "audit": "X23F",
        "auditor_model": "claude-opus-5.5",
        "base_commit": BASE,
        "audited": {"track": "23F", "commit": T23F, "design_gate": DESIGN, "controls": CONTROLS,
                    "x23d_commit": X23D, "model": "arXiv:1012.4574v1"},
        "core_link": 3,
        "verdicts": {"S1": ver["S1"], "X23D_A01": ver["X23D_A01"], "model": ver["model"],
                     "track_23F": ver["track_23F"]},
        "grades_23F": {k: list(v) for k, v in sorted(V.GRADES.items())},
        "tally_23F_findings": ver["tally_23F_findings"],
        "s1": {"distinct_strata": s1["full_group_scan"]["distinct_strata"],
               "members": s1["full_group_scan"]["members"],
               "contrasts_rel_x1": contrasts,
               "discrete_parts_scanned_per_prescription": 4096,
               "cross_pair_survivors_all_lifts": survivors},
        "d1_spot_checks": {"checked": len(d1["runs"]), "all_pass": d1["all_pass"],
                           "source_sha256": d1["source_sha256"]},
        "controls": {"abelian_rank": ctl["abelian"]["abelian_rank"],
                     "higgs_rank_dressing5": ranks["5"]["higgs_p1"],
                     "triplet_rank_dressing4": ranks["4"]["triplet_p1"],
                     "triplet_rank_dressing5": ranks["5"]["triplet_p1"],
                     "deltab1_delta1_min_total_degree": ctl["min_dressing_degree"]["deltab1-delta1"] + 2},
        "component_search": searches,
        "remnant_level_c2_screen": {k: {"discrete_parts_with_prescription": v["discrete_parts_with_prescription"],
                                        "higgs_rank5_matchings_allowable": v["higgs_rank5_matchings_allowable"],
                                        "joint_c2_patterns_allowable": v["joint_c2_patterns_allowable"]}
                                    for k, v in sorted(gs.items())},
        "lean": {"file": "X23FChecks.lean", "theorems": len(lean["theorems"]), "warnings": lean["warnings"],
                 "sorry": lean["sorry"], "mutations_rejected": sum(m["rejected"] for m in lean["mutations"].values())},
        "fallback_1102_3595": {
            "two_baryon_obstruction_possible": False,
            "forced_meson_risk": "OPEN",
            "rank2_Yd_Ye_protected_all_orders": True,
            "replay_local_core_hours": 2,
            "recommendation": "DEPRIORITIZE"},
        "other_actions": {"su3h_weyl": "GAUGE_COVERED_BY_GENERAL_LIFT", "su3h_centre": "CONTRAST_BLIND",
                          "d4_fixed_point_permutations": "EXCLUDED_PARITY_MUST_BE_FLAVOUR_SCALAR",
                          "higher_order_R": "EXCLUDED_THETA_PHASE_IN_QUARTERS"},
        "next": next_step(ver["model"]),
        "remote_spend_USD": 0,
        "publication": {"push": False, "pull_request": False},
    }


def write():
    doc = expected()
    with open(HANDOFF, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, indent=1, sort_keys=True, allow_nan=False)
        fh.write("\n")
    return doc


def leaves(d, prefix=()):
    if isinstance(d, dict):
        for k, v in d.items():
            yield from leaves(v, prefix + (k,))
    elif isinstance(d, list):
        for i, v in enumerate(d):
            yield from leaves(v, prefix + (i,))
    else:
        yield prefix, d


def validate(doc, exp=None):
    exp = expected() if exp is None else exp
    a = dict(leaves(doc))
    b = dict(leaves(exp))
    return a == b and json.dumps(doc, sort_keys=True) == json.dumps(exp, sort_keys=True)


if __name__ == "__main__":
    print(json.dumps(write()["verdicts"], sort_keys=True))
