"""Grade measurements before deciding scientific dispositions."""
import csv
from collections import Counter
from fractions import Fraction as Q

from audit_io import HERE, read, write

EXPECTED_CHANNEL = tuple(map(Q, ("313/2500", "629/20000", "0", "0")))
EXPECTED_COUNTS = [4096, 12673, 20492, 45973]


def count_matches(records):
    return sum(r["got"] == r["expected"] and not r["crashed"] for r in records)


def measured_grades():
    threshold = Q(read("audit_design.json")["origin_margin"])
    channel = read("channel.json")
    hard = read("h10.json")
    reg = read("regularity.json")
    c5 = read("c5_adversaries.json")
    replay = read("upstream_c5_git.json")
    provenance = read("provenance.json")
    upstream = read("upstream_status.json")
    raw_count = count_matches(replay["raw_unreviewed"])
    frozen_count = count_matches([record for group in replay["groups"].values() for record in group])
    pieces_regular = all(Q(r["det_min"])*Q(r["det_max"]) > 0 for r in reg["pieces"].values())
    g0 = all(Q(piece["min_slack"]) > threshold for piece in hard["pieces"].values())
    channel_values = tuple(Q(channel["row_coefficients"][r]) for r in ("R1", "R2", "R3", "R4"))
    adversarial_mismatches = [
        name for name, rec in c5["records"].items()
        if any(rec[mode]["qualified_class"] != rec["expected"] for mode in ("git", "archive"))
    ]
    v02 = c5["archive_vseries_changes"].get("V02_sha256_only_binding_replay")
    definition = c5["link1_definition"]
    r5 = read("r5.json")["cf3"]
    return {
        "H10": "PASS" if g0 else "FAIL",
        "G1": "PASS" if (channel["bkz_612_A_coefficient"] == -1 and channel["mutant_A_coefficient"] == -2
                         and Q(channel["bosonic_slack"][0]) > threshold
                         and not channel["nonzero_a3_in_accepted_archived"]) else "FAIL",
        "G2_literal": "PASS" if not any(channel_values[:2]) and all(channel_values[2:]) else "FAIL",
        "G2_channel": "CONFIRMED" if channel_values == EXPECTED_CHANNEL else "REFUTED",
        "G3": "PASS" if (pieces_regular and reg["archived_all_tiled_rho_le_quarter"]
                         and list(reg["archived_leaf_counts"].values()) == EXPECTED_COUNTS
                         and provenance["archived_leaf_counts"] == reg["archived_leaf_counts"]
                         and provenance["archived_widths_equal"]) else "FAIL",
        "G4": "DESIGN-UNREACHABLE" if pieces_regular and g0 else "OPEN",
        "kernel": "CONFIRMED" if (hard["primary"]["R3"] == hard["diagnostic"]["R1"]
                                  and hard["primary"]["R4"] == hard["diagnostic"]["R2"]
                                  and all(Q(p["diagnostic_min_slack"]) > threshold for p in hard["pieces"].values()))
                   else "REFUTED",
        "C5_replay": "PASS" if (raw_count, frozen_count) == (37, 85) else "FAIL",
        "C5_adversaries": "PASS" if not adversarial_mismatches else "FAIL",
        "C5_SHA_portability": "FAIL" if v02 else "PASS",
        "C5_LINK1_definition": "PASS" if (definition["synthetic_positive"] == "LINK1-PASS"
                                         and definition["single_item_ir_list"] == "LINK1-CONDITIONAL"
                                         and definition["definition_bytes_digest_mismatch"] == "LINK1-CONDITIONAL") else "FAIL",
        "LINK1_production": replay["link1_checks"]["production_with_fixture_refs"],
        "R5_construction": "DEFER" if min(bound[-1] for bound in r5["abs_a3_by_piece_edges"]) >
                                      channel["bkz_abs_a3_at_bosonic_f00"] else "REVIEW",
        "freeze": "PASS" if (all(provenance["gate_pins"].values()) and provenance["design_identical"]
                             and not provenance["new_production_results_at_gate"]) else "FAIL",
        "upstream_reproduction": "PASS" if upstream["reproduce"]["exit"] == 0 else "FAIL",
    }


def decisions(grades):
    c5 = all(grades[key] == "PASS" for key in
             ("C5_replay", "C5_adversaries", "C5_SHA_portability", "C5_LINK1_definition"))
    if grades["G4"] == "DESIGN-UNREACHABLE" and grades["G2_channel"] == "CONFIRMED":
        pilot = "PILOT-FAIL AMENDED: literal failure, corrected channel and unreachable design"
    elif grades["G4"] == "CERTIFIED" and all(grades[k] == "PASS" for k in ("H10", "G1", "G3", "G2_literal")):
        pilot = "A3-BOUND-CERTIFIED"
    else:
        pilot = "INCOMPLETE: review channel and joint-bound evidence"
    return {"pilot": pilot, "C5_v2_1": "READY" if c5 else "NOT-READY",
            "H10": "CLOSED CONFIRMED" if grades["H10"] == "PASS" else "OPEN",
            "F01": grades["G2_channel"],
            "X24H_X01": {"CONFIRMED": "REFUTED", "REFUTED": "REVIEW"}[grades["G2_channel"]],
            "F02": "CONFIRMED-GENERAL" if grades["G4"] == "DESIGN-UNREACHABLE" else "OPEN",
            "F04": grades["kernel"], "Link1": grades["LINK1_production"],
            "L1_g": "CERTIFIED" if grades["LINK1_production"] == "LINK1-PASS" else "OPEN",
            "next": "nonmaximal graviton contacts and a3 Born dressings" if grades["R5_construction"] == "DEFER"
                    else "review fifth-row pilot"}


def handoff():
    grades = measured_grades()
    physics = read("regularity.json")
    with (HERE / "findings.tsv").open() as file:
        tally = Counter(rec["severity"] for rec in csv.DictReader(file, delimiter="\t"))
    r5 = read("r5.json")
    return {
        "audit": "X24J",
        "scope": "Four frozen 24E row functionals in the capped finite-transfer model",
        "grades": grades, "decisions": decisions(grades),
        "severity": {k: tally[k] for k in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")},
        "a3sq_column": read("channel.json")["row_coefficients"],
        "archived_leaves": sum(physics["archived_leaf_counts"].values()),
        "min_slack_by_piece": {p: r["min_slack"] for p, r in read("h10.json")["pieces"].items()},
        "conditional_A_upper_if_A_le_g0": {p: r["conditional_A_upper_if_A_le_g0"] for p, r in physics["pieces"].items()},
        "R5_tree_float": {family: {"cond_2": r["cond_2"], "schur": r["schur"]} for family, r in r5.items()},
        "next_pilot_core_hours": 2, "continuation_estimate_core_hours": [4, 8],
        "remote_usd": read("cpu_ledger.json")["remote_usd"],
        "upstream_commit": read("provenance.json")["release"],
        "evidence": ["report.md", "findings.tsv", "decisions.tsv", "channel.json", "h10.json", "regularity.json",
                     "r5.json", "c5_adversaries.json", "upstream_c5_git.json", "upstream_status.json",
                     "lean_status.json", "provenance.json", "sources.tsv"],
    }


if __name__ == "__main__":
    write("wave24_handoff.json", handoff())
