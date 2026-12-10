"""Assemble the Wave 53 Track 3 Boundary 5 master packet and evaluate through the frozen Task-0 gate."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from verdict import GATE, HERE, PASS, canonical, digest, evaluate, parse, require

RESULTS = HERE / "results"
PACKET_OUT = RESULTS / "regulator_dictionary_packet.json"
VERDICT_OUT = RESULTS / "verdict.json"


def build_packet() -> dict:
    b5a = parse((RESULTS / "pillar_b5a.json").read_bytes())
    b5b = parse((RESULTS / "pillar_b5b.json").read_bytes())
    lean = parse((RESULTS / "lean_audit.json").read_bytes())
    gl = parse((RESULTS / "gigalean_crossref.json").read_bytes())

    return {
        "track": GATE["track"],
        "baseline_commit": GATE["baseline_commit"],
        "schema": GATE["schema"],
        "regulators": {
            "non_conflation_verified": True,
            "equated_pairs": [],
            "relation": "Four strictly distinct mathematical definitions; zero pairwise regulator identifications.",
            "definitions": {
                "R1": {
                    "role": GATE["regulators"]["R1"]["role"],
                    "mass_dimension": 0,
                    "flow_sign_dlog_dlogE": 0,
                    "preserves_higher_point_product": True,
                    "distinct_from": ["R2", "R3", "R4"],
                },
                "R2": {
                    "role": GATE["regulators"]["R2"]["role"],
                    "mass_dimension": 0,
                    "flow_sign_dlog_dlogE": 0,
                    "preserves_higher_point_product": False,
                    "non_associative_for_L_ge_2": True,
                    "distinct_from": ["R1", "R3", "R4"],
                },
                "R3": {
                    "role": GATE["regulators"]["R3"]["role"],
                    "mass_dimension": 1,
                    "flow_sign_dlog_dlogE": 1,
                    "unit": "GeV",
                    "distinct_from": ["R1", "R2", "R4"],
                },
                "R4": {
                    "role": GATE["regulators"]["R4"]["role"],
                    "mass_dimension": 0,
                    "flow_sign_dlog_dlogE": -2,
                    "unit": "integer_horizon_level",
                    "distinct_from": ["R1", "R2", "R3"],
                },
            },
        },
        "pillar_b5a": b5a,
        "pillar_b5b": b5b,
        "lean_audit": lean,
        "gigalean_crossref": gl,
    }


def main(checking: bool = False) -> None:
    packet = build_packet()
    outcome = evaluate(packet)
    require(outcome == {"verdict": PASS}, f"frozen gate rejected packet: {outcome}")

    packet_blob = (json.dumps(packet, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()
    verdict_record = {
        "track": GATE["track"],
        "baseline_commit": GATE["baseline_commit"],
        "verdict": outcome["verdict"],
        "packet_sha256": digest(canonical(packet)),
        "frozen_gate_sha256": {
            "design_gate.json": digest((HERE / "design_gate.json").read_bytes()),
            "verdict.py": digest((HERE / "verdict.py").read_bytes()),
            "tests/test_gate.py": digest((HERE / "tests/test_gate.py").read_bytes()),
        },
        "summary": {
            "bandlimits": packet["pillar_b5a"]["bandlimits"],
            "L2_quartic_rel_sq": packet["pillar_b5a"]["counterexamples"]["L2_quartic_P2"]["relative_missing_sq"],
            "L4_sextic_missing": packet["pillar_b5a"]["counterexamples"]["L4_sextic_P2"]["missing"],
            "L6_octic_missing": packet["pillar_b5a"]["counterexamples"]["L6_octic_P2"]["missing"],
            "r3_threshold_count": len(packet["pillar_b5b"]["r3_thresholds"]),
            "r4_rung_count": len(packet["pillar_b5b"]["r4_horizon_rungs"]),
            "r4_admitted_count": packet["pillar_b5b"]["area_floors"]["admitted_rungs_count"],
            "lean_theorems": packet["lean_audit"]["theorems"],
            "lean_mutations_killed": packet["lean_audit"]["semantic_mutations_killed"],
            "lean_axioms": packet["lean_audit"]["axioms"],
            "gigalean_files": packet["gigalean_crossref"]["total_records"],
            "gigalean_declarations": packet["gigalean_crossref"]["total_declarations"],
            "gigalean_vbm_writes": packet["gigalean_crossref"]["vbm_writes_performed"],
        },
    }
    verdict_blob = (json.dumps(verdict_record, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()

    if checking:
        require(PACKET_OUT.is_file() and VERDICT_OUT.is_file(), "missing packet or verdict JSON")
        saved_pkt = parse(PACKET_OUT.read_bytes())
        saved_vrd = parse(VERDICT_OUT.read_bytes())
        require(evaluate(saved_pkt) == {"verdict": PASS}, "saved packet failed frozen gate")
        require(digest(canonical(saved_pkt)) == digest(canonical(packet)), "regulator_dictionary_packet.json drift")
        require(digest(canonical(saved_vrd)) == digest(canonical(verdict_record)), "verdict.json drift")
    else:
        RESULTS.mkdir(exist_ok=True)
        PACKET_OUT.write_bytes(packet_blob)
        VERDICT_OUT.write_bytes(verdict_blob)

    print(f"Frozen Task-0 gate verdict: {verdict_record['verdict']} (packet_sha256={verdict_record['packet_sha256'][:16]}...)")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--check", action="store_true")
    main(p.parse_args().check)
