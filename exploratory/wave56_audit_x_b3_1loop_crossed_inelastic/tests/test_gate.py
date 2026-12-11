"""Frozen Task-0 gate tests for Wave 56 Track 2A (Schema v5 v4 guards)."""
from __future__ import annotations

import copy
import json
import math
from pathlib import Path
import sys

import pytest

LANE_ROOT = Path(__file__).resolve().parents[1]
if str(LANE_ROOT) not in sys.path:
    sys.path.insert(0, str(LANE_ROOT))

from verdict import (
    AMENDED,
    DESIGN,
    INVALID,
    REFUTED,
    VERIFIED,
    classify_bytes,
    digest,
)

ZERO_HASH = "0" * 64


def base_evidence() -> dict:
    return {
        "schema_version": 1,
        "custody": {k: "pass" for k in DESIGN["custody_keys"]},
        "verification": {k: "pass" for k in DESIGN["verification_keys"]},
        "decisive": {k: "clear" for k in DESIGN["decisive_keys"]},
        "counterfactuals": {k: DESIGN["target"]["verdict"] for k in DESIGN["counterfactual_keys"]},
        "flags": {
            "verifier_hardening_gap": False,
            "scope_amendment_required": False,
        },
        "counts": {
            "target_pytest_passed": 32,
            "tamper_fixtures_total": 24,
            "tamper_fixtures_rejected": 24,
            "tamper_bypasses_found": 0,
            "gamma_reflection_probes": 26,
            "anchors_rebuilt": 220,
            "blocks_rebuilt": 517,
            "target_lean_theorems": 26,
            "target_lean_mutations_killed": 26,
            "audit_lean_theorems": 24,
            "audit_lean_mutations_killed": 24,
            "audit_lean_axioms": 0,
            "audit_lean_imports": 0,
            "audit_lean_sorry": 0,
            "audit_lean_warnings": 0,
            "gigalean_pins_checked": 3,
            "gigalean_vbm_writes": 0,
            "figures_rendered": 2,
            "paid_spend_usd": 0,
        },
        "metrics": {k: 1e-15 for k in DESIGN["metric_keys"]},
        "artifact_digests": {k: ZERO_HASH for k in DESIGN["required_artifact_digests"]},
    }


def dump(doc: dict) -> bytes:
    return json.dumps(doc, allow_nan=True).encode("utf-8")


def test_verified_when_all_clear():
    res = classify_bytes(dump(base_evidence()))
    assert res["verdict"] == VERIFIED


def test_amended_on_hardening_gap_or_scope_amendment():
    doc = base_evidence()
    doc["flags"]["scope_amendment_required"] = True
    assert classify_bytes(dump(doc))["verdict"] == AMENDED

    doc2 = base_evidence()
    doc2["counts"]["tamper_fixtures_rejected"] = 22
    doc2["counts"]["tamper_bypasses_found"] = 2
    doc2["flags"]["verifier_hardening_gap"] = True
    assert classify_bytes(dump(doc2))["verdict"] == AMENDED


def test_amended_on_unresolved_verification():
    doc = base_evidence()
    doc["verification"]["probe3a_ir_subtracted_dispersion"] = "unresolved"
    assert classify_bytes(dump(doc))["verdict"] == AMENDED


def test_refuted_on_decisive_witness():
    doc = base_evidence()
    doc["decisive"]["physics_or_control_contradiction"] = "witness"
    assert classify_bytes(dump(doc))["verdict"] == REFUTED


def test_refuted_on_counterfactual_flip():
    doc = base_evidence()
    doc["counterfactuals"]["F2"] = "BOUNDARY3_1LOOP_OBSTRUCTED"
    doc["decisive"]["counterfactual_verdict_flip"] = "witness"
    assert classify_bytes(dump(doc))["verdict"] == REFUTED


def test_invalid_on_custody_failure():
    doc = base_evidence()
    doc["custody"]["forbidden_ancestors_absent"] = "fail"
    assert classify_bytes(dump(doc))["verdict"] == INVALID


HOSTILE_MUTATIONS = [
    (("schema_version",), True),
    (("schema_version",), 2),
    (("counts", "target_pytest_passed"), True),
    (("counts", "audit_lean_axioms"), False),
    (("counts", "paid_spend_usd"), 1),
    (("counts", "gigalean_vbm_writes"), 1),
    (("counts", "tamper_fixtures_total"), -1),
    (("counts", "audit_lean_theorems"), 24.0),
    (("counts", "blocks_rebuilt"), "517"),
    (("counts", "audit_lean_sorry"), 1),
    (("counts", "audit_lean_warnings"), 1),
    (("counts", "audit_lean_imports"), 1),
    (("counts", "audit_lean_mutations_killed"), 23),
    (("counts", "extra_count"), 0),
    (("metrics", "gamma_reflection_max_rel_err"), False),
    (("metrics", "tree_anchor_max_drift"), -1e-12),
    (("metrics", "cayley_max_unitarity_err"), math.nan),
    (("metrics", "cayley_max_optical_err"), math.inf),
    (("metrics", "ews_max_gauge_shift"), -math.inf),
    (("metrics", "schwarzschild_2pm_rel_err"), "1e-15"),
    (("metrics", "extra_metric"), 0.0),
    (("flags", "verifier_hardening_gap"), 0),
    (("flags", "scope_amendment_required"), "false"),
    (("flags", "extra_flag"), False),
    (("custody", "unknown_custody"), "pass"),
    (("verification", "probe1_fresh_replay"), "ok"),
    (("decisive", "fresh_replay_failure"), "pass"),
    (("counterfactuals", "F0"), "UNKNOWN_VERDICT"),
    (("artifact_digests", "results/probe1.json"), "a" * 63),
    (("artifact_digests", "results/probe1.json"), "A" * 64),
    (("artifact_digests", "results/probe1.json"), "g" * 64),
    (("artifact_digests", "results/extra.json"), ZERO_HASH),
    (("undeclared_top",), 123),
]


@pytest.mark.parametrize(("path", "value"), HOSTILE_MUTATIONS)
def test_schema_v5_v4_rejects_hostile_mutations(path, value):
    doc = copy.deepcopy(base_evidence())
    node = doc
    for key in path[:-1]:
        node = node[key]
    node[path[-1]] = value
    res = classify_bytes(dump(doc))
    assert res["verdict"] == INVALID
    assert "error" in res


@pytest.mark.parametrize(
    "raw",
    [
        b'{"schema_version":1,"schema_version":1}',
        b'{"schema_version":1,"x":NaN}',
        b'{"schema_version":1,"x":Infinity}',
        b'{"schema_version":1,"x":1e999}',
        b'\xef\xbb\xbf{"schema_version":1}',
        b'{"schema_version":1}\x00',
        b'{"\xc3\xa9":1}',
        b"[1, 2, 3]",
        b"not json",
    ],
)
def test_schema_v5_v4_rejects_malformed_json(raw):
    res = classify_bytes(raw)
    assert res["verdict"] == INVALID
    assert "error" in res


def test_inconsistent_tamper_and_counterfactual_invariants():
    doc = base_evidence()
    doc["counts"]["tamper_bypasses_found"] = 1
    doc["counts"]["tamper_fixtures_rejected"] = 23
    assert classify_bytes(dump(doc))["verdict"] == INVALID

    doc2 = base_evidence()
    doc2["counts"]["tamper_fixtures_rejected"] = 20
    assert classify_bytes(dump(doc2))["verdict"] == INVALID

    doc3 = base_evidence()
    doc3["counterfactuals"]["F1"] = "BOUNDARY3_1LOOP_OBSTRUCTED"
    assert classify_bytes(dump(doc3))["verdict"] == INVALID


def test_on_disk_digest_verification(tmp_path: Path):
    doc = base_evidence()
    for rel in DESIGN["required_artifact_digests"]:
        target = tmp_path / rel
        target.parent.mkdir(parents=True, exist_ok=True)
        payload = f"artifact:{rel}\n".encode("utf-8")
        target.write_bytes(payload)
        doc["artifact_digests"][rel] = digest(payload)

    assert classify_bytes(dump(doc), root_dir=tmp_path)["verdict"] == VERIFIED

    (tmp_path / "results/probe1.json").write_bytes(b"tampered\n")
    res = classify_bytes(dump(doc), root_dir=tmp_path)
    assert res["verdict"] == INVALID
    assert "SHA-256 mismatch" in res["error"]

    (tmp_path / "results/probe2.json").unlink()
    res2 = classify_bytes(dump(doc), root_dir=tmp_path)
    assert res2["verdict"] == INVALID


def test_live_evidence_if_present():
    ev = LANE_ROOT / "results/evidence.json"
    if not ev.is_file():
        return
    res = classify_bytes(ev.read_bytes(), root_dir=LANE_ROOT)
    assert res["verdict"] in {VERIFIED, AMENDED, REFUTED}
    assert "error" not in res
