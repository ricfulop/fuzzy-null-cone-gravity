"""Protect the separation of upstream replay, new witnesses, and historical counts."""

import json
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))

from verdict import rollup_verdict, schema_verdict


def evidence(filename):
    return json.loads((HERE / "results" / filename).read_bytes())


def test_schema_replays_and_independent_gate():
    audit = evidence("schema_l7.json")
    card = evidence("toe_master_card_waves1_55.json")
    assert audit["replay"]["upstream_tests"] == 10
    assert audit["replay"]["upstream_mutations_killed"] == 36
    assert audit["replay"]["clean_payloads"] == 2
    assert card["schema_verdict"] == schema_verdict(audit["replay"], audit["fixtures"]) == "REFUTED"


def test_record_and_bundle_surfaces_are_represented():
    rows = evidence("schema_l7.json")["fixtures"]
    accepts = [row for row in rows if row["outcome"] == "wrong_acceptance"]
    assert {row["surface"] for row in accepts} == {"full bundle API", "record CLI"}
    assert len(rows) >= 12


@pytest.mark.parametrize("name", ["F0", "F1", "F2", "F3", "F123"])
def test_counterfactuals_without_advanced_credit(name):
    case = evidence("schema_l7.json")["counterfactuals"][name]
    assert case["credited_heads"] == 7
    assert case["record"] == "PARTIAL_R3"
    assert case["pinned_pr107_bundle"] == "INVALID_FAIL_CLOSED"


def test_ledger_gate_blocks_unreconciled_baseline():
    card = evidence("toe_master_card_waves1_55.json")
    ledger = card["lean_ledger"]
    groups = card["rollup_groups"]
    assert ledger["pr_delta_reconciles"]
    assert ledger["base"] + ledger["new"] == ledger["total"]
    assert ledger["claimed_base_plus_new"] - ledger["total"] == -ledger["base_discrepancy"]
    assert len(card["verified_prs"]) == 18
    assert groups["artifact_digests"]
    assert groups["lean_ledger"] is False
    assert card["rollup_verdict"] == rollup_verdict(groups, card["verified_prs"], ledger)


def test_eight_configurations_do_not_establish_eight_external_legs():
    card = evidence("toe_master_card_waves1_55.json")
    b4 = card["claims"]["boundary_4"]
    assert b4["invariants"]["amplitude_kinematic_points"] == 8
    assert b4["invariants"]["amplitude_external_legs"] == 6
    assert b4["checks"]["eight_kinematic_points_mhv_nmhv"]
    assert not b4["checks"]["eight_external_legs_mhv_nmhv"]
