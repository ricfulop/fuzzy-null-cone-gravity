"""Frozen reducer behavior at each decision boundary."""

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from verdict import DESIGN, rollup_verdict, schema_verdict


@pytest.mark.parametrize("outcome,expected", [
    ("holds", "CONFIRMED"),
    ("wrong_acceptance", "REFUTED"),
    ("wrong_rejection", "REFUTED"),
    ("binding_gap", "AMENDED"),
    ("unavailable", "INCOMPLETE"),
])
def test_schema_outcomes(outcome, expected):
    rows = [{"id": f"L7-{i:02d}", "outcome": "holds"} for i in range(1, 13)]
    rows[-1]["outcome"] = outcome
    assert schema_verdict(DESIGN["schema"]["replay"], rows) == expected


def test_replay_count_mismatch_and_missing_observation():
    replay = dict(DESIGN["schema"]["replay"])
    replay.pop("upstream_theorems")
    assert schema_verdict(replay, []) == "INCOMPLETE"
    replay["upstream_theorems"] = 35
    assert schema_verdict(replay, []) == "AMENDED"
    assert schema_verdict(replay, [{"id": "L7-01", "outcome": "wrong_acceptance"}]) == "REFUTED"


def test_rollup_requires_prs_groups_and_reconciled_sum():
    design = DESIGN["rollup"]
    groups = dict.fromkeys(design["required_groups"], True)
    prs = design["required_prs"]
    ledger = {"base": 9319, "new": 24, "total": 9343}
    assert rollup_verdict(groups, prs, ledger) == "MASTER_ROLLUP_VERIFIED"
    assert rollup_verdict(groups, prs[:-1], ledger) == "MASTER_ROLLUP_NOT_VERIFIED"
    assert rollup_verdict(groups, prs, dict(ledger, total=9344)) == "MASTER_ROLLUP_NOT_VERIFIED"
    assert rollup_verdict(dict(groups, lean_ledger=False), prs, ledger) == "MASTER_ROLLUP_NOT_VERIFIED"
