"""Check that the audit ledgers retain the observed witnesses and controls."""
import json
from pathlib import Path

RESULTS = Path(__file__).resolve().parents[1] / "results"


def read(name):
    return json.loads((RESULTS / f"{name}.json").read_bytes())


def test_level6_preserves_false_semantic_kill_witness():
    evidence = read("level6")
    rows = {row["id"]: row for row in evidence["rows"]}
    assert len(rows) == 39
    assert sum(row["accepted"] for row in rows.values()) == 22
    assert rows["L6-20"]["accepted"] is True
    assert rows["L6-20"]["invariant"] == "LEAN"
    assert rows["L6-20"]["target"] == "lean_audit"
    assert evidence["live_lean_claims"]["flipped_claim"]["status"] == 0
    assert evidence["live_lean_claims"]["genuine_negative_control"]["killed"] is True
    assert rows["L6-22"]["accepted"] is False


def test_regression_counts_and_independent_live_pins():
    replay = read("regression")["isolated"]
    assert replay["matrix"]["total_rejected"] == 71
    assert replay["pin_bonus"]["cli_rejected"] is True
    assert replay["clean_pr107"] == replay["clean_pr109"] == "SCHEMA_V5_R2_VERIFIED"
    live = read("live_pins")
    assert live["pins_matched"] == live["archived_heads_matched"] == 12
    assert live["declarations_matched"] == 320
    assert live["vbm_writes"] == 0


def test_counterfactuals_and_kernel_reports():
    evidence = read("counterfactuals")
    assert len(evidence["synthetic"]) == 124
    assert set(evidence["documented"]) >= {"F0", "F1", "F2", "F3", "F123"}
    for row in [*evidence["documented"].values(), *evidence["synthetic"]]:
        assert row["observed"]["verdict"] == row["expected"]
    lean = read("lean")
    for key, count in [("upstream", 28), ("independent", 24)]:
        assert lean[key]["theorems"] == lean[key]["mutations_killed"] == count
        assert lean[key]["axioms"] == []
