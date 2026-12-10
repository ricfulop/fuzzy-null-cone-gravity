"""Task-0 verdict rules. Inputs are observations from the independent runners."""

import json
from pathlib import Path

DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text())


def schema_verdict(replay, fixtures):
    design = DESIGN["schema"]
    ids = [row["id"] for row in fixtures]
    if len(set(ids)) != len(ids):
        raise ValueError("fixture IDs must be distinct")
    outcomes = {row["outcome"] for row in fixtures}
    if not outcomes <= set(design["fixture_outcomes"]):
        raise ValueError("unknown fixture outcome")
    if outcomes & {"wrong_acceptance", "wrong_rejection"}:
        return "REFUTED"
    mismatched = any(
        key in replay and replay[key] is not None
        and (type(replay[key]) is not int or replay[key] != count)
        for key, count in design["replay"].items()
    )
    if "binding_gap" in outcomes or mismatched:
        return "AMENDED"
    enough_fixtures = set(
        f"L7-{index:02d}" for index in range(1, design["minimum_l7_fixtures"] + 1)
    ) <= set(ids)
    if (
        not enough_fixtures
        or "unavailable" in outcomes
        or any(replay.get(key) is None for key in design["replay"])
    ):
        return "INCOMPLETE"
    return "CONFIRMED"


def rollup_verdict(groups, verified_prs, ledger):
    design = DESIGN["rollup"]
    base = ledger.get("base")
    new = ledger.get("new")
    total = ledger.get("total")
    ledger_matches = (
        type(base) is int and type(new) is int and type(total) is int
        and base == design["expected_base_main_theorems"]
        and new >= design["minimum_new_theorems"]
        and total == base + new
    )
    if (
        all(groups.get(group) is True for group in design["required_groups"])
        and set(verified_prs) == set(design["required_prs"])
        and ledger_matches
    ):
        return "MASTER_ROLLUP_VERIFIED"
    return "MASTER_ROLLUP_NOT_VERIFIED"
