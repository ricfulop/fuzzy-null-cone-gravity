"""wave24_handoff.json: every field checked, one mutation per field."""
import copy
import json

import pytest

import handoff
from conftest import FOLDER

COMMITTED = json.loads((FOLDER / "wave24_handoff.json").read_text())
BUILT = handoff.build()


def mutate(v):
    if isinstance(v, bool):
        return not v
    if v is None:
        return "mutated"
    if isinstance(v, int):
        return v + 1
    if isinstance(v, float):
        return v + 1.0
    if isinstance(v, str):
        return v + "x"
    if isinstance(v, list):
        return v + ["mutated"]
    if isinstance(v, dict):
        return {**v, "zz_mutation": 1}
    raise TypeError(type(v))


def test_committed_handoff_is_current():
    assert COMMITTED == BUILT


def test_committed_handoff_validates():
    assert handoff.validate(COMMITTED) == []


def test_handoff_has_exactly_the_declared_fields():
    assert tuple(COMMITTED) == handoff.FIELDS


@pytest.mark.parametrize("field", handoff.FIELDS)
def test_one_mutation_per_field_is_caught(field):
    h = copy.deepcopy(COMMITTED)
    h[field] = mutate(h[field])
    errs = handoff.validate(h)
    assert any(f == field for f, _ in errs), errs


@pytest.mark.parametrize("field", handoff.FIELDS)
def test_dropping_a_field_is_caught(field):
    h = copy.deepcopy(COMMITTED)
    del h[field]
    assert any(f == "_keys" for f, _ in handoff.validate(h))


def test_semantic_checks_beyond_equality():
    h = copy.deepcopy(COMMITTED)
    h["candidates"]["K2"]["verdict"] = "HOLD"  # not what verdict.py gives for the literal grades
    assert any("verdict not from verdict.py" in m for f, m in handoff.validate(h) if f == "candidates")
    h = copy.deepcopy(COMMITTED)
    h["best_route"]["candidate"] = "K1"  # a NO-GO candidate
    assert any("NO-GO" in m for f, m in handoff.validate(h) if f == "best_route")


def test_key_values():
    assert COMMITTED["c1_witness"] is False
    assert COMMITTED["remote_spend_usd"] == 0 and COMMITTED["pushed"] is False and COMMITTED["pr_opened"] is False
    assert COMMITTED["gpu_spec"] is None and COMMITTED["duplicates_track_24c"] is False
    assert COMMITTED["mechanism_verdicts"] == {"KKLT": "HOLD", "HET": "HOLD", "IIA_NG": "HOLD"}
    assert COMMITTED["best_route"]["candidate"] == "K3"
    assert COMMITTED["severity_tally"] == {"CRITICAL": 0, "MAJOR": 8, "MINOR": 8, "VERIFIED_PASS": 9, "OPEN": 8}
    assert COMMITTED["tier_compatibility"]["strict_tier_A"] == []
    assert COMMITTED["cpu_core_hours"] < 16
    flips = {(f["candidate"], f["gate"]): (f["verdict_before"], f["verdict_after"]) for f in COMMITTED["grade_flips"]}
    assert flips[("K2", "G3")] == ("NO-GO (scoped)", "HOLD")
    assert flips[("H1", "G2")] == ("HOLD", "NO-GO (scoped)")
    assert COMMITTED["lean"]["ok"] and COMMITTED["lean"]["n_mutations_killed"] >= 3
