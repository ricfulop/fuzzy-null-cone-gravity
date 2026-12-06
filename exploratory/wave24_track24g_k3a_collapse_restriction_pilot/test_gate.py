"""Reachability and a single input grade flip under the frozen rubric."""

from verdict import CHECKS, continuation, phase, pilot, recommendation


def test_frozen_grade_flip():
    grades = dict.fromkeys(CHECKS, "PASS")
    grades["charge_margin"] = "PROVISIONAL"
    assert pilot([phase([grades], "PASS")]) == "PASS"
    assert continuation(pilot([phase([grades], "PASS")])) == "AUTHORIZED"
    grades["restriction"] = "OPEN"
    assert pilot([phase([grades], "PASS")]) == "INCOMPLETE"
    assert continuation(pilot([phase([grades], "PASS")])) == "STOPPED-BY-STAGE-1"
    grades["restriction"] = "CERTIFIED_OBSTRUCTION"
    assert phase([grades], "PASS") == "STRUCTURAL-OBSTRUCTION"
    assert pilot([phase([grades], "PASS")]) == "SEARCH-EXHAUSTED"
    assert recommendation("PASS", "PASS") == "PASS"
    assert recommendation("PASS", "OPEN") == "HOLD"
