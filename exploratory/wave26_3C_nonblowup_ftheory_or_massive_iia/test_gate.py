"""Synthetic routing controls are separate from physical audit evidence."""

import pytest

from verdict import GATE, REQUIREMENTS, evaluate


def row(lane, grade="OPEN", suffix=""):
    return {
        "id": lane + suffix,
        "lane": lane,
        "scope": "Synthetic routing control",
        "checks": {
            name: {"grade": grade, "evidence": "Test fixture"}
            for name in REQUIREMENTS[lane]
        },
    }


def payload(*rows):
    return {"rows": list(rows), "fabricated_proxy_spectrum_used": False}


def flip(candidate, check, grade):
    candidate["checks"][check]["grade"] = grade


@pytest.mark.parametrize("lane", REQUIREMENTS)
def test_all_pass_and_each_live_veto(lane):
    for name in REQUIREMENTS[lane]:
        candidate = row(lane, "PASS")
        assert evaluate(payload(candidate)) == "LINK3_FULL_PASS"
        flip(candidate, name, "OPEN")
        assert evaluate(payload(candidate)) == "PARTIAL_HOLD"
        flip(candidate, name, "FAIL")
        assert evaluate(payload(candidate)) == "INSUFFICIENT_EVIDENCE"


@pytest.mark.parametrize("lane", REQUIREMENTS)
def test_partial_insufficient_error_flip(lane):
    candidate = row(lane)
    assert evaluate(payload(candidate)) == "INSUFFICIENT_EVIDENCE"
    name = REQUIREMENTS[lane][0]
    flip(candidate, name, "PASS")
    assert evaluate(payload(candidate)) == "PARTIAL_HOLD"
    flip(candidate, name, True)
    assert evaluate(payload(candidate)) == "GATE_ERROR"


def test_scoped_obstruction_live_flip():
    a, b = row("A", "FAIL"), row("B")
    name = REQUIREMENTS["B"][0]
    assert evaluate(payload(a, b)) == "INSUFFICIENT_EVIDENCE"
    flip(b, name, "FAIL")
    assert evaluate(payload(a, b)) == "SCOPED_OBSTRUCTION"
    flip(b, name, "PASS")
    assert evaluate(payload(a, b)) == "PARTIAL_HOLD"


def test_no_pooling_across_rows():
    a, b = row("B", "PASS", "1"), row("B", "PASS", "2")
    flip(a, REQUIREMENTS["B"][0], "OPEN")
    flip(b, REQUIREMENTS["B"][1], "OPEN")
    assert evaluate(payload(a, b)) == "PARTIAL_HOLD"


@pytest.mark.parametrize("proxy", [True, 0, None, "false"])
def test_proxy_and_malformed_are_errors(proxy):
    data = payload(row("A", "PASS"))
    data["fabricated_proxy_spectrum_used"] = proxy
    assert evaluate(data) == "GATE_ERROR"


def test_declared_verdicts_reachable():
    fixtures = ({}, payload(row("B", "PASS")), payload(row("A", "FAIL"), row("B", "FAIL")),
                payload(row("B", "OPEN"), row("A", "PASS")), payload())
    flip(fixtures[3]["rows"][1], REQUIREMENTS["A"][0], "OPEN")
    assert [evaluate(item) for item in fixtures] == GATE["verdicts_in_precedence_order"]
