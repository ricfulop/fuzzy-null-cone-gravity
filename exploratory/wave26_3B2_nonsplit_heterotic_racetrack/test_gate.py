import pytest

from verdict import GATES, grade


@pytest.mark.parametrize("status, expected", [
    ("pass", "VACUUM-PASS"),
    ("unverified", "HOLD"),
    ("fail", "OBSTRUCTED"),
])
def test_verdict_reachable(status, expected):
    assert grade(dict.fromkeys(GATES, status)) == expected


@pytest.mark.parametrize("gate", GATES)
def test_one_input_flips_each_grade(gate):
    evidence = dict.fromkeys(GATES, "pass")
    assert grade(evidence) == "VACUUM-PASS"
    evidence[gate] = "unverified"
    assert grade(evidence) == "HOLD"
    evidence[gate] = "fail"
    assert grade(evidence) == "OBSTRUCTED"
    evidence[gate] = "pass"
    assert grade(evidence) == "VACUUM-PASS"


def test_failure_precedes_hold():
    evidence = dict.fromkeys(GATES, "unverified")
    evidence[GATES[0]] = "fail"
    assert grade(evidence) == "OBSTRUCTED"


@pytest.mark.parametrize("defect", ["missing", "extra", True])
def test_bad_evidence_rejected(defect):
    evidence = dict.fromkeys(GATES, "pass")
    if defect == "missing":
        del evidence[GATES[0]]
    elif defect == "extra":
        evidence["extra"] = "pass"
    else:
        evidence[GATES[0]] = defect
    with pytest.raises(ValueError):
        grade(evidence)
