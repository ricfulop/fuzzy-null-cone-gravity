"""Exercise every verdict and flip every required gate on the live grader."""

import pytest

from verdict import GATES, read_json, verdict


def test_reachability():
    for grade, expected in (
        ("pass", "SURVIVES"),
        ("unverified", "HOLD"),
        ("fail", "OBSTRUCTED"),
    ):
        assert verdict(dict.fromkeys(GATES, grade)) == expected


@pytest.mark.parametrize("gate", GATES)
def test_grade_flips(gate):
    grades = dict.fromkeys(GATES, "pass")
    assert verdict(grades) == "SURVIVES"
    grades[gate] = "unverified"
    assert verdict(grades) == "HOLD"
    grades[gate] = "fail"
    assert verdict(grades) == "OBSTRUCTED"
    grades[gate] = "pass"
    assert verdict(grades) == "SURVIVES"


def test_fail_takes_precedence():
    grades = dict.fromkeys(GATES, "unverified")
    grades[GATES[0]] = "fail"
    assert verdict(grades) == "OBSTRUCTED"


@pytest.mark.parametrize("bad", [None, False, 0, [], {}, "PASS", ""])
def test_reject_invalid_grade(bad):
    grades = dict.fromkeys(GATES, "pass")
    grades[GATES[0]] = bad
    with pytest.raises(ValueError):
        verdict(grades)


def test_reject_unknown_and_absent_gate():
    grades = dict.fromkeys(GATES, "pass")
    del grades[GATES[0]]
    with pytest.raises(ValueError):
        verdict(grades)
    grades["unknown"] = "pass"
    with pytest.raises(ValueError):
        verdict(grades)


@pytest.mark.parametrize("bad", ['NaN', 'Infinity', '-Infinity', '{"x":1,"x":2}'])
def test_strict_json(tmp_path, bad):
    path = tmp_path / "bad.json"
    path.write_text(bad, encoding="utf-8")
    with pytest.raises(ValueError):
        read_json(path)
