"""Reachability and single-input grade flips for the frozen gate."""
import pytest

from verdict import DESIGN, grade


KEYS = DESIGN["required_checks"]


@pytest.mark.parametrize("key", KEYS)
@pytest.mark.parametrize("unverified", [False, None])
def test_pass_hold_flip(key, unverified):
    checks = dict.fromkeys(KEYS, True)
    assert grade(checks, []) == ("PASS", True)
    checks[key] = unverified
    assert grade(checks, []) == ("HOLD", False)
    checks[key] = True
    assert grade(checks, []) == ("PASS", True)


@pytest.mark.parametrize("key", KEYS)
def test_hold_obstruction_flip(key):
    checks = dict.fromkeys(KEYS, True)
    checks[key] = False
    evidence = []
    assert grade(checks, evidence) == ("HOLD", False)
    evidence.append(key)
    assert grade(checks, evidence) == ("SCOPED_OBSTRUCTION", False)
    evidence.clear()
    assert grade(checks, evidence) == ("HOLD", False)


@pytest.mark.parametrize("invalid", [1, 0, "true", [], {}])
def test_strict_type(invalid):
    checks = dict.fromkeys(KEYS, True)
    checks[KEYS[0]] = invalid
    with pytest.raises(ValueError):
        grade(checks, [])


def test_reject_wrong_candidate_schema():
    with pytest.raises(ValueError):
        grade({}, [])
    checks = dict.fromkeys(KEYS, True)
    with pytest.raises(ValueError):
        grade(checks, [KEYS[0]])
    with pytest.raises(ValueError):
        grade(checks, ["foreign_check"])
