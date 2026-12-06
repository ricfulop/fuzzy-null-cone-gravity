import pytest

from verdict import REQUIRED, grade


def all_true():
    return dict.fromkeys(REQUIRED, True)


@pytest.mark.parametrize(
    ("blocked", "expected"),
    [
        (("evidence_valid",), "INVALID"),
        (("euclidean_gain", "pms_valid"), "HOLD"),
        (("pms_valid",), "CONTOUR-ONLY"),
        (("euclidean_gain",), "GEM-ONLY"),
        (("spin_two",), "BOTH-PRELIMINARY"),
        ((), "LINK2-PASS"),
    ],
)
def test_reachability_and_live_grade_flip(blocked, expected):
    evidence = all_true()
    evidence.update(dict.fromkeys(blocked, False))
    assert grade(evidence) == expected
    if not blocked:
        evidence["continuation"] = False
        assert grade(evidence) == "BOTH-PRELIMINARY"
    else:
        evidence[blocked[0]] = True
        assert grade(evidence) != expected


@pytest.mark.parametrize("key", REQUIRED)
def test_missing_predicate_fails_closed(key):
    evidence = all_true()
    del evidence[key]
    assert grade(evidence) == "INVALID"


@pytest.mark.parametrize("value", [0, 1, "false", None])
def test_type_check(value):
    evidence = all_true()
    evidence["jacobian_exact"] = value
    assert grade(evidence) == "INVALID"
