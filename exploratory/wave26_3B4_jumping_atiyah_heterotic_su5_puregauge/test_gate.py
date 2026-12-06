"""Exercise the production reducer, including every verdict boundary."""
import pytest

from verdict import REQUIRED, assess


def classify(evidence):
    return assess(evidence, fabricated_proxy_spectrum_used=False)


@pytest.mark.parametrize("gate", REQUIRED)
def test_each_live_gate(gate):
    grades = dict.fromkeys(REQUIRED, "pass")
    assert classify(grades) == "VACUUM"
    grades[gate] = "open"
    assert classify(grades) == "PARTIAL"
    grades[gate] = "fail"
    assert classify(grades) == "SCOPED_OBSTRUCTION"
    grades[gate] = "pass"
    assert classify(grades) == "VACUUM"


def test_hold_and_grade_flips():
    grades = dict.fromkeys(REQUIRED, "open")
    assert classify(grades) == "HOLD"
    grades["positive_full_atiyah_rank"] = "pass"
    assert classify(grades) == "PARTIAL"
    grades["positive_full_atiyah_rank"] = "fail"
    assert classify(grades) == "SCOPED_OBSTRUCTION"
    grades["positive_full_atiyah_rank"] = "open"
    assert classify(grades) == "HOLD"


def test_proxy_and_evidence_intake():
    grades = dict.fromkeys(REQUIRED, "pass")
    for proxy in (True, 0, None):
        with pytest.raises(ValueError):
            assess(grades, fabricated_proxy_spectrum_used=proxy)
    with pytest.raises(ValueError):
        classify(dict(grades, extraneous="pass"))
    with pytest.raises(ValueError):
        classify(dict(grades, positive_full_atiyah_rank=True))
