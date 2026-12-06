from verdict import GATES, gauge_grade, lifetime_grade, m02


def test_reachable_and_grade_flip():
    grades = dict.fromkeys(GATES, "PASS")
    assert m02(grades) == "M02-PASS"
    grades["operators"] = "OPEN"
    assert m02(grades) == "M02-CONDITIONAL"
    grades["operators"] = "FAIL"
    assert m02(grades) == "M02-FAIL"


def test_threshold_provenance():
    assert gauge_grade("fitted", 0, 0.1) == "FAIL"
    assert gauge_grade("frozen-spectrum", 0, 0.1) == "PASS"
    assert gauge_grade("incomplete", 0, 0.1) == "OPEN"


def test_both_lifetimes_required():
    limits = {"e_pi": 2.4e34, "nu_K": 5.9e33}
    assert lifetime_grade(limits, {"e_pi": 4e34}) == "OPEN"
    assert lifetime_grade(limits, {"e_pi": 4e34, "nu_K": 4e33}) == "FAIL"
    assert lifetime_grade(limits, {"e_pi": 4e34, "nu_K": 1e34}) == "PASS"
