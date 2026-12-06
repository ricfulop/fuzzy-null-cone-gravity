from verdict import class_grade, decide


def test_reachability_and_grade_flip():
    passing = ["PASS"] * 4
    assert decide([class_grade(*passing)]) == "WITNESS"
    passing[-1] = "OPEN"
    assert decide([class_grade(*passing)]) == "CLOSED-COVERAGE"
    passing[-1] = "FAIL"
    assert decide([class_grade(*passing)]) == "CLOSED-CERTIFIED"
