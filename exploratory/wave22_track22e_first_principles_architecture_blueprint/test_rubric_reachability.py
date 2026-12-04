from rubric_reachability import evaluate, rank_key, synthetic


def test_frozen_first_last_and_viable_reachability():
    first, last = synthetic(True), synthetic(False)
    assert sorted([last, first], key=rank_key) == [first, last]
    assert evaluate(first) == {"eligible": True, "score": 75, "verdict": "VIABLE", "C4_points": 3}
    assert evaluate(last) == {"eligible": False, "score": -62, "verdict": "BLOCKED", "C4_points": -3}
    assert evaluate(first | {"C4": "open", "condition": "fictitious unresolved constraint"})["verdict"] == "CONDITIONAL"


def test_mutating_native_grade_breaks_first_score():
    first = synthetic(True)
    assert evaluate(first | {"C4": "open"})["score"] != 75
