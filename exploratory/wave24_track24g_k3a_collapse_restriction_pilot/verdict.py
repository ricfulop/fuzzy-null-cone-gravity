"""Frozen grade-to-verdict rules. Evidence generation lives in the replay."""

REQUIRED = ("orientifold_contraction", "restriction", "stabilization", "data_readiness")
CHECKS = (*REQUIRED, "charge_margin")
GRADES = {"PASS", "PROVISIONAL", "OPEN", "FAIL", "CERTIFIED_OBSTRUCTION"}


def phase(records, coverage_grade):
    for grades in records:
        if set(grades) != set(CHECKS) or not set(grades.values()) <= GRADES:
            raise ValueError(grades)
    outcomes = [mark(grades) for grades in records]
    if "PASS" in outcomes:
        return "PASS"
    if coverage_grade != "PASS" or not outcomes or "INCOMPLETE" in outcomes:
        return "INCOMPLETE"
    if all(outcome == "STRUCTURAL-OBSTRUCTION" for outcome in outcomes):
        return "STRUCTURAL-OBSTRUCTION"
    return "SEARCH-EXHAUSTED"


def mark(grades):
    if "CERTIFIED_OBSTRUCTION" in grades.values():
        return "STRUCTURAL-OBSTRUCTION"
    if "FAIL" in grades.values():
        return "REJECTED"
    if all(grades[key] == "PASS" for key in REQUIRED):
        return "PASS"
    return "INCOMPLETE"


def pilot(outcomes):
    if "PASS" in outcomes:
        return "PASS"
    if "INCOMPLETE" in outcomes or not outcomes:
        return "INCOMPLETE"
    return "SEARCH-EXHAUSTED"


def continuation(stage1):
    return "AUTHORIZED" if stage1 == "PASS" else "STOPPED-BY-STAGE-1"


def recommendation(stage1, pfv_grade):
    if stage1 == "PASS" and pfv_grade == "PASS":
        return "PASS"
    return "HOLD"
