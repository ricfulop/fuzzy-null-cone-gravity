"""Frozen classification rules for evidence and per-item grades."""


def gauge_grade(*, fitted, derived_match, all_limits_excluded):
    if fitted:
        return "FAIL_FIT"
    if derived_match and all_limits_excluded:
        raise ValueError("A derived match contradicts universal exclusion")
    if all_limits_excluded:
        return "FAIL_BOUND"
    return "PASS" if derived_match else "OPEN"


def gauge_verdict(grade):
    return {
        "FAIL_BOUND": "GAUGE-FAIL (scoped)",
        "FAIL_FIT": "REJECTED FIT",
        "PASS": "GAUGE-FEASIBLE",
        "OPEN": "UNDECIDED",
    }[grade]


def m02_verdict(grades):
    keys = {"freeze", "operators", "lifetimes", "gauge", "higgs"}
    allowed = {"FAIL", "FAIL_BOUND", "FAIL_FIT", "OPEN", "PASS"}
    if set(grades) != keys or not set(grades.values()) <= allowed:
        raise ValueError("Expected five valid evidence grades")
    if any(grade.startswith("FAIL") for grade in grades.values()):
        return "M02-FAIL (scoped)"
    return "M02-PASS" if all(g == "PASS" for g in grades.values()) else "M02-CONDITIONAL"


def tier_a_verdict(matter_parity_grade):
    return {"FAIL": "FAIL", "OPEN": "OPEN", "PASS": "PASS"}[matter_parity_grade]
