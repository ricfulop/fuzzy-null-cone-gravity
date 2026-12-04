"""Frozen grade-driven classifiers. Measured evidence is supplied by the callers."""


def flux_grade(checks):
    if any(value is False or value == "FAIL" for value in checks.values()):
        return "FAIL"
    if all(value is True or value == "PASS" for value in checks.values()):
        return "PASS"
    return "OPEN"


def stage1_grade(seeds, controls_pass):
    if not controls_pass:
        return "INCOMPLETE"
    if any(seed["passes"] for seed in seeds):
        return "A2-PFV-FOUND"
    if all(seed["complete"] and seed["rigorous_obstruction"] for seed in seeds):
        return "STRUCTURAL-OBSTRUCTION"
    if all(seed["complete"] for seed in seeds):
        return "SEARCH-EXHAUSTED"
    return "INCOMPLETE"


def quiver_grade(checks):
    failures = sorted(key for key,value in checks.items() if value == "FAIL")
    if failures:
        return "QUIVER-OBSTRUCTED", failures
    if checks and all(value == "PASS" for value in checks.values()):
        return "QUIVER-CONSISTENT", []
    return "INCOMPLETE", []


def stage2_grade(stage1, rows, expected_rows):
    if stage1 != "A2-PFV-FOUND":
        return "STOPPED-BY-STAGE-1"
    if any(row["grade"] == "QUIVER-CONSISTENT" for row in rows):
        return "QUIVER-CONSISTENT"
    if rows and len(rows) == expected_rows and all(
            row["grade"] == "QUIVER-OBSTRUCTED" for row in rows):
        return "QUIVER-OBSTRUCTED"
    return "INCOMPLETE"


def recommendation(stage1, stage2):
    if stage2 == "QUIVER-CONSISTENT":
        return "PASS-TO-GV-PREFLIGHT"
    if stage2 == "QUIVER-OBSTRUCTED":
        return "STOP-FROZEN-STENCIL; HOLD-SEEDS"
    if stage1 == "STRUCTURAL-OBSTRUCTION":
        return "SCOPED-KILL-RECOMMENDATION"
    if stage1 == "SEARCH-EXHAUSTED":
        return "HOLD-BOUNDED-MISS"
    return "HOLD-INCOMPLETE"
