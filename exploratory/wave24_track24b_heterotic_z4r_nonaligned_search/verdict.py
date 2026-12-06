"""Frozen Wave 24B decision rule."""
EXCLUSIONS = {"EXCLUDED-DFLAT", "EXCLUDED-C2", "EXCLUDED-S1"}


def class_grade(d1, rank, s1, c2):
    if d1 == "FAIL" or rank == "FAIL":
        return "EXCLUDED-DFLAT"
    if s1 == "FAIL":
        return "EXCLUDED-S1"
    if c2 == "FAIL":
        return "EXCLUDED-C2"
    if (d1, rank, s1, c2) == ("PASS",) * 4:
        return "WITNESS"
    return "OPEN"


def decide(grades):
    if not grades or any(g not in EXCLUSIONS | {"WITNESS", "OPEN"} for g in grades):
        raise ValueError("Invalid class grades")
    if "WITNESS" in grades:
        return "WITNESS"
    if all(g in EXCLUSIONS for g in grades):
        return "CLOSED-CERTIFIED"
    return "CLOSED-COVERAGE"
