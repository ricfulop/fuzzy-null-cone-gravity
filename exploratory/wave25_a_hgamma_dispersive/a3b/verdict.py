"""A3b verdict reducer: computed from gate grades, never typed in."""
from __future__ import annotations

GRADES = {"PASS", "FAIL", "OPEN", "HOLD", "KERNEL_MISMATCH"}


def verdict(g0: str, g1: str, g2: str, g3: str) -> str:
    for g in (g0, g1, g2, g3):
        if g not in GRADES:
            raise ValueError(f"unknown grade {g!r}")
    if g0 == "FAIL" or g1 == "FAIL":
        return "A3B-FAIL-KINEMATICS"
    if g0 != "PASS" or g1 != "PASS":
        return "A3B-OPEN"
    if g2 == "KERNEL_MISMATCH":
        return "A3B-KERNEL-MISMATCH"
    if g2 == "FAIL":
        return "A3B-FAIL-NO-FUNCTIONAL"
    if g2 != "PASS":
        return "A3B-OPEN"
    if g3 == "PASS":
        return "A3B-PASS"
    if g3 == "FAIL":
        return "A3B-SM-CONTROL-FAIL"
    return "A3B-CONDITIONAL"


VERDICTS = ("A3B-FAIL-KINEMATICS", "A3B-OPEN", "A3B-KERNEL-MISMATCH", "A3B-FAIL-NO-FUNCTIONAL",
            "A3B-PASS", "A3B-SM-CONTROL-FAIL", "A3B-CONDITIONAL")
