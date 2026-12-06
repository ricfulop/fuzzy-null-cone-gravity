# Derived from 6a991340:exploratory/wave24_track24o_ikkt_su5_readiness_pilot/verdict.py
"""Frozen grade-only reducer for the SU(5) readiness pilot."""

HARD = ("admission", "kernel", "warmup", "blocks")
ROBUSTNESS = ("dynamics", "phase", "ward", "cross_start", "doubled_block", "radial_cutoff")
GATES = (*HARD, *ROBUSTNESS)


def verdict(grades):
    if grades.keys() != set(GATES):
        raise ValueError("exactly the frozen gates are required")
    for gate, grade in grades.items():
        allowed = {"PASS", "FAIL", "OPEN"}
        if gate == "phase":
            allowed.add("SEVERE")
        if grade not in allowed:
            raise ValueError(f"invalid grade for {gate}: {grade}")
    if any(grades[gate] != "PASS" for gate in HARD):
        return "INCOMPLETE"
    if grades["phase"] == "SEVERE" and grades["dynamics"] == "PASS":
        return "SU5-NO-GO"
    if "OPEN" in grades.values():
        return "INCOMPLETE"
    if all(grade == "PASS" for grade in grades.values()):
        return "SU5-READY"
    return "SU5-MARGINAL"
