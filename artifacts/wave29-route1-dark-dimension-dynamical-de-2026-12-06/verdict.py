"""Frozen route decision. Each gate is binary: proven clearance or no clearance."""

GATES = {"I1", "I2", "I3", "I4"}


def decide(gates, *, verified_shared_box, matching_uv, named_uv_gaps,
           interval_empty, lean_empty):
    if set(gates) != GATES or any(type(value) is not bool for value in gates.values()):
        raise ValueError("Each of I1-I4 must have exactly one Boolean clearance")
    flags = (verified_shared_box, matching_uv, named_uv_gaps, interval_empty, lean_empty)
    if any(type(value) is not bool for value in flags):
        raise ValueError("The decision flags must be Boolean")
    if verified_shared_box and (interval_empty or lean_empty):
        raise ValueError("A shared box contradicts a whole-domain obstruction")
    if interval_empty and lean_empty:
        return "SCOPED_OBSTRUCTION"
    if verified_shared_box and all(gates.values()):
        if matching_uv:
            return "PASS"
        if named_uv_gaps:
            return "CONDITIONAL_VIABLE"
    return "HOLD_EXACT_OPEN_GAP"
