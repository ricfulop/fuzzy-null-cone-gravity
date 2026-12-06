"""Frozen X26-1 decision rules. Computations supply evidence separately."""

def decide(findings):
    """Each finding has a severity and a flag for a verified core contradiction."""
    if any(item["core_contradiction"] for item in findings):
        return "REFUTED"
    if any(item["severity"] in {"CRITICAL", "MAJOR"} for item in findings):
        return "AMENDED"
    if findings:
        return "CONFIRMED_WITH_NOTES"
    return "CONFIRMED"
