"""Frozen verdict rule. A missing result is distinct from a counterexample."""

FIELDS = ("custody", "replay", "finite_core", "extension_complete", "extension_amendment")


def reduce(evidence):
    if set(evidence) != set(FIELDS):
        raise ValueError("expected precisely the five frozen evidence fields")
    if any(value is not None and type(value) is not bool for value in evidence.values()):
        raise TypeError("each evidence field must be true, false or null")
    if evidence["custody"] is False or evidence["finite_core"] is False:
        return "REFUTED"
    complete = all(evidence[key] is True for key in FIELDS[:-1])
    if complete and evidence["extension_amendment"] is False:
        return "VERIFIED_PASS"
    return "AMENDED"
