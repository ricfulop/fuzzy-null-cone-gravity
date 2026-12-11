"""Pure reducer for the Task-0 decision rules."""

CRITERIA = frozenset((
    "core_reproduced",
    "tensions_reproduced",
    "census_reproduced",
    "forecast_supported",
    "verifier_sound",
    "sensitivity_robust",
))


def classify(evidence):
    """Classify complete typed findings. None records an unresolved criterion."""
    if type(evidence) is not dict or set(evidence) != {"schema", "criteria", "probes"}:
        raise ValueError("invalid evidence keys")
    if type(evidence["schema"]) is not int or evidence["schema"] != 1:
        raise ValueError("invalid schema")
    criteria = evidence["criteria"]
    if type(criteria) is not dict or set(criteria) != CRITERIA:
        raise ValueError("invalid criteria")
    if any(type(value) not in (bool, type(None)) for value in criteria.values()):
        raise ValueError("criteria must be true, false or null")
    if type(evidence["probes"]) is not dict or set(evidence["probes"]) != {
        "replay", "intersection", "spectrum_and_forecast", "proofs", "counterfactuals"
    }:
        raise ValueError("invalid probes")
    for name, probe in evidence["probes"].items():
        if type(probe) is not dict or not probe:
            raise ValueError("missing probe detail: " + name)

    core = criteria["core_reproduced"]
    tensions = criteria["tensions_reproduced"]
    if core is False or tensions is False:
        return "REFUTED"
    if core is None or tensions is None:
        raise ValueError("central conclusion unresolved")
    if all(value is True for value in criteria.values()):
        return "CONFIRMED"
    return "AMENDED"
