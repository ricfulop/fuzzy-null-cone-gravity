"""Frozen three-way decision for a finite, declared set of candidates."""
import json
from pathlib import Path

DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text())
REQUIRED = tuple(DESIGN["required"])


def grade(rows, *, fabricated_proxy_spectrum_used):
    """False is a scoped veto, None is an unknown and True is a pass."""
    if type(fabricated_proxy_spectrum_used) is not bool:
        raise ValueError("proxy provenance must be a Boolean")
    candidates = tuple(rows)
    if not candidates:
        raise ValueError("at least one candidate is required")
    for row in candidates:
        if set(row) != set(REQUIRED):
            raise ValueError("each candidate must specify every frozen gate")
        if any(value is not None and type(value) is not bool for value in row.values()):
            raise ValueError("each gate must be true, false or null")
    if fabricated_proxy_spectrum_used:
        state = "HOLD"
    elif any(all(value is True for value in row.values()) for row in candidates):
        state = "SURVIVING_VACUUM"
    elif all(any(value is False for value in row.values()) for row in candidates):
        state = "SCOPED_OBSTRUCTION"
    else:
        state = "HOLD"
    return {
        "verdict": state,
        "link4": state == "SURVIVING_VACUUM",
        "fabricated_proxy_spectrum_used": fabricated_proxy_spectrum_used,
    }
