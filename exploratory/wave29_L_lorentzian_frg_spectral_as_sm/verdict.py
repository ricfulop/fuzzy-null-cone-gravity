"""Fail-closed decision for a single candidate and its evidence packet."""
import json
from pathlib import Path

GATE = json.loads(Path(__file__).with_name("design_gate.json").read_text())
HOLD = "HOLD_EXACT_OPEN_GAP"
OBSTRUCTION = "SCOPED_OBSTRUCTION_LORENTZIAN_AS_SM"
SURVIVOR = "SURVIVOR_LORENTZIAN_SPECTRAL_AS_SM"


def evaluate(evidence):
    if evidence.get("fabricated_proxy_spectrum_used") is not False:
        raise ValueError("A literal false for fabricated_proxy_spectrum_used is required")
    candidate = evidence.get("microscopic_model")
    if not isinstance(candidate, str) or not candidate.strip():
        return {"verdict": HOLD, "link4": "OPEN"}
    passed = all(
        evidence.get(key) == {"model": candidate, "passed": True}
        and evidence[key]["passed"] is True
        for key in GATE["survivor_requires_same_model"]
    )
    obstruction = evidence.get("obstruction")
    if isinstance(obstruction, dict) and obstruction.get("model") == candidate:
        domain = obstruction.get("declared_domain")
        if (
            isinstance(domain, str)
            and domain.strip()
            and obstruction.get("necessary_condition_falsified") is True
        ):
            if passed:
                raise ValueError("Contradictory evidence for one model")
            return {"verdict": OBSTRUCTION, "link4": "EXCLUDED"}
    if passed:
        return {"verdict": SURVIVOR, "link4": "PASS"}
    return {"verdict": HOLD, "link4": "OPEN"}
