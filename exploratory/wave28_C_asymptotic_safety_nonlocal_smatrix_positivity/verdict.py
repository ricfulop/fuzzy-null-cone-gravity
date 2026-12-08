"""Frozen fail-closed decision logic for Wave 28 Track C."""
import json
from pathlib import Path

SURVIVOR = "SURVIVOR_CONTINUUM_NONSTRING_UV_GRAVITY"
OBSTRUCTION = "SCOPED_OBSTRUCTION_CONTINUUM_UV_GRAVITY"
HOLD = "HOLD_EXACT_OPEN_GAP"


def load_json(path):
    def pairs(items):
        result = {}
        for key, value in items:
            if key in result:
                raise ValueError(f"duplicate JSON key: {key}")
            result[key] = value
        return result

    def constant(value):
        raise ValueError(f"non-JSON constant: {value}")

    return json.loads(Path(path).read_text(encoding="utf-8"),
                      object_pairs_hook=pairs, parse_constant=constant)


def grade(evidence, design):
    if design.get("fabricated_proxy_spectrum_used") is not False:
        raise ValueError("frozen design requires a literal false proxy flag")
    if evidence.get("fabricated_proxy_spectrum_used") is not False:
        raise ValueError("proxy flag missing or not literal false")
    candidates = evidence["candidates"]
    requirements = design["proof_requirements"]

    def complete(record, keys):
        return all(record.get(key) is True for key in keys)

    survivors = [candidate["id"] for candidate in candidates
                 if complete(candidate, requirements["survivor"])]
    obstruction = evidence["obstruction"]
    obstructed = complete(obstruction, requirements["scoped_obstruction"])
    if obstruction.get("scope") != design["global_obstruction_scope"]:
        obstructed = False
    if survivors and obstructed:
        raise ValueError("conflicting survivor and obstruction claims")

    link4 = "OPEN"
    if any(complete(candidate, ("concrete_microscopic_model",
                               "link3_complete_matching", "link1_full_pass"))
           for candidate in candidates):
        link4 = "PASS"
    elif obstructed:
        link4 = "EXCLUDED"

    outcome = SURVIVOR if survivors else OBSTRUCTION if obstructed else HOLD
    return {"verdict": outcome, "link4": link4, "survivors": survivors}
