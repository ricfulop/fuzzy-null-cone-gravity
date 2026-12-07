"""Frozen three-way decision gate."""
import json
from pathlib import Path

DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text())
CONSTRUCTIVE, HOLD, OBSTRUCTION = DESIGN["verdicts"]


def classify(integrity, routes, obstructions):
    """Require verified integrity and literal Boolean evidence."""
    if any(integrity.get(key) is not True for key in DESIGN["integrity"]):
        return HOLD
    candidates = {
        route: all(routes.get(route, {}).get(key) is True for key in keys)
        for route, keys in DESIGN["constructive"].items()
    }
    ruled_out = {
        route: obstructions.get(key) is True
        for route, key in DESIGN["obstruction"].items()
    }
    if any(candidates[route] and ruled_out[route] for route in candidates):
        return HOLD
    if any(candidates.values()):
        return CONSTRUCTIVE
    if all(ruled_out.values()):
        return OBSTRUCTION
    return HOLD
