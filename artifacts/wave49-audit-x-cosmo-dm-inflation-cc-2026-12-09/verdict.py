"""Frozen Task-0 audit reducer for Wave 49 Track 2 (W49-XCOSMO).

Maps the pre-registered refute and amend triggers of design_gate.json to one of
REFUTED, AMENDED or CONFIRMED for the audit of W48-COSMO-DM-INFLATION-CC.
Fail-closed: both trigger maps must hold exactly the frozen keys with strict
bool values, and controls_resolved must be the bool True; otherwise the reducer
raises and issues no label.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Mapping

DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text(encoding="utf-8"))
REFUTED, AMENDED, CONFIRMED = DESIGN["labels_in_priority_order"]
REFUTE_KEYS = frozenset(DESIGN["refute_triggers"])
AMEND_KEYS = frozenset(DESIGN["amend_triggers"])


def _check_bool(value: object, label: str) -> None:
    if type(value) is not bool:
        raise TypeError(f"{label} must be strict bool, got {type(value).__name__}")


def _check_map(triggers: object, keys: frozenset[str], label: str) -> None:
    if not isinstance(triggers, Mapping):
        raise TypeError(f"{label} must be a mapping")
    if set(triggers) != keys:
        missing = sorted(keys - set(triggers))
        extra = sorted(set(triggers) - keys)
        raise ValueError(f"{label} keys differ from the frozen set: missing={missing} extra={extra}")
    for key, value in triggers.items():
        _check_bool(value, f"{label}[{key}]")


def verdict(
    refute_triggers: Mapping[str, bool],
    amend_triggers: Mapping[str, bool],
    controls_resolved: bool,
) -> str:
    """Apply the pre-registered fail-closed audit rule."""
    _check_map(refute_triggers, REFUTE_KEYS, "refute_triggers")
    _check_map(amend_triggers, AMEND_KEYS, "amend_triggers")
    _check_bool(controls_resolved, "controls_resolved")
    if not controls_resolved:
        raise ValueError("controls_resolved is False: no label is issued")
    if any(refute_triggers.values()):
        return REFUTED
    if any(amend_triggers.values()):
        return AMENDED
    return CONFIRMED


def fired(triggers: Mapping[str, bool]) -> list[str]:
    """Return the sorted names of the triggers that are True."""
    return sorted(k for k, v in triggers.items() if v is True)
