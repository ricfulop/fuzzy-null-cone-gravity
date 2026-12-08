"""Frozen evidence reducer for Wave 46."""
import json
from pathlib import Path

DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text())
FULL, NOGO, PARTIAL = DESIGN["labels_in_priority_order"]
REQUIREMENTS = frozenset(DESIGN["full_requirements"])


def verdict(architectures, exact_all_classes, controls_resolved):
    if set(architectures) != set("ABCD"):
        raise ValueError("evidence must cover architectures A through D")
    rows = list(architectures.values())
    if any(set(row) != REQUIREMENTS for row in rows):
        raise ValueError("evidence keys differ from the frozen design")
    flags = [exact_all_classes, controls_resolved]
    flags.extend(value for row in rows for value in row.values())
    if any(type(flag) is not bool for flag in flags):
        raise TypeError("evidence must be boolean")
    complete = any(all(row.values()) for row in rows)
    if complete and exact_all_classes:
        raise ValueError("conflicting full construction and exact obstruction")
    if complete:
        return FULL
    if exact_all_classes:
        return NOGO
    if controls_resolved:
        return PARTIAL
    raise ValueError("controls have unresolved execution")
