"""Frozen Task-0 binary verdict reducer for Wave 47 Track 3 (W47-DESERT-COMPLETE)."""
from __future__ import annotations

import json
from pathlib import Path
from typing import Mapping

DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text(encoding="utf-8"))
FULL, NOGO, PARTIAL = DESIGN["labels_in_priority_order"]
CANDIDATE_FAMILIES = frozenset(DESIGN["candidate_families"])
ARCH_REQUIREMENTS = frozenset(DESIGN["architecture_requirements"])
GLOBAL_REQUIREMENTS = frozenset(DESIGN["global_requirements"])


def _check_bool(value: object, label: str) -> None:
    if type(value) is not bool:
        raise TypeError(f"{label} must be strict bool, got {type(value).__name__}")


def verdict(
    candidates: Mapping[str, Mapping[str, bool]],
    global_checks: Mapping[str, bool],
    exact_nogo_proven: bool,
    controls_resolved: bool,
) -> str:
    """Apply the pre-registered fail-closed verdict rule without cross-architecture pooling."""
    if not isinstance(candidates, Mapping) or set(candidates) != CANDIDATE_FAMILIES:
        raise ValueError(f"candidates must cover exactly {sorted(CANDIDATE_FAMILIES)}")
    if not isinstance(global_checks, Mapping) or set(global_checks) != GLOBAL_REQUIREMENTS:
        raise ValueError(f"global_checks must cover exactly {sorted(GLOBAL_REQUIREMENTS)}")

    _check_bool(exact_nogo_proven, "exact_nogo_proven")
    _check_bool(controls_resolved, "controls_resolved")

    for k, v in global_checks.items():
        _check_bool(v, f"global_checks[{k}]")

    for fam, row in candidates.items():
        if not isinstance(row, Mapping) or set(row) != ARCH_REQUIREMENTS:
            raise ValueError(f"candidate {fam} keys differ from frozen architecture_requirements")
        for req, flag in row.items():
            _check_bool(flag, f"candidates[{fam}][{req}]")

    single_arch_complete = any(all(row.values()) for row in candidates.values())
    all_globals_ok = all(global_checks.values())
    joint_solution = single_arch_complete and all_globals_ok and controls_resolved

    if single_arch_complete and exact_nogo_proven:
        raise ValueError("conflicting complete architecture and exact all-class no-go")
    if joint_solution:
        return FULL
    if exact_nogo_proven:
        return NOGO
    if controls_resolved:
        return PARTIAL
    raise ValueError("controls_resolved is False with no exact no-go theorem")
