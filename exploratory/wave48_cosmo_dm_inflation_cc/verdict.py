"""Frozen Task-0 fail-closed verdict reducer for Wave 48 Track 3 (W48-COSMO-DM-INFLATION-CC)."""
from __future__ import annotations

import json
from pathlib import Path
from typing import Mapping

DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text(encoding="utf-8"))
ALL_SOLVED, VIABLE_CC_OBSTRUCTED, GLOBAL_NOGO, PARTIAL = DESIGN["labels_in_priority_order"]
CANDIDATE_FAMILIES = frozenset(DESIGN["candidate_families"])
ARCH_REQUIREMENTS = frozenset(DESIGN["architecture_requirements"])
M1_M2_REQUIREMENTS = frozenset(DESIGN["m1_m2_requirements"])
GLOBAL_REQUIREMENTS = frozenset(DESIGN["global_requirements"])
CC_REQUIREMENT = "m3_cc_structural_cancellation_found"


def _check_bool(value: object, label: str) -> None:
    if type(value) is not bool:
        raise TypeError(f"{label} must be strict bool, got {type(value).__name__}")


def verdict(
    candidates: Mapping[str, Mapping[str, bool]],
    global_checks: Mapping[str, bool],
    cc_obstruction_certified: bool,
    exact_global_nogo_proven: bool,
    controls_resolved: bool,
) -> str:
    """Apply the pre-registered fail-closed verdict rule without cross-architecture pooling."""
    if not isinstance(candidates, Mapping) or set(candidates) != CANDIDATE_FAMILIES:
        raise ValueError(f"candidates must cover exactly {sorted(CANDIDATE_FAMILIES)}")
    if not isinstance(global_checks, Mapping) or set(global_checks) != GLOBAL_REQUIREMENTS:
        raise ValueError(f"global_checks must cover exactly {sorted(GLOBAL_REQUIREMENTS)}")

    _check_bool(cc_obstruction_certified, "cc_obstruction_certified")
    _check_bool(exact_global_nogo_proven, "exact_global_nogo_proven")
    _check_bool(controls_resolved, "controls_resolved")

    for k, v in global_checks.items():
        _check_bool(v, f"global_checks[{k}]")

    for fam, row in candidates.items():
        if not isinstance(row, Mapping) or set(row) != ARCH_REQUIREMENTS:
            raise ValueError(f"candidate {fam} keys differ from frozen architecture_requirements")
        for req, flag in row.items():
            _check_bool(flag, f"candidates[{fam}][{req}]")

    any_all_solved = any(all(row.values()) for row in candidates.values())
    any_m1_m2_viable = any(
        all(row[req] for req in M1_M2_REQUIREMENTS) for row in candidates.values()
    )
    any_cc_solved = any(row[CC_REQUIREMENT] for row in candidates.values())
    all_globals_ok = all(global_checks.values())

    if any_cc_solved and cc_obstruction_certified:
        raise ValueError("conflicting CC structural cancellation and certified CC obstruction")
    if (any_all_solved or any_m1_m2_viable) and exact_global_nogo_proven:
        raise ValueError("conflicting viable architecture and exact global no-go")

    if any_all_solved and all_globals_ok and controls_resolved:
        return ALL_SOLVED
    if (
        any_m1_m2_viable
        and cc_obstruction_certified
        and not any_cc_solved
        and all_globals_ok
        and controls_resolved
    ):
        return VIABLE_CC_OBSTRUCTED
    if exact_global_nogo_proven:
        return GLOBAL_NOGO
    if controls_resolved:
        return PARTIAL
    raise ValueError("controls_resolved is False with no exact global no-go theorem")
