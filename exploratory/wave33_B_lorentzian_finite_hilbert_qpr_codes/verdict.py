"""Fail-closed decision for the pre-registered predicates."""
import json
from pathlib import Path

DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text())
CONSTRUCTIVE, SCOPED, HOLD = DESIGN["verdicts"]
REQUIRED = frozenset({
    "qpr_interacting_control", "qpr_geometric_consistency", "boost_controls",
    "boost_ceiling_scaling", "zero_ghosts_and_unitarity", "scoped_exact_theorem",
    "eft_finite_controls", "physical_eft_matching", "equilibrium_controls",
    "physical_lambda_selection", "audited_floor", "formal_controls",
})
VALID = frozenset({
    "qpr_interacting_control", "boost_controls", "zero_ghosts_and_unitarity",
    "eft_finite_controls", "equilibrium_controls", "audited_floor", "formal_controls",
})
CONSTRUCTIVE_KEYS = frozenset({
    "qpr_geometric_consistency", "boost_ceiling_scaling",
    "physical_eft_matching", "physical_lambda_selection",
})


def grade(checks):
    if set(checks) != REQUIRED or any(type(value) is not bool for value in checks.values()):
        return HOLD
    if not all(checks[name] for name in VALID):
        return HOLD
    if all(checks[name] for name in CONSTRUCTIVE_KEYS):
        return CONSTRUCTIVE if not checks["scoped_exact_theorem"] else HOLD
    if checks["scoped_exact_theorem"] and not checks["boost_ceiling_scaling"]:
        return SCOPED
    return HOLD
