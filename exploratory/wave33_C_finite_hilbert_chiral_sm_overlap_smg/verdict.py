"""Frozen reducer for the two named construction routes."""

VIABLE = "CONSTRUCTIVE_FINITE_H_CHIRAL_SM_VIABLE"
OBSTRUCTION = "SCOPED_OBSTRUCTION_FINITE_H_CHIRAL_SM"
HOLD = "HOLD_EXACT_OPEN_GAP"
ROUTES = ("craig_overlap", "domain_wall_smg")
GATES = (
    "full_finite_H_positive_transfer",
    "three_chiral_generations_no_light_mirrors",
    "dynamical_spin_geometry_and_anomaly_trivialization",
    "EW_and_proton_matching",
    "audited_Link1_matching",
)
STATES = ("proved", "obstructed", "open")


def grade(evidence):
    """Accept only closed rows of target-level gate states."""
    if type(evidence) is not dict or set(evidence) != set(ROUTES):
        return HOLD
    for row in evidence.values():
        if type(row) is not dict or set(row) != set(GATES):
            return HOLD
        if any(type(value) is not str or value not in STATES for value in row.values()):
            return HOLD
    if any(all(value == "proved" for value in row.values()) for row in evidence.values()):
        return VIABLE
    if all("obstructed" in row.values() for row in evidence.values()):
        return OBSTRUCTION
    return HOLD
