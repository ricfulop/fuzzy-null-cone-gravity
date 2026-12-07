"""Frozen binary acceptance rules for the two inverse problems."""


def classify(physical_two_point, physical_crossing_unitarity, wilson_and_link1,
             narrow_poles_excluded, exact_two_point_no_go, exact_physical_dual):
    gates = (physical_two_point, physical_crossing_unitarity, wilson_and_link1,
             narrow_poles_excluded, exact_two_point_no_go, exact_physical_dual)
    if any(type(gate) is not bool for gate in gates):
        raise TypeError("Each acceptance gate requires a boolean.")
    if all(gates[:4]):
        return "WALL_BROKEN_CONSTRUCTIVE"
    if all(gates[4:]):
        return "EXACT_HERGLOTZ_NOGO_PROVED"
    return "PARTIAL_BREAKTHROUGH"
