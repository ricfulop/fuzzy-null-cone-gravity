"""Frozen binary decision rule. Missing or inconclusive evidence fails closed."""


def verdict(*, signed_propagator, physical_propagator, physical_amplitude,
            exact_obstruction):
    values = (signed_propagator, physical_propagator, physical_amplitude,
              exact_obstruction)
    if any(type(value) is not bool for value in values):
        raise TypeError("Verdict inputs must be certified booleans.")
    if physical_propagator and physical_amplitude:
        return "FUSION_GHOST_FREE_ACHIEVED"
    if (signed_propagator or physical_propagator) and not physical_amplitude:
        return "PARTIAL_PROPAGATOR_ONLY"
    if physical_amplitude and not signed_propagator:
        return "PARTIAL_AMPLITUDE_ONLY"
    if exact_obstruction and not physical_amplitude:
        return "OBSTRUCTED_EXACT_BOUND"
    raise ValueError("No frozen verdict is supported by these inputs.")
