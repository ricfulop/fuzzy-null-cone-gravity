"""Frozen reducer for separately documented scientific predicates."""

REQUIRED = (
    "evidence_valid",
    "jacobian_exact", "toy_invariant", "boundary_proved", "massless_invariance",
    "euclidean_gain", "lorentzian_gain", "overhead_pass",
    "planar_orders_complete", "dimensional_controls", "pms_valid",
    "controlled_limit", "continuation", "spin_two",
)


def grade(evidence):
    if any(type(evidence.get(key)) is not bool for key in REQUIRED):
        return "INVALID"
    if not evidence["evidence_valid"]:
        return "INVALID"
    contour = all(evidence[key] for key in REQUIRED[1:8])
    gem = all(evidence[key] for key in REQUIRED[8:11])
    if contour and gem:
        if all(evidence[key] for key in REQUIRED[11:]):
            return "LINK2-PASS"
        return "BOTH-PRELIMINARY"
    if contour:
        return "CONTOUR-ONLY"
    if gem:
        return "GEM-ONLY"
    return "HOLD"
