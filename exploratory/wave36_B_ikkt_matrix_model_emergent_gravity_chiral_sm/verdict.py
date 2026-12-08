"""Frozen classifier for the stated finite matrix construction."""

HOLD = "HOLD_EXACT_OPEN_GAP"
SCOPED = "SCOPED_OBSTRUCTION_IKKT_MATRIX_GRAVITY"
CONSTRUCTIVE = "CONSTRUCTIVE_IKKT_TOE_CANDIDATE"

KEYS = (
    "pins_verified",
    "finite_covariance_obstruction",
    "balanced_chirality_obstruction",
    "physical_covariant_exchange",
    "physical_one_loop_matching",
    "physical_chiral_sm",
)


def classify(evidence):
    if set(evidence) != set(KEYS) or any(type(value) is not bool for value in evidence.values()):
        return HOLD
    pins, covariance, chirality, exchange, loop, sm = (evidence[key] for key in KEYS)
    if not pins or (covariance and exchange) or (chirality and sm):
        return HOLD
    if exchange and loop and sm:
        return CONSTRUCTIVE
    if covariance and chirality:
        return SCOPED
    return HOLD
