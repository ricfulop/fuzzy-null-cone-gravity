"""Frozen decision rule over certified predicates, independent of evidence production."""

from collections.abc import Mapping


SAVE = "SAVE_IKKT_GRAVITY"
RETIRE = "RETIRE_IKKT_HIGHER_SPIN_OR_GHOST_NO_GO"
HOLD = "HOLD_EXACT_OPEN_GAP"

AFFIRMATIVE = (
    "admissible_saddle",
    "complete_physical_kernel",
    "positive_newton",
    "two_positive_helicities",
    "fierz_pauli_ward",
    "no_extra_ir_poles",
    "spin3_gap_and_coupling",
    "spin4_gap_and_coupling",
    "higher_spin_tail_control",
    "link1_match",
)
NO_GO = "certified_no_go"
PROXY = "fabricated_proxy_spectrum_used"
REQUIRED = {*AFFIRMATIVE, NO_GO, PROXY}


def classify(evidence: Mapping[str, bool]) -> str:
    if set(evidence) != REQUIRED or any(type(value) is not bool for value in evidence.values()):
        return HOLD
    if evidence[PROXY]:
        return HOLD
    affirmative = all(evidence[key] for key in AFFIRMATIVE)
    no_go = evidence[NO_GO]
    if affirmative and not no_go:
        return SAVE
    if no_go and not affirmative:
        return RETIRE
    return HOLD
