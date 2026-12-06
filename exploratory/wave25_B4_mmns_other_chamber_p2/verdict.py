"""Grade-driven verdict reducer for Wave 25 B4 (MMNS other-chamber P2 FRST screen)."""

VERDICT_CLASSES = (
    "OTHER_CHAMBER_P2_SURVIVOR",
    "OTHER_CHAMBER_P2_CONDITIONAL_O7_QUIVER",
    "OTHER_CHAMBER_P2_OBSTRUCTED_SCOPED",
    "INCOMPLETE",
)


def compute_verdict(summary: dict) -> str:
    """Compute final verdict solely from measured stage grades and exact counts."""
    if summary.get("s0_calibration") != "PASS":
        return "INCOMPLETE"
    if not summary.get("s1_frst_complete", False):
        return "INCOMPLETE"
    if int(summary.get("n_controls_verified", 0)) < 3:
        return "INCOMPLETE"
    if int(summary.get("n_full_ring_checked", 0)) < 15:
        return "INCOMPLETE"

    n_iso = int(summary.get("n_isolated_contraction_certified", 0))
    n_disj = int(summary.get("n_disjoint_condensers_full", 0))
    n_full_strict = int(summary.get("n_strict_isolated_candidates", 0))
    n_o7_fw_pass = int(summary.get("n_o7_disjoint_and_fw_compatible", 0))

    if n_full_strict > 0 and n_o7_fw_pass > 0:
        return "OTHER_CHAMBER_P2_SURVIVOR"
    if n_full_strict > 0 and n_iso > 0 and n_disj > 0:
        return "OTHER_CHAMBER_P2_CONDITIONAL_O7_QUIVER"
    return "OTHER_CHAMBER_P2_OBSTRUCTED_SCOPED"
