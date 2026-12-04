"""Frozen decision rules of Track 22D (design gate, decisions.tsv V001-V006).

Every check result is one of "PASS", "FAIL", "OPEN" (and for the Z4 check "EXACT",
"CONDITIONAL", "BROKEN"). A FAIL counts only when it is certified (exact arithmetic or a
structural proof); a non-certified negative result must be entered as OPEN.

This module is frozen at the design-gate commit. It is pure logic with no geometry inputs, so
its reachability can be demonstrated on synthetic inputs (test_track22d.py).
"""
from __future__ import annotations

GEOMETRY_CHECKS = ("C01_base_lift_smooth", "C02_crepant", "C03_stack_untouched",
                   "C04_Y4_smooth", "C06_euler_two_routes")
FLUX_CHECKS = ("C07_ND3_nonneg_integer", "C08_shifted_quantization", "C10_point_fibre_screen",
               "C11_vertical_transversal", "C13_hypercharge_massless")
Z4_CHECK = "C12_Z4"
GAUGE_CHECK = "G01_fluxed_gauge_coupling_equality"
ALL_CHECKS = GEOMETRY_CHECKS + FLUX_CHECKS + (Z4_CHECK, GAUGE_CHECK)

LABELS = ("TIER-A-PASS", "TIER-A-CONDITIONAL", "STOP", "OPEN")


def _status(checks, key):
    v = checks.get(key, "OPEN")
    allowed = {"PASS", "FAIL", "OPEN"} if key != Z4_CHECK else {"EXACT", "CONDITIONAL", "BROKEN", "OPEN"}
    if v not in allowed:
        raise ValueError(f"{key}: illegal status {v!r}")
    return v


def lift_verdict(checks, charge_rule_pass=True, correction_exists=False):
    """Tier A verdict for one coset on one lift (rule V001).

    checks: dict check -> status. charge_rule_pass: the coset passes the frozen 21C T002 charge
    rule (i)-(iv) (P0 does not: certified mu/RPV coincidence). correction_exists: a certified
    integral correction was found by the frozen C09 search (it gets its own verdict; the literal
    coset still stops when C08 is a certified FAIL).
    Returns (label, conditions, stop_reasons).
    """
    st = {k: _status(checks, k) for k in ALL_CHECKS}
    stop = []
    if not charge_rule_pass:
        stop.append("charge rule T002 fails (mu/RPV coincidence)")
    for k in GEOMETRY_CHECKS + FLUX_CHECKS:
        if st[k] == "FAIL":
            stop.append(k)
    if st[Z4_CHECK] == "BROKEN":
        stop.append(Z4_CHECK)
    if st[GAUGE_CHECK] == "FAIL":
        stop.append(GAUGE_CHECK)
    if stop:
        return "STOP", [], stop
    if any(st[k] == "OPEN" for k in GEOMETRY_CHECKS) or st["C07_ND3_nonneg_integer"] == "OPEN":
        return "OPEN", [k for k in GEOMETRY_CHECKS + ("C07_ND3_nonneg_integer",) if st[k] == "OPEN"], []
    conditions = [k for k in FLUX_CHECKS if st[k] == "OPEN"]
    if st[Z4_CHECK] in ("CONDITIONAL", "OPEN"):
        conditions.append(Z4_CHECK)
    if st[GAUGE_CHECK] == "OPEN":
        conditions.append(GAUGE_CHECK)
    if conditions:
        return "TIER-A-CONDITIONAL", conditions, []
    return "TIER-A-PASS", [], []


def coset_verdict(per_lift):
    """Combine lifts (rule V002): the best label over the frozen lift class, ordered
    PASS > CONDITIONAL > OPEN > STOP. A STOP for the coset needs a STOP on every lift."""
    order = {"TIER-A-PASS": 0, "TIER-A-CONDITIONAL": 1, "OPEN": 2, "STOP": 3}
    best = min(per_lift.items(), key=lambda kv: order[kv[1][0]])
    return best[1][0], best[0]


def c2_verdict(three_generations, n_h_one_certified, exotics_status):
    """C2 rule (V003). exotics_status: 'ALL_LIFTED_COMPUTED' (every vector-like pair has a
    computed Z4-preserving mass above the frozen floor), 'CERTIFIED_MASSLESS' (some pair is
    certified massless for every Z4-preserving background), or 'UNDETERMINED'."""
    if not three_generations or exotics_status == "CERTIFIED_MASSLESS" or n_h_one_certified == "FAIL":
        return "FAIL"
    if exotics_status == "ALL_LIFTED_COMPUTED" and n_h_one_certified == "PASS":
        return "PASS"
    return "OPEN"


def second_strike(coset_labels, correction_labels=()):
    """Rule V004: rigid E7 earns its second strike iff every frozen Z4 witness (B45, C45) and
    every certified correction is STOP on every lift of the frozen class."""
    labels = list(coset_labels) + list(correction_labels)
    return bool(labels) and all(lab == "STOP" for lab in labels)


def recommendation(coset_labels, correction_labels=()):
    """Rule V005: KILL on a second strike, PASS if some witness is TIER-A-PASS, else HOLD."""
    labels = list(coset_labels) + list(correction_labels)
    if second_strike(coset_labels, correction_labels):
        return "KILL"
    if "TIER-A-PASS" in labels:
        return "PASS"
    return "HOLD"


def z4_verdict(new_divisor_charges_zero, h2_generated, extra_charge_classes, fluxed_sector_derived):
    """Rule V006 (Task 4). extra_charge_classes: Z4 classes of any certified instanton charge
    outside L. Any class in {1,2,3} breaks the RPV protection (class 2 leaves Z2 under which
    class-2 RPV operators are neutral; an odd class kills the whole quotient)."""
    if any(c % 4 != 0 for c in extra_charge_classes):
        return "BROKEN"
    if not (new_divisor_charges_zero and h2_generated):
        return "OPEN"
    if fluxed_sector_derived:
        return "EXACT"
    return "CONDITIONAL"


def mu_window_verdict(lower, upper, window=(22.39, 41.70)):
    """Rule V007 (Task 5): position of the least mu-charged instanton action bracket."""
    lo_w, hi_w = window
    if upper is not None and lower is not None and lower == upper and lo_w <= lower <= hi_w:
        return "IN-WINDOW-EXACT"
    if lower is not None and lower > hi_w:
        return "ABOVE-WINDOW"
    if upper is not None and upper < lo_w:
        return "BELOW-WINDOW"
    return "BRACKET-OVERLAPS-WINDOW"
