"""Track 24E verdict code (erratum 51). Frozen at the Task 0 design gate.

Two pure layers, both committed before any new certificate was computed:

  grade_criteria(evidence) -> {criterion: grade}
      evidence is results.json["evidence"]; every grade is a function of
      certificate records only. No grade is ever written by hand.
  link1_verdict(grades)    -> verdict record
      LINK1-FAIL        if any criterion is OBSTRUCTED (a certified obstruction);
      LINK1-PASS        if every criterion is CERTIFIED;
      LINK1-CONDITIONAL otherwise, naming every missing item with its frozen cost.

The criteria L1-a ... L1-g and their machine checks are defined in
design_gate.json ("link1_pass_definition_D5"). L1-g (coverage beyond the
maximally supersymmetric MHV slice) is part of the definition so that a PASS
cannot silently narrow the Link 1 definition of erratum 36.
"""
from fractions import Fraction as Q

GRADES = ("CERTIFIED", "CONDITIONAL", "NUMERICAL", "OPEN", "OBSTRUCTED")
CRITERIA = ("L1-a", "L1-b", "L1-c", "L1-d", "L1-e", "L1-f", "L1-g")

# Frozen design constants (mirrored in design_gate.json; a test checks they agree).
FROZEN_L = ("-10", "-42587/10000")
FROZEN_LAMBDA_PIECES = (("1/1600", "1/800"), ("1/800", "1/400"),
                        ("1/400", "1/200"), ("1/200", "1/100"))
SUPPORT_ROWS = ("R1", "R2", "R3", "R4")
POSITIVE = ("PC1_T6", "PC2_T6_box", "PC3_string_tree_box", "PC4_origin")
NEGATIVE = ("NC1_strong_negative_g0", "NC2_minus_1e6_T6", "NC3_plus_1e6_T6")
CLASSES = ("PASS", "REJECT", "UNDECIDED", "INVALID")
WINDOW_CRITERIA = ("W1-IR", "W2-PT")
REQUIRED_SOURCES = ("2610.36728", "2103.12728", "1502.06698")
SUPPORT_METHOD = "arb_parseval_continuum_all_spin"
DELTA_CERTIFIED = ("COMPUTED", "RIGOROUS_BOUND", "ANALYTIC_ZERO")

COSTS = {
    "L1-a": "joint continuum all-spin outer certificates and window bounding boxes for the frozen rows; about 1 local core-hour",
    "L1-b": "exact joint inside witnesses for the frozen positive controls over the window; about 0.5 local core-hour",
    "L1-c": "rigorous A/B (log E) split of the one-loop source and dressings for each row; about 0.5 local core-hour",
    "L1-d": "compute the finite parts of the Einstein x g2, Einstein x g3 and g0 x g0 one-loop terms in both the keyhole and the finite-transfer schemes and project them on sigma_3 and sigma_2^2; one track, about 4 local core-hours plus analytic work",
    "L1-e": "run the frozen interface on every control and show all four classes reachable; about 0.2 local core-hour",
    "L1-f": "verify every cited bound on alphaXiv and regenerate the map by code; about 0.2 local core-hour",
    "L1-g": "all-plus and one-minus dispersive rows with one-loop sources, a3 one- and two-insertion factorization, the f0 contact, the non-maximal-SUSY MHV contact basis and per-species light sources; multi-wave, at least 16 local core-hours plus analytic work",
}


def _q(x):
    return Q(x)


def _same_interval(pair, frozen):
    try:
        return len(pair) == 2 and _q(pair[0]) == _q(frozen[0]) and _q(pair[1]) == _q(frozen[1])
    except (TypeError, ValueError, ZeroDivisionError):
        return False


def grade_l1a(ev):
    if ev.get("certified_unbounded_direction", False):
        return "OBSTRUCTED"
    rows = ev.get("support_rows", {})
    boxes = ev.get("bounding_boxes", {})
    if not rows and not boxes:
        return "OPEN"
    rows_ok = all(rows.get(r, {}).get("method") == SUPPORT_METHOD for r in SUPPORT_ROWS)
    boxes_ok = True
    for piece in FROZEN_LAMBDA_PIECES:
        match = [b for b in boxes.values()
                 if _same_interval(b.get("lambda", ()), piece)
                 and _same_interval(b.get("L", ()), FROZEN_L)
                 and b.get("exact_facet_checks") is True]
        boxes_ok = boxes_ok and bool(match)
    if rows_ok and boxes_ok:
        return "CERTIFIED"
    return "NUMERICAL"


def grade_l1b(ev):
    pos = ev.get("positive", {})
    if any(v.get("class") == "REJECT" and v.get("exact") is True for v in pos.values()):
        return "OBSTRUCTED"
    if not all(p in pos for p in POSITIVE):
        return "OPEN"
    if all(pos[p].get("class") == "PASS" and _same_interval(pos[p].get("L", ()), FROZEN_L)
           for p in POSITIVE):
        if all(pos[p].get("exact") is True for p in POSITIVE):
            return "CERTIFIED"
        return "NUMERICAL"
    return "OPEN"


def grade_l1c(ev):
    if ev.get("window_nonempty") is False:
        return "OBSTRUCTED"
    split = ev.get("source_split") is True and ev.get("dressing_split") is True
    crit = set(ev.get("window_criteria", ())) >= set(WINDOW_CRITERIA)
    if split and crit and ev.get("rigorous") is True and ev.get("corner_argument") is True:
        return "CERTIFIED"
    if split:
        return "NUMERICAL"
    return "OPEN"


def grade_l1d(ev):
    delta = ev.get("delta", {})
    keys = ("g0", "g2", "g3", "g4")
    if not all(k in delta for k in keys):
        return "OPEN"
    status = [delta[k] for k in keys]
    propagated = ev.get("propagated") is True
    if all(s in DELTA_CERTIFIED for s in status) and propagated:
        return "CERTIFIED"
    if "OPEN" not in status and propagated:
        return "CONDITIONAL"
    return "OPEN"


def grade_l1e(ev):
    if ev.get("negative_inside_exact") is True:
        return "OBSTRUCTED"
    exp = ev.get("expected", {})
    controls = POSITIVE + NEGATIVE
    if not all(c in exp for c in controls):
        return "OPEN"
    expected_ok = all(exp[c].get("expected") == exp[c].get("got") for c in controls)
    expected_ok = expected_ok and all(exp[c].get("expected") == "PASS" for c in POSITIVE)
    expected_ok = expected_ok and all(exp[c].get("expected") == "REJECT" for c in NEGATIVE)
    reach = ev.get("reachable", {})
    reach_ok = all(reach.get(c) is True for c in CLASSES)
    if expected_ok and reach_ok:
        return "CERTIFIED"
    return "OPEN"


def grade_l1f(ev):
    src = ev.get("sources", {})
    ok = ev.get("computed_by_code") is True and all(src.get(s, {}).get("verified") is True
                                                     for s in REQUIRED_SOURCES)
    return "CERTIFIED" if ok else "OPEN"


def grade_l1g(ev):
    keys = ("a3_f0_rows", "general_light_content", "nonmaximal_susy_basis")
    return "CERTIFIED" if all(ev.get(k) is True for k in keys) else "OPEN"


GRADERS = {"L1-a": grade_l1a, "L1-b": grade_l1b, "L1-c": grade_l1c, "L1-d": grade_l1d,
           "L1-e": grade_l1e, "L1-f": grade_l1f, "L1-g": grade_l1g}


def grade_criteria(evidence):
    return {c: GRADERS[c](evidence.get(c, {})) for c in CRITERIA}


def link1_verdict(grades):
    for c in CRITERIA:
        if grades.get(c) not in GRADES:
            raise ValueError(f"unknown grade for {c}: {grades.get(c)!r}")
    obstructed = [c for c in CRITERIA if grades[c] == "OBSTRUCTED"]
    missing = [c for c in CRITERIA if grades[c] != "CERTIFIED"]
    if obstructed:
        verdict = "LINK1-FAIL"
        link_status = "PARTIAL (certified obstruction recorded)"
    elif not missing:
        verdict = "LINK1-PASS"
        link_status = "PASS"
    else:
        verdict = "LINK1-CONDITIONAL"
        link_status = "PARTIAL"
    c5_ready = all(grades[c] == "CERTIFIED" for c in ("L1-a", "L1-b", "L1-c", "L1-e"))
    return {
        "verdict": verdict,
        "core_link_1_status": link_status,
        "obstructed": obstructed,
        "missing": [{"criterion": c, "grade": grades[c], "cost": COSTS[c]} for c in missing],
        "certified": [c for c in CRITERIA if grades[c] == "CERTIFIED"],
        "c5_inclusion_interface_ready": c5_ready,
        "grades": {c: grades[c] for c in CRITERIA},
    }


def evaluate(evidence):
    return link1_verdict(grade_criteria(evidence))
