"""Audit X23F verdicts, computed from per-item grades (erratum 51).

GRADES holds this audit's grade for each Track 23F finding and the audit's own
items. The top-level verdicts (S1, X23D A01, the model recommendation and the
audit's overall stance on 23F) are pure functions of these grades and of the
measured component-search counts in outputs/. test_audit_x23f.py flips grades
and counts and checks that the verdicts move.
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))

SEVERITIES = ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")

# Grade of each 23F finding by this audit: (severity, audit status).
# status: CONFIRMED, CONFIRMED_STRENGTHENED, REGRADED, NOT_REDERIVED, REFUTED.
GRADES = {
    "F01": ("CRITICAL", "CONFIRMED_STRENGTHENED"),
    "F02": ("VERIFIED_PASS", "CONFIRMED"),
    "F03": ("VERIFIED_PASS", "CONFIRMED"),
    "F04": ("MINOR", "REGRADED"),
    "F05": ("MINOR", "CONFIRMED"),
    "F06": ("OPEN", "NOT_REDERIVED"),
    "F07": ("OPEN", "CONFIRMED"),
    "F08": ("MINOR", "CONFIRMED"),
}

# This audit's own items: True means the stated check holds.
CHECKS = {
    "contrasts_lift_independent": True,       # probe 1, integer certificates on all 15 runs
    "x_fields_same_triplet": True,            # probe 1, matched SU(3)_h weights
    "both_baryons_in_all_15": True,           # probe 1
    "full_group_no_cross_pair_survivor": True,  # probe 2, 4096 parts x all lifts, 3 strata, 2 prescriptions
    "x23d_missed_forced_invariants": True,    # probe 2, Pluecker-forced cross baryons
    "eigenvector_step_sound": True,           # probe 2
    "d1_spot_checks_pass": True,              # probe 4, 15/15
    "positive_control_reproduced": True,      # probe 4
    "f04_degree7_confirmed": True,            # probe 4
    "verdict_computed_23f": True,             # probe 6, erratum 51
    "replay_23f_clean": True,                 # probe 6
}

SEARCH_FILES = {"z4r": "outputs/component_search_z4r.json", "parity": "outputs/component_search_parity.json",
                "z4r_T1": "outputs/component_search_z4r_T1.json", "z4r_T2": "outputs/component_search_z4r_T2.json"}


def load_search(kind):
    with open(os.path.join(HERE, SEARCH_FILES[kind]), encoding="utf-8") as fh:
        return json.load(fh)["summary"]


def s1_verdict(grades=None, checks=None):
    g = GRADES if grades is None else grades
    c = CHECKS if checks is None else checks
    ok = (g["F01"][1] in ("CONFIRMED", "CONFIRMED_STRENGTHENED") and c["contrasts_lift_independent"]
          and c["x_fields_same_triplet"] and c["both_baryons_in_all_15"] and c["eigenvector_step_sound"])
    return "CONFIRMED" if ok else "REFUTED"


def a01_verdict(s1, n_component_witnesses):
    """X23D A01 ('the model has D-flat supports keeping an exact parity / Z4R')."""
    if s1 == "REFUTED":
        return "UPHELD"
    return "AMENDED" if n_component_witnesses > 0 else "WITHDRAWN"


def model_verdict(s1, n_c2_open):
    """KILL (scoped) only if S1 holds and no component witness leaves C2 open."""
    if s1 == "REFUTED":
        return "HOLD"
    return "HOLD" if n_c2_open > 0 else "KILL_SCOPED"


def track_verdict(grades=None, checks=None):
    """Audit's overall stance on Track 23F's recommendation."""
    g = GRADES if grades is None else grades
    c = CHECKS if checks is None else checks
    if s1_verdict(g, c) == "REFUTED":
        return "OVERTURNED"
    defects = [k for k, (sev, st) in g.items() if st == "REFUTED"]
    if defects or not c["verdict_computed_23f"] or not c["replay_23f_clean"]:
        return "UPHELD_WITH_DEFECTS"
    return "UPHELD_SCOPE_AMENDED" if any(st == "REGRADED" for _, st in g.values()) else "UPHELD"


def tally(grades=None):
    g = GRADES if grades is None else grades
    t = {s: 0 for s in SEVERITIES}
    for sev, _ in g.values():
        t[sev] += 1
    return t


def compute(summaries=None, grades=None, checks=None):
    if summaries is None:
        summaries = {k: load_search(k) for k in SEARCH_FILES}
    s1 = s1_verdict(grades, checks)
    n_wit = sum(s["n_distinct_witnesses"] for s in summaries.values())
    n_open = sum(s["n_c2_open"] for s in summaries.values())
    return {"S1": s1, "X23D_A01": a01_verdict(s1, n_wit), "model": model_verdict(s1, n_open),
            "track_23F": track_verdict(grades, checks), "tally_23F_findings": tally(grades),
            "component_witnesses": n_wit, "component_c2_open": n_open}


if __name__ == "__main__":
    print(json.dumps(compute(), indent=1, sort_keys=True))
