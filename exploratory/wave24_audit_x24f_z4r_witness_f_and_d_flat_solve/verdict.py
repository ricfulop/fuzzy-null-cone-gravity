"""Audit X24F verdict code (erratum 51): every verdict and severity is computed from grades.

Grades are plain strings or integers collected in grades.json by handoff.py from the probe outputs.
The rules below were fixed before the grades were filled in; test_audit.py flips single grades
and checks that the verdicts move as stated.
"""
V1_CERT = "CERTIFIED"
V1_SCOPE = "CERTIFIED-WITH-SCOPE"
V1_NOT = "NOT-CERTIFIED"
V2_ROUTE = "UNDECIDED-WITH-ROUTE"
V2_PLAUS = "PLAUSIBLY-OBSTRUCTED"
V2_OPEN = "OPEN"
REC_A = "(a) HOLD and run the C1 input preflight"
REC_B = "(b) refer the model to the user for closure (Gate ii)"
REC_C = "(c) refer a scoped new-stratum search to the user"
SEVERITIES = ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")


def v1_verdict(g):
    """CERTIFIED needs the generic incidence proof for independent coefficients AND a certified
    treatment of every known string coefficient relation.  With the incidence proof alone (and the
    relations only numerically checked) the grade is CERTIFIED-WITH-SCOPE."""
    if g["counts"] != "PASS" or g["v1_incidence_independent"] != "PASS" or g["v1_all_order_deficit"] < 1:
        return V1_NOT
    if g["v1_string_relations"] == "PASS":
        return V1_CERT
    return V1_SCOPE


def v2_verdict(g):
    """PLAUSIBLY-OBSTRUCTED: some retained row is led by a single moduli-independent trilinear (so
    T/U cannot act at leading order), the first T/U-dependent correction sits at higher degree, and
    no published correlator route decides the rest.  A published, costed route gives
    UNDECIDED-WITH-ROUTE.  Anything else is OPEN."""
    if g["v2_certified_root"] == "YES":
        return V2_OPEN                       # a root would reopen the stratum; handled upstream
    if g["preflight_route_published"] == "YES":
        return V2_ROUTE
    if g["v2_single_trilinear_rows"] >= 1 and g["v2_first_tu_degree_min"] > 3 and \
            g["v1_incidence_independent"] == "PASS":
        return V2_PLAUS
    return V2_OPEN


def recommendation(g):
    v1, v2 = v1_verdict(g), v2_verdict(g)
    if v2 == V2_ROUTE or v1 == V1_NOT:
        return REC_A
    if v1 in (V1_CERT, V1_SCOPE) and v2 == V2_PLAUS:
        return REC_B
    if g["new_stratum_candidates"] == "YES":
        return REC_C
    return REC_A


def finding_severity(f):
    """Severity of one 24F finding from its audit grades:
    * claim_holds in {PASS, PASS-SCOPED, FAIL, OPEN};
    * claimed_status: what 24F asserted (e.g. VERIFIED_PASS, OPEN);
    * changes_verdict: YES if the defect flips the model recommendation;
    * changes_scope: YES if the defect changes the strength or scope of a stated certificate."""
    h = f["claim_holds"]
    if h == "PASS":
        return "VERIFIED_PASS"
    if h == "PASS-SCOPED":
        return "MINOR" if f["changes_scope"] == "YES" else "VERIFIED_PASS"
    if h == "OPEN":
        return "OPEN" if f["claimed_status"] == "OPEN" else "MINOR"
    if f["changes_verdict"] == "YES":
        return "CRITICAL"
    if f["changes_scope"] == "YES":
        return "MAJOR"
    return "MINOR"


def score(grades):
    sev = {fid: finding_severity(f) for fid, f in grades["findings"].items()}
    tally = {s: sum(1 for v in sev.values() if v == s) for s in SEVERITIES}
    g = grades["model"]
    return {"V1": v1_verdict(g), "V2": v2_verdict(g), "recommendation": recommendation(g),
            "severity": sev, "tally": tally}
