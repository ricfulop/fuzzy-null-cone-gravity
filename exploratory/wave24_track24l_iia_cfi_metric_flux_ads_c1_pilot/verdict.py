"""Frozen grading of the measured record (design_gate.json: grades, verdict, recommendation_rule).

Pure functions of the record so that pytest can mutate single fields and grades (erratum 51)."""
import common

GATE = common.load_json("design_gate.json")
TH = GATE["thresholds"]
CLASSES = GATE["verdict"]["classes"]


def st(C, g):
    return C.get(g, {}).get("status", "OPEN")


def g18_status(sup_upper, certified_lower, threshold=TH["threshold_kk"]):
    """PASS: a certified lower bound on the lightest KK m^2 L^2 reaches the threshold.
    FAIL: the spin-2 upper bound stays below the threshold at its supremum over the flux domain."""
    if certified_lower is not None and certified_lower >= threshold:
        return "PASS"
    if sup_upper is not None and sup_upper < threshold:
        return "FAIL"
    return "OPEN"


def kk_m2L2(mu1sq_over_R6, VR_over_V0):
    return 6 * mu1sq_over_R6 * abs(VR_over_V0)


def g19_status(rows, th=TH):
    """rows: list of (g_s, alpha' R6 / 6)."""
    if any(g <= th["threshold_gs_pass"] and c <= th["threshold_curv_pass"] for g, c in rows):
        return "PASS"
    if rows and all(g >= th["threshold_gs_fail"] or c >= th["threshold_curv_fail"] for g, c in rows):
        return "FAIL"
    return "OPEN"


def closed_grade(C):
    if any(st(C, g) == "FAIL" for g in ("G01", "G03", "G07", "G08")):
        return "FAIL-CONSISTENCY"
    g15 = C.get("G15")
    if g15 is not None and g15.get("count", 0) > 0 and st(C, "G17") == "FAIL":
        return "FAIL-AXION"
    if (all(st(C, g) == "PASS" for g in ("G01", "G03", "G07", "G08", "G13", "G16"))
            and g15 is not None and (g15.get("count") == 0 or st(C, "G17") == "PASS")):
        return "PASS"
    return "OPEN"


def control_grade(C):
    if st(C, "G18") == "PASS" and st(C, "G19") == "PASS":
        return "PASS"
    if st(C, "G18") == "FAIL" or st(C, "G19") == "FAIL":
        return "FAIL"
    return "OPEN"


def d6_grade(C):
    if all(st(C, g) == "PASS" for g in ("G04", "G09", "G11")):
        return "PASS"
    if st(C, "G04") == "FAIL" or st(C, "G11") == "FAIL":
        return "FAIL"
    return "OPEN"


def chirality_grade(C):
    if st(C, "G20") == "PASS":
        return "PASS"
    if st(C, "G20") == "FAIL" and C["G20"].get("three_families_impossible_left_invariant", False):
        return "FAIL"
    return "OPEN"


def grades(C):
    return {"closed": closed_grade(C), "control": control_grade(C), "d6": d6_grade(C),
            "chirality": chirality_grade(C)}


def verdict_from_grades(g):
    triggered = []
    if g["closed"] == "FAIL-AXION":
        triggered.append("AXION-UNLIFTED")
    if g["control"] == "FAIL":
        triggered.append("CONTROL-FAIL")
    if g["closed"] == "FAIL-CONSISTENCY" or g["d6"] == "FAIL":
        triggered.append("CONSISTENCY-FAIL")
    if triggered:
        return {"primary_verdict": triggered[0], "verdict_classes": triggered}
    if g["closed"] == "PASS" and g["control"] == "PASS" and g["d6"] == "PASS":
        return {"primary_verdict": "C1-CANDIDATE", "verdict_classes": ["C1-CANDIDATE"]}
    return {"primary_verdict": "INCOMPLETE", "verdict_classes": ["INCOMPLETE"]}


def recommendation(v, g, kk_flux_independent):
    p = v["primary_verdict"]
    if p == "C1-CANDIDATE":
        return {"recommendation": "RECOMMEND-PRIMARY", "scope": "Gate ii: the user decides"}
    if p == "INCOMPLETE":
        return {"recommendation": "HOLD", "scope": "missing grades"}
    if g["control"] == "FAIL" and kk_flux_independent:
        return {"recommendation": "RECOMMEND-NOT-PRIMARY",
                "scope": "scoped KILL of route c as specified: the literal CFI section 6.2 minimum and its whole "
                         "(lam0, kappa) family on the S3 x S3 cover, at leading order"}
    return {"recommendation": "HOLD", "scope": "repair named in the record"}


def evaluate(C, kk_flux_independent=None):
    if kk_flux_independent is None:
        kk_flux_independent = bool(C.get("G18", {}).get("flux_independent_bound", False))
    g = grades(C)
    v = verdict_from_grades(g)
    r = recommendation(v, g, kk_flux_independent)
    return {"grades": g, **v, **r}
