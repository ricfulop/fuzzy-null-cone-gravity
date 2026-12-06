"""This audit's own M02 classifier (erratum 51): grades come from evidence through these functions,
and the M02 verdict comes from the grades.  It extends 24C's pre-registered gauge rule with one
bound-based FAIL class required by the audit brief: a *certified* lower bound on the required
threshold that exceeds the largest threshold the vacuum class can supply inside a stated scope.
Every PASS class is reachable with synthetic evidence (erratum 33); see test_audit.py.
"""
from __future__ import annotations

GATES = ("freeze", "operators", "lifetimes", "gauge", "higgs")


def freeze_grade(complete: bool, obstructed: bool = False) -> str:
    return "FAIL" if obstructed else "PASS" if complete else "OPEN"


def operators_grade(evidence: list[str]) -> str:
    if "FAIL" in evidence:
        return "FAIL"
    if evidence and all(e in ("COMPUTED", "EXACT_ZERO") for e in evidence):
        return "PASS"
    return "OPEN"


def lifetimes_grade(lower_envelopes: dict, limits: dict) -> str:
    if any(lower_envelopes.get(k) is not None and lower_envelopes[k] <= v for k, v in limits.items()):
        return "FAIL"
    if all(lower_envelopes.get(k) is not None for k in limits):
        return "PASS"
    return "OPEN"


def gauge_grade(fitted: bool = False, residual=None, tolerance=None, required_lower=None,
                achievable_upper=None, certified: bool = False, base_upper=None) -> str:
    if fitted:
        return "FAIL"
    if residual is not None and tolerance is not None:
        return "PASS" if abs(residual) <= tolerance else "FAIL"
    if certified and required_lower is not None and achievable_upper is not None \
            and required_lower > achievable_upper:
        return "FAIL"
    return "OPEN"


def gauge_feasibility(required_lower, achievable_upper, certified, base_upper=None) -> str:
    if certified and required_lower > achievable_upper:
        return "INFEASIBLE IN THESE VACUA"
    if required_lower > achievable_upper:
        return "INFEASIBLE IN SCOPE, NOT CERTIFIED"
    if base_upper and required_lower > base_upper:
        return f"NOT DECIDED: infeasible at c = 1, needs log coefficient c >= {required_lower / base_upper:.2f}"
    return "FEASIBLE"


def higgs_grade(spectrum_complete: bool, roots_in_band: bool | None) -> str:
    if not spectrum_complete or roots_in_band is None:
        return "OPEN"
    return "PASS" if roots_in_band else "FAIL"


def m02(grades: dict) -> str:
    if set(grades) != set(GATES) or set(grades.values()) - {"PASS", "OPEN", "FAIL"}:
        raise ValueError("five valid grades required")
    if "FAIL" in grades.values():
        return "M02-FAIL (scoped)"
    if "OPEN" in grades.values():
        return "M02-CONDITIONAL"
    return "M02-PASS"


def classify(evidence: dict) -> dict:
    """evidence[target] = {freeze: {...}, operators: [...], lifetimes: {...}, gauge: {...}, higgs: {...}}"""
    out = {}
    for t, ev in evidence.items():
        g = {
            "freeze": freeze_grade(**ev["freeze"]),
            "operators": operators_grade(ev["operators"]),
            "lifetimes": lifetimes_grade(ev["lifetimes"]["lower"], ev["lifetimes"]["limits"]),
            "gauge": gauge_grade(**ev["gauge"]),
            "higgs": higgs_grade(**ev["higgs"]),
        }
        gg = ev["gauge"]
        out[t] = {"grades": g, "M02": m02(g),
                  "gauge_feasibility": gauge_feasibility(gg.get("required_lower", 0.0),
                                                         gg.get("achievable_upper", 0.0),
                                                         gg.get("certified", False),
                                                         gg.get("base_upper"))}
    return out


def recommendation(verdicts: dict) -> str:
    fails = sorted(t for t, v in verdicts.items() if v["M02"].startswith("M02-FAIL"))
    conds = sorted(t for t, v in verdicts.items() if v["M02"] == "M02-CONDITIONAL")
    if conds and fails:
        return f"HOLD {', '.join(conds)}; scoped FAIL for {', '.join(fails)}"
    if conds:
        return f"HOLD {', '.join(conds)}"
    if fails:
        return f"scoped FAIL for {', '.join(fails)}"
    return "PASS"
