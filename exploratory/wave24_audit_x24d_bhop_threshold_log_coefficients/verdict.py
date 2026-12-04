"""Erratum 51: every audit verdict is computed here from grades.  No verdict is typed by hand.

Gauge gate (24D's frozen rule, applied per scope):
  FEASIBLE       if any mechanism has a derived, unfitted match (MATCH_DERIVED);
  FAIL (scoped)  if every mechanism is EXCLUDED_CERTIFIED within the scope;
  UNDECIDED      otherwise.
Recommendation:
  (b) if the primary-scope gauge verdict is FAIL (scoped);
  (a) if UNDECIDED and the proposed pilot is decisive and not blocked by policy;
  (c) otherwise (HOLD BHOP, no further compute).
"""

GRADES = ("EXCLUDED_CERTIFIED", "EXCLUDED_HEURISTIC", "OPEN", "MATCH_DERIVED")
MECHANISMS = ("adjoint_kahler", "vector_powerlaw", "single_region_log", "multi_region_log",
              "matter_towers", "complex_structure_constants", "string_remainder")
FINDING_GRADES = ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")
LAW_PARTS = ("anomaly_cancellation", "h00_only", "torsion_object", "common_shift_all_four",
             "ray_slopes", "stability_chamber")
LAW_GRADES = ("PASS", "PASS_WITH_CORRECTION", "FAIL")


def gauge_verdict(grades):
    if set(grades) != set(MECHANISMS) or not set(grades.values()) <= set(GRADES):
        raise ValueError("unknown mechanism or grade")
    values = list(grades.values())
    if "MATCH_DERIVED" in values:
        return "FEASIBLE"
    if all(v == "EXCLUDED_CERTIFIED" for v in values):
        return "FAIL (scoped)"
    return "UNDECIDED"


def heuristic_status(grades):
    """Informational: which mechanisms survive even heuristic exclusion."""
    return sorted(k for k, v in grades.items() if v in ("OPEN", "MATCH_DERIVED"))


def adjoint_law_verdict(parts):
    if set(parts) != set(LAW_PARTS) or not set(parts.values()) <= set(LAW_GRADES):
        raise ValueError("unknown law part or grade")
    values = list(parts.values())
    if "FAIL" in values:
        return "REFUTED"
    if "PASS_WITH_CORRECTION" in values:
        return "CONFIRMED-WITH-CORRECTIONS"
    return "CONFIRMED"


def recommendation(gauge, pilot):
    if gauge == "FAIL (scoped)":
        return "(b)"
    if gauge == "UNDECIDED" and pilot["decisive"] and not pilot["policy_blocked"]:
        return "(a)"
    return "(c)"


def tally(findings):
    out = {g: 0 for g in FINDING_GRADES}
    for row in findings:
        if row["grade"] not in out:
            raise ValueError(row)
        out[row["grade"]] += 1
    return out


def decide(scopes, law_parts, pilot, findings, primary="design_gate_gs_le_1"):
    gauge = {name: gauge_verdict(g) for name, g in scopes.items()}
    return {
        "gauge_by_scope": gauge,
        "gauge_primary": gauge[primary],
        "open_mechanisms_by_scope": {name: heuristic_status(g) for name, g in scopes.items()},
        "adjoint_law": adjoint_law_verdict(law_parts),
        "recommendation": recommendation(gauge[primary], pilot),
        "tally": tally(findings),
    }
