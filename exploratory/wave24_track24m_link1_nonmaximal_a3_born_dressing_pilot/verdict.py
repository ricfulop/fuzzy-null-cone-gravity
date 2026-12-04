"""Measured Wave 24M gate grading."""
from fractions import Fraction as Q

from link1_contract import link1

MARGIN = Q(1, 10**8)
GATES = ("N1", "N2", "N3", "N4", "N5")


def grade_n1(m):
    return (
        m["quadratic_coefficient"] == "-1"
        and m["factor_two_coefficient"] == "-2"
        and m["corrected_column"] == ["313/2500", "629/20000", "0", "0"]
        and m["swapped_column"] != m["corrected_column"]
        and m["all_crossed_sums_zero"] and m["dropped_crossed_detected"]
        and m["soft_z4"] == "5/3" and m["circular_control_detected"]
        and m["n8"]["matches"] == m["n8"]["comparisons"] == 320
        and m["n8"]["archived_box_replay_agrees"]
        and all(Q(g["tree_slack_lower"]) > 0 for g in m["controls"].values())
    )


def pilot_grades(m):
    if "N1" not in m:
        return {}
    grades = {"N1": "PASS" if grade_n1(m["N1"]) else "FAIL-data"}
    if grades["N1"] != "PASS" or "N2" not in m:
        return grades
    n2 = m["N2"]
    checks = n2["cut_requirements"]["remainder_checks"]
    certified = all(checks.get(key) is True for key in (
        "complete_single_minus_finite_cut", "rational_remainder_certified_or_proven_local",
        "common_finite_transfer_conversion_certified", "dressed_nonmaximal_contact_columns_certified",
    ))
    valid_source = n2["source_residues_per_lambda_over_2pi"] == ["0", "0"]
    grades["N2"] = "PASS" if certified and valid_source else "FAIL-data"
    if grades["N2"] != "PASS":
        return grades
    # A positive candidate must survive N3 and N4 on one and the same piece.
    separated = [p for p in n2["pieces"].values() if p.get("profiled_linear") is not None
                 and p.get("all_contacts_profiled") is True and interval_margin(p["profiled_linear"]) > MARGIN]
    grades["N3"] = "PASS" if separated else "FAIL-structural"
    if not separated:
        return grades
    joint = [p for p in separated if p.get("schur") is not None and interval_margin(p["schur"]) > MARGIN
             and p.get("common_targets_certified") is True and p.get("no_null_family_certified") is True]
    grades["N4"] = "PASS" if joint else "FAIL-structural"
    if joint:
        grades["N5"] = "PASS" if any(useful(p) for p in joint) else "FAIL-loose"
    return grades


def interval_margin(edges):
    lo, hi = map(Q, edges)
    if lo > hi:
        raise ValueError("reversed certificate")
    return max(lo, -hi, Q(0))


def useful(p):
    if p.get("verified_uncovered_exclusion", False) and p.get("excluded_matched_point"):
        return True
    bound = p.get("abs_a3_bound")
    return (bound is not None and Q(bound) >= 0 and p.get("matched_tree_control") is True
            and Q(bound)**2 <= 100 * Q(p["matched_f00"]))


def pilot_verdict(grades):
    for gate in GATES:
        grade = grades.get(gate)
        if grade is None:
            return "INCOMPLETE"
        if grade == "FAIL-loose" and gate == "N5":
            return "PILOT-STOP-LOOSE"
        if grade.startswith("FAIL-"):
            return f"PILOT-FAIL [{gate}-{grade.removeprefix('FAIL-')}]"
        if grade != "PASS":
            return "INCOMPLETE"
    return "PILOT-PASS"


def c5_grade(git, archive, expected_link):
    if len(git["records"]) != 184 or set(git["records"]) != set(archive["records"]):
        return "NOT-READY"
    for report in (git, archive):
        if any(report["link1"].get(key) != value for key, value in expected_link.items()):
            return "NOT-READY"
        for entry in report["records"].values():
            result = entry["result"]
            key = "qualified_class" if entry["qualified_expected"] else "class"
            if result.get(key) != entry["expected"] or not result.get("reason"):
                return "NOT-READY"
            if set(result.get("dependencies", {})) != {"artifact_bytes", "payload_authorization"}:
                return "NOT-READY"
    for name, entry in git["records"].items():
        got = entry["result"]
        if got["replay_policy"] == "byte-only" and got != archive["records"][name]["result"]:
            return "NOT-READY"
        if got["scope"] == "REPLAY-BENCHMARK":
            deps = got["dependencies"]
            if not all(dep.get("verified") for dep in deps.values()):
                return "NOT-READY"
    for report in (git, archive):
        v02 = report["records"]["V_series/V02_sha256_only_binding_replay"]["result"]
        if v02["replay_policy"] != "byte-only" or v02["qualified_class"] != "PASS[REPLAY-BENCHMARK]":
            return "NOT-READY"
        if report["link1"]["production_with_fixture"] != "LINK1-CONDITIONAL":
            return "NOT-READY"
    return "READY"
