"""Audit X17E probe 6: integrity of 17E's 112-row handoff against the 7ae8031 bank.

Checks (all exact, no numerics beyond float equality):
* the row IDs are the bank IDs, in the bank order, with no additions or removals;
* event, family, parameters and epsilon are copied unchanged;
* gain_margin = 1 - sup|L| from the bank (exact float equality);
* the use label is a fixed function of (bank status, family), so no row is reclassified
  relative to the bank status that X16E audited at 439c56b;
* principle tags follow 17E's stated rule (dilatation compatible iff A_ohmic; the
  classical port matches only the A_ohmic gamma = 1 null rows);
* status HOLD, derived_echo false, offset_selected false, no new rows, and no row
  carries a field that could read as a derived prediction.
"""

from collections import Counter
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXPECTED_USE = {
    ("A_ohmic", "valid"): "conditional_injection",
    ("B_drude", "valid"): "conditional_injection",
    ("C_thermal_ohmic", "valid"): "separate_threshold_sensitive",
    ("D_gapped", "unstable_ergoregion"): "exclude_gain_flagged",
    ("A_ohmic", "unstable_ergoregion"): "exclude_gain_flagged",
    ("A_ohmic", "no_echo"): "null_control",
}
FORBIDDEN_ROW_KEYS = {"prediction", "derived", "derived_prediction", "predicted_echo", "selected"}


def load(name):
    return json.loads((HERE / "input" / name).read_text())


def audit(handoff=None, bank=None, x16e=None):
    handoff = handoff if handoff is not None else load("t17e_wall_principle_handoff.json")
    bank = bank if bank is not None else load("echo_template_7ae8031.json")
    x16e = x16e if x16e is not None else load("x16e_audit_results_439c56b.json")
    sets = bank["parameter_sets"]
    by_id = {r["id"]: r for r in sets}
    rows = handoff["rows"]
    issues = []
    if [r["id"] for r in rows] != [r["id"] for r in sets]:
        issues.append("row IDs or order differ from the bank")
    for r in rows:
        src = by_id.get(r["id"])
        if src is None:
            issues.append(f"unknown id {r['id']}")
            continue
        if r["event"] != src["remnant"] or r["family"] != src["family"]:
            issues.append(f"event/family changed: {r['id']}")
        if r["params_M_units"] != src["params"] or r["epsilon"] != src["epsilon"]:
            issues.append(f"parameters changed: {r['id']}")
        if r["gain_margin"] != 1 - src["stability"]["sup_absL"]:
            issues.append(f"gain margin differs: {r['id']}")
        expected = EXPECTED_USE.get((src["family"], src["status"]))
        if r["use"] != expected:
            issues.append(f"use relabelled: {r['id']} {r['use']} vs {expected}")
        tags = r["principle_tags"]
        if (tags["dilatation"] == "compatible") != (src["family"] == "A_ohmic"):
            issues.append(f"dilatation tag inconsistent: {r['id']}")
        is_null = src["family"] == "A_ohmic" and src["params"].get("gamma") == 1.0
        if (tags["classical_ingoing_port_match"] == "matched_null") != is_null:
            issues.append(f"port tag inconsistent: {r['id']}")
        if is_null != (r["use"] == "null_control"):
            issues.append(f"null control mismatch: {r['id']}")
        if FORBIDDEN_ROW_KEYS & set(r):
            issues.append(f"prediction-like key: {r['id']}")
    counts = Counter(r["use"] for r in rows)
    if dict(counts) != handoff["classification_counts"]:
        issues.append("classification_counts disagree with rows")
    status_counts = Counter(r["status"] for r in sets)
    if dict(status_counts) != x16e["template"]["status_counts"]:
        issues.append("bank status counts differ from the X16E audit")
    if handoff["status"] != "HOLD" or handoff["derived_echo"] is not False:
        issues.append("status/derived_echo changed")
    if handoff["offset_selected"] is not False or handoff["new_rows"]:
        issues.append("offset selected or new rows present")
    if handoff["source_commit"] != "7ae8031a5e100f925038c4944a8cf8ba3e92a8ed":
        issues.append("source commit changed")
    return {
        "rows": len(rows), "bank_rows": len(sets),
        "use_counts": dict(sorted(counts.items())),
        "bank_status_counts": dict(sorted(status_counts.items())),
        "x16e_status_counts": x16e["template"]["status_counts"],
        "use_is_function_of_bank_status_and_family": not any("relabelled" in i for i in issues),
        "status": handoff["status"], "derived_echo": handoff["derived_echo"],
        "new_rows": len(handoff["new_rows"]),
        "issues": issues, "pass": not issues,
    }


if __name__ == "__main__":
    out = audit()
    (HERE / "handoff_audit_results.json").write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")
    print(json.dumps({k: v for k, v in out.items() if k != "issues"}), len(out["issues"]))
