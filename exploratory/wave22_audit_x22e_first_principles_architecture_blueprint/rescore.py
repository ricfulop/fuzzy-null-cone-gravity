"""Independent re-implementation of the frozen 22E rubric (audit X22E, probe 1) and the
audit's re-grading scenarios (probes 4 and 5).

Inputs are byte copies of 22E's own files from commit 3cbcee38af8f54159252ccf9cab969f2c3227d5f
(inputs_22e/, sha256 in decisions.tsv).  Nothing here imports 22E code.
Output: rescore_results.json (strict JSON).
"""
import csv
import json
from pathlib import Path

FOLDER = Path(__file__).resolve().parent
INPUTS = FOLDER / "inputs_22e"

GRADE = {"obstructed": -3, "open": 0, "plausible": 1, "demonstrated": 2, "native": 3}
WEIGHT = {"C1": 4, "C2": 4, "C3": 3, "C4": 5, "C5": 2}
L4_WEIGHT = 4


def cpu_points(hours):
    if hours is None:
        return 0
    if hours <= 8:
        return 2
    return 1 if hours <= 32 else 0


def modal_points(total, job):
    if total is None or job is None:
        return 0
    if total == 0:
        return 2
    return 1 if (total <= 1000 and job <= 250) else 0


def score(row):
    """Weighted sum, executability and anti-drift terms, as frozen in rubric.json (0f00834)."""
    s = sum(WEIGHT[c] * GRADE[row[c]] for c in WEIGHT)
    s += L4_WEIGHT * row["L4"]
    s += 3 if row["compact"] else 0
    s += cpu_points(row["cpu_hours"]) + modal_points(row["modal_total"], row["modal_job"])
    s += 2 if row["new_handle"] else 0
    s -= 4 * row["strikes"]
    return s


def eligible(row):
    blocked = row["strikes"] >= 2 or row["structural_stop"]
    return not (blocked and not row["new_handle"])


def rank(rows):
    keyed = [(not eligible(r), -score(r), -GRADE[r["C4"]], r["id"]) for r in rows]
    order = sorted(range(len(rows)), key=lambda i: keyed[i])
    return [{"rank": k + 1, "id": rows[i]["id"], "score": score(rows[i]), "eligible": eligible(rows[i]),
             "C4_points": GRADE[rows[i]["C4"]]} for k, i in enumerate(order)]


def synthetic(best):
    row = {c: ("native" if best else "obstructed") for c in WEIGHT}
    row.update(id="synthetic-first" if best else "synthetic-last", L4=3 if best else 0,
               compact=best, cpu_hours=1 if best else None, modal_total=0 if best else None,
               modal_job=0 if best else None, strikes=0 if best else 2,
               structural_stop=not best, new_handle=best)
    return row


# Missed architecture (probe 5).  Conservative grades; see report.md finding A18.
HET_ORBIFOLD_Z4R = {
    "id": "Het-orbifold-Z4R", "C1": "open", "C2": "plausible", "C3": "open", "C4": "plausible",
    "C5": "open", "L4": 0, "compact": True, "cpu_hours": 8, "modal_total": 0, "modal_job": 0,
    "strikes": 0, "structural_stop": False, "new_handle": True,
    "source_ids": ["1009.0905", "1012.4574", "0708.2691", "1110.5229"],
}

# Audit re-grading scenarios.  Each override is (id, field, new value, reason id in findings.tsv).
SCENARIOS = {
    "audit_minimum": {
        "overrides": [
            ("CICY-GS", "new_handle", False, "A12"),
            ("asymmetric-Het", "C1", "obstructed", "A14"),
        ],
        "add": [HET_ORBIFOLD_Z4R],
    },
    "audit_minimum_asym_C1_open": {
        "overrides": [
            ("CICY-GS", "new_handle", False, "A12"),
            ("asymmetric-Het", "C1", "open", "A14"),
        ],
        "add": [HET_ORBIFOLD_Z4R],
    },
    "audit_if_X22B_confirms_22B_M1_M3": {
        "overrides": [
            ("CICY-GS", "new_handle", False, "A12"),
            ("CICY-GS", "C4", "obstructed", "A12"),
            ("CICY-GS", "strikes", 1, "A12"),
            ("CICY-GS", "structural_stop", True, "A12"),
            ("asymmetric-Het", "C1", "obstructed", "A14"),
        ],
        "add": [HET_ORBIFOLD_Z4R],
    },
}


def load_22e_rows():
    return json.loads((INPUTS / "architecture_inputs.json").read_text())


def load_22e_table():
    with (INPUTS / "architectures.tsv").open() as handle:
        return {r["id"]: {"rank": int(r["rank"]), "score": int(r["score"]), "eligible": r["eligible"] == "True"}
                for r in csv.DictReader(handle, delimiter="\t")}


def apply(rows, scenario):
    out = [dict(r) for r in rows]
    by_id = {r["id"]: r for r in out}
    for ident, field, value, _ in scenario["overrides"]:
        by_id[ident][field] = value
    out.extend(dict(r) for r in scenario["add"])
    return out


def build():
    rubric = json.loads((INPUTS / "rubric.json").read_text())
    assert rubric["weights"] == {**WEIGHT, "L4": L4_WEIGHT}
    assert rubric["grades"] == GRADE
    rows = load_22e_rows()
    published = load_22e_table()
    mine = rank(rows)
    mismatches = [r["id"] for r in mine
                  if (r["rank"], r["score"], r["eligible"]) != (published[r["id"]]["rank"],
                                                               published[r["id"]]["score"],
                                                               published[r["id"]]["eligible"])]
    # Probe 1: does the frozen reachability sort test exercise eligibility dominance?
    first, last = synthetic(True), synthetic(False)
    score_only = sorted([last, first], key=lambda r: -score(r))
    result = {
        "description": "Independent rescoring of 22E (numerical integer arithmetic, exact)",
        "rows_22e": len(rows),
        "mismatches_vs_22e_architectures_tsv": mismatches,
        "ranking_22e_recomputed": mine,
        "top6_22e": [[r["id"], r["score"]] for r in mine[:6]],
        "synthetic_first_score": score(first),
        "synthetic_last_score": score(last),
        "synthetic_order_unchanged_without_eligibility_key": [r["id"] for r in score_only] == [first["id"], last["id"]],
        "scenarios": {},
    }
    for name, scenario in SCENARIOS.items():
        ranked = rank(apply(rows, scenario))
        result["scenarios"][name] = {
            "overrides": [list(o) for o in scenario["overrides"]],
            "added": [r["id"] for r in scenario["add"]],
            "top6": [[r["id"], r["score"], r["eligible"]] for r in ranked[:6]],
            "scores": {r["id"]: r["score"] for r in ranked if r["id"] in
                       ("CICY-GS", "asymmetric-Het", "IIB-dP5-global", "IIB-dP0-global", "Het-orbifold-Z4R")},
            "eligible": {r["id"]: r["eligible"] for r in ranked if r["id"] in
                         ("CICY-GS", "asymmetric-Het", "IIB-dP5-global", "Het-orbifold-Z4R")},
        }
    return result


if __name__ == "__main__":
    (FOLDER / "rescore_results.json").write_text(json.dumps(build(), indent=2, sort_keys=True, allow_nan=False) + "\n")
