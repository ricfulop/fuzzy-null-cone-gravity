"""Calculate both replay and audit verdicts from per-item evidence grades."""

import csv
import json
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent
GATES = tuple(f"G{n}" for n in range(1, 9))
GRADES = {"PASS", "CONDITIONAL", "OPEN", "FAIL"}
ORDER = ["GO", "HOLD", "NO-GO (scoped)"]
SEVERITIES = ["CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN"]


def table(path):
    with path.open(newline="") as source:
        return list(csv.DictReader(source, delimiter="\t"))


def load_json(path):
    def nonfinite(value):
        raise ValueError(f"nonfinite constant {value}")
    return json.loads(path.read_text(), parse_constant=nonfinite)


def candidate_verdict(grades):
    if set(grades) != set(GATES) or not set(grades.values()) <= GRADES:
        raise ValueError("invalid grade vector")
    if "FAIL" in [grades[g] for g in GATES[:5]]:
        return ORDER[2]
    if all(grades[g] != "OPEN" for g in GATES[:5]) and all(grades[g] != "FAIL" for g in GATES[5:]):
        return ORDER[0]
    return ORDER[1]


def pilot_verdict(grades):
    feasible = grades["pilot feasibility"]
    if feasible in {"OPEN", "FAIL"}:
        return "NO-GO"
    if feasible == "PASS" and grades["dispatch as written"] == "PASS":
        return "GO"
    return "GO-WITH-AMENDMENTS"


def evaluate(rows, checks, original, counts, numerics):
    raw_grades = {row["candidate"]: {g: row[g] for g in GATES} for row in rows}
    track_verdicts = {key: candidate_verdict(row) for key, row in original.items()}
    adjusted = {key: candidate_verdict(row) for key, row in raw_grades.items()}
    results = {}
    for family in dict.fromkeys(row["mechanism"] for row in rows):
        names = [r["candidate"] for r in rows if r["mechanism"] == family and r["candidate"] != "K1x"]
        state = min((adjusted[k] for k in names), key=ORDER.index)
        results[family] = {"state": state, "audit": "AMENDED" if
                           any(track_verdicts[k] != adjusted[k] for k in names)
                           else f"CONFIRMED {state}"}
    grades = {(row["target"], row["check"]): row["grade"] for row in checks}
    assert set(grades.values()) <= GRADES
    scoped = {}
    for (candidate, check), grade in grades.items():
        if check.endswith("obstruction"):
            scoped[candidate] = {"PASS": "UPHELD", "CONDITIONAL": "NARROWED",
                                 "OPEN": "NARROWED", "FAIL": "REFUTED"}[grade]
    aule_flip = candidate_verdict({**original["K2"], "G3": "CONDITIONAL"})
    try:
        pilot_grades = {check: value for (target, check), value in grades.items() if target == "K3a"}
        pilot = pilot_verdict(pilot_grades)
    except KeyError as err:
        raise ValueError("missing pilot grade") from err
    bound = grades["MJ4", "first-principles universal bound"]
    grid = grades["MJ4", "reproduced model grid"]
    floor = "CERTIFIED" if bound == "PASS" else ("NUMERICAL-ON-GRID" if grid in {"PASS", "CONDITIONAL"}
                                                else "REFUTED")
    split = grades["MJ1", "finite leading support"]
    mj1 = {"PASS": "CERTIFIED", "CONDITIONAL": "INFERENCE-UPHELD",
           "FAIL": "REFUTED", "OPEN": "OPEN"}[split]
    next_step = ({"computation": "Pinned known-geometry K3a collapse, restriction and neutral-rank pilot",
                  "cpu_core_hours_cap": 2, "full_pilot_cap": 10}
                 if pilot in {"GO", "GO-WITH-AMENDMENTS"} else None)
    c1 = any(all(row[g] == "PASS" for g in GATES[:4]) for row in raw_grades.values())
    return {"severity": {g: counts[g] for g in SEVERITIES}, "candidate_original": track_verdicts,
            "candidate_audit": adjusted, "mechanisms": results, "scoped_no_go": scoped,
            "aule_anti_d3_sensitivity": aule_flip, "mj1": mj1, "mj4": floor, "k3a": pilot,
            "next": next_step, "strict_tier_a": pilot_grades["strict tier A"],
            "m02": pilot_grades["M02"], "c1_witness": c1,
            "numerics": numerics}


def build():
    findings = table(ROOT / "findings.tsv")
    track = load_json(ROOT / "track_grades.json")
    geometry = load_json(ROOT / "geometry.json")
    heterotic = load_json(ROOT / "heterotic.json")
    aule = load_json(ROOT / "aule.json")
    numbers = {
        "k1_split_rays": [r["ray"] for r in geometry["7-51-13590"]["split"]],
        "k1_d51_action": next(r["c6_action"] for r in geometry["7-51-13590"]["split"] if r["ray"] == 51),
        "k1x_mobile_d3": geometry["5-113-4627-main"]["mobile"],
        "k1x_min_divisors_met": min(geometry["5-113-4627-main"]["meet_counts"]),
        "aule_mobile": aule["net_mobile"],
        "aule_window": aule["window_ads"],
        "aule_m32_GeV": aule["m32_ads"],
        "22b_grid_floor_GeV": heterotic["22B"]["floor"],
        "bhop_grid_floor_GeV": heterotic["BHOP"]["floor"],
        "lg_flux_scaling": {"tadpole": 4*9, "gs": 1/4},
        "known_seed_slots": len([(113,5), (51,7), (81,5), (214,4), (93,5), (93,5), (150,8)]),
    }
    return evaluate(table(ROOT / "grades.tsv"), table(ROOT / "audit_checks.tsv"), track,
                    Counter(f["severity"] for f in findings), numbers)


if __name__ == "__main__":
    print(json.dumps(build(), allow_nan=False, indent=2) + "")
