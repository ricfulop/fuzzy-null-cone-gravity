"""Frozen scoring and fictitious end controls."""
import json
from pathlib import Path

RUBRIC = json.loads(Path(__file__).with_name("rubric.json").read_text())
CRITERIA = tuple(f"C{i}" for i in range(1, 6))


def evaluate(row):
    grades = {key: RUBRIC["grades"][row[key]] for key in CRITERIA}
    weights = RUBRIC["weights"]
    eligible = not ((row["strikes"] >= 2 or row["structural_stop"]) and not row["new_handle"])
    cpu = row["cpu_hours"]
    modal = row["modal_total"]
    job = row["modal_job"]
    cpu_points = 0 if cpu is None else 2 if cpu <= 8 else int(cpu <= 32)
    modal_points = 0 if modal is None or job is None else 2 if modal == 0 else int(modal <= 1000 and job <= 250)
    total = sum(weights[key] * grades[key] for key in CRITERIA)
    total += weights["L4"] * row["L4"] + 3 * row["compact"] + cpu_points + modal_points
    total += 2 * row["new_handle"] - 4 * row["strikes"]
    if eligible and min(grades.values()) >= 2:
        verdict = "VIABLE"
    elif eligible and max(grades.values()) >= 1 and row["condition"]:
        verdict = "CONDITIONAL"
    else:
        verdict = "BLOCKED"
    return {"eligible": eligible, "score": total, "verdict": verdict, "C4_points": grades["C4"]}


def rank_key(row):
    result = evaluate(row)
    return (-result["eligible"], -result["score"], -result["C4_points"], row["id"])


def synthetic(best):
    return dict.fromkeys(CRITERIA, "native" if best else "obstructed") | {
        "id": "synthetic-first" if best else "synthetic-last",
        "condition": "",
        "L4": 3 if best else 0,
        "compact": best,
        "cpu_hours": 1 if best else None,
        "modal_total": 0 if best else None,
        "modal_job": 0 if best else None,
        "strikes": 0 if best else 2,
        "structural_stop": not best,
        "new_handle": best,
    }
