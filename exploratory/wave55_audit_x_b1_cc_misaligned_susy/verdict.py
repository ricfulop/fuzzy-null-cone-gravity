"""Immutable Wave 55 audit decision and completeness rules."""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
DESIGN = json.loads((HERE / "design_gate.json").read_text())
REFUTATIONS = {rule.split(" — ", 1)[0] for rule in DESIGN["severity"]["refutation"]}


def reduce(evidence):
    if type(evidence) is not dict or set(evidence) != {"completion", "findings"}:
        raise ValueError("invalid evidence envelope")
    completion, findings = evidence["completion"], evidence["findings"]
    if type(completion) is not dict or set(completion) != set(DESIGN["mandatory"]):
        raise ValueError("invalid completion keys")
    if any(type(value) is not bool for value in completion.values()):
        raise ValueError("completion values must be booleans")
    if type(findings) is not list:
        raise ValueError("invalid findings")
    ids = set()
    grades = set()
    for finding in findings:
        if type(finding) is not dict or set(finding) != {"id", "grade", "evidence"}:
            raise ValueError("invalid finding")
        key, grade, source = (finding[field] for field in ("id", "grade", "evidence"))
        if any(type(value) is not str or not value.strip() for value in (key, grade, source)):
            raise ValueError("invalid finding fields")
        if key in ids:
            raise ValueError("duplicate finding")
        if grade not in {"refutation", "amendment"}:
            raise ValueError("invalid grade")
        if grade == "refutation" and key not in REFUTATIONS:
            raise ValueError("unregistered refutation")
        if not (HERE / source).resolve().is_relative_to(HERE):
            raise ValueError("external evidence path")
        ids.add(key)
        grades.add(grade)
    missing = [item for item in DESIGN["mandatory"] if not completion[item]]
    if "refutation" in grades:
        label = "REFUTED"
    elif "amendment" in grades:
        label = "AMENDED"
    elif not missing:
        label = "CONFIRMED"
    else:
        label = "INCOMPLETE"
    return {"verdict": label, "complete": not missing, "outstanding": missing}


if __name__ == "__main__":
    print(json.dumps(reduce(json.loads((HERE / "results/evidence.json").read_text())), indent=2))
