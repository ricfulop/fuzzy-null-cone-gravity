"""Frozen classification of completed audit evidence."""
import json
from pathlib import Path
import sys


def classify(evidence):
    if not isinstance(evidence, dict):
        return "INVALID"
    if evidence.get("custody") is not True or evidence.get("controls") is not True:
        return "INVALID"
    probes = evidence.get("probes")
    if not isinstance(probes, dict) or set(probes) != {"A", "B", "C", "D"}:
        return "INVALID"
    if any(value is not True for value in probes.values()):
        return "INVALID"
    for field in ("central_failures", "material_amendments"):
        findings = evidence.get(field)
        if not isinstance(findings, list) or any(
            not isinstance(finding, str) or not finding.strip() for finding in findings
        ):
            return "INVALID"
    if evidence["central_failures"]:
        return "REFUTED"
    if evidence["material_amendments"]:
        return "AMENDED"
    return "VERIFIED"


if __name__ == "__main__":
    print(classify(json.loads(Path(sys.argv[1]).read_text())))
