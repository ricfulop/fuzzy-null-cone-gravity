"""Live reducer and evidence-binding tests."""
import hashlib
import json
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import verdict


def bundle(probe="B3", check="condensate_robustness", status="pass"):
    records = {
        key: {
            "probe": key,
            "checks": dict.fromkeys(names, "pass"),
            "measurements": {name: {"fixture": True} for name in names},
        }
        for key, names in verdict.GATE["checks"].items()
    }
    records[probe]["checks"][check] = status
    payloads = {key: json.dumps(value).encode() for key, value in records.items()}
    return {
        "schema": 1,
        "baseline": verdict.GATE["baseline"],
        "sha256": {key: hashlib.sha256(raw).hexdigest() for key, raw in payloads.items()},
    }, payloads


@pytest.mark.parametrize(("probe", "check", "status", "expected"), [
    ("B3", "condensate_robustness", "pass", verdict.VERIFIED),
    ("B3", "condensate_robustness", "fail", verdict.REFUTED),
    ("B1", "followup_tampers", "fail", verdict.AMENDED),
    ("B2", "angular_global_bound", "incomplete", verdict.INVALID),
    ("B2", "angular_global_bound", True, verdict.INVALID),
    ("B4", "repair_sets", None, verdict.INVALID),
])
def test_outcomes(probe, check, status, expected):
    assert verdict.reduce(*bundle(probe, check, status)) == expected


@pytest.mark.parametrize("change", ["missing", "unbound", "wrong_probe", "duplicate",
                                  "nonfinite", "schema_bool", "bad_baseline",
                                  "extra", "missing_measurement", "empty_measurement"])
def test_tamper(change):
    manifest, payloads = bundle()
    raw = payloads["B1"]
    record = json.loads(raw)
    if change == "missing":
        del payloads["B1"]
    elif change == "unbound":
        payloads["B1"] += b" "
    elif change == "schema_bool":
        manifest["schema"] = True
    elif change == "bad_baseline":
        manifest["baseline"] = "0" * 40
    elif change == "extra":
        payloads["B5"] = raw
    else:
        if change == "wrong_probe":
            record["probe"] = "B2"
        if change == "missing_measurement":
            del record["measurements"]["custody"]
        if change == "empty_measurement":
            record["measurements"]["custody"] = {}
        raw = json.dumps(record).encode()
        if change == "duplicate":
            raw = raw[:-1] + b', "probe": "B1"}'
        if change == "nonfinite":
            raw = raw.replace(b"true", b"NaN")
        payloads["B1"] = raw
        manifest["sha256"]["B1"] = hashlib.sha256(raw).hexdigest()
    assert verdict.reduce(manifest, payloads) == verdict.INVALID
