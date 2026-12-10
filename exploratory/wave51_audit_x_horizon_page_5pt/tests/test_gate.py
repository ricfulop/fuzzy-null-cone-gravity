import importlib.util
from pathlib import Path

import pytest

spec = importlib.util.spec_from_file_location(
    "wave51_frozen_verdict", Path(__file__).resolve().parents[1] / "verdict.py"
)
gate = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gate)


def evidence():
    return {
        "checks": {
            key: {"passed": True, "evidence": "fixture"}
            for key in gate.GATE["mandatory_checks"]
        },
        "claims": {
            key: {"assessment": "supported", "evidence": "fixture"}
            for key in gate.GATE["physics_claims"]
        },
    }


@pytest.mark.parametrize(
    ("assessment", "expected"),
    [("supported", "VERIFIED"), ("amend", "AMENDED"), ("undetermined", "AMENDED"),
     ("contradicted", "REFUTED"), ("invalid", gate.INVALID)],
)
def test_claim_assessment(assessment, expected):
    record = evidence()
    record["claims"]["h2_double_soft"]["assessment"] = assessment
    assert gate.reduce(record) == expected


@pytest.mark.parametrize("passed", [False, None, 1, "true", []])
def test_mandatory_check_requires_literal_success(passed):
    record = evidence()
    record["checks"]["isolated_replay"]["passed"] = passed
    assert gate.reduce(record) == gate.INVALID


def test_incomplete_record_and_blank_locator():
    record = evidence()
    record["claims"]["h3_reducer"]["evidence"] = " "
    assert gate.reduce(record) == gate.INVALID
    del record["checks"]["isolated_replay"]
    assert gate.reduce(record) == gate.INVALID
