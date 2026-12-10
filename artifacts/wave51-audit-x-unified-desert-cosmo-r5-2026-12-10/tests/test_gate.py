from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import pytest

SPEC = spec_from_file_location("audit_gate", Path(__file__).parents[1] / "verdict.py")
AUDIT = module_from_spec(SPEC)
SPEC.loader.exec_module(AUDIT)


def full_record():
    return {
        "completed": dict.fromkeys(AUDIT.GATE["required"], True),
        "repair_sets": {
            name: {"physical_counterfactual_complete": True, "verdict": AUDIT.GATE["closure"]}
            for name in AUDIT.GATE["repair_sets"]
        },
    }


@pytest.mark.parametrize("amendments, expected", [([], "VERIFIED"), (["F01"], "AMENDED")])
def test_complete_closure(amendments, expected):
    assert AUDIT.reduce(full_record() | {"amendments": amendments})["verdict"] == expected


@pytest.mark.parametrize("status", sorted(AUDIT.PHYSICAL_NONCLOSURE))
def test_physical_loss_requires_complete_payload_and_control(status):
    record = full_record()
    record["repair_sets"]["F2"]["verdict"] = status
    assert AUDIT.reduce(record)["verdict"] == "REFUTED"
    record["repair_sets"]["F2"]["physical_counterfactual_complete"] = False
    assert AUDIT.reduce(record)["verdict"] is None
    record["repair_sets"]["F2"]["physical_counterfactual_complete"] = True
    record["repair_sets"]["F0"]["verdict"] = "INVALID_FAIL_CLOSED"
    assert AUDIT.reduce(record)["verdict"] is None


def test_invalid_is_unresolved():
    record = full_record()
    record["repair_sets"]["F1"]["verdict"] = "INVALID_FAIL_CLOSED"
    assert AUDIT.reduce(record)["verdict"] is None
    assert "F1" in AUDIT.reduce(record)["pending"]


def test_empty_record_fails_closed():
    assert AUDIT.reduce({})["verdict"] is None


def test_frozen_suite_cardinality():
    assert set(AUDIT.GATE["level3"]) == {f"F{i:02}" for i in range(1, 11)}
    assert set(AUDIT.GATE["repair_sets"]) == {"F0", "F1", "F2", "F3", "F123"}
