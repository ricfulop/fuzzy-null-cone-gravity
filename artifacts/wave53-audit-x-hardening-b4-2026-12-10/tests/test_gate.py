import json
from pathlib import Path
import runpy
import subprocess
import sys

import pytest


GATE = Path(__file__).resolve().parents[1] / "verdict.py"
MODULE = runpy.run_path(str(GATE))
CLASSIFY = MODULE["classify"]
DESIGN = MODULE["DESIGN"]


@pytest.fixture
def evidence():
    return {
        "custody": dict.fromkeys(DESIGN["custody_keys"], "pass"),
        "verification": dict.fromkeys(DESIGN["verification_keys"], "pass"),
        "decisive": dict.fromkeys(DESIGN["decisive_keys"], "clear"),
        "scope_correction": False,
    }


def test_verified(evidence):
    assert CLASSIFY(evidence) == "VERIFIED"


@pytest.mark.parametrize("key", DESIGN["verification_keys"])
def test_unresolved_required_check(evidence, key):
    evidence["verification"][key] = "unresolved"
    assert CLASSIFY(evidence) == "AMENDED"


def test_scope_correction(evidence):
    evidence["scope_correction"] = True
    assert CLASSIFY(evidence) == "AMENDED"


@pytest.mark.parametrize("key", DESIGN["decisive_keys"])
def test_decisive_witness_survives_incomplete_checks(evidence, key):
    evidence["decisive"][key] = "witness"
    evidence["verification"]["b4c"] = "unresolved"
    assert CLASSIFY(evidence) == "REFUTED"


@pytest.mark.parametrize("key", DESIGN["custody_keys"])
def test_custody_takes_precedence(evidence, key):
    evidence["custody"][key] = "unresolved"
    evidence["decisive"]["level5_false_acceptance"] = "witness"
    assert CLASSIFY(evidence) == "INVALID"


def test_rejects_malformed_status(evidence):
    evidence["verification"]["b4a"] = []
    assert CLASSIFY(evidence) == "INVALID"


def test_rejects_omission(evidence):
    del evidence["decisive"]["b4c_counterexample"]
    assert CLASSIFY(evidence) == "INVALID"


def test_rejects_duplicate_json(tmp_path, evidence):
    fixture = tmp_path / "fixture.json"
    fixture.write_text(json.dumps(evidence)[:-1] + ', "scope_correction": true}')
    result = subprocess.run(
        [sys.executable, "-B", str(GATE), str(fixture)], check=True, capture_output=True, text=True
    )
    assert result.stdout.strip() == "INVALID"
