"""Frozen Task-0 gate unit tests for Wave 53 Track 2A (W53-XB3-1LOOP-EIKONAL)."""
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
def clean_evidence():
    return {
        "custody": dict.fromkeys(DESIGN["custody_keys"], "pass"),
        "probes_completed": dict.fromkeys(DESIGN["probe_keys"], True),
        "verification": dict.fromkeys(DESIGN["verification_keys"], "pass"),
        "decisive": dict.fromkeys(DESIGN["decisive_keys"], "clear"),
        "counterfactual_replay": dict.fromkeys(
            DESIGN["counterfactual_cases"], DESIGN["target_verdict"]
        ),
        "material_amendments": [],
        "scope_correction": False,
    }


def test_confirmed_when_everything_passes(clean_evidence):
    assert CLASSIFY(clean_evidence) == "CONFIRMED"


@pytest.mark.parametrize("key", DESIGN["verification_keys"])
def test_failed_or_unresolved_verification_amends(clean_evidence, key):
    clean_evidence["verification"][key] = "fail"
    assert CLASSIFY(clean_evidence) == "AMENDED"
    clean_evidence["verification"][key] = "unresolved"
    assert CLASSIFY(clean_evidence) == "AMENDED"


def test_material_amendment_or_scope_correction_amends(clean_evidence):
    clean_evidence["material_amendments"] = ["post-squash portability defect"]
    assert CLASSIFY(clean_evidence) == "AMENDED"
    clean_evidence["material_amendments"] = []
    clean_evidence["scope_correction"] = True
    assert CLASSIFY(clean_evidence) == "AMENDED"


@pytest.mark.parametrize("key", DESIGN["decisive_keys"])
def test_decisive_witness_refutes_even_with_incomplete_probe(clean_evidence, key):
    clean_evidence["decisive"][key] = "witness"
    clean_evidence["probes_completed"]["probe4"] = False
    assert CLASSIFY(clean_evidence) == "REFUTED"


@pytest.mark.parametrize("key", DESIGN["custody_keys"])
def test_custody_failure_precedes_refuted(clean_evidence, key):
    clean_evidence["custody"][key] = "fail"
    clean_evidence["decisive"]["numerical_contradiction"] = "witness"
    assert CLASSIFY(clean_evidence) == "INVALID"


@pytest.mark.parametrize("key", DESIGN["probe_keys"])
def test_incomplete_probe_without_witness_is_invalid(clean_evidence, key):
    clean_evidence["probes_completed"][key] = False
    assert CLASSIFY(clean_evidence) == "INVALID"


def test_f123_verdict_flip_requires_decisive_witness(clean_evidence):
    clean_evidence["counterfactual_replay"]["F123"] = "BOUNDARY3_OBSTRUCTED"
    assert CLASSIFY(clean_evidence) == "INVALID"
    clean_evidence["decisive"]["verdict_flip_f123"] = "witness"
    assert CLASSIFY(clean_evidence) == "REFUTED"


def test_f0_through_f3_variation_allowed_with_f123_unchanged(clean_evidence):
    clean_evidence["counterfactual_replay"]["F1"] = "BOUNDARY3_OBSTRUCTED"
    assert CLASSIFY(clean_evidence) == "CONFIRMED"


def test_rejects_int_as_bool_and_malformed_shapes(clean_evidence):
    bad = dict(clean_evidence)
    bad["scope_correction"] = 0
    assert CLASSIFY(bad) == "INVALID"
    bad2 = dict(clean_evidence)
    bad2["probes_completed"] = dict(clean_evidence["probes_completed"], probe1=1)
    assert CLASSIFY(bad2) == "INVALID"
    bad3 = dict(clean_evidence)
    bad3["material_amendments"] = ["   "]
    assert CLASSIFY(bad3) == "INVALID"
    del bad3["custody"]
    assert CLASSIFY(bad3) == "INVALID"


def test_cli_rejects_duplicate_json_keys(tmp_path, clean_evidence):
    fixture = tmp_path / "dup.json"
    raw = json.dumps(clean_evidence)[:-1] + ', "scope_correction": true}'
    fixture.write_text(raw, encoding="utf-8")
    proc = subprocess.run(
        [sys.executable, "-B", str(GATE), str(fixture)],
        check=True,
        capture_output=True,
        text=True,
    )
    assert proc.stdout.strip() == "INVALID"
