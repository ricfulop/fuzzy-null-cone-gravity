"""Executable evidence reducer contract frozen before the audit."""

import ast
from pathlib import Path
import runpy

import pytest

LANE = Path(__file__).resolve().parents[1]
GATE = LANE / "verdict.py"
CONTRACT = runpy.run_path(str(GATE))


def evidence():
    return {
        "schema": 1,
        "criteria": dict.fromkeys(CONTRACT["CRITERIA"], True),
        "probes": dict.fromkeys(
            ("replay", "intersection", "spectrum_and_forecast", "proofs", "counterfactuals"),
            {"tested": True},
        ),
    }


def test_reducer_is_import_free():
    tree = ast.parse(GATE.read_text(encoding="utf-8"))
    for node in ast.walk(tree):
        assert not isinstance(node, (ast.Import, ast.ImportFrom))
        if isinstance(node, ast.Name):
            assert node.id not in {"__import__", "eval", "exec", "open"}


def test_confirmed():
    assert CONTRACT["classify"](evidence()) == "CONFIRMED"


@pytest.mark.parametrize("key", sorted(CONTRACT["CRITERIA"]))
def test_failed_criterion(key):
    item = evidence()
    item["criteria"][key] = False
    expected = "REFUTED" if key in ("core_reproduced", "tensions_reproduced") else "AMENDED"
    assert CONTRACT["classify"](item) == expected


@pytest.mark.parametrize("bad", [0, 1, "true", [], {}])
def test_rejects_untyped_criterion(bad):
    item = evidence()
    item["criteria"]["verifier_sound"] = bad
    with pytest.raises(ValueError):
        CONTRACT["classify"](item)


def test_incomplete_central_evidence():
    item = evidence()
    item["criteria"]["core_reproduced"] = None
    with pytest.raises(ValueError, match="central conclusion unresolved"):
        CONTRACT["classify"](item)


def test_unknown_key():
    item = evidence()
    item["extra"] = {}
    with pytest.raises(ValueError):
        CONTRACT["classify"](item)
