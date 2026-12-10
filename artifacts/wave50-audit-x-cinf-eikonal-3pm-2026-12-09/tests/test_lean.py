"""Rerun the W50 audit Lean certificate check and assert the committed record."""
import json
import subprocess
import sys
from pathlib import Path

import pytest

LANE = Path(__file__).resolve().parents[1]
RECORD = LANE / "results" / "lean_check.json"
STANDARD_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


@pytest.fixture(scope="module")
def check_run():
    return subprocess.run(
        [sys.executable, "-I", "-B", str(LANE / "lean_check.py"), "--check"],
        capture_output=True, text=True, check=False, cwd=LANE,
    )


@pytest.fixture(scope="module")
def record(check_run):
    assert check_run.returncode == 0, check_run.stdout + check_run.stderr
    return json.loads(RECORD.read_text())


def test_check_reproduces_record(check_run):
    assert check_run.returncode == 0, check_run.stdout + check_run.stderr
    assert "record identical" in check_run.stdout


def test_record_ok(record):
    assert record["ok"] is True
    assert record["compile_clean"] is True
    assert record["compile_exit_code"] == 0
    assert record["pure_init"] is True
    assert record["sorry_count"] == 0
    assert record["warnings"] == 0
    assert all(v == 0 for v in record["forbidden_hits"].values())
    assert record["banned_token_hits"] == 0


def test_theorem_count(record):
    assert record["theorems"] >= 12
    assert record["theorems"] == len(record["theorem_names"])


def test_all_mutants_killed(record):
    assert record["mutations_total"] >= record["theorems"]
    assert record["mutations_killed"] == record["mutations_total"]
    assert all(row["killed"] for row in record["mutations"])
    assert record["theorems_without_mutation"] == []
    assert {row["theorem"] for row in record["mutations"]} == set(record["theorem_names"])


def test_standard_axioms_only(record):
    assert record["axioms_standard_only"] is True
    assert set(record["axioms_by_theorem"]) == set(record["theorem_names"])
    for axioms in record["axioms_by_theorem"].values():
        assert set(axioms) <= STANDARD_AXIOMS


def test_c2_python_cross_check(record):
    check = record["c2_python_check"]
    assert check["matches_lean"] is True
    assert check["values"] == {"1": "1/7", "2": "2/63", "3": "199/18480", "4": "1907/405405"}
    assert check["lean_statements"] == check["values"]
