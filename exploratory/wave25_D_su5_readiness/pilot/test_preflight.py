"""Checks on the N = 5 pre-flight record. Reads JSON only; does not import the kernel.

Run from this folder with:
    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 PYTHONDONTWRITEBYTECODE=1 \
    python3 -m pytest -p no:cacheprovider -W error -v
"""
import copy
import glob
import hashlib
import json
import math
import os
import shutil

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
BANNED = chr(111) + chr(114) + chr(120)


def _strict(name):
    raise ValueError("non-standard JSON constant: " + name)


def _load(path):
    with open(path, "r", encoding="utf-8") as handle:
        return json.load(handle, parse_constant=_strict)


def _sha(path):
    with open(path, "rb") as handle:
        return hashlib.sha256(handle.read()).hexdigest()


def _row_passes(row, tolerance, limit):
    return bool(all(row[k] <= tolerance[k] for k in tolerance) and row["max_phase_increment"] < limit)


@pytest.fixture(scope="session", autouse=True)
def _teardown_pycache():
    yield
    for root, dirs, files in os.walk(HERE):
        for name in files:
            if name.endswith(".pyc"):
                os.remove(os.path.join(root, name))
        for name in dirs:
            if name == "__pycache__":
                shutil.rmtree(os.path.join(root, name), ignore_errors=True)


@pytest.fixture(scope="module")
def gate():
    return _load(os.path.join(HERE, "design_gate.json"))


@pytest.fixture(scope="module")
def record():
    return _load(os.path.join(HERE, "preflight_n5.json"))


def test_vendored_code_matches_frozen_pins(gate):
    for item in gate["vendored_code"]:
        assert _sha(os.path.join(HERE, "vendor", item["file"])) == item["sha256"], item["file"]


def test_record_reports_pass_and_strict_json(record):
    with open(os.path.join(HERE, "preflight_n5.json"), "r", encoding="utf-8") as handle:
        text = handle.read()
    json.loads(text, parse_constant=_strict)
    assert record["verdict"] == "PREFLIGHT-PASS"
    assert record["N5"]["N"] == 5 and record["N5"]["d"] == 24
    assert record["N5"]["fermion_matrix_size"] == 384


def test_three_configurations_all_within_tolerance(record, gate):
    rows = record["N5"]["rows"]
    assert len(rows) == gate["pre_flight"]["n5_kernel"]["configs"] == 3
    tolerance = gate["pre_flight"]["n5_kernel"]["tolerances"]
    for row in rows:
        assert _row_passes(row, tolerance, record["phase_jump_limit"])
        assert row["passes"] is True


def test_negative_control_fails_on_every_configuration(record):
    assert record["N5"]["negative_control_fails_on_every_config"] is True
    for row in record["N5"]["rows"]:
        assert row["negative_control_fails"] is True
        assert row["negative_control_max_direct_error"] > record["tolerance"]["relative_force"]


def test_continuity_is_below_the_jump_limit(record):
    for row in record["N5"]["rows"]:
        assert 0.0 <= row["max_phase_increment"] < record["phase_jump_limit"]


def test_headline_numbers_are_finite_and_small(record):
    for row in record["N5"]["rows"]:
        for key in ("relative_force", "action_abs", "logabs_abs", "phase_abs", "reverse_relative"):
            assert math.isfinite(row[key]) and row[key] < 1e-9


def test_mutation_tolerance_violation_flips_the_row(record, gate):
    tolerance = gate["pre_flight"]["n5_kernel"]["tolerances"]
    row = copy.deepcopy(record["N5"]["rows"][0])
    assert _row_passes(row, tolerance, record["phase_jump_limit"])
    row["relative_force"] = 5e-6
    assert not _row_passes(row, tolerance, record["phase_jump_limit"])


def test_mutation_large_phase_jump_flips_the_row(record, gate):
    tolerance = gate["pre_flight"]["n5_kernel"]["tolerances"]
    row = copy.deepcopy(record["N5"]["rows"][1])
    row["max_phase_increment"] = 1.8
    assert not _row_passes(row, tolerance, record["phase_jump_limit"])


def test_no_banned_token_in_lane_files():
    hits = []
    for path in glob.glob(os.path.join(HERE, "**", "*"), recursive=True):
        if os.path.isfile(path) and not path.endswith(".pyc"):
            with open(path, "rb") as handle:
                if BANNED in handle.read().decode("utf-8", errors="ignore").lower():
                    hits.append(path)
    assert hits == []
