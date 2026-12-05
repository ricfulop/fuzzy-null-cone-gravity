"""Pins for the AMD-08 ship (E-Matrix 9e75dfed, voxel #3074) against the D29 probe, and for calcite #3060's Decimal
gravity-order fixtures at that commit. AMD-07 (2b51d60f) is the negative control: the same fixtures reproduce the output
calcite saved there.

Each replay runs on its own instance of the probe module, loaded from this lane's file, so the module that
test_verify_amd07_d29_b2_intake.py pins to 2b51d60f is never changed. Read-only; no runs, no spend.
"""

from __future__ import annotations

import copy
import hashlib
import importlib.util
import subprocess
import sys
import types
from pathlib import Path

import pytest

LANE = Path(__file__).resolve().parent
PROBE_PATH = LANE / "verify_amd07_d29_b2_intake.py"
AMD07 = "2b51d60f"
SHIP = "9e75dfed"
SHIP_FULL = "9e75dfed4a02ea4dcd58aa3826f2be2b9508f097"
MATRIX_DIR = "exploratory/wave25_E_link4_inverse_filter_matrix"
SHIP_SHA256 = {
    "classifier.py": "24d835cdf4422721a8b69ce76da5aa973dd99956189743fee1815c9f2f32acf2",
    "design_gate.json": "0c014fd052955fb4b4ccbf5184a829acb62b2c9d4c7caa64aa63d27e6b8c3848",
}

BASE = ('{"model":"single_yukawa","alpha":[1,1],"range_um":[50,50],'
        '"matched_single_yukawa":true,"harmonics_complete":true,'
        '"construction":"abs_alpha+gaussian_window_2sigma"}')
PAYLOAD_RAW = {
    "BASE": BASE,
    "ALIAS": BASE.replace('"range_um":[50,50]', '"lambda_um":[5e1,50.0]').replace('"alpha":[1,1]', '"alpha":[1.0,1e0]'),
    "SHIFT": BASE.replace('"alpha":[1,1]', '"alpha":[1.000000000000000000000001,1.000000000000000000000001]'),
    "INT_SHIFT": BASE.replace('"alpha":[1,1]', '"alpha":[2,2]'),
    "UNMATCHED": BASE.replace('"matched_single_yukawa":true', '"matched_single_yukawa":false'),
    "DEC_ALPHA": BASE.replace('"alpha":[1,1]', '"alpha":[0.01,0.01]'),
    "DEC_RANGE": BASE.replace('"range_um":[50,50]', '"range_um":[5.0,5.0]'),
}
DIRECT_VERDICTS = {
    "BASE": "EXCLUDED",
    "ALIAS": "EXCLUDED",
    "SHIFT": "EXCLUDED",
    "INT_SHIFT": "EXCLUDED",
    "UNMATCHED": "TEMPLATE_CHECK_REQUIRED",
    "DEC_ALPHA": "OPEN_NOT_EXCLUDED_BY_BOUNDED_WINDOW",
    "DEC_RANGE": "OPEN_NOT_EXCLUDED_BY_BOUNDED_WINDOW",
}
ORDERS = [
    ("BASE",), ("ALIAS",), ("SHIFT",),
    ("BASE", "ALIAS"), ("ALIAS", "BASE"),
    ("UNMATCHED", "ALIAS"), ("ALIAS", "UNMATCHED"),
    ("BASE", "SHIFT"), ("SHIFT", "BASE"),
    ("BASE", "INT_SHIFT"), ("INT_SHIFT", "BASE"),
    ("UNMATCHED", "BASE"), ("BASE", "UNMATCHED"),
    ("BASE", "DEC_ALPHA"), ("DEC_ALPHA", "BASE"),
    ("BASE", "DEC_RANGE"), ("DEC_RANGE", "BASE"),
]
EXCLUDED = ("OK", 1, "EXCLUDED")
TEMPLATE = ("OK", 1, "TEMPLATE_CHECK_REQUIRED")
CONFLICT = ("RAISE", "ValueError", "Conflicting duplicate geometry key")
DECIMAL_REFUSED = ("RAISE", "TypeError", "Object of type Decimal is not JSON serializable")
SHIP_OUTCOMES = {
    ("BASE",): EXCLUDED,
    ("ALIAS",): EXCLUDED,
    ("SHIFT",): EXCLUDED,
    ("BASE", "ALIAS"): EXCLUDED,
    ("ALIAS", "BASE"): EXCLUDED,
    ("UNMATCHED", "ALIAS"): CONFLICT,
    ("ALIAS", "UNMATCHED"): CONFLICT,
    ("BASE", "SHIFT"): CONFLICT,
    ("SHIFT", "BASE"): CONFLICT,
    ("BASE", "INT_SHIFT"): CONFLICT,
    ("INT_SHIFT", "BASE"): CONFLICT,
    ("UNMATCHED", "BASE"): CONFLICT,
    ("BASE", "UNMATCHED"): CONFLICT,
    ("BASE", "DEC_ALPHA"): CONFLICT,
    ("DEC_ALPHA", "BASE"): CONFLICT,
    ("BASE", "DEC_RANGE"): CONFLICT,
    ("DEC_RANGE", "BASE"): CONFLICT,
}
AMD07_OUTCOMES = {
    ("BASE",): EXCLUDED,
    ("ALIAS",): DECIMAL_REFUSED,
    ("SHIFT",): DECIMAL_REFUSED,
    ("BASE", "ALIAS"): EXCLUDED,
    ("ALIAS", "BASE"): DECIMAL_REFUSED,
    ("UNMATCHED", "ALIAS"): TEMPLATE,
    ("ALIAS", "UNMATCHED"): DECIMAL_REFUSED,
    ("BASE", "SHIFT"): EXCLUDED,
    ("SHIFT", "BASE"): DECIMAL_REFUSED,
    ("BASE", "INT_SHIFT"): EXCLUDED,
    ("INT_SHIFT", "BASE"): EXCLUDED,
    ("UNMATCHED", "BASE"): TEMPLATE,
    ("BASE", "UNMATCHED"): EXCLUDED,
    ("BASE", "DEC_ALPHA"): EXCLUDED,
    ("DEC_ALPHA", "BASE"): DECIMAL_REFUSED,
    ("BASE", "DEC_RANGE"): EXCLUDED,
    ("DEC_RANGE", "BASE"): DECIMAL_REFUSED,
}


def load_probe(commit: str):
    spec = importlib.util.spec_from_file_location(f"d29_probe_at_{commit}", PROBE_PATH)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    module.MATRIX_COMMIT = commit
    return module


def gravity_replay(commit: str) -> tuple[dict, dict]:
    probe = load_probe(commit)
    sys.modules["lean_check"] = types.ModuleType("lean_check")  # stub, as build_report does
    clf = probe.load_source("classifier", "classifier.py")
    rep = probe.load_source("reproduce", "reproduce.py")
    rows = clf.loads_strict_json_decimal(probe.read_live(probe.B1B_PATH, probe.B1B_SHA256).decode("utf-8"))["results"]
    seed = next(r for r in rows if r["polytope_id"] == "KS_74_4_05" and r["S_type"] == "dP0")
    payloads = {k: clf.loads_strict_json_decimal(v) for k, v in PAYLOAD_RAW.items()}
    direct = {k: clf.classify_short_range_gravity_json(v)["status"] for k, v in PAYLOAD_RAW.items()}

    def intake(names):
        batch = []
        for name in names:
            row = copy.deepcopy(seed)
            row["short_range_gravity_intake"] = payloads[name]
            batch.append(row)
        try:
            out = rep._evaluate_b2_moritz_trilayers({"results": batch})
        except Exception as error:
            return ("RAISE", type(error).__name__, str(error).split(" (")[0])
        marks = out["marks"]
        return ("OK", len(marks), marks[0]["gravity_slot"])

    return direct, {names: intake(names) for names in ORDERS}


@pytest.fixture(scope="module")
def ship_report():
    return load_probe(SHIP).build_report()


@pytest.fixture(scope="module")
def amd07_report():
    return load_probe(AMD07).build_report()


@pytest.fixture(scope="module")
def ship_gravity():
    return gravity_replay(SHIP)


@pytest.fixture(scope="module")
def amd07_gravity():
    return gravity_replay(AMD07)


def test_ship_descends_from_amd07_and_its_bytes_are_the_pinned_ones():
    ancestor = subprocess.run(["git", "-C", str(LANE), "merge-base", "--is-ancestor", AMD07, SHIP_FULL])
    assert ancestor.returncode == 0
    for rel, expected in SHIP_SHA256.items():
        data = subprocess.run(
            ["git", "-C", str(LANE), "show", f"{SHIP_FULL}:{MATRIX_DIR}/{rel}"],
            check=True,
            capture_output=True,
        ).stdout
        assert hashlib.sha256(data).hexdigest() == expected


def test_every_d29_probe_case_is_met_at_the_ship(ship_report):
    assert len(ship_report["cases"]) == 85
    assert ship_report["unmet"] == []
    assert ship_report["probe_errors"] == []


def test_the_ship_closes_the_59_gap_cases_and_regresses_none(ship_report, amd07_report):
    met_at_ship = {c["name"]: c["met"] for c in ship_report["cases"]}
    gaps = [c["name"] for c in amd07_report["cases"] if not c["met"]]
    assert len(gaps) == 59
    assert all(met_at_ship[name] for name in gaps)
    regressed = [c["name"] for c in amd07_report["cases"] if c["met"] and not met_at_ship[c["name"]]]
    assert regressed == []


def test_direct_gravity_verdicts_are_unchanged_by_the_ship(ship_gravity, amd07_gravity):
    assert ship_gravity[0] == DIRECT_VERDICTS
    assert amd07_gravity[0] == DIRECT_VERDICTS


def test_calcite_3060_gravity_orders_are_settled_at_the_ship(ship_gravity):
    assert ship_gravity[1] == SHIP_OUTCOMES


def test_negative_control_the_same_fixtures_reproduce_the_amd07_output(amd07_gravity):
    assert amd07_gravity[1] == AMD07_OUTCOMES
