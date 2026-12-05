"""Pins for the AMD-08 ship (E-Matrix 9e75dfed, swift-voxel #3074) against the D29 probe, and for swift-calcite #3060's Decimal
gravity-order fixtures at that commit. AMD-07 (2b51d60f) is the negative control: the same fixtures reproduce the output
calcite saved there. It also pins calcite #3228's KS_74_4_04 provenance-swap variants through the reducer at the ship,
with two strict-xfail gaps for the two layers of AMD-09 (swift-voxel #3285).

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


GAP_TOP_LEVEL = (
    "AMD-09 layer 1 (swift-voxel #3285): top-level source_provenance_paths must equal b1_mark_provenance; a top-level-only "
    "swap is accepted at 9e75dfed (calcite #3228)"
)
GAP_BOTH_COPIES = (
    "AMD-09 layer 2 (swift-voxel #3285): (source_record_id, provenance_path) pairs must resolve against the pinned upstream "
    "source; a swap of both copies is accepted by the reducer at 9e75dfed (calcite #3228)"
)
KS_74_4_04_CORRECT = {("KS_74_4_04", "candidates[2]"), ("KS_74_4_04_F0", "candidates[2].f0_o7_disjoint_mark")}
KS_74_4_04_SWAPPED = {("KS_74_4_04", "candidates[2].f0_o7_disjoint_mark"), ("KS_74_4_04_F0", "candidates[2]")}


def reducer_at(commit: str):
    probe = load_probe(commit)
    sys.modules["lean_check"] = types.ModuleType("lean_check")  # stub, as build_report does
    clf = probe.load_source("classifier", "classifier.py")
    rep = probe.load_source("reproduce", "reproduce.py")
    rows = clf.loads_strict_json_decimal(probe.read_live(probe.B1B_PATH, probe.B1B_SHA256).decode("utf-8"))["results"]
    return probe, rep, rows


def ks_74_4_04_row(rows: list[dict], top_swap: bool, copies_swap: bool) -> dict:
    row = next(copy.deepcopy(r) for r in rows if r["polytope_id"] == "KS_74_4_04")
    if top_swap:
        row["source_provenance_paths"].reverse()
    if copies_swap:
        row["b1_mark_provenance"]["source_provenance_paths"].reverse()
    return row


def with_row(rows: list[dict], replacement: dict) -> dict:
    kept = [copy.deepcopy(r) for r in rows if r["polytope_id"] != "KS_74_4_04"]
    return {"results": kept + [replacement]}


def ks_74_4_04_pairs(result: dict) -> list:
    marks = [m for m in result["mark_pairs"] if m[0] == "KS_74_4_04"]
    assert len(marks) == 1, marks
    _, sids, paths = marks[0]
    return list(zip(sids, paths))


@pytest.fixture(scope="module")
def ship_reducer():
    return reducer_at(SHIP)


def test_reducer_accepts_each_ks_74_4_04_provenance_swap_at_the_ship(ship_reducer):
    probe, rep, rows = ship_reducer
    for copies_swap in (False, True):
        result = probe.run(rep, with_row(rows, ks_74_4_04_row(rows, top_swap=True, copies_swap=copies_swap)), "b2")
        assert result["status"] == "accepted"
        assert ks_74_4_04_pairs(result) == [
            ("KS_74_4_04", "candidates[2].f0_o7_disjoint_mark"),
            ("KS_74_4_04_F0", "candidates[2]"),
        ]


def test_merged_duplicate_exports_all_four_pairs_in_either_order_at_the_ship(ship_reducer):
    probe, rep, rows = ship_reducer
    swapped = ks_74_4_04_row(rows, top_swap=True, copies_swap=True)
    clean_first = probe.run(rep, {"results": copy.deepcopy(rows) + [copy.deepcopy(swapped)]}, "b2")
    swapped_first = probe.run(rep, {"results": [copy.deepcopy(swapped)] + copy.deepcopy(rows)}, "b2")
    for result in (clean_first, swapped_first):
        assert result["status"] == "accepted"
        pairs = ks_74_4_04_pairs(result)
        assert len(pairs) == 4
        assert set(pairs) == KS_74_4_04_CORRECT | KS_74_4_04_SWAPPED


def test_mismatched_provenance_length_is_rejected_at_the_ship(ship_reducer):
    probe, rep, rows = ship_reducer
    row = ks_74_4_04_row(rows, top_swap=False, copies_swap=False)
    row["source_provenance_paths"] = row["source_provenance_paths"][:1]
    result = probe.run(rep, with_row(rows, row), "b2")
    assert result["status"] == "rejected"
    assert result["error"] == "ValueError"
    assert result["message"].startswith("source_record_ids len 2 != source_provenance_paths len 1")


def test_negative_control_amd07_exports_no_provenance_paths():
    probe, rep, rows = reducer_at(AMD07)
    result = probe.run(rep, {"results": copy.deepcopy(rows)}, "b2")
    assert result["status"] == "accepted"
    assert all(paths is None for _, _, paths in result["mark_pairs"])


@pytest.mark.xfail(strict=True, reason=GAP_TOP_LEVEL)
def test_amd09_gap_top_level_provenance_mismatch_is_rejected(ship_reducer):
    probe, rep, rows = ship_reducer
    result = probe.run(rep, with_row(rows, ks_74_4_04_row(rows, top_swap=True, copies_swap=False)), "b2")
    assert result["status"] == "rejected"


@pytest.mark.xfail(strict=True, reason=GAP_BOTH_COPIES)
def test_amd09_gap_both_copies_provenance_swap_is_rejected(ship_reducer):
    probe, rep, rows = ship_reducer
    result = probe.run(rep, with_row(rows, ks_74_4_04_row(rows, top_swap=True, copies_swap=True)), "b2")
    assert result["status"] == "rejected"


GAP_B1_RAW_PIN = (
    "AMD-09 layer 2 pin (swift-voxel #3906): the probe pins the B1 evaluated file (dcd33c18...) and the B1b raw handoff "
    "(bbb78f42...), but not the B1 raw handoff (142e3ff7...) that the B1 rows name, so layer 2 cannot bind a B1 row"
)
GAP_ALIAS_BOTH_COPIES = (
    "AMD-09 layer 2 (swift-voxel #3906): an alias whose top-level and b1_mark_provenance both name a non-upstream pair is "
    "accepted at 9e75dfed; once source_handoff_sha256 binds the pair it must be rejected"
)
B1_RAW_SHA256_EXPECTED = "142e3ff76f154ac7cb28faf4210bbea83fded77785b698a1e6d3461862aacd1b"


@pytest.mark.xfail(strict=True, reason=GAP_B1_RAW_PIN)
def test_gap_probe_pins_the_b1_raw_handoff_sha():
    probe = load_probe(SHIP)
    assert getattr(probe, "B1_RAW_SHA256", None) == B1_RAW_SHA256_EXPECTED


@pytest.mark.xfail(strict=True, reason=GAP_ALIAS_BOTH_COPIES)
def test_gap_alias_with_both_copies_at_a_non_upstream_pair_is_rejected(ship_reducer):
    probe, rep, rows = ship_reducer
    alias = copy.deepcopy(next(r for r in rows if r["polytope_id"] == probe.TEMPLATE_B_ID))
    for block in (alias, alias["b1_mark_provenance"]):
        block["source_record_ids"] = [probe.ALIAS_CONTROL_ID]
        block["source_provenance_paths"] = [probe.ALIAS_CONTROL_PATH]
    result = probe.run(rep, {"results": copy.deepcopy(rows) + [alias]}, "b2")
    assert result["status"] == "rejected"
