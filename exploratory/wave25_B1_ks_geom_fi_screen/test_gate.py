"""Pre-registration gate, reachability, hygiene, and Lean verification tests for Lane B1."""

from __future__ import annotations

import csv
import json
from pathlib import Path
import pytest

from lean_check import verify_lean
from verdict import REQUIRED_GATES, compute_verdict

HERE = Path(__file__).resolve().parent
BANNED_TOKEN = chr(111) + chr(114) + chr(120)


def test_design_gate_strict_json_and_schema():
    raw = (HERE / "design_gate.json").read_text(encoding="utf-8")
    gate = json.loads(raw)
    # Round-trip strict RFC-8259 check
    json.dumps(gate, allow_nan=False)
    assert gate["lane"] == "B1"
    assert gate["base_commit"].startswith("70cee3f")
    assert gate["compute_budget"]["remote_spend_usd"] == 0.0
    assert gate["compute_budget"]["max_threads_per_job"] <= 2
    assert gate["compute_budget"]["max_load_1min"] <= 24.0
    assert set(gate["gates"].keys()) == set(REQUIRED_GATES)
    assert gate["frozen_ks_slice"]["h21_values"] == [2, 3, 4]


def test_verdict_all_classes_reachable_and_grade_flip_mutations():
    all_pass = {g: "PASS" for g in REQUIRED_GATES}
    res_pass = compute_verdict(all_pass)
    assert res_pass["verdict"] == "B1-PASS"
    assert res_pass["b2_handoff_ready"] is True

    # Single-grade flip mutations from B1-PASS
    for stop_gate in ("G0_lean_mukai_fi", "G1_controls", "G2_stage1_stage2_geom"):
        mutated = dict(all_pass)
        mutated[stop_gate] = "FAIL"
        out = compute_verdict(mutated)
        assert out["verdict"] == "B1-STOP"
        assert out["b2_handoff_ready"] is False

    for hold_gate in ("G3_orientifold_fi", "G4_b2_handoff"):
        mutated = dict(all_pass)
        mutated[hold_gate] = "OPEN"
        out = compute_verdict(mutated)
        assert out["verdict"] == "B1-HOLD"
        assert out["b2_handoff_ready"] is False

    exhausted = dict(all_pass)
    exhausted["G2_stage1_stage2_geom"] = "SEARCH_EXHAUSTED"
    assert compute_verdict(exhausted)["verdict"] == "B1-HOLD"

    with pytest.raises(ValueError):
        compute_verdict({"G0_lean_mukai_fi": "PASS"})
    with pytest.raises(ValueError):
        bad = dict(all_pass)
        bad["G0_lean_mukai_fi"] = "INVALID"
        compute_verdict(bad)


def test_lean_formalization_and_mutations():
    st = verify_lean(write_status=False)
    assert st["compiled"] is True
    assert st["warnings"] == 0
    assert st["sorry"] == 0
    assert st["native_decide"] == 0
    assert st["theorems_count"] >= 10
    assert st["mutations_rejected"] == st["mutations_tested"] >= 4
    assert set(st["axioms"]) <= {"propext", "Classical.choice", "Quot.sound"}


def test_decisions_tsv_no_duplicates_and_no_banned_token():
    with (HERE / "decisions.tsv").open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) >= 6
    ids = [r["id"] for r in rows]
    assert len(ids) == len(set(ids)), "duplicate decision ids"

    for path in HERE.rglob("*"):
        if path.is_file() and path.suffix in {".py", ".json", ".tsv", ".md", ".lean"}:
            text = path.read_text(encoding="utf-8")
            assert BANNED_TOKEN not in text.lower(), f"banned token found in {path.name}"
            for idx, b in enumerate(text.encode("utf-8")):
                assert not (b < 0x20 and b not in (0x09, 0x0A, 0x0D)) and b != 0x7F, (
                    f"control byte {b:#x} at offset {idx} in {path.name}"
                )
