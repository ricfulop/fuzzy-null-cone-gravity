"""Pre-sweep design-gate, hygiene, reachability, and mutation tests for Lane B2 (v2)."""

from __future__ import annotations

import json
import math
from pathlib import Path

import pytest

from verdict import (
    REQUIRED_CONTROL_KEYS,
    REQUIRED_PFV_ROW_CHECKS,
    REQUIRED_QUIVER_ROW_CHECKS,
    overall_verdict,
    pfv_row_grade,
    quiver_row_grade,
)

ROOT = Path(__file__).resolve().parent
BANNED = chr(111) + chr(114) + chr(120)


def _all_pass_controls() -> dict[str, str]:
    return {k: "PASS" for k in REQUIRED_CONTROL_KEYS}


def _all_pass_pfv_checks() -> dict[str, bool]:
    return {k: True for k in REQUIRED_PFV_ROW_CHECKS}


def _all_pass_quiver_checks() -> dict[str, bool]:
    return {k: True for k in REQUIRED_QUIVER_ROW_CHECKS}


def _check_no_nan(obj: object) -> None:
    if isinstance(obj, float):
        assert math.isfinite(obj), f"Non-finite float in JSON: {obj}"
    elif isinstance(obj, dict):
        for k, v in obj.items():
            _check_no_nan(k)
            _check_no_nan(v)
    elif isinstance(obj, list):
        for item in obj:
            _check_no_nan(item)


def test_design_gate_rfc8259_and_required_sections() -> None:
    raw = (ROOT / "design_gate.json").read_text(encoding="utf-8")
    gate = json.loads(raw)
    _check_no_nan(gate)
    json.dumps(gate, allow_nan=False)

    assert gate["schema_version"] == "wave25_B2_ks_pfv_chirality_v2"
    assert gate["lane"] == "B2"
    assert gate["baseline_commit"].startswith("70cee3f")
    assert gate["compute_budget"]["remote_spend_usd"] == 0
    assert gate["compute_budget"]["max_threads_per_job"] <= 2
    assert gate["compute_budget"]["load_1min_ceiling"] <= 24
    assert gate["lean_plan"]["pure_init_only"] is True
    assert gate["lean_plan"]["no_sorry"] is True
    assert gate["lean_plan"]["no_native_decide"] is True

    # Verify tightened schema fields requested by Codex review
    req_fields = set(gate["b1_b2_handoff_schema"]["required_fields"])
    for fld in (
        "L_convention",
        "o3_count",
        "sum_chi_o7",
        "h21_minus",
        "h21_plus",
        "h3_minus_basis_provenance",
        "orientifold_flux_lattice_status",
    ):
        assert fld in req_fields

    assert set(gate["stage1_pfv_engine"]["exact_acceptance_conditions"]) == set(
        REQUIRED_PFV_ROW_CHECKS
    )
    assert set(gate["stage2_chirality_anomaly_filter"]["required_quiver_checks"]) == set(
        REQUIRED_QUIVER_ROW_CHECKS
    )


def test_zero_banned_token_and_zero_control_bytes() -> None:
    for path in sorted(ROOT.rglob("*")):
        if not path.is_file():
            continue
        if path.suffix in (".png", ".pdf", ".pyc", ".o", ".out"):
            continue
        if "downloads" in path.parts:
            continue
        raw_bytes = path.read_bytes()
        for idx, b in enumerate(raw_bytes):
            if (b < 0x20 and b not in (0x09, 0x0A, 0x0D)) or b == 0x7F:
                pytest.fail(f"Control byte 0x{b:02x} at offset {idx} in {path.name}")
        text = raw_bytes.decode("utf-8")
        assert BANNED not in text.lower(), f"Banned token found in {path.name}"


def test_decisions_tsv_no_duplicates() -> None:
    lines = [
        ln.strip()
        for ln in (ROOT / "decisions.tsv").read_text(encoding="utf-8").splitlines()
        if ln.strip()
    ]
    assert len(lines) >= 2
    ids = [ln.split("\t")[0] for ln in lines[1:]]
    assert len(ids) == len(set(ids)), "Duplicate decision IDs in decisions.tsv"


def test_every_verdict_class_is_reachable() -> None:
    """Erratum 33: prove every overall verdict class is emitted by frozen verdict.py."""
    gate = json.loads((ROOT / "design_gate.json").read_text(encoding="utf-8"))
    declared = set(gate["verdict_rules"]["overall_verdicts"])
    reached: set[str] = set()

    v1 = overall_verdict(
        _all_pass_controls(),
        [{"id": "syn1", "scan_status": "COMPLETE", "certified_pfv_count": 1}],
        [{"id": "q1", "checks": _all_pass_quiver_checks()}],
        expected_cohort_count=1,
    )
    assert v1["overall_verdict"] == "B2-PFV-CHIRAL-CANDIDATE"
    reached.add(v1["overall_verdict"])

    v2 = overall_verdict(
        _all_pass_controls(),
        [{"id": "syn1", "scan_status": "COMPLETE", "certified_pfv_count": 2}],
        [{"id": "q1", "checks": {**_all_pass_quiver_checks(), "tadpole_margin_nonnegative": "OPEN"}}],
        expected_cohort_count=1,
    )
    assert v2["overall_verdict"] == "B2-PFV-ONLY"
    reached.add(v2["overall_verdict"])

    v3 = overall_verdict(
        _all_pass_controls(),
        [{"id": "syn1", "scan_status": "COMPLETE", "certified_pfv_count": 1}],
        [{"id": "q1", "checks": {**_all_pass_quiver_checks(), "massless_hypercharge_compatible": False}}],
        expected_cohort_count=1,
    )
    assert v3["overall_verdict"] == "B2-CHIRAL-OBSTRUCTED"
    reached.add(v3["overall_verdict"])

    v4 = overall_verdict(
        _all_pass_controls(),
        [
            {"id": "syn1", "scan_status": "COMPLETE", "certified_pfv_count": 0},
            {"id": "syn2", "scan_status": "COMPLETE", "certified_pfv_count": 0},
        ],
        [],
        expected_cohort_count=2,
    )
    assert v4["overall_verdict"] == "B2-SEARCH-EXHAUSTED"
    reached.add(v4["overall_verdict"])

    bad_ctrl = _all_pass_controls()
    bad_ctrl["dkmmr_positive_control"] = "FAIL"
    v5 = overall_verdict(
        bad_ctrl,
        [{"id": "syn1", "scan_status": "COMPLETE", "certified_pfv_count": 5}],
        [{"id": "q1", "checks": _all_pass_quiver_checks()}],
        expected_cohort_count=1,
    )
    assert v5["overall_verdict"] == "B2-CONTROL-FAIL"
    reached.add(v5["overall_verdict"])

    v6 = overall_verdict(_all_pass_controls(), [], [], expected_cohort_count=1)
    assert v6["overall_verdict"] == "B2-INCOMPLETE"
    reached.add(v6["overall_verdict"])

    assert reached == declared


def test_cohort_completion_and_skipped_filter_guards() -> None:
    """SEARCH-EXHAUSTED requires full cohort; SKIPPED_FILTER cannot carry PFVs."""
    # Partial cohort with 0 hits must be INCOMPLETE, not SEARCH-EXHAUSTED
    partial = overall_verdict(
        _all_pass_controls(),
        [{"id": "syn1", "scan_status": "COMPLETE", "certified_pfv_count": 0}],
        [],
        expected_cohort_count=3,
    )
    assert partial["stage1_verdict"] == "B2-INCOMPLETE"
    assert partial["overall_verdict"] == "B2-INCOMPLETE"

    # SKIPPED_FILTER row carrying nonzero PFVs must fail into INCOMPLETE
    bad_skip = overall_verdict(
        _all_pass_controls(),
        [
            {"id": "syn1", "scan_status": "COMPLETE", "certified_pfv_count": 0},
            {"id": "syn2", "scan_status": "SKIPPED_FILTER", "certified_pfv_count": 2},
        ],
        [],
        expected_cohort_count=1,
    )
    assert bad_skip["stage1_verdict"] == "B2-INCOMPLETE"
    assert bad_skip["overall_verdict"] == "B2-INCOMPLETE"


def test_single_item_grade_flip_mutations_change_verdicts() -> None:
    """Erratum 51: mutating any single required check MUST flip its grade/verdict."""
    for key in REQUIRED_CONTROL_KEYS:
        mutated = _all_pass_controls()
        mutated[key] = "FAIL"
        out = overall_verdict(
            mutated,
            [{"id": "syn1", "scan_status": "COMPLETE", "certified_pfv_count": 1}],
            [{"id": "q1", "checks": _all_pass_quiver_checks()}],
            expected_cohort_count=1,
        )
        assert out["overall_verdict"] == "B2-CONTROL-FAIL", f"Control flip missed: {key}"

    assert pfv_row_grade(_all_pass_pfv_checks()) == "PASS"
    for key in REQUIRED_PFV_ROW_CHECKS:
        mutated_pfv = _all_pass_pfv_checks()
        mutated_pfv[key] = False
        assert pfv_row_grade(mutated_pfv) == "FAIL", f"PFV check flip missed: {key}"

    assert quiver_row_grade(_all_pass_quiver_checks()) == "PASS"
    for key in REQUIRED_QUIVER_ROW_CHECKS:
        mutated_q = _all_pass_quiver_checks()
        mutated_q[key] = False
        out = overall_verdict(
            _all_pass_controls(),
            [{"id": "syn1", "scan_status": "COMPLETE", "certified_pfv_count": 1}],
            [{"id": "q1", "checks": mutated_q}],
            expected_cohort_count=1,
        )
        assert out["overall_verdict"] == "B2-CHIRAL-OBSTRUCTED", f"Quiver flip missed: {key}"
