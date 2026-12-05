"""Pre-sweep design-gate, hygiene, reachability, and mutation tests for Lane B2."""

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
    # Re-serialize strictly to guarantee RFC-8259 compliance
    json.dumps(gate, allow_nan=False)

    assert gate["lane"] == "B2"
    assert gate["baseline_commit"].startswith("70cee3f")
    assert gate["compute_budget"]["remote_spend_usd"] == 0
    assert gate["compute_budget"]["max_threads_per_job"] <= 2
    assert gate["compute_budget"]["load_1min_ceiling"] <= 24
    assert gate["lean_plan"]["pure_init_only"] is True
    assert gate["lean_plan"]["no_sorry"] is True
    assert gate["lean_plan"]["no_native_decide"] is True


def test_zero_banned_token_and_zero_control_bytes() -> None:
    for path in sorted(ROOT.rglob("*")):
        if not path.is_file():
            continue
        if path.suffix in (".png", ".pdf", ".pyc", ".o", ".out"):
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

    # 1. B2-PFV-CHIRAL-CANDIDATE
    v1 = overall_verdict(
        _all_pass_controls(),
        [{"id": "syn1", "scan_status": "COMPLETE", "certified_pfv_count": 1}],
        [{"id": "q1", "checks": _all_pass_quiver_checks()}],
    )
    assert v1["overall_verdict"] == "B2-PFV-CHIRAL-CANDIDATE"
    reached.add(v1["overall_verdict"])

    # 2. B2-PFV-ONLY
    v2 = overall_verdict(
        _all_pass_controls(),
        [{"id": "syn1", "scan_status": "COMPLETE", "certified_pfv_count": 2}],
        [{"id": "q1", "checks": {**_all_pass_quiver_checks(), "tadpole_margin_nonnegative": "OPEN"}}],
    )
    assert v2["overall_verdict"] == "B2-PFV-ONLY"
    reached.add(v2["overall_verdict"])

    # 3. B2-CHIRAL-OBSTRUCTED
    v3 = overall_verdict(
        _all_pass_controls(),
        [{"id": "syn1", "scan_status": "COMPLETE", "certified_pfv_count": 1}],
        [{"id": "q1", "checks": {**_all_pass_quiver_checks(), "mukai_fi_admissible": False}}],
    )
    assert v3["overall_verdict"] == "B2-CHIRAL-OBSTRUCTED"
    reached.add(v3["overall_verdict"])

    # 4. B2-SEARCH-EXHAUSTED
    v4 = overall_verdict(
        _all_pass_controls(),
        [{"id": "syn1", "scan_status": "COMPLETE", "certified_pfv_count": 0}],
        [],
    )
    assert v4["overall_verdict"] == "B2-SEARCH-EXHAUSTED"
    reached.add(v4["overall_verdict"])

    # 5. B2-CONTROL-FAIL
    bad_ctrl = _all_pass_controls()
    bad_ctrl["dkmmr_positive_control"] = "FAIL"
    v5 = overall_verdict(
        bad_ctrl,
        [{"id": "syn1", "scan_status": "COMPLETE", "certified_pfv_count": 5}],
        [{"id": "q1", "checks": _all_pass_quiver_checks()}],
    )
    assert v5["overall_verdict"] == "B2-CONTROL-FAIL"
    reached.add(v5["overall_verdict"])

    # 6. B2-INCOMPLETE
    v6 = overall_verdict(_all_pass_controls(), [], [])
    assert v6["overall_verdict"] == "B2-INCOMPLETE"
    reached.add(v6["overall_verdict"])

    assert reached == declared


def test_single_item_grade_flip_mutations_change_verdicts() -> None:
    """Erratum 51: mutating any single required check MUST flip its grade/verdict."""
    # Control mutations
    for key in REQUIRED_CONTROL_KEYS:
        mutated = _all_pass_controls()
        mutated[key] = "FAIL"
        out = overall_verdict(
            mutated,
            [{"id": "syn1", "scan_status": "COMPLETE", "certified_pfv_count": 1}],
            [{"id": "q1", "checks": _all_pass_quiver_checks()}],
        )
        assert out["overall_verdict"] == "B2-CONTROL-FAIL", f"Control flip missed: {key}"

    # PFV row check mutations
    assert pfv_row_grade(_all_pass_pfv_checks()) == "PASS"
    for key in REQUIRED_PFV_ROW_CHECKS:
        mutated_pfv = _all_pass_pfv_checks()
        mutated_pfv[key] = False
        assert pfv_row_grade(mutated_pfv) == "FAIL", f"PFV check flip missed: {key}"

    # Quiver row check mutations
    assert quiver_row_grade(_all_pass_quiver_checks()) == "PASS"
    for key in REQUIRED_QUIVER_ROW_CHECKS:
        mutated_q = _all_pass_quiver_checks()
        mutated_q[key] = False
        out = overall_verdict(
            _all_pass_controls(),
            [{"id": "syn1", "scan_status": "COMPLETE", "certified_pfv_count": 1}],
            [{"id": "q1", "checks": mutated_q}],
        )
        assert out["overall_verdict"] == "B2-CHIRAL-OBSTRUCTED", f"Quiver flip missed: {key}"
