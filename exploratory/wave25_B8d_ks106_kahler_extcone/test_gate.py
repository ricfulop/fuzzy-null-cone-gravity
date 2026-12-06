"""Task-0 frozen design gate and 5-class verdict tests for Wave 25 Lane B8d-KS106-Kahler-ExtCone."""

from __future__ import annotations

import json
import math
from pathlib import Path

import pytest

from verdict import ALLOWED_GRADES, REQUIRED_PROBES, VERDICT_CLASSES, compute_verdict

LANE_DIR = Path(__file__).resolve().parent
BANNED_TOKEN = chr(111) + chr(114) + chr(120)


def _strict_loads(text: str) -> object:
    def _reject_dup(pairs: list[tuple[str, object]]) -> dict[str, object]:
        out: dict[str, object] = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"Duplicate JSON key: {k}")
            out[k] = v
        return out

    def _reject_const(tok: str) -> float:
        raise ValueError(f"Non-finite JSON constant: {tok}")

    def _strict_float(tok: str) -> float:
        val = float(tok)
        if not math.isfinite(val):
            raise ValueError(f"Overflow/non-finite float literal: {tok}")
        if val == 0.0 and any(ch in "123456789" for ch in tok.lower().split("e")[0]):
            raise ValueError(f"Underflow-to-zero float literal: {tok}")
        return val

    return json.loads(
        text,
        object_pairs_hook=_reject_dup,
        parse_constant=_reject_const,
        parse_float=_strict_float,
    )


def test_design_gate_schema_and_hygiene() -> None:
    raw = (LANE_DIR / "design_gate.json").read_text(encoding="utf-8")
    assert BANNED_TOKEN not in raw.lower()
    assert not any(ord(c) < 32 and c not in "\n\r\t" for c in raw)
    gate = _strict_loads(raw)
    assert isinstance(gate, dict)
    assert gate["lane"] == "B8d-KS106-Kahler-ExtCone"
    assert gate["base_commit"] == "37e2de51df4232ac5de1b33b1e43e86c6a74e3d4"
    assert gate["anchor_commit"] == "70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca"
    assert gate["compute_budget"]["remote_spend_usd"] == 0.0
    assert gate["compute_budget"]["tracked_runs_allowed"] == 0
    assert gate["quarantined_commits_forbidden_ancestors"] == ["c3c4dca", "a0a5f68", "417c8be"]
    assert len(gate["pinned_upstream_blobs"]) == 9
    assert len(gate["target_chambers_and_fans"]) == 2
    assert len(gate["all_high_L_marks_for_m2a_audit"]) == 10
    assert tuple(gate["probes"].keys()) == REQUIRED_PROBES
    assert tuple(gate["verdict_classes"]) == VERDICT_CLASSES
    assert set(gate["allowed_probe_grades"]) == ALLOWED_GRADES
    assert gate["link3_full_pass_claimed"] is False
    assert gate["link4_gate5_claimed"] is False


def test_all_five_verdict_classes_reachable_by_single_flips() -> None:
    all_pass = {p: "VERIFIED_PASS" for p in REQUIRED_PROBES}

    # 1. EXTCONE_STRETCHED_ALIGNED_CHAMBER_CERTIFIED
    v1 = compute_verdict(
        all_pass,
        {
            "pins_and_quarantine_ok": True,
            "aligned_interior_chamber_found": True,
            "stretched_curve_control_met": True,
            "extcone_exhaustively_obstructed": False,
        },
    )
    assert v1["verdict"] == "EXTCONE_STRETCHED_ALIGNED_CHAMBER_CERTIFIED"
    assert v1["link3_full_pass_claimed"] is False
    assert v1["link4_gate5_claimed"] is False

    # 2. EXTCONE_ALIGNED_UNSTRETCHED_ONLY (single flip: stretched_curve_control_met -> False)
    v2 = compute_verdict(
        all_pass,
        {
            "pins_and_quarantine_ok": True,
            "aligned_interior_chamber_found": True,
            "stretched_curve_control_met": False,
            "extcone_exhaustively_obstructed": False,
        },
    )
    assert v2["verdict"] == "EXTCONE_ALIGNED_UNSTRETCHED_ONLY"

    # 3. SINGLE_FRST_OBSTRUCTED_EXTCONE_PARTIAL_OR_OPEN (single flip: aligned_interior_chamber_found -> False)
    v3 = compute_verdict(
        all_pass,
        {
            "pins_and_quarantine_ok": True,
            "aligned_interior_chamber_found": False,
            "stretched_curve_control_met": False,
            "extcone_exhaustively_obstructed": False,
        },
    )
    assert v3["verdict"] == "SINGLE_FRST_OBSTRUCTED_EXTCONE_PARTIAL_OR_OPEN"

    # 4. OBSTRUCTED_SCOPED_EQUAL_PFAFFIAN_ALIGNMENT
    obs_grades = dict(all_pass)
    obs_grades["M2"] = "OBSTRUCTED_SCOPED"
    obs_grades["M3"] = "OBSTRUCTED_SCOPED"
    v4 = compute_verdict(
        obs_grades,
        {
            "pins_and_quarantine_ok": True,
            "aligned_interior_chamber_found": False,
            "stretched_curve_control_met": False,
            "extcone_exhaustively_obstructed": True,
        },
    )
    assert v4["verdict"] == "OBSTRUCTED_SCOPED_EQUAL_PFAFFIAN_ALIGNMENT"

    # 5. INCOMPLETE (single flip: pins_and_quarantine_ok -> False, OR any probe OPEN/FAIL)
    v5a = compute_verdict(
        all_pass,
        {
            "pins_and_quarantine_ok": False,
            "aligned_interior_chamber_found": True,
            "stretched_curve_control_met": True,
            "extcone_exhaustively_obstructed": False,
        },
    )
    assert v5a["verdict"] == "INCOMPLETE"

    for p in REQUIRED_PROBES:
        g = dict(all_pass)
        g[p] = "OPEN"
        v5b = compute_verdict(
            g,
            {
                "pins_and_quarantine_ok": True,
                "aligned_interior_chamber_found": True,
                "stretched_curve_control_met": True,
                "extcone_exhaustively_obstructed": False,
            },
        )
        assert v5b["verdict"] == "INCOMPLETE"


def test_verdict_guards_reject_invalid_types_and_inconsistent_flags() -> None:
    all_pass = {p: "VERIFIED_PASS" for p in REQUIRED_PROBES}

    with pytest.raises(ValueError):
        compute_verdict(
            all_pass,
            {
                "pins_and_quarantine_ok": True,
                "aligned_interior_chamber_found": False,
                "stretched_curve_control_met": True,
                "extcone_exhaustively_obstructed": False,
            },
        )

    with pytest.raises(ValueError):
        compute_verdict(
            all_pass,
            {
                "pins_and_quarantine_ok": True,
                "aligned_interior_chamber_found": True,
                "stretched_curve_control_met": False,
                "extcone_exhaustively_obstructed": True,
            },
        )

    with pytest.raises(TypeError):
        compute_verdict(
            all_pass,
            {
                "pins_and_quarantine_ok": 1,
                "aligned_interior_chamber_found": False,
                "stretched_curve_control_met": False,
                "extcone_exhaustively_obstructed": False,
            },
        )

    bad_grades = dict(all_pass)
    bad_grades["M1"] = "BOGUS"
    with pytest.raises(ValueError):
        compute_verdict(
            bad_grades,
            {
                "pins_and_quarantine_ok": True,
                "aligned_interior_chamber_found": False,
                "stretched_curve_control_met": False,
                "extcone_exhaustively_obstructed": False,
            },
        )
