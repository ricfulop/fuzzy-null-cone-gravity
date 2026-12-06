"""Frozen Task 0 gate unit tests for Wave 25 Lane B7-FlavorD7-C2C4."""

from __future__ import annotations

import json
import re
from pathlib import Path

import pytest

from verdict import ALLOWED_GRADES, REQUIRED_PROBES, VERDICT_CLASSES, compute_verdict

LANE_DIR = Path(__file__).resolve().parent
GATE_PATH = LANE_DIR / "design_gate.json"


def _load_strict_json(path: Path) -> dict:
    def _reject_dups(pairs: list[tuple[str, object]]) -> dict:
        out: dict = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"Duplicate JSON key: {k}")
            out[k] = v
        return out

    def _reject_const(token: str) -> None:
        raise ValueError(f"Non-RFC8259 JSON constant: {token}")

    return json.loads(
        path.read_text(encoding="utf-8"),
        object_pairs_hook=_reject_dups,
        parse_constant=_reject_const,
    )


def test_design_gate_schema_and_pins() -> None:
    gate = _load_strict_json(GATE_PATH)
    assert gate["lane"] == "B7-FlavorD7-C2C4"
    assert gate["base_commit"] == "70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca"
    assert gate["compute_budget"]["remote_spend_usd"] == 0.0
    assert gate["compute_budget"]["tracked_runs_allowed"] == 0
    assert set(gate["quarantined_commits_forbidden_ancestors"]) == {
        "c3c4dca",
        "a0a5f68",
        "417c8be",
    }
    assert tuple(gate["verdict_classes"]) == VERDICT_CLASSES
    assert set(gate["allowed_probe_grades"]) == set(ALLOWED_GRADES)
    assert tuple(gate["probes"].keys()) == REQUIRED_PROBES
    assert gate["link3_full_pass_claimed"] is False
    assert gate["link4_gate5_claimed"] is False

    blobs = gate["pinned_upstream_blobs"]
    assert len(blobs) == 7
    hex64 = re.compile(r"^[0-9a-f]{64}$")
    hex40 = re.compile(r"^[0-9a-f]{40}$")
    for name, info in blobs.items():
        assert hex40.match(info["commit"]), f"Bad commit hash for {name}"
        assert hex64.match(info["sha256"]), f"Bad sha256 for {name}"
        assert isinstance(info["bytes"], int) and info["bytes"] > 0


def test_all_four_verdict_classes_reachable_by_single_flips() -> None:
    # 1. FLAVOR_D7_C2C4_CANDIDATE_CERTIFIED
    grades_pass = {p: "VERIFIED_PASS" for p in REQUIRED_PROBES}
    flags_pass = {
        "pins_and_quarantine_ok": True,
        "case_i_survivor_found": False,
        "local_flavor_d7_viable": True,
        "geometric_d7_escape_open": False,
        "rpv_and_tadpole_certified": True,
    }
    r1 = compute_verdict(grades_pass, flags_pass)
    assert r1["verdict"] == "FLAVOR_D7_C2C4_CANDIDATE_CERTIFIED"

    # 2. Single-flag flip -> CONDITIONAL_CASE_I_OR_FLAVOR_D7_OPEN
    flags_cond = dict(flags_pass, rpv_and_tadpole_certified=False)
    r2 = compute_verdict(grades_pass, flags_cond)
    assert r2["verdict"] == "CONDITIONAL_CASE_I_OR_FLAVOR_D7_OPEN"

    # Also reachable via PASS_CONDITIONAL on P4 with local obstructions
    grades_cond_p4 = {
        "P1": "OBSTRUCTED_SCOPED",
        "P2": "OBSTRUCTED_SCOPED",
        "P3": "OBSTRUCTED_SCOPED",
        "P4": "PASS_CONDITIONAL",
        "P5": "VERIFIED_PASS",
        "P6": "VERIFIED_PASS",
    }
    flags_obs = {
        "pins_and_quarantine_ok": True,
        "case_i_survivor_found": False,
        "local_flavor_d7_viable": False,
        "geometric_d7_escape_open": False,
        "rpv_and_tadpole_certified": False,
    }
    r2b = compute_verdict(grades_cond_p4, flags_obs)
    assert r2b["verdict"] == "CONDITIONAL_CASE_I_OR_FLAVOR_D7_OPEN"

    # 3. Single-grade flip (P4 PASS_CONDITIONAL -> OBSTRUCTED_SCOPED) -> OBSTRUCTED_SCOPED_DET1_CHIRAL_C2C4
    grades_obs = dict(grades_cond_p4, P4="OBSTRUCTED_SCOPED")
    r3 = compute_verdict(grades_obs, flags_obs)
    assert r3["verdict"] == "OBSTRUCTED_SCOPED_DET1_CHIRAL_C2C4"

    # 4. Single-grade flip (P5 VERIFIED_PASS -> OPEN) -> INCOMPLETE
    grades_inc = dict(grades_obs, P5="OPEN")
    r4 = compute_verdict(grades_inc, flags_obs)
    assert r4["verdict"] == "INCOMPLETE"

    # 4b. Single-flag flip (pins_and_quarantine_ok -> False) -> INCOMPLETE
    flags_bad = dict(flags_pass, pins_and_quarantine_ok=False)
    r4b = compute_verdict(grades_pass, flags_bad)
    assert r4b["verdict"] == "INCOMPLETE"


def test_strict_type_and_grade_rejection() -> None:
    grades_pass = {p: "VERIFIED_PASS" for p in REQUIRED_PROBES}
    flags_pass = {
        "pins_and_quarantine_ok": True,
        "case_i_survivor_found": False,
        "local_flavor_d7_viable": True,
        "geometric_d7_escape_open": False,
        "rpv_and_tadpole_certified": True,
    }
    with pytest.raises(TypeError):
        compute_verdict(grades_pass, dict(flags_pass, pins_and_quarantine_ok="true"))
    with pytest.raises(TypeError):
        compute_verdict(grades_pass, dict(flags_pass, case_i_survivor_found=1))
    with pytest.raises(ValueError):
        compute_verdict(dict(grades_pass, P1="PASS"), flags_pass)
    with pytest.raises(ValueError):
        bad_grades = dict(grades_pass)
        bad_grades.pop("P6")
        compute_verdict(bad_grades, flags_pass)


def test_no_banned_tokens_or_control_bytes_in_gate_files() -> None:
    banned = (chr(111) + chr(114) + chr(120)).encode("ascii")
    for fn in ("design_gate.json", "verdict.py", "test_gate.py", "decisions.tsv"):
        raw = (LANE_DIR / fn).read_bytes()
        assert banned not in raw.lower(), f"Banned token in {fn}"
        for b in raw:
            assert b in (9, 10, 13) or b >= 32, f"Control byte {b} in {fn}"


def test_verdict_never_claims_full_link3_or_gate5() -> None:
    grades_pass = {p: "VERIFIED_PASS" for p in REQUIRED_PROBES}
    flags_pass = {
        "pins_and_quarantine_ok": True,
        "case_i_survivor_found": True,
        "local_flavor_d7_viable": True,
        "geometric_d7_escape_open": True,
        "rpv_and_tadpole_certified": True,
    }
    out = compute_verdict(grades_pass, flags_pass)
    assert out["link3_full_pass_claimed"] is False
    assert out["link4_gate5_claimed"] is False
