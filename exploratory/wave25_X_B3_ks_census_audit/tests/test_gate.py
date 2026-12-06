"""Task 0 pre-registered audit gate, reachability, and hygiene tests for X-B3."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

import sys

AUDIT_DIR = Path(__file__).resolve().parents[1]
if str(AUDIT_DIR) not in sys.path:
    sys.path.insert(0, str(AUDIT_DIR))

from verdict import REQUIRED_PROBES, VALID_OVERALL_VERDICTS, compute_verdict  # noqa: E402


def _strict_load(path: Path) -> dict:
    def _reject_const(val: str) -> None:
        raise ValueError(f"Non-RFC-8259 constant: {val}")

    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject_const)


def test_design_gate_frozen_and_strict_json() -> None:
    gate = _strict_load(AUDIT_DIR / "design_gate.json")
    assert gate["status"] == "FROZEN_BEFORE_AUDIT"
    assert gate["audit_id"] == "X-B3"
    assert gate["target"]["result_commit"] == "a0af55f4fcb0b486a5a286440dd011e7c0f07b66"
    assert set(gate["probes"].keys()) == set(REQUIRED_PROBES)
    assert len(gate["target"]["pinned_sha256"]) == 12


def test_verdict_all_overall_classes_reachable_and_single_flip() -> None:
    base = {p: "VERIFIED_PASS" for p in REQUIRED_PROBES}
    assert compute_verdict(base)["overall_verdict"] == "CONFIRMED"

    seen = {"CONFIRMED"}
    for p in REQUIRED_PROBES:
        m_amend = dict(base, **{p: "AMENDED"})
        v_amend = compute_verdict(m_amend)["overall_verdict"]
        assert v_amend == "CONFIRMED-WITH-AMENDMENTS"
        seen.add(v_amend)

        m_open = dict(base, **{p: "OPEN"})
        v_open = compute_verdict(m_open)["overall_verdict"]
        assert v_open == "INCOMPLETE"
        seen.add(v_open)

        m_fail = dict(base, **{p: "FAIL"})
        v_fail = compute_verdict(m_fail)["overall_verdict"]
        assert v_fail == "REFUTED"
        seen.add(v_fail)

    assert seen == set(VALID_OVERALL_VERDICTS)


def test_verdict_precedence_and_invalid_inputs() -> None:
    mixed_fail_open = {
        "P1_provenance_freeze_and_replay": "AMENDED",
        "P2_independent_census_and_mirror_symmetry": "OPEN",
        "P3_independent_b2_replay_and_lefschetz_reconciliation": "FAIL",
        "P4_f0_open_limit_and_lean_formalization": "VERIFIED_PASS",
        "P5_figures_tamper_and_mirror": "VERIFIED_PASS",
    }
    assert compute_verdict(mixed_fail_open)["overall_verdict"] == "REFUTED"

    mixed_open_amend = dict(
        mixed_fail_open,
        P3_independent_b2_replay_and_lefschetz_reconciliation="VERIFIED_PASS",
    )
    assert compute_verdict(mixed_open_amend)["overall_verdict"] == "INCOMPLETE"

    with pytest.raises(ValueError):
        compute_verdict({p: "PASS" for p in REQUIRED_PROBES})

    with pytest.raises(ValueError):
        compute_verdict({"P1_provenance_freeze_and_replay": "VERIFIED_PASS"})


def test_decisions_tsv_well_formed() -> None:
    lines = (AUDIT_DIR / "decisions.tsv").read_text(encoding="utf-8").splitlines()
    header = lines[0].split("\t")
    assert header == ["id", "stage", "decision", "rationale", "target_refs"]
    ids = []
    for row in lines[1:]:
        if not row.strip():
            continue
        cols = row.split("\t")
        assert len(cols) == 5
        ids.append(cols[0])
    assert len(ids) == len(set(ids))


def test_zero_banned_tokens_or_control_bytes() -> None:
    banned = chr(111) + chr(114) + chr(120)
    for path in sorted(AUDIT_DIR.rglob("*")):
        if not path.is_file():
            continue
        assert banned not in path.name.lower(), f"Banned token in filename {path}"
        if path.suffix.lower() in (".png", ".pdf", ".gz"):
            continue
        raw = path.read_bytes()
        text = raw.decode("utf-8")
        assert banned not in text.lower(), f"Banned token in {path}"
        for idx, ch in enumerate(text):
            code = ord(ch)
            if code < 32 and ch not in ("\n", "\r", "\t"):
                raise AssertionError(f"Control byte 0x{code:02x} at {path}:{idx}")
