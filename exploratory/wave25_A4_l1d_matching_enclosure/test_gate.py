"""Frozen design-gate, reachability, hygiene, and mutation tests for Wave 25 A4."""
from __future__ import annotations

import copy
from fractions import Fraction
import json
from pathlib import Path

import pytest

import verdict as v

ROOT = Path(__file__).resolve().parent
BANNED = chr(111) + chr(114) + chr(120)


def _load_gate() -> dict:
    raw = (ROOT / "design_gate.json").read_text(encoding="utf-8")
    return json.loads(raw, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(f"Non-RFC8259: {c}")))


def test_gate_rfc8259_and_required_fields():
    gate = _load_gate()
    assert gate["schema_version"] == "wave25-a4-l1d-gate-v1"
    assert gate["compute_policy"]["remote_usd_cap"] == 0
    assert gate["frozen_window"]["contacts"] == ["g0", "g2", "g3", "g4"]
    assert gate["frozen_window"]["mass_powers"] == [6, 10, 12, 14]
    ln_lo = Fraction(gate["frozen_window"]["lnE_window"][0])
    ln_hi = Fraction(gate["frozen_window"]["lnE_window"][1])
    assert ln_lo == Fraction(-10)
    assert ln_hi == Fraction(-42587, 10000)


def test_all_verdicts_reachable():
    gate = _load_gate()
    witnesses = gate["verdict_rules"]["reachability_witnesses"]
    seen = set()
    for expected, grades in witnesses.items():
        res = v.reduce_verdict(grades)
        assert res["overall_verdict"] == expected
        assert res["link1_full_pass_granted"] is False
        seen.add(expected)
    assert seen == set(v.OVERALL_VERDICTS)


def test_grade_flip_mutations():
    base = {"M1": "CERTIFIED", "M2": "CERTIFIED", "M3": "CERTIFIED", "M4": "CERTIFIED"}
    assert v.reduce_verdict(base)["overall_verdict"] == "L1D-CERTIFIED-T6-SLICE"
    for item in v.REQUIRED_ITEMS:
        m_cond = copy.deepcopy(base)
        m_cond[item] = "CONDITIONAL"
        assert v.reduce_verdict(m_cond)["overall_verdict"] == "L1D-CONDITIONAL-PARTIAL"
        m_open = copy.deepcopy(base)
        m_open[item] = "OPEN"
        assert v.reduce_verdict(m_open)["overall_verdict"] == "L1D-OPEN-GAP"
        m_fail = copy.deepcopy(base)
        m_fail[item] = "FAIL"
        assert v.reduce_verdict(m_fail)["overall_verdict"] == "L1D-FAIL-OBSTRUCTED"


def test_per_item_grade_functions_reachable_and_sensitive():
    assert v.grade_m1_cusp(True, True, True, True, True, True) == "CERTIFIED"
    assert v.grade_m1_cusp(True, False, True, True, True, True) == "FAIL"
    assert v.grade_m1_cusp(True, True, True, False, True, True) == "OPEN"

    assert v.grade_m2_modular(True, True, True, True, True) == "CERTIFIED"
    assert v.grade_m2_modular(True, True, True, False, True) == "CONDITIONAL"
    assert v.grade_m2_modular(True, True, True, True, False) == "FAIL"

    assert v.grade_m3_c5(True, "PASS", True, True, True) == "CERTIFIED"
    assert v.grade_m3_c5(True, "UNDECIDED", True, True, True) == "OPEN"
    assert v.grade_m3_c5(True, "PASS", False, True, True) == "FAIL"

    assert v.grade_m4_lean(True, True, True, 3) == "CERTIFIED"
    assert v.grade_m4_lean(True, True, True, 2) == "OPEN"
    assert v.grade_m4_lean(True, False, True, 4) == "FAIL"


def test_invalid_grade_rejected():
    with pytest.raises(ValueError):
        v.reduce_verdict({"M1": "PASS", "M2": "CERTIFIED", "M3": "CERTIFIED", "M4": "CERTIFIED"})
    with pytest.raises(ValueError):
        v.reduce_verdict({"M1": "CERTIFIED"})


def test_decisions_tsv_no_duplicates():
    lines = [ln for ln in (ROOT / "decisions.tsv").read_text(encoding="utf-8").splitlines() if ln.strip()]
    assert len(lines) >= 2
    ids = [ln.split("\t")[0] for ln in lines[1:]]
    assert len(ids) == len(set(ids))


def test_hygiene_no_banned_token_or_control_bytes():
    for path in sorted(ROOT.rglob("*")):
        if not path.is_file() or "__pycache__" in path.parts or path.suffix.lower() in (".png", ".pdf"):
            continue
        raw = path.read_bytes()
        for b in raw:
            assert b not in range(0x00, 0x20) or b in (0x09, 0x0A, 0x0D), f"Control byte {b:#x} in {path}"
            assert b != 0x7F, f"DEL byte in {path}"
        text = raw.decode("utf-8").lower()
        assert BANNED not in text, f"Banned token in {path}"
