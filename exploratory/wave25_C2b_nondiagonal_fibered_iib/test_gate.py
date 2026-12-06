"""Pre-registration freeze tests for Wave 25 C2b (Errata 33, 51, 56, 63)."""

from __future__ import annotations

import json
from pathlib import Path
import pytest

import verdict as v

HERE = Path(__file__).resolve().parent


def test_design_gate_rfc8259_and_schema():
    raw = (HERE / "design_gate.json").read_text(encoding="utf-8")
    gate = json.loads(raw)
    # Re-encode strictly under RFC-8259
    json.dumps(gate, allow_nan=False)
    assert gate["track"] == "wave25_C2b_nondiagonal_fibered_iib"
    assert gate["compute_policy"]["remote_spend_usd"] == 0
    assert len(gate["tasks"]) == 6
    assert set(gate["verdict_classes"]) == {
        "GO_C1_PREFLIGHT",
        "CONDITIONAL_C1_C2_OPEN",
        "SCOPED_OBSTRUCTION",
        "INCOMPLETE",
    }


def test_all_verdict_classes_reachable():
    gate = v.load_gate()
    witnesses = v.synthetic_reachability_witnesses()
    assert set(witnesses.keys()) == set(gate["verdict_classes"])
    for expected_verdict, grades in witnesses.items():
        out = v.compute_verdict(grades, gate)
        assert out["verdict"] == expected_verdict


def test_single_grade_mutation_flips_verdict():
    gate = v.load_gate()
    base = dict(v.synthetic_reachability_witnesses()["GO_C1_PREFLIGHT"])
    assert v.compute_verdict(base, gate)["verdict"] == "GO_C1_PREFLIGHT"

    # Mutating T5 from PASS to CONDITIONAL downgrades GO -> CONDITIONAL
    mut1 = dict(base, T5_chiral_d7_tadpole_and_link4_handoff="CONDITIONAL")
    assert v.compute_verdict(mut1, gate)["verdict"] == "CONDITIONAL_C1_C2_OPEN"

    # Mutating T6 from PASS to FAIL forces INCOMPLETE
    mut2 = dict(base, T6_lean_and_independent_crosscheck="FAIL")
    assert v.compute_verdict(mut2, gate)["verdict"] == "INCOMPLETE"

    # Mutating T4 from PASS_POSITIVE_HESSIAN to OBSTRUCTED and T3 to OBSTRUCTED_CONTROL -> SCOPED_OBSTRUCTION
    mut3 = dict(
        base,
        T3_poly249_exact_sugra_and_np_lifting="OBSTRUCTED_CONTROL",
        T4_nondiagonal_kklt_racetrack_and_coupled="OBSTRUCTED",
    )
    assert v.compute_verdict(mut3, gate)["verdict"] == "SCOPED_OBSTRUCTION"


def test_invalid_grade_rejected():
    gate = v.load_gate()
    bad = dict(v.synthetic_reachability_witnesses()["GO_C1_PREFLIGHT"])
    bad["T4_nondiagonal_kklt_racetrack_and_coupled"] = "INVENTED_GRADE"
    with pytest.raises(ValueError, match="Invalid grade"):
        v.compute_verdict(bad, gate)


def test_freeze_hygiene():
    banned = bytes((111, 114, 120)).decode("ascii")
    for p in HERE.iterdir():
        if p.is_file():
            data = p.read_bytes()
            for idx, b in enumerate(data):
                assert not ((b < 32 and b not in (9, 10, 13)) or b == 127), (
                    f"Control byte {hex(b)} at {p.name}:{idx}"
                )
            assert banned not in data.decode("utf-8").casefold(), f"Banned token in {p.name}"
    rows = [r for r in (HERE / "decisions.tsv").read_text(encoding="utf-8").splitlines() if r.strip()]
    assert len(rows) == len(set(rows)), "Duplicate rows in decisions.tsv"
