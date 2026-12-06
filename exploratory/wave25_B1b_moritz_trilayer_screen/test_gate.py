"""Frozen Task-0 design-gate, verdict-reachability, Lean, and hygiene tests for Wave 25 Lane B1b."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from lean_check import verify_lean
from verdict import REQUIRED_GATES, VERDICT_CLASSES, compute_verdict

HERE = Path(__file__).resolve().parent


def _loads_strict(text: str):
    def _reject_const(tok: str):
        raise ValueError(f"Non-RFC8259 JSON token: {tok}")

    return json.loads(text, parse_constant=_reject_const)


def test_design_gate_strict_json_and_contract():
    gate = _loads_strict((HERE / "design_gate.json").read_text(encoding="utf-8"))
    assert gate["track"] == "wave25_B1b_moritz_trilayer_screen"
    assert gate["lane"] == "B1b"
    assert gate["quarantine_ancestor_forbidden"] == "c3c4dca"
    assert gate["compute_budget"]["remote_spend_usd_cap"] == 0.0
    assert gate["compute_budget"]["explicit_local_flag_required"] is True
    assert gate["compute_budget"]["min_cpu_idle_pct"] == 15.0
    assert gate["compute_budget"]["min_memory_free_pct"] == 25.0
    assert set(gate["gates"].keys()) == set(REQUIRED_GATES)
    assert tuple(gate["verdict_classes"]) == VERDICT_CLASSES
    assert set(gate["trilayer_target_slice"]["surface_families_screened"]) == {"P2", "dP1", "F0"}
    assert gate["trilayer_target_slice"]["anchor_torsion_free_seed"]["b2_vertex_hash_id"] == "ks_h58_4_d1056aa39c59"


def test_verdict_all_5_classes_reachable_and_single_grade_flips():
    cases = [
        (
            {
                "G0_lean_trilayer_f0": "PASS",
                "G1_controls": "PASS",
                "G2_torsion_free_contraction": "PASS",
                "G3_torsion_free_h21_zero_fi": "PASS",
                "G4_b2_dual_id_handoff": "PASS",
            },
            "B1B-TORSION-FREE-PASS",
            True,
        ),
        (
            {
                "G0_lean_trilayer_f0": "PASS",
                "G1_controls": "PASS",
                "G2_torsion_free_contraction": "PASS",
                "G3_torsion_free_h21_zero_fi": "SEARCH_EXHAUSTED",
                "G4_b2_dual_id_handoff": "OPEN",
            },
            "B1B-G2-ONLY-HOLD",
            False,
        ),
        (
            {
                "G0_lean_trilayer_f0": "PASS",
                "G1_controls": "PASS",
                "G2_torsion_free_contraction": "SEARCH_EXHAUSTED",
                "G3_torsion_free_h21_zero_fi": "OPEN",
                "G4_b2_dual_id_handoff": "OPEN",
            },
            "B1B-SEARCH-EXHAUSTED",
            False,
        ),
        (
            {
                "G0_lean_trilayer_f0": "PASS",
                "G1_controls": "PASS",
                "G2_torsion_free_contraction": "OPEN",
                "G3_torsion_free_h21_zero_fi": "OPEN",
                "G4_b2_dual_id_handoff": "OPEN",
            },
            "B1B-OPEN",
            False,
        ),
        (
            {
                "G0_lean_trilayer_f0": "FAIL",
                "G1_controls": "PASS",
                "G2_torsion_free_contraction": "PASS",
                "G3_torsion_free_h21_zero_fi": "PASS",
                "G4_b2_dual_id_handoff": "PASS",
            },
            "B1B-FAIL",
            False,
        ),
    ]
    seen = set()
    for grades, exp_v, exp_ready in cases:
        res = compute_verdict(grades)
        assert res["verdict"] == exp_v
        assert res["b2_handoff_ready"] is exp_ready
        seen.add(res["verdict"])
    assert seen == set(VERDICT_CLASSES)

    # Every single gate failing must flip PASS -> B1B-FAIL
    base_pass = {g: "PASS" for g in REQUIRED_GATES}
    for g in REQUIRED_GATES:
        mut = dict(base_pass)
        mut[g] = "FAIL"
        assert compute_verdict(mut)["verdict"] == "B1B-FAIL"

    # Invalid grades / missing keys rejected
    with pytest.raises(ValueError):
        compute_verdict({**base_pass, "G0_lean_trilayer_f0": "BOGUS"})
    with pytest.raises(ValueError):
        compute_verdict({"G0_lean_trilayer_f0": "PASS"})


def test_lean_formalization_20_theorems_and_6_mutations():
    gate = _loads_strict((HERE / "design_gate.json").read_text(encoding="utf-8"))
    st = verify_lean(write_status=False)
    assert st["compiled"] is True
    assert st["warnings"] == 0
    assert st["sorry"] == 0
    assert st["admit"] == 0
    assert st["native_decide"] == 0
    assert st["disallowed_axioms"] == []
    assert st["theorems_count"] >= gate["gates"]["G0_lean_trilayer_f0"]["min_theorems"]
    assert st["mutations_rejected"] >= gate["gates"]["G0_lean_trilayer_f0"]["min_mutations_rejected"]
    assert st["mutations_rejected"] == st["mutations_tested"]


def test_hygiene_decisions_and_no_banned_token():
    dec_lines = [ln for ln in (HERE / "decisions.tsv").read_text(encoding="utf-8").splitlines() if ln.strip()]
    ids = [ln.split("\t")[0] for ln in dec_lines[1:]]
    assert len(ids) >= 6
    assert len(ids) == len(set(ids)), f"Duplicate decision IDs: {ids}"

    banned = chr(111) + chr(114) + chr(120)
    for fp in sorted(HERE.rglob("*")):
        if not fp.is_file() or fp.suffix in (".png", ".pdf"):
            continue
        raw = fp.read_bytes()
        for b in raw:
            if b < 32 and b not in (9, 10, 13):
                raise AssertionError(f"Control byte {b} in {fp.name}")
        txt = raw.decode("utf-8")
        if fp.name != "test_gate.py":
            assert banned not in txt.lower(), f"Banned token in {fp.name}"
        if fp.suffix == ".json":
            _loads_strict(txt)
