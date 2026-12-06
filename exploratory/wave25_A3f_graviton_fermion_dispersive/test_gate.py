"""Frozen Gate-0 integrity, reachability, mutation, provenance, and security-hygiene tests
for Wave 25 Lane A3f (Mixed Graviton-Fermion h psi -> h psi SM Dispersive Pilot, Erratum 60 Slot 4).
"""
from __future__ import annotations

import csv
import hashlib
import json
import pathlib

import pytest

from verdict import (
    UNIT_IDS,
    VALID_UNIT_GRADES,
    VERDICT_CLASSES,
    grade_u0_tree_eft,
    grade_u1_sm_discontinuities,
    grade_u2_dispersive_bounds,
    grade_u3_lean,
    grade_u4_packaging,
    reduce_verdict,
)

HERE = pathlib.Path(__file__).resolve().parent
GATE_PATH = HERE / "design_gate.json"
DECISIONS_PATH = HERE / "decisions.tsv"
SCRATCH_ROOT = pathlib.Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4")
BANNED_TOKEN = (chr(111) + chr(114) + chr(120)).encode("ascii")


def _reject_const(token: str) -> None:
    raise ValueError(f"Non-RFC-8259 JSON constant: {token}")


def _load_gate() -> dict:
    raw = GATE_PATH.read_text(encoding="utf-8")
    # Also verify no duplicate JSON keys
    def _no_dups(pairs: list[tuple[str, object]]) -> dict[str, object]:
        out: dict[str, object] = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"Duplicate JSON key: {k}")
            out[k] = v
        return out

    data = json.loads(raw, parse_constant=_reject_const, object_pairs_hook=_no_dups)
    assert isinstance(data, dict)
    return data


def test_gate_rfc8259_schema_and_live_upstream_sha256_pins():
    gate = _load_gate()
    assert gate["schema_version"] == "wave25-a3f-design-gate-v1"
    assert gate["erratum60_slot"] == "graviton_fermion_boxes"
    assert gate["erratum60_link1_guard"]["link1_full_pass_granted"] is False
    assert tuple(gate["verdict_classes"]) == VERDICT_CLASSES
    assert tuple(gate["valid_unit_grades"]) == VALID_UNIT_GRADES
    assert tuple(gate["units"].keys()) == UNIT_IDS

    pins = gate["upstream_readonly_sha256"]
    assert len(pins) == 6
    # Core immutable physics/data input pins must match byte-for-byte; downstream live A4b contract
    # files may advance independently after freeze (design_gate.json itself stays immutable at 6155b4f).
    core_immutable_pins = {
        "wave25-laneA-hgamma-dispersive-2026-12-04/results/a1_treekit_checks.json",
        "wave25-laneA-hgamma-dispersive-2026-12-04/results/beta_g2_handoff_v2.json",
        "wave25-A-sm-loop-inputs-2026-12-04/sm_light_spectrum_v1.json",
        "wave25-XA1b-photon-beta-audit-2026-12-04/audit_handoff.json",
    }
    for rel, expected in pins.items():
        assert len(expected) == 64 and all(c in "0123456789abcdef" for c in expected)
        p = SCRATCH_ROOT / rel
        assert p.is_file(), f"Missing upstream pinned file: {p}"
        if rel in core_immutable_pins:
            actual = hashlib.sha256(p.read_bytes()).hexdigest()
            assert actual == expected, f"SHA-256 mismatch on {rel}: expected {expected}, got {actual}"


def test_all_five_verdict_classes_reachable_and_erratum60_guard():
    base = {u: "VERIFIED_PASS" for u in UNIT_IDS}

    v_full = reduce_verdict(base)
    assert v_full["overall_verdict"] == "A3F_CERTIFIED_DISPERSIVE"
    assert v_full["link1_full_pass_granted"] is False

    fw = dict(base)
    fw["U2_spinning_dispersive_bounds"] = "CERTIFIED_FINITE_WINDOW"
    v_fw = reduce_verdict(fw)
    assert v_fw["overall_verdict"] == "A3F_CERTIFIED_FINITE_WINDOW"
    assert v_fw["link1_full_pass_granted"] is False

    cond = dict(fw)
    cond["U1_sm_1loop_discontinuities"] = "CONDITIONAL"
    v_cond = reduce_verdict(cond)
    assert v_cond["overall_verdict"] == "A3F_CONDITIONAL"
    assert v_cond["link1_full_pass_granted"] is False

    inc = dict(cond)
    inc["U3_lean4_formalization"] = "OPEN"
    v_inc = reduce_verdict(inc)
    assert v_inc["overall_verdict"] == "A3F_INCOMPLETE"
    assert v_inc["link1_full_pass_granted"] is False

    fail = dict(inc)
    fail["U0_tree_and_eft_selection_rules"] = "FAIL"
    v_fail = reduce_verdict(fail)
    assert v_fail["overall_verdict"] == "A3F_FAIL"
    assert v_fail["link1_full_pass_granted"] is False


def test_single_unit_mutation_flips_verdict():
    base = {u: "VERIFIED_PASS" for u in UNIT_IDS}
    assert reduce_verdict(base)["overall_verdict"] == "A3F_CERTIFIED_DISPERSIVE"
    for u in UNIT_IDS:
        for grade, expected in (
            ("FAIL", "A3F_FAIL"),
            ("OPEN", "A3F_INCOMPLETE"),
            ("CONDITIONAL", "A3F_CONDITIONAL"),
            ("CERTIFIED_FINITE_WINDOW", "A3F_CERTIFIED_FINITE_WINDOW"),
        ):
            mut = dict(base)
            mut[u] = grade
            out = reduce_verdict(mut)
            assert out["overall_verdict"] == expected
            assert out["link1_full_pass_granted"] is False


def test_per_unit_graders_reachable_and_fail_closed():
    assert grade_u0_tree_eft(
        exact_qi_matches=True,
        mpmath_matches_within_tol=True,
        ward_identities_pass=True,
        mutations_killed=3,
        a3a_forward_crosscheck_ok=True,
        selection_rules_proved=True,
    ) == "VERIFIED_PASS"
    assert grade_u0_tree_eft(
        exact_qi_matches=True,
        mpmath_matches_within_tol=True,
        ward_identities_pass=False,
        mutations_killed=3,
        a3a_forward_crosscheck_ok=True,
        selection_rules_proved=True,
    ) == "FAIL"

    assert grade_u1_sm_discontinuities(
        yukawa_ward_ok=True,
        yukawa_closed_form_ok=True,
        yukawa_mutations_killed=2,
        qed_ward_ok=True,
        qed_closed_form_ok=True,
        qed_mutations_killed=3,
        ir_regulator_disclosed=True,
    ) == "VERIFIED_PASS"
    assert grade_u1_sm_discontinuities(
        yukawa_ward_ok=True,
        yukawa_closed_form_ok=True,
        yukawa_mutations_killed=2,
        qed_ward_ok=True,
        qed_closed_form_ok=True,
        qed_mutations_killed=3,
        ir_regulator_disclosed=False,
    ) == "FAIL"

    assert grade_u2_dispersive_bounds(
        exact_pole_cancellation_ok=True,
        finite_spins_certified_count=50,
        all_finite_spins_positive=True,
        bessel_large_j_matched=True,
        sm_positive_control_inside_cone=True,
        mir_dependence_disclosed=True,
        uniform_all_spin_tail_certified=False,
    ) == "CERTIFIED_FINITE_WINDOW"
    assert grade_u2_dispersive_bounds(
        exact_pole_cancellation_ok=True,
        finite_spins_certified_count=50,
        all_finite_spins_positive=True,
        bessel_large_j_matched=True,
        sm_positive_control_inside_cone=True,
        mir_dependence_disclosed=True,
        uniform_all_spin_tail_certified=True,
    ) == "VERIFIED_PASS"
    assert grade_u2_dispersive_bounds(
        exact_pole_cancellation_ok=True,
        finite_spins_certified_count=49,
        all_finite_spins_positive=True,
        bessel_large_j_matched=True,
        sm_positive_control_inside_cone=True,
        mir_dependence_disclosed=True,
        uniform_all_spin_tail_certified=True,
    ) == "FAIL"

    assert grade_u3_lean(
        compiles_clean=True,
        zero_warnings=True,
        zero_sorry_and_forbidden=True,
        theorem_count=18,
        axioms_subset_allowed=True,
        zero_classical_choice=True,
        mutations_killed=6,
    ) == "VERIFIED_PASS"
    assert grade_u3_lean(
        compiles_clean=True,
        zero_warnings=True,
        zero_sorry_and_forbidden=True,
        theorem_count=18,
        axioms_subset_allowed=True,
        zero_classical_choice=False,
        mutations_killed=6,
    ) == "FAIL"

    assert grade_u4_packaging(
        figures_arial_only=True,
        handoff_exact_match=True,
        every_leaf_tamper_passed=True,
        readonly_reproduce_passed=True,
        mirror_diff_clean=True,
        security_hygiene_clean=True,
    ) == "VERIFIED_PASS"
    assert grade_u4_packaging(
        figures_arial_only=True,
        handoff_exact_match=True,
        every_leaf_tamper_passed=True,
        readonly_reproduce_passed=True,
        mirror_diff_clean=True,
        security_hygiene_clean=False,
    ) == "FAIL"


def test_invalid_inputs_rejected():
    with pytest.raises(TypeError):
        reduce_verdict(["VERIFIED_PASS"])  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        reduce_verdict({"U0_tree_and_eft_selection_rules": "VERIFIED_PASS"})
    bad = {u: "VERIFIED_PASS" for u in UNIT_IDS}
    bad["U0_tree_and_eft_selection_rules"] = "BOGUS"
    with pytest.raises(ValueError):
        reduce_verdict(bad)


def test_decisions_tsv_unique_and_hygiene_and_security():
    with DECISIONS_PATH.open("r", encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    ids = [r["decision_id"] for r in rows]
    assert len(ids) >= 5
    assert len(ids) == len(set(ids)), "Duplicate decision_id in decisions.tsv"

    secret_markers = (
        b"HF_" + b"TOKEN=",
        b"TINKER_" + b"API_KEY=",
        b"OPENAI_" + b"API_KEY=",
        b"ANTHROPIC_" + b"API_KEY=",
    )
    for p in sorted(HERE.rglob("*")):
        if p.is_dir() or "__pycache__" in p.parts:
            continue
        raw = p.read_bytes()
        if p.suffix.lower() not in (".png", ".pdf"):
            assert BANNED_TOKEN not in raw.lower(), f"Banned token in {p.name}"
            assert not any((b < 0x20 and b not in (9, 10, 13)) or b == 0x7F for b in raw), f"Control byte in {p.name}"
            for marker in secret_markers:
                assert marker not in raw, f"Secret env marker in {p.name}"
