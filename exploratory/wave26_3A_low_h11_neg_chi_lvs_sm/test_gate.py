"""Frozen Task-0 gate, Erratum 33 reachability, live grade-flip, and hygiene tests."""

from __future__ import annotations

import json
from pathlib import Path
import pytest

import verdict as v

HERE = Path(__file__).resolve().parent


def test_design_gate_strict_rfc8259_and_schema():
    raw = (HERE / "design_gate.json").read_text(encoding="utf-8")
    gate = v.strict_json_loads(raw)
    json.dumps(gate, allow_nan=False)
    assert gate["track"] == "wave26_3A_low_h11_neg_chi_lvs_sm"
    assert gate["track_code"] == "W26-3A"
    assert gate["compute_policy"]["remote_spend_usd"] == 0
    assert gate["compute_policy"]["tracked_runs_count"] == 0
    assert gate["compute_policy"]["max_cpu_threads"] == 1
    assert gate["frozen_physics_thresholds"]["allowed_h11_set"] == [2, 3, 4, 5, 6]
    assert len(gate["tasks"]) == 6
    assert set(gate["verdict_classes"]) == {
        "PASS_LOW_H11_LVS_SM_DS_DAY0",
        "CONDITIONAL_ADS_OR_LINK4_OPEN",
        "DAY0_EXCLUDED_ON_LINK4",
        "SCOPED_OBSTRUCTION_LOW_H11_SM_VS_LVS",
        "INCOMPLETE_OR_FAILED_VERIFICATION",
    }


def test_strict_json_rejects_duplicate_keys_and_nan():
    with pytest.raises(ValueError, match="Duplicate JSON key"):
        v.strict_json_loads('{"a": 1, "a": 2}')
    with pytest.raises(ValueError, match="Non-RFC-8259"):
        v.strict_json_loads('{"a": NaN}')
    with pytest.raises(ValueError, match="Non-RFC-8259"):
        v.strict_json_loads('{"a": Infinity}')


def test_erratum33_all_verdict_classes_reachable():
    gate = v.load_gate()
    witnesses = v.synthetic_reachability_witnesses()
    assert set(witnesses.keys()) == set(gate["verdict_classes"])
    for expected, (grades, inv) in witnesses.items():
        out = v.compute_verdict(grades, inv, gate)
        assert out["verdict"] == expected
        assert out["verdict"] in gate["verdict_classes"]


def test_live_single_grade_and_invariant_mutations_flip_verdict():
    gate = v.load_gate()
    pass_grades, pass_inv = v.synthetic_reachability_witnesses()["PASS_LOW_H11_LVS_SM_DS_DAY0"]
    out0 = v.compute_verdict(pass_grades, pass_inv, gate)
    assert out0["verdict"] == "PASS_LOW_H11_LVS_SM_DS_DAY0"
    assert out0["link3_full_pass_claimed"] is True
    assert out0["link4_day0_pass_claimed"] is True

    # 1. T2 dS -> AdS flips PASS -> CONDITIONAL_ADS_OR_LINK4_OPEN
    g1 = dict(pass_grades, T2_lvs_hessian_control_and_uplift="PASS_CONTROLLED_ADS_SAXION_ONLY_OR_AXION_FLAT")
    assert v.compute_verdict(g1, pass_inv, gate)["verdict"] == "CONDITIONAL_ADS_OR_LINK4_OPEN"

    # 2. T4 SURVIVES -> UNRESOLVED flips PASS -> CONDITIONAL_ADS_OR_LINK4_OPEN
    g2 = dict(pass_grades, T4_link4_day0_scoring="UNRESOLVED_OR_OPEN_FAIL_CLOSED")
    assert v.compute_verdict(g2, pass_inv, gate)["verdict"] == "CONDITIONAL_ADS_OR_LINK4_OPEN"

    # 3. T4 SURVIVES -> EXCLUDED flips PASS -> DAY0_EXCLUDED_ON_LINK4
    g3 = dict(pass_grades, T4_link4_day0_scoring="EXCLUDED_DAY0_DERIVED")
    assert v.compute_verdict(g3, pass_inv, gate)["verdict"] == "DAY0_EXCLUDED_ON_LINK4"

    # 4. T3 SM -> CONFLICT flips PASS -> SCOPED_OBSTRUCTION_LOW_H11_SM_VS_LVS
    g4 = dict(pass_grades, T3_chiral_sm_stack_same_cy3="OBSTRUCTED_SM_VS_STABILIZATION_CONFLICT")
    assert v.compute_verdict(g4, pass_inv, gate)["verdict"] == "SCOPED_OBSTRUCTION_LOW_H11_SM_VS_LVS"

    # 5. T2 -> OBSTRUCTED flips PASS -> SCOPED_OBSTRUCTION_LOW_H11_SM_VS_LVS
    g5 = dict(pass_grades, T2_lvs_hessian_control_and_uplift="OBSTRUCTED_CONTROL_OR_UPLIFT")
    assert v.compute_verdict(g5, pass_inv, gate)["verdict"] == "SCOPED_OBSTRUCTION_LOW_H11_SM_VS_LVS"

    # 6. Zero joint survivors flips PASS -> SCOPED_OBSTRUCTION even if task grades say PASS
    inv6 = dict(pass_inv, joint_same_cy3_ds_sm_survivors=0, joint_same_cy3_ads_sm_survivors=0)
    assert v.compute_verdict(pass_grades, inv6, gate)["verdict"] == "SCOPED_OBSTRUCTION_LOW_H11_SM_VS_LVS"

    # 7. Zero dS survivors but 1 AdS survivor flips PASS -> CONDITIONAL_ADS_OR_LINK4_OPEN
    inv7 = dict(pass_inv, joint_same_cy3_ds_sm_survivors=0, joint_same_cy3_ads_sm_survivors=1)
    assert v.compute_verdict(pass_grades, inv7, gate)["verdict"] == "CONDITIONAL_ADS_OR_LINK4_OPEN"

    # 8. T5 FAIL -> INCOMPLETE_OR_FAILED_VERIFICATION
    g8 = dict(pass_grades, T5_independent_crosscheck_and_lean="FAIL")
    assert v.compute_verdict(g8, pass_inv, gate)["verdict"] == "INCOMPLETE_OR_FAILED_VERIFICATION"

    # 9. T6 FAIL -> INCOMPLETE_OR_FAILED_VERIFICATION
    g9 = dict(pass_grades, T6_reproducibility_figures_and_hygiene="FAIL")
    assert v.compute_verdict(g9, pass_inv, gate)["verdict"] == "INCOMPLETE_OR_FAILED_VERIFICATION"

    # 10. Fabricated proxy spectrum flag True -> INCOMPLETE_OR_FAILED_VERIFICATION
    inv10 = dict(pass_inv, fabricated_proxy_spectrum_used=True)
    out10 = v.compute_verdict(pass_grades, inv10, gate)
    assert out10["verdict"] == "INCOMPLETE_OR_FAILED_VERIFICATION"
    assert out10["errors"]

    # 11. Remote spend > 0 -> INCOMPLETE_OR_FAILED_VERIFICATION
    inv11 = dict(pass_inv, remote_spend_usd=1)
    assert v.compute_verdict(pass_grades, inv11, gate)["verdict"] == "INCOMPLETE_OR_FAILED_VERIFICATION"

    # 12. Thread budget > 1 -> INCOMPLETE_OR_FAILED_VERIFICATION
    inv12 = dict(pass_inv, max_cpu_threads_used=2)
    assert v.compute_verdict(pass_grades, inv12, gate)["verdict"] == "INCOMPLETE_OR_FAILED_VERIFICATION"


def test_invalid_grades_rejected():
    gate = v.load_gate()
    pass_grades, pass_inv = v.synthetic_reachability_witnesses()["PASS_LOW_H11_LVS_SM_DS_DAY0"]
    bad = dict(pass_grades, T3_chiral_sm_stack_same_cy3="MADE_UP_GRADE")
    with pytest.raises(ValueError, match="Invalid grade"):
        v.compute_verdict(bad, pass_inv, gate)
    missing = dict(pass_grades)
    missing.pop("T1_toric_orientifold_and_ks_census")
    with pytest.raises(ValueError, match="Grade keys mismatch"):
        v.compute_verdict(missing, pass_inv, gate)


def test_task0_hygiene_no_banned_token_no_hardcoded_user_paths():
    banned = bytes((111, 114, 120)).decode("ascii")
    forbidden_prefix = "/" + "Users" + "/"
    for p in sorted(HERE.iterdir()):
        if p.is_file() and p.suffix in {".json", ".py", ".tsv", ".md", ".lean"}:
            raw = p.read_bytes()
            for idx, byte in enumerate(raw):
                assert not ((byte < 32 and byte not in (9, 10, 13)) or byte == 127), (
                    f"Control byte {hex(byte)} in {p.name}:{idx}"
                )
            text = raw.decode("utf-8")
            assert banned not in text.casefold(), f"Banned 3-letter token in {p.name}"
            if p.suffix in {".py", ".json", ".lean"}:
                assert forbidden_prefix not in text, f"Hardcoded user path in {p.name}"
    rows = [
        line
        for line in (HERE / "decisions.tsv").read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    assert len(rows) == len(set(rows)), "Duplicate rows in decisions.tsv"
