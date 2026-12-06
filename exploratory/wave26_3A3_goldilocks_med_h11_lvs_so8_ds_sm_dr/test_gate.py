"""Frozen Task-0 gate, reachability, live grade-flip, and hygiene tests for W26-3A3."""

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
    assert gate["track"] == "wave26_3A3_goldilocks_med_h11_lvs_so8_ds_sm_dr"
    assert gate["track_code"] == "W26-3A3"
    assert gate["compute_policy"]["remote_spend_usd"] == 0
    assert gate["compute_policy"]["tracked_runs_count"] == 0
    assert gate["compute_policy"]["max_cpu_threads"] == 1
    assert gate["frozen_physics_thresholds"]["h11_window_min"] == 7
    assert gate["frozen_physics_thresholds"]["h11_window_max"] == 25
    assert gate["frozen_physics_thresholds"]["min_L_cov_ghsv_floor"] == 168
    assert gate["frozen_physics_thresholds"]["dneff_upper_95"] == "0.17"
    assert len(gate["tasks"]) == 7
    assert set(gate["verdict_classes"]) == {
        "PASS_GOLDILOCKS_MED_H11_ALL_GATES_DAY0",
        "CONDITIONAL_GOLDILOCKS_DS_DR_OR_LINK4_OPEN",
        "EXCLUDED_ON_DARK_RADIATION_OR_LINK4",
        "SCOPED_OBSTRUCTION_MED_H11_GOLDILOCKS_WALL",
        "INCOMPLETE_OR_FAILED_VERIFICATION",
    }


def test_strict_json_rejects_duplicate_keys_and_nan():
    with pytest.raises(ValueError, match="Duplicate JSON key"):
        v.strict_json_loads('{"a": 1, "a": 2}')
    with pytest.raises(ValueError, match="Non-RFC-8259"):
        v.strict_json_loads('{"a": NaN}')
    with pytest.raises(ValueError, match="Non-RFC-8259"):
        v.strict_json_loads('{"a": Infinity}')


def test_all_verdict_classes_reachable():
    gate = v.load_gate()
    witnesses = v.synthetic_reachability_witnesses()
    assert set(witnesses.keys()) == set(gate["verdict_classes"])
    for expected, (grades, inv) in witnesses.items():
        out = v.compute_verdict(grades, inv, gate)
        assert out["verdict"] == expected
        assert out["verdict"] in gate["verdict_classes"]


def test_live_single_grade_and_invariant_mutations_flip_verdict():
    gate = v.load_gate()
    pass_grades, pass_inv = v.synthetic_reachability_witnesses()[
        "PASS_GOLDILOCKS_MED_H11_ALL_GATES_DAY0"
    ]
    out0 = v.compute_verdict(pass_grades, pass_inv, gate)
    assert out0["verdict"] == "PASS_GOLDILOCKS_MED_H11_ALL_GATES_DAY0"
    assert out0["link3_full_pass_claimed"] is True
    assert out0["link4_day0_pass_claimed"] is True

    # 1. G1 obstructed flips PASS -> SCOPED_OBSTRUCTION_MED_H11_GOLDILOCKS_WALL
    g1 = dict(pass_grades, G1_geometry_tadpole_headroom="OBSTRUCTED_GEOMETRY_OR_TADPOLE")
    assert v.compute_verdict(g1, pass_inv, gate)["verdict"] == "SCOPED_OBSTRUCTION_MED_H11_GOLDILOCKS_WALL"

    # 2. G2 dS -> AdS flips PASS -> CONDITIONAL_GOLDILOCKS_DS_DR_OR_LINK4_OPEN
    g2 = dict(pass_grades, G2_cmp_safe_so8_lvs_ds_hessian="PASS_CMP_SAFE_ADS_OR_AXION_FLAT_ONLY")
    assert v.compute_verdict(g2, pass_inv, gate)["verdict"] == "CONDITIONAL_GOLDILOCKS_DS_DR_OR_LINK4_OPEN"

    # 3. G2 obstructed flips PASS -> SCOPED_OBSTRUCTION_MED_H11_GOLDILOCKS_WALL
    g2b = dict(pass_grades, G2_cmp_safe_so8_lvs_ds_hessian="OBSTRUCTED_LVS_CONTROL_OR_UPLIFT")
    assert v.compute_verdict(g2b, pass_inv, gate)["verdict"] == "SCOPED_OBSTRUCTION_MED_H11_GOLDILOCKS_WALL"

    # 4. G3 obstructed flips PASS -> SCOPED_OBSTRUCTION_MED_H11_GOLDILOCKS_WALL
    g3 = dict(pass_grades, G3_u1_clean_3gen_sm_same_cy3="OBSTRUCTED_SM_SAME_CY3_WALL")
    assert v.compute_verdict(g3, pass_inv, gate)["verdict"] == "SCOPED_OBSTRUCTION_MED_H11_GOLDILOCKS_WALL"

    # 5. G4 conditional flips PASS -> CONDITIONAL_GOLDILOCKS_DS_DR_OR_LINK4_OPEN
    g4c = dict(pass_grades, G4_dark_radiation_dneff_audit="CONDITIONAL_TUNED_OR_MECHANISM_DEPENDENT")
    assert v.compute_verdict(g4c, pass_inv, gate)["verdict"] == "CONDITIONAL_GOLDILOCKS_DS_DR_OR_LINK4_OPEN"

    # 6. G4 excluded flips PASS -> EXCLUDED_ON_DARK_RADIATION_OR_LINK4
    g4e = dict(pass_grades, G4_dark_radiation_dneff_audit="EXCLUDED_DNEFF_ABOVE_0P17")
    assert v.compute_verdict(g4e, pass_inv, gate)["verdict"] == "EXCLUDED_ON_DARK_RADIATION_OR_LINK4"

    # 7. G5 unresolved flips PASS -> CONDITIONAL_GOLDILOCKS_DS_DR_OR_LINK4_OPEN
    g5u = dict(pass_grades, G5_link4_day0_scoring="UNRESOLVED_OR_OPEN_FAIL_CLOSED")
    assert v.compute_verdict(g5u, pass_inv, gate)["verdict"] == "CONDITIONAL_GOLDILOCKS_DS_DR_OR_LINK4_OPEN"

    # 8. G5 excluded flips PASS -> EXCLUDED_ON_DARK_RADIATION_OR_LINK4
    g5e = dict(pass_grades, G5_link4_day0_scoring="EXCLUDED_DAY0_DERIVED")
    assert v.compute_verdict(g5e, pass_inv, gate)["verdict"] == "EXCLUDED_ON_DARK_RADIATION_OR_LINK4"

    # 9. Zero joint G1-G3 survivors flips PASS -> SCOPED_OBSTRUCTION
    inv9 = dict(pass_inv, joint_g1_g2ads_g3_survivors=0, joint_g1_g2ds_g3_g4_survivors=0)
    assert v.compute_verdict(pass_grades, inv9, gate)["verdict"] == "SCOPED_OBSTRUCTION_MED_H11_GOLDILOCKS_WALL"

    # 10. Zero full G1-G4 dS survivors with 1 AdS survivor flips PASS -> CONDITIONAL
    inv10 = dict(pass_inv, joint_g1_g2ads_g3_survivors=1, joint_g1_g2ds_g3_g4_survivors=0)
    assert v.compute_verdict(pass_grades, inv10, gate)["verdict"] == "CONDITIONAL_GOLDILOCKS_DS_DR_OR_LINK4_OPEN"

    # 11. Inconsistent survivor counts (all_g4 > ads_sm) flips PASS -> INCOMPLETE_OR_FAILED_VERIFICATION
    inv11 = dict(pass_inv, joint_g1_g2ads_g3_survivors=0, joint_g1_g2ds_g3_g4_survivors=1)
    assert v.compute_verdict(pass_grades, inv11, gate)["verdict"] == "INCOMPLETE_OR_FAILED_VERIFICATION"

    # 12. V1 FAIL -> INCOMPLETE_OR_FAILED_VERIFICATION
    gv1 = dict(pass_grades, V1_independent_crosscheck_and_lean="FAIL")
    assert v.compute_verdict(gv1, pass_inv, gate)["verdict"] == "INCOMPLETE_OR_FAILED_VERIFICATION"

    # 13. V2 FAIL -> INCOMPLETE_OR_FAILED_VERIFICATION
    gv2 = dict(pass_grades, V2_reproducibility_figures_and_hygiene="FAIL")
    assert v.compute_verdict(gv2, pass_inv, gate)["verdict"] == "INCOMPLETE_OR_FAILED_VERIFICATION"

    # 14. Fabricated proxy flag True -> INCOMPLETE_OR_FAILED_VERIFICATION
    inv14 = dict(pass_inv, fabricated_proxy_spectrum_used=True)
    out14 = v.compute_verdict(pass_grades, inv14, gate)
    assert out14["verdict"] == "INCOMPLETE_OR_FAILED_VERIFICATION"
    assert out14["errors"]

    # 15. Remote spend > 0 -> INCOMPLETE_OR_FAILED_VERIFICATION
    inv15 = dict(pass_inv, remote_spend_usd=1)
    assert v.compute_verdict(pass_grades, inv15, gate)["verdict"] == "INCOMPLETE_OR_FAILED_VERIFICATION"

    # 16. Thread budget > 1 -> INCOMPLETE_OR_FAILED_VERIFICATION
    inv16 = dict(pass_inv, max_cpu_threads_used=2)
    assert v.compute_verdict(pass_grades, inv16, gate)["verdict"] == "INCOMPLETE_OR_FAILED_VERIFICATION"


def test_invalid_grades_rejected():
    gate = v.load_gate()
    pass_grades, pass_inv = v.synthetic_reachability_witnesses()[
        "PASS_GOLDILOCKS_MED_H11_ALL_GATES_DAY0"
    ]
    bad = dict(pass_grades, G3_u1_clean_3gen_sm_same_cy3="MADE_UP_GRADE")
    with pytest.raises(ValueError, match="Invalid grade"):
        v.compute_verdict(bad, pass_inv, gate)
    missing = dict(pass_grades)
    missing.pop("G1_geometry_tadpole_headroom")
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
