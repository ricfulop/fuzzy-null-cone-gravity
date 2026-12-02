#!/usr/bin/env python3
"""
Offline CPU unit test suite for Wave 12 Reverse-Physics Postulate Lattice & RAD Gate 6.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

from rad_reverse_physics_audit import (
    REPO_ROOT,
    audit_gate6_metadata,
    audit_lean_source_text,
    compile_and_check_axioms,
    run_adversarial_self_test,
    scan_repo_lean_files,
    strip_lean_comments_and_strings,
)

HERE = Path(__file__).resolve().parent
LEAN_FILE = HERE / "wave12_reverse_physics_lattice.lean"
RESULTS_JSON = HERE / "wave12_lattice_results.json"


def test_wave12_lean_file_compiles_cleanly_zero_sorry() -> None:
    res = compile_and_check_axioms(LEAN_FILE, require_zero_warnings=True)
    assert res["passed"] is True, f"Lean check failed: {res}"
    assert res["error_count"] == 0
    assert res["warning_count"] == 0
    assert res["printed_axiom_decls"] == 17
    assert res["disallowed_axioms"] == {}


def test_repo_wide_lean_scan_clean_and_exact_count() -> None:
    scan = scan_repo_lean_files(REPO_ROOT)
    assert scan["all_clean"] is True
    assert scan["paper1_files"] == 6
    assert scan["paper1_public_theorems"] == 69
    assert scan["exploratory_files"] >= 25
    assert scan["total_public_theorems"] >= 452


def test_comment_and_string_stripper_handles_nested_blocks() -> None:
    sample = (
        'def s := "sorry inside string"\n'
        '/- outer /- sorry admit axiom -/ still comment -/\n'
        '-- 0 sorry line comment\n'
        'theorem clean_thm : True := trivial\n'
    )
    stripped = strip_lean_comments_and_strings(sample)
    assert "sorry" not in stripped
    assert "admit" not in stripped
    audit = audit_lean_source_text(sample, "nested_test.lean")
    assert audit.clean is True
    assert audit.public_theorems == 1


def test_rad_gate6_adversarial_tamper_controls() -> None:
    st = run_adversarial_self_test()
    assert st["all_passed"] is True
    assert len(st["checks"]) == 6
    for chk in st["checks"]:
        assert chk["passed"] is True, f"Self-test failed on {chk}"


def test_gate6_metadata_validates_all_wave12_nodes_and_rejects_conflation() -> None:
    data = json.loads(RESULTS_JSON.read_text(encoding="utf-8"))
    nodes = data["postulate_lattice"]["nodes"]
    assert len(nodes) == 11
    ok, errs = audit_gate6_metadata(nodes)
    assert ok is True, f"Unexpected Gate 6 errors: {errs}"

    # Reject regulator conflation explicitly
    bad_ok, bad_errs = audit_gate6_metadata([
        {
            "name": "conflate_test",
            "base_assumptions": ["[B]4DQG"],
            "regulator_tag": "REG:PaperII_PV6",
            "logical_class": "equivalent_iff",
            "countermodel_or_equivalence_witness": "Claim REG:PaperI_FSG = REG:PaperII_PV6",
        }
    ])
    assert bad_ok is False
    assert any("regulator conflation" in e for e in bad_errs)


def test_sympy_and_four_way_1d_scaling_orbit() -> None:
    data = json.loads(RESULTS_JSON.read_text(encoding="utf-8"))
    sc = data["mathematical_checks"]["sympy_checks"]
    assert sc["p2_p4_roundtrip_sympy_zero"] is True
    assert sc["wave10_closure_sympy_zero"] is True
    assert sc["wave10_log_jacobian_rank"] == 2
    assert sc["wave10_1d_scaling_orbit_preserved"] is True


def test_double_entropic_bound_refutes_volume_law_and_qsto_v_headroom() -> None:
    data = json.loads(RESULTS_JSON.read_text(encoding="utf-8"))
    mc = data["mathematical_checks"]
    deb = mc["double_entropic_bound_vs_volume_law"]
    assert abs(deb["R_cross_holo_lP_bit"] - (3.0 / (4.0 * math.log(2.0)))) < 1e-12
    assert deb["S4_excess_decades_over_k_dS"] > 240.0

    qv = mc["qsto_v_typeII1_witness"]
    assert qv["defect_qsto_v_clean"] < 1e-14
    assert qv["defect_no_headroom_tamper"] > 0.1
    assert qv["max_S_II1"] <= 0.0


def test_negative_controls_all_fail_appropriately() -> None:
    data = json.loads(RESULTS_JSON.read_text(encoding="utf-8"))
    ncs = data["mathematical_checks"]["negative_controls"]
    assert len(ncs) == 4
    for nc in ncs:
        assert nc["passed"] is True, f"Negative control failed: {nc}"
