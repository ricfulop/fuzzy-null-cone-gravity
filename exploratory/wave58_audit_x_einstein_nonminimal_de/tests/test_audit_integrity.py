"""Audit integrity and scientific regression tests for Wave 58 Track 1A."""

import ast
import json
from pathlib import Path
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import reproduce as rep
import verdict as v


def test_type_strict_comparator_no_bool_coercion():
    assert not rep.strict_equal(0, False)
    assert not rep.strict_equal(0.0, False)
    assert not rep.strict_equal(1, True)
    assert not rep.strict_equal(1.0, True)
    assert not rep.strict_equal({"a": [0]}, {"a": [False]})
    assert not rep.strict_equal({"a": [0.0]}, {"a": [False]})
    assert rep.strict_equal({"a": [0, 0.0, False, True]}, {"a": [0, 0.0, False, True]})


def test_zero_imports_from_target_lane():
    forbidden = "wave58_einstein_nonminimal_sequestered_de"
    for name in (*rep.INDEPENDENT_MODULES, "verdict.py", "reproduce.py"):
        tree = ast.parse((ROOT / name).read_text(encoding="utf-8"), filename=name)
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    assert forbidden not in alias.name, f"{name}: {alias.name}"
            elif isinstance(node, ast.ImportFrom):
                assert forbidden not in (node.module or ""), f"{name}: {node.module}"


def test_probe1_fresh_replay_and_tamper_archive():
    p1 = v.load_strict_json(ROOT / "results/probe1_replay_tamper.json")
    fr = p1["fresh_clone_replay"]
    assert fr["target_commit"] == "e34e9d9952945b08879c50993fb4a7c5b1254a13"
    assert fr["is_shallow"] is False
    assert fr["pytest_passed"] == 40
    assert fr["pytest_returncode"] == 0
    assert fr["reproduce_returncode"] == 0
    assert fr["reproduce_verdict"] == "EINSTEIN_NONMINIMAL_DE_OBSTRUCTED"

    t = p1["tamper"]
    assert t["total_fixtures"] >= 25
    assert t["standalone_verdict_rejected"] + t["standalone_verdict_accepted"] == t["total_fixtures"]
    assert t["boundary_rejected"] + t["boundary_accepted"] == t["total_fixtures"]
    assert len(t["boundary_bypasses"]) == t["boundary_accepted"] >= 1


def test_probe2_jordan_baseline_and_stress_tests():
    p2 = v.load_strict_json(ROOT / "results/probe2_jordan_de.json")
    assert p2["input_provenance_audit"]["all_ok"] is True
    assert p2["input_provenance_audit"]["files_checked"] == 20

    bg = p2["baseline_rebuild"]["background_grid"]
    assert bg["total_points"] == 144
    assert bg["status_matches"] == 144
    assert bg["stable_expanding"] == 129
    assert bg["crossings"] == 61
    assert p2["baseline_rebuild"]["likelihood_optima_checked"] == 84
    assert p2["baseline_rebuild"]["max_diffs_vs_pr152"]["control_chi2"] < 1e-8
    assert p2["baseline_rebuild"]["max_diffs_vs_pr152"]["nonminimal_chi2"] < 2e-4
    assert p2["baseline_rebuild"]["max_diffs_vs_pr152"]["conformal_lensing_id"] < 1e-14

    s2a = p2["stress_2a_rd_and_recombination"]["theta_rd_plus_ads_screened"]
    assert abs(s2a["bare_rd_Mpc"] - 150.720) < 0.002
    assert abs(s2a["normalized_F0_eq_1_rd_Mpc"] - 147.243) < 0.01
    assert s2a["rd_unit_artifact_Mpc"] > 3.0
    assert s2a["chi2_invariance_abs_diff"] < 1e-8

    s2c = p2["stress_2c_gw_and_slip"]
    assert s2c["report_z1_matches"] is True
    assert s2c["GW_quad_vs_closed_max_err"] < 1e-8
    assert s2c["conformal_lensing_identity_max_err"] < 1e-14


def test_probe3_s3_orbifold_audit():
    p3 = v.load_strict_json(ROOT / "results/probe3_s3_orbifold.json")
    s = p3["summary"]
    assert s["matches_pr152_a0_349"] is True
    assert s["lorentz_SO31_exact"] is True
    assert s["spin6_spin16_double_cover_clean"] is True
    assert s["full_18_block_max_modular_and_hamiltonian_err"] < 1e-80
    assert s["tachyon_free"] is True
    assert s["nontrivial_discrete_torsion_exists"] is False
    assert s["any_alternative_s3_embedding_hits_minus_129"] is False

    m = p3["part_c_18_blocks_modular"]
    assert m["commuting_pairs_count"] == 18
    assert m["working_dps"] >= 80
    assert len(m["tau_points"]) == 3
    assert float(m["fourier_projected_traces"]["a0_abs_err_from_349"]) < 1e-10


def test_probe4_lean_and_live_pins():
    p4 = v.load_strict_json(ROOT / "results/probe4_lean_pins.json")
    tl = p4["target_lean_replay"]
    al = p4["audit_lean_module"]
    gp = p4["live_gigalean_pins"]

    assert tl["version"] == "4.36.0"
    assert tl["theorems"] == tl["killed"] == 24
    assert tl["axioms"] == tl["imports"] == tl["sorries"] == tl["warnings"] == 0

    assert al["version"] == "4.36.0"
    assert al["theorems"] >= 24
    assert al["theorems"] == al["killed"]
    assert al["axioms"] == al["imports"] == al["sorries"] == al["warnings"] == 0
    assert al["decide_count"] == 0

    assert gp["gets"] == gp["verified"] == 5
    assert gp["vbm_writes"] == 0


def test_probe5_counterfactuals_and_disk_verdict():
    cf = v.load_strict_json(ROOT / "results/counterfactuals.json")
    ev = v.load_strict_json(ROOT / "results/evidence.json")
    for k in ("F0", "F1", "F2", "F3", "F123"):
        assert cf["counterfactuals"]["target_gate_counterfactuals"][k] == "EINSTEIN_NONMINIMAL_DE_OBSTRUCTED"
    assert v.read_verdict(ROOT / "results/evidence.json", root=ROOT) == cf["verdict"] == "AMENDED"
    assert ev["counts"]["paid_usd"] == 0
    assert ev["counts"]["remote_launches"] == 0
    assert ev["counts"]["gigalean_vbm_writes"] == 0
    assert cf["audit_gate_scenarios"]["hypothetical_clean_verified"] == "VERIFIED"
    assert cf["audit_gate_scenarios"]["broken_audit_lean_fails_closed"] == "INVALID_FAIL_CLOSED"
    assert cf["audit_gate_scenarios"]["if_F123_flipped"] == "REFUTED"


def test_no_prohibited_hygiene_tokens_in_lane():
    banned = bytes((111, 114, 120))
    for path in ROOT.rglob("*"):
        assert not path.is_symlink(), path
        assert path.name != "__pycache__" and path.suffix != ".pyc", path
        if path.is_file() and path.suffix in {".py", ".json", ".md", ".lean", ".svg"}:
            raw = path.read_bytes()
            assert banned not in raw.lower(), path
            text = raw.decode("utf-8")
            assert "\u2013" not in text and "\u2014" not in text, path
