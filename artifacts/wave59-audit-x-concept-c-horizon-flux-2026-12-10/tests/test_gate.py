"""Frozen Task-0 gate and zero-import AST tests for Wave 59 Track 1A."""
import ast
from copy import deepcopy
import importlib.util
import json
from pathlib import Path
import re

import pytest

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location("wave59_audit_frozen_verdict", ROOT / "verdict.py")
GATE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(GATE)


def load_design():
    return json.loads((ROOT / "design_gate.json").read_text())


def clean_evidence():
    return {
        "schema": 1,
        "track": GATE.TRACK,
        "baseline": GATE.BASELINE,
        "target_verdict": GATE.TARGET_VERDICT,
        "custody": dict.fromkeys(GATE.CUSTODY_KEYS, True),
        "budget": dict.fromkeys(GATE.BUDGET_KEYS, 0),
        "probe1_replay": {
            "fresh_clone_passed": True,
            "clone_removed": True,
            "target_pytest_passed": 59,
            "target_reproduce_passed": True,
            "target_mirror_files": 57,
            "target_mirror_identical": True,
            "squash_clone_passed": True,
            "tamper_cases": 30,
            "tamper_rejected": 30,
            "tamper_bypasses": 0,
            "tamper_records": [
                {"case": f"tamper_case_{i:02d}", "bypassed": False} for i in range(30)
            ],
        },
        "probe2_likelihood": {
            "max_chi2_abs_diff": 1e-6,
            "max_aic_abs_diff": 1e-6,
            "max_bic_abs_diff": 1e-6,
            "desy5_bg_ci_dchi2_vs_lcdm": -10.00725,
            "desy5_joint_ci_dchi2_vs_lcdm": -3.65271,
            "desy5_joint_min_dchi2_vs_cpl": 11.94323,
            "desy5_joint_max_dchi2_vs_cpl": 13.97149,
            "desy5_pp_joint_dbic_min": 3.87185,
            "desy5_pp_joint_dbic_max": 7.03883,
            "all_joint_dbic_vs_lcdm_min": 2.28734,
            "c3_unboxed_scanned": True,
            "c3_unboxed_beta_min_tested": -2.0,
            "c3_unboxed_desy5_joint_best_beta": -0.65,
            "c3_unboxed_desy5_joint_dchi2_vs_boxed": -0.25,
            "c3_unboxed_physical_ok": True,
            "c3_unboxed_material_improvement": False,
            "c2p_fitted": True,
            "c2p_desy5_joint_dchi2_vs_cpl": 9.5,
            "c2p_pp_joint_dchi2_vs_cpl": 3.2,
            "c2p_union3_joint_dchi2_vs_cpl": 7.8,
            "c2p_desy5_joint_dbic_vs_lcdm": 8.0,
            "c2p_physical_ok": True,
            "c2p_closes_desy5_cpl_gap": False,
        },
        "probe3_perturbations": {
            "independent_newtonian_max_constraint": 7.0e-9,
            "synchronous_vs_newtonian_max_rel_diff": 1.0e-7,
            "target_vs_independent_phi_max_rel_diff": 1.0e-7,
            "doom_analytic_exponent": 194.969,
            "doom_finite_k_exponent": 194.215,
            "doom_metric_log_gain": 65.914,
            "doom_flipped_sign_log_gain": -0.378,
            "rsd_fsigma8_min": 0.3842,
            "rsd_fsigma8_max": 0.4842,
            "rsd_chi2_min": 5.987,
            "rsd_chi2_max": 6.175,
            "rsd_max_abs_diff_vs_target": 1.0e-6,
            "isw_ratio_min": 0.9237,
            "isw_ratio_max": 0.9807,
            "isw_ratio_max_abs_diff_vs_target": 1.0e-6,
            "momentum_transfer_tested": True,
            "neutrino_shear_tested": True,
            "radiation_coupling_tested": True,
            "neutrino_shear_max_isw_rel_shift": 0.002,
            "momentum_transfer_max_fs8_rel_shift": 0.002,
            "cold_interior_tau_crit_max": 0.535,
            "nongeodesic_or_shear_scope_note": False,
        },
        "probe4_formal": {
            "lean_version": "4.36.0",
            "target_lean_theorems": 28,
            "target_lean_mutations_killed": 28,
            "target_lean_nat_only_gap": False,
            "audit_lean_theorems": 24,
            "audit_lean_mutations_killed": 24,
            "audit_lean_axioms": 0,
            "audit_lean_imports": 0,
            "audit_lean_sorries": 0,
            "audit_lean_warnings": 0,
            "gigalean_pins_checked": 5,
            "gigalean_pins_verified": 5,
        },
        "probe5_repro": {
            "counterfactuals": dict.fromkeys(GATE.COUNTERFACTUAL_KEYS, GATE.TARGET_VERDICT),
            "audit_gate_controls_passed": True,
            "figures_count": 2,
            "figures_arial_vector_only": True,
            "figures_png_300dpi": True,
            "triple_replay_passed": True,
            "portability_clone_passed": True,
        },
        "amendments": dict.fromkeys(GATE.AMENDMENT_KEYS, False),
        "evidence_sha256": "0" * 64,
    }


def test_verdict_zero_import_ast():
    source = (ROOT / "verdict.py").read_text()
    tree = ast.parse(source, filename="verdict.py")
    forbidden_names = {
        "eval", "exec", "__import__", "open", "globals", "locals",
        "compile", "getattr", "setattr", "delattr", "breakpoint",
    }
    for node in ast.walk(tree):
        assert not isinstance(node, (ast.Import, ast.ImportFrom))
        if isinstance(node, ast.Name):
            assert node.id not in forbidden_names


def test_confirmed_baseline():
    res = GATE.classify(clean_evidence(), load_design())
    assert res == {"verdict": "CONFIRMED", "reason": "all_checks_confirmed", "details": []}
    assert GATE.classify_label(clean_evidence(), load_design()) == "CONFIRMED"


def test_amended_branches():
    d = load_design()

    e1 = clean_evidence()
    e1["probe1_replay"]["tamper_rejected"] = 29
    e1["probe1_replay"]["tamper_bypasses"] = 1
    e1["probe1_replay"]["tamper_records"][0]["bypassed"] = True
    e1["amendments"]["verifier_hardening_gap"] = True
    r1 = GATE.classify(e1, d)
    assert r1["verdict"] == "AMENDED" and r1["reason"] == "audit_amendment"
    assert r1["details"] == ["verifier_hardening_gap"]

    e2 = clean_evidence()
    e2["probe2_likelihood"]["c3_unboxed_desy5_joint_dchi2_vs_boxed"] = -2.5
    e2["probe2_likelihood"]["c3_unboxed_material_improvement"] = True
    e2["amendments"]["c3_unboxed_box_truncation"] = True
    r2 = GATE.classify(e2, d)
    assert r2["verdict"] == "AMENDED" and "c3_unboxed_box_truncation" in r2["details"]

    e3 = clean_evidence()
    e3["probe2_likelihood"]["c2p_desy5_joint_dchi2_vs_cpl"] = 4.2
    e3["probe2_likelihood"]["c2p_closes_desy5_cpl_gap"] = True
    e3["amendments"]["c2p_closes_cpl_gap"] = True
    r3 = GATE.classify(e3, d)
    assert r3["verdict"] == "AMENDED" and "c2p_closes_cpl_gap" in r3["details"]

    e4 = clean_evidence()
    e4["probe3_perturbations"]["neutrino_shear_max_isw_rel_shift"] = 0.03
    e4["probe3_perturbations"]["nongeodesic_or_shear_scope_note"] = True
    e4["amendments"]["perturbation_closure_scope"] = True
    r4 = GATE.classify(e4, d)
    assert r4["verdict"] == "AMENDED" and "perturbation_closure_scope" in r4["details"]

    e5 = clean_evidence()
    e5["probe4_formal"]["target_lean_nat_only_gap"] = True
    e5["amendments"]["target_lean_signed_scope_gap"] = True
    r5 = GATE.classify(e5, d)
    assert r5["verdict"] == "AMENDED" and "target_lean_signed_scope_gap" in r5["details"]


@pytest.mark.parametrize(
    "path,value",
    [
        (("probe1_replay", "fresh_clone_passed"), False),
        (("probe1_replay", "target_pytest_passed"), 58),
        (("probe1_replay", "target_mirror_files"), 56),
        (("probe2_likelihood", "max_chi2_abs_diff"), 0.05),
        (("probe2_likelihood", "desy5_bg_ci_dchi2_vs_lcdm"), -8.0),
        (("probe2_likelihood", "desy5_joint_ci_dchi2_vs_lcdm"), -1.0),
        (("probe2_likelihood", "desy5_joint_min_dchi2_vs_cpl"), 5.0),
        (("probe2_likelihood", "c3_unboxed_beta_min_tested"), -1.0),
        (("probe2_likelihood", "c2p_fitted"), False),
        (("probe3_perturbations", "independent_newtonian_max_constraint"), 1e-4),
        (("probe3_perturbations", "synchronous_vs_newtonian_max_rel_diff"), 1e-2),
        (("probe3_perturbations", "doom_finite_k_exponent"), 120.0),
        (("probe3_perturbations", "rsd_max_abs_diff_vs_target"), 1e-2),
        (("probe3_perturbations", "isw_ratio_max_abs_diff_vs_target"), 1e-2),
        (("probe4_formal", "target_lean_mutations_killed"), 27),
        (("probe4_formal", "gigalean_pins_verified"), 4),
        (("probe5_repro", "counterfactuals", "F0_archived_replay"), "CONCEPT_C_OBSTRUCTED"),
        (("probe5_repro", "counterfactuals", "F3_combined_independent"), "CONCEPT_C_VIABLE_NO_FIFTH_FORCE"),
    ],
)
def test_core_refutation(path, value):
    e = deepcopy(clean_evidence())
    node = e
    for part in path[:-1]:
        node = node[part]
    node[path[-1]] = value
    res = GATE.classify(e, load_design())
    assert res["verdict"] == "REFUTED" and res["reason"] == "core_refutation"


@pytest.mark.parametrize(
    "path,value",
    [
        (("schema",), True),
        (("schema",), 2),
        (("baseline",), "0" * 40),
        (("evidence_sha256",), "g" * 64),
        (("custody", "regulators_distinct"), False),
        (("custody", "zero_import_verdict"), 1),
        (("budget", "vbm_writes"), 1),
        (("budget", "paid_usd"), False),
        (("probe1_replay", "tamper_cases"), 29),
        (("probe1_replay", "tamper_rejected"), 29),
        (("probe2_likelihood", "max_chi2_abs_diff"), float("nan")),
        (("probe2_likelihood", "max_chi2_abs_diff"), -1e-6),
        (("probe2_likelihood", "c3_unboxed_material_improvement"), True),
        (("probe2_likelihood", "c2p_closes_desy5_cpl_gap"), True),
        (("probe3_perturbations", "independent_newtonian_max_constraint"), float("inf")),
        (("probe3_perturbations", "nongeodesic_or_shear_scope_note"), True),
        (("probe4_formal", "lean_version"), "4.35.0"),
        (("probe4_formal", "audit_lean_theorems"), 23),
        (("probe4_formal", "audit_lean_mutations_killed"), 23),
        (("probe4_formal", "audit_lean_axioms"), 1),
        (("probe4_formal", "audit_lean_warnings"), 1),
        (("probe5_repro", "figures_count"), 1),
        (("probe5_repro", "triple_replay_passed"), False),
        (("amendments", "verifier_hardening_gap"), True),
    ],
)
def test_invalid_evidence_fails_closed(path, value):
    e = deepcopy(clean_evidence())
    node = e
    for part in path[:-1]:
        node = node[part]
    node[path[-1]] = value
    res = GATE.classify(e, load_design())
    assert res["verdict"] == "REFUTED" and res["reason"] == "invalid_evidence"


def test_design_tamper_fails_closed():
    d1 = load_design()
    d1["budget"]["paid_usd"] = False
    assert GATE.classify(clean_evidence(), d1)["reason"] == "invalid_evidence"

    d2 = load_design()
    d2["thresholds"]["max_chi2_abs_diff"] = 1.0
    assert GATE.classify(clean_evidence(), d2)["reason"] == "invalid_evidence"

    d3 = load_design()
    d3["extra_key"] = 0
    assert GATE.classify(clean_evidence(), d3)["reason"] == "invalid_evidence"


def test_task0_hygiene():
    reserved = bytes((111, 114, 120))
    private_markers = tuple(
        b"/" + seg + b"/" for seg in (b"users", b"home", b"tmp", b"private", b"volumes")
    )
    for rel in GATE.FROZEN_FILES:
        raw = (ROOT / rel).read_bytes()
        low = raw.lower()
        assert reserved not in low, rel
        assert not any(m in low for m in private_markers), rel
        text = raw.decode("ascii")
        assert "\u2013" not in text and "\u2014" not in text, rel
        assert re.search(r"(?<![.\d])(?:\d{1,3}\.){3}\d{1,3}(?![.\d])", text) is None, rel
