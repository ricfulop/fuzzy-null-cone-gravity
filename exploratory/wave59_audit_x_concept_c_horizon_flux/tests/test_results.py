"""Post-audit verification tests for Wave 59 Track 1A receipts, counterfactuals, AST isolation, and figures."""
from hashlib import sha256
import json
from pathlib import Path
import struct
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
FIGURES = ROOT / "figures"

sys.path.insert(0, str(ROOT))
import reproduce as repro
import verdict as gate


def load(name):
    return repro.load_strict_json(RESULTS / name)


def test_frozen_files_match_pinned_sha256():
    for rel, expected in repro.FROZEN_SHA256.items():
        actual = sha256((ROOT / rel).read_bytes()).hexdigest()
        assert actual == expected, rel


def test_ast_zero_import_and_solver_isolation():
    assert repro.check_ast_boundaries() is True


def test_verdict_matches_evidence_deterministically():
    design = repro.load_strict_json(ROOT / "design_gate.json")
    ev = load("evidence.json")
    ver = load("verdict.json")
    txt = (RESULTS / "verdict.txt").read_text().strip()
    out = gate.classify(ev, design)
    assert out == ver
    assert out["verdict"] == txt == "AMENDED"
    assert out["reason"] == "audit_amendment"
    assert set(out["details"]) == {
        "c2p_closes_cpl_gap",
        "c3_unboxed_box_truncation",
        "perturbation_closure_scope",
        "target_lean_signed_scope_gap",
        "verifier_hardening_gap",
    }


def test_probe1_replay_and_tamper_battery():
    p1 = load("probe1.json")
    assert p1["clone"]["fresh_clone_passed"] is True
    assert p1["clone"]["squash_clone_passed"] is True
    assert p1["clone"]["clone_removed"] is True
    assert p1["clone"]["target_pytest_passed"] == 59
    assert p1["clone"]["target_mirror_files"] == 57
    assert p1["clone"]["target_mirror_identical"] is True
    assert p1["tamper"]["tamper_cases"] >= 30
    assert p1["tamper"]["tamper_rejected"] + p1["tamper"]["tamper_bypasses"] == p1["tamper"]["tamper_cases"]
    assert p1["tamper"]["tamper_bypasses"] > 0


def test_probe2_parity_unboxed_c3_and_c2p():
    p2 = load("probe2.json")
    r = p2["rebuilt"]
    assert r["max_chi2_abs_diff"] < 1e-4
    assert r["max_aic_abs_diff"] < 1e-4
    assert r["max_bic_abs_diff"] < 1e-4
    assert -10.02 <= r["desy5_bg_ci_dchi2_vs_lcdm"] <= -9.99
    assert -3.67 <= r["desy5_joint_ci_dchi2_vs_lcdm"] <= -3.64
    assert 11.90 <= r["desy5_joint_min_dchi2_vs_cpl"] <= 12.00
    assert 13.93 <= r["desy5_joint_max_dchi2_vs_cpl"] <= 14.02
    assert 3.85 <= r["desy5_pp_joint_dbic_min"] <= 3.90
    assert 7.01 <= r["desy5_pp_joint_dbic_max"] <= 7.06
    assert r["all_joint_dbic_vs_lcdm_min"] > 2.0

    # Unboxed C-III improves DESY5 without hitting a positivity/GSL wall.
    u2 = p2["stress_2a_unboxed_c3"]["best"]["DESY5"]["unboxed_2p0"]
    assert u2["dchi2_vs_boxed"] < -1.0
    assert u2["physics"]["physical_ok"] is True
    assert u2["physics"]["rho_c_min"] > 0.0
    assert u2["physics"]["gsl_min"] > 0.0

    # Covariant 2-parameter C-2P closes DESY5 & Union3 gaps and beats CPL on PantheonPlus.
    c2p_d5 = p2["stress_2b_covariant_c2p"]["DESY5"]["joint"]
    c2p_pp = p2["stress_2b_covariant_c2p"]["PantheonPlus"]["joint"]
    c2p_u3 = p2["stress_2b_covariant_c2p"]["Union3"]["joint"]
    assert abs(c2p_d5["dchi2_vs_cpl"]) < 0.5
    assert c2p_d5["dbic_vs_lcdm"] < 0.0
    assert c2p_pp["dchi2_vs_cpl"] < 0.0
    assert abs(c2p_u3["dchi2_vs_cpl"]) < 0.5
    assert c2p_u3["dbic_vs_lcdm"] < -3.0
    for row in (c2p_d5, c2p_pp, c2p_u3):
        assert row["physics"]["physical_ok"] is True


def test_probe3_gauge_invariance_doom_rsd_isw_and_c2p_stability():
    p3 = load("probe3.json")
    s = p3["summary"]
    assert s["independent_newtonian_max_constraint"] < 1e-8
    assert s["independent_synchronous_max_constraint"] < 1e-10
    assert s["synchronous_vs_newtonian_max_rel_diff"] < 1e-7
    assert s["target_vs_independent_phi_max_rel_diff"] < 1e-9
    assert 194.9 <= s["doom_analytic_exponent"] <= 195.0
    assert 194.0 <= s["doom_finite_k_exponent"] <= 194.5
    assert s["doom_metric_log_gain"] > 65.0
    assert s["doom_flipped_sign_log_gain"] < 0.0
    assert s["rsd_max_abs_diff_vs_target"] < 1e-10
    assert s["isw_ratio_max_abs_diff_vs_target"] < 1e-10
    assert s["neutrino_shear_max_isw_rel_shift"] > 0.05
    assert s["momentum_transfer_max_fs8_rel_shift"] < 1e-4
    assert 0.50 <= s["cold_interior_tau_crit_max"] <= 0.55
    for sample in ("DESY5", "PantheonPlus", "Union3"):
        c2p_p = p3["c2p_perturbations"][sample]
        assert c2p_p["stable"] is True
        assert c2p_p["newtonian_constraint"] < 1e-8
        assert c2p_p["gauge_rel_diff_Phi"] < 1e-8


def test_probe4_formal_and_pins():
    p4 = load("probe4.json")
    assert p4["lean_version"] == "4.36.0"
    assert p4["target_lean"]["theorems"] == 28
    assert p4["target_lean"]["mutations_killed"] == 28
    assert p4["target_lean_nat_only_gap"] is True
    assert p4["audit_lean"]["theorems"] >= 24
    assert p4["audit_lean"]["mutations_killed"] == p4["audit_lean"]["theorems"]
    assert p4["audit_lean"]["axioms"] == 0
    assert p4["audit_lean"]["imports"] == 0
    assert p4["audit_lean"]["sorries"] == 0
    assert p4["audit_lean"]["warnings"] == 0
    assert p4["pins"]["checked"] == 5
    assert p4["pins"]["verified"] == 5
    assert p4["pins"]["vbm_writes"] == 0


def test_probe5_counterfactuals_and_figures_and_hygiene():
    cf = load("counterfactuals.json")
    for k, v in cf["target_verdict_counterfactuals"].items():
        assert v == "CONCEPT_C_PARTIALLY_VIABLE", k
    assert cf["F4_unboxed_c3_target_gate_response"] == "CONCEPT_C_OBSTRUCTED"
    assert cf["audit_gate_controls"]["G0_measured"]["verdict"] == "AMENDED"
    assert cf["audit_gate_controls"]["G1_clean_confirmed"]["verdict"] == "CONFIRMED"
    assert cf["audit_gate_controls"]["G2_gauge_refuted"]["verdict"] == "REFUTED"
    assert cf["audit_gate_controls"]["G3_budget_invalid"]["verdict"] == "REFUTED"

    for stem in ("likelihood_unboxed_c2p", "perturbations_gauge_stress"):
        pdf = FIGURES / f"{stem}.pdf"
        svg = FIGURES / f"{stem}.svg"
        png = FIGURES / f"{stem}.png"
        assert pdf.is_file() and svg.is_file() and png.is_file()
        fonts = subprocess.check_output(["pdffonts", str(pdf)], text=True).splitlines()[2:]
        assert fonts and all("Arial" in r and " yes " in r for r in fonts)
        imgs = subprocess.check_output(["pdfimages", "-list", str(pdf)], text=True).splitlines()[2:]
        assert not imgs
        assert "<image" not in svg.read_text() and "Arial" in svg.read_text()
        raw_png = png.read_bytes()
        at = raw_png.index(b"pHYs") + 4
        dx, dy, unit = struct.unpack(">IIB", raw_png[at : at + 9])
        assert unit == 1 and round(dx * 0.0254) == 300 and round(dy * 0.0254) == 300

    assert repro.check_hygiene(ROOT) is True
