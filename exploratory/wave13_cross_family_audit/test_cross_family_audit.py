#!/usr/bin/env python3
"""Regression tests for the Wave 13 cross-family audit findings (lead-auditor scope).

Each test pins one audit finding so that a future fix flips it visibly. The tests whose names
contain ``finding`` assert that a defect is still present today; a fix to the audited Wave 12 /
Gate 0 code should flip them, and the test should then be updated in the same change.

Run from this folder:
    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 \
    ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 python3 -m pytest -q test_cross_family_audit.py

Set W13_AUDIT_LEAN=1 to also run the live Lean mutation test on a reduced certificate file (~60 s).
"""

from __future__ import annotations

import json
import math
import os
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pytest

import audit_probes as ap

HERE = Path(__file__).resolve().parent
P2 = ap.P2_DIR
M2D_JSON = json.loads((P2 / "module2d_results.json").read_text(encoding="utf-8"))


# ----------------------------------------------------------------------------------------------
# Fixtures
# ----------------------------------------------------------------------------------------------
@pytest.fixture(scope="module")
def regen():
    return ap._regen_gate0()


@pytest.fixture(scope="module")
def r8_wave10():
    lam = ap.pc.gn_mgap2_4d(ap.pc.G_S_BENCHMARK, ap.pc.V6_BENCHMARK)
    sd = ap.m2c._build_ir_smeared_system(R=8)
    v, fl, _, _ = ap.m2d._build_ir_rhs_and_floors(sd, "SM_plus_GR", ap.pc.M_GAP_BENCHMARK_GEV, ap.pc.M_Z_GEV, lam)
    return sd, v, fl, lam


# ----------------------------------------------------------------------------------------------
# Gate 0: Lean Farkas verifier
# ----------------------------------------------------------------------------------------------
def test_soundness_file_compiles_without_sorry_or_custom_axioms():
    r = ap.run_lean(ap.SOUND_LEAN)
    assert r["returncode"] == 0, r["first_error"]
    assert r["n_warning"] == 0 and not r["has_sorry"]
    std = {"propext", "Classical.choice", "Quot.sound"}
    for line in r["axiom_lines"]:
        if "depends on axioms" in line:
            used = {a.strip(" ,[]") for a in line.split("[", 1)[1].split(",")}
            assert used <= std, line


def test_finding_certificate_file_is_not_linked_to_soundness_theorems():
    link = ap.probe_g0_lean_linkage()
    assert link["cert_imports"] == []  # pure core: no import of the soundness module
    assert not link["cert_mentions_Wave13Farkas_namespace"]
    assert link["cert_theorems_stating_False_or_negation"] == []  # no Lean statement of infeasibility
    assert link["full_theorem_is_conjunction_of_bool_eq_true"]
    assert link["soundness_master_takes_pairing_identity_as_hypothesis"]
    assert not link["soundness_master_theorem_mentions_matrix_A_or_rhs_b"]
    assert not link["soundness_ball_lemmas_used_in_cert_file"]


def test_gate0_regeneration_is_bit_exact_and_literals_consistent(regen):
    lc = ap.probe_g0_literal_consistency(regen)
    assert lc["A_Z_mismatched_entries"] == 0
    assert regen["bs_Z"] == 754951104400042 > 0
    for name, c in lc["cases"].items():
        assert c["y_matches_regenerated"] and c["b_matches_regenerated"], name
        assert c["yL1_equals_sum_abs_y"], name
        assert c["scalar_indices_cover_0_to_n_sc_once"] and c["psd_column_mapping_ok"], name
        assert c["n_scalar_tuple_mismatches"] == 0 and c["n_psd_tuple_mismatches"] == 0, name
        assert c["as_Z_matches"] and c["bs_Z_matches"], name
        assert c["cap_rhs_constant_matches_recomputed"] and c["b_margin_matches_recomputed"], name
        assert c["wRob_offset_equals_yL1"], name
        assert c["eft_soc_relative_margin"] > 1e-3, name  # far above the 1e-16 rounding of bs_Z


def test_lean_certificates_are_sound_end_to_end_on_raw_float64_system(regen):
    ex = ap.probe_g0_raw_exact(regen)
    assert ex["neg_im_m"]["certified_infeasible"] and ex["neg_im_m"]["n_fail"] == 0
    assert ex["neg_overshoot"]["certified_infeasible"] and ex["neg_overshoot"]["n_fail"] == 0
    assert ex["neg_overshoot"]["rel_margin"] > 0.01


def test_finding_ball_radius_undercovers_b_pre_rounding_but_slack_absorbs_it(regen):
    rgap = ap.probe_g0_rounding_gaps(regen)
    assert rgap["max_abs_err_units"]["A_pre"] <= 1  # A_pre literals are inside the 1-unit ball
    assert rgap["max_abs_err_units"]["col_sc"] > 1 and rgap["max_abs_err_units"]["a_s"] > 1
    for name, c in rgap["cases"].items():
        assert c["max_abs_err_units_b_pre"] > 1e4, name  # |b_pre| ~ 1e5..1e6 after whitening by s_min ~ 7.7e-6
        assert c["b_gap_actual_over_allocated"] > 100, name
        assert not c["allocation_covers_actual_errors"], name  # finding: the stated rounding argument is wrong
        assert c["actual_slack_covers_actual_errors"], name  # ...but every Lean check still has room to spare
        assert c["b_slack_over_actual_gap"] > 1e6, name


def test_plus_v_pole_control_is_exactly_feasible_so_no_certificate_can_exist(regen):
    pc_ = ap.probe_g0_positive_control(regen)
    assert pc_["structural_decoupling_of_M04_rows"]
    assert pc_["exact_witness_feasible"] and pc_["exact_residual_max_abs"] == 0.0
    assert pc_["dual_cert_attempt"].startswith("AssertionError")


@pytest.mark.skipif(os.environ.get("W13_AUDIT_LEAN") != "1", reason="set W13_AUDIT_LEAN=1 for live Lean mutation runs")
def test_finding_lean_accepts_zero_robustness_radius_but_rejects_plus_v_pole():
    with tempfile.TemporaryDirectory(prefix="w13audit_t_") as td:
        mut = ap.probe_g0_lean_mutations(Path(td))
    assert mut["baseline_reduced"]["accepted"]
    assert not mut["plus_v_pole_rhs_same_y"]["accepted"]
    assert mut["zero_ball_radius"]["accepted"]  # finding: radius is a trusted literal
    assert mut["understated_yL1_div_1000"]["accepted"]


def test_recorded_lean_results_if_present():
    p = HERE / "audit_probe_results.json"
    if not p.exists():
        pytest.skip("full probe results not generated yet")
    d = json.loads(p.read_text(encoding="utf-8"))
    cc = d["g0_lean_compile"]["certificates"]
    assert cc["returncode"] == 0 and cc["n_warning"] == 0 and not cc["has_sorry"]
    assert any("does not depend on any axioms" in ln for ln in cc["axiom_lines"])
    mut = d["g0_lean_mutations"]
    for k, v in mut["expected"].items():
        assert mut[k]["accepted"] is v, k


# ----------------------------------------------------------------------------------------------
# Gate 0: dataset hub
# ----------------------------------------------------------------------------------------------
def test_datasets_sha_tamper_missing_and_finding_des_covsys_indefinite():
    if not ap.dl.get_cache_root().exists():
        pytest.skip("observational dataset cache not available")
    with tempfile.TemporaryDirectory(prefix="w13audit_d_") as td:
        ds = ap.probe_datasets(Path(td))
    assert ds["sha256_match"] == ds["size_match"] == ds["n_files"] == 27
    assert ds["tamper_one_byte"].startswith("detected")
    assert ds["missing_file"].startswith("detected")
    me = ds["min_eig"]
    for k in ("desi_dr2", "desi_dr1", "sdss_dr12_fs", "pantheon_plus_stat_sys", "des_sn5yr_covsys_plus_diag_muerr2"):
        assert me[k] > 0, k
    # finding: the matrix returned as cov_sys by load_desy5_sn is not positive definite
    assert me["des_sn5yr_covsys_only"] < 0 and ds["des_covsys_n_negative_eigs"] > 100
    assert not ds["desi_dr1_has_loader"]


# ----------------------------------------------------------------------------------------------
# Wave 12 Pillar 2 SDP
# ----------------------------------------------------------------------------------------------
def test_finding_box_test_false_positive_inside_reported_r8_noj0_box(r8_wave10):
    sd, v, _, lam = r8_wave10
    box = M2D_JSON["loop_shifted_string_compatibility"]["bounds_R8_noj0"]
    for g0, g2 in ((0.05, 3.70), (10.5, 0.01)):
        assert box["g0_min"] <= g0 <= box["g0_max"] and box["g2_min"] <= g2 <= box["g2_max"]
        assert ap.eft_problem(sd, v, lam, "no_j0", {"g0": g0, "g2": g2, "a3": 0.0})["status"] == "PrimalInfeasible"


def test_finding_string_point_is_outside_r8_noj0_cross_section(r8_wave10):
    sd, v, _, lam = r8_wave10
    name, g0, g2 = ap.STRING_POINTS[0]
    hi = ap.eft_problem(sd, v, lam, "no_j0", {"g0": g0, "a3": ap.A3_STRING}, ("g2", +1))
    assert hi["status"] in ("Solved", "AlmostSolved")
    assert hi["value"] < g2 / 1.2, (name, hi["value"], g2)  # at least 20 % above the true slice maximum
    box = M2D_JSON["loop_shifted_string_compatibility"]["bounds_R8_noj0"]
    assert g2 < box["g2_max"]  # ...although the module2d bounding box admits it


def test_finding_exact_farkas_certificate_excludes_string_point(r8_wave10):
    sd, v, _, lam = r8_wave10
    _, g0, g2 = ap.STRING_POINTS[0]
    r = ap.eft_problem(sd, v, lam, "no_j0", {"g0": g0, "g2": g2, "a3": ap.A3_STRING}, None, 1e-12, return_cert=True)
    assert r["status"] == "PrimalInfeasible"
    assert r["exact"]["certified_infeasible"] and r["exact"]["n_fail"] == 0
    assert r["exact"]["rel_margin"] > 0.5


def test_finding_module2b_benchmark_point_is_exactly_excluded_from_r8_noj0_island(r8_wave10):
    # Wave 12 (Pillar 2 report line 5) says the module2b benchmark (VS tree + genus-1 shifts at g_s = 0.4711,
    # g0 = 3.6442, g2 = 2.2388) is inside the R = 8 no_j0 g2 <= 3.7932 ceiling. That 1D statement is true; the
    # point is nevertheless outside the island itself, with an exact-rational Farkas certificate.
    sd, v, _, lam = r8_wave10
    g1 = next(r for r in M2D_JSON["genus1_moduli_and_L36"]["geometries"] if r["config"] == "Wave10_aniso_v6_3")["converged_L36"]
    gs = ap.pc.G_S_BENCHMARK
    g0 = ap.pc.VS_TREE_G0 + 2 * math.pi * g1["I_0"] * gs * gs
    g2 = ap.pc.VS_TREE_G2 + 2 * math.pi * g1["I_E2"] * gs * gs
    assert abs(g0 - 3.6442) < 1e-3 and abs(g2 - 2.2388) < 1e-3
    assert g2 < 3.7932  # inside the 1D ceiling Wave 12 tests against
    r = ap.eft_problem(sd, v, lam, "no_j0", {"g0": g0, "g2": g2, "a3": 0.0}, None, 1e-12, return_cert=True)
    assert r["status"] == "PrimalInfeasible"
    assert r["exact"]["certified_infeasible"] and r["exact"]["n_fail"] == 0


def test_finding_string_point_stays_outside_on_4x_refined_grid(r8_wave10):
    sd1, _, _, lam = r8_wave10
    sd4 = ap.build_dense_system(8, 4)
    v4, _, _, _ = ap.m2d._build_ir_rhs_and_floors(sd4, "SM_plus_GR", ap.pc.M_GAP_BENCHMARK_GEV, ap.pc.M_Z_GEV, lam)
    _, g0, g2 = ap.STRING_POINTS[0]
    hi4 = ap.eft_problem(sd4, v4, lam, "no_j0", {"g0": g0, "a3": ap.A3_STRING}, ("g2", +1))
    assert hi4["status"] in ("Solved", "AlmostSolved")
    assert 1.55 < hi4["value"] < g2 / 1.25  # refinement raises the slice maximum (inner approximation) but not to g2


def test_finding_string_point_excluded_at_r10_even_with_module2d_truncation():
    lam = ap.pc.gn_mgap2_4d(ap.pc.G_S_BENCHMARK, ap.pc.V6_BENCHMARK)
    s10 = ap.m2c._build_ir_smeared_system(R=10)
    v10, _, _, _ = ap.m2d._build_ir_rhs_and_floors(s10, "SM_plus_GR", ap.pc.M_GAP_BENCHMARK_GEV, ap.pc.M_Z_GEV, lam)
    _, g0, g2 = ap.STRING_POINTS[0]
    r = ap.eft_problem(s10, v10, lam, "no_j0", {"g0": g0, "g2": g2, "a3": ap.A3_STRING}, None, 3e-5, return_cert=True)
    assert r["rank"] == 39 and r["status"] == "PrimalInfeasible"
    assert r["exact"]["certified_infeasible"] and r["exact"]["n_fail"] == 0


def test_finding_r10_bounds_exceed_nested_r8_bounds():
    nest = ap.probe_p2s_nesting()
    assert nest["row_space_nesting_rel_residual"] < 1e-12  # R=8 rows lie in the R=10 row space
    assert nest["n_violations"] >= 10  # ...yet many recorded R=10 upper bounds exceed R=8


def test_finding_r10_svd_truncation_changes_bridge_b_bound_by_more_than_3pct():
    sw = ap.m2c._build_ir_smeared_system(R=10)
    m_bb = 1.80e18
    lam = (m_bb / ap.pc.M_PL_GEV) ** 2
    v, fl, _, _ = ap.m2d._build_ir_rhs_and_floors(sw, "SM_plus_GR", m_bb, ap.pc.M_Z_GEV, lam)
    r39 = ap.m2d._solve_rescaled_sdp(sw, v, 0, True, lam, "std", fl, 3e-5, True, None)
    r46 = ap.m2d._solve_rescaled_sdp(sw, v, 0, True, lam, "std", fl, 1e-12, True, 0.0)
    assert r39["svd_rows_kept"] == 39 and r46["svd_rows_kept"] == 46
    assert r39["obj_phys"] / r46["obj_phys"] - 1 > 0.03


# ----------------------------------------------------------------------------------------------
# Hygiene and delegated pillar outputs
# ----------------------------------------------------------------------------------------------
def test_audit_outputs_are_strict_json_and_free_of_banned_token():
    files = sorted(HERE.rglob("*.json"))
    assert files, "no JSON outputs found"
    for p in files:
        raw = p.read_text(encoding="utf-8")
        json.loads(raw, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(f"{p.name}: {c}")))
    for p in HERE.rglob("*"):
        if p.is_file() and p.suffix in (".py", ".json", ".md", ".tsv", ".lean"):
            assert ap.BANNED not in p.read_text(encoding="utf-8").lower(), p.name


def test_audit_branch_touches_only_audit_folder():
    repo = ap.REPO
    base = "c47be51"
    tracked = subprocess.run(["git", "-C", str(repo), "diff", "--name-only", f"{base}..HEAD"], capture_output=True, text=True, check=True).stdout.split()
    untracked = subprocess.run(["git", "-C", str(repo), "status", "--porcelain", "--untracked-files=all"], capture_output=True, text=True, check=True).stdout.splitlines()
    paths = tracked + [ln[3:] for ln in untracked]
    outside = [p for p in paths if not p.startswith("exploratory/wave13_cross_family_audit/")]
    assert outside == [], outside


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__, "-q"]))
