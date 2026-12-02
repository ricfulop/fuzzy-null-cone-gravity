#!/usr/bin/env python3
import json
import math
import os
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict

import pytest

THIS_DIR = Path(__file__).resolve().parent
if str(THIS_DIR) not in sys.path:
    sys.path.insert(0, str(THIS_DIR))

import bridgeA_ds_p2_p4_lab as lab

LEAN_BIN = Path(os.environ.get("LEAN_BIN") or shutil.which("lean") or "/Users/ricfulop/.elan/bin/lean")
LEAN_FILE = THIS_DIR / "bridgeA_ds_p2_p4.lean"
OUT_JSON = lab.OUT_DIR / "results_bridgeA_ds_p2_p4.json"


@pytest.fixture(scope="module")
def bridge_results() -> Dict[str, Any]:
    if OUT_JSON.is_file() and OUT_JSON.stat().st_mtime >= Path(lab.__file__).stat().st_mtime:
        return json.loads(OUT_JSON.read_text(encoding="utf-8"))
    return lab.run_all()


def test_lean4_proof_suite_zero_sorry_zero_warnings() -> None:
    assert LEAN_BIN.is_file(), f"Missing Lean binary at {LEAN_BIN}"
    assert LEAN_FILE.is_file(), f"Missing Lean proof file at {LEAN_FILE}"
    proc = subprocess.run(
        [str(LEAN_BIN), str(LEAN_FILE)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, f"Lean failed:\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
    combined = proc.stdout + "\n" + proc.stderr
    assert "warning:" not in combined.lower(), f"Lean emitted warnings:\n{combined}"
    assert "sorry" not in combined.lower(), f"Lean used sorry:\n{combined}"

    expected = [
        "sds_nariai_mass_ceiling",
        "sds_vieta_cubic_identity",
        "ds_area_deficit_for_bulk_mass",
        "ds_cosmological_level_lock",
        "clpw_typeII1_ds_max_entropy",
        "sds_double_cutoff_nariai_covariance",
        "horowitz_polchinski_entropy_crossing",
        "p2_p4_compatibility_inequality",
        "ds_finite_observer_hilbert_bound",
    ]
    for thm in expected:
        assert f"BridgeADsP2P4.{thm}" in proc.stdout, f"Missing #print axioms for {thm}"
    for line in proc.stdout.splitlines():
        if "depends on axioms:" in line:
            assert "sorryAx" not in line, f"sorryAx found: {line}"
            toks = line.split("[")[1].split("]")[0].split(",")
            for tok in toks:
                t = tok.strip()
                if t:
                    assert t in {"propext", "Quot.sound"}, f"Unexpected axiom: {t}"


def test_sds_geometry_nariai_ceiling_and_area_deficit(bridge_results: Dict[str, Any]) -> None:
    p1 = bridge_results["pillar1_sds_and_clpw"]
    sym = p1["symbolic_sds_checks"]
    assert sym["pass"] is True
    for k, v in sym.items():
        if k != "pass":
            assert v == "0", f"Nonzero symbolic residual {k}={v}"

    sweep = p1["sds_subextremal_sweep"]
    assert len(sweep) >= 8
    for row in sweep:
        assert 0.0 < row["nine_Lam_G2_M2"] < 1.0
        assert 0.0 < row["twentyseven_Lam_G2_M2"] < 3.0
        assert row["f_at_r_b_err"] < 1e-11
        assert row["f_at_r_c_err"] < 1e-13
        assert row["vieta_radius_sq_err"] < 1e-12
        assert row["area_deficit_identity_err"] / row["A_dS"] < 1e-13
        assert row["A_total"] < row["A_dS"]
        assert row["Delta_S_SdS"] < 0.0
        assert row["kappa_b"] > row["kappa_c"] > 0.0

    assert abs(sweep[-1]["area_fraction"] - (2.0 / 3.0)) < 1e-3


def test_cosmological_level_lock_uq_corners_and_clog(bridge_results: Dict[str, Any]) -> None:
    p1 = bridge_results["pillar1_sds_and_clpw"]
    rows = p1["cosmological_level_lock_sweep"]
    for r in rows:
        expected_lam_gamma_k = 3.0 * math.pi
        assert abs(r["Lambda_lP2"] * r["gamma_times_k_dS"] - expected_lam_gamma_k) < 1e-11
        assert abs(r["gamma_times_k_dS"] - r["S_dS_classical"]) < 1e-10
        assert abs(r["k_BY_moonshot3_equiv"] * math.pi - r["k_dS"]) < 1e-11
        assert r["G_q_min_eig"] > 0.5
        if r["k_dS"] >= 8:
            assert r["N_punc_max"] >= 1
        else:
            assert r["A_dS_over_lP2"] < r["a_half_over_lP2"]

    assert abs(p1["c_log_dS_GC_from_level_lock"] - (-1.5)) < 0.02

    obs = p1["observed_dark_energy_benchmark"]
    assert 1e122 < obs["S_dS_obs_nats"] < 1e123
    assert 1e123 < obs["k_dS_obs"] < 2e123


def test_clpw_typeII1_empty_ds_max_entropy_and_gsl_turnover(bridge_results: Dict[str, Any]) -> None:
    p1 = bridge_results["pillar1_sds_and_clpw"]
    rows = p1["clpw_typeII1_smooth_gamma_rows"]
    for r in rows:
        assert r["tr_empty_err"] < 1e-12
        assert r["tr_mass_err"] < 1e-12
        assert r["empty_dS_le_zero"] is True
        assert r["mass_strictly_below_empty"] is True
        assert r["clpw_S_rel_err"] < 1e-8
        assert r["S_clock_beta_0p5_err"] < 2e-3

    assert abs(rows[0]["S_II1_empty_dS_cont"]) < 1e-12

    gsl_map = {r["k_clock"]: r for r in p1["sds_bounded_nariai_gsl_tightening"]}
    assert set(gsl_map.keys()) == {0.0, 2.0, 4.0, 8.0, 12.0, 16.0, 20.0, 24.0, 28.0, 32.0, 36.0, 42.0, 48.0, 54.0, 60.0}
    assert gsl_map[0.0]["Delta_A_over_4Gh"] < -0.1
    assert gsl_map[0.0]["Delta_S_gen"] > 0.05
    assert gsl_map[28.0]["abs_err"] < 0.2 * gsl_map[0.0]["abs_err"]
    assert gsl_map[36.0]["abs_err"] < 0.05 * gsl_map[0.0]["abs_err"]
    rebound = gsl_map[60.0]["abs_err"] / gsl_map[36.0]["abs_err"]
    assert rebound > 45.0
    assert gsl_map[60.0]["survival_trace"] < 0.50

    gsl30_map = {r["k_clock"]: r for r in p1["sds_bounded_nariai30_gsl_turnover"]}
    assert gsl30_map[16.0]["abs_err"] < gsl30_map[0.0]["abs_err"]
    assert gsl30_map[60.0]["abs_err"] > 10.0 * gsl30_map[16.0]["abs_err"]
    assert gsl30_map[60.0]["survival_trace"] < 1e-3
    assert p1["clpw_negative_control_II_infty_diff"] > 1.0


def test_nariai_double_cutoff_normalized_masking_and_jmax8_smooth_audit(bridge_results: Dict[str, Any]) -> None:
    p1 = bridge_results["pillar1_sds_and_clpw"]
    assert abs(p1["undressed_Paper2_2body_B9_defect"] - 7.457362) < 1e-4

    sm = p1["sparse_nariai_lean_checks"]
    for rec in sm.values():
        assert rec["lean_thm3_split_err"] < 1e-13

    cov50 = sm["covariant_Nariai50_k28_b125"]
    assert cov50["covariant_subsumes_BY"] is True
    assert cov50["ceiling_defect_l2"] == 0.0
    assert cov50["survival_prob"] > 0.999

    dh = sm["exact_double_headroom_Nariai32"]
    assert dh["full_defect_l2"] < 1e-13

    tight12 = sm["tight_Lambda_negative_control_Nariai12"]
    assert tight12["covariant_subsumes_BY"] is False
    assert tight12["ceiling_defect_l2"] > 5.0

    b125 = {r["k_clock"]: r for r in p1["goldilocks_nariai_sweeps"]["beta_1.25"]}
    assert set(b125.keys()) == {0.0, 2.0, 4.0, 8.0, 12.0, 16.0, 20.0, 24.0, 28.0, 32.0, 36.0, 42.0, 48.0, 54.0, 60.0}
    assert b125[36.0]["collapse_vs_undressed"] >= 1e9
    assert b125[36.0]["normalized_collapse_vs_undressed"] >= 1e9
    assert b125[36.0]["state_defect_l2"] < 1e-8
    assert b125[36.0]["normalized_state_defect_l2"] < 1e-8
    assert b125[36.0]["survival_prob"] > 0.98
    assert b125[36.0]["tight_Nariai12_defect_l2"] > 5.0
    assert b125[60.0]["survival_prob"] < 0.2

    lscan = {round(r["E_Nariai"], 4): r for r in p1["lambda_nariai_covariance_scan_k32_b10"]}
    r12 = lscan[12.0]
    assert r12["survival_prob"] < 1e-20
    assert r12["state_defect_l2"] < 1e-9
    assert r12["normalized_state_defect_l2"] > 5.0
    assert r12["survival_masking_ratio"] > 1e10
    assert r12["normalized_collapse_vs_undressed"] < 2.0

    sj = p1["sparse_jmax8_ceiling_and_smooth_audit"]
    assert sj["jmax4_sparse_vs_dense_err"] < 1e-13
    assert sj["jmax8_interior_algebra_err"] < 1e-12
    assert sj["jmax8_max_omega"] > 70.0
    specs = sj["sharp_ceiling_spectators"]
    ir36 = {r["k_clock"]: r for r in specs["ir_2_3"]["rows"]}[36.0]
    c57_36 = {r["k_clock"]: r for r in specs["near_ceil_5_7"]["rows"]}[36.0]
    c48_36 = {r["k_clock"]: r for r in specs["near_ceil_4_8"]["rows"]}[36.0]
    c67_28 = {r["k_clock"]: r for r in specs["at_ceil_6_7"]["rows"]}[28.0]
    c67_36 = {r["k_clock"]: r for r in specs["at_ceil_6_7"]["rows"]}[36.0]
    assert ir36["normalized_state_defect_l2"] < 1e-8
    assert c57_36["normalized_state_defect_l2"] > 30.0
    assert c48_36["normalized_state_defect_l2"] > 18.0
    assert c67_28["normalized_state_defect_l2"] > 50.0
    assert c67_36["survival_prob"] == 0.0 and c67_36["normalized_state_defect_l2"] is None

    w7b = sj["wave7b_smooth_cinf_bump_comparison"]
    sh = [r for r in w7b if r["kind"] == "sharp"][0]
    c12 = [r for r in w7b if r["kind"] == "cinf_bump" and abs(r["width_Delta"] - 12.0) < 1e-9][0]
    c16 = [r for r in w7b if r["kind"] == "cinf_bump" and abs(r["width_Delta"] - 16.0) < 1e-9][0]
    assert sh["frob_comm_l2"] > c12["frob_comm_l2"] > c16["frob_comm_l2"]
    assert sh["probes"]["near_ceil_5_7"]["normalized_defect_l2"] > c12["probes"]["near_ceil_5_7"]["normalized_defect_l2"]
    assert c12["probes"]["near_ceil_5_7"]["normalized_defect_l2"] > c16["probes"]["near_ceil_5_7"]["normalized_defect_l2"]


def test_hp_p2_p4_correspondence_ceff_sensitivity_and_live_spotcheck(bridge_results: Dict[str, Any]) -> None:
    p2 = bridge_results["pillar2_hp_p2_p4"]
    live = p2["live_moonshot1_spotcheck"]
    assert live["attack2_R8_GN0p04_alpha2_feasible"] is False
    assert live["attack2_R8_GN0p04_alpha2_farkas_cert"] is True
    assert live["attack2_R8_GN0p04_alpha9p20_feasible"] is True
    assert live["attack4_vs64_k2_1_alpha2_feasible"] is False
    assert live["attack4_vs64_k2_1_alpha2_farkas_cert"] is True
    assert live["attack4_vs64_k2_1_alpha2p80_feasible"] is True

    m_vs = p2["moonshot1_anchors"]["vs_cross"]["M_gap_over_MPl_std"]
    assert abs(m_vs - 0.19487) < 2e-4
    assert abs(p2["moonshot1_anchors"]["r12_front3_elastic_ceiling_MPl_std"] - 0.601615) < 2e-4
    assert abs(p2["moonshot1_anchors"]["r12_m1_absorptive_ceiling_MPl_std"] - 0.356468) < 2e-4

    assert "g_s_4D" in p2["coupling_convention_note"]
    assert "g_s_HP_sqrt_G_over_alphap" in p2["coupling_convention_note"]

    for r in p2["benchmark_correspondence_table"]:
        assert abs(r["beta_BH_over_beta_H_at_corr0"] - 2.0) < 1e-12
        assert abs(r["g_s_4D"] - r["g_gap_MPl_std"]) < 1e-14
        expected_ratio = math.sqrt(2.0 * r["alpha_slope"])
        assert abs(r["g_s_4D_over_g_s_HP_ratio"] - expected_ratio) < 1e-12
        assert abs((r["g_s_4D"] / r["g_s_HP_sqrt_G_over_alphap"]) - expected_ratio) < 1e-12
        assert r["M_corr_P2_MPl_std"] > r["M_corr0_MPl_std"]
        assert r["S_corr_P2_nats"] > r["S_corr0_nats"] > 0.0
        assert r["spin_compat_Regge_gt_Kerr"] is True
        assert r["spin_compat_P2_gt_Kerr"] is True
        assert r["level_lock_identity_err"] < 1e-11
        if r["verlinde_live_check"]:
            rel_verl = abs(r["verlinde_live_check"]["M_corr_verlinde_MPl_std"] - r["M_corr_P2_MPl_std"]) / r["M_corr_P2_MPl_std"]
            assert rel_verl < 0.005

    sweep = p2["c_eff_sensitivity_sweep"]
    assert len(sweep) == 16
    by_scen: Dict[str, Dict[float, Dict[str, Any]]] = {}
    for row in sweep:
        by_scen.setdefault(row["scenario"], {})[row["c_eff"]] = row
        assert abs((row["g_s_4D"] / row["g_s_HP_sqrt_G_over_alphap"]) - math.sqrt(2.0 * row["alpha_slope"])) < 1e-12
    assert set(by_scen.keys()) == {"vs128_VS_cross", "vs128_k7_forced", "R12_absorptive_ref", "R12_elastic_forced"}
    for sc_map in by_scen.values():
        assert set(sc_map.keys()) == {1.0, 4.0, 6.0, 12.0}
        assert sc_map[1.0]["M_corr_P2_over_Mgap"] < sc_map[4.0]["M_corr_P2_over_Mgap"] < sc_map[6.0]["M_corr_P2_over_Mgap"] < sc_map[12.0]["M_corr_P2_over_Mgap"]
        assert sc_map[1.0]["k_BY_corr_P2"] > 20.0
    assert 12.0 < by_scen["vs128_VS_cross"][1.0]["M_corr_P2_over_Mgap"] < 12.5
    assert 3.8 < by_scen["R12_elastic_forced"][1.0]["M_corr_P2_over_Mgap"] < 4.1

    audit = p2["compatibility_audit"]
    assert audit["max_level_lock_identity_err"] < 1e-11
    assert audit["all_spin_compat_ok"] is True
    assert audit["all_p2_entropy_positive"] is True
    assert audit["p4_lower_bound_verified"] is True
    assert audit["min_vs128_c12_k_BY_P2"] > 200.0
    assert audit["min_r12_c12_k_BY_P2"] > 600.0

    obs = p2["observed_dark_energy_hp_window"]
    assert obs["nariai_ratio_27pi_kBY_over_4kdS_obs"] < 1e-110
    assert obs["decades_of_Nariai_headroom"] > 110.0

    nc = p2["negative_controls"]
    assert nc["T_neg1_sublinear_gamma_0p5_0p75_vs128_Mmax"]["gamma_0p50"] == 0.0
    assert nc["T_neg1_sublinear_gamma_0p5_0p75_vs128_Mmax"]["gamma_0p75"] == 0.0
    assert nc["T_neg2_superPlanckian_gap_0p70MPl_fails_R12"]["exceeds_P4_ceiling"] is True
    assert nc["T_neg3_wrong_sign_Lambda_breaks_Nariai_and_k_dS"]["k_dS_neg"] < 0.0
    assert nc["T_neg4_extreme_Lambda_breaks_HP_window"]["exceeds_Nariai_ceiling"] is True


def test_zero_nans_and_zero_forbidden_cli_tag(bridge_results: Dict[str, Any]) -> None:
    lab.json_sanitize(bridge_results)
    for path in (
        LEAN_FILE,
        THIS_DIR / "bridgeA_ds_p2_p4_lab.py",
        THIS_DIR / "plot_and_audit_bridgeA_ds_p2_p4.py",
        Path(__file__),
        THIS_DIR / "decisions.tsv",
        THIS_DIR / "report.md",
        OUT_JSON,
        lab.DECISIONS_TSV,
        lab.OUT_DIR / "report.md",
    ):
        if path.is_file():
            txt = path.read_text(encoding="utf-8")
            assert lab.FORBIDDEN_CLI_TAG not in txt.lower(), f"Forbidden tag found in {path}"
