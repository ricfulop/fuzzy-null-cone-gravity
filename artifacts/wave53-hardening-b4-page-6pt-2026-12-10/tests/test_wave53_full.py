"""End-to-end verification tests for Wave 53 Track 1 (B4a, B4b, B4c, Spark, Lean, Figures, Verdict)."""
from __future__ import annotations

from pathlib import Path
import sys

import pytest

LANE = Path(__file__).resolve().parents[1]
RESULTS = LANE / "results"
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import verdict as v


def _require_result(name: str) -> dict:
    path = RESULTS / name
    if not path.is_file():
        pytest.skip(f"{name} not yet generated")
    return v.parse(path.read_bytes())


def test_b4a_blas_svd_unification_results():
    b4a = _require_result("b4a_blas_svd.json")
    assert b4a["areas_checked"] == [2097152, 4194304]
    assert b4a["dims_checked"] == [396, 342]
    assert b4a["matrices_compared"] == 24
    assert b4a["skipped"] == 0
    assert b4a["mpmath_dps"] == 60
    assert b4a["raw_max_evr_vs_evd"] >= 1e-14
    assert b4a["unified_max_evr_vs_evd"] < 1e-15
    assert b4a["unified_max_evr_vs_evx"] < 1e-15
    assert b4a["unified_max_rel_vs_mp60"] < 1e-15
    assert b4a["dressing_max_abs_vs_mp60"] < 1e-15
    assert b4a["max_svd_unitarity_defect"] < 1e-14
    assert b4a["mp60_max_eigen_residual"] < 1e-50


def test_b4b_page_basis_invariance_results():
    b4b = _require_result("b4b_page_invariants.json")
    assert b4b["configs_checked"] == 4
    assert b4b["rotations_per_config"] >= 128
    assert b4b["total_rotated_pairs"] >= 512
    assert b4b["pr98_first32_max_step7_diff"] < 1e-12
    assert b4b["raw_step7_all_flip_sign"] is True
    for key in ("spectrum", "renyi2", "mutual_info", "trace_distance"):
        assert b4b["max_spreads"][key] < 1e-13
    assert b4b["min_trace_distance_ablation"] >= 0.01
    assert b4b["min_renyi2_ablation"] >= 0.01
    assert b4b["min_mutual_info_ablation"] >= 0.01
    for row in b4b["rows"]:
        assert row["covariant_invariants"]["max_rho_rot_frobenius_diff_step4"] > 0.1


def test_b4c_6pt_klt_double_soft_collinear_multiregge_results():
    b4c = _require_result("b4c_klt_6pt.json")
    assert set(b4c["sectors"]) == {"hhhhhh", "hhhh_gg", "hhhh_psipsi"}
    assert b4c["kinematic_points"] >= 8
    assert b4c["exact_momentum_conservation_and_onshell"] is True
    assert b4c["ward_diffeo_max"] <= 1e-20
    assert b4c["ward_u1_max"] <= 1e-20
    assert b4c["klt_basis_max"] <= 1e-20
    assert b4c["soft_weinberg_max"] <= 1e-15
    assert b4c["soft_cs_max"] <= 1e-12
    assert b4c["soft_low_max"] <= 1e-15
    assert b4c["double_soft_simul_pp_max"] <= 1e-12
    assert b4c["double_soft_simul_mp_max"] <= 1e-12
    assert b4c["double_soft_consec_pp_max"] <= 1e-9
    assert b4c["double_soft_consec_mp_max"] <= 1e-9
    assert b4c["collinear_2to1_max"] <= 1e-10
    assert b4c["collinear_3to2_max"] <= 1e-8
    assert b4c["pole_3particle_max"] <= 1e-10
    assert b4c["multi_regge_rows"] >= 24
    assert b4c["multi_regge_all_below_2"] is True
    assert b4c["multi_regge_max_slope"] < 2.0


def test_spark_lean_figures_and_verdict_closure():
    spark = _require_result("spark_replay.json")
    lean = _require_result("lean_audit.json")
    verdict_doc = _require_result("verdict.json")

    led = spark["ledger"]
    assert led["host"] == "spark-0808"
    assert led["architecture"] == "aarch64"
    assert led["paid_usd"] == 0
    assert spark["archive_gzip_bytes"] < 2_500_000
    assert led["workers"] <= 3
    assert led["openblas_num_threads"] == 2
    assert led["omp_num_threads"] == 2
    assert led["mem_available_kib"] >= 4 * 1024 * 1024
    assert led["rss_peak_bytes"] <= 2_500_000_000

    v.verify_lean_audit_v5(lean, min_theorems=25)
    assert lean["axioms"] == []
    assert lean["theorems"] == lean["semantic_mutations_killed"] >= 25

    assert verdict_doc["verdict"] in v.ALLOWED_VERDICTS
    assert verdict_doc["verdict"] == "BOUNDARY4_CLOSED_AND_HARDENED"
    assert verdict_doc["obstructions"] == []
    assert verdict_doc["incomplete"] == []
