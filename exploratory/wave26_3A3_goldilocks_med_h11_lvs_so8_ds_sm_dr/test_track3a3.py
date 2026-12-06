"""Comprehensive verification test suite for Wave 26 Track W26-3A3 (Gates G1-G5, V1-V2, Hygiene)."""

from __future__ import annotations

import hashlib
from pathlib import Path
from typing import Any

from verdict import compute_verdict, load_gate, strict_json_loads

HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"
FIG_DIR = HERE / "figures"
HANDOFF_PATH = HERE / "wave26_3A3_handoff.json"

FROZEN_SHA256 = {
    "design_gate.json": "61a85d14b01847d3c23174a66087813f26b11fd2382bc79f6065483f1e01f18b",
    "verdict.py": "d843cded5b46dd11139bf026b622eae2f3a76e5a13ed9d1156dc45913faf4e59",
    "test_gate.py": "7cbfe286953cb66b4af46fc3df8f900c59b76d4d029bae595f81714e7dbf76d5",
}


def _load_json(path: Path) -> dict[str, Any]:
    return strict_json_loads(path.read_text(encoding="utf-8"))


def test_frozen_task0_files_byte_identical() -> None:
    for rel, expected in FROZEN_SHA256.items():
        digest = hashlib.sha256((HERE / rel).read_bytes()).hexdigest()
        assert digest == expected, f"Frozen Task-0 file changed: {rel}"


def test_g1_geometry_tadpole_and_weierstrass_wall() -> None:
    g1 = _load_json(RESULTS_DIR / "g1_geometry_tadpole.json")
    assert g1["grade"] == "PASS_TADPOLE_AND_GEOMETRY_HEADROOM"
    s = g1["corpus_summary"]
    assert s["models_audited"] == 25
    assert s["all_favorable"] is True
    assert s["all_strict_kahler_interior_verified"] is True
    assert s["g1_whitney_L_ge_168_and_chihat_le_m46_count"] == 10
    assert s["g1_so8_diag_dp0_and_o3_ge_2_count"] == 4
    assert s["g1_local_so8_only_L_ge_168_and_chihat_le_m46_count"] == 0
    assert s["max_L_local_with_chihat_le_m46"] == 152.0
    assert s["max_L_whitney_with_chihat_le_m46"] == 1554.0
    assert s["weierstrass_maxO7_chihat_ge_0_count"] == 8
    assert s["diagonal_dp2_to_dp5_count_in_corpus"] == 0

    # Verify (11, 491) exact reproduction of 2204.13115 Sec. 5 (504 / 6664) and chi_hat = 0
    m11 = next(m for m in g1["models"] if m["model_id"] == "KS_11_491_p0_maxO7")
    assert m11["chi"] == -960
    assert m11["involution"]["chi_hat_int"] == 0
    assert m11["involution"]["l_cov_local_so8_float"] == 504.0
    assert m11["involution"]["l_cov_whitney_float"] == 6664.0
    assert m11["involution"]["hrr_chi_hat_identity_exact"] is True


def test_g2_cmp_safe_so8_ds_and_axion_flatness() -> None:
    g2 = _load_json(RESULTS_DIR / "g2_lvs_so8_ds_hessian.json")
    assert g2["grade"] == "PASS_CMP_SAFE_ADS_OR_AXION_FLAT_ONLY"
    assert g2["cmp_safe_so8_ds_saxion_pass_count"] == 4
    assert g2["full_real_hessian_ds_pass_count"] == 0
    assert g2["bulk_axion_exact_zero_mode_universal"] is True
    assert g2["weierstrass_chihat_ge_0_no_lvs_count"] == 8

    for mid in g2["cmp_safe_so8_ds_saxion_pass_ids"]:
        m = next(x for x in g2["models"] if x["model_id"] == mid)
        ds = m["sugra_120digit"]["ds_uplifted_minimum"]
        assert ds["converged"] is True
        assert ds["V_tot_planck4"] > 0.0
        assert ds["cmp_safe_V_window"] is True
        assert ds["cmp_safe_m_phi_gt_30TeV"] is True
        assert ds["t_min_str"] > 1.0
        assert ds["all_saxions_strictly_positive"] is True
        assert ds["blowup_axion_strictly_positive"] is True
        assert ds["bulk_axion_exact_zero_mode"] is True
        assert m["e3_vs_so8_same_gs_comparison"]["E3_cmp_safe"] is False
        assert m["e3_vs_so8_same_gs_comparison"]["E3_log10_V_einstein"] > 20.0
        assert m["ds_uplift_and_tadpole_bounds"]["clears_ghsv_plus_tadpole_conjecture_via_whitney"] is True
        assert m["ds_uplift_and_tadpole_bounds"]["clears_ghsv_w26_via_local_so8_only"] is False
        assert m["multi_modulus_6x6_hessian_audit"]["all_3_saxions_strictly_positive"] is True
        assert m["multi_modulus_6x6_hessian_audit"]["exact_zero_axion_modes_in_6x6_sector"] == 2


def test_g3_four_fold_chiral_sm_wall() -> None:
    g3 = _load_json(RESULTS_DIR / "g3_chiral_sm_wall.json")
    assert g3["grade"] == "OBSTRUCTED_SM_SAME_CY3_WALL"
    assert g3["g3_pass_count"] == 0
    assert g3["joint_g1_g2ads_g3_survivors"] == 0
    assert g3["joint_g1_g2ds_g3_survivors"] == 0
    s = g3["four_fold_obstruction_summary"]
    assert s["wall_3a_hodge_index_diagonal_rank_1_proof"]["all_dp0_through_dp8_verified"] is True
    assert s["wall_3b_diagonal_dp2_to_dp5_in_25_corpus"] == 0
    assert s["wall_3b_diagonal_dp2_to_dp5_in_325_ks_scan"] == 0
    assert s["wall_3c_nondiag_dp_rank_ge_6_audited"] == 10
    assert s["wall_3c_nondiag_dp_rank_ge_6_clean_contractions"] == 0
    assert s["wall_3c_max_h11_minus_in_corpus"] == 3
    assert s["wall_3c_all_4_g1_g2_survivors_have_h11_minus_0"] is True
    assert s["wall_3d_all_4_g1_g2_survivors_blocked_by_jain_2610_28730"] is True
    assert len(s["wall_3d_flagship_whitney_split_drops"]) == 4
    assert all(d["falls_below_ghsv_167p84"] for d in s["wall_3d_flagship_whitney_split_drops"])
    assert "KS_22_133_p3_ndP8_r7" in s["wall_3e_freed_witten_all_rigid_fail_ids"]


def test_g4_multi_axion_hydra_and_g5_link4_scoring() -> None:
    g4 = _load_json(RESULTS_DIR / "g4_g5_dark_radiation_link4.json")
    assert g4["g4_grade"] == "EXCLUDED_DNEFF_ABOVE_0P17"
    assert g4["g5_grade"] == "UNRESOLVED_OR_OPEN_FAIL_CLOSED"
    assert g4["gate_5_credit"] == "OPEN"
    assert g4["fabricated_proxy_spectrum_used"] is False
    assert g4["joint_g1_g2ds_g3_g4_survivors"] == 0

    h = g4["multi_axion_hydra_theorem_summary"]
    assert h["split_susy_n_a_0_dneff_g106p75"] < 0.17
    assert h["split_susy_n_a_0_dneff_g86p25"] < 0.17
    assert h["split_susy_n_a_1_dneff_g106p75"] > 0.17
    assert h["split_susy_n_a_1_dneff_g86p25"] > 0.17
    assert h["split_susy_n_a_2_dneff_g228p75"] > 0.17
    assert h["flagship_min_n_extra_axions"] == 4
    assert h["flagship_max_n_extra_axions"] == 7
    assert len(h["flagship_dr_table"]) == 4
    for row in h["flagship_dr_table"]:
        assert row["mssm_Z1_g106p75"] > 4.6
        assert row["split_Z1_min_g106p75"] > 0.42
        assert row["split_Z1_min_g228p75"] > 0.33
        assert row["nonseq_d7_g1_g106p75"] > 1.48

    l4 = g4["link4_corpus_summary"]
    assert l4["models_scored"] == 25
    assert l4["strict_fail_closed_survives_day0_count"] == 0
    assert l4["canonical_Z1_flagship_excluded_count"] == 4
    assert "KS_7_175_p2_mid_E3" in l4["short_range_gravity_lee2020_excluded_ids"]


def test_v1a_crosscheck_and_v1b_lean_certificate() -> None:
    v1a = _load_json(RESULTS_DIR / "v1a_independent_crosscheck.json")
    assert v1a["grade"] == "PASS"
    assert v1a["max_exact_rel_err"] <= 1e-9
    assert v1a["check_1_symbolic_sugra_noscale"]["noscale_identity_verified"] is True
    assert v1a["check_2_flagship_sugra_and_hessian"]["flagship_models_checked"] == 4
    assert v1a["check_3_geometry_hrr_whitney"]["smooth_involutions_verified"] == 24
    assert v1a["check_3_geometry_hrr_whitney"]["exact_rational_mismatches"] == 0
    assert v1a["check_4_hodge_index_and_hydra_symbolic"]["all_hydra_entries_verified"] is True

    v1b = _load_json(RESULTS_DIR / "v1b_lean_status.json")
    assert v1b["grade"] == "PASS"
    assert "4.36.0" in v1b["lean_version"]
    assert v1b["clean_compile_zero_warnings"] is True
    assert all(v == 0 for v in v1b["source_hygiene_zero_counts"].values())
    assert v1b["forbidden_axioms_found"] == []
    assert v1b["exported_theorems_count"] >= 15
    assert v1b["live_mutations_rejected"] == v1b["live_mutations_tested"]
    assert v1b["live_mutations_rejected"] >= 6


def test_handoff_dynamic_verdict_and_hygiene() -> None:
    gate = load_gate()
    ho = _load_json(HANDOFF_PATH)
    recomputed = compute_verdict(ho["grades"], ho["invariants"], gate)
    assert ho["verdict"] == recomputed["verdict"]
    assert ho["verdict"] == "SCOPED_OBSTRUCTION_MED_H11_GOLDILOCKS_WALL"
    assert ho["link3_full_pass_claimed"] is False
    assert ho["link4_day0_pass_claimed"] is False
    assert ho["gate_5_credit"] == "OPEN"
    assert ho["invariants"]["fabricated_proxy_spectrum_used"] is False
    assert ho["invariants"]["remote_spend_usd"] == 0
    assert ho["invariants"]["tracked_runs_count"] == 0
    assert ho["invariants"]["max_cpu_threads_used"] == 1

    # Hygiene scan across entire track directory (zero banned 3-letter token, zero hardcoded home paths)
    banned = chr(111) + chr(114) + chr(120)
    forbidden_prefix = "/Users" + "/"
    for p in HERE.rglob("*"):
        if not p.is_file() or "__pycache__" in p.parts or ".pytest_cache" in p.parts:
            continue
        if p.suffix in {".py", ".json", ".lean", ".md", ".tsv"}:
            raw = p.read_text(encoding="utf-8")
            assert banned not in raw.lower(), f"Banned token in {p.relative_to(HERE)}"
            assert forbidden_prefix not in raw, f"Hardcoded user path in {p.relative_to(HERE)}"

    # Verify 300-dpi Arial PNG + PDF figures exist and have valid headers
    for stem in ("fig1_med_h11_tadpole_chihat_landscape", "fig2_so8_cmp_sm_wall_and_dneff_hydra"):
        png_bytes = (FIG_DIR / f"{stem}.png").read_bytes()
        pdf_bytes = (FIG_DIR / f"{stem}.pdf").read_bytes()
        assert png_bytes.startswith(b"\x89PNG\r\n\x1a\n")
        assert pdf_bytes.startswith(b"%PDF-")
        assert b"Arial" in pdf_bytes
