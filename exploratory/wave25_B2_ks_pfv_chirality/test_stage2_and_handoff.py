"""Stage 2 chiral quiver, Lean 4.36.0, Arial-only figure, and every-field handoff tamper tests."""

from __future__ import annotations

import copy
import json
import subprocess
from fractions import Fraction
from pathlib import Path
from typing import Any

import pytest

from chiral_quiver import (
    build_dp0_mukai_system,
    build_dp1_mukai_system,
    build_f0_mukai_system,
    build_local_quiver_catalog,
    mukai_fi_screen,
)
from verdict import overall_verdict, quiver_row_grade

ROOT = Path(__file__).resolve().parent
PDFFONTS_BIN = Path("/opt/homebrew/bin/pdffonts")


def _validate_handoff_consistency(handoff: dict[str, Any], s1: dict[str, Any], s2: dict[str, Any]) -> None:
    """Strict cross-file validator catching ANY tampered headline field in b2_handoff.json."""
    from hashlib import sha256

    actual_gate_sha = sha256((ROOT / "design_gate.json").read_bytes()).hexdigest()
    actual_s1_sha = sha256((ROOT / "stage1_pfv_results.json").read_bytes()).hexdigest()
    actual_s2_sha = sha256((ROOT / "stage2_chiral_results.json").read_bytes()).hexdigest()

    assert handoff["schema_version"] == "wave25_B2_handoff_v2"
    assert handoff["lane"] == "B2"
    assert handoff["design_gate_sha256"] == s1["design_gate_sha256"] == actual_gate_sha
    assert handoff["stage1_results_sha256"] == s2["stage1_results_sha256"] == actual_s1_sha
    assert handoff["stage2_results_sha256"] == actual_s2_sha

    verdicts = overall_verdict(
        s1["controls"]["grades"],
        s1["polytopes"],
        s2["evaluated_rows"],
        expected_cohort_count=s1["expected_cohort_count"],
    )
    assert handoff["controls_grade"] == verdicts["controls_grade"]
    assert handoff["stage1_verdict"] == verdicts["stage1_verdict"]
    assert handoff["stage2_verdict"] == verdicts["stage2_verdict"]
    assert handoff["overall_verdict"] == verdicts["overall_verdict"]
    assert handoff["orientifold_flux_lattice_status"] == "COVERING_BENCHMARK_CONDITIONAL"

    assert handoff["polytopes_scanned_count"] == s1["polytopes_scanned_count"]
    assert handoff["polytopes_with_pfv_count"] == s1["polytopes_with_pfv_count"]
    assert handoff["total_certified_pfv_count"] == s1["total_certified_pfv_count"]
    assert handoff["stage2_pass_row_count"] == s2["summary_counts"]["pass_rows"]
    assert handoff["stage2_open_row_count"] == s2["summary_counts"]["open_rows"]
    assert handoff["stage2_fail_row_count"] == s2["summary_counts"]["fail_rows"]
    completed_count = sum(
        1 for p in s1["polytopes"] if p.get("scan_status") == "COMPLETE"
    )
    expected_complete = (
        completed_count == int(s1["expected_cohort_count"])
        and len(s1["polytopes"]) == int(s1["expected_cohort_count"])
        and int(s1["expected_cohort_count"]) > 0
    )
    assert expected_complete is True
    assert handoff["cohort_complete"] == s2["cohort_complete"] == expected_complete
    assert handoff["cohort_scope"] == s2["cohort_scope"] == "bounded_h21_slice_scan_max_8_per_slice"
    assert handoff["stage2_evaluation_scope"] == s2["stage2_evaluation_scope"]
    assert handoff["stored_unique_pfv_witnesses_checked"] == s2["summary_counts"]["stored_unique_pfv_witnesses_checked"] == 80
    assert (
        handoff["stored_unique_pfv_witnesses_passing_SU7xSO3_margin"]
        == s2["summary_counts"]["stored_unique_pfv_witnesses_passing_SU7xSO3_margin"]
    )
    assert handoff["all_even_su7xso3_survivor_polytopes"] == s2["summary_counts"]["all_even_su7xso3_survivor_polytopes"] == 2
    assert handoff["link4_readiness_slots"] == {
        "thermal_axiverse_delta_neff": "OPEN_no_reheating_or_light_mode_census",
        "axiverse_fa_and_superradiance": "OPEN_no_stabilized_tau_a_or_Lambda_UV",
        "proton_decay_C4": "OPEN_local_GUT_unbroken",
        "short_range_gravity": "OPEN_no_stabilized_KK_scale",
    }
    b1_upd = handoff["b1_orientifold_updates"]
    assert isinstance(b1_upd, dict)
    assert isinstance(b1_upd.get("ks_h60_4_a4c5f7b3b568"), dict)
    assert isinstance(b1_upd.get("ks_h61_4_2f7f7313ad51"), dict)
    assert b1_upd["ks_h60_4_a4c5f7b3b568"]["L_true_B1_sign_flip"] == "32"
    assert b1_upd["ks_h60_4_a4c5f7b3b568"]["h21_plus_B1_sign_flip"] == 1
    assert b1_upd["ks_h60_4_a4c5f7b3b568"]["h21_minus_B1_sign_flip"] == 3
    assert b1_upd["ks_h60_4_a4c5f7b3b568"]["adjusted_all_even_net_margin_at_L32"] == "69/4"
    assert b1_upd["ks_h60_4_a4c5f7b3b568"]["moritz_eq465_lcs_status"] == "NON_LCS_psi0_projected_out"
    assert b1_upd["ks_h61_4_2f7f7313ad51"]["h11_minus_0_sign_flip_status"] == "OBSTRUCTED_all_13_hit_O5_curves"
    assert b1_upd["ks_h61_4_2f7f7313ad51"]["L_true_B1_sign_flip"] is None

    expected_ids = [
        p["id"]
        for p in sorted(
            [x for x in s1["polytopes"] if x["certified_pfv_count"] > 0],
            key=lambda x: (-x["certified_pfv_count"], x["id"]),
        )
    ]
    assert [row["id"] for row in handoff["top_polytopes_for_B1_orientifold_promotion"]] == expected_ids
    for row in handoff["top_polytopes_for_B1_orientifold_promotion"]:
        src_p = next(p for p in s1["polytopes"] if p["id"] == row["id"])
        ev = s2["all_even_sublattice_sensitivity"][row["id"]]
        assert row["h11"] == src_p["h11"]
        assert row["h21"] == src_p["h21"]
        assert row["L_benchmark"] == src_p["L_budget"]
        assert row["p2_ray_count"] == src_p["p2_ray_count"]
        assert row["certified_pfv_count"] == src_p["certified_pfv_count"]
        assert row["min_Q_PFV"] == src_p["pfv_summary"]["min_Q_PFV"]
        assert row["max_margin_L_minus_Q"] == src_p["pfv_summary"]["max_margin_L_minus_Q"]
        assert row["max_cone_margin"] == src_p["pfv_summary"]["max_cone_margin"]
        assert row["best_local_quiver_pass"] == "dP0_orient_SO3_SU7"
        expected_net = str(Fraction(src_p["L_budget"]) - Fraction(src_p["pfv_summary"]["min_Q_PFV"]) - Fraction(11, 4))
        assert row["net_margin_after_SU7xSO3"] == expected_net
        assert row["all_even_Q_PFV"] == ev["Q_PFV_all_even"]
        assert row["net_margin_all_even_after_SU7xSO3"] == ev["net_margin_all_even_after_SU7xSO3"]
        assert row["passes_SU7xSO3_all_even"] == ev["passes_SU7xSO3_all_even"]
        assert row["short_range_gravity_intake"] == {"model": "unmatched"}


def test_mukai_fi_uniqueness_and_dp0_dp1_systems() -> None:
    for n in range(9):
        sf = mukai_fi_screen(n, "sign_flip")
        assert sf["mukai_fi_admissible"] == (n <= 1)
        ex = mukai_fi_screen(n, "exchange")
        assert ex["mukai_fi_admissible"] is True

    dp0 = build_dp0_mukai_system()
    assert dp0["adjacency"] == [[0, -3, 3], [3, 0, -3], [-3, 3, 0]]
    dp1 = build_dp1_mukai_system()
    assert dp1["fi_rank"] == 2
    assert dp1["fi_det"] == "-2"

    f0 = build_f0_mukai_system()
    assert f0["adjacency"] == [[0, 2, 2, -4], [-2, 0, 0, 2], [-2, 0, 0, 2], [4, -2, -2, 0]]
    assert f0["all_entries_even"] is True
    assert f0["three_family_bifundamental_obstructed_mod2"] is True
    assert f0["fi_rank"] == 2
    assert f0["fi_det"] == "-1/2"
    assert f0["symmetric_B_field"] == ["1/2", "1/2"]
    assert f0["same_sign_antisym_family"]["SU6_x_U2"]["Q_cover_with_O7"] == "6"
    assert f0["same_sign_antisym_family"]["SU6_x_U2"]["Q_quotient_with_O7"] == "3"

    cat = {m["model_id"]: m for m in build_local_quiver_catalog()}
    assert cat["dP0_orient_SO3_SU7"]["deltaQ_local_cover"] == "11/2"
    assert cat["dP0_orient_SO3_SU7"]["deltaQ_local_quotient"] == "11/4"
    assert cat["dP0_orient_SO_SU5"]["checks_static"]["ads_runaway_free"] is False
    assert cat["dP0_exch_LR_232_flavor"]["deltaQ_local_quotient"] == "3/2"
    assert cat["dP0_exch_SM_321_no_flavor_U1_mix"]["checks_static"]["massless_hypercharge_compatible"] is False
    assert cat["dP0_orient_USp2_U3_no_flavor_U1_mix"]["checks_static"]["massless_hypercharge_compatible"] is False
    assert cat["dP1_orient_2pair_SU6xSU2"]["deltaQ_local_cover"] == "5"
    assert cat["dP1_orient_2pair_SU6xSU2"]["deltaQ_local_quotient"] == "5/2"


def test_stage2_results_and_verdicts_replay() -> None:
    s1 = json.loads((ROOT / "stage1_pfv_results.json").read_text(encoding="utf-8"))
    s2 = json.loads((ROOT / "stage2_chiral_results.json").read_text(encoding="utf-8"))
    json.dumps(s2, allow_nan=False)

    for row in s2["evaluated_rows"]:
        assert quiver_row_grade(row["checks"]) == row["grade"]

    recomputed = overall_verdict(
        s1["controls"]["grades"],
        s1["polytopes"],
        s2["evaluated_rows"],
        expected_cohort_count=s1["expected_cohort_count"],
    )
    assert recomputed == s2["verdicts"]
    assert recomputed["overall_verdict"] == "B2-PFV-CHIRAL-CANDIDATE"
    assert s2["summary_counts"]["pass_rows"] == 6
    assert s2["summary_counts"]["fail_rows"] == 36
    assert s2["summary_counts"]["open_rows"] == 18


def test_handoff_every_headline_field_tamper_detected() -> None:
    """Erratum 38 / X16A: tampering ANY serialized field in b2_handoff.json MUST fail."""
    s1 = json.loads((ROOT / "stage1_pfv_results.json").read_text(encoding="utf-8"))
    s2 = json.loads((ROOT / "stage2_chiral_results.json").read_text(encoding="utf-8"))
    handoff = json.loads((ROOT / "b2_handoff.json").read_text(encoding="utf-8"))
    json.dumps(handoff, allow_nan=False)

    # Unmodified handoff must pass
    _validate_handoff_consistency(handoff, s1, s2)

    # Every top-level scalar/dict field tamper must raise AssertionError
    for key, val in handoff.items():
        if key == "top_polytopes_for_B1_orientifold_promotion":
            continue
        mut = copy.deepcopy(handoff)
        if isinstance(val, bool):
            mut[key] = not val
        elif isinstance(val, int):
            mut[key] = val + 1
        elif isinstance(val, dict):
            first_k = next(iter(val))
            mut[key][first_k] = "TAMPERED"
        else:
            mut[key] = f"{val}_TAMPERED"
        with pytest.raises(AssertionError):
            _validate_handoff_consistency(mut, s1, s2)

    # Every nested field in the top polytope entry must also fail when tampered
    for nested_key, nval in handoff["top_polytopes_for_B1_orientifold_promotion"][0].items():
        mut = copy.deepcopy(handoff)
        if isinstance(nval, bool):
            mut["top_polytopes_for_B1_orientifold_promotion"][0][nested_key] = not nval
        elif isinstance(nval, int):
            mut["top_polytopes_for_B1_orientifold_promotion"][0][nested_key] = nval + 1
        elif isinstance(nval, dict):
            first_k = next(iter(nval))
            mut["top_polytopes_for_B1_orientifold_promotion"][0][nested_key][first_k] = "TAMPERED"
        else:
            mut["top_polytopes_for_B1_orientifold_promotion"][0][nested_key] = f"{nval}_TAMPERED"
        with pytest.raises(AssertionError):
            _validate_handoff_consistency(mut, s1, s2)

    # Tamper every top-level field (including nested b1_orientifold_updates leaves)
    for b_id, b_rec in handoff["b1_orientifold_updates"].items():
        for b_k, b_v in b_rec.items():
            if b_k in ("source_posts", "h11_minus_0_sign_flip_t", "lcs_escape_route"):
                continue
            mut_b = copy.deepcopy(handoff)
            mut_b["b1_orientifold_updates"][b_id][b_k] = "TAMPERED"
            with pytest.raises(AssertionError):
                _validate_handoff_consistency(mut_b, s1, s2)

    # Even coordinated spoofing of handoff + in-memory s1/s2 digests must fail against live disk SHA-256
    mut_h = copy.deepcopy(handoff)
    mut_s2 = copy.deepcopy(s2)
    mut_h["stage1_results_sha256"] = "0" * 64
    mut_s2["stage1_results_sha256"] = "0" * 64
    with pytest.raises(AssertionError):
        _validate_handoff_consistency(mut_h, s1, mut_s2)

    mut_h2 = copy.deepcopy(handoff)
    mut_s1 = copy.deepcopy(s1)
    mut_h2["design_gate_sha256"] = "0" * 64
    mut_s1["design_gate_sha256"] = "0" * 64
    with pytest.raises(AssertionError):
        _validate_handoff_consistency(mut_h2, mut_s1, s2)


def test_lean_status_clean_and_all_mutations_rejected() -> None:
    status = json.loads((ROOT / "lean_status.json").read_text(encoding="utf-8"))
    json.dumps(status, allow_nan=False)
    assert status["lean_version"] == "4.36.0"
    assert status["pure_init_only"] is True
    assert status["returncode"] == 0
    assert status["warnings"] == 0
    assert status["sorry_count"] == 0
    assert status["native_decide_count"] == 0
    assert status["theorem_count"] == 25
    assert status["axioms_within_allowed"] is True
    assert status["mutations_tested"] >= 16
    assert status["mutations_rejected"] == status["mutations_tested"]


def test_figure_arial_only_and_300_dpi() -> None:
    png_path = ROOT / "figures" / "b2_pfv_and_mukai_fi.png"
    pdf_path = ROOT / "figures" / "b2_pfv_and_mukai_fi.pdf"
    assert png_path.exists() and png_path.stat().st_size > 10_000
    assert pdf_path.exists() and pdf_path.stat().st_size > 5_000

    # Verify Arial-only fonts via pdffonts
    proc = subprocess.run(
        [str(PDFFONTS_BIN), str(pdf_path)],
        capture_output=True,
        text=True,
        check=True,
    )
    lines = [ln for ln in proc.stdout.splitlines()[2:] if ln.strip()]
    assert len(lines) >= 1, "No fonts detected in PDF"
    for ln in lines:
        font_raw = ln.split()[0]
        font_base = font_raw.split("+", 1)[-1]
        assert font_base in ("ArialMT", "Arial-BoldMT"), f"Disallowed PDF font: {font_raw}"

    # Verify 300 dpi PNG metadata via PNG pHYs chunk (11811 pixels/meter == 300 dpi)
    raw = png_path.read_bytes()
    idx = raw.find(b"pHYs")
    assert idx != -1, "Missing pHYs DPI chunk in PNG"
    x_ppm = int.from_bytes(raw[idx + 4 : idx + 8], "big")
    y_ppm = int.from_bytes(raw[idx + 8 : idx + 12], "big")
    unit = raw[idx + 12]
    assert unit == 1
    assert abs(x_ppm * 0.0254 - 300.0) < 1.0
    assert abs(y_ppm * 0.0254 - 300.0) < 1.0


def test_witness_N_matrices_export_replays_det_and_linear_system() -> None:
    """Close @torus #462 N-matrix replay gap: verify det(N) and N*p = K_pub on all 82 rows."""
    from hashlib import sha256
    from toric_mirror import det_q

    n_path = ROOT / "b2_witness_N_matrices.json"
    data = json.loads(n_path.read_text(encoding="utf-8"))
    json.dumps(data, allow_nan=False)
    actual_s1_sha = sha256((ROOT / "stage1_pfv_results.json").read_bytes()).hexdigest()
    assert data["stage1_results_sha256"] == actual_s1_sha
    assert data["control_count"] == 2
    assert data["stored_witness_count"] == 80
    assert len(data["rows"]) == data["total_rows"] == 82

    for row in data["rows"]:
        N = row["N_matrix"]
        M = row["M"]
        K = row["K_pub"]
        p = [Fraction(x) for x in row["p"]]
        start = 1 if row["ncf"] else 0
        p_bulk = p[start:]
        k_bulk = [Fraction(k) for k in K[start:]]
        assert int(det_q(N)) == int(row["det_N"])
        np_vec = [sum(Fraction(N[i][j]) * p_bulk[j] for j in range(len(p_bulk))) for i in range(len(p_bulk))]
        assert np_vec == k_bulk
        if start:
            assert p[0] == 0
        assert sum(Fraction(k) * pv for k, pv in zip(K, p)) == 0
        assert Fraction(-sum(m * k for m, k in zip(M, K)), 2) == Fraction(row["Q_PFV"])


def test_b1_handoff_vertex_hash_join_and_moritz_scope() -> None:
    """Verify @voxel #710 B1-alias <-> B2 vertex-hash ID preservation and Moritz Eq. 4.65 scope gating."""
    from reproduce import canonical_ks_vertex_hash_id, classify_b1_lcs_pfv_scope

    verts_59_3 = [
        [1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0],
        [-2, 0, -1, 0], [-2, -1, 0, 0], [1, 1, 1, 2], [-3, -1, -1, -2],
    ]
    verts_75_3 = [
        [1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0],
        [1, 1, 1, 2], [-4, -2, -1, 0], [-5, -3, -1, -2],
    ]
    verts_58_4 = [
        [1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [1, 1, 1, 2],
        [-3, -1, -1, -2], [-2, 0, -1, 0], [-2, -1, 0, 0], [1, 1, 1, 1],
    ]
    # Exact match to @voxel #710 verified join (order-invariant)
    assert canonical_ks_vertex_hash_id(59, 3, verts_59_3) == "ks_h59_3_167d46278021"
    assert canonical_ks_vertex_hash_id(59, 3, list(reversed(verts_59_3))) == "ks_h59_3_167d46278021"
    assert canonical_ks_vertex_hash_id(75, 3, verts_75_3) == "ks_h75_3_10e89deb4185"
    assert canonical_ks_vertex_hash_id(58, 4, verts_58_4) == "ks_h58_4_d1056aa39c59"

    # Moritz Eq. (4.65) LCS scope classification
    assert classify_b1_lcs_pfv_scope("CERTIFIED_H3_MINUS", 0, 0, 1) == "CERTIFIED_H3_MINUS_LCS_TRILAYER"
    assert classify_b1_lcs_pfv_scope("COVERING_BENCHMARK_CONDITIONAL", 0, 1, 0) == "NON_LCS_SIGN_FLIP_BENCHMARK_ONLY"
    assert classify_b1_lcs_pfv_scope("CERTIFIED_H3_MINUS", 0, 0, 0) == "NON_LCS_SIGN_FLIP_BENCHMARK_ONLY"
    assert classify_b1_lcs_pfv_scope("COVERING_BENCHMARK_CONDITIONAL", 2, 0, 0) == "CONDITIONAL_REQUIRES_SUBLATTICE_AND_LCS_CHECK"


def test_b1_v2_evaluated_certified_h3_minus_trilayers_replay() -> None:
    """Verify end-to-end B1 v2 (f8052ee9) -> B2 evaluation on KS_59_3_02 and KS_75_3_08."""
    from toric_mirror import det_q

    ev_path = ROOT / "b1_handoff_evaluated.json"
    ev = json.loads(ev_path.read_text(encoding="utf-8"))
    json.dumps(ev, allow_nan=False)
    assert ev["schema_version"] == "wave25_B2_b1_handoff_evaluated_v1"
    assert ev["evaluated_count"] == len(ev["results"]) == 9
    assert ev["certified_h3_minus_lcs_trilayer_with_pfv_count"] == 2
    assert ev["exported_certified_pfv_witness_rows_count"] == 72
    assert ev["distinct_certified_pfv_flux_tuples_count"] == 72

    by_id = {r["polytope_id"]: r for r in ev["results"]}
    # Non-LCS candidates must NEVER carry CERTIFIED_H3_MINUS_LCS_TRILAYER; strict S_type dispatch
    for pid, rec in by_id.items():
        assert rec["short_range_gravity_intake"] == {"model": "unmatched"}
        assert set(rec["short_range_gravity_intake"].keys()) == {"model"}
        mk = rec["b1_mark_key"]
        assert mk["polytope_id"] == pid and mk["b2_vertex_hash_id"] == rec["b2_vertex_hash_id"]
        assert mk["S_type"] == "dP0" and mk["o7_hits_S"] is True
        if rec.get("quiver_rows"):
            assert len(rec["quiver_rows"]) == 3
            assert all(q["S_type"] == "dP0" and q["marked_S_type"] == "dP0" for q in rec["quiver_rows"])
        if pid in ("KS_59_3_02", "KS_75_3_08"):
            assert rec["lcs_pfv_scope"] == "CERTIFIED_H3_MINUS_LCS_TRILAYER"
            assert rec["h21_plus"] == 0
            assert rec["moritz_eq465_lcs_compatible"] is True
        else:
            assert rec["lcs_pfv_scope"] == "NON_LCS_SIGN_FLIP_BENCHMARK_ONLY"
            assert rec["h21_plus"] >= 1

    # KS_59_3_02 = ks_h59_3_167d46278021: ALL 70 PFVs exported + B1 mark provenance (@voxel #831, @swift-krypton #785)
    r59 = by_id["KS_59_3_02"]
    assert r59["b2_vertex_hash_id"] == "ks_h59_3_167d46278021"
    assert r59["L_budget"] == "32"
    assert r59["neutral_condenser_rank"] == 58
    prov59 = r59["b1_mark_provenance"]
    assert isinstance(prov59["primal_fan_sha256"], str) and len(prov59["primal_fan_sha256"]) == 64
    assert prov59["target_ray"] == 5
    assert prov59["parity_t"] == [1, 1, 1, 0]
    assert prov59["o3_count"] == 13 and prov59["sum_chi_o7"] == 115
    assert prov59["e3_condenser_count"] == 47 and prov59["so8_condenser_count"] == 11
    assert r59["mirror_lattice_index"] == 2
    assert r59["mirror_torsion_free"] is False
    assert r59["certified_pfv_count"] == len(r59["all_certified_pfv_witnesses"]) == 70
    assert r59["min_Q_PFV"] == "6"
    for w in r59["all_certified_pfv_witnesses"]:
        N = w["N_matrix"]
        p_w = [Fraction(x) for x in w["p"]]
        assert int(det_q(N)) == w["det_N"]
        assert [sum(Fraction(N[i][j]) * p_w[j] for j in range(3)) for i in range(3)] == [Fraction(k) for k in w["K_pub"]]
        assert sum(Fraction(k) * pv for k, pv in zip(w["K_pub"], p_w)) == 0
        assert Fraction(-sum(m * k for m, k in zip(w["M"], w["K_pub"])), 2) == Fraction(w["Q_PFV"])
    assert r59["all_even_pfv_count"] >= 1 and r59["all_even_min_Q_PFV"] == "12"
    qsu7_59 = next(q for q in r59["quiver_rows"] if q["quiver_model_id"] == "dP0_orient_SO3_SU7")
    assert qsu7_59["grade"] == "OPEN"
    assert qsu7_59["marked_s_is_o7"] is False
    assert qsu7_59["orientifold_template_status"] == "OUT_OF_SCOPE_CASE_II_NONCOMPACT_O7_INTERSECTS_S_1210_7799_APP_A"
    assert qsu7_59["net_margin_after_local_quiver"] is None
    assert qsu7_59["reference_case_I_margin_if_s_is_o7"] == "93/4"

    # KS_75_3_08 = ks_h75_3_10e89deb4185: ALL 2 PFVs exported + B1 mark provenance
    r75 = by_id["KS_75_3_08"]
    assert r75["b2_vertex_hash_id"] == "ks_h75_3_10e89deb4185"
    assert r75["L_budget"] == "40"
    assert r75["neutral_condenser_rank"] == 74
    prov75 = r75["b1_mark_provenance"]
    assert isinstance(prov75["primal_fan_sha256"], str) and len(prov75["primal_fan_sha256"]) == 64
    assert prov75["target_ray"] == 8
    assert prov75["parity_t"] == [1, 1, 1, 0]
    assert prov75["o3_count"] == 17 and prov75["sum_chi_o7"] == 143
    assert prov75["e3_condenser_count"] == 59 and prov75["so8_condenser_count"] == 15
    assert r75["mirror_lattice_index"] == 2
    assert r75["mirror_torsion_free"] is False
    assert r75["certified_pfv_count"] == len(r75["all_certified_pfv_witnesses"]) == 2
    assert r75["min_Q_PFV"] == "36"
    for w in r75["all_certified_pfv_witnesses"]:
        N = w["N_matrix"]
        p_w = [Fraction(x) for x in w["p"]]
        assert int(det_q(N)) == w["det_N"]
        assert [sum(Fraction(N[i][j]) * p_w[j] for j in range(3)) for i in range(3)] == [Fraction(k) for k in w["K_pub"]]
    qsu7_75 = next(q for q in r75["quiver_rows"] if q["quiver_model_id"] == "dP0_orient_SO3_SU7")
    assert qsu7_75["grade"] == "OPEN"
    assert qsu7_75["marked_s_is_o7"] is False
    assert qsu7_75["orientifold_template_status"] == "OUT_OF_SCOPE_CASE_II_NONCOMPACT_O7_INTERSECTS_S_1210_7799_APP_A"
    assert qsu7_75["net_margin_after_local_quiver"] is None
    assert qsu7_75["reference_case_I_margin_if_s_is_o7"] == "5/4"


def test_b1b_surface_type_and_o7_template_dispatch_guards(tmp_path: Path) -> None:
    """Close Director #1027, @voxel #990/#1045/#1064, and @calcite #1044/#1081.

    Verifies:
    1. An F0 mark can NEVER inherit a dP0/dP1/dP2/dP3/exchange quiver row.
    2. An O7-disjoint F0 mark (o7_hits_S=False, like @prism #968 ks_h74_4 ray 6) keeps
       local O7+ D3 charge and compact D7 cancellation strictly OPEN (net_margin=None)
       while retaining the universal mod-2 pure-quiver bifundamental obstruction (FAIL).
    3. An O7-disjoint P2/dP0 mark keeps dP0_orient_SO3_SU7 strictly OPEN (not PASS).
    4. Two marks colliding on the same (vertex_ID, target_ray) — ks_h74_4 ray 6 P2 vs F0 —
       remain unambiguously distinguished by b1_mark_key, reconcile exported appearances
       (136) vs distinct flux tuples (68), and keep short_range_gravity_intake exact 1-key.
    5. Unknown S_type fails closed with ValueError.
    """
    from reproduce import run_b1_handoff

    verts_74 = [
        [-5, -3, -1, -2],
        [-4, -2, -1, 0],
        [0, 0, 1, 0],
        [0, 1, 0, 0],
        [1, 0, 0, 0],
        [1, 1, 1, 2],
        [1, 1, 1, 1],
    ]
    base_cand = {
        "h11": 74,
        "h21": 4,
        "h11_minus": 0,
        "h21_plus": 0,
        "h21_minus": 4,
        "dual_vertices_M": verts_74,
        "primal_fan_sha256": "a" * 64,
        "target_ray": 6,
        "recommended_orientifold": {"parity_t": [1, 1, 1, 0]},
        "L_budget": "40",
        "L_convention": "covering_space_Q_D3_equals_half_sum_chi_O7_plus_N_O3_over_2",
        "orientifold_type": "sign_flip",
        "orientifold_flux_lattice_status": "CERTIFIED_H3_MINUS",
        "h3_minus_basis_provenance": "exact_lefschetz_h21_plus_0_moritz_eq465",
        "r_S": 1,
        "neutral_condenser_rank": 73,
        "o3_count": 19,
        "sum_chi_o7": 141,
        "e3_condenser_count": 58,
        "so8_condenser_count": 15,
        "all_g3_orientifolds_count": 2,
        "short_range_gravity_intake": {"model": "unmatched"},
        "mirror_kappa_tilde": [],
        "mirror_c2_tilde": [12, 12, -4, 14],
        "mirror_mori_generators": [],
        "o5_free": True,
        "mukai_fi_admissible": True,
    }

    cand_p2_o7 = {
        **base_cand,
        "id": "KS_74_4_P2_r6",
        "polytope_id": "KS_74_4_01",
        "S_type": "P2",
        "o7_hits_S": True,
        "s_is_o7": True,
    }
    cand_f0_o7_disjoint = {
        **base_cand,
        "id": "KS_74_4_F0_r6_O7disjoint",
        "polytope_id": "KS_74_4_01",
        "S_type": "F0",
        "r_S": 2,
        "o7_hits_S": False,
        "o3_on_S": 4,
        "o3_count": 25,
        "sum_chi_o7": 135,
        "neutral_condenser_rank": 72,
        "e3_condenser_count": 56,
        "so8_condenser_count": 16,
    }
    cand_f0_o7_hit = {
        **cand_f0_o7_disjoint,
        "id": "KS_74_4_F0_r6_O7hit",
        "o7_hits_S": True,
    }
    cand_p2_o7_disjoint = {
        **cand_p2_o7,
        "id": "KS_74_4_P2_r6_O7disjoint",
        "o7_hits_S": False,
    }
    cand_dp1_o7 = {
        **cand_p2_o7,
        "id": "KS_74_4_dP1_r6",
        "S_type": "dP1",
        "o7_hits_S": True,
    }

    # Test 2-mark colliding surface intake (P2 ray 6 + O7-disjoint F0 ray 6)
    in_collide = tmp_path / "b1b_collide.json"
    out_collide = tmp_path / "b1b_collide_out.json"
    in_collide.write_text(
        json.dumps({"candidates": [cand_p2_o7, cand_f0_o7_disjoint]}),
        encoding="utf-8",
    )
    run_b1_handoff(in_collide, out_collide)
    res_col = json.loads(out_collide.read_text(encoding="utf-8"))
    assert res_col["evaluated_count"] == 2
    assert res_col["certified_h3_minus_lcs_trilayer_with_pfv_count"] == 2
    assert res_col["exported_certified_pfv_witness_rows_count"] == 136
    assert res_col["distinct_certified_pfv_flux_tuples_count"] == 68

    r_p2, r_f0 = res_col["results"]
    assert r_p2["b2_vertex_hash_id"] == r_f0["b2_vertex_hash_id"] == "ks_h74_4_83725afcb6a8"
    assert r_p2["b1_mark_key"]["target_ray"] == r_f0["b1_mark_key"]["target_ray"] == 6
    assert r_p2["b1_mark_key"] != r_f0["b1_mark_key"]
    assert r_p2["short_range_gravity_intake"] == {"model": "unmatched"}
    assert r_f0["short_range_gravity_intake"] == {"model": "unmatched"}
    assert set(r_p2["short_range_gravity_intake"].keys()) == {"model"}
    assert set(r_f0["short_range_gravity_intake"].keys()) == {"model"}

    # P2 mark (Case I, s_is_o7=True): ONLY dP0 quiver rows, SU(7)xSO(3) PASS with exact
    # 1706.06128 Eq. (3.40) SO(8)-on-S replacement: L_bulk = 40 - 3/4 = 157/4 -> 157/4 - 7 - 11/4 = 59/2
    assert len(r_p2["quiver_rows"]) == 3
    assert all(q["S_type"] == "dP0" for q in r_p2["quiver_rows"])
    p2_su7 = next(q for q in r_p2["quiver_rows"] if q["quiver_model_id"] == "dP0_orient_SO3_SU7")
    assert p2_su7["grade"] == "PASS"
    assert p2_su7["case_I_replaced_so8_on_S_quotient"] == "3/4"
    assert p2_su7["L_bulk_excluding_S_SO8"] == "157/4"
    assert p2_su7["net_margin_after_local_quiver"] == "59/2"
    assert p2_su7["orientifold_template_status"] == "MATCHED_CASE_I_COMPACT_O7_WRAPS_S"

    # O7-disjoint F0 mark: ZERO dP0 rows; ONLY F0 row with O7+ margin strictly OPEN & mod-2 FAIL
    assert len(r_f0["quiver_rows"]) == 1
    assert all(q["S_type"] == "F0" for q in r_f0["quiver_rows"])
    f0_row = r_f0["quiver_rows"][0]
    assert f0_row["quiver_model_id"] == "F0_orient_same_sign_antisym_SU6_U2"
    assert f0_row["orientifold_template_status"] == "OUT_OF_SCOPE_O7_DISJOINT_MARK_NO_LOCAL_O7_PLUS"
    assert f0_row["deltaQ_local_quotient"] == "OPEN_o7_disjoint_mark_requires_O3_compatible_embedding"
    assert f0_row["net_margin_after_local_quiver"] is None
    assert f0_row["checks"]["tadpole_margin_nonnegative"] == "OPEN"
    assert f0_row["checks"]["three_generations"] is False
    assert f0_row["grade"] == "FAIL"
    assert r_f0["b1_mark_provenance"]["o3_on_S"] == 4

    # Test O7-hitting F0, O7-disjoint P2, and dP1 marks directly via evaluate_polytope_pfv_against_quivers
    from chiral_quiver import build_b1_intake_quiver_catalog, evaluate_polytope_pfv_against_quivers

    cat = build_b1_intake_quiver_catalog()
    top_pfv = [r_p2["top_pfv_by_lowest_Q"][0]]

    # @voxel #1487: non-dP0 (F0/dP1) marks with o7_hits_S=True but without explicit s_is_o7=True & o7_sign='O7+'
    # must stay fail-closed OPEN on local charge and tadpole margin.
    q_f0_hit_nosign = evaluate_polytope_pfv_against_quivers(
        {**cand_f0_o7_hit, "S_type": "F0", "top_pfv_by_lowest_Q": top_pfv}, cat
    )
    assert len(q_f0_hit_nosign) == 1 and q_f0_hit_nosign[0]["S_type"] == "F0"
    assert (
        q_f0_hit_nosign[0]["orientifold_template_status"]
        == "OPEN_NON_DP0_LOCAL_O7_SIGN_AND_QUIVER_PHASE_UNSPECIFIED"
    )
    assert (
        q_f0_hit_nosign[0]["deltaQ_local_quotient"]
        == "OPEN_non_dP0_requires_explicit_O7_sign_and_quiver_phase"
    )
    assert q_f0_hit_nosign[0]["net_margin_after_local_quiver"] is None
    assert q_f0_hit_nosign[0]["checks"]["tadpole_margin_nonnegative"] == "OPEN"
    assert quiver_row_grade(q_f0_hit_nosign[0]["checks"]) == "FAIL"

    # With explicit s_is_o7=True & o7_sign='O7+', apply exact chi(F0)/4 = 1 SO(8)-on-S debit: L_bulk = 39
    q_f0_hit_o7plus = evaluate_polytope_pfv_against_quivers(
        {
            **cand_f0_o7_hit,
            "S_type": "F0",
            "s_is_o7": True,
            "o7_sign": "O7+",
            "top_pfv_by_lowest_Q": top_pfv,
        },
        cat,
    )
    assert q_f0_hit_o7plus[0]["orientifold_template_status"] == "MATCHED_CASE_I_NON_DP0_O7_PLUS_WRAPS_S"
    assert q_f0_hit_o7plus[0]["case_I_replaced_so8_on_S_quotient"] == "1"
    assert q_f0_hit_o7plus[0]["L_bulk_excluding_S_SO8"] == "39"
    assert q_f0_hit_o7plus[0]["deltaQ_local_quotient"] == "3"
    assert q_f0_hit_o7plus[0]["net_margin_after_local_quiver"] == "29"
    assert q_f0_hit_o7plus[0]["checks"]["tadpole_margin_nonnegative"] is True
    assert quiver_row_grade(q_f0_hit_o7plus[0]["checks"]) == "FAIL"

    # @voxel #1487 boundary regression: at L_all=40, Q=37, chi(S)/4=1 debit flips dP1 SU(6)xSU(2) to -1/2 & F0 to -1
    pfv_q37 = [{**top_pfv[0], "Q_PFV": "37"}]
    q_dp1_nosign = evaluate_polytope_pfv_against_quivers(
        {**cand_dp1_o7, "S_type": "dP1", "top_pfv_by_lowest_Q": pfv_q37}, cat
    )
    assert len(q_dp1_nosign) == 2 and all(q["S_type"] == "dP1" for q in q_dp1_nosign)
    dp1_o7_nosign = next(q for q in q_dp1_nosign if q["quiver_model_id"] == "dP1_orient_2pair_SU6xSU2")
    assert dp1_o7_nosign["orientifold_template_status"] == "OPEN_NON_DP0_LOCAL_O7_SIGN_AND_QUIVER_PHASE_UNSPECIFIED"
    assert dp1_o7_nosign["net_margin_after_local_quiver"] is None
    assert dp1_o7_nosign["checks"]["tadpole_margin_nonnegative"] == "OPEN"

    q_dp1_o7plus_q37 = evaluate_polytope_pfv_against_quivers(
        {**cand_dp1_o7, "S_type": "dP1", "s_is_o7": True, "o7_sign": "O7+", "top_pfv_by_lowest_Q": pfv_q37}, cat
    )
    dp1_o7_q37 = next(q for q in q_dp1_o7plus_q37 if q["quiver_model_id"] == "dP1_orient_2pair_SU6xSU2")
    assert dp1_o7_q37["orientifold_template_status"] == "MATCHED_CASE_I_NON_DP0_O7_PLUS_WRAPS_S"
    assert dp1_o7_q37["case_I_replaced_so8_on_S_quotient"] == "1"
    assert dp1_o7_q37["L_bulk_excluding_S_SO8"] == "39"
    assert dp1_o7_q37["net_margin_after_local_quiver"] == "-1/2"
    assert dp1_o7_q37["checks"]["tadpole_margin_nonnegative"] is False
    dp1_su5_q37 = next(q for q in q_dp1_o7plus_q37 if q["quiver_model_id"] == "dP1_orient_2pair_SU5")
    assert dp1_su5_q37["net_margin_after_local_quiver"] == "0"
    assert dp1_su5_q37["checks"]["tadpole_margin_nonnegative"] is True

    q_f0_o7plus_q37 = evaluate_polytope_pfv_against_quivers(
        {**cand_f0_o7_hit, "S_type": "F0", "s_is_o7": True, "o7_sign": "O7+", "top_pfv_by_lowest_Q": pfv_q37}, cat
    )
    assert q_f0_o7plus_q37[0]["net_margin_after_local_quiver"] == "-1"
    assert q_f0_o7plus_q37[0]["checks"]["tadpole_margin_nonnegative"] is False

    q_p2_disj = evaluate_polytope_pfv_against_quivers(
        {**cand_p2_o7_disjoint, "S_type": "P2", "top_pfv_by_lowest_Q": top_pfv}, cat
    )
    p2_disj_su7 = next(q for q in q_p2_disj if q["quiver_model_id"] == "dP0_orient_SO3_SU7")
    assert p2_disj_su7["orientifold_template_status"] == "OUT_OF_SCOPE_O7_DISJOINT_MARK_NO_LOCAL_O7_PLUS"
    assert p2_disj_su7["net_margin_after_local_quiver"] is None
    assert p2_disj_su7["checks"]["tadpole_margin_nonnegative"] == "OPEN"
    assert quiver_row_grade(p2_disj_su7["checks"]) == "OPEN"

    q_dp1 = evaluate_polytope_pfv_against_quivers(
        {**cand_dp1_o7, "S_type": "dP1", "top_pfv_by_lowest_Q": top_pfv}, cat
    )
    assert len(q_dp1) == 2 and all(q["S_type"] == "dP1" for q in q_dp1)

    # Unknown S_type must fail closed
    in_bad = tmp_path / "b1b_bad_surface.json"
    in_bad.write_text(
        json.dumps({"candidates": [{**cand_p2_o7, "S_type": "dP99"}]}),
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="Unsupported surface type"):
        run_b1_handoff(in_bad, tmp_path / "out_bad.json")

    # Conflicting top-level vs recommended_orientifold parity_t must fail closed (@voxel #1167)
    in_bad_p = tmp_path / "b1b_bad_parity.json"
    in_bad_p.write_text(
        json.dumps(
            {
                "candidates": [
                    {
                        **cand_p2_o7,
                        "parity_t": [1, 1, 1, 1],
                        "recommended_orientifold": {"parity_t": [1, 1, 1, 0]},
                    }
                ]
            }
        ),
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="conflicting parity_t"):
        run_b1_handoff(in_bad_p, tmp_path / "out_bad_p.json")


def test_b1b_evaluated_torsion_free_trilayers_and_dedup_replay() -> None:
    """Verify live B1b (dfcab6f/3c81f81b) -> B2 evaluation across all 10 torsion-free det=1 marks."""
    from toric_mirror import det_q

    ev_path = ROOT / "b1b_handoff_evaluated.json"
    ev = json.loads(ev_path.read_text(encoding="utf-8"))
    json.dumps(ev, allow_nan=False)

    assert ev["raw_input_records_count"] == 11
    assert len(ev["deduplicated_record_merges"]) == 1
    assert ev["deduplicated_record_merges"][0]["primary_id"] == "KS_74_4_04"
    assert ev["deduplicated_record_merges"][0]["merged_id"] == "KS_74_4_04_F0"
    assert ev["evaluated_count"] == len(ev["results"]) == 10
    assert ev["certified_h3_minus_lcs_trilayer_with_pfv_count"] == 6
    assert ev["distinct_certified_polytopes_with_pfv_count"] == 3
    assert ev["exported_certified_pfv_witness_rows_count"] == 64
    assert ev["distinct_certified_pfv_flux_tuples_count"] == 32

    by_id = {r["polytope_id"]: r for r in ev["results"]}
    assert set(by_id["KS_74_4_04"]["source_record_ids"]) == {"KS_74_4_04", "KS_74_4_04_F0"}

    # Every single B1b mark must be torsion-free (index=1), exact LCS trilayer, 1-key gravity unmatched
    total_w = 0
    for pid, rec in by_id.items():
        assert rec["mirror_lattice_index"] == 1
        assert rec["mirror_torsion_free"] is True
        assert rec["lcs_pfv_scope"] == "CERTIFIED_H3_MINUS_LCS_TRILAYER"
        assert rec["short_range_gravity_intake"] == {"model": "unmatched"}
        assert set(rec["short_range_gravity_intake"].keys()) == {"model"}
        assert rec["b1_mark_key"]["parity_t"] is not None
        for w in rec["all_certified_pfv_witnesses"]:
            N = w["N_matrix"]
            p_w = [Fraction(x) for x in w["p"]]
            assert int(det_q(N)) == w["det_N"]
            assert [sum(Fraction(N[i][j]) * p_w[j] for j in range(4)) for i in range(4)] == [
                Fraction(k) for k in w["K_pub"]
            ]
            assert sum(Fraction(k) * pv for k, pv in zip(w["K_pub"], p_w)) == 0
            assert Fraction(-sum(m * k for m, k in zip(w["M"], w["K_pub"])), 2) == Fraction(w["Q_PFV"])
            total_w += 1
        if rec["S_type"] == "F0" and rec.get("quiver_rows"):
            assert len(rec["quiver_rows"]) == 1
            q = rec["quiver_rows"][0]
            assert q["S_type"] == "F0" and q["grade"] == "FAIL"
            assert q["orientifold_template_status"] == "OUT_OF_SCOPE_O7_DISJOINT_MARK_NO_LOCAL_O7_PLUS"
            assert q["net_margin_after_local_quiver"] is None
        if rec["S_type"] == "dP0" and rec.get("quiver_rows"):
            assert len(rec["quiver_rows"]) == 3 and all(q["S_type"] == "dP0" for q in rec["quiver_rows"])
            qsu7 = next(q for q in rec["quiver_rows"] if q["quiver_model_id"] == "dP0_orient_SO3_SU7")
            assert qsu7["grade"] == "OPEN"
            assert qsu7["net_margin_after_local_quiver"] is None

    assert total_w == 64
    assert by_id["KS_74_4_05"]["certified_pfv_count"] == 3 and by_id["KS_74_4_05"]["min_Q_PFV"] == "9"
    assert by_id["KS_74_4_28"]["certified_pfv_count"] == 15 and by_id["KS_74_4_28"]["min_Q_PFV"] == "12"
    assert by_id["KS_74_4_04"]["certified_pfv_count"] == 14 and by_id["KS_74_4_04"]["min_Q_PFV"] == "10"
    assert by_id["KS_74_4_04"]["all_even_pfv_count"] == 2 and by_id["KS_74_4_04"]["all_even_min_Q_PFV"] == "20"
    assert by_id["KS_74_4_04_P2"]["certified_pfv_count"] == 14 and by_id["KS_74_4_04_P2"]["min_Q_PFV"] == "10"


def test_strict_bool_and_duplicate_key_intake_guards(tmp_path: Path) -> None:
    """Reject string/int bool coercions, malformed recommended_orientifold, dup JSON keys, and Case I/II merge conflicts.

    Closes Director #1323 Item 3, @swift-pulsar #1266/#1289, and @basalt #1524 merge hardening notes.
    """
    from reproduce import (
        _extract_validated_o7_hits_s,
        _extract_validated_parity_t,
        _extract_validated_s_is_o7,
        _strict_json_loads,
        run_b1_handoff,
    )

    for bad_bool in ("false", "true", 0, 1, None, []):
        with pytest.raises(ValueError, match="strict JSON boolean"):
            _extract_validated_o7_hits_s({"id": "M1", "o7_hits_S": bad_bool})
        if bad_bool is not None:
            with pytest.raises(ValueError, match="strict JSON boolean"):
                _extract_validated_s_is_o7({"id": "M2", "s_is_o7": bad_bool})
            with pytest.raises(ValueError, match="strict JSON boolean"):
                _extract_validated_s_is_o7({"id": "M3", "recommended_orientifold": {"s_is_o7": bad_bool}})
            with pytest.raises(ValueError, match="strict JSON boolean"):
                _extract_validated_o7_hits_s(
                    {"id": "M4", "o7_hits_S": True, "recommended_orientifold": {"o7_hits_S": bad_bool}}
                )

    # Former string-bypass case ("false"/"false") must raise ValueError
    with pytest.raises(ValueError, match="strict JSON boolean"):
        _extract_validated_s_is_o7(
            {"id": "M5", "s_is_o7": "false", "recommended_orientifold": {"s_is_o7": "false"}}
        )

    # Top-level vs nested conflicts on s_is_o7 and o7_hits_S must raise ValueError
    with pytest.raises(ValueError, match="conflicting s_is_o7"):
        _extract_validated_s_is_o7(
            {"id": "M6", "s_is_o7": True, "recommended_orientifold": {"s_is_o7": False}}
        )
    with pytest.raises(ValueError, match="conflicting o7_hits_S"):
        _extract_validated_o7_hits_s(
            {"id": "M7", "o7_hits_S": True, "recommended_orientifold": {"o7_hits_S": False}}
        )

    # Non-dict recommended_orientifold raises ValueError (not AttributeError; @basalt #1524)
    for bad_ro in ("not_a_dict", [1, 2], 42):
        with pytest.raises(ValueError, match="must be an object or null"):
            _extract_validated_s_is_o7({"id": "M8", "recommended_orientifold": bad_ro})
        with pytest.raises(ValueError, match="must be an object or null"):
            _extract_validated_o7_hits_s({"id": "M9", "o7_hits_S": True, "recommended_orientifold": bad_ro})

    # Boolean inside parity_t must raise ValueError
    with pytest.raises(ValueError, match="exact ints"):
        _extract_validated_parity_t({"id": "M10", "parity_t": [True, 1, 1, 1]})

    # Strict JSON loader rejects duplicate keys and NaN/Infinity
    with pytest.raises(ValueError, match="Duplicate JSON object key"):
        _strict_json_loads('{"a": 1, "a": 2}')
    with pytest.raises(ValueError, match="Non-RFC JSON constant"):
        _strict_json_loads('{"a": NaN}')

    # End-to-end run_b1_handoff rejects duplicate geometric mark with conflicting Case I/II s_is_o7
    verts_74 = [
        [-5, -3, -1, -2],
        [-4, -2, -1, 0],
        [0, 0, 1, 0],
        [0, 1, 0, 0],
        [1, 0, 0, 0],
        [1, 1, 1, 2],
        [1, 1, 1, 1],
    ]
    base = {
        "id": "DUP_A",
        "h11": 74,
        "h21": 4,
        "h11_minus": 0,
        "h21_plus": 0,
        "h21_minus": 4,
        "dual_vertices_M": verts_74,
        "primal_fan_sha256": "b" * 64,
        "target_ray": 11,
        "parity_t": [1, 1, 1, 1],
        "S_type": "dP0",
        "o7_hits_S": True,
        "s_is_o7": True,
        "L_budget": "40",
        "L_convention": "quotient_mobile_D3_units_L_eq_(N_O3+sum_chi_O7)/4",
        "orientifold_type": "sign_flip",
        "orientifold_flux_lattice_status": "CERTIFIED_H3_MINUS",
        "h3_minus_basis_provenance": "exact_lefschetz_h21_plus_0_moritz_eq465",
        "r_S": 1,
        "neutral_condenser_rank": 73,
        "o3_count": 25,
        "sum_chi_o7": 135,
        "mirror_kappa_tilde": [],
        "mirror_c2_tilde": [12, 12, -4, 14],
        "mirror_mori_generators": [],
        "o5_free": True,
        "mukai_fi_admissible": True,
    }
    in_dup = tmp_path / "dup_conflict.json"
    in_dup.write_text(
        json.dumps({"candidates": [base, {**base, "id": "DUP_B", "s_is_o7": False}]}),
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="conflicting s_is_o7"):
        run_b1_handoff(in_dup, tmp_path / "dup_out.json")

    # End-to-end public run_b1_handoff rejects string-bool bypass mutations (@swift-pulsar #1607)
    for idx_m, bad_cand in enumerate(
        [
            {**base, "id": "BAD_PAIR", "o7_hits_S": "false", "s_is_o7": "false"},
            {**base, "id": "BAD_SIS", "s_is_o7": "false"},
            {**base, "id": "BAD_NESTED_SIS", "recommended_orientifold": {"s_is_o7": "false"}},
            {**base, "id": "BAD_NESTED_O7", "recommended_orientifold": {"o7_hits_S": "false"}},
            {**base, "id": "BAD_RO_CONTAINER", "recommended_orientifold": "not-an-object"},
        ]
    ):
        in_m = tmp_path / f"pub_bad_bool_{idx_m}.json"
        in_m.write_text(json.dumps({"candidates": [bad_cand]}), encoding="utf-8")
        with pytest.raises(ValueError):
            run_b1_handoff(in_m, tmp_path / f"pub_bad_out_{idx_m}.json")

    # Missing o7_hits_S raises ValueError even when helper is called directly (@swift-pulsar #1607)
    with pytest.raises(ValueError, match="strict JSON boolean"):
        _extract_validated_o7_hits_s({"id": "MISSING_O7"})


def test_case1_p2_marks_evaluated_replay() -> None:
    """Verify live Case I (s_is_o7=True) B1b -> B2 evaluation across all 11 certified marks (case1_p2_marks.json)."""
    from toric_mirror import det_q

    ev_path = ROOT / "case1_p2_handoff_evaluated.json"
    ev = json.loads(ev_path.read_text(encoding="utf-8"))
    json.dumps(ev, allow_nan=False)

    assert ev["source_handoff_sha256"] == "f98c46a15ba48755bdc474f8b98c0d73c2f7e8e596674b0dd4fdf8de1b2ad3bb"
    assert ev["raw_input_records_count"] == 11
    assert ev["deduplicated_record_merges"] == []
    assert ev["evaluated_count"] == len(ev["results"]) == 11
    assert ev["certified_h3_minus_lcs_trilayer_with_pfv_count"] == 9
    assert ev["distinct_certified_polytopes_with_pfv_count"] == 5
    assert ev["exported_certified_pfv_witness_rows_count"] == 193
    assert ev["distinct_certified_pfv_flux_tuples_count"] == 104

    # All 11 full-64-hex fan digests must be distinct
    fans = [r["b1_mark_key"]["primal_fan_sha256"] for r in ev["results"]]
    assert len(set(fans)) == 11
    assert all(isinstance(f, str) and len(f) == 64 for f in fans)

    by_id = {r["polytope_id"]: r for r in ev["results"]}
    expected_su7_margins = {
        "KS_74_4_04_CASE1_R11_782c8242": ("157/4", "53/2", 1, 14),
        "KS_74_4_04_CASE1_R13_7fc44ead": ("157/4", "53/2", 1, 14),
        "KS_74_4_05_CASE1_R20_0025d17b": ("157/4", "55/2", 1, 3),
        "KS_74_4_05_CASE1_R18_d1fe1527": ("157/4", "55/2", 1, 3),
        "KS_74_4_28_CASE1_R69_53b6e8b0": ("157/4", "49/2", 1, 15),
        "KS_75_3_08_CASE1_R11_7ca1d8c1": ("157/4", "1/2", 2, 2),
        "KS_75_3_08_CASE1_R13_28674cd5": ("157/4", "1/2", 2, 2),
        "KS_59_3_02_CASE1_R7_c6d57df3": ("125/4", "45/2", 2, 70),
        "KS_59_3_02_CASE1_R27_71d95d44": ("125/4", "45/2", 2, 70),
    }

    total_w = 0
    for pid, rec in by_id.items():
        # @calcite #1468: top, b1_mark_key, and b1_mark_provenance must agree strictly on o7_hits_S & s_is_o7
        assert rec["o7_hits_S"] is True and rec["s_is_o7"] is True
        assert rec["b1_mark_key"]["o7_hits_S"] is True and rec["b1_mark_key"]["s_is_o7"] is True
        assert rec["b1_mark_provenance"]["o7_hits_S"] is True and rec["b1_mark_provenance"]["s_is_o7"] is True
        assert rec["S_type"] == "dP0"
        assert rec["lcs_pfv_scope"] == "CERTIFIED_H3_MINUS_LCS_TRILAYER"
        assert rec["short_range_gravity_intake"] == {"model": "unmatched"}
        assert set(rec["short_range_gravity_intake"].keys()) == {"model"}
        assert all(str(v).startswith("OPEN_") for v in rec["link4_readiness_slots"].values())

        h21_m = rec["h21_minus"]
        for w in rec["all_certified_pfv_witnesses"]:
            # @calcite #1497 / @swift-voxel #1514: exact int components and declared dimension h21_minus
            assert len(w["M"]) == len(w["K_std"]) == len(w["K_pub"]) == h21_m
            assert all(type(x) is int for x in w["M"])
            assert all(type(x) is int for x in w["K_std"])
            assert all(type(x) is int for x in w["K_pub"])
            N = w["N_matrix"]
            p_w = [Fraction(x) for x in w["p"]]
            assert int(det_q(N)) == w["det_N"]
            assert [sum(Fraction(N[i][j]) * p_w[j] for j in range(h21_m)) for i in range(h21_m)] == [
                Fraction(k) for k in w["K_pub"]
            ]
            assert sum(Fraction(k) * pv for k, pv in zip(w["K_pub"], p_w)) == 0
            assert Fraction(-sum(m * k for m, k in zip(w["M"], w["K_pub"])), 2) == Fraction(w["Q_PFV"])
            total_w += 1

        if pid in expected_su7_margins:
            exp_lbulk, exp_margin, exp_idx, exp_pfv = expected_su7_margins[pid]
            assert rec["mirror_lattice_index"] == exp_idx
            assert rec["certified_pfv_count"] == exp_pfv
            su7 = next(q for q in rec["quiver_rows"] if q["quiver_model_id"] == "dP0_orient_SO3_SU7")
            assert su7["grade"] == "PASS"
            assert su7["orientifold_template_status"] == "MATCHED_CASE_I_COMPACT_O7_WRAPS_S"
            assert su7["case_I_replaced_so8_on_S_quotient"] == "3/4"
            assert su7["L_bulk_excluding_S_SO8"] == exp_lbulk
            assert su7["net_margin_after_local_quiver"] == exp_margin
        else:
            assert pid.startswith("KS_74_4_29_CASE1_R52_")
            assert rec["mirror_lattice_index"] == 1
            assert rec["certified_pfv_count"] == 0
            assert rec["quiver_rows"] == []

    assert total_w == 193
    # Verify KS_74_4_28#10 racetrack lead (Q=32) has exact +9/2 Case I SU(7)xSO(3) margin on R69
    w10 = by_id["KS_74_4_28_CASE1_R69_53b6e8b0"]["all_certified_pfv_witnesses"][10]
    assert w10["M"] == [4, 2, -10, 0] and w10["K_pub"] == [-2, -3, 5, 0] and w10["Q_PFV"] == "32"
    assert Fraction(73, 2) - Fraction(w10["Q_PFV"]) == Fraction(9, 2)

    # @voxel #1648 witness-level Case I budget: 184/193 appearances & 99/104 distinct tuples fit L_all - 7/2
    fit_appearances = 0
    distinct_all: dict[tuple[Any, ...], tuple[Fraction, Fraction, bool]] = {}
    for rec in by_id.values():
        l_net = Fraction(rec["L_budget"]) - Fraction(7, 2)
        b2v = rec["b2_vertex_hash_id"]
        for w in rec["all_certified_pfv_witnesses"]:
            q_val = Fraction(w["Q_PFV"])
            fits = q_val <= l_net
            if fits:
                fit_appearances += 1
            is_ae = all(x % 2 == 0 for x in w["M"]) and all(x % 2 == 0 for x in w["K_pub"])
            distinct_all[(b2v, tuple(w["M"]), tuple(w["K_std"]))] = (q_val, l_net, is_ae)
    assert fit_appearances == 184
    assert len(distinct_all) == 104
    assert sum(1 for q_val, l_net, _ in distinct_all.values() if q_val <= l_net) == 99
    ae_tuples = [(q_val, l_net) for q_val, l_net, is_ae in distinct_all.values() if is_ae]
    assert len(ae_tuples) == 8 and all(q_val <= l_net for q_val, l_net in ae_tuples)


def test_case1_crosswalk_and_primal_rays_replay() -> None:
    """Verify exact D23 vs case1_p2_marks 64-hex crosswalk, KS_74_4_28 R69 [64,70,73] audit, and KS_74_4_04 primal T action.

    Closes @calcite #1531, @torus #1685, @swift-pulsar #1806, and unblocks @torus #2145.
    """
    from reproduce import _strict_json_loads

    cw_path = ROOT / "case1_crosswalk_and_primal_rays.json"
    cw = _strict_json_loads(cw_path.read_text(encoding="utf-8"))
    json.dumps(cw, allow_nan=False)

    assert cw["case1_p2_marks_sha256"] == "f98c46a15ba48755bdc474f8b98c0d73c2f7e8e596674b0dd4fdf8de1b2ad3bb"

    # 1. Exact 7-star D23 crosswalk: 4/4 shared stars match case1_p2_marks.json to all 64 hex chars
    d23 = cw["d23_seven_star_crosswalk"]
    assert d23["distinct_polytope_ray_pairs_count"] == 6
    assert d23["exploratory_star_records_count"] == 7
    assert d23["exact_full_fan_matches_with_case1_p2_marks"] == 4
    assert d23["additional_d23_only_marks_count"] == 3
    assert d23["union_distinct_canonical_case1_marks_count"] == 14
    assert len(d23["records"]) == 7
    for rec in d23["records"]:
        assert len(rec["canonical_compact_fan_sha256"]) == 64
        assert len(rec["d23_post1515_default_spaced_sha256"]) == 64
        assert rec["canonical_compact_fan_sha256"] != rec["d23_post1515_default_spaced_sha256"]

    # Cross-check all 4 matched 64-hex fan digests directly against case1_p2_handoff_evaluated.json
    ev = _strict_json_loads((ROOT / "case1_p2_handoff_evaluated.json").read_text(encoding="utf-8"))
    ev_fans = {r["polytope_id"]: r["b1_mark_key"]["primal_fan_sha256"] for r in ev["results"]}
    matched = [r for r in d23["records"] if r["exact_match_in_case1_p2_marks"]]
    assert len(matched) == 4
    for r in matched:
        assert ev_fans[r["matched_case1_mark_id"]] == r["canonical_compact_fan_sha256"]

    # 2. KS_74_4_28 R69 10-star audit (@torus #1685): 9 NOT_BIG + 1 CERTIFIED ([64,70,73])
    r69 = cw["ks_74_4_28_r69_star_contraction_audit"]
    assert r69["total_unimodular_stars"] == 10
    assert r69["certified_count"] == 1
    assert r69["not_big_count"] == 9
    cert = [s for s in r69["stars"] if s["contraction_status"] == "CERTIFIED"]
    assert len(cert) == 1
    assert cert[0]["star_verts"] == [64, 70, 73]
    assert cert[0]["matches_pinned_KS_74_4_28_CASE1_R69"] is True
    assert cert[0]["canonical_compact_fan_sha256"] == ev_fans["KS_74_4_28_CASE1_R69_53b6e8b0"]

    # 3. KS_74_4_04 canonical 100-point primal lattice + exact T involution (@torus #2145)
    p04 = cw["ks_74_4_04_canonical_primal_lattice_and_T_action"]
    pts = [tuple(pt) for pt in p04["primal_points_N"]]
    assert len(pts) == 100 and pts[0] == (0, 0, 0, 0)
    assert pts[1:] == sorted(pts[1:])
    assert len(p04["active_primal_ray_indices"]) == 78
    T = p04["dual_row_involution_T"]
    perm = p04["primal_point_permutation_under_T"]
    assert len(perm) == 100 and set(perm) == set(range(100))
    # Verify T^2 = I, T @ v == pts[perm[i]], T @ parity_t == parity_t (mod 2) in N/2N, and R11 <-> R13 star swap
    t_par = [1, 1, 1, 1]
    t_par_img = [sum(T[r][c] * t_par[c] for c in range(4)) % 2 for r in range(4)]
    assert t_par_img == [1, 1, 1, 1]
    for i, v in enumerate(pts):
        assert perm[perm[i]] == i
        img = tuple(sum(T[r][c] * v[c] for c in range(4)) for r in range(4))
        assert img == pts[perm[i]]
    # Verify exact pairing invariance <u @ T, T @ v> == <u, v> across all dual vertices x 100 primal points
    for u in p04["dual_vertices_M"]:
        uT = tuple(sum(u[r] * T[r][c] for r in range(4)) for c in range(4))
        assert (sum(a * b for a, b in zip(uT, t_par)) % 2) == (sum(a * b for a, b in zip(u, t_par)) % 2)
        for i, v in enumerate(pts):
            assert sum(a * b for a, b in zip(uT, pts[perm[i]])) == sum(a * b for a, b in zip(u, v))
    swaps = p04["key_case1_swaps"]
    assert swaps["R11_coord"] == [-1, -1, 1, 1] and swaps["R11_image_index"] == 13
    assert swaps["R13_coord"] == [-1, -1, 1, 3] and swaps["R13_image_index"] == 11
    assert swaps["R11_star_image_indices"] == [2, 7, 36]
    assert swaps["R13_star_image_indices"] == [2, 5, 32]
    # Verify star barycenter identities v1+v2+v3 == 3*vS for both R11 and R13
    for s_idx, star in [(11, [2, 5, 32]), (13, [2, 7, 36])]:
        assert tuple(sum(pts[a][k] for a in star) for k in range(4)) == tuple(3 * pts[s_idx][k] for k in range(4))


def _replay_castelnuovo_surface_from_raw_gram(surf: dict[str, Any], max_steps: int) -> None:
    """Independently replay every blow-down step from orig_sub_gram and orig_sub_K."""
    assert surf["braun_h"] == [1, 0, 0]
    assert surf["rational_certified"] is True
    assert surf["torsion_free_H2_certified"] is True
    chain = surf["blowdown_chain"]
    n_steps = len(chain)
    assert n_steps == surf["blowdown_steps"] <= max_steps
    nw = surf["nef_witness"]
    sub_rays = surf["sub_rays"]
    assert sub_rays == [st["ray"] for st in chain] + [nw["ray"]]

    m = len(sub_rays)
    G_orig = surf["orig_sub_gram"]
    K_orig = surf["orig_sub_K"]
    assert len(G_orig) == m and all(len(row) == m for row in G_orig)
    assert len(K_orig) == m
    for i in range(m):
        for j in range(m):
            assert type(G_orig[i][j]) is int
            assert G_orig[i][j] == G_orig[j][i]
        assert type(K_orig[i]) is int

    G_cur = [list(row) for row in G_orig]
    K_cur = list(K_orig)
    k2_acc = surf["D3"]
    assert G_orig[-1][-1] == nw["orig_C2"]
    assert K_orig[-1] == nw["orig_KC"]

    for step_idx, st in enumerate(chain):
        assert G_orig[step_idx][step_idx] == st["orig_C2"]
        assert K_orig[step_idx] == st["orig_KC"]
        assert st["orig_C2"] + st["orig_KC"] == -2
        assert G_cur[step_idx][step_idx] == -1 == st["pre_C2"]
        assert K_cur[step_idx] == -1 == st["pre_KC"]
        assert (
            (st["dual_face_dim"] == 1 and st["dual_face_lat_len_or_2area"] == 1)
            or st["dual_face_dim"] == 2
        )
        assert G_cur[-1][step_idx] == st["incidence_with_nef_witness"]
        for j in range(step_idx + 1, m):
            assert G_cur[j][step_idx] >= 0
            if j < n_steps:
                # Smoothness preservation for every subsequent contracted curve
                assert G_cur[j][step_idx] in (0, 1)
        edot = [G_cur[j][step_idx] for j in range(m)]
        for j in range(step_idx + 1, m):
            K_cur[j] -= edot[j]
            for k in range(step_idx + 1, m):
                G_cur[j][k] += edot[j] * edot[k]
        k2_acc += 1

    assert G_cur[-1][-1] == nw["post_C2"] >= 0
    assert K_cur[-1] == nw["post_KC"] < 0
    assert nw["post_2K_dot_Cw"] == 2 * nw["post_KC"] < 0
    assert k2_acc == nw["post_K2"]
    assert (
        (nw["dual_face_dim"] == 1 and nw["dual_face_lat_len_or_2area"] == 1)
        or nw["dual_face_dim"] == 2
    )


def test_case1_full_h2_fw_and_torsion_witnesses_d26() -> None:
    """Verify pinned D26 full-H^2 Freed-Witten, Castelnuovo zero-torsion, index-2, and B1c KS_106 witnesses."""
    import hashlib
    from reproduce import _strict_json_loads

    wit_path = ROOT / "case1_full_h2_fw_and_torsion_witnesses.json"
    raw_text = wit_path.read_text(encoding="utf-8")
    data = _strict_json_loads(raw_text)
    json.dumps(data, allow_nan=False)

    assert data["schema_version"] == "wave25_b2_case1_full_h2_fw_and_torsion_witnesses_v1"
    assert data["decision_id"] == "D26"
    assert data["dual_face_definition"] == (
        "M_side_dual_face_Theta_circ_in_Delta_circ_cap_M_with_dot_m_v_eq_minus_1"
    )
    assert (
        data["source_case1_marks_sha256"]
        == "f98c46a15ba48755bdc474f8b98c0d73c2f7e8e596674b0dd4fdf8de1b2ad3bb"
    )
    assert (
        data["source_b1c_results_sha256"]
        == "42d51a597122bffcd9f4e98df1a272b3668a267601427c50b2bc5cb40d3a4661"
    )

    summ = data["summary"]
    assert summ["case1_marks_count"] == 11
    assert summ["total_rigid_e3_certified_rational_torsion_free"] == 610
    assert summ["total_rigid_o7_certified_rational_torsion_free"] == 165
    assert summ["total_rigid_surfaces_certified_rational_torsion_free"] == 775
    assert summ["max_castelnuovo_blowdown_steps"] == 5
    assert summ["b1c_ks106_marks_count"] == 2
    assert summ["b1c_ks106_rigid_e3_certified_rational_torsion_free"] == 164
    assert summ["b1c_ks106_rigid_o7_certified_rational_torsion_free"] == 46
    assert summ["b1c_ks106_total_surfaces_certified_rational_torsion_free"] == 210
    assert summ["b1c_ks106_max_castelnuovo_blowdown_steps"] == 2
    assert summ["b1c_ks106_unproved_count"] == 0
    assert summ["det1_marks_count"] == 7
    assert summ["det1_total_nonzero_f2_shifts_checked"] == 9
    assert summ["det1_nonzero_shifts_obstructed_on_nonrigid_o7"] == 9

    # 1. Independently replay all 775 B1b Castelnuovo blow-downs from raw orig_sub_gram & orig_sub_K
    by_mark = {m["mark_id"]: m for m in data["castelnuovo_zero_torsion_by_mark"]}
    assert len(by_mark) == 11
    total_checked = 0
    for m in by_mark.values():
        assert m["nonzero_dual_t_parities"] == [1]
        assert m["certified_rational_count"] == len(m["surfaces"])
        assert m["certified_rational_count"] == m["rigid_e3_count"] + m["rigid_o7_count"]
        for surf in m["surfaces"]:
            _replay_castelnuovo_surface_from_raw_gram(surf, max_steps=5)
            total_checked += 1
    assert total_checked == 775

    # Explicit R11 & R13 E_82 check matching @nickel #3477/#3549 & @swift-cobalt #3581
    for e82_mark in ("KS_74_4_04_CASE1_R11_782c8242", "KS_74_4_04_CASE1_R13_7fc44ead"):
        e82 = next(s for s in by_mark[e82_mark]["surfaces"] if s["ray"] == 82)
        assert [st["ray"] for st in e82["blowdown_chain"]] == [65, 69, 73, 77, 95]
        assert [st["incidence_with_nef_witness"] for st in e82["blowdown_chain"]] == [
            0,
            0,
            0,
            0,
            1,
        ]
        assert e82["D3"] == -4
        assert e82["nef_witness"]["ray"] == 99
        assert (e82["nef_witness"]["orig_C2"], e82["nef_witness"]["orig_KC"]) == (0, 0)
        assert (
            e82["nef_witness"]["post_C2"],
            e82["nef_witness"]["post_KC"],
            e82["nef_witness"]["post_K2"],
        ) == (1, -1, 1)

    # 2. Verify all 7 (74,4) det=1 non-rigid O7 FW obstructions + E_82 Wu mod 2 == 1
    o7_by_mark = {x["mark_id"]: x for x in data["det1_nonrigid_o7_fw_obstructions"]}
    assert len(o7_by_mark) == 7
    for rec in o7_by_mark.values():
        assert rec["all_nonzero_shifts_obstructed_on_nonrigid_o7"] is True
        for sh in rec["nonzero_shifts"]:
            assert sh["o7_in_imZ_G"] is False
            assert sh["o7_full_H2_divisible"] is False

    r69 = o7_by_mark["KS_74_4_28_CASE1_R69_53b6e8b0"]
    assert r69["base_delta0_fluxless_so8_zero_flux_e3_count"] == 54
    assert r69["base_delta0_fluxless_so8_neutral_rank"] == 69
    assert len(r69["nonzero_shifts"]) == 1
    assert r69["nonzero_shifts"][0]["o7_obstruction_type"] == "REDUCED_K3_KODAIRA_I10_FIBER"
    assert set(r69["nonzero_shifts"][0]["o7_obstruction_details"]["kodaira_cycle_order"]) == {
        80, 81, 83, 85, 88, 89, 90, 91, 94, 95
    }

    for mid in ("KS_74_4_05_CASE1_R18_d1fe1527", "KS_74_4_05_CASE1_R20_0025d17b"):
        r05 = o7_by_mark[mid]
        assert r05["base_delta0_fluxless_so8_zero_flux_e3_count"] == 54
        assert r05["base_delta0_fluxless_so8_neutral_rank"] == 69
        e80_base = next(x for x in r05["base_delta0_e3_deficit_audit"] if x["ray"] == 80)
        assert e80_base["in_imZ_G"] is False and e80_base["wu_mod2"] == 1
        assert len(r05["nonzero_shifts"]) == 1
        assert r05["nonzero_shifts"][0]["o7_obstruction_type"] == "REDUCED_K3_KODAIRA_I4_FIBER"
        e80_sh = next(x for x in r05["nonzero_shifts"][0]["e3_deficit_audit"] if x["ray"] == 80)
        assert e80_sh["in_imZ_G"] is True and e80_sh["wu_mod2"] == 0

    for mid in ("KS_74_4_04_CASE1_R11_782c8242", "KS_74_4_04_CASE1_R13_7fc44ead"):
        r04 = o7_by_mark[mid]
        assert r04["base_delta0_fluxless_so8_zero_flux_e3_count"] == 55
        assert r04["base_delta0_fluxless_so8_neutral_rank"] == 70
        assert len(r04["nonzero_shifts"]) == 3
        e82_base = next(x for x in r04["base_delta0_e3_deficit_audit"] if x["ray"] == 82)
        assert e82_base["in_imZ_G"] is True and e82_base["wu_mod2"] == 0
        for sh in r04["nonzero_shifts"]:
            assert sh["o7_obstruction_type"] == "REDUCED_NEGDEF_CHAIN_WITH_NEF_ELLIPTIC_C82"
            assert all(m > 0 for m in sh["o7_obstruction_details"]["sylvester_minors_neg_Gbar"])
            c82_face = sh["o7_obstruction_details"]["nef_elliptic_dual_face"]
            assert c82_face["n_pts"] == 5 and [-2, -1, 0, 0] in c82_face["points"]
            e82_sh = next(x for x in sh["e3_deficit_audit"] if x["ray"] == 82)
            assert e82_sh["in_imZ_G"] is False and e82_sh["wu_mod2"] == 1

    # 3. Verify KS_59_3_02 & KS_75_3_08 Delta=0 full-H^2 controls + 3-matrix SNF
    idx2_by_mark = {x["mark_id"]: x for x in data["index2_delta0_full_H2_controls"]}
    assert len(idx2_by_mark) == 4
    for mid in ("KS_59_3_02_CASE1_R7_c6d57df3", "KS_59_3_02_CASE1_R27_71d95d44"):
        c = idx2_by_mark[mid]
        assert c["nonrigid_o7_rays"] == []
        assert c["rigid_o7_count"] == 13 and c["rigid_e3_count"] == 45
        assert c["unimodular_rigid_e3_count"] == 45
        assert c["delta0_full_H2_zero_flux_e3_count"] == 45
        assert c["delta0_full_H2_neutral_rank"] == 58
        assert c["mirror_dual_vertices_snf"] == [1, 1, 1, 2]
        assert c["complementary_plus_S_snf"] == [1, 1, 1, 2]
        assert c["complementary_snf"] == [1, 1, 1, 6]
        assert c["forced_companion_volumes_tau_so8_6_e3_1_s_0"] == ["3", "3", "3", "120"]

    for mid in ("KS_75_3_08_CASE1_R11_7ca1d8c1", "KS_75_3_08_CASE1_R13_28674cd5"):
        c = idx2_by_mark[mid]
        assert c["nonrigid_o7_rays"] == []
        assert c["rigid_o7_count"] == 17 and c["rigid_e3_count"] == 57
        assert c["unimodular_rigid_e3_count"] == 57
        assert c["delta0_full_H2_zero_flux_e3_count"] == 57
        assert c["delta0_full_H2_neutral_rank"] == 74

    # 4. Independently replay all 210 B1c KS_106_4_17 R19/R30 Castelnuovo surfaces from raw orig_sub_gram & orig_sub_K
    b1c_by_mark = {x["mark_id"]: x for x in data["b1c_ks106_castelnuovo_zero_torsion"]}
    assert set(b1c_by_mark.keys()) == {
        "KS_106_4_17_CASE1_P2_R19_ef94b3dd",
        "KS_106_4_17_CASE1_P2_R30_5e244fb2",
    }
    b1c_checked = 0
    for m in b1c_by_mark.values():
        assert m["nonzero_dual_t_parities"] == [1]
        assert m["nonrigid_o7_rays"] == [140]
        assert m["rigid_e3_count"] == 82 and m["rigid_o7_count"] == 23
        assert m["unimodular_rigid_e3_count"] == 82
        assert m["delta0_full_H2_zero_flux_e3_count"] == 82
        assert m["delta0_full_H2_neutral_rank"] == 105 == m["delta0_full_rank_target"]
        assert m["unproved_surfaces"] == []
        assert m["certified_rational_count"] == len(m["surfaces"]) == 105
        for surf in m["surfaces"]:
            _replay_castelnuovo_surface_from_raw_gram(surf, max_steps=2)
            b1c_checked += 1
    assert b1c_checked == 210

    # 5. Verify prior B2 pinned artifacts remain byte-identical
    assert (
        hashlib.sha256((ROOT / "design_gate.json").read_bytes()).hexdigest()
        == "0762d0ec6172bf85bcf06faa8c0743e7263ac498914d2aee364a8631b0a984a7"
    )
    assert (
        hashlib.sha256((ROOT / "case1_p2_handoff_evaluated.json").read_bytes()).hexdigest()
        == "c25d95e505cd5dd50cd0eb8312858c2ff502a00f715b9a9877b557295e249a56"
    )
    assert (
        hashlib.sha256((ROOT / "case1_crosswalk_and_primal_rays.json").read_bytes()).hexdigest()
        == "a479941ad7f5efcc267900f8fc81d557e5a684c8bd566faa7c979349c7fa67ba"
    )
