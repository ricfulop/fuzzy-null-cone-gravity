"""Immutable Task 0 pre-registered falsification gate and adversarial mutation test suite for W26-3E.

Tests both valid physical outcomes (GEOMETRIC_FLUX_REALIZED_PASS and SCOPED_OBSTRUCTION)
plus 12 adversarial mutations that MUST all be rejected as GATE_ERROR.
"""
from __future__ import annotations

from pathlib import Path
import sys
import pytest

LANE_DIR = Path(__file__).resolve().parent
if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))

import verdict as v


def _make_base_entry(bid: str, tgt: dict) -> dict:
    u = tgt["five_M_upper"]
    gram3 = [
        [f"{u[0]}/5", f"{u[1]}/5", f"{u[2]}/5"],
        [f"{u[1]}/5", f"{u[3]}/5", f"{u[4]}/5"],
        [f"{u[2]}/5", f"{u[4]}/5", f"{u[5]}/5"],
    ]
    return {
        "base_id": bid,
        "chi_Y4": tgt["chi_Y4"],
        "chi_over_24": tgt["chi_over_24"],
        "c2_sq_hrr": tgt["c2_sq_hrr"],
        "c2_sq_vertical_proj": tgt["c2_sq_hrr"],
        "c2_sq_mod_8": tgt["c2_sq_mod_8"],
        "h22_vert_rank": tgt["h22_vert_rank"],
        "chirality_gram_3x3": gram3,
        "G4_alg_squared": tgt["G4_alg_squared"],
        "n_D3_without_hypercharge": tgt["n_D3_without_hypercharge"],
        "hypercharge_geometry": {
            "c_curve_S": [0, -1, 1] + [0] * (tgt["dp_n"] - 2),
            "c_squared": -2,
            "c_perp_pic_B": True,
            "c_dot_T10": 0,
            "c_dot_M5": 0,
            "abs_c_dot_C1": 1,
            "stueckelberg_massless_verified": True,
        },
        "geometric_cycles_audited": [
            {
                "family_id": "vertical_divisor_products",
                "hodge_component": "vertical",
                "construction_type": "divisor_intersection",
                "defining_equations": "D_a = 0 cap D_b = 0 on Y_4",
                "cycle_count": tgt["h22_vert_rank"],
                "wu_parity_all_pass": True,
                "smoothness_verified": True,
                "gauge_preserving_verified": True,
            },
            {
                "family_id": "split_higgs_and_hypercharge",
                "hodge_component": "remainder",
                "construction_type": "split_curve_p1_fibration",
                "defining_equations": "E_2 = 0 cap K+v = 0 over C_1; w_Y over c = E_1 - E_2",
                "cycle_count": 2,
                "wu_parity_all_pass": True,
                "smoothness_verified": True,
                "gauge_preserving_verified": True,
            },
            {
                "family_id": "bcv_complete_intersection_surfaces",
                "hodge_component": "horizontal_algebraic",
                "construction_type": "complete_intersection_surface",
                "defining_equations": "u = w = rho = 0 inside P_{tau_{4,1}} = 0",
                "cycle_count": 1,
                "wu_parity_all_pass": True,
                "smoothness_verified": True,
                "gauge_preserving_verified": True,
            },
        ],
        "flux_realization_status": "OBSTRUCTED",
        "obstruction_certificate": {
            "obstruction_codes": ["GEOMETRIC_CYCLE_SPAN_NO_SOLUTION"],
            "exact_witness_summary": "Synthetic valid obstruction fixture",
            "tested_cycle_count": 10,
            "survivors_count": 0,
            "open_scope_note": "Transcendental non-complete-intersection horizontal Hodge loci remain open.",
        },
    }


def _make_valid_obstructed_payload() -> dict:
    gate = v.strict_load_json_file(v.GATE_PATH)
    return {
        "schema_version": 1,
        "track_id": "W26-3E",
        "control_classification": "physical",
        "upstream_c1b_commit": gate["upstream_c1b_readonly_commit"],
        "origin_main_commit": gate["origin_main_commit"],
        "quarantined_commits_excluded": True,
        "link4_status": "OPEN",
        "non_overclaiming_flags": dict(gate["guardrails"]["mandatory_non_overclaiming_flags"]),
        "compute_budget": {"remote_spend_usd": 0, "tracked_runs_count": 0},
        "bases": [_make_base_entry(bid, tgt) for bid, tgt in gate["pinned_target_bases"].items()],
        "lean_certificate": {
            "lean_version": "4.36.0",
            "zero_imports": True,
            "zero_sorry_and_forbidden_tokens": True,
            "zero_custom_axioms": True,
            "theorem_count": 16,
            "live_mutations_killed": 10,
            "axioms_used": ["propext", "Quot.sound"],
        },
        "figure_verification": {
            "pdf_path": "figures/w26_3E_hodge_flux_summary.pdf",
            "png_path": "figures/w26_3E_hodge_flux_summary.png",
            "dpi": 300,
            "arial_only_pdffonts_verified": True,
            "forbidden_fonts_found": [],
        },
        "open_scope_limits": [
            "Link 4 remains OPEN and untouched.",
            "Dim-5 proton decay is not protected by Z_2 matter parity (Erratum 25).",
        ],
    }


def _make_valid_realized_b7_cert() -> dict:
    """Synthetic self-consistent realized certificate on B7 (chi/24=91, c2^2=1208) for gate-reachability testing."""
    # 2x2 diagonal even unimodular-like geometric basis: M = diag(2, 60), c2 = (22, 2) -> c2^T M c2 = 2*484 + 60*4 = 968 + 240 = 1208!
    # Wait: check Wu parity: M[0][0]=2 === c2_p0 = 44 (mod 2); M[1][1]=60 === c2_p1 = 120 (mod 2).
    # Choose G4 = (1, 1) -> shifted = G4 + c2/2 = (12, 2) in Z^2!
    # G4^2 = 2*1 + 60*1 = 62 -> N_D3 = 91 - 31 = 60 in Z_{>=0}!
    # Hypercharge k=1 with 60*1^2 = 60 -> vertical=2, remainder=60, horizontal=0, cross=0 -> sum=62!
    return {
        "uses_unmarked_abstract_lattice": False,
        "cycle_basis": [
            {
                "cycle_id": "Sigma_vert_test",
                "hodge_component": "vertical",
                "construction_type": "divisor_intersection",
                "defining_equations": "D_1 = 0 cap D_2 = 0",
                "effective_factors_verified": True,
                "smoothness_verified": True,
                "w_gvw_hodge_locus_verified": True,
                "adjunction_self_intersection": 2,
                "c2_pairing": 44,
            },
            {
                "cycle_id": "Sigma_hyp_test",
                "hodge_component": "remainder",
                "construction_type": "hypercharge_p1_fibration",
                "defining_equations": "w_Y fibered over c = E_1 - E_2",
                "effective_factors_verified": True,
                "smoothness_verified": True,
                "w_gvw_hodge_locus_verified": True,
                "adjunction_self_intersection": 60,
                "c2_pairing": 120,
            },
        ],
        "gram_matrix": [[2, 0], [0, 60]],
        "c2_coords_in_basis": ["22", "2"],
        "G4_coords_in_basis": ["1", "1"],
        "shifted_flux_coords_in_basis": ["12", "2"],
        "transversality_pairings_D_D": ["0", "0", "0"],
        "transversality_pairings_U_D": ["0", "0"],
        "su5_cartan_base_pairings": ["0", "0", "0", "0"],
        "G4_squared": "62",
        "N_D3": "60",
        "chiralities": {
            "chi_10": "3",
            "chi_5bar_M": "3",
            "chi_H_C1": "0",
            "chi_H_C2": "0",
            "su5_cubic_anomaly": "0",
        },
        "hypercharge_k": 1,
        "hypercharge_flux_squared": "60",
        "massless_u1_y_verified": True,
        "hodge_decomposition": {
            "vertical_norm_sq": "2",
            "remainder_norm_sq": "60",
            "horizontal_norm_sq": "0",
            "cross_terms_norm_sq": "0",
        },
    }


def _make_valid_realized_payload() -> dict:
    doc = _make_valid_obstructed_payload()
    for b in doc["bases"]:
        if b["base_id"] == "B7_BlL4_BlL3_B0_dP4_FlatOptB":
            b["flux_realization_status"] = "REALIZED"
            del b["obstruction_certificate"]
            b["realized_flux_certificate"] = _make_valid_realized_b7_cert()
    return doc


def test_valid_scoped_obstruction_passes_gate() -> None:
    res = v.evaluate_results(_make_valid_obstructed_payload())
    assert res["gate_ok"] is True
    assert res["overall_verdict"] == "SCOPED_OBSTRUCTION"
    assert len(res["obstructed_bases"]) == 4


def test_valid_geometric_flux_realized_passes_gate() -> None:
    res = v.evaluate_results(_make_valid_realized_payload())
    assert res["gate_ok"] is True
    assert res["overall_verdict"] == "GEOMETRIC_FLUX_REALIZED_PASS"
    assert res["realized_bases"] == ["B7_BlL4_BlL3_B0_dP4_FlatOptB"]


def test_mutation_01_freed_witten_half_integer_violation() -> None:
    doc = _make_valid_realized_payload()
    cert = doc["bases"][3]["realized_flux_certificate"]
    cert["G4_coords_in_basis"] = ["1/2", "1"]
    cert["shifted_flux_coords_in_basis"] = ["23/2", "2"]
    cert["G4_squared"] = "121/2"
    cert["N_D3"] = "243/4"
    res = v.evaluate_results(doc)
    assert res["overall_verdict"] == "GATE_ERROR"
    assert any("Freed-Witten shifted integrality violated" in e for e in res["errors"])


def test_mutation_02_wu_parity_violation() -> None:
    doc = _make_valid_realized_payload()
    cert = doc["bases"][3]["realized_flux_certificate"]
    cert["cycle_basis"][0]["c2_pairing"] = 45
    res = v.evaluate_results(doc)
    assert res["overall_verdict"] == "GATE_ERROR"
    assert any("Wu parity violation" in e for e in res["errors"])


def test_mutation_03_transversality_violation() -> None:
    doc = _make_valid_realized_payload()
    doc["bases"][3]["realized_flux_certificate"]["transversality_pairings_U_D"] = ["0", "1"]
    res = v.evaluate_results(doc)
    assert res["overall_verdict"] == "GATE_ERROR"
    assert any("transversality_pairings_U_D" in e for e in res["errors"])


def test_mutation_04_negative_d3_tadpole_violation() -> None:
    doc = _make_valid_realized_payload()
    cert = doc["bases"][3]["realized_flux_certificate"]
    cert["G4_coords_in_basis"] = ["1", "2"]
    cert["shifted_flux_coords_in_basis"] = ["12", "3"]
    cert["G4_squared"] = "242"
    cert["N_D3"] = "-30"
    cert["hodge_decomposition"]["remainder_norm_sq"] = "240"
    res = v.evaluate_results(doc)
    assert res["overall_verdict"] == "GATE_ERROR"
    assert any("D3 tadpole bound violated" in e for e in res["errors"])


def test_mutation_05_massive_u1_hypercharge_violation() -> None:
    doc = _make_valid_realized_payload()
    doc["bases"][3]["hypercharge_geometry"]["c_perp_pic_B"] = False
    res = v.evaluate_results(doc)
    assert res["overall_verdict"] == "GATE_ERROR"
    assert any("massless U(1)_Y" in e for e in res["errors"])


def test_mutation_06_wrong_generation_chirality() -> None:
    doc = _make_valid_realized_payload()
    doc["bases"][3]["realized_flux_certificate"]["chiralities"]["chi_10"] = "2"
    res = v.evaluate_results(doc)
    assert res["overall_verdict"] == "GATE_ERROR"
    assert any("chi_10" in e for e in res["errors"])


def test_mutation_07_unmarked_abstract_lattice_proxy_rejected() -> None:
    doc = _make_valid_realized_payload()
    cert = doc["bases"][3]["realized_flux_certificate"]
    cert["uses_unmarked_abstract_lattice"] = True
    cert["cycle_basis"][1]["construction_type"] = "abstract_unimodular_lattice"
    res = v.evaluate_results(doc)
    assert res["overall_verdict"] == "GATE_ERROR"
    assert any("unmarked abstract lattice" in e for e in res["errors"])
    assert any("forbidden or uncertified construction_type" in e for e in res["errors"])


def test_mutation_08_link4_not_open_rejected() -> None:
    doc = _make_valid_obstructed_payload()
    doc["link4_status"] = "CLOSED"
    res = v.evaluate_results(doc)
    assert res["overall_verdict"] == "GATE_ERROR"
    assert any("link4_status" in e for e in res["errors"])


def test_mutation_09_decimal_float_proxy_in_exact_rational_rejected() -> None:
    doc = _make_valid_obstructed_payload()
    doc["bases"][0]["G4_alg_squared"] = "2.083704"
    res = v.evaluate_results(doc)
    assert res["overall_verdict"] == "GATE_ERROR"
    assert any("decimal/float" in e for e in res["errors"])


def test_mutation_10_rfc8259_nan_rejected() -> None:
    with pytest.raises(ValueError, match="Non-RFC-8259"):
        v.strict_load_json_text('{"x": NaN}')


def test_mutation_11_lean_insufficient_theorems_or_custom_axiom_rejected() -> None:
    doc = _make_valid_obstructed_payload()
    doc["lean_certificate"]["theorem_count"] = 13
    doc["lean_certificate"]["axioms_used"] = ["propext", "Classical.choice"]
    res = v.evaluate_results(doc)
    assert res["overall_verdict"] == "GATE_ERROR"
    assert any("theorem_count=13" in e for e in res["errors"])
    assert any("disallowed Lean axioms" in e for e in res["errors"])


def test_mutation_12_non_arial_font_or_tampered_c1b_pin_rejected() -> None:
    doc = _make_valid_obstructed_payload()
    doc["figure_verification"]["forbidden_fonts_found"] = ["DejaVuSans"]
    doc["bases"][0]["chi_Y4"] = "3295"
    res = v.evaluate_results(doc)
    assert res["overall_verdict"] == "GATE_ERROR"
    assert any("forbidden_fonts_found" in e for e in res["errors"])
    assert any("chi_Y4=3295" in e for e in res["errors"])
