"""Unit tests for Wave 25 A3f Unit U2 (Half-Integer Wigner-d Smeared-in-p Dispersive Bounds)."""
from __future__ import annotations

from fractions import Fraction as Fr
import json
import pathlib

import a3f_dispersive_bounds as u2_mod

HERE = pathlib.Path(__file__).resolve().parent
U2_JSON = HERE / "results" / "u2_dispersive_bounds.json"


def _reject_const(token: str) -> None:
    raise ValueError(f"Non-RFC-8259 JSON constant: {token}")


def test_u2_serialized_and_live_identities_continuum_and_mutation():
    ser = json.loads(U2_JSON.read_text(encoding="utf-8"), parse_constant=_reject_const)
    assert ser["grade"] == "CERTIFIED_FINITE_WINDOW"
    assert ser["uniform_all_spin_tail_certified"] is False
    assert ser["sum_rule_identities"]["all_identities_exact"] is True
    assert ser["sum_rule_identities"]["b4_graviton_double_pole_identically_zero"] is True
    assert ser["sum_rule_identities"]["b4_meromorphic_v_laurent_criterion_ok"] is True
    assert ser["sum_rule_identities"]["moments_exact"] == {
        "M1": "1/120", "M3": "1/4480", "M5": "1/80640", "M3_over_M1": "3/112"
    }
    assert ser["sum_rule_identities"]["c2_moment_coeffs_exact"] == {
        "M7": "1/1013760", "pure_M5_over_M1": "1/672", "ortho_c2_coeff": "-19/15312"
    }
    assert ser["sum_rule_identities"]["ortho_c1_free_coeffs"] == {"a0": "56/29", "a1": "-1008/29"}

    cert = ser["continuum_finite_spin_certification"]
    assert cert["pure_positive_alpha_7_10"]["all_certified"] is True
    assert cert["pure_positive_alpha_7_10"]["total_half_integer_spins_certified"] == 112
    assert cert["pure_positive_alpha_7_10"]["channel_pairs_beta_k_count"] == 112
    assert cert["pure_positive_alpha_7_10"]["distinct_half_integer_spins_J_count"] == 57
    assert abs(cert["pure_positive_alpha_7_10"]["exact_endpoint_k55_beta5_x1_minus_tail"] - 3.077096332965e-6) < 1e-12
    assert cert["pure_positive_alpha_7_10"]["upper_bound_prefactor"] == "1200/7"
    assert cert["ortho_c1_free_alpha_3_10"]["all_certified"] is True
    assert cert["ortho_c1_free_alpha_3_10"]["total_half_integer_spins_certified"] == 112
    assert cert["ortho_c1_free_alpha_3_10"]["channel_pairs_beta_k_count"] == 112
    assert cert["ortho_c1_free_alpha_3_10"]["distinct_half_integer_spins_J_count"] == 57
    assert abs(cert["ortho_c1_free_alpha_3_10"]["exact_endpoint_k55_beta5_x1_minus_tail"] - 4.238277828324e-6) < 1e-12
    assert cert["ortho_c1_free_alpha_3_10"]["upper_bound_prefactor"] == "400"
    assert cert["overtight_mutation_control_ortho_alpha_4_10_k6_beta5"]["rejected_as_expected"] is True

    assert ser["bessel_large_j_and_m_ir"]["bessel_large_j_matched"] is True
    h0_row = [r for r in ser["bessel_large_j_and_m_ir"]["m_ir_sensitivity_table"] if r["label"] == "H0_over_me"][0]
    assert h0_row["m_ir_over_M"].startswith("2.811989")
    assert "explicit_premises" in ser and "[v]N(v, t) = 0" in ser["explicit_premises"]["local_graviton_pole_criterion"]
    assert ser["sm_positive_control"]["all_sm_positive_controls_inside_cone"] is True
    assert ser["sm_positive_control"]["top_higgs_ir_finite"]["strictly_inside_causal_cone"] is True

    # Live verification of exact sum-rule identities + live continuum certification at k=55 + live mutation rejection
    live_id = u2_mod.prove_sum_rule_identities_exact()
    assert live_id["all_identities_exact"] is True

    c55 = u2_mod.build_exact_kernel_poly(55, 5, Fr(3, 10), Fr(56, 29), Fr(-1008, 29), N_geom=16)
    t55 = u2_mod.geometric_tail_upper_bound(Fr(3, 10), Fr(56, 29), Fr(-1008, 29), 5, N_geom=16)
    r55 = u2_mod.certify_spin_poly_continuum(c55, t55, iv_dps=75, max_boxes=400)
    assert r55["certified"] is True and r55["min_iv_lb"] > 0

    c_mut = u2_mod.build_exact_kernel_poly(6, 5, Fr(4, 10), Fr(56, 29), Fr(-1008, 29), N_geom=16)
    t_mut = u2_mod.geometric_tail_upper_bound(Fr(4, 10), Fr(56, 29), Fr(-1008, 29), 5, N_geom=16)
    r_mut = u2_mod.certify_spin_poly_continuum(c_mut, t_mut, iv_dps=75, max_boxes=400)
    assert r_mut["certified"] is False
    assert r_mut["reason"] == "provably_nonpositive_subinterval"
