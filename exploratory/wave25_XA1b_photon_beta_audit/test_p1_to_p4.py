"""Unit and integrity tests for Probes P1-P4 of Wave 25 X-A1b34 (@photon A1b-2/3/4 audit)."""
from __future__ import annotations

from fractions import Fraction as Fr
import json
import pathlib

import p1_provenance_replay as p1_mod
import p2_heat_kernel_x1 as p2_mod
import p3_beta_amplitude_map as p3_mod
import p4_handoff_audit as p4_mod
from verdict import reduce_verdict

AUDIT_DIR = pathlib.Path(__file__).resolve().parent
RESULTS_DIR = AUDIT_DIR / "results"


def _reject_const(token: str) -> None:
    raise ValueError(f"Non-RFC-8259 JSON constant: {token}")


def _load(name: str) -> dict:
    return json.loads((RESULTS_DIR / name).read_text(encoding="utf-8"), parse_constant=_reject_const)


def test_p1_serialized_and_live_fast_replay():
    ser = _load("p1_provenance.json")
    assert ser["all_sha256_match"] is True
    assert ser["pinned_sha256_count"] == 6
    assert ser["gate_amendment_applied"] == "design_gate_amendment_01.json"
    assert ser["hygiene"]["hygiene_clean"] is True
    assert ser["readonly_pytest_replay"]["scope"] == "full"
    assert ser["readonly_pytest_replay"]["passed_count"] == 69
    assert ser["readonly_pytest_replay"]["failed_count"] == 0
    assert ser["readonly_pytest_replay"]["skipped_count"] == 0
    assert ser["readonly_pytest_replay"]["warnings_count"] == 0
    assert ser["readonly_pytest_replay"]["mirror_unchanged_after_replay"] is True
    assert ser["report_internal_consistency"]["report_internal_sign_contradiction_detected"] is True
    assert ser["grade"] == "PASS_WITH_CORRECTIONS"

    # Live fast verification of the 4 core audited A1b SHA-256 pins (immutable across post-audit
    # Erratum E1 updates to report.md/reproduce.py) + target mirror hygiene + fast read-only tests
    live = p1_mod.check_live_core_pins_and_replay()
    assert live["core_a1b_4_files_sha256_match"] is True
    assert live["hygiene_clean"] is True
    assert live["target_fast_tests_pass"] is True
    assert live["passed_count"] > 0
    assert live["mirror_unchanged"] is True


def test_p2_serialized_and_live_symbolic_x1_and_anchors():
    ser = _load("p2_heat_kernel.json")
    assert ser["grade"] == "VERIFIED_PASS"
    assert ser["x1_identity_proved"] is True
    assert ser["x1_and_weyl_symbolic_proof"]["part_a_x1_bianchi_exact_zero"] is True
    assert ser["x1_and_weyl_symbolic_proof"]["part_b_commutator_exact_zero"] is True
    assert ser["x1_and_weyl_symbolic_proof"]["weyl_projection_symbolic_exact_zero"] is True
    assert ser["x1_and_weyl_symbolic_proof"]["all_pointwise_residuals_zero"] is True
    assert ser["a4_charge_screening_calibration"]["matches_canonical_beta_functions"] is True
    assert ser["a6_vassilevich_derivation"]["dirac_euclidean_mtw"] == {
        "RFF": "-1/144", "P": "13/360", "Q_MTW": "-1/360", "J2": "-1/30"
    }
    assert ser["a6_vassilevich_derivation"]["scalar_minimal_euclidean_mtw"] == {
        "RFF": "1/288", "P": "1/360", "Q_MTW": "1/720", "J2": "-1/240"
    }
    assert ser["a6_vassilevich_derivation"]["conformal_xi_vanishes"] is True
    assert ser["physical_sign_anchors"]["anchor1_matches_hmrv_eq_1_10"] is True
    assert ser["physical_sign_anchors"]["anchor2_qed_radial_superluminal_requires_positive_beta_mp"] is True
    assert ser["physical_sign_anchors"]["anchor3_matches_hmrv_eqs_3_60_3_61"] is True
    assert ser["physical_sign_anchors"]["confirmed_mostly_plus_mtw_beta_alpha_over_pi_m2"] == {
        "dirac": "1/360",
        "complex_scalar": "-1/720",
    }
    assert ser["mutation_checks"]["all_mutations_detected"] is True

    # Live recomputation of symbolic X1 & Weyl proof + a4 + a6
    x1_live = p2_mod.prove_x1_and_weyl_symbolic()
    assert x1_live["part_a_x1_bianchi_exact_zero"] is True
    assert x1_live["part_b_commutator_exact_zero"] is True
    assert x1_live["weyl_projection_symbolic_exact_zero"] is True


def test_p3_serialized_and_live_exact_rational_amplitudes():
    ser = _load("p3_beta_map.json")
    assert ser["grade"] == "VERIFIED_PASS"
    assert ser["weyl_symmetries"]["all_ok"] is True
    assert ser["ward_and_conservation"]["all_ok"] is True
    assert ser["all_four_hmrv_terms_exact"] is True
    assert ser["signed_phase_check_ok"] is True
    assert len(ser["pythagorean_angle_checks"]) == 3
    for ang in ser["pythagorean_angle_checks"]:
        assert ang["all_signed_ratios_equal_plus_one"] is True
        assert ang["parity_exact"] is True
    assert ser["mutations"]["W_to_R_all_3_angles"]["f_beta2_ratios"] == ["6/5", "6/5", "6/5"]
    assert ser["mutations"]["W_to_R_all_3_angles"]["detected"] is True
    assert ser["mutations"]["scale_beta_by_2"]["detected"] is True
    assert ser["mutations"]["flip_beta_sign"]["h_beta1_ratio"] == "-1"
    assert ser["mutations"]["flip_beta_sign"]["detected"] is True

    # Live recomputation at (3, 4, 5)
    live_345 = p3_mod.compute_channel_amplitudes(3, 4, 5, use_weyl=True)
    assert live_345["all_signed_ratios_equal_plus_one"] is True
    assert live_345["channels"]["h_pppm"]["beta^1"]["signed_ratio"] == "1"


def test_p4_serialized_and_live_handoff_and_impossibility():
    ser = _load("p4_handoff.json")
    assert ser["grade"] == "PASS_WITH_CORRECTIONS"
    assert ser["all_species_entries_exact_in_magnitude_and_relative_sign"] is True
    assert ser["all_species_entries_match_hmrv_mostly_plus_sign"] is False
    assert ser["dirac_over_scalar_ratio_exact"] is True
    assert ser["factor2_impossibility_proved"] is True
    assert ser["cross_source_consistent"] is False
    assert ser["species_audit"]["dirac"]["hmrv_over_true_mostly_plus_mtw_ratio"] == "-1/2"
    assert ser["species_audit"]["complex_scalar"]["hmrv_over_true_mostly_plus_mtw_ratio"] == "-1/2"
    assert ser["rescaling_impossibility_proof"]["joint_positive_real_solutions_qed"] == 0
    assert ser["rescaling_impossibility_proof"]["joint_positive_real_solutions_sqed"] == 0
    assert ser["post_audit_erratum_e1_v2_closure"]["available"] is True
    assert ser["post_audit_erratum_e1_v2_closure"]["major_sign_01_closed_in_v2"] is True
    assert ser["post_audit_erratum_e1_v2_closure"]["dirac_beta"] == "1/360"
    assert ser["post_audit_erratum_e1_v2_closure"]["complex_scalar_beta"] == "-1/720"

    live = p4_mod.run_p4()
    assert live["grade"] == ser["grade"]
    assert live["species_audit"] == ser["species_audit"]
    assert live["rescaling_impossibility_proof"] == ser["rescaling_impossibility_proof"]
    assert live["post_audit_erratum_e1_v2_closure"] == ser["post_audit_erratum_e1_v2_closure"]


def test_provisional_p1_to_p4_verdict_is_incomplete_until_p5_lean():
    grades = {
        "P1": _load("p1_provenance.json")["grade"],
        "P2": _load("p2_heat_kernel.json")["grade"],
        "P3": _load("p3_beta_map.json")["grade"],
        "P4": _load("p4_handoff.json")["grade"],
        "P5": "OPEN",
    }
    v = reduce_verdict(grades)
    assert v["overall_verdict"] == "AUDIT_INCOMPLETE"
    assert v["link1_full_pass_granted"] is False
    # Once P5 = VERIFIED_PASS lands, overall verdict becomes AUDIT_VERIFIED_WITH_CORRECTIONS
    grades["P5"] = "VERIFIED_PASS"
    v_final = reduce_verdict(grades)
    assert v_final["overall_verdict"] == "AUDIT_VERIFIED_WITH_CORRECTIONS"
    assert v_final["link1_full_pass_granted"] is False
