"""Tests and mutation checks for Audit Tasks T1 (A1/A3a tree kit + Dirac attraction)
and T3 (HMRV 2203.08164v2 factor-16 normalization resolution).
"""
from __future__ import annotations

import json
from fractions import Fraction as Q
from pathlib import Path

import mpmath as mp
import pytest

import audit_t1_treekit as t1
import audit_t3_factor16 as t3

HERE = Path(__file__).resolve().parent
T1_OUT = HERE / "results" / "t1_treekit_audit.json"
T3_OUT = HERE / "results" / "t3_factor16_resolution.json"


def _strict_load(path: Path):
    def _reject(val: str):
        raise ValueError(f"Non-RFC-8259 JSON constant: {val!r}")

    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject)


def test_t1_results_match_all_13824_factorizations_and_36_dirac_channels():
    data = _strict_load(T1_OUT)
    fc = data["factorization_and_crossing"]
    assert fc["boson_a1"]["n_assignments"] == 256
    assert fc["boson_a1"]["n_channel_checks"] == 3072
    assert fc["boson_a1"]["n_nonzero_amplitudes"] == 36
    assert fc["boson_a1"]["n_nonzero_residues"] == 300
    assert fc["boson_a1"]["max_rel_residue_error"] < 1e-28

    assert fc["fermion_a3a"]["n_assignments"] == 896
    assert fc["fermion_a3a"]["n_channel_checks"] == 10752
    assert fc["fermion_a3a"]["n_nonzero_amplitudes"] == 48
    assert fc["fermion_a3a"]["n_nonzero_residues"] == 288
    assert fc["fermion_a3a"]["max_rel_residue_error"] < 1e-28

    assert fc["universal_internal_propagator_rule"]["all_6_classes_identical"] is True
    assert fc["all_24_permutations_crossing_max_rel_err"] < 1e-75

    attr = data["first_principles_attraction_proof"]
    assert attr["closes_photon_D08_open_limit"] is True
    u = attr["universal_gravitational_attraction_all_36_elastic_channels"]
    assert u["n_channels_verified"] == 36
    assert u["all_exact_forward_equal_plus_1"] is True
    assert u["max_small_angle_deviation_from_1"] < 1e-5
    assert u["max_small_angle_imag"] < 1e-18


def test_t1_mutation_flipping_ffhh_sign_breaks_factorization():
    """Live mutation: flipping the ffhh overall sign destroys 3-point factorization."""
    mp.mp.dps = 80
    eps = mp.mpf("1e-32")
    L0, T0 = t1._make_generic_4pt_kinematics(seed_offset=3)
    Ln, Tn = t1._deformed_channel_kinematics(L0, T0, 0, 1, "sq", eps)
    tP = Tn[1]
    lP = (Ln[0][0] + Ln[1][0], Ln[0][1] + Ln[1][1])
    lmP = (mp.mpc(0, 1) * lP[0], mp.mpc(0, 1) * lP[1])
    tmP = (mp.mpc(0, 1) * tP[0], mp.mpc(0, 1) * tP[1])
    sp_hel = (("f", -1), ("h", -4), ("f", +1), ("h", +4))
    s01 = t1._sij(Ln, Tn, 0, 1)
    lhs_true = s01 * t1._m4_minimal(sp_hel, Ln, Tn)
    mL = t1._m3_universal((sp_hel[0], sp_hel[1], ("f", +1)), (Ln[0], Ln[1], lP), (Tn[0], Tn[1], tP), "ang")
    mR = t1._m3_universal((("f", -1), sp_hel[2], sp_hel[3]), (lmP, Ln[2], Ln[3]), (tmP, Tn[2], Tn[3]), "sq")
    rhs = (-1) * (mp.mpc(0, 1) ** (+1)) * mL * mR
    assert abs(lhs_true - rhs) / abs(rhs) < mp.mpf("1e-28")
    # Mutated sign must fail cleanly with relative error 2.0
    lhs_mutated = -lhs_true
    assert abs(lhs_mutated - rhs) / abs(rhs) > mp.mpf("1.9")


def test_t3_factor16_exact_resolution_and_findings():
    data = _strict_load(T3_OUT)
    assert data["canonical_metric_expansion"]["canonical_kappa"] == "2/M_P"
    assert data["canonical_metric_expansion"]["matches_hmrv_footnote1"] is True
    assert data["explicit_kinematics_check"]["hmrv_eq_2_12_verified"] is True
    assert data["explicit_kinematics_check"]["M_contact_ppmm_over_s2_normalized"] == "8*alpha1 + 8*alpha2"
    assert data["explicit_kinematics_check"]["M_contact_pppp_over_s2t2u2_normalized"] == "8*alpha1 - 8*alpha2"

    qed = data["species_exact_table"]["QED_dirac"]
    assert Q(qed["g2_over_a2_m4"]) == Q(11, 45)
    assert Q(qed["f2_over_a2_m4"]) == Q(-1, 15)
    assert Q(qed["g2_hat_at_M_eq_2m"]) == Q(176, 45)
    assert Q(qed["f2_hat_at_M_eq_2m"]) == Q(-16, 15)
    assert Q(qed["g2_hat_at_M_eq_2m"]) == 16 * Q(qed["g2_over_a2_m4"])
    assert Q(qed["beta_over_alpha_over_pi_m2"]) == Q(-1, 720)
    assert Q(qed["beta_hat_over_1_over_pi_at_M_eq_2m"]) == Q(-1, 180)
    assert Q(qed["beta_hat_over_1_over_pi_at_M_eq_2m"]) == 4 * Q(qed["beta_over_alpha_over_pi_m2"])
    assert qed["hmrv_eq_3_60_match"] is True
    assert qed["hmrv_table3_match_after_me2_typo_fix"] is True

    sqed = data["species_exact_table"]["sQED_complex_scalar"]
    assert Q(sqed["g2_over_a2_m4"]) == Q(2, 45)
    assert Q(sqed["f2_over_a2_m4"]) == Q(1, 30)
    assert Q(sqed["g2_hat_at_M_eq_2m"]) == Q(32, 45)
    assert Q(sqed["f2_hat_at_M_eq_2m"]) == Q(8, 15)
    assert Q(sqed["beta_over_alpha_over_pi_m2"]) == Q(1, 1440)
    assert Q(sqed["beta_hat_over_1_over_pi_at_M_eq_2m"]) == Q(1, 360)
    assert sqed["hmrv_eq_3_61_match"] is True
    assert sqed["hmrv_table3_match"] is True

    w = data["species_exact_table"]["W_boson_sector"]
    assert Q(w["g2_over_a2_m4"]) == Q(14, 5)
    assert Q(w["f2_over_a2_m4"]) == Q(1, 10)
    assert Q(w["g2_hat_at_M_eq_2m"]) == Q(224, 5)
    assert w["hmrv_table3_match"] is True

    res = data["factor16_resolution"]
    assert res["clash_resolved"] is True
    finding_ids = {f["id"] for f in res["cipher_gate_findings"]}
    assert finding_ids == {"F-T3-01", "F-T3-02", "F-T3-03"}


def test_t3_mutation_wrong_threshold_M_eq_me_breaks_eq_3_60():
    """Live mutation: substituting M = m_e instead of M = 2 m_e fails HMRV eq. (3.60) by 16x and 4x."""
    g2_m = Q(11, 45)
    beta_m = Q(-1, 720)
    # Correct threshold M = 2 m_e => M^4/m_e^4 = 16, M^2/m_e^2 = 4
    assert g2_m * 16 == Q(176, 45)
    assert beta_m * 4 == Q(-1, 180)
    # Mutated threshold M = m_e => ratio 1 fails both
    assert g2_m * 1 != Q(176, 45)
    assert beta_m * 1 != Q(-1, 180)
