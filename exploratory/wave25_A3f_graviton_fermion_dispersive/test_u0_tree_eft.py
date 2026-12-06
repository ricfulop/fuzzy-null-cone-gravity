"""Unit tests for Wave 25 A3f Unit U0 (Exact Einstein-Dirac Tree & EFT Selection Rules)."""
from __future__ import annotations

import json
import pathlib

import a3f_tree_eft as u0_mod

HERE = pathlib.Path(__file__).resolve().parent
U0_JSON = HERE / "results" / "u0_tree_eft.json"


def _reject_const(token: str) -> None:
    raise ValueError(f"Non-RFC-8259 JSON constant: {token}")


def test_u0_serialized_and_live_exact_qi_and_selection_rules():
    ser = json.loads(U0_JSON.read_text(encoding="utf-8"), parse_constant=_reject_const)
    assert ser["grade"] == "VERIFIED_PASS"
    assert ser["exact_qi_feynman_checks"]["all_exact_qi"] is True
    assert ser["exact_qi_feynman_checks"]["mutations_killed"] == 4
    assert ser["exact_qi_feynman_checks"]["massive_dirac_check"]["ward_exact_zero"] is True
    assert ser["exact_qi_feynman_checks"]["crossed_annihilation"]["forbidden_12_channels_exact_zero"] is True
    assert all(
        v == "1"
        for v in ser["exact_qi_feynman_checks"]["crossed_annihilation"]["nonzero_4_channel_ratios"].values()
    )
    assert ser["mpmath_60digit_and_a3a_crosscheck"]["within_1e_45"] is True
    assert ser["mpmath_60digit_and_a3a_crosscheck"]["a3a_forward_crosscheck_ok"] is True

    eft = ser["eft_selection_rules"]
    assert eft["selection_rules_proved"] is True
    assert eft["theorem_u0_1a_zero_nonminimal_weyl_3pt_h_psi_psibar"] is True
    assert eft["theorem_u0_1a_minimal_einstein_dirac_3pt_count"] == 4
    assert eft["theorem_u0_1a_photon_wff_control_exponents"] == [2, 2, 0]
    assert eft["theorem_u0_1a_photon_wff_control_is_local_weyl"] is True
    assert eft["theorem_u0_1b_weyl_sigma_sigma_identically_zero_all_10_basis"] is True
    assert eft["theorem_u0_2_4pt_minimal_local_degrees"]["elastic_Jz_3_2"]["min_spinor_degree"] == 8
    assert eft["theorem_u0_2_4pt_minimal_local_degrees"]["elastic_Jz_5_2"]["min_spinor_degree"] == 8
    assert eft["theorem_u0_2_4pt_minimal_local_degrees"]["single_graviton_flip_chiral_conserving"]["min_spinor_degree"] == 6
    assert eft["theorem_u0_2_4pt_minimal_local_degrees"]["double_chirality_flip"]["min_spinor_degree"] == 5

    # Live recomputation of EFT selection rules and (3,4,5) Ward & amplitude
    live_eft = u0_mod.prove_eft_selection_rules()
    assert live_eft["selection_rules_proved"] is True
    kin = u0_mod._build_massless_angle_kinematics(3, 4, 5)
    amp = u0_mod.compute_hpsi_amp_qi(
        kin["eps1"][+2], kin["eps3"][+2], kin["u2"][+1][0], kin["ubar4"][+1][0],
        kin["p2"], kin["p4"], kin["k1"], kin["k3"],
    )
    assert amp["total"].abs2() * kin["u2"][+1][1] * kin["ubar4"][+1][1] == 12500
