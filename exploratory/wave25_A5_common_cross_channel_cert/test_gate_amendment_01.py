"""Pre-code Amendment 01 verification, reachability, and peer-review closure tests for Wave 25 A5.

Verifies that:
  1. Frozen Task 0 files (design_gate.json, verdict.py) remain byte-identical to commit 13366863.
  2. design_gate_amendment_01.json strictly parses (RFC-8259, no duplicate keys) and pins
     verdict_guarded.py, the promoted cipher_a1_loop handoff, and all 7 supplemental Link 1 pins.
  3. The pre-amendment test_gate._all_certified_fixture() (flagged by @swift-basalt #1748)
     FAILS CLOSED under verdict_guarded.evaluate_all_guarded.
  4. All 4 a5_verdict classes and all 4 slot_status classes are reachable through
     verdict_guarded.evaluate_all_guarded while Erratum 60 keeps link1_global_verdict ==
     LINK1-CONDITIONAL and link1_full_pass_granted is False.
  5. Every pre-code peer-review finding (#1702, #1704, #1719, #1720, #1728, #1748, #1811,
     #1814, #1817, #1818, #1825, #1846, #1860, #1897, #1906, #2344) is enforced by live
     fail-closed mutations.
"""
from __future__ import annotations

from copy import deepcopy
from fractions import Fraction as Q
import hashlib
from pathlib import Path
import pytest

import test_gate
import verdict
import verdict_guarded as vg

HERE = Path(__file__).resolve().parent


def _mock_pending_channel_certs() -> dict:
    """Explicit synthetic mock source-certificate registry for constructive 4-class reachability tests (#3730/#3733)."""
    vtx = vg.MAX_AUDITED_G1C_VERTEX_BTILDE
    return {
        "hpsi_u1_ir_control": {
            "sha256": "a" * 64,
            "max_b_tilde_by_scheme": {sc: f"{(vtx[sc] * 10).numerator}/{(vtx[sc] * 10).denominator}" for sc in verdict.REQUIRED_MIR_SCHEMES},
        },
        "hh_a2b_dd_corridor": {
            "sha256": "b" * 64,
            "max_b_tilde_by_scheme": {sc: f"{(vtx[sc] * 5).numerator}/{(vtx[sc] * 5).denominator}" for sc in verdict.REQUIRED_MIR_SCHEMES},
        },
    }


def _guarded_certified_fixture() -> dict:
    """Complete synthetic fixture satisfying every Amendments 01–06 guarded rule under production code-pinned certs."""
    # Exact complex-scalar ++ 1-loop Gram values (gg=1/60, cr=2/175, hh=8/945, ratio=162/175)
    # used as a valid PSD structural witness; real per-species values are derived in C2.
    m_gg = "1/60"
    m_cr = "2/175"
    m_hh = "8/945"
    det_str = str(Q(m_gg) * Q(m_hh) - Q(m_cr) ** 2)
    ratio_str = str((Q(m_cr) ** 2) / (Q(m_gg) * Q(m_hh)))

    factor_v = "97596155/100000000"
    factor_l = "96188315/100000000"
    binding_factor = min(Q(factor_v), Q(factor_l))
    m_gev = vg.COMMON_M_PRIMARY_GEV

    scheme_vtx = vg.MAX_AUDITED_G1C_VERTEX_BTILDE
    scheme_lumen = vg.MAX_AUDITED_LUMEN_R2_BTILDE
    scheme_a4b = vg.MAX_AUDITED_A4B_M3_BTILDE
    scheme_hpsi = vg.MAX_AUDITED_A3G_HPSI_BTILDE
    scheme_hh = vg.MAX_AUDITED_A2D_HH_BTILDE

    per_scheme = {}
    for sc in verdict.REQUIRED_MIR_SCHEMES:
        bv = scheme_vtx[sc]
        bl = scheme_lumen[sc]
        ba = scheme_a4b[sc]
        bhp = scheme_hpsi[sc]
        bhh = scheme_hh[sc]
        mb_lin = bl * binding_factor
        phys = mb_lin / m_gev
        d_hp = vg.A3G_DELTA_IR_EXACT[sc]
        d_hh = vg.A2D_DELTA_IR_FG4_EXACT[sc]
        per_scheme[sc] = {
            "common_bmax_certified": True,
            "common_c1": "2801/100",
            "common_M_GeV": f"{m_gev.numerator}/{m_gev.denominator}",
            "m_IR_over_M": f"{vg.EXPECTED_MIR_OVER_M[sc].numerator}/{vg.EXPECTED_MIR_OVER_M[sc].denominator}",
            "hpsi_delta_ir_exact": f"{d_hp.numerator}/{d_hp.denominator}",
            "hh_delta_ir_exact": f"{d_hh.numerator}/{d_hh.denominator}",
            "a3g_a_eff_pure_exact": f"{vg.A3G_A_EFF_PURE_EXACT.numerator}/{vg.A3G_A_EFF_PURE_EXACT.denominator}",
            "a2d_a_eff_fg4_exact": f"{vg.A2D_A_EFF_FG4_EXACT.numerator}/{vg.A2D_A_EFF_FG4_EXACT.denominator}",
            "channel_bmax_tilde_caps": {
                "gg_g1c_vertex_route": f"{bv.numerator}/{bv.denominator}",
                "gg_g1c_lumen_route": f"{bl.numerator}/{bl.denominator}",
                "a4b_m3_sm_corridor": f"{ba.numerator}/{ba.denominator}",
                "hpsi_u1_ir_control": f"{bhp.numerator}/{bhp.denominator}",
                "hh_a2b_dd_corridor": f"{bhh.numerator}/{bhh.denominator}",
            },
            "channel_bmax_raw_Mb_caps": {
                "gg_g1c_vertex_route": f"{(bv * Q(factor_v)).numerator}/{(bv * Q(factor_v)).denominator}",
                "gg_g1c_lumen_route": f"{mb_lin.numerator}/{mb_lin.denominator}",
                "a4b_m3_sm_corridor": f"{(ba * binding_factor).numerator}/{(ba * binding_factor).denominator}",
                "hpsi_u1_ir_control": f"{(bhp - 1).numerator}/{(bhp - 1).denominator}",
                "hh_a2b_dd_corridor": f"{bhh.numerator}/{bhh.denominator}",
            },
            "channel_cap_proof_status": {
                ck: "CERTIFIED_IMPACT_PARAMETER_CAP" for ck in vg.REQUIRED_CHANNEL_CAP_KEYS
            },
            "pending_channel_source_pins": {
                "hpsi_u1_ir_control": vg.A3G_HANDOFF_SHA256,
                "hh_a2b_dd_corridor": vg.A2D_HANDOFF_SHA256,
            },
            "binding_channel": "gg_g1c_lumen_route",
            "common_bmax_tilde_dimless": f"{bl.numerator}/{bl.denominator}",
            "coord_factor_vertex_route": factor_v,
            "coord_factor_lumen_region2": factor_l,
            "common_bmax_Mb_linear_dimless": f"{mb_lin.numerator}/{mb_lin.denominator}",
            "common_bmax_lower": f"{mb_lin.numerator}/{mb_lin.denominator}",
            "common_bmax_physical_GeV_inv": f"{phys.numerator}/{phys.denominator}",
        }

    return {
        "C1": {
            "upstream_pins_verified": 10,
            "upstream_pins_total": 10,
            "supplemental_pins_verified": 10,
            "supplemental_pins_total": 10,
            "all_pins_match_frozen_or_promoted": True,
            "ex2_intake_ok": True,
            "convention_contradiction_found": False,
            "beta_w_sourced_to_helix_xa4b_and_a4b": True,
            "beta_w_cited_to_photon_v2": False,
            "w5_euclidean_sign_flip_explicit": True,
            "a1_loop_promotion_pin_recorded": True,
            "checks": {
                "mostly_plus_wick_sign_harmonized": True,
                "factor16_M_2m_consistent": True,
                "planck_8pi_consistent": True,
                "beta_v2_signs_locked": True,
                "zero_quarantine_ancestry": True,
            },
        },
        "C2": {
            "psd_violation_found": False,
            "per_species": {
                sp: {
                    "block_psd_certified": True,
                    "common_intermediate_state_bound": True,
                    "single_nonnegative_measure_used": True,
                    "g2_exact": "1/10",
                    "g0_exact": "1/10",
                    "m_gg_exact": m_gg,
                    "m_cr_exact": m_cr,
                    "m_hh_exact": m_hh,
                    "cs_det_lower": det_str,
                    "cs_ratio_exact": ratio_str,
                }
                for sp in verdict.REQUIRED_SM_SPECIES
            },
            "sm_sum_block_psd_certified": True,
            "scale_coupling_invariance_verified": True,
            "common_measure_verified": True,
            "entry_weight_matrix_psd_pointwise": True,
            "projection_and_pole_scope_explicit": True,
            "hgamma_no_elastic_contact_subtraction": True,
            "hgamma_flip_kernel_crossing_odd": True,
            "fixed_t_positivity_not_claimed": True,
            "separate_entry_weights_used": False,
            "fixed_t_positivity_claimed": False,
        },
        "C3": {
            "corridor_inconsistency_found": False,
            "common_c1": "2801/100",
            "common_M_primary_GeV": f"{m_gev.numerator}/{m_gev.denominator}",
            "common_H0_GeV": f"{vg.COMMON_H0_G2_GEV.numerator}/{vg.COMMON_H0_G2_GEV.denominator}",
            "coordinate_conversion_explicit": True,
            "naive_fixed_t_bound_excluded": True,
            "naive_fixed_t_bound_used": False,
            "p4_l_le_200_scope_preserved": True,
            "per_mir_scheme": per_scheme,
            "sm_positive_control_common_scale_pass": True,
            "rn_wgc_mostly_plus_sign_verified": True,
            "dual_rtail_agreement_verified": True,
        },
        "C4": {
            "mutations_passed": 12,
            "mutations_total": 12,
            "mutation_escaped": False,
            "link1_pass_forged": False,
            "open_blockers_disclosed": True,
            "erratum60_conditional_enforced": True,
            "pumice_counterexample_det": "-95/256",
            "pumice_3x3_counterexample_det": "-49/32",
            "pumice_neg95_over_256_negative_control_passed": True,
            "d35_naive_fixed_t_rejected": True,
            "coord_overclaim_mutation_rejected": True,
            "wrong_beta_w_attribution_rejected": True,
            "a3b_hgamma_scope_verbatim": vg.REQUIRED_A3B_HGAMMA_SCOPE_VERBATIM,
            "a3b_hgamma_confirmed_intake_summary": vg.REQUIRED_A3B_HGAMMA_CONFIRMED_INTAKE_SUMMARY,
            "open_link1_blockers_ledger": deepcopy(list(vg.EXPECTED_OPEN_LINK1_BLOCKERS)),
            "closed_link1_blockers_ledger": deepcopy(list(vg.EXPECTED_CLOSED_LINK1_BLOCKERS)),
        },
        "C5": {
            "compiled_ok": True,
            "axioms_used": ["propext", "Quot.sound"],
            "warnings": 0,
            "sorry_count": 0,
            "native_decide_count": 0,
            "theorem_count": 22,
            "live_mutations_killed": 7,
            "live_mutations_escaped": 0,
            "pumice_counterexample_formalized": True,
            "single_weight_psd_cone_formalized": True,
        },
        "C6": {
            "pytest_failed": 0,
            "pytest_skipped": 0,
            "pytest_warnings": 0,
            "banned_token_hits": 0,
            "control_byte_hits": 0,
            "rfc8259_json_strict": True,
            "figures_arial_only": True,
            "figures_300dpi": True,
            "mirror_diff_zero": True,
            "handoff_tamper_checked": True,
            "input_mutation_checked": True,
            "security_hygiene_clean": True,
            "frozen_gate_13366863_unchanged": True,
            "vendored_provenance_verified": True,
        },
    }


def test_amendment_01_pins_and_frozen_immutability():
    amend = vg.load_json_strict(HERE / "design_gate_amendment_01.json")
    amend2 = vg.load_json_strict(HERE / "design_gate_amendment_02.json")
    amend3 = vg.load_json_strict(HERE / "design_gate_amendment_03.json")
    amend4 = vg.load_json_strict(HERE / "design_gate_amendment_04.json")
    amend5 = vg.load_json_strict(HERE / "design_gate_amendment_05.json")
    amend6 = vg.load_json_strict(HERE / "design_gate_amendment_06.json")
    amend7 = vg.load_json_strict(HERE / "design_gate_amendment_07.json")
    amend8 = vg.load_json_strict(HERE / "design_gate_amendment_08.json")
    amend9 = vg.load_json_strict(HERE / "design_gate_amendment_09.json")
    assert amend["amendment_id"] == "design_gate_amendment_01"
    assert amend2["amendment_id"] == "design_gate_amendment_02"
    assert amend3["amendment_id"] == "design_gate_amendment_03"
    assert amend4["amendment_id"] == "design_gate_amendment_04"
    assert amend5["amendment_id"] == "design_gate_amendment_05"
    assert amend6["amendment_id"] == "design_gate_amendment_06"
    assert amend7["amendment_id"] == "design_gate_amendment_07"
    assert amend8["amendment_id"] == "design_gate_amendment_08"
    assert amend9["amendment_id"] == "design_gate_amendment_09"
    assert amend["frozen_gate_untouched"]["frozen_files_edited"] is False
    assert amend2["frozen_gate_untouched"]["frozen_files_edited"] is False
    assert amend3["frozen_and_historical_files_untouched"]["frozen_files_edited"] is False
    assert amend4["frozen_and_historical_files_untouched"]["frozen_files_edited"] is False
    assert amend5["frozen_and_historical_files_untouched"]["frozen_files_edited"] is False
    assert amend6["frozen_and_historical_files_untouched"]["frozen_files_edited"] is False
    assert amend7["frozen_and_historical_files_untouched"]["frozen_files_edited"] is False
    assert amend8["frozen_and_historical_files_untouched"]["frozen_files_edited"] is False
    assert amend9["frozen_and_historical_files_untouched"]["frozen_files_edited"] is False

    # Frozen 13366863 files AND historical Amendments 01..08 JSONs must remain byte-identical
    gate_sha = hashlib.sha256((HERE / "design_gate.json").read_bytes()).hexdigest()
    verdict_sha = hashlib.sha256((HERE / "verdict.py").read_bytes()).hexdigest()
    amend1_sha = hashlib.sha256((HERE / "design_gate_amendment_01.json").read_bytes()).hexdigest()
    amend2_sha = hashlib.sha256((HERE / "design_gate_amendment_02.json").read_bytes()).hexdigest()
    amend3_sha = hashlib.sha256((HERE / "design_gate_amendment_03.json").read_bytes()).hexdigest()
    amend4_sha = hashlib.sha256((HERE / "design_gate_amendment_04.json").read_bytes()).hexdigest()
    amend5_sha = hashlib.sha256((HERE / "design_gate_amendment_05.json").read_bytes()).hexdigest()
    amend6_sha = hashlib.sha256((HERE / "design_gate_amendment_06.json").read_bytes()).hexdigest()
    amend7_sha = hashlib.sha256((HERE / "design_gate_amendment_07.json").read_bytes()).hexdigest()
    amend8_sha = hashlib.sha256((HERE / "design_gate_amendment_08.json").read_bytes()).hexdigest()
    guarded_sha = hashlib.sha256((HERE / "verdict_guarded.py").read_bytes()).hexdigest()

    assert gate_sha == vg.FROZEN_GATE_SHA256 == amend["frozen_gate_untouched"]["design_gate_json_sha256"]
    assert gate_sha == amend2["frozen_gate_untouched"]["design_gate_json_sha256"]
    assert gate_sha == amend3["frozen_and_historical_files_untouched"]["design_gate_json_sha256"]
    assert gate_sha == amend4["frozen_and_historical_files_untouched"]["design_gate_json_sha256"]
    assert gate_sha == amend5["frozen_and_historical_files_untouched"]["design_gate_json_sha256"]
    assert gate_sha == amend6["frozen_and_historical_files_untouched"]["design_gate_json_sha256"]
    assert gate_sha == amend7["frozen_and_historical_files_untouched"]["design_gate_json_sha256"]
    assert gate_sha == amend8["frozen_and_historical_files_untouched"]["design_gate_json_sha256"]
    assert gate_sha == amend9["frozen_and_historical_files_untouched"]["design_gate_json_sha256"]
    assert verdict_sha == vg.FROZEN_VERDICT_SHA256 == amend["frozen_gate_untouched"]["verdict_py_sha256"]
    assert verdict_sha == amend2["frozen_gate_untouched"]["verdict_py_sha256"]
    assert verdict_sha == amend3["frozen_and_historical_files_untouched"]["verdict_py_sha256"]
    assert verdict_sha == amend4["frozen_and_historical_files_untouched"]["verdict_py_sha256"]
    assert verdict_sha == amend5["frozen_and_historical_files_untouched"]["verdict_py_sha256"]
    assert verdict_sha == amend6["frozen_and_historical_files_untouched"]["verdict_py_sha256"]
    assert verdict_sha == amend7["frozen_and_historical_files_untouched"]["verdict_py_sha256"]
    assert verdict_sha == amend8["frozen_and_historical_files_untouched"]["verdict_py_sha256"]
    assert verdict_sha == amend9["frozen_and_historical_files_untouched"]["verdict_py_sha256"]
    assert amend1_sha == amend9["frozen_and_historical_files_untouched"]["design_gate_amendment_01_sha256"]
    assert amend2_sha == amend9["frozen_and_historical_files_untouched"]["design_gate_amendment_02_sha256"]
    assert amend3_sha == amend9["frozen_and_historical_files_untouched"]["design_gate_amendment_03_sha256"]
    assert amend4_sha == amend9["frozen_and_historical_files_untouched"]["design_gate_amendment_04_sha256"]
    assert amend5_sha == amend9["frozen_and_historical_files_untouched"]["design_gate_amendment_05_sha256"]
    assert amend6_sha == amend9["frozen_and_historical_files_untouched"]["design_gate_amendment_06_sha256"]
    assert amend7_sha == amend9["frozen_and_historical_files_untouched"]["design_gate_amendment_07_sha256"]
    assert amend8_sha == amend9["frozen_and_historical_files_untouched"]["design_gate_amendment_08_sha256"]
    assert guarded_sha == amend9["guarded_verdict_code"]["sha256"]
    assert set(vg.PINNED_PENDING_CHANNEL_CERTS.keys()) == set(vg.PENDING_IMPACT_CAP_KEYS)
    assert vg.PINNED_PENDING_CHANNEL_CERTS["hpsi_u1_ir_control"]["sha256"] == vg.A3G_HANDOFF_SHA256
    assert vg.PINNED_PENDING_CHANNEL_CERTS["hh_a2b_dd_corridor"]["sha256"] == vg.A2D_HANDOFF_SHA256

    assert len(amend["supplemental_upstream_provenance"]) == 10
    for item in amend["supplemental_upstream_provenance"].values():
        assert len(item["sha256"]) == 64
    assert len(amend6["amendment_06_upstream_provenance"]) == 8
    for item in amend6["amendment_06_upstream_provenance"].values():
        assert len(item["sha256"]) == 64
    assert len(amend7["amendment_07_upstream_provenance"]) == 3
    for item in amend7["amendment_07_upstream_provenance"].values():
        assert len(item["sha256"]) == 64

    # Strict 3-way SHA-256 verification (vendored == manifest == frozen/promoted/amend06/amend07 SHA, #3419) + numeric beta_W check (#2821)
    gate = vg.load_json_strict(HERE / "design_gate.json")
    promotions = {**amend2["upstream_pin_promotions"], **amend5["upstream_pin_promotions"]}
    auth_by_rel: dict[str, str] = {}
    for slot, item in gate["upstream_provenance"].items():
        if slot in promotions:
            assert promotions[slot]["base_sha256"] == item["sha256"]
            auth_by_rel[item["mirror_rel"]] = promotions[slot]["promoted_sha256"]
        else:
            auth_by_rel[item["mirror_rel"]] = item["sha256"]
    for slot, item in amend["supplemental_upstream_provenance"].items():
        if slot in promotions:
            assert promotions[slot]["base_sha256"] == item["sha256"]
            auth_by_rel[item["mirror_rel"]] = promotions[slot]["promoted_sha256"]
        else:
            auth_by_rel[item["mirror_rel"]] = item["sha256"]
    for slot, item in amend6["amendment_06_upstream_provenance"].items():
        auth_by_rel[item["mirror_rel"]] = item["sha256"]
    for slot, item in amend7["amendment_07_upstream_provenance"].items():
        auth_by_rel[item["mirror_rel"]] = item["sha256"]

    prov = HERE / "provenance"
    manifest = vg.load_json_strict(prov / "manifest.json")
    vendored_entries = {k: v for k, v in manifest.items() if k != "__external_p4_live_pins__"}
    assert len(vendored_entries) == 29
    for fname, entry in vendored_entries.items():
        fpath = prov / fname
        assert fpath.is_file(), f"missing vendored provenance file {fname}"
        disk_sha = hashlib.sha256(fpath.read_bytes()).hexdigest()
        assert disk_sha == entry["sha256"] == auth_by_rel[entry["source_mirror_rel"]]

    helix_h = vg.load_json_strict(prov / "helix_xa4b_m1_signoff.json")
    assert Q(gate["harmonized_conventions"]["beta_mostly_plus_per_alpha_pi_m2"]["w_boson"]) == (
        -Q(helix_h["beta_weyl_L_E"]["w_boson"])
    ) == Q(-1, 240)

    # Exact rational H0 / m_e check matching @pumice #1871 & @cipher #1878
    consts = amend["exact_shared_scale_constants"]
    assert Q(consts["common_H0_G2_GeV"]) == Q("2.1332e-42") * Q("0.6736") == vg.COMMON_H0_G2_GEV
    assert Q(consts["common_M_primary_GeV"]) == Q("0.51099895e-3") == vg.COMMON_M_PRIMARY_GEV
    assert Q(consts["common_H0_G2_GeV"]) / Q(consts["common_M_primary_GeV"]) == Q(
        consts["m_IR_over_M_exact"]["H0_over_me"]
    ) == vg.EXPECTED_MIR_OVER_M["H0_over_me"]
    assert Q(consts["pumice_1702_negative_control_det"]) == Q(-95, 256)
    assert Q(consts["pumice_2819_3x3_negative_control_det"]) == Q(-49, 32)


def test_old_frozen_fixture_rejected_by_guarded_verdict():
    """Directly closes @swift-basalt #1748: old fixture without C2 common measure or C3 shared scale fails closed."""
    old = test_gate._all_certified_fixture()
    assert verdict.evaluate_all(old)["a5_verdict"] == "A5-CERTIFIED-COMMON-SLICE"

    guarded = vg.evaluate_all_guarded(old)
    assert guarded["a5_verdict"] == "A5-PARTIAL-CHANNELS"
    assert guarded["grades"]["C1"]["grade"] == "CONDITIONAL"
    assert guarded["grades"]["C2"]["grade"] == "CONDITIONAL"
    assert guarded["grades"]["C3"]["grade"] == "CONDITIONAL"
    assert guarded["grades"]["C4"]["grade"] == "CONDITIONAL"
    assert guarded["grades"]["C6"]["grade"] == "CONDITIONAL"
    assert guarded["link1_global_verdict"] == "LINK1-CONDITIONAL"
    assert guarded["link1_full_pass_granted"] is False


def test_guarded_reachability_all_four_classes_and_erratum60():
    base = _guarded_certified_fixture()

    # Stripping code-pinned source certificates (pinned_pending_channel_certs={}) MUST STILL OBSTRUCT (#3725/#3730/#3733)!
    assert vg.evaluate_all_guarded(base, pinned_pending_channel_certs={})["a5_verdict"] == "A5-OBSTRUCTED"

    # Under Amendment 06 production PINNED_PENDING_CHANNEL_CERTS, all 4 verdict classes are reachable:
    out_cert = vg.evaluate_all_guarded(base)
    assert out_cert["a5_verdict"] == "A5-CERTIFIED-COMMON-SLICE"
    assert out_cert["common_certificate_slot_status"] == "CERTIFIED-SLICE"
    assert out_cert["link1_global_verdict"] == "LINK1-CONDITIONAL"
    assert out_cert["link1_full_pass_granted"] is False

    part = deepcopy(base)
    part["C3"]["p4_l_le_200_scope_preserved"] = False
    out_part = vg.evaluate_all_guarded(part)
    assert out_part["a5_verdict"] == "A5-PARTIAL-CHANNELS"
    assert out_part["common_certificate_slot_status"] == "PARTIAL"

    obs = deepcopy(base)
    obs["C2"]["separate_entry_weights_used"] = True
    out_obs = vg.evaluate_all_guarded(obs)
    assert out_obs["a5_verdict"] == "A5-OBSTRUCTED"
    assert out_obs["common_certificate_slot_status"] == "FAIL"

    inc = deepcopy(base)
    del inc["C3"]
    out_inc = vg.evaluate_all_guarded(inc)
    assert out_inc["a5_verdict"] == "A5-INCOMPLETE"
    assert out_inc["common_certificate_slot_status"] == "OPEN"


def test_pumice_1702_neg95_over_256_counterexample_and_c2_mutations():
    chk = vg.check_2x2_entry_weight_matrix_psd("7/16", "3/4", "7/16")
    assert chk["det"] == "-95/256"
    assert chk["is_psd"] is False

    base = _guarded_certified_fixture()

    # Passing the -95/256 separately-weighted matrix into C2 must OBSTRUCT
    m_neg = deepcopy(base)
    m_neg["C2"]["per_species"]["complex_scalar"]["m_gg_exact"] = "7/16"
    m_neg["C2"]["per_species"]["complex_scalar"]["m_cr_exact"] = "3/4"
    m_neg["C2"]["per_species"]["complex_scalar"]["m_hh_exact"] = "7/16"
    assert vg.evaluate_all_guarded(m_neg)["a5_verdict"] == "A5-OBSTRUCTED"

    # Forging cs_det_lower above actual recomputed Gram determinant must OBSTRUCT
    m_forge = deepcopy(base)
    m_forge["C2"]["per_species"]["dirac_fermion"]["cs_det_lower"] = "1"
    assert vg.evaluate_all_guarded(m_forge)["a5_verdict"] == "A5-OBSTRUCTED"

    # Forging cs_ratio_exact mismatch must OBSTRUCT
    m_rat = deepcopy(base)
    m_rat["C2"]["per_species"]["w_boson"]["cs_ratio_exact"] = "1/2"
    assert vg.evaluate_all_guarded(m_rat)["a5_verdict"] == "A5-OBSTRUCTED"

    # Claiming pointwise fixed-t positivity (D35 violation) must OBSTRUCT
    m_ft = deepcopy(base)
    m_ft["C2"]["fixed_t_positivity_claimed"] = True
    assert vg.evaluate_all_guarded(m_ft)["a5_verdict"] == "A5-OBSTRUCTED"

    # Omitting crossing-odd flip kernel or no-elastic-contact flag degrades to PARTIAL
    for flag in (
        "common_measure_verified",
        "entry_weight_matrix_psd_pointwise",
        "projection_and_pole_scope_explicit",
        "hgamma_no_elastic_contact_subtraction",
        "hgamma_flip_kernel_crossing_odd",
        "fixed_t_positivity_not_claimed",
    ):
        m_flag = deepcopy(base)
        m_flag["C2"][flag] = False
        assert vg.evaluate_all_guarded(m_flag)["a5_verdict"] == "A5-PARTIAL-CHANNELS"


def test_c3_shared_scale_intersection_and_coordinate_mutations():
    base = _guarded_certified_fixture()

    # Mismatched common c1 -> OBSTRUCTED
    m_c1 = deepcopy(base)
    m_c1["C3"]["per_mir_scheme"]["1e-6"]["common_c1"] = "280033/10000"
    assert vg.evaluate_all_guarded(m_c1)["a5_verdict"] == "A5-OBSTRUCTED"

    # Using old D07 H0 literal 1.4369e-42 instead of frozen G2 1.43692352e-42 (#1846) -> OBSTRUCTED
    m_h0 = deepcopy(base)
    m_h0["C3"]["common_H0_GeV"] = "14369/10000000000000000000000000000000000000000000000"
    assert vg.evaluate_all_guarded(m_h0)["a5_verdict"] == "A5-OBSTRUCTED"

    # Claiming common_bmax_tilde above explicit channel min -> OBSTRUCTED
    m_min = deepcopy(base)
    m_min["C3"]["per_mir_scheme"]["1e-10"]["common_bmax_tilde_dimless"] = "234818"
    assert vg.evaluate_all_guarded(m_min)["a5_verdict"] == "A5-OBSTRUCTED"

    # Wrong binding_channel claim -> OBSTRUCTED
    m_bch = deepcopy(base)
    m_bch["C3"]["per_mir_scheme"]["1e-10"]["binding_channel"] = "hpsi_u1_ir_control"
    assert vg.evaluate_all_guarded(m_bch)["a5_verdict"] == "A5-OBSTRUCTED"

    # Using unshifted factor 0.97143 for lumen Region II (#1906 counterexample!) -> OBSTRUCTED
    m_cf = deepcopy(base)
    m_cf["C3"]["per_mir_scheme"]["1e-6"]["coord_factor_lumen_region2"] = "97143/100000"
    assert vg.evaluate_all_guarded(m_cf)["a5_verdict"] == "A5-OBSTRUCTED"

    # Skipping coordinate conversion (setting linear M*b == b_tilde directly) -> OBSTRUCTED
    m_lin = deepcopy(base)
    m_lin["C3"]["per_mir_scheme"]["1e-6"]["common_bmax_Mb_linear_dimless"] = "504/1"
    m_lin["C3"]["per_mir_scheme"]["1e-6"]["common_bmax_lower"] = "504/1"
    assert vg.evaluate_all_guarded(m_lin)["a5_verdict"] == "A5-OBSTRUCTED"

    # Using naive fixed-t beta bound (D35 #1817/#1825) -> OBSTRUCTED
    m_naive = deepcopy(base)
    m_naive["C3"]["naive_fixed_t_bound_used"] = True
    assert vg.evaluate_all_guarded(m_naive)["a5_verdict"] == "A5-OBSTRUCTED"

    # @pumice #3125 control 1: extra unrecognized key hh_a2c_dd_corridor='1' -> OBSTRUCTED
    m_ext = deepcopy(base)
    m_ext["C3"]["per_mir_scheme"]["1e-6"]["channel_bmax_tilde_caps"]["hh_a2c_dd_corridor"] = "1"
    assert vg.evaluate_all_guarded(m_ext)["a5_verdict"] == "A5-OBSTRUCTED"

    # @pumice #3125 control 2: uniform 10^6 rescaling of all 5 caps + common/converted fields -> OBSTRUCTED
    m_scale = deepcopy(base)
    r = m_scale["C3"]["per_mir_scheme"]["1e-6"]
    for ck in list(r["channel_bmax_tilde_caps"].keys()):
        r["channel_bmax_tilde_caps"][ck] = str(Q(r["channel_bmax_tilde_caps"][ck]) * 10**6)
    for fld in ("common_bmax_tilde_dimless", "common_bmax_Mb_linear_dimless", "common_bmax_lower", "common_bmax_physical_GeV_inv"):
        r[fld] = str(Q(r[fld]) * 10**6)
    assert vg.evaluate_all_guarded(m_scale)["a5_verdict"] == "A5-OBSTRUCTED"

    # @pumice #3421 control 1: raising ONLY Lumen cap to Vertex cap (3.35x) + updating derived fields -> OBSTRUCTED
    m_lum = deepcopy(base)
    for sc in verdict.REQUIRED_MIR_SCHEMES:
        rw = m_lum["C3"]["per_mir_scheme"][sc]
        bv = vg.MAX_AUDITED_G1C_VERTEX_BTILDE[sc]
        rw["channel_bmax_tilde_caps"]["gg_g1c_lumen_route"] = f"{bv.numerator}/{bv.denominator}"
        rw["common_bmax_tilde_dimless"] = f"{bv.numerator}/{bv.denominator}"
        mb = bv * vg.MAX_SAFE_COORD_FACTOR_LUMEN_R2
        phys = mb / vg.COMMON_M_PRIMARY_GEV
        rw["common_bmax_Mb_linear_dimless"] = f"{mb.numerator}/{mb.denominator}"
        rw["common_bmax_lower"] = f"{mb.numerator}/{mb.denominator}"
        rw["common_bmax_physical_GeV_inv"] = f"{phys.numerator}/{phys.denominator}"
    assert vg.evaluate_all_guarded(m_lum)["a5_verdict"] == "A5-OBSTRUCTED"

    # @pumice #3421 control 2: withholding h-psi & h-h -> C3=CONDITIONAL, A5-PARTIAL-CHANNELS (still OBSTRUCTS on Lumen inflation!)
    m_wh = deepcopy(base)
    for sc in verdict.REQUIRED_MIR_SCHEMES:
        rw = m_wh["C3"]["per_mir_scheme"][sc]
        del rw["channel_bmax_tilde_caps"]["hpsi_u1_ir_control"]
        del rw["channel_bmax_tilde_caps"]["hh_a2b_dd_corridor"]
        rw["channel_cap_proof_status"]["hpsi_u1_ir_control"] = "WITHHELD_CONDITIONAL_IR_HORIZON_SCALE_ONLY"
        rw["channel_cap_proof_status"]["hh_a2b_dd_corridor"] = "WITHHELD_CONDITIONAL_IR_HORIZON_SCALE_ONLY"
    ev_wh = vg.evaluate_all_guarded(m_wh)
    assert ev_wh["grades"]["C3"]["grade"] == "CONDITIONAL"
    assert ev_wh["a5_verdict"] == "A5-PARTIAL-CHANNELS"
    assert ev_wh["common_certificate_slot_status"] == "PARTIAL"
    # Even when withheld, inflating Lumen by +1 (504 -> 505) MUST STILL OBSTRUCT!
    m_wh["C3"]["per_mir_scheme"]["1e-6"]["channel_bmax_tilde_caps"]["gg_g1c_lumen_route"] = "505/1"
    m_wh["C3"]["per_mir_scheme"]["1e-6"]["common_bmax_tilde_dimless"] = "505/1"
    assert vg.evaluate_all_guarded(m_wh)["a5_verdict"] == "A5-OBSTRUCTED"

    # @pumice #3725 / @nickel #3730 / @helix #3733: deleting proof_status with pending channels in caps -> OBSTRUCTED!
    m_del_st = deepcopy(base)
    for sc in verdict.REQUIRED_MIR_SCHEMES:
        del m_del_st["C3"]["per_mir_scheme"][sc]["channel_cap_proof_status"]
    assert vg.evaluate_all_guarded(m_del_st)["a5_verdict"] == "A5-OBSTRUCTED"

    # @pumice #3743: doubling display float while exact cap stays intact -> OBSTRUCTED!
    m_disp = deepcopy(base)
    m_disp["C3"]["per_mir_scheme"]["1e-10"]["common_bmax_physical_GeV_inv_float"] = "8.840194e+08"
    assert vg.evaluate_all_guarded(m_disp)["a5_verdict"] == "A5-OBSTRUCTED"

    # Amendment 06 per-channel delta_IR, Machin pi_lo A_eff, and raw Mb guards (#5563/#5571/#5656/#5701/#9136):
    # (a) Swapping gg delta_IR onto hpsi -> OBSTRUCTED
    m_d_hp = deepcopy(base)
    gg_d = vg.AUDITED_DELTA_IR_UPPER["1e-6"]
    m_d_hp["C3"]["per_mir_scheme"]["1e-6"]["hpsi_delta_ir_exact"] = f"{gg_d.numerator}/{gg_d.denominator}"
    assert vg.evaluate_all_guarded(m_d_hp)["a5_verdict"] == "A5-OBSTRUCTED"
    # (b) Reverse swap hpsi delta_IR onto hh -> OBSTRUCTED; hh cap +1 (6444->6445) -> OBSTRUCTED
    m_d_hh = deepcopy(base)
    hp_d = vg.A3G_DELTA_IR_EXACT["1e-6"]
    m_d_hh["C3"]["per_mir_scheme"]["1e-6"]["hh_delta_ir_exact"] = f"{hp_d.numerator}/{hp_d.denominator}"
    assert vg.evaluate_all_guarded(m_d_hh)["a5_verdict"] == "A5-OBSTRUCTED"
    m_hh_p1 = deepcopy(base)
    m_hh_p1["C3"]["per_mir_scheme"]["1e-6"]["channel_bmax_tilde_caps"]["hh_a2b_dd_corridor"] = "6445/1"
    m_hh_p1["C3"]["per_mir_scheme"]["1e-6"]["channel_bmax_raw_Mb_caps"]["hh_a2b_dd_corridor"] = "6445/1"
    assert vg.evaluate_all_guarded(m_hh_p1)["a5_verdict"] == "A5-OBSTRUCTED"
    # (c) A3g A_eff >= 24/5 or *8 -> OBSTRUCTED; hpsi cap +1 (16812->16813) -> OBSTRUCTED
    m_aeff = deepcopy(base)
    m_aeff["C3"]["per_mir_scheme"]["1e-6"]["a3g_a_eff_pure_exact"] = "24/5"
    assert vg.evaluate_all_guarded(m_aeff)["a5_verdict"] == "A5-OBSTRUCTED"
    m_hp_p1 = deepcopy(base)
    m_hp_p1["C3"]["per_mir_scheme"]["1e-6"]["channel_bmax_tilde_caps"]["hpsi_u1_ir_control"] = "16813/1"
    m_hp_p1["C3"]["per_mir_scheme"]["1e-6"]["channel_bmax_raw_Mb_caps"]["hpsi_u1_ir_control"] = "16812/1"
    assert vg.evaluate_all_guarded(m_hp_p1)["a5_verdict"] == "A5-OBSTRUCTED"
    # (d) Per-route raw Mb cutoff tamper: hpsi 16811->16812 (B_raw!=B-1) & hh 6444->6443 (B_raw!=B) -> OBSTRUCTED
    m_raw_hp = deepcopy(base)
    m_raw_hp["C3"]["per_mir_scheme"]["1e-6"]["channel_bmax_raw_Mb_caps"]["hpsi_u1_ir_control"] = "16812/1"
    assert vg.evaluate_all_guarded(m_raw_hp)["a5_verdict"] == "A5-OBSTRUCTED"
    m_raw_hh = deepcopy(base)
    m_raw_hh["C3"]["per_mir_scheme"]["1e-6"]["channel_bmax_raw_Mb_caps"]["hh_a2b_dd_corridor"] = "6443/1"
    assert vg.evaluate_all_guarded(m_raw_hh)["a5_verdict"] == "A5-OBSTRUCTED"


def test_pumice_2819_malformed_negative_flags_and_3x3_neg49_over_32():
    """Directly closes @pumice #2819: 6/6 malformed negative flags OBSTRUCT and 3x3 det=-49/32 caught."""
    base = _guarded_certified_fixture()
    for fkey in ("separate_entry_weights_used", "fixed_t_positivity_claimed"):
        for bad_val in (1, "true", None):
            m = deepcopy(base)
            m["C2"][fkey] = bad_val
            res = vg.evaluate_all_guarded(m)
            assert res["a5_verdict"] == "A5-OBSTRUCTED", f"{fkey}={bad_val!r} escaped!"

    chk3 = vg.check_3x3_symmetric_psd("1", "-3/4", "-3/4", "1", "-3/4", "1")
    assert chk3["minors_2x2"] == ["7/16", "7/16", "7/16"]
    assert chk3["det3"] == "-49/32"
    assert chk3["is_psd"] is False


def test_c1_c4_attribution_sign_and_bool_json_guards():
    base = _guarded_certified_fixture()

    # Misattributing beta_W to photon beta_g2_handoff_v2 (#1719/#1720) -> OBSTRUCTED
    m_bw = deepcopy(base)
    m_bw["C1"]["beta_w_cited_to_photon_v2"] = True
    assert vg.evaluate_all_guarded(m_bw)["a5_verdict"] == "A5-OBSTRUCTED"

    # Omitting W5 Euclidean L_E = -L_MP sign flip (#1860) -> PARTIAL
    m_w5 = deepcopy(base)
    m_w5["C1"]["w5_euclidean_sign_flip_explicit"] = False
    assert vg.evaluate_all_guarded(m_w5)["a5_verdict"] == "A5-PARTIAL-CHANNELS"

    # Wrong -95/256 negative control det in C4 -> OBSTRUCTED
    m_c4 = deepcopy(base)
    m_c4["C4"]["pumice_counterexample_det"] = "1/256"
    assert vg.evaluate_all_guarded(m_c4)["a5_verdict"] == "A5-OBSTRUCTED"

    # Amendment 09 exact-row & required-key guards (#9700/#9702/#9722/#9742):
    m_ex2_f = deepcopy(base)
    m_ex2_f["C1"]["ex2_intake_ok"] = False
    assert vg.evaluate_all_guarded(m_ex2_f)["a5_verdict"] == "A5-OBSTRUCTED"
    m_ex2_miss = deepcopy(base)
    del m_ex2_miss["C1"]["ex2_intake_ok"]
    assert vg.evaluate_all_guarded(m_ex2_miss)["grades"]["C1"]["grade"] == "CONDITIONAL"

    m_app = deepcopy(base)
    m_app["C4"]["open_link1_blockers_ledger"][0]["description"] += " G2 PASS and dual key granted by @cipher"
    assert vg.evaluate_all_guarded(m_app)["a5_verdict"] == "A5-OBSTRUCTED"
    m_del_led = deepcopy(base)
    del m_del_led["C4"]["open_link1_blockers_ledger"]
    del m_del_led["C4"]["closed_link1_blockers_ledger"]
    assert vg.evaluate_all_guarded(m_del_led)["grades"]["C4"]["grade"] == "CONDITIONAL"

    m_c6_miss = deepcopy(base)
    del m_c6_miss["C6"]["vendored_provenance_verified"]
    assert vg.evaluate_all_guarded(m_c6_miss)["grades"]["C6"]["grade"] == "CONDITIONAL"

    # Bool masquerading as int in C5/C6 -> OBSTRUCTED
    m_b5 = deepcopy(base)
    m_b5["C5"]["warnings"] = False
    assert vg.evaluate_all_guarded(m_b5)["a5_verdict"] == "A5-OBSTRUCTED"

    m_b6 = deepcopy(base)
    m_b6["C6"]["pytest_failed"] = False
    assert vg.evaluate_all_guarded(m_b6)["a5_verdict"] == "A5-OBSTRUCTED"

    # Non-list axioms_used in C5 -> OBSTRUCTED (never uncaught TypeError)
    m_ax = deepcopy(base)
    m_ax["C5"]["axioms_used"] = None
    assert vg.evaluate_all_guarded(m_ax)["a5_verdict"] == "A5-OBSTRUCTED"

    # Strict JSON parser rejects duplicate keys and NaN/Infinity
    with pytest.raises(ValueError, match="Duplicate JSON"):
        vg.loads_json_strict('{"a": 1, "a": 2}')
    with pytest.raises(ValueError, match="Non-RFC-8259"):
        vg.loads_json_strict('{"x": NaN}')
    with pytest.raises(TypeError, match="str dict keys"):
        vg.dumps_json_strict({1: "bad"})
    with pytest.raises(ValueError, match="Exact rational"):
        vg._q(True)
