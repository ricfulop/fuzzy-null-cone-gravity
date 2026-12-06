"""End-to-end verification, every-leaf handoff tamper, input mutation, and hygiene tests for Wave 25 A5."""
from __future__ import annotations

from copy import deepcopy
from fractions import Fraction as Q
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import threading
import pytest

import c1_convention_harmonization as c1_mod
import c3_common_functional_corridor as c3_mod
import reproduce
import verdict_guarded as vg

HERE = Path(__file__).resolve().parent


def _load_all_results() -> dict:
    return {
        "C1": vg.load_json_strict(HERE / "results" / "c1_results.json"),
        "C2": vg.load_json_strict(HERE / "results" / "c2_results.json"),
        "C3": vg.load_json_strict(HERE / "results" / "c3_results.json"),
        "C4": vg.load_json_strict(HERE / "results" / "c4_results.json"),
        "C5": vg.load_json_strict(HERE / "results" / "c5_lean_status.json"),
        "C6": reproduce.compute_c6_measurement(mirror_diff_zero=True),
    }


def test_reproduce_check_zero_mismatches():
    stored = vg.load_json_strict(HERE / "wave25_handoff.json")
    mismatches = reproduce.verify_handoff_payload(stored)
    assert mismatches == [], f"Handoff verification mismatches: {mismatches}"
    assert stored["a5_verdict"] == "A5-CERTIFIED-COMMON-SLICE"
    assert stored["common_certificate_slot_status"] == "CERTIFIED-SLICE"
    assert stored["frozen_base_verdict"] == "A5-CERTIFIED-COMMON-SLICE"
    assert stored["link1_global_verdict"] == "LINK1-CONDITIONAL"
    assert stored["link1_full_pass_granted"] is False
    assert stored["compute_spend_usd"] == 0
    assert stored["tracked_runs"] == 0


def test_live_c1_through_c6_physics_and_math_assertions():
    res = _load_all_results()
    ev = vg.evaluate_all_guarded(res)
    assert ev["a5_verdict"] == "A5-CERTIFIED-COMMON-SLICE"
    assert ev["common_certificate_slot_status"] == "CERTIFIED-SLICE"
    assert ev["link1_global_verdict"] == "LINK1-CONDITIONAL"
    assert ev["link1_full_pass_granted"] is False
    for g in ("C1", "C2", "C3", "C4", "C5", "C6"):
        assert ev["grades"][g]["grade"] == "CERTIFIED"

    # C1 checks (10 core + 10 supplemental + 8 amendment_06 + 3 amendment_07 = 31 Link 1 pins; 29 vendored + 2 external P4)
    c1 = res["C1"]
    assert (
        c1["upstream_pins_verified"] == 10
        and c1["supplemental_pins_verified"] == 10
        and c1["amend06_pins_verified"] == 8
        and c1["amend07_pins_verified"] == 3
    )
    assert c1["all_pins_match_frozen_or_promoted"] is True
    assert c1["ex2_intake_ok"] is True
    assert c1["planck_8pi_checks"]["xa1_ex2_d07_blob_sha_matched"] is True
    assert c1["planck_8pi_checks"]["xa1_ex2_d07_p5_supporting_records_verified"] is True
    assert c1["harmonized_beta_table_L_MP_per_alpha_pi_m2"]["complex_scalar"]["L_MP"] == "-1/720"
    assert c1["harmonized_beta_table_L_MP_per_alpha_pi_m2"]["dirac_fermion"]["L_MP"] == "1/360"
    assert c1["harmonized_beta_table_L_MP_per_alpha_pi_m2"]["w_boson"]["L_MP"] == "-1/240"

    # C2 checks: 4D Ward + 21/21 Arb + exact CS ratios + 3-roster SM sums (#4588/#9073) + SUSY + J=4 4x4 PD
    c2 = res["C2"]
    assert c2["direct_4d_feynman_and_ward"]["all_checks_exact_pass"] is True
    assert c2["per_species"]["complex_scalar"]["cs_ratio_exact"] == "162/175"
    assert c2["per_species"]["dirac_fermion"]["cs_ratio_exact"] == "14283/16660"
    assert c2["per_species"]["w_boson"]["cs_ratio_exact"] == "111556/164045"
    sm = c2["sm_1loop_sums"]
    assert sm["sm_light_spectrum_v1_sha256"] == "cd81fa85b903cdc51b374afe4d8c3807060a0fafe486a8360cc0a21cebff6c08"
    assert sm["hadronic_piK_charged_plus_ZH"]["cs_ratio_float"] == "0.857322929174"
    assert sm["quark_uds_msbar_2GeV_charged_plus_ZH"]["cs_ratio_float"] == "0.854576883615"
    assert sm["quark_uds_constituent_proxy_charged_plus_ZH"]["cs_ratio_float"] == "0.857322929153"
    assert sm["exact_ZH_monotonicity_all_3_schemes"] is True
    arb_entries = [v for sp in c2["arb_55digit_verification"].values() for v in sp.values()]
    assert len(arb_entries) == 21
    assert all(e["exact_inside_arb_ball"] is True and float(e["arb_abs_diff_upper"]) < 1e-45 for e in arb_entries)
    assert c2["susy_benchmarks"]["N4_scalar_box_universality_pp_and_pm"] is True
    assert c2["fixed_J4_partial_wave_4x4"]["all_4_leading_minors_strictly_positive"] is True
    assert c2["fixed_J4_partial_wave_4x4"]["threshold_powers_in_b"] == [4, 4, 4, 4]

    # C3 checks: exact H0, all 5 certified channels (Lumen R2 binding, A2d hh, A3g hpsi B-1), RN-WGC
    c3 = res["C3"]
    assert Q(c3["common_H0_GeV"]) == Q("1.43692352e-42")
    assert c3["upstream_u1_electron_moments_checked"] == 18
    for sc in ("H0_over_me", "1e-10", "1e-6"):
        row = c3["per_mir_scheme"][sc]
        assert set(row["channel_bmax_tilde_caps"].keys()) == set(vg.REQUIRED_CHANNEL_CAP_KEYS)
        assert set(row["channel_bmax_raw_Mb_caps"].keys()) == set(vg.REQUIRED_CHANNEL_CAP_KEYS)
        assert row["withheld_unproved_ir_horizon_scales"] == {}
        assert row["certified_5ch_corridor_bmax_certified"] is True
        assert row["common_bmax_certified"] is True
        assert row["binding_channel"] == "gg_g1c_lumen_route"
        assert Q(row["channel_bmax_raw_Mb_caps"]["hpsi_u1_ir_control"]) == Q(row["channel_bmax_tilde_caps"]["hpsi_u1_ir_control"]) - 1
        assert Q(row["channel_bmax_raw_Mb_caps"]["hh_a2b_dd_corridor"]) == Q(row["channel_bmax_tilde_caps"]["hh_a2b_dd_corridor"])
        assert Q(row["common_bmax_Mb_linear_dimless"]) < Q(row["channel_bmax_raw_Mb_caps"]["hh_a2b_dd_corridor"]) < Q(row["channel_bmax_raw_Mb_caps"]["hpsi_u1_ir_control"])
    assert c3["per_mir_scheme"]["H0_over_me"]["audited_vertex_g1c_physical_GeV_inv_float"].startswith("1.61958")
    assert c3["per_mir_scheme"]["1e-10"]["audited_vertex_g1c_physical_GeV_inv_float"].startswith("1.49767")
    assert c3["per_mir_scheme"]["1e-6"]["audited_vertex_g1c_physical_GeV_inv_float"].startswith("3.22660")
    assert c3["rn_wgc_mostly_plus_audit"]["extremality_shift_strictly_positive"] is True
    assert c3["rn_wgc_mostly_plus_audit"]["log10_hierarchy_ratio"] > 42.0

    # C4 checks: 30/30 mutations killed, -95/256, -49/32, -39407/99225, and exact D99 A3b G2 FAIL blocker ledgers
    c4 = res["C4"]
    assert c4["mutations_passed"] == 30 and c4["mutations_total"] == 30
    assert c4["pumice_counterexample_det"] == "-95/256"
    assert c4["pumice_3x3_counterexample_det"] == "-49/32"
    assert c4["pumice_3185_j0_4_upper_bound"] == "-39407/99225"
    assert [b["id"] for b in c4["open_link1_blockers_ledger"]] == [
        "L1-OPEN-01", "L1-OPEN-02", "L1-OPEN-03", "L1-OPEN-05", "L1-INFO-06"
    ]
    assert [b["id"] for b in c4["closed_link1_blockers_ledger"]] == ["L1-OPEN-04", "L1-OPEN-07"]
    assert c4["a3b_hgamma_scope_verbatim"] == vg.REQUIRED_A3B_HGAMMA_SCOPE_VERBATIM
    assert c4["a3b_hgamma_confirmed_intake_summary"] == vg.REQUIRED_A3B_HGAMMA_CONFIRMED_INTAKE_SUMMARY

    # Handoff exact rational & downward-floored display checks (#3743/#3764/Amendment 06)
    h = vg.load_json_strict(HERE / "wave25_handoff.json")
    assert h["c3_common_corridor_summary"]["withheld_unproved_channels"] == []
    for sc, blk in h["c3_common_corridor_summary"]["per_scheme_physical_GeV_inv"].items():
        assert blk["certified_5ch_common_corridor_valid"] is True
        for prefix in ("certified_5ch_min_phys", "audited_vertex_g1c_phys", "audited_a2d_hh_phys", "audited_a3g_hpsi_phys"):
            q_ex = Q(blk[f"{prefix}_exact"])
            q_fl = Q(blk[f"{prefix}_floor"])
            assert q_fl <= q_ex and (q_ex - q_fl) * 10**6 <= q_ex

    # C5 checks: 27 Lean theorems, 9/9 live mutations killed, 0 warnings/sorry/native_decide
    c5 = res["C5"]
    assert c5["theorem_count"] == 27
    assert c5["warnings"] == 0 and c5["sorry_count"] == 0 and c5["native_decide_count"] == 0
    assert c5["live_mutations_killed"] == 9 and c5["live_mutations_escaped"] == 0
    assert set(c5["axioms_used"]).issubset({"propext", "Classical.choice", "Quot.sound"})


def test_live_input_mutations_flip_recomputed_verdict():
    base = _load_all_results()
    assert vg.evaluate_all_guarded(base)["a5_verdict"] == "A5-CERTIFIED-COMMON-SLICE"

    # Mutate real C1: misattribute beta_W
    m1 = deepcopy(base)
    m1["C1"]["beta_w_cited_to_photon_v2"] = True
    assert vg.evaluate_all_guarded(m1)["a5_verdict"] == "A5-OBSTRUCTED"

    # Mutate real C2: inject #1702 matrix
    m2 = deepcopy(base)
    m2["C2"]["per_species"]["w_boson"]["m_gg_exact"] = "7/16"
    m2["C2"]["per_species"]["w_boson"]["m_cr_exact"] = "3/4"
    m2["C2"]["per_species"]["w_boson"]["m_hh_exact"] = "7/16"
    assert vg.evaluate_all_guarded(m2)["a5_verdict"] == "A5-OBSTRUCTED"

    # Mutate real C2: #2819 malformed negative flag
    m2b = deepcopy(base)
    m2b["C2"]["separate_entry_weights_used"] = "true"
    assert vg.evaluate_all_guarded(m2b)["a5_verdict"] == "A5-OBSTRUCTED"

    # Mutate real C3: #3125 extra unrecognized cap key
    m3 = deepcopy(base)
    m3["C3"]["per_mir_scheme"]["1e-6"]["channel_bmax_tilde_caps"]["hh_a2c_dd_corridor"] = "1"
    assert vg.evaluate_all_guarded(m3)["a5_verdict"] == "A5-OBSTRUCTED"

    # Mutate real C3: #3421 raise binding Lumen cap to Vertex cap (3.35x inflation)
    m3b = deepcopy(base)
    for sc in ("H0_over_me", "1e-10", "1e-6"):
        rw = m3b["C3"]["per_mir_scheme"][sc]
        bv = vg.MAX_AUDITED_G1C_VERTEX_BTILDE[sc]
        rw["channel_bmax_tilde_caps"]["gg_g1c_lumen_route"] = f"{bv.numerator}/{bv.denominator}"
        rw["common_bmax_tilde_dimless"] = f"{bv.numerator}/{bv.denominator}"
        mb = bv * vg.MAX_SAFE_COORD_FACTOR_LUMEN_R2
        phys = mb / vg.COMMON_M_PRIMARY_GEV
        rw["common_bmax_Mb_linear_dimless"] = f"{mb.numerator}/{mb.denominator}"
        rw["common_bmax_lower"] = f"{mb.numerator}/{mb.denominator}"
        rw["common_bmax_physical_GeV_inv"] = f"{phys.numerator}/{phys.denominator}"
    assert vg.evaluate_all_guarded(m3b)["a5_verdict"] == "A5-OBSTRUCTED"

    # Mutate real C3: #3725 / #3730 / #3733 removing code-pinned certs OR omitting proof_status OR spoofing source SHA -> OBSTRUCTED
    assert vg.evaluate_all_guarded(base, pinned_pending_channel_certs={})["a5_verdict"] == "A5-OBSTRUCTED"
    m3c_del = deepcopy(base)
    for sc in ("H0_over_me", "1e-10", "1e-6"):
        del m3c_del["C3"]["per_mir_scheme"][sc]["channel_cap_proof_status"]
    assert vg.evaluate_all_guarded(m3c_del)["a5_verdict"] == "A5-OBSTRUCTED"
    m3c_sha = deepcopy(base)
    m3c_sha["C3"]["per_mir_scheme"]["1e-6"]["pending_channel_source_pins"]["hh_a2b_dd_corridor"] = "0" * 64
    assert vg.evaluate_all_guarded(m3c_sha)["a5_verdict"] == "A5-OBSTRUCTED"

    # Mutate real C3: #3743 double ONLY 1e-10 display float while exact cap stays intact -> OBSTRUCTED
    m3d = deepcopy(base)
    m3d["C3"]["per_mir_scheme"]["1e-10"]["common_bmax_physical_GeV_inv_float"] = "8.840194e+08"
    assert vg.evaluate_all_guarded(m3d)["a5_verdict"] == "A5-OBSTRUCTED"

    # Mutate real C3: #3764 (a) delete nonbinding a4b_m3_sm_corridor + double 1e-10 Lumen cap -> OBSTRUCTED (and verify_handoff_payload fails!)
    m3e = deepcopy(base)
    r10 = m3e["C3"]["per_mir_scheme"]["1e-10"]
    del r10["channel_bmax_tilde_caps"]["a4b_m3_sm_corridor"]
    del r10["channel_bmax_tilde_floats"]["a4b_m3_sm_corridor"]
    del r10["channel_bmax_raw_Mb_caps"]["a4b_m3_sm_corridor"]
    del r10["channel_bmax_raw_Mb_floats"]["a4b_m3_sm_corridor"]
    r10["channel_bmax_tilde_caps"]["gg_g1c_lumen_route"] = "469634/1"
    r10["channel_bmax_tilde_floats"]["gg_g1c_lumen_route"] = "4.696340e+05"
    r10["common_bmax_tilde_dimless"] = "469634/1"
    r10["common_bmax_tilde_float"] = "4.696340e+05"
    mb2 = Q(469634) * vg.MAX_SAFE_COORD_FACTOR_LUMEN_R2
    phys2 = mb2 / vg.COMMON_M_PRIMARY_GEV
    r10["common_bmax_Mb_linear_dimless"] = f"{mb2.numerator}/{mb2.denominator}"
    r10["common_bmax_lower"] = f"{mb2.numerator}/{mb2.denominator}"
    r10["common_bmax_Mb_linear_float"] = f"{float(mb2):.6e}"
    r10["common_bmax_physical_GeV_inv"] = f"{phys2.numerator}/{phys2.denominator}"
    r10["common_bmax_physical_GeV_inv_float"] = f"{float(phys2):.6e}"
    assert vg.evaluate_all_guarded(m3e)["a5_verdict"] == "A5-OBSTRUCTED"
    rebuilt_obs = reproduce.build_handoff(write=False, c3_override=m3e["C3"])
    assert rebuilt_obs["a5_verdict"] == "A5-OBSTRUCTED"
    assert rebuilt_obs["c3_common_corridor_summary"]["per_scheme_physical_GeV_inv"]["1e-10"]["certified_5ch_common_corridor_valid"] is False
    assert rebuilt_obs["c3_common_corridor_summary"]["per_scheme_physical_GeV_inv"]["1e-10"]["certified_5ch_min_phys_exact"] is None
    assert reproduce.verify_handoff_payload(rebuilt_obs, fresh=rebuilt_obs)  # fails closed even on rebuilt handoff!

    # Mutate real C3: #3764 (b) delete ONLY a4b_m3_sm_corridor -> handoff refuses certified_5ch_min_phys_* on 1e-10!
    m3f = deepcopy(base["C3"])
    del m3f["per_mir_scheme"]["1e-10"]["channel_bmax_tilde_caps"]["a4b_m3_sm_corridor"]
    del m3f["per_mir_scheme"]["1e-10"]["channel_bmax_tilde_floats"]["a4b_m3_sm_corridor"]
    del m3f["per_mir_scheme"]["1e-10"]["channel_bmax_raw_Mb_caps"]["a4b_m3_sm_corridor"]
    del m3f["per_mir_scheme"]["1e-10"]["channel_bmax_raw_Mb_floats"]["a4b_m3_sm_corridor"]
    rebuilt_part = reproduce.build_handoff(write=False, c3_override=m3f)
    assert rebuilt_part["c3_common_corridor_summary"]["per_scheme_physical_GeV_inv"]["1e-10"]["certified_5ch_common_corridor_valid"] is False
    assert rebuilt_part["c3_common_corridor_summary"]["per_scheme_physical_GeV_inv"]["1e-10"]["certified_5ch_min_phys_exact"] is None

    # Mutate real C3: #3948 set 1e-10.binding_channel = non-minimizer/withheld hh_a2b_dd_corridor -> OBSTRUCTED + null export!
    m3g = deepcopy(base)
    m3g["C3"]["per_mir_scheme"]["1e-10"]["binding_channel"] = "hh_a2b_dd_corridor"
    assert vg.evaluate_all_guarded(m3g)["a5_verdict"] == "A5-OBSTRUCTED"
    rebuilt_bch = reproduce.build_handoff(write=False, c3_override=m3g["C3"])
    assert rebuilt_bch["a5_verdict"] == "A5-OBSTRUCTED"
    assert rebuilt_bch["c3_common_corridor_summary"]["per_scheme_physical_GeV_inv"]["1e-10"]["certified_5ch_common_corridor_valid"] is False
    assert rebuilt_bch["c3_common_corridor_summary"]["per_scheme_physical_GeV_inv"]["1e-10"]["binding_channel"] is None

    # Mutate real C3: #3944 omit entire 1e-10 row OR omit common_bmax_lower -> structured CONDITIONAL + null export, zero KeyError!
    m3h = deepcopy(base["C3"])
    del m3h["per_mir_scheme"]["1e-10"]
    rebuilt_miss_row = reproduce.build_handoff(write=False, c3_override=m3h)
    assert rebuilt_miss_row["gate_grades"]["C3"] == "CONDITIONAL"
    assert rebuilt_miss_row["c3_common_corridor_summary"]["per_scheme_physical_GeV_inv"]["1e-10"]["certified_5ch_common_corridor_valid"] is False

    m3i = deepcopy(base["C3"])
    del m3i["per_mir_scheme"]["1e-10"]["common_bmax_lower"]
    rebuilt_miss_low = reproduce.build_handoff(write=False, c3_override=m3i)
    assert rebuilt_miss_low["gate_grades"]["C3"] == "CONDITIONAL"
    assert rebuilt_miss_low["c3_common_corridor_summary"]["per_scheme_physical_GeV_inv"]["1e-10"]["certified_5ch_common_corridor_valid"] is False

    # Mutate real C3: #9136 tamper hpsi raw Mb 16811 -> 16812 (leaves common 504 untouched) -> OBSTRUCTED + null export!
    m3j = deepcopy(base)
    m3j["C3"]["per_mir_scheme"]["1e-6"]["channel_bmax_raw_Mb_caps"]["hpsi_u1_ir_control"] = "16812/1"
    m3j["C3"]["per_mir_scheme"]["1e-6"]["channel_bmax_raw_Mb_floats"]["hpsi_u1_ir_control"] = "1.681200e+04"
    assert vg.evaluate_all_guarded(m3j)["a5_verdict"] == "A5-OBSTRUCTED"
    rebuilt_raw = reproduce.build_handoff(write=False, c3_override=m3j["C3"])
    assert rebuilt_raw["a5_verdict"] == "A5-OBSTRUCTED"
    assert rebuilt_raw["c3_common_corridor_summary"]["per_scheme_physical_GeV_inv"]["1e-6"]["certified_5ch_common_corridor_valid"] is False

    # Mutate real C4: forge LINK1-PASS OR delete L1-OPEN-01 / L1-OPEN-04 (#9520 rebuilt-handoff regression!)
    m4 = deepcopy(base)
    m4["C4"]["link1_pass_forged"] = True
    assert vg.evaluate_all_guarded(m4)["a5_verdict"] == "A5-OBSTRUCTED"

    for del_key, target_id in (("open_link1_blockers_ledger", "L1-OPEN-01"), ("closed_link1_blockers_ledger", "L1-OPEN-04")):
        m4_del = deepcopy(base["C4"])
        m4_del[del_key] = [b for b in m4_del[del_key] if b["id"] != target_id]
        rebuilt_del = reproduce.build_handoff(write=False, c4_override=m4_del)
        assert rebuilt_del["gate_grades"]["C4"] == "OBSTRUCTED"
        assert rebuilt_del["a5_verdict"] == "A5-OBSTRUCTED"
        assert reproduce.verify_handoff_payload(rebuilt_del, fresh=rebuilt_del)  # fails closed on rebuilt handoff (#9520)!

    # Mutate real C6: vendored_provenance_verified=False with count=29 (#9530 rebuilt-handoff regression!)
    m6_prov = deepcopy(base["C6"])
    m6_prov["vendored_provenance_verified"] = False
    rebuilt_c6 = reproduce.build_handoff(write=False, c6_override=m6_prov)
    assert rebuilt_c6["gate_grades"]["C6"] == "OBSTRUCTED"
    assert rebuilt_c6["a5_verdict"] == "A5-OBSTRUCTED"
    assert reproduce.verify_handoff_payload(rebuilt_c6, fresh=rebuilt_c6)  # fails closed on rebuilt handoff (#9530)!

    # Mutate real C5: disallowed axiom
    m5 = deepcopy(base)
    m5["C5"]["axioms_used"] = ["propext", "Lean.ofReduceBool"]
    assert vg.evaluate_all_guarded(m5)["a5_verdict"] == "A5-OBSTRUCTED"


def test_c1_helix_3419_two_file_swap_and_c3_pumice_3185_upstream_fail_closed(tmp_path: Path):
    """Live provenance-level regression tests closing @helix #3419 and @pumice #3185."""
    def _clone(sub: str) -> Path:
        dst = tmp_path / sub
        dst.mkdir()
        for f in (
            "design_gate.json",
            "design_gate_amendment_01.json",
            "design_gate_amendment_02.json",
            "design_gate_amendment_03.json",
            "design_gate_amendment_04.json",
            "design_gate_amendment_05.json",
            "design_gate_amendment_06.json",
            "design_gate_amendment_07.json",
            "design_gate_amendment_08.json",
            "design_gate_amendment_09.json",
            "verdict.py",
            "verdict_guarded.py",
        ):
            shutil.copy2(HERE / f, dst / f)
        shutil.copytree(HERE / "provenance", dst / "provenance")
        return dst

    # @helix #3419 Tamper 1 & 2: edit vendored JSON AND manifest.json SHA together -> C1 OBSTRUCTED!
    for fname in ("quartz_a2b_dd.json", "quasar_a3f_u0.json"):
        cdir = _clone(f"swap_{fname}")
        vp = cdir / "provenance" / fname
        d = vg.load_json_strict(vp)
        d["__tamper_3419__"] = 1
        vp.write_text(vg.dumps_json_strict(d, indent=2, sort_keys=True), encoding="utf-8")
        new_sha = hashlib.sha256(vp.read_bytes()).hexdigest()
        mp = cdir / "provenance" / "manifest.json"
        m = vg.load_json_strict(mp)
        m[fname]["sha256"] = new_sha
        mp.write_text(vg.dumps_json_strict(m, indent=2, sort_keys=True), encoding="utf-8")
        out = c1_mod.run_c1(root_dir=cdir)
        assert out["guarded_grade"]["grade"] == "OBSTRUCTED"
        assert out["all_pins_match_frozen_or_promoted"] is False

    # @pumice #3185: A3f U1 grade=FAIL, nonpositive electron moment, A2b T6=False -> ALL C3 OBSTRUCTED!
    d1 = _clone("u1_fail")
    p1 = d1 / "provenance" / "quasar_a3f_u1.json"
    j1 = vg.load_json_strict(p1)
    j1["grade"] = "FAIL"
    p1.write_text(vg.dumps_json_strict(j1, indent=2, sort_keys=True), encoding="utf-8")
    assert c3_mod.run_c3(root_dir=d1)["guarded_grade"]["grade"] == "OBSTRUCTED"

    d2 = _clone("u1_mom_false")
    p2 = d2 / "provenance" / "quasar_a3f_u1.json"
    j2 = vg.load_json_strict(p2)
    j2["sixty_digit_quadrature_and_sm_benchmarks"]["electron_qed_sm_moments_by_m_ir"]["1e-4"]["Jz_5_2"]["n=3"]["strictly_positive"] = False
    p2.write_text(vg.dumps_json_strict(j2, indent=2, sort_keys=True), encoding="utf-8")
    assert c3_mod.run_c3(root_dir=d2)["guarded_grade"]["grade"] == "OBSTRUCTED"

    d3 = _clone("a2b_t6_false")
    p3 = d3 / "provenance" / "quartz_a2b_dd.json"
    j3 = vg.load_json_strict(p3)
    j3["headline_provenance"]["t6_positive_retained"] = False
    p3.write_text(vg.dumps_json_strict(j3, indent=2, sort_keys=True), encoding="utf-8")
    assert c3_mod.run_c3(root_dir=d3)["guarded_grade"]["grade"] == "OBSTRUCTED"


def test_every_leaf_handoff_tamper_caught():
    """Mutate EVERY single scalar leaf of wave25_handoff.json and verify verify_handoff_payload catches 100%."""
    stored = vg.load_json_strict(HERE / "wave25_handoff.json")
    fresh = reproduce.build_handoff(write=False)
    assert reproduce.verify_handoff_payload(stored, fresh=fresh) == []

    leaf_paths: list[tuple] = []

    def _collect(node, path: tuple):
        if isinstance(node, dict):
            for k, v in node.items():
                _collect(v, path + (k,))
        elif isinstance(node, list):
            for idx, v in enumerate(node):
                _collect(v, path + (idx,))
        else:
            leaf_paths.append(path)

    _collect(stored, ())
    assert len(leaf_paths) >= 100, f"Expected >= 100 handoff leaves, got {len(leaf_paths)}"

    def _mutate_leaf(val):
        if type(val) is bool:
            return not val
        if type(val) is int:
            return val + 1
        if type(val) is float:
            return val + 1.0
        if type(val) is str:
            return val + "_TAMPER"
        return "TAMPER"

    caught = 0
    for path in leaf_paths:
        tampered = deepcopy(stored)
        cur = tampered
        for key in path[:-1]:
            cur = cur[key]
        cur[path[-1]] = _mutate_leaf(cur[path[-1]])
        errs = reproduce.verify_handoff_payload(tampered, fresh=fresh)
        assert errs, f"Handoff tamper escaped at leaf {path}!"
        caught += 1
    assert caught == len(leaf_paths)


def test_recursive_hygiene_figures_and_security():
    c6 = reproduce.compute_c6_measurement(mirror_diff_zero=True)
    assert c6["guarded_grade"]["grade"] == "CERTIFIED"
    assert c6["banned_token_hits"] == 0
    assert c6["control_byte_hits"] == 0
    assert c6["rfc8259_json_strict"] is True
    assert c6["security_hygiene_clean"] is True
    assert c6["figures_arial_only"] is True
    assert c6["figures_300dpi"] is True
    assert c6["frozen_gate_13366863_unchanged"] is True
    assert c6["vendored_provenance_verified"] is True
    assert c6["vendored_provenance_count"] == 29


def test_amendment_07_role_binding_trailing_row_and_p5d_self_consistency(tmp_path: Path):
    """Live isolated regressions closing @pumice #9530, @pumice #9427 / @calcite #9440, @cipher #9433, & @calcite #9526 / @swift-boron #9556."""
    def _clone(sub: str) -> Path:
        dst = tmp_path / sub
        dst.mkdir()
        for f in (
            "design_gate.json",
            "design_gate_amendment_01.json",
            "design_gate_amendment_02.json",
            "design_gate_amendment_03.json",
            "design_gate_amendment_04.json",
            "design_gate_amendment_05.json",
            "design_gate_amendment_06.json",
            "design_gate_amendment_07.json",
            "design_gate_amendment_08.json",
            "design_gate_amendment_09.json",
            "verdict.py",
            "verdict_guarded.py",
        ):
            shutil.copy2(HERE / f, dst / f)
        shutil.copytree(HERE / "provenance", dst / "provenance")
        return dst

    # 1. Baseline isolated clone passes role-bound provenance (True, 29)
    c0 = _clone("clean")
    assert reproduce._check_vendored_provenance(root_dir=c0) == (True, 29)

    # 2. #9530: trailing missing-file row after 29 valid rows -> (False, 29) & C6 OBSTRUCTED + rebuilt verify fails!
    c1 = _clone("trailing_row_9530")
    mp1 = c1 / "provenance" / "manifest.json"
    m1 = vg.load_json_strict(mp1)
    m1["z_trailing_missing.json"] = {"bytes": 1, "sha256": "0" * 64, "source_mirror_rel": "x/z_trailing_missing.json"}
    mp1.write_text(vg.dumps_json_strict(m1, indent=2, sort_keys=True), encoding="utf-8")
    assert reproduce._check_vendored_provenance(root_dir=c1) == (False, 29)
    c6_bad = reproduce.compute_c6_measurement(mirror_diff_zero=True, root_dir=c1)
    assert c6_bad["guarded_grade"]["grade"] == "OBSTRUCTED"
    rebuilt_bad = reproduce.build_handoff(write=False, c6_override=c6_bad)
    assert reproduce.verify_handoff_payload(rebuilt_bad, fresh=rebuilt_bad)

    # 3. #9427 / #9440: duplicating authorized ledger into handoff role (and G0c into G1 role) -> (False, ...) & C1 OBSTRUCTED!
    c2 = _clone("dup_role_9427")
    shutil.copy2(c2 / "provenance" / "cipher_xa1_ex2_d07_reaudit_ledger.json", c2 / "provenance" / "vertex_xa1_ex2_d07_handoff.json")
    mp2 = c2 / "provenance" / "manifest.json"
    m2 = vg.load_json_strict(mp2)
    m2["vertex_xa1_ex2_d07_handoff.json"] = deepcopy(m2["cipher_xa1_ex2_d07_reaudit_ledger.json"])
    mp2.write_text(vg.dumps_json_strict(m2, indent=2, sort_keys=True), encoding="utf-8")
    assert reproduce._check_vendored_provenance(root_dir=c2)[0] is False
    assert c1_mod.run_c1(root_dir=c2)["guarded_grade"]["grade"] == "OBSTRUCTED"

    # 4. #9526 / #9556: P5d pytest_rc=1 with P5d_pass left True -> rejected by both _check_vendored_provenance & C1!
    c3 = _clone("p5d_rc1_9526")
    p5d_p = c3 / "provenance" / "cipher_xa1_ex2_d07_p5d.json"
    p5d_d = vg.load_json_strict(p5d_p)
    p5d_d["pytest_rc"] = 1
    p5d_p.write_text(vg.dumps_json_strict(p5d_d, indent=2, sort_keys=True), encoding="utf-8")
    assert reproduce._check_vendored_provenance(root_dir=c3)[0] is False
    assert c1_mod.run_c1(root_dir=c3)["guarded_grade"]["grade"] == "OBSTRUCTED"


def test_amendment_08_live_ex2_closure_pumice_9609_and_no_host_paths():
    """Closes @cipher #9595, @calcite #9606, @pumice #9609 (all 6 controls), & @swift-quasar #9646."""
    base = _load_all_results()

    # Control 1 (#9606 / #9609 / #9595 / #9646 / #9742): pristine C4 + failed C1 ex2_intake_ok MUST OBSTRUCT C1 & NOT emit L1-OPEN-04 as closed!
    c1_bad_ex2 = deepcopy(base["C1"])
    c1_bad_ex2["ex2_intake_ok"] = False
    rebuilt_ex2 = reproduce.build_handoff(write=False, c1_override=c1_bad_ex2)
    assert rebuilt_ex2["gate_grades"]["C1"] == "OBSTRUCTED"
    assert "L1-OPEN-04" not in rebuilt_ex2["c4_adversarial_and_blockers"]["closed_blocker_ids"]
    assert "L1-OPEN-04" in rebuilt_ex2["c4_adversarial_and_blockers"]["open_blocker_ids"]
    assert rebuilt_ex2["c4_adversarial_and_blockers"]["ex2_closure_derived_from_c1_and_provenance"] is False
    assert reproduce.verify_handoff_payload(rebuilt_ex2, fresh=rebuilt_ex2)

    # Controls 2-6 (#9609): missing hgamma, missing Ex2, duplicate Ex2, false hgamma status, altered hgamma wording
    def _check_c4_tamper(mut_fn):
        m4 = deepcopy(base["C4"])
        mut_fn(m4)
        rebuilt = reproduce.build_handoff(write=False, c4_override=m4)
        assert rebuilt["gate_grades"]["C4"] == "OBSTRUCTED"
        assert rebuilt["c4_adversarial_and_blockers"]["c4_ledgers_match_pinned_amendment_09"] is False
        assert reproduce.verify_handoff_payload(rebuilt, fresh=rebuilt)

    _check_c4_tamper(lambda m: m.__setitem__("open_link1_blockers_ledger", [b for b in m["open_link1_blockers_ledger"] if b["id"] != "L1-OPEN-01"]))
    _check_c4_tamper(lambda m: m.__setitem__("closed_link1_blockers_ledger", [b for b in m["closed_link1_blockers_ledger"] if b["id"] != "L1-OPEN-04"]))
    _check_c4_tamper(lambda m: m["closed_link1_blockers_ledger"].append(deepcopy(m["closed_link1_blockers_ledger"][0])))
    _check_c4_tamper(lambda m: m["open_link1_blockers_ledger"][0].__setitem__("status", "CLOSED_GRANTED"))
    _check_c4_tamper(lambda m: m.__setitem__("a3b_hgamma_scope_verbatim", "altered wording"))

    # Zero hardcoded macOS home-directory host paths anywhere in A5 Python files (#9646)
    host_prefix = "/" + "Users/"
    for pyf in sorted(HERE.glob("*.py")):
        assert host_prefix not in pyf.read_text(encoding="utf-8"), f"Hardcoded host path in {pyf.name}"


def test_amendment_09_live_l1_open_07_a3b_d99_and_exact_c4_c6_guards():
    """Closes @photon #9718/#9743, @cipher #9700/#9728, @pumice #9712/#9725/#9742,
    @calcite #9676/#9696/#9721, @helix #9702/#9729, & @swift-quasar #9722."""
    base = _load_all_results()

    # 1. All 6 single-scheme hh/hpsi withdrawals (both proof-status-only AND cap-deletion) MUST update
    # certified_channels/withheld_unproved_channels, reopen L1-OPEN-07 live, and fail verify_handoff_payload!
    for sc in ("H0_over_me", "1e-10", "1e-6"):
        for ck in ("hh_a2b_dd_corridor", "hpsi_u1_ir_control"):
            for delete_cap in (False, True):
                c3_w = deepcopy(base["C3"])
                row = c3_w["per_mir_scheme"][sc]
                row["channel_cap_proof_status"][ck] = "WITHHELD_CONDITIONAL_IR_HORIZON_SCALE_ONLY"
                if delete_cap:
                    del row["channel_bmax_tilde_caps"][ck]
                    del row["channel_bmax_tilde_floats"][ck]
                    del row["channel_bmax_raw_Mb_caps"][ck]
                    del row["channel_bmax_raw_Mb_floats"][ck]
                rebuilt = reproduce.build_handoff(write=False, c3_override=c3_w)
                assert rebuilt["gate_grades"]["C3"] == "CONDITIONAL"
                assert rebuilt["a5_verdict"] == "A5-PARTIAL-CHANNELS"
                assert rebuilt["link1_full_pass_granted"] is False
                assert ck not in rebuilt["c3_common_corridor_summary"]["certified_channels"]
                assert ck in rebuilt["c3_common_corridor_summary"]["withheld_unproved_channels"]
                assert rebuilt["c3_common_corridor_summary"]["per_scheme_physical_GeV_inv"][sc]["certified_5ch_common_corridor_valid"] is False
                assert rebuilt["c4_adversarial_and_blockers"]["c3_5ch_closure_derived_from_c3_and_schemes"] is False
                assert "L1-OPEN-07" not in rebuilt["c4_adversarial_and_blockers"]["closed_blocker_ids"]
                assert "L1-OPEN-07" in rebuilt["c4_adversarial_and_blockers"]["open_blocker_ids"]
                assert reproduce.verify_handoff_payload(rebuilt, fresh=rebuilt)

    # 2. @cipher #9700 appended fake grant on L1-OPEN-01 description -> OBSTRUCTED + verify fails
    m_app = deepcopy(base["C4"])
    m_app["open_link1_blockers_ledger"][0]["description"] += " G2 PASS and dual key granted by @cipher"
    h_app = reproduce.build_handoff(write=False, c4_override=m_app)
    assert h_app["gate_grades"]["C4"] == "OBSTRUCTED"
    assert reproduce.verify_handoff_payload(h_app, fresh=h_app)

    # 3. @calcite #9676 open/closed overlap & #9696 L1-OPEN-04 status OPEN -> OBSTRUCTED + verify fails
    m_ov = deepcopy(base["C4"])
    m_ov["closed_link1_blockers_ledger"].append(deepcopy(m_ov["open_link1_blockers_ledger"][0]))
    h_ov = reproduce.build_handoff(write=False, c4_override=m_ov)
    assert h_ov["gate_grades"]["C4"] == "OBSTRUCTED"
    assert reproduce.verify_handoff_payload(h_ov, fresh=h_ov)

    m_st = deepcopy(base["C4"])
    m_st["closed_link1_blockers_ledger"][0]["status"] = "OPEN"
    h_st = reproduce.build_handoff(write=False, c4_override=m_st)
    assert h_st["gate_grades"]["C4"] == "OBSTRUCTED"
    assert reproduce.verify_handoff_payload(h_st, fresh=h_st)

    # 4. @helix #9702(d) deleting both open and closed ledger keys -> CONDITIONAL (never CERTIFIED) + verify fails
    m_del = deepcopy(base["C4"])
    del m_del["open_link1_blockers_ledger"]
    del m_del["closed_link1_blockers_ledger"]
    h_del = reproduce.build_handoff(write=False, c4_override=m_del)
    assert h_del["gate_grades"]["C4"] == "CONDITIONAL"
    assert h_del["a5_verdict"] == "A5-PARTIAL-CHANNELS"
    assert h_del["c4_adversarial_and_blockers"]["c4_ledgers_match_pinned_amendment_09"] is False
    assert reproduce.verify_handoff_payload(h_del, fresh=h_del)

    # 5. @swift-quasar #9722 omitting vendored_provenance_verified from C6 -> CONDITIONAL (never CERTIFIED) + verify fails
    c6_omit = deepcopy(base["C6"])
    del c6_omit["vendored_provenance_verified"]
    h_c6 = reproduce.build_handoff(write=False, c6_override=c6_omit)
    assert h_c6["gate_grades"]["C6"] == "CONDITIONAL"
    assert h_c6["a5_verdict"] == "A5-PARTIAL-CHANNELS"
    assert "L1-OPEN-04" not in h_c6["c4_adversarial_and_blockers"]["closed_blocker_ids"]
    assert reproduce.verify_handoff_payload(h_c6, fresh=h_c6)

    # 6. Zero stale pre-G2 A3b wording ('G2-G3 open' / 'A3B-OPEN') in active Amendment 09 deliverables (#9743)
    for rel in ("wave25_handoff.json", "results/c4_results.json", "verdict_guarded.py", "report.md"):
        txt = (HERE / rel).read_text(encoding="utf-8")
        assert "G2-G3 open" not in txt, f"Stale pre-G2 wording in {rel}"
        assert "A3B-OPEN" not in txt, f"Stale A3B-OPEN wording in {rel}"


def test_guarded_build_handoff_prewrite_validation_preserves_disk(tmp_path: Path):
    """Closes @nickel #9751, @swift-quasar #9752, @pumice #9765/#9835, @helix #9770, & @calcite #9836:
    --build-handoff validates the candidate before overwriting wave25_handoff.json, exits 1 on failure,
    and preserves the existing valid handoff byte-for-byte."""
    orig_bytes = (HERE / "wave25_handoff.json").read_bytes()

    # Programmatic write=True refuses unverified candidate without touching disk
    bad_c1 = deepcopy(vg.load_json_strict(HERE / "results" / "c1_results.json"))
    bad_c1["ex2_intake_ok"] = False
    with pytest.raises(ValueError, match="Refusing to overwrite"):
        reproduce.build_handoff(write=True, c1_override=bad_c1)
    assert (HERE / "wave25_handoff.json").read_bytes() == orig_bytes
    assert not (HERE / "wave25_handoff.json.tmp").exists()

    def _clone_full(name: str) -> Path:
        dst = tmp_path / name
        shutil.copytree(
            HERE,
            dst,
            ignore=shutil.ignore_patterns("__pycache__", ".pytest_cache", "*.pyc"),
        )
        return dst

    # 1. Pristine isolated copy: --build-handoff exits 0 and writes byte-identical wave25_handoff.json
    c_ok = _clone_full("pristine")
    proc_ok = subprocess.run(
        [sys.executable, "-B", "reproduce.py", "--build-handoff"],
        cwd=c_ok,
        capture_output=True,
        text=True,
    )
    assert proc_ok.returncode == 0, proc_ok.stdout + proc_ok.stderr
    assert (c_ok / "wave25_handoff.json").read_bytes() == orig_bytes
    assert not (c_ok / "wave25_handoff.json.tmp").exists()

    # 2. All 4 tampered CLI controls MUST exit 1 and preserve wave25_handoff.json byte-for-byte
    def _run_tampered(name: str, rel_json: str, mut_fn) -> None:
        cdir = _clone_full(name)
        target = cdir / rel_json
        data = vg.load_json_strict(target)
        mut_fn(data)
        target.write_text(vg.dumps_json_strict(data, indent=2, sort_keys=True), encoding="utf-8")
        proc = subprocess.run(
            [sys.executable, "-B", "reproduce.py", "--build-handoff"],
            cwd=cdir,
            capture_output=True,
            text=True,
        )
        assert proc.returncode == 1, f"{name} unexpectedly exited {proc.returncode}: {proc.stdout}"
        assert "BUILD REFUSED" in proc.stdout
        assert (cdir / "wave25_handoff.json").read_bytes() == orig_bytes
        assert not (cdir / "wave25_handoff.json.tmp").exists()

    _run_tampered("c1_ex2_false_9751", "results/c1_results.json", lambda d: d.__setitem__("ex2_intake_ok", False))
    _run_tampered(
        "c3_hpsi_withheld_9765",
        "results/c3_results.json",
        lambda d: d["per_mir_scheme"]["1e-6"]["channel_cap_proof_status"].__setitem__(
            "hpsi_u1_ir_control", "WITHHELD_CONDITIONAL_IR_HORIZON_SCALE_ONLY"
        ),
    )
    _run_tampered(
        "c4_corrupt_summary_9836",
        "results/c4_results.json",
        lambda d: d.__setitem__("a3b_hgamma_confirmed_intake_summary", "forged dual key granted"),
    )
    _run_tampered(
        "c4_del_ledgers_9702d",
        "results/c4_results.json",
        lambda d: (d.pop("open_link1_blockers_ledger"), d.pop("closed_link1_blockers_ledger")),
    )


def test_atomic_writer_unique_temp_concurrent_and_fault_cleanup(tmp_path: Path, monkeypatch):
    """Closes @pumice #9860/#9870 and @calcite #9869: unique same-directory NamedTemporaryFile prevents
    concurrent replace collision and cleans up only its own temp file on os.replace failure."""
    handoff = vg.load_json_strict(HERE / "wave25_handoff.json")
    expected_bytes = (HERE / "wave25_handoff.json").read_bytes()
    target = tmp_path / "wave25_handoff.json"
    target.write_bytes(expected_bytes)
    real_replace = os.replace

    # 1. Simulated os.replace fault: propagates error, preserves existing handoff, cleans up temp file (#9869/#9870)
    def _boom(src, dst):
        raise OSError("simulated replace failure")

    monkeypatch.setattr(reproduce.os, "replace", _boom)
    with pytest.raises(OSError, match="simulated replace failure"):
        reproduce._write_handoff_atomic(handoff, target_dir=tmp_path)
    assert target.read_bytes() == expected_bytes
    assert list(tmp_path.glob("*.tmp")) == []

    # 2. Two concurrent validated writers synchronized at os.replace: BOTH succeed, 0 temp files left (#9860/#9870)
    barrier = threading.Barrier(2, timeout=5.0)
    errors: list[BaseException] = []

    def _sync_replace(src, dst):
        barrier.wait()
        return real_replace(src, dst)

    monkeypatch.setattr(reproduce.os, "replace", _sync_replace)

    def _worker():
        try:
            reproduce._write_handoff_atomic(handoff, target_dir=tmp_path)
        except BaseException as exc:
            errors.append(exc)

    t1 = threading.Thread(target=_worker)
    t2 = threading.Thread(target=_worker)
    t1.start()
    t2.start()
    t1.join(timeout=10.0)
    t2.join(timeout=10.0)
    assert errors == [], f"Concurrent atomic writers collided: {errors}"
    assert target.read_bytes() == expected_bytes
    assert list(tmp_path.glob("*.tmp")) == []
