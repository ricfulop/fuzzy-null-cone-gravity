"""End-to-end verification, every-leaf handoff tamper, input mutation, and hygiene tests for Wave 25 A5."""
from __future__ import annotations

from copy import deepcopy
from fractions import Fraction as Q
from pathlib import Path
import pytest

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
    assert stored["link1_global_verdict"] == "LINK1-CONDITIONAL"
    assert stored["link1_full_pass_granted"] is False
    assert stored["compute_spend_usd"] == 0
    assert stored["tracked_runs"] == 0


def test_live_c1_through_c6_physics_and_math_assertions():
    res = _load_all_results()
    ev = vg.evaluate_all_guarded(res)
    assert ev["a5_verdict"] == "A5-CERTIFIED-COMMON-SLICE"
    assert ev["link1_global_verdict"] == "LINK1-CONDITIONAL"
    assert ev["link1_full_pass_granted"] is False
    for g in ("C1", "C2", "C3", "C4", "C5", "C6"):
        assert ev["grades"][g]["grade"] == "CERTIFIED"

    # C1 checks
    c1 = res["C1"]
    assert c1["upstream_pins_verified"] == 10 and c1["supplemental_pins_verified"] == 10
    assert c1["harmonized_beta_table_L_MP_per_alpha_pi_m2"]["complex_scalar"]["L_MP"] == "-1/720"
    assert c1["harmonized_beta_table_L_MP_per_alpha_pi_m2"]["dirac_fermion"]["L_MP"] == "1/360"
    assert c1["harmonized_beta_table_L_MP_per_alpha_pi_m2"]["w_boson"]["L_MP"] == "-1/240"

    # C2 checks: 4D Ward + 21/21 Arb + exact CS ratios + SUSY + J=4 4x4 PD
    c2 = res["C2"]
    assert c2["direct_4d_feynman_and_ward"]["all_checks_exact_pass"] is True
    assert c2["per_species"]["complex_scalar"]["cs_ratio_exact"] == "162/175"
    assert c2["per_species"]["dirac_fermion"]["cs_ratio_exact"] == "14283/16660"
    assert c2["per_species"]["w_boson"]["cs_ratio_exact"] == "111556/164045"
    arb_entries = [v for sp in c2["arb_55digit_verification"].values() for v in sp.values()]
    assert len(arb_entries) == 21
    assert all(e["exact_inside_arb_ball"] is True and float(e["arb_abs_diff_upper"]) < 1e-45 for e in arb_entries)
    assert c2["susy_benchmarks"]["N4_scalar_box_universality_pp_and_pm"] is True
    assert c2["fixed_J4_partial_wave_4x4"]["all_4_leading_minors_strictly_positive"] is True
    assert c2["fixed_J4_partial_wave_4x4"]["threshold_powers_in_b"] == [4, 4, 4, 4]

    # C3 checks: exact H0, vertex physical caps (#1897/#1898), integer-cube inequalities, RN-WGC
    c3 = res["C3"]
    assert Q(c3["common_H0_GeV"]) == Q("1.43692352e-42")
    assert c3["per_mir_scheme"]["H0_over_me"]["audited_vertex_g1c_physical_GeV_inv_float"].startswith("1.61958")
    assert c3["per_mir_scheme"]["1e-10"]["audited_vertex_g1c_physical_GeV_inv_float"].startswith("1.49767")
    assert c3["per_mir_scheme"]["1e-6"]["audited_vertex_g1c_physical_GeV_inv_float"].startswith("3.22660")
    assert c3["rn_wgc_mostly_plus_audit"]["extremality_shift_strictly_positive"] is True
    assert c3["rn_wgc_mostly_plus_audit"]["log10_hierarchy_ratio"] > 42.0

    # C4 checks: 12/12 mutations killed, -95/256 & -49/32 negative controls
    c4 = res["C4"]
    assert c4["mutations_passed"] == 12 and c4["mutations_total"] == 12
    assert c4["pumice_counterexample_det"] == "-95/256"
    assert c4["pumice_3x3_counterexample_det"] == "-49/32"
    assert len(c4["open_link1_blockers_ledger"]) == 6

    # C5 checks: 26 Lean theorems, 8/8 live mutations killed, 0 warnings/sorry/native_decide
    c5 = res["C5"]
    assert c5["theorem_count"] == 26
    assert c5["warnings"] == 0 and c5["sorry_count"] == 0 and c5["native_decide_count"] == 0
    assert c5["live_mutations_killed"] == 8 and c5["live_mutations_escaped"] == 0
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

    # Mutate real C4: forge LINK1-PASS
    m4 = deepcopy(base)
    m4["C4"]["link1_pass_forged"] = True
    assert vg.evaluate_all_guarded(m4)["a5_verdict"] == "A5-OBSTRUCTED"

    # Mutate real C5: disallowed axiom
    m5 = deepcopy(base)
    m5["C5"]["axioms_used"] = ["propext", "Lean.ofReduceBool"]
    assert vg.evaluate_all_guarded(m5)["a5_verdict"] == "A5-OBSTRUCTED"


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
    assert c6["vendored_provenance_count"] == 18
