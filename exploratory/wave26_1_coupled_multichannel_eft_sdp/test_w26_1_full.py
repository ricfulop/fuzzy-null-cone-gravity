"""Comprehensive fail-closed pytest suite for Wave 26 Track W26-1.

Run with:
  PYTHONDONTWRITEBYTECODE=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 pytest -p no:cacheprovider -W error -v exploratory/wave26_1_coupled_multichannel_eft_sdp/
"""
from __future__ import annotations

import copy
import sys
from fractions import Fraction as Q
from pathlib import Path

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import lean_verify as LV
import reproduce as REP
import uv_eft_gate as UVG
import verdict as V
import w3_uv_gate_runner as W3R


def test_frozen_task0_and_upstream_pins() -> None:
    gate = V.load_strict_json(LANE / "design_gate.json")
    ok_frz, errs_frz = REP.check_frozen_task0()
    assert ok_frz, f"Frozen Task-0 drift: {errs_frz}"

    ok_pins, errs_pins = REP.check_upstream_pins(gate)
    assert ok_pins, f"Upstream pin drift: {errs_pins}"

    ok_git, info, errs_git = REP.check_git_provenance(gate)
    assert ok_git, f"Git provenance check failed: {errs_git} ({info})"


def test_w1_hgamma_closure_and_sm_loops() -> None:
    gate = V.load_strict_json(LANE / "design_gate.json")
    w1 = V.load_strict_json(LANE / "results" / "w1_hgamma_g2_g3_sm.json")
    st, reasons = V.grade_w1(w1, gate)
    assert st == "CERTIFIED" and reasons == [], f"W1 failed: {st} {reasons}"
    assert REP.replay_w1_exact(w1, gate) == []


def test_w2_coupled_multichannel_sdp_and_controls() -> None:
    gate = V.load_strict_json(LANE / "design_gate.json")
    w2 = V.load_strict_json(LANE / "results" / "w2_coupled_multichannel_sdp.json")
    st, reasons = V.grade_w2(w2, gate)
    assert st == "CERTIFIED" and reasons == [], f"W2 failed: {st} {reasons}"
    assert REP.replay_w2_exact(w2) == []

    wits = w2["dual_matrix_psd_witnesses"]
    assert wits["coupled_gg_hgamma_beta2_g2"]["max_matrix_block_dim"] == 2
    assert wits["coupled_gg_hh_4x4_cross"]["max_matrix_block_dim"] == 4
    assert wits["coupled_4sector_hh_hgamma_gg_hpsi"]["max_matrix_block_dim"] == 5

    ctrls = w2["offdiag_psd_mutation_controls"]
    assert len(ctrls) == 3
    for c in ctrls:
        assert c["diagonals_positive"] is True
        assert c["rejected_as_expected"] is True
        assert c["witness_det_ub"]["float_outward"] < 0.0


def test_w3_uv_eft_gate_suite_and_fail_closed_edge_cases() -> None:
    gate = V.load_strict_json(LANE / "design_gate.json")
    w3_stored = V.load_strict_json(LANE / "results" / "w3_uv_eft_gate.json")
    st, reasons = V.grade_w3(w3_stored, gate)
    assert st == "CERTIFIED" and reasons == [], f"W3 stored failed: {st} {reasons}"
    assert REP.replay_w3_live(w3_stored) == []

    # Additional live edge-case fail-closed checks on uv_eft_gate.py
    bounds = UVG.load_certified_bounds(LANE)
    r_nd = UVG.evaluate_uv_vacuum("not_a_dict", bounds=bounds)
    assert r_nd["status"] == "FAIL_CLOSED_INVALID" and r_nd["admissible"] is False
    assert r_nd["honest_open_assumptions"]["link1_full_pass_claimed"] is False

    r_bad_mir = UVG.evaluate_uv_vacuum(
        {
            "units": "dimensionless_M",
            "M_s": 1e15, "M_KK": 2e15, "m_IR_over_M": 0.5,
            "g_2": 1.0, "f_2": 0.0, "g_3": 0.0, "beta": 0.0, "c_R2": 0.0, "c_hpsi": 0.0,
        },
        bounds=bounds,
    )
    assert r_bad_mir["status"] == "FAIL_CLOSED_INVALID"


def test_w4_lean_pure_init_zero_classical_choice_and_mutations() -> None:
    gate = V.load_strict_json(LANE / "design_gate.json")
    w4 = LV.run_lean_audit(write_output=False)
    st, reasons = V.grade_w4(w4, gate)
    assert st == "CERTIFIED" and reasons == [], f"W4 failed: {st} {reasons}"
    assert w4["imports"] == ["Init"]
    assert w4["zero_classical_choice"] is True
    assert "Classical.choice" not in w4["used_axioms"]
    assert w4["zero_warnings"] is True
    assert w4["zero_sorry_or_admit"] is True
    assert w4["zero_native_decide"] is True
    assert w4["mutations_rejected"] == w4["mutations_total"] >= 10


def test_w5_figures_hygiene_and_reproduce_check() -> None:
    fig_flags, fig_errs = REP.check_figures()
    assert fig_errs == [] and all(fig_flags.values()), f"Figure check failed: {fig_errs}"

    hyg_flags, hyg_errs = REP.check_hygiene_and_json()
    assert hyg_errs == [] and all(hyg_flags.values()), f"Hygiene check failed: {hyg_errs}"

    handoff = REP.build_and_verify(write_handoff=False)
    ev = handoff["verdict_summary"]
    assert ev["track_verdict"] == "W26_1_COUPLED_MULTICHANNEL_CERTIFIED"
    assert ev["l1_open_01_closed"] is True
    assert ev["l1_open_05_closed"] is True
    assert ev["link1_full_pass_claimed"] is False
    assert ev["link1_full_pass_granted"] is False


def test_every_graded_scalar_leaf_tamper_100pct() -> None:
    gate = V.load_strict_json(LANE / "design_gate.json")
    handoff = V.load_strict_json(LANE / "wave26_handoff.json")
    ok, caught, total, uncaught = REP.run_leaf_tamper_audit(handoff, gate)
    assert ok and caught == total and total >= 80, f"Uncaught tampered leaves ({caught}/{total}): {uncaught}"

    # Verify list-level mutations also flip verdict
    for list_path in (
        ("W2", "coupled_channels_linked"),
        ("W4", "imports"),
        ("W4", "used_axioms"),
        ("W1", "sm_1loop_hgamma_discontinuities", "sm_rosters_checked"),
        ("W1", "sm_1loop_hgamma_discontinuities", "ward_species_checked"),
    ):
        mut = copy.deepcopy(handoff)
        cur = mut
        for k in list_path[:-1]:
            cur = cur[k]
        if list_path[-1] == "used_axioms":
            cur[list_path[-1]] = ["Classical.choice"]
        else:
            cur[list_path[-1]] = ["CORRUPTED"]
        ev = V.evaluate_all(mut, gate)
        assert ev["track_verdict"] != "W26_1_COUPLED_MULTICHANNEL_CERTIFIED", f"List tamper uncaught: {list_path}"
