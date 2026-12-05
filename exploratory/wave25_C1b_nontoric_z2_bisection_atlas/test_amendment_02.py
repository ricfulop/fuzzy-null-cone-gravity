"""Acyclic Amendment 02 pytest suite closing ALL @helix #9385 findings (m3, n1, n2).

Tests:
  1. Exact live replay of all 3 @helix #9385 n1 adversarial probes (contradictory
     obstruction_codes vs fields) -> all 3 rejected to C1B_INCOMPLETE_OR_FAILED.
  2. Live evaluate_from_result_files() directly from SHA-pinned raw result files ->
     C1B_OBSTRUCTED_SCOPED with 0 caller-supplied booleans and full diagnostics check.
  3. Live raw-result-file tamper attacks (n2) in an isolated temp copy of the lane:
     - tampering raw f1_universal_and_b1.json, f2_f3_atlas_615.json, f4_lean_status.json,
       or f4_zero_import_crosscheck.json -> SHA mismatch -> C1B_INCOMPLETE_OR_FAILED;
     - tampering a candidate boolean vs its diagnostics even after re-pinning SHA ->
       diagnostics cross-verification catches it -> C1B_INCOMPLETE_OR_FAILED;
     - duplicate JSON key or non-finite float (1e400) -> strict JSON loader rejects it.
  4. All 5 verdicts remain cleanly reachable through evaluate_verdict_guarded_v2().
"""
from __future__ import annotations

import copy
import hashlib
import json
from pathlib import Path
import shutil
import tempfile

import pytest

import verdict_guarded as vg1
import verdict_guarded_v2 as vg2

LANE_DIR = Path(__file__).resolve().parent


def _sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def _make_clean_row(cid: str, fam: str, *, escape: bool = False) -> dict:
    if escape:
        return {
            "candidate_id": cid,
            "family": fam,
            "control_classification": "physical",
            "base_params": {"m": 2, "d": 4, "g": 0, "a": 1},
            "smooth_nontoric_base": True,
            "flat_fiber_no_b1_b2_S": True,
            "c4_effective": True,
            "zero_forced_fixed_components": True,
            "higgs_split_i6_yukawa_ok": True,
            "ker_iota_star_minus2_exists": True,
            "gram_posdef": True,
            "shifted_quantization_consistent": True,
            "chi_10": "3",
            "chi_5bar_m": "3",
            "chi_5bar_h_c1": "0",
            "chi_5bar_h_c2": "0",
            "n_d3_best_algebraic": "42",
            "obstruction_codes": [],
        }
    return {
        "candidate_id": cid,
        "family": fam,
        "control_classification": "physical",
        "base_params": {"m": 2, "d": 3, "g": 0, "a": 1},
        "smooth_nontoric_base": True,
        "flat_fiber_no_b1_b2_S": True,
        "c4_effective": True,
        "zero_forced_fixed_components": False,
        "higgs_split_i6_yukawa_ok": True,
        "ker_iota_star_minus2_exists": True,
        "gram_posdef": True,
        "shifted_quantization_consistent": True,
        "chi_10": "3",
        "chi_5bar_m": "3",
        "chi_5bar_h_c1": "0",
        "chi_5bar_h_c2": "0",
        "n_d3_best_algebraic": "611847/4492",
        "obstruction_codes": ["HARTOGS_INHERITED_FIXED_COMPONENT", "TADPOLE_FRACTIONAL_BEZOUT"],
    }


def _make_full_evidence() -> tuple[dict, dict, dict]:
    gate = vg2.load_json_strict(LANE_DIR / "design_gate.json")
    amend1 = vg2.load_json_strict(LANE_DIR / "design_gate_amendment_01.json")
    grid = vg1.generate_preregistered_grid()
    rows = [_make_clean_row(cid, fam) for fam, ids in grid.items() for cid in ids]
    ev = {
        "provenance": {
            "remote_spend_usd": 0,
            "tracked_runs_launched": 0,
            "quarantine_clean": True,
            "upstream_pins_verified": True,
        },
        "task_F1": {
            "b1_kbar_cubed": 38,
            "b1_chi_y4": 3294,
            "b1_det_k3": "20214/125",
            "b1_g4_sq_alg": "2340/1123",
            "b1_n_d3": "611847/4492",
            "b1_fulton_excess_deg": -2,
            "universal_chi_zero_residual": True,
            "h11_eq_1_nogo_proved": True,
        },
        "task_F4": {
            "lean_theorem_count": 28,
            "lean_classical_choice_count": 0,
            "lean_mutations_rejected": 12,
            "lean_mutations_total": 12,
            "lean_zero_warnings_sorry": True,
            "zero_import_crosscheck_passed": True,
        },
        "atlas_candidates": rows,
    }
    return ev, gate, amend1


def test_helix_9385_n1_all_three_contradictory_probes_rejected() -> None:
    ev, gate, amend1 = _make_full_evidence()
    # Baseline passes cleanly
    ok = vg2.evaluate_verdict_guarded_v2(ev, gate, amend1)
    assert ok["verdict"] == "C1B_OBSTRUCTED_SCOPED"
    assert ok["obstruction_codes_bidirectionally_verified"] is True

    # Probe 1 (@helix #9385): NON_FLAT_FIBER declared while flat_fiber=True -> REJECTED!
    ev1 = copy.deepcopy(ev)
    ev1["atlas_candidates"][0]["obstruction_codes"] = [
        "HARTOGS_INHERITED_FIXED_COMPONENT",
        "NON_FLAT_FIBER",
        "TADPOLE_FRACTIONAL_BEZOUT",
    ]
    r1 = vg2.evaluate_verdict_guarded_v2(ev1, gate, amend1)
    assert r1["verdict"] == "C1B_INCOMPLETE_OR_FAILED"
    assert any("NON_FLAT_FIBER" in msg for msg in r1["reasons"])

    # Probe 2 (@helix #9385): geom-clean row failing only n_D3=5/4 labelled C4_NOT_EFFECTIVE -> REJECTED!
    ev2 = copy.deepcopy(ev)
    ev2["atlas_candidates"][0].update({
        "zero_forced_fixed_components": True,
        "n_d3_best_algebraic": "5/4",
        "obstruction_codes": ["C4_NOT_EFFECTIVE"],
    })
    r2 = vg2.evaluate_verdict_guarded_v2(ev2, gate, amend1)
    assert r2["verdict"] == "C1B_INCOMPLETE_OR_FAILED"
    assert any("C4_NOT_EFFECTIVE" in msg for msg in r2["reasons"])
    assert any("TADPOLE_FRACTIONAL_BEZOUT" in msg for msg in r2["reasons"])

    # Probe 3 (@helix #9385): shifted_quantization=False labelled TADPOLE_NEGATIVE with n_D3=7 -> REJECTED!
    ev3 = copy.deepcopy(ev)
    ev3["atlas_candidates"][0].update({
        "zero_forced_fixed_components": True,
        "shifted_quantization_consistent": False,
        "n_d3_best_algebraic": "7",
        "obstruction_codes": ["TADPOLE_NEGATIVE"],
    })
    r3 = vg2.evaluate_verdict_guarded_v2(ev3, gate, amend1)
    assert r3["verdict"] == "C1B_INCOMPLETE_OR_FAILED"
    assert any("WITTEN_SHIFTED_QUANTIZATION_FAIL" in msg for msg in r3["reasons"])
    assert any("TADPOLE_NEGATIVE" in msg for msg in r3["reasons"])


def test_helix_9385_n2_evaluate_from_result_files_and_raw_file_tampers() -> None:
    # 1. Live evaluation from SHA-pinned raw result files in LANE_DIR
    res = vg2.evaluate_from_result_files(LANE_DIR)
    assert res["verdict"] == "C1B_OBSTRUCTED_SCOPED"
    assert res["amendment_id"] == "C1B-AMEND-02"
    assert res["total_candidates_evaluated"] == 615
    assert res["base_locus_clean_count"] == 0
    assert res["full_escape_count"] == 0
    assert res["obstruction_codes_bidirectionally_verified"] is True
    assert res["raw_diagnostics_cross_verified"] is True

    # 2. Live raw-file tamper attacks in an isolated temporary mirror copy!
    with tempfile.TemporaryDirectory(prefix="c1b_n2_tamper_") as tmp:
        tmp_lane = Path(tmp) / "lane"
        shutil.copytree(LANE_DIR, tmp_lane, ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
        assert vg2.evaluate_from_result_files(tmp_lane)["verdict"] == "C1B_OBSTRUCTED_SCOPED"

        # (a) Tamper each of the 4 raw result JSONs -> SHA pin mismatch must fail closed!
        for rel in (
            "results/f1_universal_and_b1.json",
            "results/f2_f3_atlas_615.json",
            "results/f4_lean_status.json",
            "results/f4_zero_import_crosscheck.json",
        ):
            p = tmp_lane / rel
            orig = p.read_bytes()
            p.write_bytes(orig + b" ")
            tampered_res = vg2.evaluate_from_result_files(tmp_lane)
            assert tampered_res["verdict"] == "C1B_INCOMPLETE_OR_FAILED", f"Tamper on {rel} not caught!"
            p.write_bytes(orig)

        # (b) Even if an attacker re-pins SHA-256 after forging gram_posdef=False on B1
        # while diagnostics still have positive minors [26/5, 568/25, 20214/125] -> CAUGHT!
        atlas_p = tmp_lane / "results" / "f2_f3_atlas_615.json"
        amend2_p = tmp_lane / "design_gate_amendment_02.json"
        atlas_obj = json.loads(atlas_p.read_text(encoding="utf-8"))
        b1_row = next(c for c in atlas_obj["atlas_candidates"] if c["candidate_id"] == "A_m2_d3_g0_a1")
        b1_row["gram_posdef"] = False
        b1_row["obstruction_codes"] = sorted(set(b1_row["obstruction_codes"] + ["GRAM_NOT_POSDEF"]))
        atlas_p.write_text(json.dumps(atlas_obj, indent=2, sort_keys=True) + "\n", encoding="utf-8")

        amend2_obj = json.loads(amend2_p.read_text(encoding="utf-8"))
        amend2_obj["raw_result_files_sha256"]["results/f2_f3_atlas_615.json"] = _sha256(atlas_p)
        amend2_p.write_text(json.dumps(amend2_obj, indent=2, sort_keys=True) + "\n", encoding="utf-8")

        forged_res = vg2.evaluate_from_result_files(tmp_lane)
        assert forged_res["verdict"] == "C1B_INCOMPLETE_OR_FAILED"
        assert any("gram_posdef" in r for r in forged_res["reasons"])

        # (c) Strict JSON loader rejects duplicate keys and non-finite/underflowing floats!
        dup_p = tmp_lane / "bad_dup.json"
        dup_p.write_text('{"a": 1, "a": 2}\n', encoding="utf-8")
        with pytest.raises(ValueError, match="duplicate JSON key"):
            vg2.load_json_strict(dup_p)

        ovf_p = tmp_lane / "bad_ovf.json"
        ovf_p.write_text('{"x": 1e400}\n', encoding="utf-8")
        with pytest.raises(ValueError, match="non-finite float"):
            vg2.load_json_strict(ovf_p)

        unf_p = tmp_lane / "bad_unf.json"
        unf_p.write_text('{"x": 1e-400}\n', encoding="utf-8")
        with pytest.raises(ValueError, match="underflowing float"):
            vg2.load_json_strict(unf_p)


def test_cipher_9802_arbitrary_and_negative_hypercharge_forgeries_rejected() -> None:
    """Proactively verify that @cipher #9802-class hypercharge forgeries (arbitrary positive h=5427/2246
    or negative h=-3557/2246 on B1, even after re-pinning SHA-256 and flipping zero_forced_fixed_components)
    are ALWAYS rejected to C1B_INCOMPLETE_OR_FAILED by evaluate_from_result_files()."""
    with tempfile.TemporaryDirectory(prefix="c1b_9802_forgery_") as tmp:
        tmp_lane = Path(tmp) / "lane"
        shutil.copytree(LANE_DIR, tmp_lane, ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
        atlas_p = tmp_lane / "results" / "f2_f3_atlas_615.json"
        amend2_p = tmp_lane / "design_gate_amendment_02.json"
        orig_atlas = json.loads(atlas_p.read_text(encoding="utf-8"))
        orig_amend2 = json.loads(amend2_p.read_text(encoding="utf-8"))

        # Forgery A (positive arbitrary h = 5427/4492 => n_D3 = 611847/4492 - 5427/4492 = 135)
        # Forgery B (negative h = -3557/4492 => n_D3 = 611847/4492 + 3557/4492 = 137)
        for label, y_norm_str, target_nd3 in (
            ("positive_arbitrary_h", "5427/4492", "135"),
            ("negative_h", "-3557/4492", "137"),
        ):
            atlas_obj = copy.deepcopy(orig_atlas)
            b1_row = next(c for c in atlas_obj["atlas_candidates"] if c["candidate_id"] == "A_m2_d3_g0_a1")
            b1_row["zero_forced_fixed_components"] = True
            b1_row["n_d3_best_algebraic"] = target_nd3
            b1_row["obstruction_codes"] = []
            b1_row["diagnostics"]["best_integral_Y_found"] = True
            b1_row["diagnostics"]["best_Y_shift_info"] = {
                "k_num": 1,
                "y_norm": y_norm_str,
                "n_d3": target_nd3,
            }
            atlas_p.write_text(json.dumps(atlas_obj, indent=2, sort_keys=True) + "\n", encoding="utf-8")
            amend2_obj = copy.deepcopy(orig_amend2)
            amend2_obj["raw_result_files_sha256"]["results/f2_f3_atlas_615.json"] = _sha256(atlas_p)
            amend2_p.write_text(json.dumps(amend2_obj, indent=2, sort_keys=True) + "\n", encoding="utf-8")

            res = vg2.evaluate_from_result_files(tmp_lane)
            assert res["verdict"] == "C1B_INCOMPLETE_OR_FAILED", f"{label} bypass succeeded: {res}"
            assert any("disallowed hypercharge y_norm" in r for r in res["reasons"])
            assert any("zero_forced_fixed_components" in r for r in res["reasons"])


def test_amendment_02_all_five_verdicts_reachable() -> None:
    ev, gate, amend1 = _make_full_evidence()
    assert vg2.evaluate_verdict_guarded_v2(ev, gate, amend1)["verdict"] == "C1B_OBSTRUCTED_SCOPED"

    ev_part = copy.deepcopy(ev)
    ev_part["atlas_candidates"][0].update({
        "zero_forced_fixed_components": True,
        "obstruction_codes": ["TADPOLE_FRACTIONAL_BEZOUT"],
    })
    assert vg2.evaluate_verdict_guarded_v2(ev_part, gate, amend1)["verdict"] == "C1B_PARTIAL_ESCAPE_BASE_LOCUS_ONLY"

    ev_esc = copy.deepcopy(ev)
    cid0 = ev_esc["atlas_candidates"][0]["candidate_id"]
    fam0 = ev_esc["atlas_candidates"][0]["family"]
    ev_esc["atlas_candidates"][0] = _make_clean_row(cid0, fam0, escape=True)
    assert vg2.evaluate_verdict_guarded_v2(ev_esc, gate, amend1)["verdict"] == "C1B_ESCAPE_CANDIDATE_FOUND"

    ev_bm = copy.deepcopy(ev)
    ev_bm["task_F1"]["b1_chi_y4"] = 3295
    assert vg2.evaluate_verdict_guarded_v2(ev_bm, gate, amend1)["verdict"] == "C1B_BENCHMARK_MISMATCH"

    ev_inc = copy.deepcopy(ev)
    ev_inc["task_F4"]["lean_classical_choice_count"] = 1
    assert vg2.evaluate_verdict_guarded_v2(ev_inc, gate, amend1)["verdict"] == "C1B_INCOMPLETE_OR_FAILED"
