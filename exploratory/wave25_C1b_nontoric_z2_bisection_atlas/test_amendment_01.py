"""Acyclic Amendment 01 verification suite closing @helix #9196 M1, m1, m2, m3.

Runs with ZERO skipped tests in both git worktrees and .git-less mirrors.
"""
from __future__ import annotations

import copy
import hashlib
import json
from pathlib import Path
import subprocess

import pytest

import verdict_guarded as vg

LANE_DIR = Path(__file__).resolve().parent
GATE_PATH = LANE_DIR / "design_gate.json"
AMEND_PATH = LANE_DIR / "design_gate_amendment_01.json"
PROV_PATH = LANE_DIR / "provenance_record.json"
BANNED_TOKEN = chr(111) + chr(114) + chr(120)


def _strict_load(path: Path) -> dict:
    raw = path.read_text(encoding="utf-8")

    def _no_dups(pairs):
        d = {}
        for k, v in pairs:
            if k in d:
                raise ValueError(f"duplicate JSON key: {k}")
            d[k] = v
        return d

    def _no_nonfinite(tok):
        raise ValueError(f"non-finite JSON constant: {tok}")

    return json.loads(raw, object_pairs_hook=_no_dups, parse_constant=_no_nonfinite)


def _full_grid_evidence(gate: dict, clean_id: str | None = None, escape_id: str | None = None) -> dict:
    b1 = gate["benchmark_b1_expected"]
    grid = vg.generate_preregistered_grid()
    cands = []
    for fam, ids in grid.items():
        for cid in ids:
            is_esc = (cid == escape_id)
            is_cln = (cid == clean_id) or is_esc
            ob_codes = [] if is_esc else (
                ["TADPOLE_FRACTIONAL_BEZOUT"] if is_cln else ["HARTOGS_INHERITED_FIXED_COMPONENT"]
            )
            cands.append({
                "candidate_id": cid,
                "family": fam,
                "control_classification": "physical",
                "base_params": {"grid_id": cid},
                "smooth_nontoric_base": True,
                "flat_fiber_no_b1_b2_S": True,
                "c4_effective": True,
                "zero_forced_fixed_components": is_cln,
                "higgs_split_i6_yukawa_ok": is_cln,
                "ker_iota_star_minus2_exists": is_cln,
                "gram_posdef": True,
                "shifted_quantization_consistent": is_esc,
                "chi_10": "3",
                "chi_5bar_m": "3",
                "chi_5bar_h_c1": "0",
                "chi_5bar_h_c2": "0",
                "n_d3_best_algebraic": "120" if is_esc else "611847/4492",
                "obstruction_codes": ob_codes,
            })
    return {
        "provenance": {
            "remote_spend_usd": 0,
            "tracked_runs_launched": 0,
            "quarantine_clean": True,
            "upstream_pins_verified": True,
        },
        "task_F1": {
            "b1_kbar_cubed": b1["kbar_cubed"],
            "b1_chi_y4": b1["chi_y4"],
            "b1_det_k3": b1["det_k3"],
            "b1_g4_sq_alg": b1["g4_sq_alg"],
            "b1_n_d3": b1["n_d3_without_hypercharge"],
            "b1_fulton_excess_deg": b1["fulton_node_excess_deg"],
            "universal_chi_zero_residual": True,
            "h11_eq_1_nogo_proved": True,
        },
        "task_F4": {
            "lean_theorem_count": 24,
            "lean_classical_choice_count": 0,
            "lean_mutations_rejected": 10,
            "lean_mutations_total": 10,
            "lean_zero_warnings_sorry": True,
            "zero_import_crosscheck_passed": True,
        },
        "atlas_candidates": cands,
    }


def test_amendment_01_pins_and_hygiene_zero_skips():
    """Closes m3: verifies D00 pins, provenance_record.json, and live git when present, with 0 skips."""
    gate = _strict_load(GATE_PATH)
    amend = _strict_load(AMEND_PATH)
    prov = _strict_load(PROV_PATH)

    assert amend["preregistered_grid_total"] == 615
    assert vg.verify_d00_freeze_pins(amend, LANE_DIR) == []
    assert hashlib.sha256((LANE_DIR / "verdict_guarded.py").read_bytes()).hexdigest() == amend["verdict_guarded_sha256"]
    assert hashlib.sha256(PROV_PATH.read_bytes()).hexdigest() == amend["provenance_record_sha256"]

    # Always verify pinned quarantine record (even in .git-less mirror -> zero skipped tests!)
    for qsha in gate["quarantined_commits_must_not_be_ancestors"]:
        assert prov["quarantine_merge_base_exit_codes"][qsha] == 1

    # Additionally verify live git ancestry when .git is present
    repo_root = LANE_DIR.parents[1]
    if (repo_root / ".git").exists():
        for qsha in gate["quarantined_commits_must_not_be_ancestors"]:
            rc = subprocess.run(
                ["git", "merge-base", "--is-ancestor", qsha, "HEAD"],
                cwd=repo_root,
                capture_output=True,
            ).returncode
            assert rc == 1
        rc_base = subprocess.run(
            ["git", "merge-base", "--is-ancestor", prov["base_commit"], "HEAD"],
            cwd=repo_root,
            capture_output=True,
        ).returncode
        assert rc_base == 0

    for fname in ("design_gate_amendment_01.json", "verdict_guarded.py", "provenance_record.json", "test_amendment_01.py"):
        txt = (LANE_DIR / fname).read_text(encoding="utf-8")
        assert BANNED_TOKEN not in txt.lower()
        assert all(ord(ch) >= 32 or ch in "\n\r\t" for ch in txt)


def test_all_five_verdicts_reachable_on_full_615_grid():
    gate = _strict_load(GATE_PATH)
    amend = _strict_load(AMEND_PATH)

    r_obs = vg.evaluate_verdict_guarded(_full_grid_evidence(gate), gate, amend, LANE_DIR)
    assert r_obs["verdict"] == "C1B_OBSTRUCTED_SCOPED"
    assert r_obs["total_candidates_evaluated"] == 615
    assert r_obs["link3_full_pass_claimed"] is False
    assert r_obs["gate_5_credit"] == "OPEN"

    r_part = vg.evaluate_verdict_guarded(_full_grid_evidence(gate, clean_id="B_m2_d3_g0_a1"), gate, amend, LANE_DIR)
    assert r_part["verdict"] == "C1B_PARTIAL_ESCAPE_BASE_LOCUS_ONLY"
    assert r_part["base_locus_clean_ids"] == ["B_m2_d3_g0_a1"]

    r_esc = vg.evaluate_verdict_guarded(_full_grid_evidence(gate, escape_id="D1_d1_1_d2_1_m2_a10"), gate, amend, LANE_DIR)
    assert r_esc["verdict"] == "C1B_ESCAPE_CANDIDATE_FOUND"
    assert r_esc["full_escape_ids"] == ["D1_d1_1_d2_1_m2_a10"]
    assert r_esc["link3_full_pass_claimed"] is False

    ev_bad_b1 = _full_grid_evidence(gate)
    ev_bad_b1["task_F1"]["b1_chi_y4"] = 3295
    assert vg.evaluate_verdict_guarded(ev_bad_b1, gate, amend, LANE_DIR)["verdict"] == "C1B_BENCHMARK_MISMATCH"

    ev_inc = _full_grid_evidence(gate)
    ev_inc["task_F4"]["lean_classical_choice_count"] = 1
    assert vg.evaluate_verdict_guarded(ev_inc, gate, amend, LANE_DIR)["verdict"] == "C1B_INCOMPLETE_OR_FAILED"


def test_helix_9196_M1_four_empty_stubs_rejected():
    """Exact @helix #9196 M1 probe: 4 minimal stubs must yield INCOMPLETE, never OBSTRUCTED."""
    gate = _strict_load(GATE_PATH)
    amend = _strict_load(AMEND_PATH)
    ev = _full_grid_evidence(gate)
    ev["atlas_candidates"] = [
        {"candidate_id": "A_m2_d2_g0_a1", "family": "family_A"},
        {"candidate_id": "B_m2_d2_g0_a1", "family": "family_B"},
        {"candidate_id": "C_V3_m2_d2_g0_a1", "family": "family_C"},
        {"candidate_id": "D1_d1_1_d2_1_m2_a10", "family": "family_D"},
    ]
    res = vg.evaluate_verdict_guarded(ev, gate, amend, LANE_DIR)
    assert res["verdict"] == "C1B_INCOMPLETE_OR_FAILED"
    assert any("missing required keys" in r for r in res["reasons"])
    assert any("incomplete preregistered grid" in r for r in res["reasons"])


def test_helix_9196_M1_partial_grid_and_missing_obstruction_codes_rejected():
    """Dropping even 1 of 615 preregistered IDs or omitting obstruction_codes yields INCOMPLETE."""
    gate = _strict_load(GATE_PATH)
    amend = _strict_load(AMEND_PATH)

    ev_drop = _full_grid_evidence(gate)
    ev_drop["atlas_candidates"].pop()
    res_drop = vg.evaluate_verdict_guarded(ev_drop, gate, amend, LANE_DIR)
    assert res_drop["verdict"] == "C1B_INCOMPLETE_OR_FAILED"
    assert any("missing 1/615" in r for r in res_drop["reasons"])

    ev_no_ob = _full_grid_evidence(gate)
    ev_no_ob["atlas_candidates"][0]["obstruction_codes"] = []
    res_no_ob = vg.evaluate_verdict_guarded(ev_no_ob, gate, amend, LANE_DIR)
    assert res_no_ob["verdict"] == "C1B_INCOMPLETE_OR_FAILED"
    assert any("named obstruction_code" in r for r in res_no_ob["reasons"])


def test_helix_9196_m1_unknown_family_rejected():
    """Exact @helix #9196 m1 probe: unknown family_Z with escape fields yields INCOMPLETE."""
    gate = _strict_load(GATE_PATH)
    amend = _strict_load(AMEND_PATH)
    ev = _full_grid_evidence(gate)
    rogue = copy.deepcopy(ev["atlas_candidates"][0])
    rogue.update({
        "candidate_id": "Z_rogue_1",
        "family": "family_Z",
        "zero_forced_fixed_components": True,
        "higgs_split_i6_yukawa_ok": True,
        "ker_iota_star_minus2_exists": True,
        "shifted_quantization_consistent": True,
        "n_d3_best_algebraic": "100",
        "obstruction_codes": [],
    })
    ev["atlas_candidates"].append(rogue)
    res = vg.evaluate_verdict_guarded(ev, gate, amend, LANE_DIR)
    assert res["verdict"] == "C1B_INCOMPLETE_OR_FAILED"
    assert any("unknown family 'family_Z'" in r for r in res["reasons"])


def test_helix_9196_m2_escape_missing_flux_fields_yields_incomplete():
    """Exact @helix #9196 m2 probe: escape missing n_d3 or chi_5bar_m yields INCOMPLETE, NOT PARTIAL."""
    gate = _strict_load(GATE_PATH)
    amend = _strict_load(AMEND_PATH)
    for drop_key in ("n_d3_best_algebraic", "chi_5bar_m"):
        ev = _full_grid_evidence(gate, escape_id="D1_d1_1_d2_1_m2_a10")
        target = next(c for c in ev["atlas_candidates"] if c["candidate_id"] == "D1_d1_1_d2_1_m2_a10")
        del target[drop_key]
        res = vg.evaluate_verdict_guarded(ev, gate, amend, LANE_DIR)
        assert res["verdict"] == "C1B_INCOMPLETE_OR_FAILED"
        assert any(drop_key in r for r in res["reasons"])


def test_synthetic_control_and_float_rejected():
    """Non-physical control_classification yields INCOMPLETE; float n_d3 raises ValueError."""
    gate = _strict_load(GATE_PATH)
    amend = _strict_load(AMEND_PATH)

    ev_syn = _full_grid_evidence(gate, escape_id="D1_d1_1_d2_1_m2_a10")
    target = next(c for c in ev_syn["atlas_candidates"] if c["candidate_id"] == "D1_d1_1_d2_1_m2_a10")
    target["control_classification"] = "synthetic"
    assert vg.evaluate_verdict_guarded(ev_syn, gate, amend, LANE_DIR)["verdict"] == "C1B_INCOMPLETE_OR_FAILED"

    ev_flt = _full_grid_evidence(gate, escape_id="D1_d1_1_d2_1_m2_a10")
    target_f = next(c for c in ev_flt["atlas_candidates"] if c["candidate_id"] == "D1_d1_1_d2_1_m2_a10")
    target_f["n_d3_best_algebraic"] = 120.0
    with pytest.raises(ValueError, match="float"):
        vg.evaluate_verdict_guarded(ev_flt, gate, amend, LANE_DIR)
