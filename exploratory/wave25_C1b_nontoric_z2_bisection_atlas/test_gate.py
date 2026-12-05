"""Task-0 gate integrity, verdict-reachability, and anti-laundering tests for Wave 25 C1b."""
from __future__ import annotations

import copy
import json
from pathlib import Path
import subprocess

import pytest

import verdict as vmod


LANE_DIR = Path(__file__).resolve().parent
GATE_PATH = LANE_DIR / "design_gate.json"
BANNED_TOKEN = chr(111) + chr(114) + chr(120)


def _strict_load_json(path: Path) -> dict:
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


def _make_candidate(cid: str, fam: str, clean: bool = False, escape: bool = False) -> dict:
    return {
        "candidate_id": cid,
        "family": fam,
        "smooth_nontoric_base": True,
        "flat_fiber_no_b1_b2_S": True,
        "c4_effective": True,
        "zero_forced_fixed_components": clean or escape,
        "higgs_split_i6_yukawa_ok": clean or escape,
        "ker_iota_star_minus2_exists": clean or escape,
        "gram_posdef": True,
        "shifted_quantization_consistent": escape,
        "chi_10": "3",
        "chi_5bar_m": "3",
        "chi_5bar_h_c1": "0",
        "chi_5bar_h_c2": "0",
        "n_d3_best_algebraic": "120" if escape else "611847/4492",
    }


def _base_evidence(gate: dict) -> dict:
    b1 = gate["benchmark_b1_expected"]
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
        "atlas_candidates": [
            _make_candidate("A_0", "family_A", clean=False, escape=False),
            _make_candidate("B_0", "family_B", clean=False, escape=False),
            _make_candidate("C_0", "family_C", clean=False, escape=False),
            _make_candidate("D_0", "family_D", clean=False, escape=False),
        ],
    }


def test_gate_json_strict_and_clean():
    gate = _strict_load_json(GATE_PATH)
    assert gate["lane_id"] == "wave25_C1b_nontoric_z2_bisection_atlas"
    assert gate["scope_locks"]["link3_full_pass_claimed"] is False
    assert gate["scope_locks"]["gate_5_credit"] == "OPEN"
    assert tuple(gate["verdict_enum"]) == vmod.VALID_VERDICTS
    for fname in ("design_gate.json", "verdict.py", "test_gate.py", "decisions.tsv", "sources.tsv"):
        txt = (LANE_DIR / fname).read_text(encoding="utf-8")
        assert BANNED_TOKEN not in txt.lower(), f"banned token in {fname}"
        assert all(ord(ch) >= 32 or ch in "\n\r\t" for ch in txt), f"control byte in {fname}"


def test_all_five_verdicts_reachable():
    gate = _strict_load_json(GATE_PATH)

    # 1. C1B_OBSTRUCTED_SCOPED
    ev1 = _base_evidence(gate)
    r1 = vmod.evaluate_verdict(ev1, gate)
    assert r1["verdict"] == "C1B_OBSTRUCTED_SCOPED"
    assert r1["link3_full_pass_claimed"] is False
    assert r1["gate_5_credit"] == "OPEN"

    # 2. C1B_PARTIAL_ESCAPE_BASE_LOCUS_ONLY
    ev2 = _base_evidence(gate)
    ev2["atlas_candidates"][1] = _make_candidate("B_0", "family_B", clean=True, escape=False)
    r2 = vmod.evaluate_verdict(ev2, gate)
    assert r2["verdict"] == "C1B_PARTIAL_ESCAPE_BASE_LOCUS_ONLY"
    assert r2["base_locus_clean_ids"] == ["B_0"]
    assert r2["full_escape_count"] == 0

    # 3. C1B_ESCAPE_CANDIDATE_FOUND
    ev3 = _base_evidence(gate)
    ev3["atlas_candidates"][3] = _make_candidate("D_0", "family_D", clean=True, escape=True)
    r3 = vmod.evaluate_verdict(ev3, gate)
    assert r3["verdict"] == "C1B_ESCAPE_CANDIDATE_FOUND"
    assert r3["full_escape_ids"] == ["D_0"]
    assert r3["link3_full_pass_claimed"] is False
    assert r3["gate_5_credit"] == "OPEN"

    # 4. C1B_BENCHMARK_MISMATCH
    ev4 = _base_evidence(gate)
    ev4["task_F1"]["b1_chi_y4"] = 3295
    assert vmod.evaluate_verdict(ev4, gate)["verdict"] == "C1B_BENCHMARK_MISMATCH"

    # 5. C1B_INCOMPLETE_OR_FAILED
    ev5 = _base_evidence(gate)
    ev5["task_F4"]["lean_classical_choice_count"] = 1
    assert vmod.evaluate_verdict(ev5, gate)["verdict"] == "C1B_INCOMPLETE_OR_FAILED"


def test_single_field_mutations_prevent_laundering():
    gate = _strict_load_json(GATE_PATH)
    ev = _base_evidence(gate)
    ev["atlas_candidates"][3] = _make_candidate("D_0", "family_D", clean=True, escape=True)
    assert vmod.evaluate_verdict(ev, gate)["verdict"] == "C1B_ESCAPE_CANDIDATE_FOUND"

    # Fractional n_D3 downgrades ESCAPE -> PARTIAL
    m1 = copy.deepcopy(ev)
    m1["atlas_candidates"][3]["n_d3_best_algebraic"] = "241/2"
    assert vmod.evaluate_verdict(m1, gate)["verdict"] == "C1B_PARTIAL_ESCAPE_BASE_LOCUS_ONLY"

    # Negative integral n_D3 downgrades ESCAPE -> PARTIAL
    m2 = copy.deepcopy(ev)
    m2["atlas_candidates"][3]["n_d3_best_algebraic"] = "-1"
    assert vmod.evaluate_verdict(m2, gate)["verdict"] == "C1B_PARTIAL_ESCAPE_BASE_LOCUS_ONLY"

    # Shifted quantization failure downgrades ESCAPE -> PARTIAL
    m3 = copy.deepcopy(ev)
    m3["atlas_candidates"][3]["shifted_quantization_consistent"] = False
    assert vmod.evaluate_verdict(m3, gate)["verdict"] == "C1B_PARTIAL_ESCAPE_BASE_LOCUS_ONLY"

    # Non-zero chiral Higgs triplets downgrades ESCAPE -> PARTIAL
    m4 = copy.deepcopy(ev)
    m4["atlas_candidates"][3]["chi_5bar_h_c1"] = "1"
    assert vmod.evaluate_verdict(m4, gate)["verdict"] == "C1B_PARTIAL_ESCAPE_BASE_LOCUS_ONLY"

    # Float n_D3 is rejected outright (exact rationals required)
    m5 = copy.deepcopy(ev)
    m5["atlas_candidates"][3]["n_d3_best_algebraic"] = 120.0
    with pytest.raises(ValueError, match="float"):
        vmod.evaluate_verdict(m5, gate)

    # Missing family fails closed
    m6 = copy.deepcopy(ev)
    m6["atlas_candidates"].pop(0)
    assert vmod.evaluate_verdict(m6, gate)["verdict"] == "C1B_INCOMPLETE_OR_FAILED"

    # Quarantined ancestry fails closed
    m7 = copy.deepcopy(ev)
    m7["provenance"]["quarantine_clean"] = False
    assert vmod.evaluate_verdict(m7, gate)["verdict"] == "C1B_INCOMPLETE_OR_FAILED"

    # Non-zero tracked run fails closed
    m8 = copy.deepcopy(ev)
    m8["provenance"]["tracked_runs_launched"] = 1
    assert vmod.evaluate_verdict(m8, gate)["verdict"] == "C1B_INCOMPLETE_OR_FAILED"


def test_quarantine_ancestry_when_git_present():
    repo_root = LANE_DIR.parents[1]
    if not (repo_root / ".git").exists():
        pytest.skip("no .git directory in standalone mirror")
    gate = _strict_load_json(GATE_PATH)
    for qsha in gate["quarantined_commits_must_not_be_ancestors"]:
        rc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", qsha, "HEAD"],
            cwd=repo_root,
            capture_output=True,
        ).returncode
        assert rc == 1, f"quarantined commit {qsha} must not be an ancestor"
