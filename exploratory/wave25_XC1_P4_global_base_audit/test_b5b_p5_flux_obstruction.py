"""Independent P5b (d5fd0db + 17f811e) vertical no-go, split A(C1), Lean, and tamper tests."""
from __future__ import annotations

import copy
import json
from pathlib import Path
import shutil

import pytest

import audit_b5b_p5_flux_obstruction as b5b
import verdict

LANE_DIR = Path(__file__).resolve().parent


@pytest.fixture(scope="session", autouse=True)
def cleanup_bytecode():
    yield
    for pycache in LANE_DIR.rglob("__pycache__"):
        if pycache.is_dir():
            shutil.rmtree(pycache)
    for pyc in LANE_DIR.rglob("*.pyc"):
        if pyc.is_file():
            pyc.unlink()


def _load_strict(path: Path) -> dict:
    return json.loads(
        path.read_text(encoding="utf-8"),
        parse_constant=verdict._reject_nonfinite,
    )


def test_b5b_vertical_and_c1_split_results():
    res = _load_strict(LANE_DIR / "results.json")
    assert res["verdict"]["verdict"] == "AUDIT_OBSTRUCTED_SCOPED"

    b5 = res["B5_p5_g4_flux_and_tadpole"]
    assert b5["grade"] == "OBSTRUCTED_SCOPED"
    assert b5["B5b_vertical_flux_and_tadpole_grade"] == "OBSTRUCTED_SCOPED"

    p5b = b5["B5b_vertical_flux_and_tadpole"]
    assert p5b["grade"] == "OBSTRUCTED_SCOPED"

    v = p5b["part3_vertical_no_go"]
    assert v["flux_lattice"]["lattice_match_d5fd0db"] is True
    assert v["flux_lattice"]["transversal_allowed_rank"] == 2
    assert v["dinf_e2_pushforward_zero"] is True
    assert v["ten_vs_tenb_agree_on_transversal"] is True
    assert v["anomaly_residual_uncorrected_nonzero"] is True
    assert v["anomaly_holds_all_transversal"] is True
    assert v["A_CH_gauge_inv_and_transversal"] is True
    assert v["A_CH_equals_minus_G1_identically"] is True
    assert v["higgs_component_map_det"] == "-78/25"
    assert v["gram_G1_G2"] == [["26/5", "11/5"], ["11/5", "53/10"]]
    assert v["unique_vertical_chi10_3_total_H_0"] == {
        "10": "3",
        "5barH_C1": "-117/284",
        "5barH_C2": "117/284",
        "5barM": "3",
        "G4_squared": "585/284",
        "n_D3": "77373/568",
        "integral_component_chiralities": False,
    }
    assert v["vertical_no_go_verified"] is True
    assert v["pinned_match"] is True

    c = p5b["part4_c1_split_obstruction"]
    assert c["fulton_thm63_derived_deg"] == -2
    assert c["node_excess_deg_used"] == -2
    assert c["gamma"] == ["1/5", "-3/5", "-2/5", "-1/5"]
    assert c["t_U_shift"] == "1/5"
    assert c["cartan_norm_gamma"] == "4/5"
    assert c["local"] == {"E6": "3/5", "SU7": "1/5", "I6_node": "-6/5"}
    assert c["sigma_CH_squared"] == "-90"
    assert c["A_C1_dot_A_C2"] == "-36/5"
    assert c["A_C1_squared"] == "36/5"
    assert c["anomaly_identity_1E6_eq_3SU7"] is True
    assert c["A_C1_chirality"] == {
        "10": "3/5",
        "5barH_C1": "-36/5",
        "5barH_C2": "36/5",
        "5barM": "3/5",
    }
    assert c["A_C1_anomaly"] == "0"
    assert c["b2_qC0_excess_audit"]["both_subcases_no_extra_excess"] is True
    assert c["gram_3x3_principal_minors"] == ["26/5", "568/25", "20214/125"]
    assert c["gram_3x3_positive_definite"] is True
    assert c["det_3x3"] == "20214/125"
    assert c["solution"] == {
        "x": "330/1123",
        "y": "-780/1123",
        "alpha": "-65/1123",
        "chi_5barM": "3",
        "G4_squared_algebraic": "2340/1123",
        "n_D3_without_hypercharge": "611847/4492",
    }
    p1123 = c["prime_1123_obstruction"]
    assert p1123["is_1123_prime"] is True
    assert p1123["coprime_numerator_to_1123"] is True
    assert p1123["denominators_over_hypercharge_scan"] == [4492, 22460]
    assert p1123["n_D3_integral_for_some_hypercharge"] is False
    assert p1123["no_integral_hypercharge_with_1123_coprime_shift"] is True
    assert c["pinned_match"] is True


def test_b5b_lean_certificates():
    res = _load_strict(LANE_DIR / "results.json")
    b5b_lean = res["B5_p5_g4_flux_and_tadpole"]["B5b_lean_certificates"]
    assert b5b_lean["grade"] == "VERIFIED_PASS"
    assert b5b_lean["returncode"] == 0
    assert b5b_lean["zero_warnings"] is True
    assert b5b_lean["theorem_count"] == 5
    assert all(b5b_lean["source_checks"].values())
    assert b5b_lean["axioms_allowed_only"] is True
    assert b5b_lean["mutations_killed_count"] == 4
    assert b5b_lean["mutations_total"] == 4


def test_b5b_live_python_mutations():
    """Live mutations: dropping 6-pt E6 excess breaks anomaly; node_excess=-1 breaks 1123 system."""
    targets = b5b.load_p5b_targets()
    ctx = b5b._build_tau41_context()
    v_base = b5b.audit_vertical_chirality(6, targets=targets, ctx=ctx)
    assert v_base["pinned_match"] is True

    v_mut = b5b.audit_vertical_chirality(0, targets=targets, ctx=ctx)
    assert v_mut["anomaly_holds_all_transversal"] is False
    assert v_mut["pinned_match"] is False

    c_mut = b5b.audit_c1_split_flux(v_base, node_excess_deg=-1, targets=targets)
    assert c_mut["pinned_match"] is False
    assert c_mut["det_3x3"] != "20214/125"
    assert c_mut["solution"]["n_D3_without_hypercharge"] != "611847/4492"


def test_b5b_handoff_tamper_detection():
    doc = _load_strict(LANE_DIR / "handoff.json")
    payload = doc["payload"]
    expected = doc["canonical_sha256"]
    assert verdict.canonical_digest(payload) == expected

    for key, mut_val in (
        ("higgs_component_map_det", "-77/25"),
        ("vertical_unique_chi_H_C1", "-116/284"),
        ("A_C1_squared", "37/5"),
        ("det_3x3", "20215/125"),
        ("n_D3_without_hypercharge", "611848/4492"),
        ("prime_1123_obstructed", False),
        ("p5b_lean_theorem_count", 4),
    ):
        tampered = copy.deepcopy(payload)
        tampered["headline_metrics"][key] = mut_val
        assert verdict.canonical_digest(tampered) != expected, f"Tamper missed on {key}"
