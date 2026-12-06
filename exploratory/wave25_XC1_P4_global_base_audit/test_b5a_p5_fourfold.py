"""Independent Chow-ring P5a (4d8a012 + e925f64), mutation, Lean, and handoff tamper tests."""
from __future__ import annotations

import copy
import json
from pathlib import Path
import shutil

import pytest

import audit_b5a_p5_fourfold as b5a
import lean_check_p5a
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


def test_b5a_chow_ring_euler_and_control():
    res = _load_strict(LANE_DIR / "results.json")
    b5 = res["B5_p5_g4_flux_and_tadpole"]
    assert b5["grade"] == "OBSTRUCTED_SCOPED"
    assert b5["B5b_vertical_flux_and_tadpole_grade"] == "OBSTRUCTED_SCOPED"

    p5a = b5["B5a_p5_fourfold_ring_and_euler"]
    assert p5a["grade"] == "VERIFIED_PASS"

    fan = p5a["fan_and_top"]
    assert fan["n_rays"] == 10
    assert fan["n_cones"] == 16
    assert fan["all_unimodular"] is True
    assert fan["n_walls"] == 24
    assert fan["all_walls_oriented_2"] is True
    assert fan["link_euler_V_E_F"] == 2
    assert fan["probe_winding_counts"] == [1, 1, 1, 1]
    assert fan["n_sr_generators"] == 21
    assert fan["sr_max_degree"] == 2
    assert fan["e_inf_all_in_sr"] is True
    assert fan["eq43_dual_exponent_match"] is True

    bc = p5a["base_chern_classes"]
    assert bc["chi_B"] == 8
    assert bc["c2_dot_HSG"] == [9, 2, 8]
    assert bc["hrr_c1_c2_eq_24"] is True
    assert bc["adjunction_S_ok"] is True
    assert bc["adjunction_G_ok"] is True
    assert bc["adjunction_P_ok"] is True

    ctrl = p5a["smooth_p112_control"]
    assert ctrl["pi_c1_X4_zero"] is True
    assert ctrl["pi_c1_Yhat4_zero"] is True
    assert ctrl["pi_c2_X4_matches_12_Kbar"] is True
    assert ctrl["eq226_identity_exact"] is True
    assert ctrl["chi_X4_smooth_Z2"] == "4176"
    assert ctrl["chi_Yhat4_smooth_U1"] == "4146"
    assert ctrl["eq226_conifold_diff_actual"] == "-30"

    t41 = p5a["tau41_fourfold"]
    assert t41["all_cone_integrals_eq_1"] is True
    assert t41["all_9_monomials_equal"] is True
    assert t41["d_inf_x5_push_zero"] is True
    assert t41["c1_Y4_zero"] is True
    assert t41["pi_star_c2_HSG"] == ["48", "-24", "-12"]
    assert t41["chi_Y4"] == 3294
    assert t41["chi_over_24"] == "549/4"
    assert t41["shift_invariant_ok"] is True
    assert t41["cartan_ok"] is True
    assert t41["cartan_block"] == [
        [4, -2, 0, 0],
        [-2, 4, -2, 0],
        [0, -2, 4, -2],
        [0, 0, -2, 4],
    ]
    assert t41["pinned_match_4d8a012_e925f64"] is True

    vflux = t41["vertical_flux_space"]
    assert vflux["transversal_vertical_H22_rank"] == 2
    assert vflux["transversal_pairing_nondegenerate"] is True


def test_b5a_mutations_base_chern_and_non_unimodular_fan():
    """Live Python mutations: c2(B).H: 9->8 shifts chi(Y4) by -48; non-unimodular cone fails fan check."""
    pinned = b5a.load_p5a_targets()
    cones = [tuple(c) for c in pinned["p5_ring_checks"]["cones"]]

    # Mutation 1: perturb c2(B).H from 9 to 8 -> exact delta chi(Y4) = -12 * Kbar.H^2 = -48 (3246 != 3294)
    mut_c2 = b5a.derive_base_chern_classes(c2_override=(8, 2, 8))
    assert mut_c2["hrr_c1_c2_eq_24"] is False
    mut_tau = b5a.verify_tau41_fourfold(pinned, mut_c2, cones)
    assert mut_tau["chi_Y4"] == 3246
    assert mut_tau["pinned_match_4d8a012_e925f64"] is False

    # Mutation 2: break cone unimodularity by swapping e2 -> e3 in first cone
    bad_cones = list(cones)
    bad_cones[0] = ("e0", "e1", "e3")
    with pytest.raises(ValueError, match="Non-unimodular cones"):
        b5a.verify_fan_and_top(bad_cones)


def test_b5a_lean_certificates():
    res = _load_strict(LANE_DIR / "results.json")
    b5_lean = res["B5_p5_g4_flux_and_tadpole"]["B5a_lean_certificates"]
    assert b5_lean["grade"] == "VERIFIED_PASS"
    assert b5_lean["theorem_count"] == 6
    assert b5_lean["returncode"] == 0
    assert b5_lean["zero_warnings"] is True
    assert all(b5_lean["source_checks"].values())
    assert b5_lean["axioms_allowed_only"] is True
    assert b5_lean["mutations_killed_count"] == 4
    assert b5_lean["mutations_total"] == 4


def test_b5a_handoff_tamper_detection():
    doc = _load_strict(LANE_DIR / "handoff.json")
    payload = doc["payload"]
    expected = doc["canonical_sha256"]
    assert verdict.canonical_digest(payload) == expected

    for key, bad_val in (
        ("chi_Y4", 3292),
        ("chi_over_24", "548/4"),
        ("transversal_vertical_flux_rank", 1),
        ("p5a_lean_theorem_count", 5),
        ("smooth_control_conifold_diff", "-28"),
    ):
        tampered = copy.deepcopy(payload)
        tampered["headline_metrics"][key] = bad_val
        assert verdict.canonical_digest(tampered) != expected, f"Tamper missed on {key}"
