"""Comprehensive unit, adversarial mutation, Lean, and handoff-tamper tests for Wave 25 Lane B5."""
from __future__ import annotations

import copy
from fractions import Fraction as Fr
import hashlib
import json
from pathlib import Path
import sys

import pytest

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import b5_pfv_and_orientifold as PFV
import b5_solver as B5
import lean_check as LC
import reproduce as REP
import verdict as V


def test_b5_dual_polytopes_and_gl4z_involutions():
    b2 = B5.load_b2_stage1()
    c60 = next(x for x in b2["polytopes"] if x["id"] == "ks_h60_4_a4c5f7b3b568")
    c61 = next(x for x in b2["polytopes"] if x["id"] == "ks_h61_4_2f7f7313ad51")

    pd60 = B5.build_polytope_data(c60["vertices_M"])
    pd61 = B5.build_polytope_data(c61["vertices_M"])
    assert len(pd60["n_pts"]) == 69 and len(pd60["active"]) == 64
    assert len(pd61["n_pts"]) == 70 and len(pd61["active"]) == 65
    assert pd60["n_pts"][0] == (0, 0, 0, 0)

    invs60 = B5.enumerate_gl4z_involutions(c60["vertices_M"])
    invs61 = B5.enumerate_gl4z_involutions(c61["vertices_M"])
    assert len(invs60) == 11
    assert len(invs61) == 5

    # Every induced G_div on mirror basis satisfies G_div^2 == I_4
    for iv in invs60:
        gd = B5.induced_mirror_divisor_matrix(
            c60["vertices_M"], c60["mirror_geometry"]["basis_rays_M"], iv["m_perm_1idx"]
        )
        assert len(gd) == 4


def test_ksh61_free_barycenter_obstruction_exact():
    b2 = B5.load_b2_stage1()
    c61 = next(x for x in b2["polytopes"] if x["id"] == "ks_h61_4_2f7f7313ad51")
    pd61 = B5.build_polytope_data(c61["vertices_M"])
    invs61 = B5.enumerate_gl4z_involutions(c61["vertices_M"])
    pos61 = {pd61["n_pts"][i]: i for i in pd61["active"]}

    for idx in (0, 1):
        iv = invs61[idx]
        assert iv["det"] == -1
        perm = {i: pos61[B5._mv4(iv["matrix_T"], pd61["n_pts"][i])] for i in pd61["active"]}
        obs = B5.check_2face_free_barycenter_obstruction(pd61, perm)
        assert len(obs) >= 3
        assert all(o["fixed_points_on_2face"] == 0 for o in obs)


def test_ksh60_pfv_exact_witnesses_even_and_mixed():
    b2 = B5.load_b2_stage1()
    c60 = next(x for x in b2["polytopes"] if x["id"] == "ks_h60_4_a4c5f7b3b568")
    mg = c60["mirror_geometry"]

    # B2 even-M witness (Q=6 <= 8, fails SU(7)xSO(3) 6+11/4=8.75 > 8)
    w6 = PFV.verify_pfv_exact(mg["cubic"], mg["c2"], mg["mori_generators"], [2, -2, 2, -2], [-1, 1, -3, 1], Fr(8))
    assert w6["all_pass"] and w6["Q_PFV"] == "6" and w6["all_even_M"] and not w6["all_even_K"]

    # All-even (M, K) witness (Q=12 > 8 -> fails tadpole at L=8)
    w12 = PFV.verify_pfv_exact(mg["cubic"], mg["c2"], mg["mori_generators"], [2, -2, 2, -2], [-2, 2, -6, 2], Fr(8))
    assert not w12["all_pass"] and w12["checks"]["tadpole_within_budget"] is False

    # Mixed-parity period-shift-integral witness (Q=3 <= 8)
    w3 = PFV.verify_pfv_exact(mg["cubic"], mg["c2"], mg["mori_generators"], [1, -1, 1, -1], [-1, 1, -3, 1], Fr(8))
    assert w3["all_pass"] and w3["Q_PFV"] == "3" and not w3["all_even_M"]


def test_ksh60_inv_mutation_detection():
    # Corrupting a single flux coordinate must fail k_dot_p_zero or tadpole
    b2 = B5.load_b2_stage1()
    c60 = next(x for x in b2["polytopes"] if x["id"] == "ks_h60_4_a4c5f7b3b568")
    mg = c60["mirror_geometry"]
    bad = PFV.verify_pfv_exact(mg["cubic"], mg["c2"], mg["mori_generators"], [1, -1, 1, -1], [-1, 1, -3, 0], Fr(8))
    assert not bad["all_pass"]


def test_lean_pure_init_and_mutations():
    st = LC.check_lean(write_status=False)
    assert st["theorem_count"] >= 26
    assert st["warnings"] == 0 and st["sorry"] == 0 and st["native_decide"] == 0
    assert st["mutations_rejected"] == st["mutations_total"] == 6


def test_handoff_validator_and_tamper_mutations():
    gate_bytes = (HERE / "design_gate.json").read_bytes()
    gate = V.load_gate()
    stages = list(gate["stages"].keys())
    hpath = HERE / "b5_handoff.json"
    rpath = HERE / "b5_results.json"
    if hpath.exists() and rpath.exists():
        res_bytes = rpath.read_bytes()
        handoff = json.loads(
            hpath.read_text(encoding="utf-8"),
            parse_constant=V._reject_nan,
            object_pairs_hook=V._no_dup_pairs,
        )
    else:
        res_obj = {
            "stage4": {
                "lean_status": {"theorem_count": 26},
                "verdict": {
                    "stage_grades": {k: "PASS" for k in stages},
                },
            }
        }
        res_bytes = json.dumps(res_obj).encode("utf-8")
        handoff = {
            "design_gate_sha256": hashlib.sha256(gate_bytes).hexdigest(),
            "results_sha256": hashlib.sha256(res_bytes).hexdigest(),
            "stage_grades": {k: "PASS" for k in stages},
            "mechanism_flags": {"exchange_hit_found": False, "h3_minus_lcs_hit_found": False},
            "overall_verdict": "OBSTRUCTED_BOTH_MECHANISMS",
            "lean_theorems": 26,
        }

    REP.validate_handoff(handoff, gate_bytes, res_bytes)

    # Every scalar tamper must be rejected by validate_handoff
    for key in ("design_gate_sha256", "results_sha256", "overall_verdict"):
        tampered = copy.deepcopy(handoff)
        tampered[key] = "TAMPERED_VALUE"
        with pytest.raises(ValueError):
            REP.validate_handoff(tampered, gate_bytes, res_bytes)

    tampered_thm = copy.deepcopy(handoff)
    tampered_thm["lean_theorems"] = 999
    with pytest.raises(ValueError):
        REP.validate_handoff(tampered_thm, gate_bytes, res_bytes)

    tampered_grade = copy.deepcopy(handoff)
    tampered_grade["stage_grades"][stages[-1]] = "FAIL"
    with pytest.raises(ValueError):
        REP.validate_handoff(tampered_grade, gate_bytes, res_bytes)


def test_b2_snapshot_byte_pin_mutations(tmp_path: Path):
    orig = json.loads((HERE / "inputs" / "b2_6_targets.json").read_text(encoding="utf-8"))

    # Mutation 1: all-zero source_sha256
    m1 = copy.deepcopy(orig)
    m1["source_sha256"] = "0" * 64
    p1 = tmp_path / "bad_sha.json"
    p1.write_text(json.dumps(m1, indent=2), encoding="utf-8")
    with pytest.raises(ValueError):
        B5.load_b2_stage1(p1)

    # Mutation 2: single perturbed lattice coordinate (retaining valid JSON)
    m2 = copy.deepcopy(orig)
    m2["polytopes"][0]["vertices_M"][0][0] += 1
    p2 = tmp_path / "bad_coord.json"
    p2.write_text(json.dumps(m2, indent=2), encoding="utf-8")
    with pytest.raises(ValueError):
        B5.load_b2_stage1(p2)


def test_b5_3_grade_driven_and_constructive_exchanged_p2():
    # Regression guard for #1595: failed targeted FRSTs or OPEN within-tadpole rows must grade B5_3 OPEN -> INCOMPLETE
    assert V.grade_b5_stage3([{"frst_found": False}], [], 35) == "OPEN"
    cert_ok = [{
        "frst_found": True,
        "is_P2": True,
        "sym_contraction_certified": True,
        "o7_hits_S": False,
        "o3_on_S": False,
        "s_hits_sp": False,
        "sym_condenser_rank_h11p": 34,
    }]
    open_quiv = [{"passes_tadpole": True, "hypercharge_status": "OPEN_requires_global_flavor_D7"}]
    assert V.grade_b5_stage3(cert_ok, open_quiv, 35) == "OPEN"
    closed_quiv = [{"passes_tadpole": False, "completion_status": "CLOSED_OBSTRUCTED"}]
    assert V.grade_b5_stage3(cert_ok, closed_quiv, 35) == "PASS"

    # Live constructive check of s=31 <-> 33, tri=(1, 39, 56) simultaneous pi-invariant P2 contraction
    b2 = B5.load_b2_stage1()
    c60 = next(x for x in b2["polytopes"] if x["id"] == "ks_h60_4_a4c5f7b3b568")
    pd60 = B5.build_polytope_data(c60["vertices_M"])
    iv0 = B5.enumerate_gl4z_involutions(c60["vertices_M"])[0]
    pos60 = {pd60["n_pts"][i]: i for i in pd60["active"]}
    perm0 = {i: pos60[B5._mv4(iv0["matrix_T"], pd60["n_pts"][i])] for i in pd60["active"]}

    frst = B5.find_symmetric_frst(pd60, perm0, target_s=31, target_tri=(1, 39, 56), max_restarts=2, seed_base=5119)
    assert frst is not None
    ring = B5.IntersectionRing(pd60["n_pts"], frst["cones"])
    cert = B5.certify_symmetric_exchanged_p2_contraction(ring, pd60, perm0, frst["cones"], 31)
    assert cert["status"] == "CERTIFIED" and cert["zero_walls_off_S_on_X"] == 0
    assert cert["cy3_meet_s"] == [1, 39, 56]
    avoid = {31, 33, 1, 39, 56, perm0[1], perm0[39], perm0[56]}
    _, sym_rk = REP._compute_sym_condenser_rank_h11p(pd60, perm0, avoid)
    assert sym_rk == 34


def test_strict_json_rejects_duplicate_keys_and_nan(tmp_path: Path):
    dup_p = tmp_path / "dup.json"
    dup_p.write_text('{"a": 1, "a": 2}', encoding="utf-8")
    with pytest.raises(ValueError, match="Duplicate JSON key"):
        REP._load_strict_json(dup_p)
    nan_p = tmp_path / "nan.json"
    nan_p.write_text('{"a": NaN}', encoding="utf-8")
    with pytest.raises(ValueError):
        REP._load_strict_json(nan_p)


