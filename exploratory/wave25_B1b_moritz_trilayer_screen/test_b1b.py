"""Unit, SNF torsion, Hirzebruch F0, anchor-seed, handoff-tamper, and figure-hygiene tests for Lane B1b."""

from __future__ import annotations

import copy
import json
import shutil
import struct
import subprocess
from fractions import Fraction
from pathlib import Path

import pytest

from orientifold_b1b import evaluate_mukai_fi_gate
from toric_b1b import (
    ReflexivePolytope,
    canonical_b2_vertex_hash_id,
    check_moritz_trilayer_exact,
    lattice_index_snf,
    screen_2face_p2_and_dp1,
)

HERE = Path(__file__).resolve().parent

B2_REQUIRED_18_FIELDS = {
    "id",
    "h11",
    "h21",
    "dual_vertices_M",
    "L_budget",
    "L_convention",
    "o3_count",
    "sum_chi_o7",
    "h11_minus",
    "h21_minus",
    "h21_plus",
    "h3_minus_basis_provenance",
    "orientifold_flux_lattice_status",
    "S_type",
    "r_S",
    "orientifold_type",
    "o7_hits_S",
    "neutral_condenser_rank",
}


def test_mukai_fi_gate_f0_dp0_dp1_vs_dp_ge2():
    f0 = evaluate_mukai_fi_gate("F0", o_plane_intersects_s=True)
    assert f0["fi_admissible"] is True
    assert f0["status"] == "MUKAI_FI_PASS_F0"
    assert f0["picard_rank"] == 2
    assert f0["chi_top"] == 4
    assert f0["mukai_trace"] == 0
    assert f0["max_unitary_pairs"] == 2

    for fam, expected in (("P2", True), ("dP1", True), ("F0", True), ("dP2", False), ("dP3", False)):
        res = evaluate_mukai_fi_gate(fam, o_plane_intersects_s=True)
        assert res["fi_admissible"] is expected
        res_disj = evaluate_mukai_fi_gate(fam, o_plane_intersects_s=False)
        assert res_disj["fi_admissible"] is True
        assert res_disj["status"] == "O_PLANE_DISJOINT_PASS"


def test_snf_index_distinguishes_index2_vs_torsion_free_trilayers():
    verts_59_3 = [
        (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0),
        (-2, 0, -1, 0), (-2, -1, 0, 0), (1, 1, 1, 2), (-3, -1, -1, -2),
    ]
    verts_58_4 = verts_59_3 + [(1, 1, 1, 1)]
    Pm59 = ReflexivePolytope.from_vertices(verts_59_3)
    P59 = ReflexivePolytope.from_vertices(Pm59.normals)
    assert canonical_b2_vertex_hash_id(P59.h11, P59.h21, P59.normals) == "ks_h59_3_167d46278021"
    assert lattice_index_snf(P59.dual) == 2

    Pm58 = ReflexivePolytope.from_vertices(verts_58_4)
    P58 = ReflexivePolytope.from_vertices(Pm58.normals)
    assert canonical_b2_vertex_hash_id(P58.h11, P58.h21, P58.normals) == "ks_h58_4_d1056aa39c59"
    assert lattice_index_snf(P58.dual) == 1
    assert lattice_index_snf(P58.points) == 1
    tri58 = check_moritz_trilayer_exact(P58)
    assert tri58["is_moritz_trilayer"] is True
    assert tri58["mirror_torsion_free"] is True
    assert tri58["facet_interior_M"] == [[-1, 0, 0, 0]]
    scr58 = screen_2face_p2_and_dp1(P58, find_dp1=True, find_f0=True)
    assert scr58["p2_strict_ready"] == 66
    assert scr58["dp1_zero_deficit"] == 156
    assert scr58["f0_zero_deficit"] == 51


def _validate_b1b_handoff(results: dict, h1: dict, h2: dict, lean_st: dict) -> None:
    cs = results["catalog_summary"]
    v = results["verdict"]
    g1 = results["g1_controls"]
    expected = {
        "schema_version": "wave25-b1b-handoff-v1",
        "track": results["track"],
        "lane": results["lane"],
        "base_commit": results["base_commit"],
        "verdict": v["verdict"],
        "gates": v["gates"],
        "b2_handoff_ready": v["b2_handoff_ready"],
        "lean_theorems_count": lean_st["theorems_count"],
        "lean_mutations_rejected": lean_st["mutations_rejected"],
        "controls_passed_count": sum(1 for item in g1.values() if item["passed"]),
        "controls_total_count": len(g1),
        "stage1_cgi_scanned": cs["stage1_cgi_scanned"],
        "stage1_favorable_trilayers": cs["stage1_favorable_trilayers"],
        "stage1_torsion_free_trilayers": cs["stage1_torsion_free_trilayers"],
        "stage2_g2_certified": cs["stage2_g2_certified"],
        "stage2_f0_certified": cs["stage2_f0_certified"],
        "stage3_g3_certified_h21_zero": cs["stage3_g3_certified_h21_zero"],
        "stage3_o7_disjoint_f0_survivors": cs["stage3_o7_disjoint_f0_survivors"],
        "stage3_full_o_plane_disjoint_survivors": cs["stage3_full_o_plane_disjoint_survivors"],
        "stage4_b2_handoff_count": cs["stage4_b2_handoff_count"],
        "top_b2_vertex_hash_ids": [c["b2_vertex_hash_id"] for c in h2["candidates"]],
        "max_L_budget_g3": max((c["L_budget_float"] for c in h2["candidates"]), default=0.0),
        "remote_spend_usd": 0.0,
    }
    if set(h1.keys()) != set(expected.keys()):
        raise AssertionError("wave25_b1b_handoff.json key mismatch")
    for k, exp_val in expected.items():
        if h1[k] != exp_val:
            raise AssertionError(f"wave25_b1b_handoff mismatch at {k}: {h1[k]!r} != {exp_val!r}")

    if h2["verdict"] != v["verdict"] or h2["b2_handoff_ready"] != v["b2_handoff_ready"]:
        raise AssertionError("b1b_to_b2_handoff verdict/readiness mismatch")
    if h2["candidates_count"] != len(h2["candidates"]) or h2["candidates_count"] != cs["stage4_b2_handoff_count"]:
        raise AssertionError("b1b_to_b2_handoff count mismatch")
    if h2["certified_h3_minus_torsion_free_count"] != len(h2["candidates"]):
        raise AssertionError("certified_h3_minus_torsion_free_count mismatch")
    if h2["o7_disjoint_f0_count"] != sum(1 for c in h2["candidates"] if c["has_o7_disjoint_f0"]):
        raise AssertionError("o7_disjoint_f0_count mismatch")

    for c in h2["candidates"]:
        missing = B2_REQUIRED_18_FIELDS - set(c.keys())
        if missing:
            raise AssertionError(f"Missing B2 18 fields on {c.get('id')}: {missing}")
        if c["mirror_lattice_index"] != 1 or not c["mirror_torsion_free"]:
            raise AssertionError(f"Non-torsion-free export on {c['id']}")
        if c["mirror_geometry"]["divisor_basis_elim_det"] != 1:
            raise AssertionError(f"Non-unimodular mirror basis on {c['id']}")
        if c["h21_plus"] != 0 or c["orientifold_flux_lattice_status"] != "CERTIFIED_H3_MINUS":
            raise AssertionError(f"Expected CERTIFIED_H3_MINUS h21+=0 on {c['id']}")
        if not c["moritz_eq465_pass"]:
            raise AssertionError(f"Moritz Eq. 4.65 failed on {c['id']}")
        if c["short_range_gravity_intake"] != {"model": "unmatched"}:
            raise AssertionError(f"Unmatched gravity slot tampered on {c['id']}")
        lhs = int(c["o3_count"]) + int(c["sum_chi_o7"])
        rhs = 2 * (2 + int(c["h11"]) + int(c["h21"]))
        if lhs != rhs or Fraction(c["L_budget"]) != Fraction(lhs, 4):
            raise AssertionError(f"Exact Lefschetz h21+=0 mismatch on {c['id']}")
        if c["b2_vertex_hash_id"] != canonical_b2_vertex_hash_id(c["h11"], c["h21"], c["dual_vertices_M"]):
            raise AssertionError(f"Canonical B2 vertex hash mismatch on {c['id']}")


def test_published_b1b_handoffs_and_every_leaf_tamper():
    res_path = HERE / "results.json"
    if not res_path.exists():
        return
    results = json.loads(res_path.read_text(encoding="utf-8"))
    h1 = json.loads((HERE / "wave25_b1b_handoff.json").read_text(encoding="utf-8"))
    h2 = json.loads((HERE / "b1b_to_b2_handoff.json").read_text(encoding="utf-8"))
    lean_st = json.loads((HERE / "lean_status.json").read_text(encoding="utf-8"))

    _validate_b1b_handoff(results, h1, h2, lean_st)
    assert h1["verdict"] == "B1B-TORSION-FREE-PASS"
    assert "ks_h58_4_d1056aa39c59" in h1["top_b2_vertex_hash_ids"]

    # Mutate EVERY SINGLE key of wave25_b1b_handoff.json
    for key, orig in h1.items():
        mut = copy.deepcopy(h1)
        if isinstance(orig, bool):
            mut[key] = not orig
        elif isinstance(orig, int):
            mut[key] = orig + 1
        elif isinstance(orig, float):
            mut[key] = orig + 2.5
        elif isinstance(orig, str):
            mut[key] = orig + "_TAMPER"
        elif isinstance(orig, list):
            mut[key] = orig[:-1]
        elif isinstance(orig, dict):
            k0 = next(iter(orig))
            mut[key][k0] = "FAIL"
        with pytest.raises(AssertionError):
            _validate_b1b_handoff(results, mut, h2, lean_st)

    # Mutate b1b_to_b2_handoff.json candidate invariants
    for field, bad_val in (
        ("mirror_lattice_index", 2),
        ("h21_plus", 1),
        ("o3_count", 999),
        ("short_range_gravity_intake", {"model": "excluded"}),
        ("b2_vertex_hash_id", "ks_h0_0_000000000000"),
    ):
        mut2 = copy.deepcopy(h2)
        mut2["candidates"][0][field] = bad_val
        with pytest.raises(AssertionError):
            _validate_b1b_handoff(results, h1, mut2, lean_st)


def test_b1b_figure_arial_only_300dpi():
    fig_dir = HERE / "figures"
    if not fig_dir.exists():
        return
    png = fig_dir / "b1b_torsion_free_trilayers.png"
    pdf = fig_dir / "b1b_torsion_free_trilayers.pdf"
    assert png.exists() and pdf.exists()
    raw = png.read_bytes()
    idx = raw.find(b"pHYs")
    assert idx > 0
    px_x, px_y, unit = struct.unpack(">IIB", raw[idx + 4 : idx + 13])
    assert unit == 1 and px_x >= 11810 and px_y >= 11810
    pdffonts = shutil.which("pdffonts") or "/opt/homebrew/bin/pdffonts"
    if Path(pdffonts).exists():
        out = subprocess.check_output([pdffonts, str(pdf)], text=True)
        font_lines = [ln for ln in out.splitlines()[2:] if ln.strip()]
        assert len(font_lines) >= 1
        for ln in font_lines:
            fname = ln.split()[0]
            assert ("ArialMT" in fname) or ("Arial-BoldMT" in fname), f"Non-Arial font: {fname}"


def test_sl4z_isomorphism_and_p2_mark_ks74_4_04():
    from toric_b1b import det_q
    from run_b1b_trilayers import _evaluate_surface_hit

    bridge_path = HERE / "sl4z_bridge_ks74_4_04.json"
    if not bridge_path.exists():
        return
    br = json.loads(bridge_path.read_text(encoding="utf-8"))
    U = br["sl4z_matrix_U"]
    assert int(det_q(U)) == 1
    assert br["source_b2_id"] == "ks_h74_4_83725afcb6a8"
    assert br["target_b2_id"] == "ks_h74_4_ab37185cc002"

    v_pred = [(-5, -3, -1, -2), (-4, -2, -1, 0), (0, 0, 1, 0), (0, 1, 0, 0), (1, 0, 0, 0), (1, 1, 1, 2), (1, 1, 1, 1)]
    v_04 = [tuple(int(x) for x in v) for v in br["p2_mark_b2_schema_v2"]["dual_vertices_M"]]
    mapped = sorted(tuple(sum(v[k] * U[k][j] for k in range(4)) for j in range(4)) for v in v_pred)
    assert mapped == sorted(v_04)

    P_04 = ReflexivePolytope.from_vertices(ReflexivePolytope.from_vertices(v_04).normals)
    scr_04 = screen_2face_p2_and_dp1(P_04, find_dp1=False, find_f0=False)
    hit_04 = next(
        h for h in scr_04["p2_hits"] if h["ray"] == br["p2_star_ray"] and sorted(h["star_verts"]) == sorted(br["p2_star_verts"])
    )
    rec = _evaluate_surface_hit(P_04, hit_04)
    assert rec["g2_pass"] is True
    assert rec["g3_pass_h21_zero"] is True
    m = br["p2_mark_b2_schema_v2"]
    assert m["S_type"] == "dP0"
    assert m["h21_plus"] == 0
    assert m["L_budget"] == "40"
    assert m["sum_chi_o7"] == 139 and m["o3_count"] == 21
    assert m["e3_condenser_count"] == 58 and m["so8_condenser_count"] == 15
    assert m["primal_fan_sha256"] == rec["fan_sha256"]
    assert m["short_range_gravity_intake"] == {"model": "unmatched"}


def test_case1_p2_marks_addendum():
    from fractions import Fraction
    from build_case1_p2_addendum import certify_single_case1_mark, verify_c3_z3_monomial_action
    from orientifold_b1b import parity_bits
    from run_b1b_trilayers import _find_eq465_parity_vectors
    from toric_b1b import det_q

    case1_path = HERE / "case1_p2_marks.json"
    if not case1_path.exists():
        return

    def _no_dups(pairs):
        out = {}
        for k, v in pairs:
            assert k not in out, f"Duplicate JSON key: {k}"
            out[k] = v
        return out

    raw = case1_path.read_text(encoding="utf-8")
    data = json.loads(raw, object_pairs_hook=_no_dups)
    json.dumps(data, allow_nan=False)

    cs = data["census_summary"]
    assert cs["total_b1b_torsion_free_trilayers_audited"] == 9
    assert cs["b1b_eq465_certified_trilayers"] == 5
    assert cs["b1b_case1_p2_polytopes_certified"] == 4
    assert cs["b1_index2_case1_p2_polytopes_certified"] == 2
    assert cs["total_certified_case1_polytopes"] == 6
    assert cs["total_certified_case1_marks_exported"] == 11

    marks = data["case1_marks"]
    assert len(marks) == 11
    seen_ids = set()
    seen_keys = set()
    for m in marks:
        assert m["id"] not in seen_ids, f"Duplicate mark id: {m['id']}"
        seen_ids.add(m["id"])
        mk = (m["b2_vertex_hash_id"], m["primal_fan_sha256"], m["target_ray"], tuple(m["parity_t"]))
        assert mk not in seen_keys, f"Duplicate full mark key: {mk}"
        seen_keys.add(mk)
        assert m["S_type"] == "dP0" and m["r_S"] == 1
        assert m["s_is_o7"] is True and m["o7_hits_S"] is True
        assert m["o7_meeting_S"] == [] and m["o3_on_S"] == 0
        assert m["h11_minus"] == 0 and m["h21_plus"] == 0 and m["moritz_eq465_pass"] is True
        assert m["orientifold_flux_lattice_status"] == "CERTIFIED_H3_MINUS"
        # Both top-level and nested parity_t must exist and agree (closes voxel #1167/#1182 fallback)
        assert m["recommended_orientifold"]["parity_t"] == m["parity_t"]
        assert m["recommended_orientifold"]["s_is_o7"] is True
        assert m["recommended_orientifold"]["o7_meeting_S"] == []
        assert m["recommended_orientifold"]["o3_on_S"] == 0
        # Exact local C^3/Z_3 proof
        lp = m["local_c3_z3_proof"]
        assert lp["c3_z3_local_action"] == [-1, -1, -1]
        assert lp["c3_z3_det"] == -1
        assert lp["c3_z3_orientifold_case"] == "CASE_I_ISOLATED_COMPACT_O7"
        assert lp["all_10_degree3_monomials_verified"] is True
        assert lp["odd_degree3_monomials_count"] == 10 and lp["even_degree3_monomials_count"] == 0
        assert lp["even_monomials_in_Delta"] == [[0, 0, 0, 0]]
        assert lp["tight_S_odd_count"] == 2 and lp["tight_S_total_count"] == 2
        assert lp["hypersurface_generic_on_S"] is True
        # Exact tadpole identities
        L_all = Fraction(m["L_budget"])
        ta = m["case1_tadpole_accounting"]
        assert m["o3_count"] + m["sum_chi_o7"] == 4 * L_all
        assert ta["sum_chi_O7_bulk_excluding_S"] == m["sum_chi_o7"] - 3
        assert Fraction(ta["L_bulk_excluding_S_quotient"]) == L_all - Fraction(3, 4)
        assert Fraction(ta["L_net_SU7_SO3_quotient"]) == L_all - Fraction(7, 2)
        assert Fraction(ta["L_net_USp8_SU4_Sdual_quotient"]) == L_all - Fraction(7, 2)
        assert Fraction(ta["L_net_SU8_SO4_quotient"]) == L_all - 4
        # Strict Link 4 OPEN & 1-key unmatched gravity
        assert m["short_range_gravity_intake"] == {"model": "unmatched"}
        slots = m["link4_readiness_slots"]
        assert len(slots) == 5
        assert all(str(v).startswith("OPEN") for v in slots.values())

    # Live from-scratch recertification of 3 representative Case I marks (torsion-free + index-2)
    # plus 1 Case II contrast control and exact-zero B1B_SEED_58_4 — 100% self-contained!
    by_parent_ray = {(m["parent_polytope_id"], m["target_ray"]): m for m in marks}
    for key in (("KS_74_4_04", 11), ("KS_74_4_28", 69), ("KS_59_3_02", 7)):
        m = by_parent_ray[key]
        v_M = [tuple(int(x) for x in v) for v in m["dual_vertices_M"]]
        P = ReflexivePolytope.from_vertices(ReflexivePolytope.from_vertices(v_M).normals)
        rebuilt = certify_single_case1_mark(
            P,
            m["parent_polytope_id"],
            m["source_lane"],
            m["mirror_lattice_index"],
            m["target_ray"],
            m["star_verts"],
            tuple(m["parity_t"]),
            m.get("sl4z_b2_champion_bridge"),
        )
        assert rebuilt["primal_fan_sha256"] == m["primal_fan_sha256"]
        assert rebuilt["sum_chi_o7"] == m["sum_chi_o7"]
        assert rebuilt["o3_count"] == m["o3_count"]
        assert rebuilt["local_c3_z3_proof"] == m["local_c3_z3_proof"]

    # Contrast live with Case II KS_74_4_04 ray 7 -> (+1, +1, -1)
    m04 = by_parent_ray[("KS_74_4_04", 11)]
    P04 = ReflexivePolytope.from_vertices(
        ReflexivePolytope.from_vertices([tuple(int(x) for x in v) for v in m04["dual_vertices_M"]]).normals
    )
    loc_c2 = verify_c3_z3_monomial_action(P04, 7, [2, 8, 13], (1, 1, 1, 1))
    assert loc_c2["c3_z3_orientifold_case"] == "CASE_II_NONCOMPACT_BULK_O7_MEETING_S"
    assert sorted(loc_c2["c3_z3_local_action"]) == [-1, 1, 1]
    assert int(det_q(m04["sl4z_b2_champion_bridge"]["sl4z_matrix_U"])) == 1

    # Verify exact-zero Case I pre-candidates on B1B_SEED_58_4
    h2 = json.loads((HERE / "b1b_to_b2_handoff.json").read_text(encoding="utf-8"))
    rec58 = next(c for c in h2["candidates"] if c["polytope_id"] == "B1B_SEED_58_4")
    P58 = ReflexivePolytope.from_vertices([tuple(int(x) for x in v) for v in rec58["primal_vertices"]])
    eq_ts_58 = _find_eq465_parity_vectors(P58)
    scr58 = screen_2face_p2_and_dp1(P58, find_dp1=False, find_f0=False)
    pbits58 = {i: parity_bits(P58.points[i]) for i in P58.active}
    c1_pre_58 = [
        h
        for h in scr58["p2_hits"]
        if h["zero_deficit"]
        and pbits58[h["ray"]] in eq_ts_58
        and all(pbits58[v] != pbits58[h["ray"]] for v in h["star_verts"])
    ]
    assert eq_ts_58 == [(1, 1, 1, 0)]
    assert len(c1_pre_58) == 0
