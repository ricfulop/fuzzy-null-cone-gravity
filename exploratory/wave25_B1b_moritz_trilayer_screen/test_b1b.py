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
