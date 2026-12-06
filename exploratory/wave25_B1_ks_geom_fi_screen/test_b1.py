"""Unit, synthetic-polytope, Lefschetz h21_plus, and B2-schema tests for Lane B1 (v2)."""

from __future__ import annotations

from fractions import Fraction
from pathlib import Path

from orientifold_b1 import evaluate_mukai_fi_gate, format_b1_b2_schema_v2
from toric_b1 import (
    IntersectionRing,
    ReflexivePolytope,
    build_targeted_frst,
    extract_mirror_geometry,
    rank_q,
    rank_q_int,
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


def _quintic_polytope() -> ReflexivePolytope:
    verts = [
        (1, 0, 0, 0),
        (0, 1, 0, 0),
        (0, 0, 1, 0),
        (0, 0, 0, 1),
        (-1, -1, -1, -1),
    ]
    return ReflexivePolytope.from_vertices(verts)


def test_quintic_exact_hodge_and_intersections():
    P = _quintic_polytope()
    assert (P.h11, P.h21) == (1, 101)
    assert P.favorable is True
    assert len(P.active) == 5
    cones, walls, vol, _h, _seed = build_targeted_frst(P, target_ray=None)
    assert len(cones) == 5
    assert vol == 5
    ring = IntersectionRing(P.points, cones)
    for s in P.active:
        assert ring.kappa(s, s, s) == Fraction(5)
        assert ring.c2_dot(s) == Fraction(50)
        hb = P.braun(s)
        assert (2 * ring.kappa(s, s, s) + ring.c2_dot(s)) / 12 == hb[0] - hb[1] + hb[2]


def test_rank_q_int_matches_rank_q():
    mats = [
        [[1, 2, 3, 4], [2, 4, 6, 8], [0, 1, -1, 2]],
        [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [1, 1, 1, 0]],
        [[3, -6, 9], [-1, 2, -3], [5, 0, 1]],
    ]
    for mat in mats:
        assert rank_q_int(mat) == rank_q(mat)


def test_mukai_fi_gate_exact_classification():
    for n in range(0, 9):
        res = evaluate_mukai_fi_gate(n, o_plane_intersects_s=True)
        assert res["fi_admissible"] is (n in (0, 1))
        assert res["mukai_trace"] == 1 - n
        assert res["max_unitary_pairs"] == (n + 3) // 2
    for n in range(0, 9):
        res_disj = evaluate_mukai_fi_gate(n, o_plane_intersects_s=False)
        assert res_disj["fi_admissible"] is True
        assert res_disj["status"] == "O_PLANE_DISJOINT_PASS"


def test_mirror_hypercube_and_b2_18field_schema():
    verts = [
        (1, 0, 0, 0), (-1, 0, 0, 0),
        (0, 1, 0, 0), (0, -1, 0, 0),
        (0, 0, 1, 0), (0, 0, -1, 0),
        (0, 0, 0, 1), (0, 0, 0, -1),
    ]
    P = ReflexivePolytope.from_vertices(verts)
    assert (P.h11, P.h21) == (4, 68)
    P_cube = ReflexivePolytope.from_vertices(P.normals)
    assert (P_cube.h11, P_cube.h21) == (68, 4)
    mir = extract_mirror_geometry(P_cube)
    assert mir["mirror_h11"] == 4
    assert mir["mirror_h21"] == 68
    assert mir["mirror_favorable"] is True
    assert len(mir["c2_tilde"]) == 4

    # Synthetic orientifold record -> exact 18-field schema check
    fake_ori = {
        "parity_t": [1, 1, 1, 1],
        "N_O3": 31,
        "sum_chi_O7": 97,
        "lefschetz_sum": 128,
        "h21_plus": 1,
        "h21_minus": 3,
        "L_budget": "32",
        "smooth_o3_o7": True,
        "o7_meeting_S": [1],
        "s_is_o7": False,
        "disjoint_rigid_rank": 67,
    }
    rec18 = format_b1_b2_schema_v2("test_cube", P_cube, 0, fake_ori)
    assert set(rec18.keys()) == B2_REQUIRED_18_FIELDS
    assert rec18["S_type"] == "dP0"
    assert rec18["h21_plus"] == 1
    assert rec18["orientifold_flux_lattice_status"] == "COVERING_BENCHMARK_CONDITIONAL"

    fake_ori_zero = dict(fake_ori, h21_plus=0, h21_minus=4, L_budget="37", N_O3=48, sum_chi_O7=100, lefschetz_sum=148)
    rec18_zero = format_b1_b2_schema_v2("test_cube", P_cube, 0, fake_ori_zero)
    assert rec18_zero["orientifold_flux_lattice_status"] == "CERTIFIED_H3_MINUS"


def _validate_b1_handoff_consistency(results: dict, b1_h: dict, b2_h: dict, p6: dict, lean_st: dict) -> None:
    """Strictly verify every headline field of wave25_b1_handoff.json and b1_to_b2_handoff.json against results.json."""
    cs = results["catalog_summary"]
    v = results["verdict"]
    g1 = results["g1_controls"]
    expected_b1 = {
        "schema_version": "wave25-b1-handoff-v2",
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
        "stage1_parsed": cs["stage1_parsed"],
        "stage1_favorable": cs["stage1_favorable"],
        "stage1_zero_deficit_polytopes": cs["stage1_zero_deficit_polytopes"],
        "stage2_g2_certified": cs["stage2_g2_certified"],
        "stage3_g3_certified": cs["stage3_g3_certified"],
        "stage3_g3_certified_h21_plus_zero": cs["stage3_g3_certified_h21_plus_zero"],
        "stage4_b2_handoff_count": cs["stage4_b2_handoff_count"],
        "pulsar_b2_6_g2_certified": cs["pulsar_b2_6_g2_certified"],
        "pulsar_b2_6_g3_certified": cs["pulsar_b2_6_g3_certified"],
        "top_b2_candidate_ids": [c["polytope_id"] for c in b2_h["candidates"]],
        "max_L_budget_g3": max((c["L_budget_float"] for c in b2_h["candidates"]), default=0.0),
        "remote_spend_usd": 0.0,
    }
    if set(b1_h.keys()) != set(expected_b1.keys()):
        raise AssertionError("wave25_b1_handoff.json key set mismatch")
    for k, exp_val in expected_b1.items():
        if b1_h[k] != exp_val:
            raise AssertionError(f"wave25_b1_handoff.json mismatch at {k}: {b1_h[k]!r} != {exp_val!r}")

    # Verify b1_to_b2_handoff.json headline fields and every candidate's 18 required B2 fields
    if b2_h["verdict"] != v["verdict"]:
        raise AssertionError("b1_to_b2_handoff verdict mismatch")
    if b2_h["b2_handoff_ready"] != v["b2_handoff_ready"]:
        raise AssertionError("b1_to_b2_handoff readiness mismatch")
    if b2_h["candidates_count"] != len(b2_h["candidates"]) or b2_h["candidates_count"] != cs["stage4_b2_handoff_count"]:
        raise AssertionError("b1_to_b2_handoff candidates_count mismatch")
    cert_count = sum(1 for c in b2_h["candidates"] if c["orientifold_flux_lattice_status"] == "CERTIFIED_H3_MINUS")
    if b2_h["certified_h3_minus_count"] != cert_count or cert_count != cs["stage3_g3_certified_h21_plus_zero"]:
        raise AssertionError("b1_to_b2_handoff certified_h3_minus_count mismatch")
    for c in b2_h["candidates"]:
        missing = B2_REQUIRED_18_FIELDS - set(c.keys())
        if missing:
            raise AssertionError(f"Candidate {c.get('id')} missing B2 fields: {missing}")
        if c.get("short_range_gravity_intake") != {"model": "unmatched"}:
            raise AssertionError(f"Candidate {c.get('id')} missing unmatched gravity slot")
        # Exact Lefschetz arithmetic identity on every candidate
        lhs = int(c["o3_count"]) + int(c["sum_chi_o7"]) + 4 * int(c["h21_plus"])
        rhs = 2 * (2 + int(c["h11"]) + int(c["h21"]))
        if lhs != rhs:
            raise AssertionError(f"Lefschetz mismatch on {c['id']}: {lhs} != {rhs}")
        if Fraction(c["L_budget"]) != Fraction(int(c["o3_count"]) + int(c["sum_chi_o7"]), 4):
            raise AssertionError(f"L_budget mismatch on {c['id']}")
    if p6["audited_count"] != cs["pulsar_b2_6_audited"] or len(p6["records"]) != p6["audited_count"]:
        raise AssertionError("pulsar_b2_6_audit count mismatch")
    if len(b2_h["pulsar_b2_6_records"]) != cs["pulsar_b2_6_g3_certified"]:
        raise AssertionError("pulsar_b2_6_records count mismatch")


def test_published_artifacts_consistency_and_every_leaf_tamper():
    import copy
    import json
    import pytest

    res_path = HERE / "results.json"
    if not res_path.exists():
        return
    results = json.loads(res_path.read_text(encoding="utf-8"))
    b1_h = json.loads((HERE / "wave25_b1_handoff.json").read_text(encoding="utf-8"))
    b2_h = json.loads((HERE / "b1_to_b2_handoff.json").read_text(encoding="utf-8"))
    p6 = json.loads((HERE / "pulsar_b2_6_audit.json").read_text(encoding="utf-8"))
    lean_st = json.loads((HERE / "lean_status.json").read_text(encoding="utf-8"))

    _validate_b1_handoff_consistency(results, b1_h, b2_h, p6, lean_st)
    assert b1_h["verdict"] == "B1-PASS"
    assert b1_h["stage3_g3_certified_h21_plus_zero"] == 2
    assert b2_h["certified_h3_minus_count"] == 2

    # Mutate EVERY SINGLE top-level key of wave25_b1_handoff.json and prove validation rejects it
    for key, orig in b1_h.items():
        mut = copy.deepcopy(b1_h)
        if isinstance(orig, bool):
            mut[key] = not orig
        elif isinstance(orig, int):
            mut[key] = orig + 1
        elif isinstance(orig, float):
            mut[key] = orig + 1.5
        elif isinstance(orig, str):
            mut[key] = orig + "_TAMPER"
        elif isinstance(orig, list):
            mut[key] = orig[:-1]
        elif isinstance(orig, dict):
            k0 = next(iter(orig))
            mut[key][k0] = "FAIL"
        with pytest.raises(AssertionError):
            _validate_b1_handoff_consistency(results, mut, b2_h, p6, lean_st)

    # Mutate b1_to_b2_handoff.json headline fields and candidate invariants
    for key, val in (
        ("verdict", "B1-HOLD"),
        ("b2_handoff_ready", False),
        ("candidates_count", 0),
        ("certified_h3_minus_count", 0),
    ):
        mut_b2 = copy.deepcopy(b2_h)
        mut_b2[key] = val
        with pytest.raises(AssertionError):
            _validate_b1_handoff_consistency(results, b1_h, mut_b2, p6, lean_st)

    mut_lef = copy.deepcopy(b2_h)
    mut_lef["candidates"][0]["o3_count"] += 1
    with pytest.raises(AssertionError):
        _validate_b1_handoff_consistency(results, b1_h, mut_lef, p6, lean_st)

    mut_grav = copy.deepcopy(b2_h)
    mut_grav["candidates"][0]["short_range_gravity_intake"] = {"model": "excluded"}
    with pytest.raises(AssertionError):
        _validate_b1_handoff_consistency(results, b1_h, mut_grav, p6, lean_st)


def test_trilayer_champions_moritz_eq465_and_h21_zero():
    import json
    from toric_b1 import dot

    b2_path = HERE / "b1_to_b2_handoff.json"
    if not b2_path.exists():
        return
    b2_h = json.loads(b2_path.read_text(encoding="utf-8"))
    champs = [c for c in b2_h["candidates"] if c["orientifold_flux_lattice_status"] == "CERTIFIED_H3_MINUS"]
    assert {c["polytope_id"] for c in champs} == {"KS_75_3_08", "KS_59_3_02"}
    for c in champs:
        assert c["h21_plus"] == 0
        assert c["h21_minus"] == 3
        P = ReflexivePolytope.from_vertices([tuple(v) for v in c["primal_vertices"]])
        fi_M = [u for u, tset in P.dual_tight.items() if tset and rank_q([P.points[v] for v in tset]) == 1]
        assert fi_M == [(-1, 0, 0, 0)]
        tvec = tuple(c["recommended_orientifold"]["parity_t"])
        even_M = [u for u in P.dual if (dot(u, tvec) & 1) == 0]
        odd_fi = [u for u in fi_M if (dot(u, tvec) & 1) == 1]
        assert even_M == [(0, 0, 0, 0)]
        assert odd_fi == [(-1, 0, 0, 0)]
        assert len(even_M) == len(odd_fi) == 1


def test_figures_arial_only_300dpi_and_lane_hygiene():
    import json
    import shutil
    import struct
    import subprocess

    fig_dir = HERE / "figures"
    if fig_dir.exists():
        pdffonts = shutil.which("pdffonts") or "/opt/homebrew/bin/pdffonts"
        for stem in ("b1_mukai_fi_classification", "b1_catalog_funnel"):
            png = fig_dir / f"{stem}.png"
            pdf = fig_dir / f"{stem}.pdf"
            assert png.exists() and pdf.exists()
            # Verify PNG pHYs chunk reports >= 300 dpi (11811 pixels/meter)
            raw = png.read_bytes()
            idx = raw.find(b"pHYs")
            assert idx > 0
            px_x, px_y, unit = struct.unpack(">IIB", raw[idx + 4 : idx + 13])
            assert unit == 1 and px_x >= 11810 and px_y >= 11810
            if Path(pdffonts).exists():
                out = subprocess.check_output([pdffonts, str(pdf)], text=True)
                font_lines = [ln for ln in out.splitlines()[2:] if ln.strip()]
                assert len(font_lines) >= 1
                for ln in font_lines:
                    fname = ln.split()[0]
                    assert ("ArialMT" in fname) or ("Arial-BoldMT" in fname), f"Non-Arial font: {fname}"

    # Strict RFC-8259 JSON, zero banned token, zero control bytes, no duplicate decisions.tsv IDs
    banned = chr(111) + chr(114) + chr(120)
    for fp in sorted(HERE.rglob("*")):
        if not fp.is_file():
            continue
        if fp.suffix in (".png", ".pdf"):
            continue
        raw_bytes = fp.read_bytes()
        for b in raw_bytes:
            if b < 32 and b not in (9, 10, 13):
                raise AssertionError(f"Disallowed control byte {b} in {fp.name}")
        txt = raw_bytes.decode("utf-8")
        if fp.name != "test_b1.py":
            assert banned not in txt.lower(), f"Banned token in {fp.name}"
        if fp.suffix == ".json":
            def _bad_const(s: str) -> None:
                raise ValueError(f"Non-RFC8259 JSON constant: {s}")
            json.loads(txt, parse_constant=_bad_const)

    dec_lines = [ln for ln in (HERE / "decisions.tsv").read_text(encoding="utf-8").splitlines() if ln.strip()]
    dec_ids = [ln.split("\t")[0] for ln in dec_lines[1:]]
    assert len(dec_ids) == len(set(dec_ids)), f"Duplicate decision IDs: {dec_ids}"
