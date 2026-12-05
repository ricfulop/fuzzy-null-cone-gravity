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
