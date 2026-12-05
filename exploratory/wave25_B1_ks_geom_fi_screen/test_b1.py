"""Unit and synthetic-polytope verification tests for the Lane B1 engine."""

from __future__ import annotations

import json
from fractions import Fraction
from pathlib import Path
import pytest

from orientifold_b1 import evaluate_mukai_fi_gate
from toric_b1 import ReflexivePolytope, build_targeted_frst, IntersectionRing, extract_mirror_geometry

HERE = Path(__file__).resolve().parent


def _quintic_polytope() -> ReflexivePolytope:
    """Standard reflexive 4-simplex (P^4 / quintic CY3, h11=1, h21=101)."""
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
    # Every hyperplane divisor H on the quintic has H^3 = 5, c2.H = 50, chi(O_H) = (10+50)/12 = 5
    for s in P.active:
        assert ring.kappa(s, s, s) == Fraction(5)
        assert ring.c2_dot(s) == Fraction(50)
        hb = P.braun(s)
        assert (2 * ring.kappa(s, s, s) + ring.c2_dot(s)) / 12 == hb[0] - hb[1] + hb[2]


def test_mukai_fi_gate_exact_classification():
    # Invariant (O-plane intersects S): only dP_0 and dP_1 pass
    for n in range(0, 9):
        res = evaluate_mukai_fi_gate(n, o_plane_intersects_s=True)
        assert res["fi_admissible"] is (n in (0, 1))
        assert res["mukai_trace"] == 1 - n
        assert res["max_unitary_pairs"] == (n + 3) // 2
    # O-plane disjoint: all smooth dP_n pass unorientifolded quiver FI
    for n in range(0, 9):
        res_disj = evaluate_mukai_fi_gate(n, o_plane_intersects_s=False)
        assert res_disj["fi_admissible"] is True
        assert res_disj["status"] == "O_PLANE_DISJOINT_PASS"


def test_mirror_quintic_extraction_smoke():
    # Dual of the quintic is P^4 / Z_5^3 with mirror h11 = 101; instead test a self-mirror/small-h21
    # product-like reflexive polytope: P^1 x P^1 x P^1 x P^1 (16 vertices, h11=4, h21=68)
    verts = [
        (1, 0, 0, 0), (-1, 0, 0, 0),
        (0, 1, 0, 0), (0, -1, 0, 0),
        (0, 0, 1, 0), (0, 0, -1, 0),
        (0, 0, 0, 1), (0, 0, 0, -1),
    ]
    P = ReflexivePolytope.from_vertices(verts)
    # Cross-polytope has h11 = 4, h21 = 68; its dual (hypercube) has h11 = 68, h21 = 4!
    assert (P.h11, P.h21) == (4, 68)
    P_cube = ReflexivePolytope.from_vertices(P.normals)
    assert (P_cube.h11, P_cube.h21) == (68, 4)
    mir = extract_mirror_geometry(P_cube)
    assert mir["mirror_h11"] == 4
    assert mir["mirror_h21"] == 68
    assert mir["mirror_favorable"] is True
    assert len(mir["c2_tilde"]) == 4
    assert len(mir["kappa_tilde_sparse"]) > 0
    assert len(mir["ambient_mori_generators"]) >= 4
