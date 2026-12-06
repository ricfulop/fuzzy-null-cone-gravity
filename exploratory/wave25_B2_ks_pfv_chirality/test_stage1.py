"""Independent verification, brute-force cross-check, and tamper tests for Stage 1."""

from __future__ import annotations

import json
from fractions import Fraction
from itertools import product
from pathlib import Path

from pfv_engine import run_published_controls, search_pfv_bounded, verify_pfv_exact
from toric_mirror import (
    ReflexivePair,
    build_mirror_period_geometry,
    certified_smooth_mirror_frst,
    check_moritz_trilayer,
    verify_frst_exact_rational,
    verify_lcs_monodromies,
)
from verdict import pfv_row_grade, stage1_verdict

ROOT = Path(__file__).resolve().parent


def _exact_inertia(mat: list[list[Fraction]]) -> tuple[int, int, int]:
    """Exact rational congruence inertia (n_pos, n_neg, n_zero) of a symmetric matrix."""
    n = len(mat)
    m = [[Fraction(x) for x in row] for row in mat]
    pos = neg = 0
    active = list(range(n))
    while active:
        piv = next((i for i in active if m[i][i] != 0), None)
        if piv is None:
            pair = next(
                ((i, j) for i in active for j in active if i < j and m[i][j] != 0),
                None,
            )
            if pair is None:
                break
            i, j = pair
            for k in range(n):
                m[i][k] += m[j][k]
            for k in range(n):
                m[k][i] += m[k][j]
            piv = i
        d = m[piv][piv]
        if d > 0:
            pos += 1
        else:
            neg += 1
        rest = [i for i in active if i != piv]
        for i in rest:
            if m[i][piv] != 0:
                fac = m[i][piv] / d
                for k in rest:
                    m[i][k] -= fac * m[piv][k]
        for i in rest:
            m[i][piv] = m[piv][i] = Fraction(0)
        active = rest
    return pos, neg, n - pos - neg


def test_published_controls_replay_exact() -> None:
    ctrl_data = json.loads((ROOT / "inputs" / "published_controls.json").read_text(encoding="utf-8"))
    out = run_published_controls(ctrl_data["dkmmr"], ctrl_data["orome"])
    assert all(v == "PASS" for v in out["grades"].values()), out["grades"]
    assert out["positive_dkmmr"]["det_N"] == 107648
    assert out["positive_dkmmr"]["Q_PFV"] == "56"
    assert out["regression_orome_L50"]["det_N"] == 179200
    assert out["regression_orome_L50"]["Q_PFV"] == "51"
    assert out["regression_orome_L50"]["all_pass"] is False
    assert out["regression_orome_L51"]["all_pass"] is True


def test_stage1_results_independent_replay_and_hodge_signature() -> None:
    res = json.loads((ROOT / "stage1_pfv_results.json").read_text(encoding="utf-8"))
    json.dumps(res, allow_nan=False)

    recomputed_verdict = stage1_verdict(
        res["controls"]["grades"],
        res["polytopes"],
        expected_cohort_count=res["expected_cohort_count"],
    )
    assert recomputed_verdict == res["stage1_verdict"] == "B2-PFV-FOUND"
    assert res["polytopes_scanned_count"] == len(res["polytopes"]) == 9
    assert res["polytopes_with_pfv_count"] == 6
    assert res["total_certified_pfv_count"] == sum(p["certified_pfv_count"] for p in res["polytopes"])
    assert res["total_certified_pfv_count"] == 409

    for poly in res["polytopes"]:
        assert poly["orientifold_flux_lattice_status"] == "COVERING_BENCHMARK_CONDITIONAL"
        mg = poly["mirror_geometry"]
        d = poly["h21"]
        assert all(verify_lcs_monodromies(mg["cubic"], mg["c2"]))
        l_bud = Fraction(poly["L_budget"])
        for row in poly["top_pfv_by_lowest_Q"]:
            chk = verify_pfv_exact(
                mg["cubic"],
                mg["c2"],
                mg["mori_generators"],
                row["M"],
                row["K_pub"],
                l_bud,
                ncf=0,
            )
            assert chk["all_pass"] is True
            assert pfv_row_grade(chk["checks"]) == "PASS"
            assert chk["Q_PFV"] == row["Q_PFV"]
            assert chk["det_N"] == row["det_N"]
            assert chk["p"] == row["p"]
            assert chk["cone_margin"] == row["cone_margin"]

        # Exact Hodge-index signature (1, d-1, 0) & positive mirror volume on lowest-Q witness
        if poly["top_pfv_by_lowest_Q"]:
            top = poly["top_pfv_by_lowest_Q"][0]
            p_vec = [Fraction(x) for x in top["p"]]
            C = mg["cubic"]
            vol = sum(
                C[i][j][k] * p_vec[i] * p_vec[j] * p_vec[k]
                for i in range(d)
                for j in range(d)
                for k in range(d)
            ) / 6
            assert vol > 0
            G = [
                [sum(C[i][j][k] * p_vec[k] for k in range(d)) for j in range(d)]
                for i in range(d)
            ]
            assert _exact_inertia(G) == (1, d - 1, 0)


def test_fast_quadratic_solver_matches_bruteforce_exactly() -> None:
    """Prove zero missed roots by comparing fast solver to exhaustive brute force."""
    res = json.loads((ROOT / "stage1_pfv_results.json").read_text(encoding="utf-8"))
    # Test on the top h21=4 winner ks_h61_4_2f7f7313ad51 in small exact box
    target = next(p for p in res["polytopes"] if p["id"] == "ks_h61_4_2f7f7313ad51")
    mg = target["mirror_geometry"]
    l_bud = Fraction(target["L_budget"])

    fast = search_pfv_bounded(
        mg["cubic"],
        mg["c2"],
        mg["mori_generators"],
        l_bud,
        m_max_abs=2,
        m_max_l1=4,
        k_max_abs=3,
        m_parity="even_M_sublattice",
    )
    fast_set = {(tuple(r["M"]), tuple(r["K_pub"])) for r in fast["top_by_lowest_Q"]}

    # Independent brute-force scan over the exact same box (pre-filtering only M invertibility & shifts)
    from pfv_engine import contract_cubic, period_shifts
    from toric_mirror import det_q

    brute_set = set()
    for m_tup in product((-2, 0, 2), repeat=4):
        first_nz = next((x for x in m_tup if x != 0), 0)
        if first_nz <= 0 or sum(abs(x) for x in m_tup) > 4:
            continue
        lin, const = period_shifts(mg["cubic"], mg["c2"], m_tup, ncf=0)
        if const.denominator != 1 or any(x.denominator != 1 for x in lin):
            continue
        if int(det_q(contract_cubic(mg["cubic"], m_tup))) == 0:
            continue
        for k_tup in product(range(-3, 4), repeat=4):
            if all(x == 0 for x in k_tup):
                continue
            neg_mk = -sum(mv * kv for mv, kv in zip(m_tup, k_tup))
            if neg_mk <= 0 or Fraction(neg_mk, 2) > l_bud:
                continue
            rec = verify_pfv_exact(
                mg["cubic"], mg["c2"], mg["mori_generators"], m_tup, k_tup, l_bud, ncf=0
            )
            if rec["all_pass"]:
                brute_set.add((m_tup, k_tup))

    assert len(brute_set) >= 1
    assert fast["certified_pfv_count"] == len(brute_set)
    assert fast_set == brute_set


def test_all_9_polytope_frsts_pass_exact_rational_certification_without_qhull() -> None:
    """Audit closure (@swift-pulsar): verify all 9 mirror FRSTs in pure exact Q arithmetic."""
    res = json.loads((ROOT / "stage1_pfv_results.json").read_text(encoding="utf-8"))
    for poly in res["polytopes"]:
        pair = ReflexivePair([tuple(v) for v in poly["vertices_M"]])
        frst = certified_smooth_mirror_frst(pair)
        assert frst is not None
        heights_q = {int(k): Fraction(v) for k, v in frst["heights"].items()}
        cert = verify_frst_exact_rational(pair, frst["cones"], heights_q)
        assert cert["certified"] is True, f"{poly['id']} failed exact FRST cert: {cert}"
        assert cert["exact_volume"] == poly["mirror_geometry"]["frst_total_volume"]
        assert cert["num_cones"] == poly["mirror_geometry"]["frst_num_cones"]
        assert cert["facet_barycentric_probes_passed"] == len(pair.verts_N)
        assert cert["cone_interior_disjointness_passed"] == cert["num_cones"]


def test_moritz_trilayer_lcs_check_and_ks_h58_4_simplicial_mirror() -> None:
    """Verify Moritz (2305.06363 Eq. 4.65) LCS check: ks_h60_4 fails, trilayer ks_h58_4 passes."""
    res = json.loads((ROOT / "stage1_pfv_results.json").read_text(encoding="utf-8"))
    h60 = next(p for p in res["polytopes"] if p["id"] == "ks_h60_4_a4c5f7b3b568")
    pair60 = ReflexivePair([tuple(v) for v in h60["vertices_M"]])
    assert check_moritz_trilayer(pair60) == []
    # All 8 nonzero vertices of Delta on ks_h60_4 have odd dot product with (1,1,1,1),
    # zero facet-interior points, so psi_0=0 fails Moritz Eq. (4.65) (1 != 0)
    assert len(pair60.points_M) == len(pair60.verts_M) + 1 == 9
    assert all(sum(v) % 2 == 1 for v in pair60.verts_M)

    # Exact Moritz trilayer (58, 4) polytope ks_h58_4_d1056aa39c59 (L=32, 27 P^2 rays)
    verts_58_4 = [
        (1, 0, 0, 0),
        (0, 1, 0, 0),
        (0, 0, 1, 0),
        (1, 1, 1, 2),
        (-3, -1, -1, -2),
        (-2, 0, -1, 0),
        (-2, -1, 0, 0),
        (1, 1, 1, 1),
    ]
    pair58 = ReflexivePair(verts_58_4)
    info58 = pair58.hodge_and_favorability()
    assert info58["h11_X"] == 58 and info58["h21_X"] == 4
    assert info58["favorable_X"] is True and info58["favorable_mirror"] is True
    assert len(pair58.p2_two_face_triangles_on_X()) == 27
    trilayer_hits = check_moritz_trilayer(pair58)
    assert len(trilayer_hits) == 1
    assert trilayer_hits[0]["facet_interior_count_M"] == 1

    # Strict smooth_unimodular rejects ambient orbifold cones; simplicial trilayer succeeds
    assert build_mirror_period_geometry(pair58, allow_simplicial_trilayer=False) is None
    geom58 = build_mirror_period_geometry(pair58, allow_simplicial_trilayer=True)
    assert geom58 is not None
    assert geom58["smooth_unimodular"] is False
    assert geom58["c2"] == [12, 12, 12, 14]
    assert geom58["monodromy_Sp_Z_all_pass"] is True

    frst58 = certified_smooth_mirror_frst(pair58, allow_simplicial_orbifold_ambient=True)
    assert frst58 is not None
    heights58 = {int(k): Fraction(v) for k, v in frst58["heights"].items()}
    cert58 = verify_frst_exact_rational(
        pair58, frst58["cones"], heights58, allow_simplicial_orbifold_ambient=True
    )
    assert cert58["certified"] is True
    assert cert58["facet_barycentric_probes_passed"] == len(pair58.verts_N)
    assert cert58["cone_interior_disjointness_passed"] == cert58["num_cones"]
    assert geom58["basis_method"] == "unimodular_cone"
    assert geom58["mirror_lattice_index"] == 1
    assert geom58["mirror_torsion_free"] is True


def test_snf_z_basis_unlocks_index2_moritz_trilayer_ks_h59_3() -> None:
    """Verify exact SNF Z-basis unlocks index-2 pi1(X_tilde)=Z2 trilayer ks_h59_3_167d46278021."""
    verts_59_3 = [
        (1, 0, 0, 0),
        (0, 1, 0, 0),
        (0, 0, 1, 0),
        (-2, 0, -1, 0),
        (-2, -1, 0, 0),
        (1, 1, 1, 2),
        (-3, -1, -1, -2),
    ]
    pair59 = ReflexivePair(verts_59_3)
    info59 = pair59.hodge_and_favorability()
    assert info59["h11_X"] == 59 and info59["h21_X"] == 3
    assert info59["favorable_X"] is True and info59["favorable_mirror"] is True
    assert len(pair59.p2_two_face_triangles_on_X()) == 30
    assert len(check_moritz_trilayer(pair59)) == 1

    geom59 = build_mirror_period_geometry(pair59, allow_simplicial_trilayer=True)
    assert geom59 is not None
    assert geom59["basis_method"] == "snf_z_basis"
    assert geom59["mirror_lattice_index"] == 2
    assert geom59["mirror_torsion_free"] is False
    assert geom59["c2"] == [12, 24, 12]
    assert geom59["monodromy_Sp_Z_all_pass"] is True

    # Exact HRR integrality across {-2..2}^3 and interior Kahler volume/inertia check
    C, c2 = geom59["cubic"], geom59["c2"]
    for d_vec in product(range(-2, 3), repeat=3):
        d3 = sum(C[i][j][k] * d_vec[i] * d_vec[j] * d_vec[k] for i in range(3) for j in range(3) for k in range(3))
        c2d = sum(c2[i] * d_vec[i] for i in range(3))
        hrr = Fraction(d3, 6) + Fraction(c2d, 12)
        assert hrr.denominator == 1
    t = [Fraction(1), Fraction(1), Fraction(2)]
    assert all(sum(q[a] * t[a] for a in range(3)) > 0 for q in geom59["mori_generators"])
    vol = sum(C[i][j][k] * t[i] * t[j] * t[k] for i in range(3) for j in range(3) for k in range(3)) / 6
    assert vol == Fraction(4)
    G = [[sum(C[i][j][k] * t[k] for k in range(3)) for j in range(3)] for i in range(3)]
    assert _exact_inertia(G) == (1, 2, 0)


def test_top_polytope_geometry_replays_from_vertices() -> None:
    """Replay reflexivity, favorability, P2 triangle, and mirror FRST from raw vertices."""
    res = json.loads((ROOT / "stage1_pfv_results.json").read_text(encoding="utf-8"))
    target = next(p for p in res["polytopes"] if p["id"] == "ks_h60_4_a4c5f7b3b568")
    pair = ReflexivePair([tuple(v) for v in target["vertices_M"]])
    info = pair.hodge_and_favorability()
    assert info["h11_X"] == 60
    assert info["h21_X"] == 4
    assert info["favorable_X"] is True
    assert info["favorable_mirror"] is True
    p2 = pair.p2_two_face_triangles_on_X()
    assert len(p2) == target["p2_ray_count"] == 22
    geom = build_mirror_period_geometry(pair)
    assert geom is not None
    assert geom["cubic"] == target["mirror_geometry"]["cubic"]
    assert geom["c2"] == target["mirror_geometry"]["c2"]
    assert geom["monodromy_Sp_Z_all_pass"] is True


def test_torsion_free_det1_b1b_anchors_ks_h74_4_and_ks_h58_4() -> None:
    """Certify torsion-free (pi1(X)=pi1(X~)=1, index=1) B1b anchors ks_h74_4 & ks_h58_4 (D20)."""
    from reproduce import canonical_ks_vertex_hash_id

    gate = json.loads((ROOT / "design_gate.json").read_text(encoding="utf-8"))
    box4 = gate["stage1_pfv_engine"]["search_box_by_h21"]["4"]

    # 1. ks_h74_4_83725afcb6a8 = KS_75_3_08 + (1,1,1,1): torsion-free det=1 champion
    verts_74 = [
        (-5, -3, -1, -2),
        (-4, -2, -1, 0),
        (0, 0, 1, 0),
        (0, 1, 0, 0),
        (1, 0, 0, 0),
        (1, 1, 1, 2),
        (1, 1, 1, 1),
    ]
    p74 = ReflexivePair(verts_74)
    info74 = p74.hodge_and_favorability()
    assert info74["h11_X"] == 74 and info74["h21_X"] == 4
    assert info74["favorable_X"] is True and info74["favorable_mirror"] is True
    assert canonical_ks_vertex_hash_id(74, 4, p74.verts_M) == "ks_h74_4_83725afcb6a8"
    assert len(p74.p2_two_face_triangles_on_X()) == 44
    assert len(check_moritz_trilayer(p74)) == 1

    # Pure exact-Q FRST certification without Qhull trust
    frst74 = certified_smooth_mirror_frst(p74, allow_simplicial_orbifold_ambient=True)
    assert frst74 is not None
    h74 = {int(k): Fraction(v) for k, v in frst74["heights"].items()}
    cert74 = verify_frst_exact_rational(
        p74, frst74["cones"], h74, allow_simplicial_orbifold_ambient=True
    )
    assert cert74["certified"] is True
    assert cert74["num_cones"] == 15
    assert cert74["exact_volume"] == 34

    g74 = build_mirror_period_geometry(p74, allow_simplicial_trilayer=True)
    assert g74 is not None
    assert g74["basis_method"] == "unimodular_cone"
    assert g74["mirror_lattice_index"] == 1
    assert g74["mirror_torsion_free"] is True
    assert g74["c2"] == [12, 12, -4, 14]
    assert g74["monodromy_Sp_Z_all_pass"] is True

    pfv74 = search_pfv_bounded(
        g74["cubic"],
        g74["c2"],
        g74["mori_generators"],
        Fraction(40),
        int(box4["M_max_abs"]),
        int(box4["M_max_L1"]),
        int(box4["K_max_abs"]),
        str(box4["M_parity"]),
    )
    assert pfv74["certified_pfv_count"] == 68
    assert pfv74["min_Q_PFV"] == "7"
    all74 = pfv74["all_stored_by_lowest_Q"]
    even74 = [r for r in all74 if all(x % 2 == 0 for x in r["M"]) and all(x % 2 == 0 for x in r["K_pub"])]
    assert len(even74) == 5
    assert even74[0]["Q_PFV"] == "14"
    # Verify exact mirror volume and Lorentzian Hodge inertia (1, 3, 0) on both witnesses
    C74 = g74["cubic"]
    for row, exp_vol in [(all74[0], Fraction(341, 384)), (even74[0], Fraction(341, 48))]:
        pv = [Fraction(x) for x in row["p"]]
        vol = sum(C74[i][j][k] * pv[i] * pv[j] * pv[k] for i in range(4) for j in range(4) for k in range(4)) / 6
        assert vol == exp_vol
        G = [[sum(C74[i][j][k] * pv[k] for k in range(4)) for j in range(4)] for i in range(4)]
        assert _exact_inertia(G) == (1, 3, 0)

    # 2. ks_h58_4_d1056aa39c59: 0 inside frozen box, diagnostic witnesses just outside box
    verts_58 = [
        (1, 0, 0, 0),
        (0, 1, 0, 0),
        (0, 0, 1, 0),
        (1, 1, 1, 2),
        (-3, -1, -1, -2),
        (-2, 0, -1, 0),
        (-2, -1, 0, 0),
        (1, 1, 1, 1),
    ]
    p58 = ReflexivePair(verts_58)
    g58 = build_mirror_period_geometry(p58, allow_simplicial_trilayer=True)
    assert g58 is not None and g58["mirror_lattice_index"] == 1
    pfv58_frozen = search_pfv_bounded(
        g58["cubic"],
        g58["c2"],
        g58["mori_generators"],
        Fraction(32),
        int(box4["M_max_abs"]),
        int(box4["M_max_L1"]),
        int(box4["K_max_abs"]),
        str(box4["M_parity"]),
    )
    assert pfv58_frozen["certified_pfv_count"] == 0
    rec_even = verify_pfv_exact(
        g58["cubic"], g58["c2"], g58["mori_generators"], (10, 6, -2, -12), (1, -2, 2, 2), Fraction(32)
    )
    assert rec_even["all_pass"] is True and rec_even["Q_PFV"] == "15"
    rec_odd = verify_pfv_exact(
        g58["cubic"], g58["c2"], g58["mori_generators"], (5, 3, -1, -6), (1, -2, 2, 2), Fraction(32)
    )
    assert rec_odd["all_pass"] is True and rec_odd["Q_PFV"] == "15/2"
