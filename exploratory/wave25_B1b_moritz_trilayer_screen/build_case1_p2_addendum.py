"""Generate and exact-verify the Case I (s_is_o7=True, isolated compact O7 on P^2)
addendum artifact `case1_p2_marks.json` for Wave 25 Lane B1b (decision D10).

Grounded in:
  - arXiv:1210.7799v2 App. A.2.2 (Eqs. A.22-A.28): anomaly-free C^3/Z_3 orientifolds
    Sigma = (-,-,-) [SO] and (+,+,+) [USp] correspond to compact O7-planes on blown-up P^2
    with local geometric action (z1, z2, z3) -> (-z1, -z2, -z3), whereas Case II
    Sigma = (-,+,+) / (+,-,-) corresponds to noncompact bulk O7-planes intersecting C^3/Z_3.
  - arXiv:1706.06128v3 Sec. 2.1, 3.1-3.3 (Eqs. 2.2, 3.10, 3.37-3.40): explicit global
    embedding with sigma: Z -> -Z on dP_0 (s_is_o7=True, o7_meeting_S=[], o3_on_S=0)
    yielding Case I SO(N-4) x SU(N) fractional D3-branes with zero net D7/D5 charge
    and quotient D3-charge Q_D3 = (2N - 3)/4 = N/2 - 3/4 (+11/4 for SU(7) x SO(3)).
  - arXiv:1304.2771 p. 4 & arXiv:1612.00853v1 Eq. (6.4): fractional branes carry D7-charges
    (+1, -2, +1) on P^2, so 2N(+1) + (N-4)(-2) = +8[S] cancels -8[S] of compact O7_S^- identically,
    and Q_D3^{quot}(SO) = N/2 - 3/4, Q_D3^{quot}(USp) = N/2 + 3/4 (matching under S-duality
    N_SO = N_USp + 3).

This script leaves frozen design_gate.json, verdict.py, TrilayerCert.lean,
b1b_to_b2_handoff.json, and sl4z_bridge_ks74_4_04.json untouched and byte-identical.
"""

from __future__ import annotations

import hashlib
import json
import pathlib
import sys
from fractions import Fraction

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from orientifold_b1b import enumerate_trilayer_orientifolds, parity_bits
from run_b1b_trilayers import _find_eq465_parity_vectors
from toric_b1b import (
    IntersectionRing,
    ReflexivePolytope,
    build_targeted_frst,
    canonical_b2_vertex_hash_id,
    certify_point_contraction,
    class_rank,
    det_q,
    dot,
    inertia_q,
    rank_q,
    screen_2face_p2_and_dp1,
    solve_q,
)

B1_HANDOFF_PATH = pathlib.Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4"
    "/wave25-B1-ks-geom-fi-screen-2026-12-04/b1_to_b2_handoff.json"
)
B1B_HANDOFF_PATH = HERE / "b1b_to_b2_handoff.json"
SL4Z_BRIDGE_PATH = HERE / "sl4z_bridge_ks74_4_04.json"
OUT_PATH = HERE / "case1_p2_marks.json"


def verify_c3_z3_monomial_action(
    P: ReflexivePolytope,
    ray: int,
    star_verts: list[int],
    parity_t: tuple[int, int, int, int],
) -> dict[str, object]:
    """Compute exact (-1)^{m . t} signs on all 10 degree-3 C^3/Z_3 monomials Z_{ijk} = z_i z_j z_k x_S."""
    vS = P.points[ray]
    v1, v2, v3 = [P.points[a] for a in star_verts]
    if tuple(v1[k] + v2[k] + v3[k] for k in range(4)) != tuple(3 * vS[k] for k in range(4)):
        raise ValueError(f"v1+v2+v3 != 3*vS on ray {ray}, star {star_verts}")

    even_m = sorted([list(m) for m in P.dual if (dot(m, parity_t) & 1) == 0])
    tight_S = [m for m in P.dual if dot(m, vS) == -1]
    if len(tight_S) != 2:
        raise ValueError(f"Expected 2 tight dual points for P^2 ray {ray}, got {len(tight_S)}")
    tight_odd_count = sum(1 for m in tight_S if (dot(m, parity_t) & 1) == 1)
    mA, mB = tight_S
    diff_m = tuple(mA[k] - mB[k] for k in range(4))
    if (dot(diff_m, parity_t) & 1) != 0:
        raise ValueError("Tight dual edge endpoints have unequal parity under t")

    basis_rows = [list(v1), list(v2), list(v3)]
    w = None
    for cand_w in ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)):
        if det_q(basis_rows + [list(cand_w)]) != 0:
            w = cand_w
            break
    if w is None:
        raise ValueError("Degenerate star basis")

    A = [list(v1), list(v2), list(v3), list(w)]
    k0 = next(k for k in range(4) if diff_m[k] != 0)
    signs: dict[str, int] = {}
    for a in range(4):
        for b in range(4 - a):
            c = 3 - a - b
            m0 = solve_q(A, [a, b, c, 0])
            found_m = None
            for n_try in range(-60, 61):
                q = (Fraction(n_try) - m0[k0]) / Fraction(diff_m[k0])
                cand = [m0[k] + q * diff_m[k] for k in range(4)]
                if all(x.denominator == 1 for x in cand):
                    found_m = tuple(int(x) for x in cand)
                    break
            if found_m is None:
                raise ValueError(f"Could not lift monomial ({a},{b},{c}) to M")
            if dot(found_m, vS) != 1:
                raise ValueError("Lifted monomial does not have height 1 on vS")
            signs[f"{a},{b},{c}"] = -1 if (dot(found_m, parity_t) & 1) else 1

    s1, s2, s3 = signs["3,0,0"], signs["0,3,0"], signs["0,0,3"]
    all_consistent = all(
        signs[f"{a},{b},{3 - a - b}"] == (s1**a) * (s2**b) * (s3 ** (3 - a - b))
        for a in range(4)
        for b in range(4 - a)
    )
    if not all_consistent:
        raise ValueError("Degree-3 monomial signs inconsistent with diagonal action")
    det_local = s1 * s2 * s3
    if det_local != -1:
        raise ValueError(f"Local C^3/Z_3 involution determinant {det_local} != -1")

    neg_count = sum(1 for s in (s1, s2, s3) if s == -1)
    if neg_count == 3:
        case_label = "CASE_I_ISOLATED_COMPACT_O7"
    elif neg_count == 1:
        case_label = "CASE_II_NONCOMPACT_BULK_O7_MEETING_S"
    else:
        raise ValueError(f"Unexpected sign pattern {(s1, s2, s3)}")

    return {
        "c3_z3_local_action": [s1, s2, s3],
        "c3_z3_det": det_local,
        "c3_z3_orientifold_case": case_label,
        "all_10_degree3_monomials_verified": all_consistent,
        "odd_degree3_monomials_count": sum(1 for v in signs.values() if v == -1),
        "even_degree3_monomials_count": sum(1 for v in signs.values() if v == 1),
        "even_monomials_in_Delta": even_m,
        "tight_S_total_count": len(tight_S),
        "tight_S_odd_count": tight_odd_count,
        "hypersurface_generic_on_S": (even_m == [[0, 0, 0, 0]] and tight_odd_count == len(tight_S)),
    }


def certify_single_case1_mark(
    P: ReflexivePolytope,
    polytope_id: str,
    source_lane: str,
    mirror_lattice_index: int,
    ray: int,
    star_verts: list[int],
    parity_t: tuple[int, int, int, int],
    sl4z_info: dict[str, object] | None = None,
) -> dict[str, object]:
    """Certify a specific Case I P^2 mark end-to-end from scratch."""
    scr = screen_2face_p2_and_dp1(P)
    hit = next(
        h
        for h in scr["p2_hits"]
        if int(h["ray"]) == ray and list(h["star_verts"]) == list(star_verts)
    )
    cones, walls, vol, _h, seed = build_targeted_frst(
        P,
        target_ray=ray,
        star_verts=list(hit["star_verts"]),
        tight_facets=list(hit["tight_facets"]),
    )
    ring = IntersectionRing(P.points, cones)
    cubes = {k: ring.kappa(k, k, k) for k in P.active}
    c2 = {k: ring.c2_dot(k) for k in P.active}
    for k in P.active:
        if cubes[k].denominator != 1 or c2[k].denominator != 1:
            raise ValueError(f"Non-integral intersection on ray {k}")
        hb = P.braun(k)
        if (2 * cubes[k] + c2[k]) / 12 != hb[0] - hb[1] + hb[2]:
            raise ValueError(f"Braun mismatch on ray {k}")

    nb = ring.neighbours(ray)
    idx = [ray] + nb
    G = [[ring.kappa(i, j, ray) for j in idx] for i in idx]
    keep = [a for a in range(len(idx)) if any(G[a][b] != 0 for b in range(len(idx)))]
    Gk = [[G[a][b] for b in keep] for a in keep]
    idxk = [idx[a] for a in keep]
    meet_S = {idx[a] for a in keep} - {ray}
    r = rank_q(Gk)
    npos, nneg, nzero = inertia_q(Gk)
    disjoint_rigids = sorted(set(P.pure_rigid) - meet_S - {ray})
    d_rig = class_rank(P.active, P.points, disjoint_rigids)

    if not (
        int(cubes[ray]) == 9
        and int(c2[ray]) == -6
        and r == 1
        and (npos, nneg) == (1, 0)
        and (npos + nneg == r)
        and d_rig == P.h11 - 1
    ):
        raise ValueError(f"Surface invariant mismatch on {polytope_id} ray {ray}")

    contr = certify_point_contraction(ring, P, cones, walls, ray, idxk)
    if contr.get("status") != "CERTIFIED":
        raise ValueError(f"Point contraction failed on {polytope_id} ray {ray}: {contr}")

    oris = enumerate_trilayer_orientifolds(P, ring, ray, "P2", meet_S, cubes, c2)
    o = next(x for x in oris if tuple(x["parity_t"]) == parity_t)
    if not (
        o["smooth_o3_o7"]
        and o["h21_plus"] == 0
        and o["eq465_match"]
        and o["s_is_o7"]
        and len(o["o7_meeting_S"]) == 0
        and o["o3_on_S"] == 0
    ):
        raise ValueError(f"Orientifold is not certified Case I on {polytope_id} ray {ray}")

    local_action = verify_c3_z3_monomial_action(P, ray, star_verts, parity_t)
    if local_action["c3_z3_orientifold_case"] != "CASE_I_ISOLATED_COMPACT_O7":
        raise ValueError("Expected CASE_I_ISOLATED_COMPACT_O7")

    fan_key = json.dumps(sorted(sorted(c) for c in cones), separators=(",", ":"))
    fan_sha = hashlib.sha256(fan_key.encode()).hexdigest()

    b2_id = canonical_b2_vertex_hash_id(P.h11, P.h21, P.normals)
    L_all = Fraction(o["L_budget"])
    chi_S = int(cubes[ray] + c2[ray])
    assert chi_S == 3
    sum_chi_o7_all = int(o["sum_chi_O7"])
    sum_chi_o7_bulk = sum_chi_o7_all - chi_S
    n_o3 = int(o["N_O3"])
    assert n_o3 + sum_chi_o7_all == 4 * L_all

    L_bulk = Fraction(n_o3 + sum_chi_o7_bulk, 4)
    assert L_bulk == L_all - Fraction(3, 4)
    # Case I SO(N-4) x SU(N): Q_D3^{quot} = (2N - 3)/4 = N/2 - 3/4 (1612.00853v1 Eq. 6.4, 1706.06128v3 Sec. 2.1/3.3)
    # Net quotient flux budget: L_bulk - (2N - 3)/4 = L_all - N/2.
    L_net_su7_so3 = L_bulk - Fraction(11, 4)
    L_net_su8_so4 = L_bulk - Fraction(13, 4)
    L_net_usp8_su4 = L_bulk - Fraction(11, 4)  # S-dual of SU(7)xSO(3): N_tilde=4, N_tilde/2 + 3/4 = 11/4
    assert L_net_su7_so3 == L_all - Fraction(7, 2)
    assert L_net_su8_so4 == L_all - Fraction(4, 1)
    assert L_net_usp8_su4 == L_net_su7_so3

    bulk_o7_components = []
    odd_chi_bulk_rigid = 0
    odd_chi_bulk_nonrigid = 0
    for k in o["o7_rays"]:
        if k == ray:
            continue
        ch = int(cubes[k] + c2[k])
        is_rig = k in P.pure_rigid
        if ch % 2 == 1:
            if is_rig:
                odd_chi_bulk_rigid += 1
            else:
                odd_chi_bulk_nonrigid += 1
        bulk_o7_components.append(
            {
                "ray": k,
                "S3": int(cubes[k]),
                "c2_dot_D": int(c2[k]),
                "chi": ch,
                "is_odd_chi_non_spin_candidate": (ch % 2 == 1),
                "is_pure_rigid": is_rig,
                "h_star": list(P.braun(k)),
            }
        )

    rec_ori = {
        "parity_t": list(parity_t),
        "s_is_o7": True,
        "o7_meeting_S": [],
        "o3_on_S": 0,
        "o_plane_disjoint_S": False,
        "o7_hits_S": True,
        "c3_z3_orientifold_case": local_action["c3_z3_orientifold_case"],
        "c3_z3_local_action": local_action["c3_z3_local_action"],
        "o5_curves_count": 0,
        "o7_intersections_count": 0,
        "N_O3": n_o3,
        "sum_chi_O7": sum_chi_o7_all,
        "sum_chi_O7_bulk_excluding_S": sum_chi_o7_bulk,
        "h21_plus": 0,
        "h21_minus": P.h21,
        "eq465_match": True,
        "L_budget": str(L_all),
        "L_bulk_excluding_S": str(L_bulk),
    }

    mark_id = f"{polytope_id}_CASE1_R{ray}_{fan_sha[:8]}"
    entry: dict[str, object] = {
        "id": mark_id,
        "polytope_id": mark_id,
        "parent_polytope_id": polytope_id,
        "source_lane": source_lane,
        "b2_vertex_hash_id": b2_id,
        "h11": P.h11,
        "h21": P.h21,
        "h11_minus": 0,
        "h21_plus": 0,
        "h21_minus": P.h21,
        "mirror_lattice_index": mirror_lattice_index,
        "mirror_torsion_free": (mirror_lattice_index == 1),
        "S_type": "dP0",
        "r_S": 1,
        "target_ray": ray,
        "star_verts": list(star_verts),
        "primal_fan_sha256": fan_sha,
        "fan_cones": len(cones),
        "fan_seed": seed,
        "S3": 9,
        "c2S": -6,
        "chi_S": chi_S,
        "contraction_status": "CERTIFIED",
        "orientifold_type": "sign_flip",
        "parity_t": list(parity_t),
        "recommended_orientifold": rec_ori,
        "s_is_o7": True,
        "o7_hits_S": True,
        "o7_meeting_S": [],
        "o3_on_S": 0,
        "o_plane_disjoint_S": False,
        "orientifold_flux_lattice_status": "CERTIFIED_H3_MINUS",
        "moritz_eq465_pass": True,
        "local_c3_z3_proof": local_action,
        "L_convention": "quotient_mobile_D3_units_L_eq_(N_O3+sum_chi_O7)/4",
        "L_budget": str(L_all),
        "L_budget_float": float(L_all),
        "o3_count": n_o3,
        "sum_chi_o7": sum_chi_o7_all,
        "case1_tadpole_accounting": {
            "primary_references": [
                "arXiv:1210.7799v2 App. A.2.2 Eqs. (A.22)-(A.28)",
                "arXiv:1304.2771 p. 4",
                "arXiv:1612.00853v1 Sec. 6.1 Eq. (6.4)",
                "arXiv:1706.06128v3 Sec. 2.1, 3.1-3.3 Eqs. (2.2), (3.10), (3.37)-(3.40)",
            ],
            "local_d7_cancellation": "2N(+1) + (N-4)(-2) = +8[S] cancels -8[S] of compact O7_S^- identically (zero flavor D7s)",
            "L_all_SO8_quotient": str(L_all),
            "chi_S_removed_quotient": "3/4",
            "sum_chi_O7_bulk_excluding_S": sum_chi_o7_bulk,
            "L_bulk_excluding_S_quotient": str(L_bulk),
            "Q_local_SU7_SO3_quotient": "11/4",
            "L_net_SU7_SO3_quotient": str(L_net_su7_so3),
            "L_net_USp8_SU4_Sdual_quotient": str(L_net_usp8_su4),
            "Q_local_SU8_SO4_quotient": "13/4",
            "L_net_SU8_SO4_quotient": str(L_net_su8_so4),
            "half_integer_shift_note": (
                "N=7 SU(7)xSO(3) yields half-integral L_net = L_all - 7/2 before bulk-O7 Freed-Witten flux "
                "(matching 1706.06128v3 Eq. 3.18 where half-integral F_D7 on a non-Spin bulk O7 restores "
                "integral tadpole); even-N SU(8)xSO(4) yields exact integer L_net = L_all - 4 directly."
            ),
            "bulk_o7_count_excluding_S": len(bulk_o7_components),
            "bulk_o7_odd_chi_rigid_count": odd_chi_bulk_rigid,
            "bulk_o7_odd_chi_nonrigid_count": odd_chi_bulk_nonrigid,
            "bulk_o7_components": bulk_o7_components,
        },
        "neutral_condenser_rank": d_rig,
        "e3_condenser_count": int(o["e3_condenser_count"]),
        "so8_condenser_count": int(o["so8_condenser_count"]),
        "h3_minus_basis_provenance": (
            f"Exact Case I compact-O7 P^2 mark ray={ray} star={star_verts} t={list(parity_t)}: "
            f"s_is_o7=True, o7_S=[], o3_S=0, C^3/Z_3 local action=(-1,-1,-1) (10/10 monomials), "
            f"O5=0, O7-O7=0, N_O3={n_o3} + sum_chi_O7={sum_chi_o7_all} = 4*{L_all}, "
            f"h21_plus=0, Eq.465 PASS (1==1), mirror_lattice_index={mirror_lattice_index}."
        ),
        "open_downstream_items": [
            "bulk_O7_Freed_Witten_flux_and_T_brane_quantization",
            "SU7_SO3_or_SU8_SO4_to_SM_higgsing_and_RPV_audit",
            "kahler_moduli_stabilization_and_dS_uplift",
            "exact_HKTY_GV_and_pfv_stabilization_for_unscanned_74_4_polytopes",
        ],
        "short_range_gravity_intake": {"model": "unmatched"},
        "link4_readiness_slots": {
            "axiverse_fa_and_superradiance": "OPEN",
            "cosmo_sum_mnu": "OPEN",
            "proton_decay": "OPEN",
            "short_range_gravity": "OPEN_no_stabilized_KK_scale",
            "thermal_axiverse_delta_neff": "OPEN",
        },
        "dual_vertices_M": [list(m) for m in P.normals],
    }
    if sl4z_info is not None:
        entry["sl4z_b2_champion_bridge"] = sl4z_info
    return entry


def main() -> None:
    b1b_h = json.loads(B1B_HANDOFF_PATH.read_text())
    b1_h = json.loads(B1_HANDOFF_PATH.read_text())
    sl4z = json.loads(SL4Z_BRIDGE_PATH.read_text())

    by_id: dict[str, dict[str, object]] = {}
    for c in b1b_h["candidates"]:
        by_id[c["polytope_id"]] = c
    for c in b1_h["candidates"]:
        by_id[c["polytope_id"]] = c

    # Compute exact SL(4,Z) parity pullback on KS_74_4_04 -> ks_h74_4_83725afcb6a8
    # U maps dual M-vertices as row vectors: m_04 = m_b2 @ U, so m_04 . t_04 = m_b2 . (U @ t_04^T).
    U = sl4z["sl4z_matrix_U"]
    t_04 = [1, 1, 1, 1]
    t_b2_pullback = [sum(U[i][j] * t_04[j] for j in range(4)) % 2 for i in range(4)]
    assert t_b2_pullback == [1, 1, 1, 0], f"Unexpected parity pullback: {t_b2_pullback}"

    sl4z_info_04 = {
        "b2_champion_id": "ks_h74_4_83725afcb6a8",
        "sl4z_matrix_U": U,
        "det_U": 1,
        "dual_M_row_vector_map": "m_KS_74_4_04 = m_ks_h74_4_83725afcb6a8 @ U",
        "parity_pullback_map": "t_ks_h74_4_83725afcb6a8 = (U @ t_KS_74_4_04^T) mod 2",
        "parity_t_in_KS_74_4_04": t_04,
        "parity_t_in_ks_h74_4_83725afcb6a8": t_b2_pullback,
        "b2_pfv_counts_reference": {
            "total_certified_pfvs_Q_le_40": 68,
            "min_Q_pfv": 7,
            "all_even_pfvs_count": 5,
            "min_Q_all_even_pfv": 14,
            "net_margin_SU7_SO3_vs_Q7": "59/2",
            "net_margin_SU7_SO3_vs_all_even_Q14": "45/2",
            "net_margin_SU8_SO4_vs_Q7": "29",
            "net_margin_SU8_SO4_vs_all_even_Q14": "22",
            "note": "Exact period-basis transfer from ks_h74_4_83725afcb6a8 to KS_74_4_04 via U and bulk-O7 FW flux quantization remain to be replayed in B2/B6.",
        },
    }

    specs = [
        ("KS_74_4_04", "B1b", 1, 11, [2, 5, 32], (1, 1, 1, 1), sl4z_info_04),
        ("KS_74_4_04", "B1b", 1, 13, [2, 7, 36], (1, 1, 1, 1), sl4z_info_04),
        ("KS_74_4_05", "B1b", 1, 20, [4, 26, 27], (1, 1, 1, 1), None),
        ("KS_74_4_05", "B1b", 1, 18, [4, 23, 24], (1, 1, 1, 1), None),
        ("KS_74_4_28", "B1b", 1, 69, [64, 70, 73], (1, 1, 1, 1), None),
        ("KS_74_4_29", "B1b", 1, 52, [28, 34, 77], (1, 1, 1, 1), None),
        ("KS_74_4_29", "B1b", 1, 52, [28, 57, 67], (1, 1, 1, 1), None),
        ("KS_75_3_08", "B1", 2, 11, [2, 6, 25], (1, 1, 1, 1), None),
        ("KS_75_3_08", "B1", 2, 13, [4, 8, 27], (1, 1, 1, 1), None),
        ("KS_59_3_02", "B1", 2, 7, [2, 9, 10], (1, 1, 1, 1), None),
        ("KS_59_3_02", "B1", 2, 27, [2, 39, 40], (1, 1, 1, 1), None),
    ]

    poly_cache: dict[str, ReflexivePolytope] = {}
    certified_marks = []
    for pid, lane, idx_m, ray, star, t_vec, sl_info in specs:
        if pid not in poly_cache:
            verts = [tuple(int(x) for x in v) for v in by_id[pid]["primal_vertices"]]
            poly_cache[pid] = ReflexivePolytope.from_vertices(verts)
        mark = certify_single_case1_mark(
            poly_cache[pid], pid, lane, idx_m, ray, star, t_vec, sl_info
        )
        certified_marks.append(mark)

    # Verify exact-zero Case I pre-candidates on B1B_SEED_58_4 (ks_h58_4_d1056aa39c59)
    P58 = ReflexivePolytope.from_vertices(
        [tuple(int(x) for x in v) for v in by_id["B1B_SEED_58_4"]["primal_vertices"]]
    )
    eq_ts_58 = _find_eq465_parity_vectors(P58)
    scr58 = screen_2face_p2_and_dp1(P58)
    pbits58 = {i: parity_bits(P58.points[i]) for i in P58.active}
    zd58 = [h for h in scr58["p2_hits"] if h["zero_deficit"]]
    c1_pre_58 = [
        h for h in zd58
        if pbits58[h["ray"]] in eq_ts_58 and all(pbits58[v] != pbits58[h["ray"]] for v in h["star_verts"])
    ]
    assert len(c1_pre_58) == 0

    # Also verify exact Case II comparison controls on prior exported marks
    case2_controls = []
    for pid, ray, star, t_vec, label in (
        ("KS_74_4_04", 7, [2, 8, 13], (1, 1, 1, 1), "B1b SL4Z ray 7"),
        ("KS_75_3_08", 8, [1, 9, 14], (1, 1, 1, 0), "B1 v2 exported ray 8"),
        ("KS_59_3_02", 5, [2, 3, 10], (1, 1, 1, 0), "B1 v2 exported ray 5"),
    ):
        P = poly_cache[pid]
        loc = verify_c3_z3_monomial_action(P, ray, star, t_vec)
        assert loc["c3_z3_orientifold_case"] == "CASE_II_NONCOMPACT_BULK_O7_MEETING_S"
        case2_controls.append(
            {
                "polytope_id": pid,
                "label": label,
                "target_ray": ray,
                "star_verts": star,
                "parity_t": list(t_vec),
                "s_is_o7": False,
                "local_c3_z3_proof": loc,
            }
        )

    payload = {
        "schema_version": "wave25-b1b-case1-p2-marks-v1",
        "decision_id": "D10",
        "purpose": (
            "Certify Case I (s_is_o7=True, compact O7 wrapping shrinking P^2 -> isolated "
            "C^3/Z_3 orientifold (z1,z2,z3)->(-z1,-z2,-z3)) marks across all certified B1b "
            "torsion-free (det=1) and B1 index-2 (det=2) Moritz trilayers, resolving the "
            "Case II obstruction flagged in @pyrite #1136 while leaving all prior frozen "
            "gates and handoffs byte-identical."
        ),
        "census_summary": {
            "total_b1b_torsion_free_trilayers_audited": 9,
            "b1b_eq465_certified_trilayers": 5,
            "b1b_eq465_zero_trilayers": [
                "ks_h80_4_aaa46846370c",
                "ks_h80_4_a564218923d4",
                "ks_h78_4_ada6c16ecd28",
                "ks_h72_4_9c33d1f6e734",
            ],
            "b1b_case1_p2_polytopes_certified": 4,
            "b1b_case1_p2_polytope_ids": [
                "KS_74_4_04",
                "KS_74_4_05",
                "KS_74_4_28",
                "KS_74_4_29",
            ],
            "b1b_case1_exact_zero_polytopes": [
                {
                    "polytope_id": "B1B_SEED_58_4",
                    "b2_vertex_hash_id": "ks_h58_4_d1056aa39c59",
                    "h11": 58,
                    "h21": 4,
                    "eq465_parities": [list(t) for t in eq_ts_58],
                    "total_zero_deficit_p2_stars": len(zd58),
                    "case1_pre_candidates": len(c1_pre_58),
                }
            ],
            "b1_index2_case1_p2_polytopes_certified": 2,
            "b1_index2_case1_p2_polytope_ids": ["KS_75_3_08", "KS_59_3_02"],
            "total_certified_case1_polytopes": 6,
            "total_certified_case1_marks_exported": len(certified_marks),
        },
        "case2_comparison_controls": case2_controls,
        "case1_marks": certified_marks,
    }

    OUT_PATH.write_text(json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n")
    digest = hashlib.sha256(OUT_PATH.read_bytes()).hexdigest()
    print(f"Wrote {OUT_PATH} ({len(certified_marks)} Case I marks across 6 polytopes), sha256={digest}")


if __name__ == "__main__":
    main()
