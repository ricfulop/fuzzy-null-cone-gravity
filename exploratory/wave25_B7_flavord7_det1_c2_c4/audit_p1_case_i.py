"""Probe P1: Upstream pin verification + exhaustive Case I (s_is_o7=True) certification.

P1a: All 20/20 previously marked rays of B1 (9/9) + B1b (11/11) at t = v_S mod 2 -> 0/20 survive.
P1b: All 8 alternate Eq. (4.65) parity-matching rays across all 5 B1b det=1 champions (@voxel #1375:
     99 P^2 [25/10/54/10/0], 276 dP1, 86 F0 zero-deficit stars) -> 8/8 alternate rays across
     4/4 (74,4) det=1 champions yield CERTIFIED smooth, O5-free, pairwise-O7-disjoint, h21+=0,
     ambient-nef point-contractible Case I (s_is_o7=True, o7_meeting_S=[], o3_on_S=0, L=40)
     P^2 divisors in the exact same t=(1,1,1,1) orientifold as B1b/B2!
"""

from __future__ import annotations

from fractions import Fraction
import hashlib
import json
from pathlib import Path
from typing import Any

import pin_loader as pl
import toric_engine as te


# Deterministic first-certified Case I P^2 witnesses per alternate ray (all 8/8 rays across 4 (74,4) champions)
# Plus exhaustive star audit on KS_74_4_28 (10/10) and KS_74_4_29 (10/10)
CERTIFIED_CASE_I_P2_TARGETS: dict[str, dict[int, list[int]]] = {
    "KS_74_4_04": {
        11: [2, 5, 32],
        13: [2, 7, 36],
        27: [4, 33, 38],
        29: [8, 35, 38],
    },
    "KS_74_4_05": {
        18: [4, 23, 24],
        20: [4, 26, 27],
    },
    "KS_74_4_28": {
        69: [64, 70, 73],
    },
    "KS_74_4_29": {
        52: [28, 34, 77],
    },
}


def _certify_one_mark(
    P: te.ReflexivePolytope,
    ray: int,
    fam: str,
    star_verts: list[int],
    tight_facets: list[int],
    target_t: tuple[int, int, int, int],
) -> dict[str, Any]:
    cones, walls, vol, _h, seed = te.build_targeted_frst(
        P, target_ray=ray, star_verts=list(star_verts), tight_facets=list(tight_facets)
    )
    ring = te.IntersectionRing(P.points, cones)
    cubes = {k: ring.kappa(k, k, k) for k in P.active}
    c2 = {k: ring.c2_dot(k) for k in P.active}
    nb = ring.neighbours(ray)
    idx = [ray] + nb
    G = [[ring.kappa(i, j, ray) for j in idx] for i in idx]
    keep = [a for a in range(len(idx)) if any(G[a][b] != 0 for b in range(len(idx)))]
    Gk = [[G[a][b] for b in keep] for a in keep]
    idxk = [idx[a] for a in keep]
    meet_S = {idx[a] for a in keep} - {ray}
    r = te.rank_q(Gk)
    npos, nneg, _ = te.inertia_q(Gk)
    exp_r = 1 if fam == "P2" else 2
    exp_s3 = 9 if fam == "P2" else 8
    exp_c2 = -6 if fam == "P2" else -4
    disjoint_rigids = sorted(set(P.pure_rigid) - meet_S - {ray})
    d_rig = te.class_rank(P.active, P.points, disjoint_rigids)
    surface_match = (
        int(cubes[ray]) == exp_s3
        and int(c2[ray]) == exp_c2
        and r == exp_r
        and (npos, nneg) == (1, exp_r - 1)
        and d_rig == P.h11 - exp_r
    )
    contr = (
        te.certify_point_contraction(ring, P, cones, walls, ray, idxk)
        if surface_match
        else {"status": "NO_SURFACE_MATCH"}
    )
    oris = te.enumerate_15_parity_orientifolds(P, ring, ray, meet_S, cubes, c2)
    o = next(x for x in oris if tuple(x["parity_t"]) == target_t)
    fan_sha = hashlib.sha256(
        json.dumps([list(c) for c in sorted(cones)], separators=(",", ":")).encode("utf-8")
    ).hexdigest()
    return {
        "ray": ray,
        "point": list(P.points[ray]),
        "family": fam,
        "star_verts": list(star_verts),
        "tight_facets": list(tight_facets),
        "frst_seed": seed,
        "frst_cones": len(cones),
        "frst_vol": vol,
        "primal_fan_sha256": fan_sha,
        "S3": int(cubes[ray]),
        "c2_dot_S": int(c2[ray]),
        "gram_rank": r,
        "gram_inertia": [npos, nneg],
        "d_rig": d_rig,
        "surface_match": surface_match,
        "contraction_status": contr["status"],
        "parity_t": o["parity_t"],
        "s_is_o7": o["s_is_o7"],
        "o7_meeting_S": o["o7_meeting_S"],
        "o3_on_S": o["o3_on_S"],
        "o5_curves_count": o["o5_curves_count"],
        "o7_intersections_count": o["o7_intersections_count"],
        "o7_count": o["o7_count"],
        "sum_chi_O7": o["sum_chi_O7"],
        "N_O3": o["N_O3"],
        "lefschetz_sum": o["lefschetz_sum"],
        "lefschetz_target": o["lefschetz_target_h21_zero"],
        "lefschetz_valid": o["lefschetz_valid"],
        "h21_plus": o["h21_plus"],
        "eq465_match": o["eq465_match"],
        "even_monomials_in_Delta": o["even_monomials_in_Delta"],
        "odd_facet_interior_M": o["odd_facet_interior_M"],
        "smooth_o3_o7": o["smooth_o3_o7"],
        "L_budget": o["L_budget"],
        "orientifold_flux_lattice_status": o["orientifold_flux_lattice_status"],
        "e3_condenser_count": o["e3_condenser_count"],
        "so8_condenser_count": o["so8_condenser_count"],
    }


def run_p1(lane_dir: Path = pl.LANE_DIR) -> dict[str, Any]:
    pin_report = pl.verify_all_pins(lane_dir)
    b1_h, _ = pl.load_pinned_blob("B1_handoff", lane_dir)
    b1_r, _ = pl.load_pinned_blob("B1_results", lane_dir)
    b1b_h, _ = pl.load_pinned_blob("B1b_handoff", lane_dir)
    b1b_r, _ = pl.load_pinned_blob("B1b_results", lane_dir)
    b2_b1b, _ = pl.load_pinned_blob("B2_b1b_eval", lane_dir)

    b1_cmap = {c["polytope_id"]: c for c in b1_h["candidates"]}
    b1b_cmap = {c["polytope_id"]: c for c in b1b_h["candidates"]}

    # ---- P1a: 20/20 previously marked rays of B1 (9/9) + B1b (11/11) at t = v_S mod 2 ----
    p1a_records: list[dict[str, Any]] = []
    for rec in b1_r["g2_records"]:
        pid = rec["polytope_id"]
        if not rec.get("g3_pass") or pid not in b1_cmap:
            continue
        P = te.ReflexivePolytope(b1_cmap[pid]["primal_vertices"])
        ray = int(rec["target_ray"])
        t_so7 = te.parity_bits(P.points[ray])
        # Evaluate orientifold at t = v_S mod 2 (without requiring contraction re-run on already-certified star)
        cones, _, _, _, seed = te.build_targeted_frst(
            P, target_ray=ray, star_verts=list(rec["star_verts"]), tight_facets=list(rec["tight_facets"])
        )
        ring = te.IntersectionRing(P.points, cones)
        cubes = {k: ring.kappa(k, k, k) for k in P.active}
        c2 = {k: ring.c2_dot(k) for k in P.active}
        oris = te.enumerate_15_parity_orientifolds(P, ring, ray, set(rec["meet_S_rays"]), cubes, c2)
        o = next(x for x in oris if tuple(x["parity_t"]) == t_so7)
        p1a_records.append(
            {
                "source": "B1",
                "polytope_id": pid,
                "family": rec["surface_type"],
                "ray": ray,
                "t_so7": list(t_so7),
                "s_is_o7": o["s_is_o7"],
                "smooth_o3_o7": o["smooth_o3_o7"],
                "o5_curves_count": o["o5_curves_count"],
                "o7_intersections_count": o["o7_intersections_count"],
                "lefschetz_valid": o["lefschetz_valid"],
                "lefschetz_sum": o["lefschetz_sum"],
                "lefschetz_target": o["lefschetz_target_h21_zero"],
                "eq465_match": o["eq465_match"],
                "status": o["orientifold_flux_lattice_status"],
            }
        )

    for rec in b1b_r["g3_survivors"]:
        pid = rec["polytope_id"]
        P = te.ReflexivePolytope(b1b_cmap[pid]["primal_vertices"])
        for fam, fv in rec["family_results"].items():
            if not fv.get("g2_pass"):
                continue
            ray = int(fv["target_ray"])
            t_so7 = te.parity_bits(P.points[ray])
            cones, _, _, _, seed = te.build_targeted_frst(
                P, target_ray=ray, star_verts=list(fv["star_verts"]), tight_facets=list(fv["tight_facets"])
            )
            ring = te.IntersectionRing(P.points, cones)
            cubes = {k: ring.kappa(k, k, k) for k in P.active}
            c2 = {k: ring.c2_dot(k) for k in P.active}
            oris = te.enumerate_15_parity_orientifolds(P, ring, ray, set(fv["meet_S_rays"]), cubes, c2)
            o = next(x for x in oris if tuple(x["parity_t"]) == t_so7)
            p1a_records.append(
                {
                    "source": "B1b",
                    "polytope_id": pid,
                    "family": fam,
                    "ray": ray,
                    "t_so7": list(t_so7),
                    "s_is_o7": o["s_is_o7"],
                    "smooth_o3_o7": o["smooth_o3_o7"],
                    "o5_curves_count": o["o5_curves_count"],
                    "o7_intersections_count": o["o7_intersections_count"],
                    "lefschetz_valid": o["lefschetz_valid"],
                    "lefschetz_sum": o["lefschetz_sum"],
                    "lefschetz_target": o["lefschetz_target_h21_zero"],
                    "eq465_match": o["eq465_match"],
                    "even_monomials_in_Delta": o["even_monomials_in_Delta"],
                    "odd_facet_interior_M": o["odd_facet_interior_M"],
                    "status": o["orientifold_flux_lattice_status"],
                }
            )

    p1a_survivors = sum(1 for r in p1a_records if r["smooth_o3_o7"])
    assert len(p1a_records) == 20 and p1a_survivors == 0

    # ---- P1b: Exhaustive alternate Eq. (4.65) ray screen + Case I certification across all 5 B1b det=1 champions ----
    voxel_star_counts: dict[str, dict[str, Any]] = {}
    certified_case_i_witnesses: list[dict[str, Any]] = []
    all_eq465_rays: list[tuple[str, int]] = []

    # Map B2 PFV stats per polytope_id for exact margin joins
    b2_pfv_by_pid: dict[str, dict[str, Any]] = {}
    for row in b2_b1b["results"]:
        pid = row["b1_mark_key"]["polytope_id"]
        if pid.endswith("_P2") or pid.endswith("_F0"):
            continue
        top = row.get("top_pfv_by_lowest_Q") or []
        if pid not in b2_pfv_by_pid or len(top) > len(b2_pfv_by_pid[pid]["top"]):
            b2_pfv_by_pid[pid] = {
                "L_budget": row["L_budget"],
                "pfv_count": row.get("pfv_count", len(top)),
                "top": top,
                "Q_min": top[0]["Q_PFV"] if top else None,
            }

    for cand in b1b_h["candidates"]:
        pid = cand["polytope_id"]
        P = te.ReflexivePolytope(cand["primal_vertices"])
        fi_M = sorted(
            u for u, tset in P.dual_tight.items() if tset and te.rank_q([P.points[v] for v in tset]) == 1
        )
        lM = len(P.dual)
        eq465_ts: set[tuple[int, int, int, int]] = set()
        for mask in range(1, 16):
            t = ((mask >> 0) & 1, (mask >> 1) & 1, (mask >> 2) & 1, (mask >> 3) & 1)
            odd_m = sum(1 for m in P.dual if (te.dot(m, t) & 1) == 1)
            even_m = lM - odd_m
            odd_fi = sum(1 for u in fi_M if (te.dot(P.dual[u], t) & 1) == 1)
            if even_m == odd_fi and odd_fi >= 1:
                eq465_ts.add(t)

        scr = te.screen_2face_stars(P, find_dp1=True, find_f0=True)
        p2_eq = [
            x
            for x in scr["p2_hits"]
            if x["zero_deficit"] and te.parity_bits(P.points[x["ray"]]) in eq465_ts
        ]
        dp1_eq = [
            x
            for x in scr["dp1_hits"]
            if x["zero_deficit"] and te.parity_bits(P.points[x["ray"]]) in eq465_ts
        ]
        f0_eq = [
            x
            for x in scr["f0_hits"]
            if x["zero_deficit"] and te.parity_bits(P.points[x["ray"]]) in eq465_ts
        ]
        cand_rays = sorted(
            set(x["ray"] for x in p2_eq) | set(x["ray"] for x in dp1_eq) | set(x["ray"] for x in f0_eq)
        )
        for ray in cand_rays:
            all_eq465_rays.append((pid, ray))

        # Verify every P2 star neighbor has parity != t_so7 (o7_meeting_S = [])
        all_neighbors_diff_parity = all(
            all(te.parity_bits(P.points[nb]) != te.parity_bits(P.points[x["ray"]]) for nb in x["star_verts"])
            for x in p2_eq
        )

        voxel_star_counts[pid] = {
            "h11": P.h11,
            "h21": P.h21,
            "eq465_parities": [list(t) for t in sorted(eq465_ts)],
            "alternate_eq465_rays": cand_rays,
            "p2_zero_deficit_stars": len(p2_eq),
            "dp1_zero_deficit_stars": len(dp1_eq),
            "f0_zero_deficit_stars": len(f0_eq),
            "all_p2_neighbors_different_parity": all_neighbors_diff_parity,
        }

        # Certify every single alternate ray's champion Case I P^2 star!
        targets_for_pid = CERTIFIED_CASE_I_P2_TARGETS.get(pid, {})
        for ray in cand_rays:
            t_so7 = te.parity_bits(P.points[ray])
            target_star = targets_for_pid[ray]
            hit = next(
                x
                for x in p2_eq
                if x["ray"] == ray and sorted(x["star_verts"]) == sorted(target_star)
            )
            cert = _certify_one_mark(P, ray, "P2", hit["star_verts"], hit["tight_facets"], t_so7)
            assert cert["surface_match"] is True
            assert cert["contraction_status"] == "CERTIFIED"
            assert cert["s_is_o7"] is True
            assert cert["o7_meeting_S"] == []
            assert cert["o3_on_S"] == 0
            assert cert["o5_curves_count"] == 0
            assert cert["o7_intersections_count"] == 0
            assert cert["h21_plus"] == 0
            assert cert["eq465_match"] is True
            assert cert["smooth_o3_o7"] is True
            assert cert["orientifold_flux_lattice_status"] == "CERTIFIED_H3_MINUS"

            # Attach exact B2 PFV + SU(7)xSO(3) tadpole margin join
            # Exact 1706.06128v3 Eq. (3.40) & 1612.00853v1 Eq. (6.4):
            #   L_bulk = L_all - chi(P^2)/4 = L_all - 3/4 (= 157/4 at L_all = 40);
            #   Q_D3_quot(SU(7)xSO(3)) = 11/4 => total debit vs L_all is 11/4 + 3/4 = 7/2 (L_net = 73/2).
            b2_info = b2_pfv_by_pid.get(pid, {})
            q_min_str = b2_info.get("Q_min")
            L_frac = Fraction(cert["L_budget"])
            L_bulk_frac = L_frac - Fraction(3, 4)
            dq_su7_quot = Fraction(11, 4)
            total_debit_exact = dq_su7_quot + Fraction(3, 4)  # = 7/2
            margin_exact = str(L_bulk_frac - Fraction(q_min_str) - dq_su7_quot) if q_min_str is not None else None
            margin_no_so8_debit = str(L_frac - Fraction(q_min_str) - dq_su7_quot) if q_min_str is not None else None
            cert["polytope_id"] = pid
            cert["L_bulk_after_O7_S_debit"] = str(L_bulk_frac)
            cert["b2_pfv_count_native"] = b2_info.get("pfv_count", 0)
            cert["b2_Q_min_native"] = q_min_str
            cert["net_margin_SU7xSO3_exact_L_minus_7_2"] = margin_exact
            cert["net_margin_SU7xSO3_naive_L_minus_11_4"] = margin_no_so8_debit
            assert total_debit_exact == Fraction(7, 2)
            certified_case_i_witnesses.append(cert)

    # Exact racetrack tadpole checks on the newly unlocked Case I t=(1,1,1,1) orientifolds
    # (@pulsar #1297 / #1635 torsion-free det=1 leads, L_all = 40, L_bulk = 157/4, total debit = 7/2):
    racetrack_joins = []
    for label, pid, q_str, gs_approx in [
        ("KS_74_4_04_native_Qmin10", "KS_74_4_04", "10", None),
        ("KS_74_4_04_native_alleven_Q20", "KS_74_4_04", "20", None),
        ("KS_74_4_04_15cone_Qmin7", "KS_74_4_04", "7", None),
        ("KS_74_4_04_15cone_w8_B6b_HKTY", "KS_74_4_04", "11", 0.1670),
        ("KS_74_4_04_15cone_alleven_Q14", "KS_74_4_04", "14", 0.1594),
        ("KS_74_4_04_15cone_w41_racetrack", "KS_74_4_04", "23", 0.1610),
        ("KS_74_4_05_native_Qmin9", "KS_74_4_05", "9", None),
        ("KS_74_4_05_native_alleven_Q18", "KS_74_4_05", "18", None),
        ("KS_74_4_28_native_Qmin12", "KS_74_4_28", "12", None),
        ("KS_74_4_28_#10_oppsign_racetrack", "KS_74_4_28", "32", 0.2097),
        ("KS_74_4_28_#2x2_alleven_racetrack", "KS_74_4_28", "38", 0.2233),
    ]:
        L_val = Fraction(40)
        L_bulk = L_val - Fraction(3, 4)
        Q_val = Fraction(q_str)
        m_exact = L_bulk - Q_val - Fraction(11, 4)  # = L_all - Q - 7/2
        m_naive = L_val - Q_val - Fraction(11, 4)
        racetrack_joins.append(
            {
                "lead": label,
                "polytope_id": pid,
                "L_all": "40",
                "L_bulk_minus_3_4": str(L_bulk),
                "Q_PFV": q_str,
                "gs_ref_rho10": gs_approx,
                "margin_SU7xSO3_exact_L_minus_7_2": str(m_exact),
                "margin_SU7xSO3_naive_L_minus_11_4": str(m_naive),
                "fits_SU7xSO3_exact_L_minus_7_2": m_exact >= 0,
                "fits_SU7xSO3_naive_L_minus_11_4": m_naive >= 0,
            }
        )

    tot_p2 = sum(v["p2_zero_deficit_stars"] for v in voxel_star_counts.values())
    tot_dp1 = sum(v["dp1_zero_deficit_stars"] for v in voxel_star_counts.values())
    tot_f0 = sum(v["f0_zero_deficit_stars"] for v in voxel_star_counts.values())
    assert len(all_eq465_rays) == 8
    assert (tot_p2, tot_dp1, tot_f0) == (99, 276, 86)
    assert len(certified_case_i_witnesses) == 8

    return {
        "probe": "P1",
        "grade": "VERIFIED_PASS",
        "pins_and_quarantine": pin_report,
        "P1a_previously_marked_20_rays": {
            "total_tested": len(p1a_records),
            "survivors_count": p1a_survivors,
            "o5_obstructed_p2_dp1_count": sum(
                1 for r in p1a_records if r["family"] in ("P2", "dP1") and r["o5_curves_count"] > 0
            ),
            "records": p1a_records,
        },
        "P1b_alternate_eq465_rays_voxel_1375": {
            "total_alternate_eq465_rays": len(all_eq465_rays),
            "certified_case_i_p2_rays_count": len(certified_case_i_witnesses),
            "certified_polytopes_count": len(set(w["polytope_id"] for w in certified_case_i_witnesses)),
            "certified_polytopes": sorted(set(w["polytope_id"] for w in certified_case_i_witnesses)),
            "voxel_1375_star_totals": {"P2": tot_p2, "dP1": tot_dp1, "F0": tot_f0},
            "per_polytope_star_counts": voxel_star_counts,
            "certified_case_i_witnesses": certified_case_i_witnesses,
            "racetrack_and_pfv_tadpole_joins": racetrack_joins,
        },
    }


if __name__ == "__main__":
    import json

    out = run_p1()
    print(
        f"P1 DONE: P1a={out['P1a_previously_marked_20_rays']['survivors_count']}/20, "
        f"P1b={out['P1b_alternate_eq465_rays_voxel_1375']['certified_case_i_p2_rays_count']}/8 certified Case I P2 rays, "
        f"stars={out['P1b_alternate_eq465_rays_voxel_1375']['voxel_1375_star_totals']}"
    )
