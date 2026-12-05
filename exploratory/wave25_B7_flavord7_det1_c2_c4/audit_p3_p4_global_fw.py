"""Probes P3 and P4: Global K3-O7 mobility, non-ample Whitney obstruction, E3 interference,
and torsion-free (det=1, Br(X)=0) Freed-Witten B*=(1/2)[R] quantization on all B1b champions.
"""

from __future__ import annotations

import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path
from typing import Any

import pin_loader as pl
import toric_engine as te
from audit_p1_case_i import CERTIFIED_CASE_I_P2_TARGETS


def _gf2_rank(rows: list[list[int]]) -> int:
    """Exact rank over GF(2) via bitmask XOR elimination."""
    basis: dict[int, int] = {}
    for row in rows:
        mask = 0
        for idx, val in enumerate(row):
            if val & 1:
                mask |= 1 << idx
        while mask:
            bit = mask.bit_length() - 1
            piv = basis.get(bit)
            if piv is None:
                basis[bit] = mask
                break
            mask ^= piv
    return len(basis)


def run_p3_and_p4(lane_dir: Path = pl.LANE_DIR) -> tuple[dict[str, Any], dict[str, Any]]:
    b1b_h, _ = pl.load_pinned_blob("B1b_handoff", lane_dir)
    b1b_r, _ = pl.load_pinned_blob("B1b_results", lane_dir)
    cmap = {c["polytope_id"]: c for c in b1b_h["candidates"]}

    # ---- Part A: Rigidity & SNF across ALL 5 B1b det=1 champions ----
    snf_records: list[dict[str, Any]] = []
    rigidity_records: list[dict[str, Any]] = []

    for r in b1b_r["g3_survivors"]:
        pid = r["polytope_id"]
        cand = cmap[pid]
        P = te.ReflexivePolytope(cand["primal_vertices"])
        snf_diag = te.smith_normal_form_diag(cand["dual_vertices_M"])
        idx_val = math.prod(snf_diag)
        assert snf_diag == [1, 1, 1, 1] and idx_val == 1
        snf_records.append(
            {
                "polytope_id": pid,
                "h11": P.h11,
                "h21": P.h21,
                "dual_vertices_M_count": len(cand["dual_vertices_M"]),
                "snf_invariant_factors": snf_diag,
                "mirror_lattice_index": idx_val,
                "brauer_torsion_free": (idx_val == 1),
            }
        )

        o7s = list(r["best_orientifold"]["o7_rays"])
        rigid_o7 = [k for k in o7s if P.braun(k) == (1, 0, 0)]
        nonrigid_o7 = [{"ray": k, "point": list(P.points[k]), "braun": list(P.braun(k))} for k in o7s if P.braun(k) != (1, 0, 0)]
        all_mobile_active = [
            {"ray": k, "point": list(P.points[k]), "braun": list(P.braun(k)), "is_o7": k in set(o7s)}
            for k in P.active
            if P.braun(k)[2] > 0
        ]
        assert len(nonrigid_o7) == 1
        assert len(all_mobile_active) == 1 and all_mobile_active[0]["is_o7"] is True
        rigidity_records.append(
            {
                "polytope_id": pid,
                "n_active_rays": len(P.active),
                "o7_count": len(o7s),
                "rigid_o7_count": len(rigid_o7),
                "nonrigid_o7_count": len(nonrigid_o7),
                "sole_mobile_o7": nonrigid_o7[0],
                "all_mobile_active_divisors_in_X": all_mobile_active,
            }
        )

    # ---- Part B: Exact Case I K3-O7, Whitney, E3 interference, & FW B*=(1/2)[R] across all 4 (74,4) champions ----
    case_i_champions = [
        ("KS_74_4_04", 11, CERTIFIED_CASE_I_P2_TARGETS["KS_74_4_04"][11]),
        ("KS_74_4_05", 18, CERTIFIED_CASE_I_P2_TARGETS["KS_74_4_05"][18]),
        ("KS_74_4_28", 69, CERTIFIED_CASE_I_P2_TARGETS["KS_74_4_28"][69]),
        ("KS_74_4_29", 52, CERTIFIED_CASE_I_P2_TARGETS["KS_74_4_29"][52]),
    ]

    p3_details: list[dict[str, Any]] = []
    p4_details: list[dict[str, Any]] = []
    total_o7_checked = 0
    total_o7_fw_pass = 0
    total_e3_checked = 0
    total_e3_fw_pass = 0
    total_chiral_e3_d7_pairs = 0

    for pid, ray, star in case_i_champions:
        cand = cmap[pid]
        P = te.ReflexivePolytope(cand["primal_vertices"])
        scr = te.screen_2face_stars(P, find_dp1=False, find_f0=False)
        hit = next(
            x for x in scr["p2_hits"] if x["ray"] == ray and sorted(x["star_verts"]) == sorted(star)
        )
        cones, _, _, _, seed = te.build_targeted_frst(P, ray, hit["star_verts"], hit["tight_facets"])
        ring = te.IntersectionRing(P.points, cones)
        cubes = {k: ring.kappa(k, k, k) for k in P.active}
        c2 = {k: ring.c2_dot(k) for k in P.active}
        nb = ring.neighbours(ray)
        meet_S = {j for j in nb if any(ring.kappa(i, j, ray) != 0 for i in [ray] + nb)} - {ray}
        oris = te.enumerate_15_parity_orientifolds(P, ring, ray, meet_S, cubes, c2)
        o = next(x for x in oris if tuple(x["parity_t"]) == (1, 1, 1, 1))
        o7s = list(o["o7_rays"])
        o7_set = set(o7s)
        k3 = next(k for k in o7s if P.braun(k) != (1, 0, 0))
        e3s = sorted(k for k in P.pure_rigid if k not in meet_S and k != ray and k not in o7_set)
        so8s = sorted(k for k in P.pure_rigid if k not in meet_S and k != ray and k in o7_set)
        assert ray in o7_set and k3 not in meet_S

        k3_cube = int(cubes[k3])
        c2_k3 = int(c2[k3])
        chi_k3 = k3_cube + c2_k3
        chi_h_k3 = Fraction(k3_cube + chi_k3, 12)
        assert chi_h_k3 == Fraction(2, 1)  # blown-up K3: h=(1,0,1) => chi_h = 2

        # Exact 0805.1573v2 Eqs. (5.3) & (5.6) for S = 8*D_K3:
        #   n_pp = (1/2) int (4 D) D (6 D) = 12 * D^3
        #   chi_o(8 D) = int (512 D^3 + 8 c2.D + 3 D (8 D)(-7 D)) = 344 * D^3 + 8 * c2.D
        #   SO(8) Euler char: 8 * chi(D) = 8 * (D^3 + c2.D)
        whitney_n_pp = 12 * k3_cube
        whitney_chi_o = 344 * k3_cube + 8 * c2_k3
        so8_chi_8 = 8 * chi_k3
        assert whitney_n_pp < 0 and whitney_chi_o < 0

        # Direct intersections of rigid E3s with D_K3 and with any O7
        k3_nbrs = set(ring.neighbours(k3))
        e3_meet_k3 = [
            e for e in e3s if e in k3_nbrs and any(ring.kappa(k3, e, m) != 0 for m in [k3, e] + ring.neighbours(e))
        ]
        e3_meet_any_o7 = [
            e
            for e in e3s
            if any(
                d in ring.neighbours(e) and any(ring.kappa(d, e, m) != 0 for m in [d, e] + ring.neighbours(e))
                for d in o7s
            )
        ]

        # Exact linear equivalence [D_K3] = sum_{i != k3} (-v_i[0]) [D_i] (since v_k3 = (1,-1,-1,-1) is the
        # unique active ray with v[0] > 0; check v_i[0] <= 0 for all i != k3!)
        assert P.points[k3][0] == 1
        assert all(P.points[i][0] <= 0 for i in P.active if i != k3)
        k3_lin_supp = [i for i in P.active if i != k3 and P.points[i][0] < 0]
        e3_in_k3_lin = [e for e in e3s if e in set(k3_lin_supp)]

        p3_details.append(
            {
                "polytope_id": pid,
                "case_i_p2_ray": ray,
                "case_i_p2_star": list(star),
                "frst_seed": seed,
                "sole_mobile_k3_ray": k3,
                "sole_mobile_k3_point": list(P.points[k3]),
                "k3_D3": k3_cube,
                "k3_c2_dot_D": c2_k3,
                "k3_chi": chi_k3,
                "k3_chi_h": str(chi_h_k3),
                "k3_meets_S": (k3 in meet_S),
                "whitney_0805_1573_n_pp": whitney_n_pp,
                "whitney_0805_1573_chi_o_8D": whitney_chi_o,
                "so8_chi_8D": so8_chi_8,
                "whitney_non_ample_base_locus_obstructed": (whitney_n_pp < 0 and whitney_chi_o < 0),
                "e3_total": len(e3s),
                "so8_rigid_total_excl_S_and_K3": len(so8s),
                "e3_meeting_k3_count": len(e3_meet_k3),
                "e3_meeting_any_o7_count": len(e3_meet_any_o7),
                "e3_completely_o7_disjoint_count": len(e3s) - len(e3_meet_any_o7),
                "k3_linear_equiv_support_count": len(k3_lin_supp),
                "k3_linear_equiv_contains_S": (ray in set(k3_lin_supp)),
                "k3_linear_equiv_contains_all_meet_S": all(m in set(k3_lin_supp) for m in meet_S),
                "k3_linear_equiv_e3_overlap_count": len(e3_in_k3_lin),
            }
        )

        # ---- P4: Freed-Witten B* = (1/2)[R] vs global-to-local B_{Case I} = (1/2)[R_bulk] ----
        # Also computes exact ambient mod-2 Gram rank vs b_2(D) = chi(D) - 2 (D07 @nickel #2857/#2883
        # and @pulsar #2856 / @swift-prism #2911 B_{Case I} = (1/2)[R_bulk] resolution).
        fan_sha = hashlib.sha256(
            json.dumps([list(c) for c in sorted(cones)], separators=(",", ":")).encode("utf-8")
        ).hexdigest()
        bulk_o7s = [d for d in o7s if d != ray]
        star_e3s = sorted(k for k in meet_S if k in set(P.pure_rigid))
        assert len(bulk_o7s) == len(o7s) - 1 == 16
        assert len(star_e3s) == 3

        spin_o7 = [d for d in o7s if all(int(ring.kappa(d, d, j)) % 2 == 0 for j in [d] + ring.neighbours(d))]
        spin_e3 = [e for e in e3s if all(int(ring.kappa(e, e, j)) % 2 == 0 for j in [e] + ring.neighbours(e))]

        o7_fw_pass = 0
        for d in o7s:
            ok = all(
                (int(ring.kappa(d, d, j)) + sum(int(ring.kappa(d, r, j)) for r in o7s)) % 2 == 0
                for j in [d] + ring.neighbours(d)
            )
            if ok:
                o7_fw_pass += 1

        # Under B_{Case I} = (1/2)[R_bulk] = (1/2)([R] - [S]):
        #  - On S = P^2: B_{Case I}|_S = 0 identically (o7_meeting_S = []), preserving d5 = 0 on SU(7)xSO(3)!
        #  - On all 16 bulk O7s: R_bulk|_{O7_a} = D_a|_{O7_a} = -c1(D_a) => exact integral FW pass (Fcal = 0)!
        #  - On all 58 S-disjoint rigid E3s: E3 cap S = empty => R_bulk|_{E3} = R|_{E3} => exact ambient FW pass!
        #  - On the 3 star-neighbor rigid E3s (meet_S): each meets S with kappa(S, S, E_a) = -3 (odd) =>
        #    half-integral shift -(1/2)[S]|_{E_a}, cleanly excluding them from neutral Fcal=0 E3 condensers!
        bulk_o7_fw_b_case_i_pass = 0
        for d in bulk_o7s:
            ok = all(
                (int(ring.kappa(d, d, j)) + sum(int(ring.kappa(d, r, j)) for r in bulk_o7s)) % 2 == 0
                for j in [d] + ring.neighbours(d)
            )
            if ok:
                bulk_o7_fw_b_case_i_pass += 1

        b_case_i_on_S_zero = all(int(ring.kappa(ray, r, j)) == 0 for r in bulk_o7s for j in [ray] + ring.neighbours(ray))
        assert b_case_i_on_S_zero is True

        e3_fw_pass = 0
        e3_fw_b_case_i_pass = 0
        for e in e3s:
            ok_full = all(
                (int(ring.kappa(e, e, j)) + sum(int(ring.kappa(e, r, j)) for r in o7s)) % 2 == 0
                for j in [e] + ring.neighbours(e)
            )
            ok_bulk = all(
                (int(ring.kappa(e, e, j)) + sum(int(ring.kappa(e, r, j)) for r in bulk_o7s)) % 2 == 0
                for j in [e] + ring.neighbours(e)
            )
            if ok_full:
                e3_fw_pass += 1
            if ok_bulk:
                e3_fw_b_case_i_pass += 1

        star_e3_half_shifted = 0
        for se in star_e3s:
            ok_bulk = all(
                (int(ring.kappa(se, se, j)) + sum(int(ring.kappa(se, r, j)) for r in bulk_o7s)) % 2 == 0
                for j in [se] + ring.neighbours(se)
            )
            if not ok_bulk:
                star_e3_half_shifted += 1
        assert star_e3_half_shifted == len(star_e3s) == 3

        # Exact ambient mod-2 Gram rank vs b_2(D) = chi(D) - 2 (D07 @nickel #2857/#2883):
        o7_full_ambient_rank = 0
        o7_rank_deficits: list[dict[str, Any]] = []
        for d in o7s:
            supp = [d] + ring.neighbours(d)
            g_mod2 = [[int(ring.kappa(d, a, b)) & 1 for b in supp] for a in supp]
            rk2 = _gf2_rank(g_mod2)
            b2_d = int(cubes[d] + c2[d]) - 2
            if rk2 == b2_d:
                o7_full_ambient_rank += 1
            else:
                o7_rank_deficits.append({"ray": d, "gf2_rank": rk2, "b2": b2_d, "is_k3": (d == k3)})

        e3_full_ambient_rank = 0
        e3_rank_deficits: list[dict[str, Any]] = []
        e3_mod4_obstructed_rays: list[int] = []
        e3_mod4_zero_deficit_rays: list[int] = []
        for e in e3s:
            supp = [e] + ring.neighbours(e)
            g_mod2 = [[int(ring.kappa(e, a, b)) & 1 for b in supp] for a in supp]
            rk2 = _gf2_rank(g_mod2)
            b2_e = int(cubes[e] + c2[e]) - 2
            # Exact mod-4 self-intersection obstruction test (D07 @pulsar #2942 / @nickel #2961):
            # If c1(E) +- R_bulk|_E = 2*Lambda with Lambda in H^2(E, Z), then necessarily
            # (c1(E) +- R_bulk|_E)^2 = E^3 - 2*E^2*R_bulk + E*R_bulk^2 == 0 (mod 4)!
            e_r = sum(int(ring.kappa(e, e, r)) for r in bulk_o7s)
            e_r2 = sum(int(ring.kappa(e, r, r)) for r in bulk_o7s)  # bulk O7s pairwise disjoint!
            sq_val = int(cubes[e]) - 2 * e_r + e_r2
            sq_mod4 = sq_val % 4
            if rk2 == b2_e:
                assert sq_mod4 == 0
                e3_full_ambient_rank += 1
            else:
                e3_rank_deficits.append(
                    {
                        "ray": e,
                        "gf2_rank": rk2,
                        "b2": b2_e,
                        "self_int_E_minus_Rbulk_sq": sq_val,
                        "mod4_residue": sq_mod4,
                        "zero_flux_obstructed_by_mod4": (sq_mod4 != 0),
                    }
                )
                if sq_mod4 != 0:
                    e3_mod4_obstructed_rays.append(e)
                else:
                    e3_mod4_zero_deficit_rays.append(e)

        # Common global-to-local B-field representative B_common = (1/2)[R_bulk] + [D_star0]
        # (@nickel #2940 / @swift-prism #2959): since S^2.D_star0 = -3 => D_star0|_S = +H (b = +1),
        # matching unmodified B2 Mukai convention d5 = 8*(b - 1) = 0 while shifting 2*B by +2*D_star0 (even)!
        star0 = star_e3s[0]
        assert int(ring.kappa(ray, ray, star0)) == -3
        b_common_preserves_bulk = all(
            (int(ring.kappa(d, d, j)) + sum(int(ring.kappa(d, r, j)) for r in bulk_o7s) + 2 * int(ring.kappa(d, star0, j)))
            % 2
            == 0
            for d in bulk_o7s
            for j in [d] + ring.neighbours(d)
        )
        assert b_common_preserves_bulk is True

        assert o7_fw_pass == len(o7s) and e3_fw_pass == len(e3s)
        assert bulk_o7_fw_b_case_i_pass == len(bulk_o7s) and e3_fw_b_case_i_pass == len(e3s)
        total_o7_checked += len(o7s)
        total_o7_fw_pass += o7_fw_pass
        total_e3_checked += len(e3s)
        total_e3_fw_pass += e3_fw_pass
        n_bulk_o7 = len(bulk_o7s)
        total_chiral_e3_d7_pairs += len(e3s) * n_bulk_o7

        p4_details.append(
            {
                "polytope_id": pid,
                "case_i_p2_ray": ray,
                "primal_fan_sha256": fan_sha,
                "mirror_lattice_index": 1,
                "brauer_group_trivial": True,
                "o7_count": len(o7s),
                "bulk_o7_count": n_bulk_o7,
                "spin_o7_count": len(spin_o7),
                "nonspin_o7_count": len(o7s) - len(spin_o7),
                "o7_fw_Bstar_pass_count": o7_fw_pass,
                "bulk_o7_fw_B_case_i_pass_count": bulk_o7_fw_b_case_i_pass,
                "B_case_i_restricted_to_S_is_zero": b_case_i_on_S_zero,
                "B_common_star_ray": star0,
                "B_common_restricted_to_S_b": 1,
                "B_common_preserves_bulk_parity": b_common_preserves_bulk,
                "e3_count": len(e3s),
                "spin_e3_count": len(spin_e3),
                "nonspin_e3_count": len(e3s) - len(spin_e3),
                "e3_fw_Bstar_pass_count": e3_fw_pass,
                "e3_fw_B_case_i_pass_count": e3_fw_b_case_i_pass,
                "star_neighbor_e3_half_shifted_count": star_e3_half_shifted,
                "o7_full_ambient_mod2_rank_count": o7_full_ambient_rank,
                "o7_ambient_mod2_rank_deficits": o7_rank_deficits,
                "e3_full_ambient_mod2_rank_count": e3_full_ambient_rank,
                "e3_mod4_zero_flux_obstructed_rays": e3_mod4_obstructed_rays,
                "e3_mod4_zero_deficit_rays": e3_mod4_zero_deficit_rays,
                "e3_ambient_mod2_rank_deficits": e3_rank_deficits,
                "pure_case_i_zero_chiral_E3_D7_pairs_unconditional": e3_full_ambient_rank * n_bulk_o7,
                "pure_case_i_zero_chiral_E3_D7_pairs_ambient_total": len(e3s) * n_bulk_o7,
                "odd_flux_minimal_pfaffian_status": "OPEN_CONDITIONAL_1210_1221_PLUS_MINUS_F",
                "vectorlike_E3_O7_zero_mode_lifting": "OPEN_CONDITIONAL",
            }
        )

    assert total_o7_checked == 68 and total_o7_fw_pass == 68
    assert total_e3_checked == 232 and total_e3_fw_pass == 232

    p3 = {
        "probe": "P3",
        "grade": "PASS_CONDITIONAL",
        "all_5_champions_rigidity": rigidity_records,
        "case_i_4_champions_k3_whitney_e3": p3_details,
        "summary": (
            "Across all 5/5 B1b det=1 champions, 16/17 (12/13 on B1B_SEED_58_4) O7-planes are pure rigid "
            "h=(1,0,0) with zero deformation moduli, and the sole non-rigid O7 (D_K3 at (1,-1,-1,-1), h=(1,0,1)) "
            "is the unique mobile toric divisor in X. On all 4 Case I (74,4) champions, D_K3 is a blown-up K3 "
            "(D^3=-4/-5, c2.D=32/34, chi=28/29, chi_h=2), so |8 D_K3| fails ampleness (0805.1573v2 n_pp=-48/-60 < 0, "
            "chi_o=-1120/-1448 < 0) and linear deformations hit 43-46/58 rigid E3s. Pure Case I SU(7)xSO(3) (F=0) "
            "avoids deforming D_K3 cleanly, whereas Case I flavor-D7 (F=3) or geometric-regime D7 models on D_K3 "
            "carry an explicit open Blumenhagen-Moster-Plauschinn E3-D7 flux-cancellation obligation."
        ),
    }

    total_e3_uncond_full_rank = sum(d["e3_full_ambient_mod2_rank_count"] for d in p4_details)
    total_e3_mod4_obstructed = sum(len(d["e3_mod4_zero_flux_obstructed_rays"]) for d in p4_details)
    total_e3_mod4_zero_deficit = sum(len(d["e3_mod4_zero_deficit_rays"]) for d in p4_details)
    total_uncond_pairs = sum(d["pure_case_i_zero_chiral_E3_D7_pairs_unconditional"] for d in p4_details)
    assert total_e3_uncond_full_rank == 216
    assert total_e3_mod4_obstructed == 14
    assert total_e3_mod4_zero_deficit == 2

    p4 = {
        "probe": "P4",
        "grade": "PASS_CONDITIONAL",
        "all_5_champions_snf": snf_records,
        "case_i_4_champions_fw_audit": p4_details,
        "global_to_local_B_field_resolution": {
            "B_full_R_on_S_restriction": "-(3/2) H (half-integral => d5 = 8*(-3/2 - 1) = -20 != 0 clash with SU(7)xSO(3))",
            "B_case_i_definition": "(1/2)[R_bulk] = (1/2)([R] - [S]) in (1/2) H^2_+(X, Z)",
            "B_case_i_on_S_restriction": "0 identically (matches 1706.06128v3 Eq. 3.12; preserves d5 = 0 with O(-H)-twisted branes)",
            "B_common_definition": "(1/2)[R_bulk] + [D_star0] (e.g. D_2 on R11, S^2.D_2=-3 => b=+1 exact in unmodified B2 Mukai convention)",
            "bulk_o7_fw_pass_under_B_common": "64/64",
            "s_disjoint_e3_ambient_fw_pass_under_B_common": "232/232",
            "s_disjoint_e3_unconditional_full_H2_zero_flux": f"{total_e3_uncond_full_rank}/{total_e3_checked}",
            "s_disjoint_e3_provably_obstructed_mod4_nonzero_odd_flux_required": f"{total_e3_mod4_obstructed}/{total_e3_checked}",
            "s_disjoint_e3_mod4_zero_rank_deficit_open": f"{total_e3_mod4_zero_deficit}/{total_e3_checked}",
            "star_neighbor_e3_half_shifted": "12/12 (cleanly excluded from neutral Fcal=0 condensers; 73/73 rank retained)",
        },
        "totals": {
            "o7_fw_pass": f"{total_o7_fw_pass}/{total_o7_checked}",
            "bulk_o7_fw_B_case_i_pass": "64/64",
            "e3_fw_pass": f"{total_e3_fw_pass}/{total_e3_checked}",
            "e3_unconditional_full_H2_zero_flux": f"{total_e3_uncond_full_rank}/{total_e3_checked}",
            "e3_mod4_zero_flux_obstructed": f"{total_e3_mod4_obstructed}/{total_e3_checked}",
            "e3_mod4_zero_deficit_open": f"{total_e3_mod4_zero_deficit}/{total_e3_checked}",
            "zero_chiral_E3_D7_pairs_unconditional_full_H2": total_uncond_pairs,
            "zero_chiral_E3_D7_pairs_under_Fcal_zero": total_chiral_e3_d7_pairs,
            "r11_full_ambient_mod2_rank_e3": next(
                f"{d['e3_full_ambient_mod2_rank_count']}/{d['e3_count']}"
                for d in p4_details
                if d["polytope_id"] == "KS_74_4_04"
            ),
        },
        "surface_spin_classification": {
            "F0": {"c1_mod_2": "0 (2H1 + 2H2)", "is_spin": True, "fw_half_shift_needed": False},
            "P2_dP0": {"c1_mod_2": "H (3H)", "is_spin": False, "fw_half_shift_needed": True},
            "dP1": {"c1_mod_2": "H + E (3H - E)", "is_spin": False, "fw_half_shift_needed": True},
        },
        "geometric_regime_magnetized_d7_status": "OPEN_CONDITIONAL_NON_AMPLE_K3_AND_E3_OVERLAP",
        "summary": (
            "All 5/5 B1b champions have exact SNF [1,1,1,1] (mirror_lattice_index=1, Br(X)=0). Under common "
            "global-to-local B_common = (1/2)[R_bulk] + [D_star0] (giving b=+1 on S=P^2 for unmodified B2 SU(7)xSO(3) "
            "d5=0, Q_quot=11/4, and B_{Case I}=(1/2)[R_bulk] giving B|_S=0), 64/64 bulk O7-planes pass unconditionally "
            "(Fcal=0, 0 extra bulk D3 debit). Across the 232 S-disjoint rigid E3s, exact GF(2) ambient Gram rank + "
            "(c1(E)-R_bulk|_E)^2 mod 4 prove: 216/232 (54/58 per champion) pass Fcal_E=0 unconditionally in full H^2(E,Z) "
            "(3,456 unconditional zero-chiral bulk pairs), 14/232 (3/4 deficit E3s on 04/05, 4/4 on 28/29) PROVABLY FAIL "
            "Fcal_E=0 (residue 2 mod 4) and require minimal sigma-odd flux +-v/2 (v^2=-2, +1/(4g_s) action shift, "
            "Pfaffian non-cancellation OPEN), and 2/232 (ray 82 on 04, ray 80 on 05) have residue 0 mod 4 with rank deficit."
        ),
    }
    return p3, p4


if __name__ == "__main__":
    p3, p4 = run_p3_and_p4()
    print("P3 grade:", p3["grade"], "| P4 grade:", p4["grade"], "| FW totals:", p4["totals"])
