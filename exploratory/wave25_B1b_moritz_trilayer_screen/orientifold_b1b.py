"""Exact single-parity h^{1,1}_- = 0 toric orientifold, Moritz Eq. (4.65),
and P^2 / dP_1 / Hirzebruch F_0 Mukai-FI screen for Wave 25 Lane B1b.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations

from toric_b1b import (
    IntersectionRing,
    ReflexivePolytope,
    canonical_b2_vertex_hash_id,
    check_moritz_trilayer_exact,
    class_rank,
    dot,
    rank_q,
)


def parity_bits(v: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
    return (int(v[0]) & 1, int(v[1]) & 1, int(v[2]) & 1, int(v[3]) & 1)


def xor_bits(a: tuple[int, ...], b: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(x ^ y for x, y in zip(a, b))


def evaluate_mukai_fi_gate(surface_type: str, o_plane_intersects_s: bool) -> dict[str, object]:
    """Evaluate the Lean-certified h^{1,1}_- = 0 Mukai-parity FI gate for P2, dP1, F0, or dP_n."""
    if surface_type in ("P2", "dP0"):
        r, chi_top, s_label = 1, 3, "dP0"
    elif surface_type == "dP1":
        r, chi_top, s_label = 2, 4, "dP1"
    elif surface_type == "F0":
        r, chi_top, s_label = 2, 4, "F0"
    elif surface_type.startswith("dP"):
        n = int(surface_type[2:])
        r, chi_top, s_label = n + 1, n + 3, surface_type
    else:
        raise ValueError(f"Unsupported surface_type: {surface_type}")

    mukai_trace = 2 - r
    max_pairs = chi_top // 2
    if not o_plane_intersects_s:
        return {
            "surface_type": s_label,
            "picard_rank": r,
            "chi_top": chi_top,
            "o_plane_intersects_s": False,
            "status": "O_PLANE_DISJOINT_PASS",
            "mukai_trace": mukai_trace,
            "max_unitary_pairs": max_pairs,
            "fi_admissible": True,
        }
    admissible = (mukai_trace >= 0) and (max_pairs >= r)
    if s_label == "dP0" and admissible:
        status = "MUKAI_FI_PASS_DP0"
    elif s_label == "dP1" and admissible:
        status = "MUKAI_FI_PASS_DP1"
    elif s_label == "F0" and admissible:
        status = "MUKAI_FI_PASS_F0"
    else:
        status = "MUKAI_FI_OBSTRUCTED"
    return {
        "surface_type": s_label,
        "picard_rank": r,
        "chi_top": chi_top,
        "o_plane_intersects_s": True,
        "status": status,
        "mukai_trace": mukai_trace,
        "max_unitary_pairs": max_pairs,
        "fi_admissible": admissible,
    }


def enumerate_trilayer_orientifolds(
    P: ReflexivePolytope,
    ring: IntersectionRing,
    target_ray: int,
    surface_type: str,
    meet_S: set[int],
    cubes: dict[int, Fraction],
    c2: dict[int, Fraction],
) -> list[dict[str, object]]:
    """Screen all 15 nonzero F_2^4 single-parity orientifolds with exact Lefschetz & Moritz Eq. (4.65)."""
    r_S = 1 if surface_type in ("P2", "dP0") else 2
    pbits = {i: parity_bits(P.points[i]) for i in P.active}
    cones2: set[tuple[int, int]] = set()
    cones3: set[tuple[int, int, int]] = set()
    for cone in ring.cones:
        for e in combinations(cone, 2):
            cones2.add(tuple(sorted(e)))
        for f in combinations(cone, 3):
            cones3.add(tuple(sorted(f)))

    cones2_meet_X: set[tuple[int, int]] = set()
    for i, j in cones2:
        nbrs = set(ring.link.get(frozenset((i, j)), set())) | {i, j}
        if any(ring.kappa(i, j, k) != 0 for k in nbrs):
            cones2_meet_X.add((i, j))

    cones3_kappa: dict[tuple[int, int, int], Fraction] = {}
    for tri in cones3:
        kv = ring.kappa(*tri)
        if kv != 0:
            cones3_kappa[tri] = kv

    target_lefschetz_zero = 2 * (2 + P.h11 + P.h21)
    L_naive = Fraction(2 + P.h11 + P.h21, 2)
    disjoint_rigids = sorted(set(P.pure_rigid) - meet_S - {target_ray})
    d_rig = class_rank(P.active, P.points, disjoint_rigids)
    lM = len(P.dual)
    fi_M = sorted(
        u for u, tset in P.dual_tight.items() if tset and rank_q([P.points[v] for v in tset]) == 1
    )

    results = []
    for mask in range(1, 16):
        t = ((mask >> 0) & 1, (mask >> 1) & 1, (mask >> 2) & 1, (mask >> 3) & 1)
        o7 = sorted(i for i in P.active if pbits[i] == t)
        if not o7:
            continue
        o7_set = set(o7)

        odd_monomials = sum(1 for m in P.dual if (dot(m, t) & 1) == 1)
        even_monomials = lM - odd_monomials
        if odd_monomials == 0:
            continue
        odd_fi_M = sum(1 for u in fi_M if (dot(u, t) & 1) == 1)
        eq465_match = (even_monomials == odd_fi_M) and (odd_fi_M >= 1)

        o7_intersections = [
            (i, j) for (i, j) in cones2_meet_X if i in o7_set and j in o7_set
        ]
        o5_curves = [
            (i, j)
            for (i, j) in cones2_meet_X
            if i not in o7_set and j not in o7_set and xor_bits(pbits[i], pbits[j]) == t
        ]

        o3_total = Fraction(0)
        o3_on_S = Fraction(0)
        o3_cones_count = 0
        for (i, j, l), kv in cones3_kappa.items():
            if i in o7_set or j in o7_set or l in o7_set:
                continue
            if xor_bits(xor_bits(pbits[i], pbits[j]), pbits[l]) == t:
                o3_total += kv
                o3_cones_count += 1
                if target_ray in (i, j, l):
                    o3_on_S += kv

        sum_chi_o7 = sum((cubes[i] + c2[i] for i in o7), Fraction(0))
        lefschetz_sum = sum_chi_o7 + o3_total

        lefschetz_int = (
            o3_total.denominator == 1
            and o3_total >= 0
            and sum_chi_o7.denominator == 1
        )
        diff_lef = int(target_lefschetz_zero - lefschetz_sum) if lefschetz_int else -1
        lefschetz_valid = (
            lefschetz_int
            and (diff_lef >= 0)
            and (diff_lef % 4 == 0)
            and (diff_lef // 4 <= P.h21)
        )
        h21_plus = (diff_lef // 4) if lefschetz_valid else None
        h21_minus = (P.h21 - h21_plus) if h21_plus is not None else None
        L_true = (lefschetz_sum / 4) if lefschetz_valid else None
        lefschetz_h21_zero = lefschetz_valid and (h21_plus == 0)

        s_is_o7 = target_ray in o7_set
        o7_meeting_s = sorted(i for i in o7 if i in meet_S)
        o_plane_intersects_s = s_is_o7 or (len(o7_meeting_s) > 0) or (o3_on_S != 0)
        mukai = evaluate_mukai_fi_gate(surface_type, o_plane_intersects_s)

        so8_condensers = [k for k in disjoint_rigids if k in o7_set]
        e3_condensers = [k for k in disjoint_rigids if k not in o7_set]

        smooth_o3_o7 = (
            (len(o5_curves) == 0)
            and (len(o7_intersections) == 0)
            and lefschetz_valid
            and (h21_minus is not None and h21_minus >= 1)
        )
        if smooth_o3_o7 and h21_plus == 0 and eq465_match:
            flux_status = "CERTIFIED_H3_MINUS"
        elif smooth_o3_o7 and h21_plus == 0:
            flux_status = "H21_ZERO_EQ465_MISMATCH"
        elif smooth_o3_o7 and h21_plus is not None and h21_plus >= 1:
            flux_status = "H3_MINUS_SUBLATTICE_REQUIRED"
        else:
            flux_status = "NON_SMOOTH_OR_INVALID"

        g3_pass = (
            smooth_o3_o7
            and (not s_is_o7)
            and bool(mukai["fi_admissible"])
            and (d_rig == P.h11 - r_S)
        )
        g3_pass_h21_zero_eq465 = g3_pass and (h21_plus == 0) and eq465_match

        results.append(
            {
                "parity_t": list(t),
                "o7_rays": o7,
                "o7_count": len(o7),
                "o7_disjoint_on_X": len(o7_intersections) == 0,
                "o7_intersections_count": len(o7_intersections),
                "o5_curves_count": len(o5_curves),
                "lM_dual_points": lM,
                "odd_monomials_in_Delta": odd_monomials,
                "even_monomials_in_Delta": even_monomials,
                "odd_facet_interior_M": odd_fi_M,
                "eq465_match": eq465_match,
                "sum_chi_O7": int(sum_chi_o7) if sum_chi_o7.denominator == 1 else str(sum_chi_o7),
                "N_O3": int(o3_total) if o3_total.denominator == 1 else str(o3_total),
                "o3_cones_count": o3_cones_count,
                "lefschetz_target_h21_zero": target_lefschetz_zero,
                "lefschetz_sum": int(lefschetz_sum) if lefschetz_sum.denominator == 1 else str(lefschetz_sum),
                "lefschetz_valid": lefschetz_valid,
                "lefschetz_exact": lefschetz_h21_zero,
                "h11_minus": 0,
                "h21_plus": h21_plus,
                "h21_minus": h21_minus,
                "L_budget_naive": str(L_naive),
                "L_budget": str(L_true) if L_true is not None else str(L_naive),
                "L_budget_float": float(L_true) if L_true is not None else float(L_naive),
                "orientifold_flux_lattice_status": flux_status,
                "s_is_o7": s_is_o7,
                "o7_meeting_S": o7_meeting_s,
                "o3_on_S": int(o3_on_S) if o3_on_S.denominator == 1 else str(o3_on_S),
                "o_plane_disjoint_S": not o_plane_intersects_s,
                "mukai_fi": mukai,
                "disjoint_rigid_rank": d_rig,
                "so8_condenser_count": len(so8_condensers),
                "e3_condenser_count": len(e3_condensers),
                "smooth_o3_o7": smooth_o3_o7,
                "g3_pass": g3_pass,
                "g3_pass_h21_zero_eq465": g3_pass_h21_zero_eq465,
            }
        )
    return results


def format_b1b_b2_schema_v2(
    polytope_id: str,
    P: ReflexivePolytope,
    surface_type: str,
    orientifold: dict[str, object],
    trilayer_info: dict[str, object],
    fan_sha256: str,
    target_ray: int,
) -> dict[str, object]:
    """Build exact 18-field B2 schema v2 record plus dual-ID, torsion, Moritz, and Link 4 OPEN provenance."""
    b2_id = canonical_b2_vertex_hash_id(P.h11, P.h21, P.normals)
    r_S = 1 if surface_type in ("P2", "dP0") else 2
    s_label = "dP0" if surface_type in ("P2", "dP0") else surface_type
    if orientifold["g3_pass_h21_zero_eq465"]:
        b2_status = "CERTIFIED_H3_MINUS"
        h3_prov = (
            f"Exact single-parity Moritz trilayer sign-flip t={orientifold['parity_t']}: "
            f"O5=0, O7-disjoint=True, N_O3={orientifold['N_O3']} + sum_chi_O7={orientifold['sum_chi_O7']} "
            f"= 2*(2+{P.h11}+{P.h21}) => h21_plus=0, H^3_-(X,Z)=H^3(X,Z), "
            f"Eq.465 PASS ({orientifold['even_monomials_in_Delta']}=={orientifold['odd_facet_interior_M']}), "
            f"mirror_lattice_index={trilayer_info['mirror_lattice_index']}."
        )
    else:
        b2_status = "COVERING_BENCHMARK_CONDITIONAL"
        h3_prov = (
            f"Exact single-parity sign-flip t={orientifold['parity_t']}: "
            f"h21_plus={orientifold['h21_plus']}, h21_minus={orientifold['h21_minus']}, L_true={orientifold['L_budget']}."
        )

    return {
        "id": polytope_id,
        "polytope_id": polytope_id,
        "b2_vertex_hash_id": b2_id,
        "h11": P.h11,
        "h21": P.h21,
        "dual_vertices_M": [list(u) for u in P.normals],
        "L_budget": orientifold["L_budget"],
        "L_convention": "quotient_mobile_D3_units_L_eq_(N_O3+sum_chi_O7)/4",
        "o3_count": int(orientifold["N_O3"]),
        "sum_chi_o7": int(orientifold["sum_chi_O7"]),
        "h11_minus": 0,
        "h21_minus": int(orientifold["h21_minus"]),
        "h21_plus": int(orientifold["h21_plus"]),
        "h3_minus_basis_provenance": h3_prov,
        "orientifold_flux_lattice_status": b2_status,
        "S_type": s_label,
        "r_S": r_S,
        "orientifold_type": "sign_flip",
        "o7_hits_S": len(orientifold["o7_meeting_S"]) > 0 or bool(orientifold["s_is_o7"]),
        "neutral_condenser_rank": int(orientifold["disjoint_rigid_rank"]),
        "primal_fan_sha256": fan_sha256,
        "parity_t": orientifold["parity_t"],
        "target_ray": int(target_ray),
        "mirror_lattice_index": int(trilayer_info["mirror_lattice_index"]),
        "mirror_torsion_free": bool(trilayer_info["mirror_torsion_free"]),
        "moritz_trilayer_axes_count": int(trilayer_info["trilayer_axes_count"]),
        "moritz_eq465_pass": bool(orientifold["eq465_match"]),
        "o_plane_disjoint_S": bool(orientifold["o_plane_disjoint_S"]),
        "e3_condenser_count": int(orientifold["e3_condenser_count"]),
        "so8_condenser_count": int(orientifold["so8_condenser_count"]),
        "short_range_gravity_intake": {"model": "unmatched"},
        "link4_readiness_slots": {
            "short_range_gravity": "OPEN_no_stabilized_KK_scale",
            "thermal_axiverse_delta_neff": "OPEN",
            "axiverse_fa_and_superradiance": "OPEN",
            "cosmo_sum_mnu": "OPEN",
            "proton_decay": "OPEN",
        },
    }
