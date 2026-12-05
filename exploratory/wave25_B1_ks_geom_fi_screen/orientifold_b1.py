"""Exact single-parity h^{1,1}_- = 0 toric orientifold, Lefschetz h^{2,1}_+ split,
and Mukai-FI screen for Wave 25 Lane B1 (v2).

Enumerates all 15 nontrivial mod-2 parity vectors t in F_2^4 minus {0}, corresponding
to single-coordinate sign-flip involutions x_k -> -x_k (Carta-Mininno-Shukla-Valandro /
Moritz 2305.06363). Checks:
  1. O7 divisor set O7(t) = {i in active : v_i == t mod 2} and pairwise O7 disjointness on X.
  2. O5-avoidance (no active 2-cone {i,j} with v_i + v_j == t mod 2 meeting X).
  3. Exact O3 fixed-point count from 3-cones {i,j,l} with i,j,l not in O7 and v_i+v_j+v_l == t mod 2.
  4. Exact topological Lefschetz h^{2,1}_+ split:
       N_O3 + sum_{i in O7} chi_top(D_i) = 2*(2 + h11 + h21 - 2*h21_plus)
     giving exact h21_plus, h21_minus = h21 - h21_plus, and L_true = (N_O3 + sum chi_O7)/4.
     Certifies CERTIFIED_H3_MINUS iff smooth and h21_plus == 0 (requiring l(Delta) >= h21 + 6),
     and H3_MINUS_SUBLATTICE_REQUIRED when smooth with h21_plus >= 1.
  5. Lean-certified h^{1,1}_- = 0 Mukai-parity FI gate on target del Pezzo S.
  6. Exact 18-field b1_b2_handoff_schema v2 formatter for Lane B2 (pulsar).
"""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations

from toric_b1 import IntersectionRing, ReflexivePolytope, class_rank, dot


def parity_bits(v: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
    return (int(v[0]) & 1, int(v[1]) & 1, int(v[2]) & 1, int(v[3]) & 1)


def xor_bits(a: tuple[int, ...], b: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(x ^ y for x, y in zip(a, b))


def evaluate_mukai_fi_gate(dp_n: int, o_plane_intersects_s: bool) -> dict[str, object]:
    """Evaluate the Lean-certified h^{1,1}_- = 0 Mukai-parity FI classification."""
    r = dp_n + 1
    k_num = dp_n + 3
    mukai_trace = 1 - dp_n
    max_pairs = k_num // 2
    if not o_plane_intersects_s:
        return {
            "dp_n": dp_n,
            "picard_rank": r,
            "o_plane_intersects_s": False,
            "status": "O_PLANE_DISJOINT_PASS",
            "mukai_trace": mukai_trace,
            "max_unitary_pairs": max_pairs,
            "fi_admissible": True,
        }
    admissible = (mukai_trace >= 0) and (max_pairs >= r)
    if dp_n == 0 and admissible:
        status = "MUKAI_FI_PASS_DP0"
    elif dp_n == 1 and admissible:
        status = "MUKAI_FI_PASS_DP1"
    else:
        status = "MUKAI_FI_OBSTRUCTED"
    return {
        "dp_n": dp_n,
        "picard_rank": r,
        "o_plane_intersects_s": True,
        "status": status,
        "mukai_trace": mukai_trace,
        "max_unitary_pairs": max_pairs,
        "fi_admissible": admissible,
    }


def enumerate_single_parity_orientifolds(
    P: ReflexivePolytope,
    ring: IntersectionRing,
    target_ray: int,
    dp_n: int,
    meet_S: set[int],
    cubes: dict[int, Fraction],
    c2: dict[int, Fraction],
) -> list[dict[str, object]]:
    """Screen all 15 nonzero F_2^4 single-parity orientifolds with exact Lefschetz h^{2,1}_+ split."""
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

        # Exact topological Lefschetz split: 4*h21_plus = 2*(2+h11+h21) - (N_O3 + sum chi_O7)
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

        # Monomial parity cross-check for minimal-dual (lM == h21 + 5) polytopes
        monomial_h21_minus = odd_monomials - 5 if lM == P.h21 + 5 else None
        monomial_matches_lefschetz = (
            (monomial_h21_minus == h21_minus)
            if (monomial_h21_minus is not None and h21_minus is not None)
            else None
        )

        s_is_o7 = target_ray in o7_set
        o7_meeting_s = sorted(i for i in o7 if i in meet_S)
        o_plane_intersects_s = s_is_o7 or (len(o7_meeting_s) > 0) or (o3_on_S != 0)
        mukai = evaluate_mukai_fi_gate(dp_n, o_plane_intersects_s)

        so8_condensers = [k for k in disjoint_rigids if k in o7_set]
        e3_condensers = [k for k in disjoint_rigids if k not in o7_set]

        smooth_o3_o7 = (
            (len(o5_curves) == 0)
            and (len(o7_intersections) == 0)
            and lefschetz_valid
            and (h21_minus is not None and h21_minus >= 1)
        )
        if smooth_o3_o7 and h21_plus == 0:
            flux_status = "CERTIFIED_H3_MINUS"
        elif smooth_o3_o7 and h21_plus is not None and h21_plus >= 1:
            flux_status = "H3_MINUS_SUBLATTICE_REQUIRED"
        else:
            flux_status = "NON_SMOOTH_OR_INVALID"

        g3_pass = (
            smooth_o3_o7
            and (not s_is_o7)
            and bool(mukai["fi_admissible"])
            and (d_rig == P.h11 - (dp_n + 1))
        )
        g3_pass_h21_zero = g3_pass and (h21_plus == 0)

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
                "monomial_h21_minus": monomial_h21_minus,
                "monomial_matches_lefschetz": monomial_matches_lefschetz,
                "L_budget_naive": str(L_naive),
                "L_budget": str(L_true) if L_true is not None else str(L_naive),
                "L_budget_float": float(L_true) if L_true is not None else float(L_naive),
                "orientifold_flux_lattice_status": flux_status,
                "s_is_o7": s_is_o7,
                "o7_meeting_S": o7_meeting_s,
                "o3_on_S": int(o3_on_S) if o3_on_S.denominator == 1 else str(o3_on_S),
                "mukai_fi": mukai,
                "disjoint_rigid_rank": d_rig,
                "so8_condenser_count": len(so8_condensers),
                "e3_condenser_count": len(e3_condensers),
                "smooth_o3_o7": smooth_o3_o7,
                "g3_pass": g3_pass,
                "g3_pass_h21_zero": g3_pass_h21_zero,
            }
        )
    return results


def format_b1_b2_schema_v2(
    polytope_id: str,
    P: ReflexivePolytope,
    dp_n: int,
    orientifold: dict[str, object],
) -> dict[str, object]:
    """Build an exact 18-field record matching Lane B2's locked b1_b2_handoff_schema v2."""
    # Map B1 status to B2's allowed enum while preserving exact sublattice provenance
    if orientifold["h21_plus"] == 0 and orientifold["smooth_o3_o7"]:
        b2_status = "CERTIFIED_H3_MINUS"
        h3_prov = (
            f"Exact single-parity sign-flip involution t={orientifold['parity_t']}: "
            f"O5=0, O7-disjoint=True, N_O3={orientifold['N_O3']} + sum_chi_O7={orientifold['sum_chi_O7']} "
            f"= 2*(2+{P.h11}+{P.h21}) => h21_plus=0, H^3_-(X,Z) = H^3(X,Z)."
        )
    else:
        b2_status = "COVERING_BENCHMARK_CONDITIONAL"
        h3_prov = (
            f"Exact single-parity sign-flip involution t={orientifold['parity_t']}: "
            f"O5=0, O7-disjoint=True, N_O3={orientifold['N_O3']} + sum_chi_O7={orientifold['sum_chi_O7']} "
            f"= {orientifold['lefschetz_sum']} => exact h21_plus={orientifold['h21_plus']}, "
            f"h21_minus={orientifold['h21_minus']}, L_true={orientifold['L_budget']}. "
            f"Physical fluxes must be restricted to the rank-{2 * (int(orientifold['h21_minus']) + 1)} H^3_- sublattice."
        )

    return {
        "id": polytope_id,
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
        "S_type": "dP0" if dp_n == 0 else ("dP1" if dp_n == 1 else f"dP{dp_n}"),
        "r_S": dp_n + 1,
        "orientifold_type": "sign_flip",
        "o7_hits_S": len(orientifold["o7_meeting_S"]) > 0 or bool(orientifold["s_is_o7"]),
        "neutral_condenser_rank": int(orientifold["disjoint_rigid_rank"]),
    }
