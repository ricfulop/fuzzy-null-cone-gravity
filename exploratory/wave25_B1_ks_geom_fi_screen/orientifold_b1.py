"""Exact single-parity h^{1,1}_- = 0 toric orientifold & Mukai-FI screen for Lane B1.

Enumerates all 15 nontrivial mod-2 parity vectors t in F_2^4 minus {0}, corresponding to
single-coordinate sign-flip involutions x_k -> -x_k (Carta-Mininno-Shukla-Valandro /
Moritz 2305.06363). Checks:
  1. O7 divisor set O7(t) = {i in active : v_i == t mod 2} and pairwise O7 disjointness on X.
  2. O5-avoidance (no active 2-cone {i,j} with v_i + v_j == t mod 2 meeting X).
  3. Exact O3 fixed-point count from 3-cones {i,j,l} with i,j,l not in O7 and v_i+v_j+v_l == t mod 2.
  4. Exact Lefschetz D3-tadpole identity: N_O3 + sum_{i in O7} chi_top(D_i) == 2*(2 + h11 + h21).
  5. Invariant CY monomial existence (<m, t> == 1 mod 2 in Delta).
  6. Lean-certified h^{1,1}_- = 0 Mukai-parity FI gate on the target del Pezzo surface S.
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
    """Screen all 15 nonzero F_2^4 single-parity orientifolds on the certified FRST."""
    pbits = {i: parity_bits(P.points[i]) for i in P.active}
    # Precompute 2-cones and 3-cones of the fan
    cones2: set[tuple[int, int]] = set()
    cones3: set[tuple[int, int, int]] = set()
    for cone in ring.cones:
        for e in combinations(cone, 2):
            cones2.add(tuple(sorted(e)))
        for f in combinations(cone, 3):
            cones3.add(tuple(sorted(f)))

    # Precompute which 2-cones meet X (have some k with kappa(i,j,k) != 0)
    cones2_meet_X: set[tuple[int, int]] = set()
    for i, j in cones2:
        nbrs = set(ring.link.get(frozenset((i, j)), set())) | {i, j}
        if any(ring.kappa(i, j, k) != 0 for k in nbrs):
            cones2_meet_X.add((i, j))

    # Precompute 3-cone triple intersections
    cones3_kappa: dict[tuple[int, int, int], Fraction] = {}
    for tri in cones3:
        kv = ring.kappa(*tri)
        if kv != 0:
            cones3_kappa[tri] = kv

    target_lefschetz = 2 * (2 + P.h11 + P.h21)
    L_budget = Fraction(2 + P.h11 + P.h21, 2)
    disjoint_rigids = sorted(set(P.pure_rigid) - meet_S - {target_ray})
    d_rig = class_rank(P.active, P.points, disjoint_rigids)

    results = []
    for mask in range(1, 16):
        t = ((mask >> 0) & 1, (mask >> 1) & 1, (mask >> 2) & 1, (mask >> 3) & 1)
        o7 = sorted(i for i in P.active if pbits[i] == t)
        if not o7:
            continue
        o7_set = set(o7)

        # Check invariant CY monomials: <m, t> == 1 mod 2
        odd_monomials = sum(1 for m in P.dual if (dot(m, t) & 1) == 1)
        if odd_monomials == 0:
            continue

        # Check pairwise O7 intersection on X
        o7_intersections = [
            (i, j) for (i, j) in cones2_meet_X if i in o7_set and j in o7_set
        ]

        # Check O5 curves on X: 2-cone {i,j} meeting X with i,j not in O7 and v_i + v_j == t mod 2
        o5_curves = [
            (i, j)
            for (i, j) in cones2_meet_X
            if i not in o7_set and j not in o7_set and xor_bits(pbits[i], pbits[j]) == t
        ]

        # Exact O3 count on fixed 3-cones not touching O7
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
        lefschetz_exact = (
            lefschetz_sum == target_lefschetz
            and o3_total.denominator == 1
            and o3_total >= 0
            and sum_chi_o7.denominator == 1
        )

        # Target surface S orientation & FI admissibility
        s_is_o7 = target_ray in o7_set
        o7_meeting_s = sorted(i for i in o7 if i in meet_S)
        o_plane_intersects_s = s_is_o7 or (len(o7_meeting_s) > 0) or (o3_on_S != 0)
        mukai = evaluate_mukai_fi_gate(dp_n, o_plane_intersects_s)

        # Tag condensers
        so8_condensers = [k for k in disjoint_rigids if k in o7_set]
        e3_condensers = [k for k in disjoint_rigids if k not in o7_set]

        smooth_o3_o7 = (len(o5_curves) == 0) and (len(o7_intersections) == 0) and lefschetz_exact
        g3_pass = (
            smooth_o3_o7
            and (not s_is_o7)
            and bool(mukai["fi_admissible"])
            and (d_rig == P.h11 - (dp_n + 1))
        )

        results.append(
            {
                "parity_t": list(t),
                "o7_rays": o7,
                "o7_count": len(o7),
                "o7_disjoint_on_X": len(o7_intersections) == 0,
                "o7_intersections_count": len(o7_intersections),
                "o5_curves_count": len(o5_curves),
                "odd_monomials_in_Delta": odd_monomials,
                "sum_chi_O7": int(sum_chi_o7) if sum_chi_o7.denominator == 1 else str(sum_chi_o7),
                "N_O3": int(o3_total) if o3_total.denominator == 1 else str(o3_total),
                "o3_cones_count": o3_cones_count,
                "lefschetz_target": target_lefschetz,
                "lefschetz_exact": lefschetz_exact,
                "L_budget": str(L_budget),
                "L_budget_float": float(L_budget),
                "s_is_o7": s_is_o7,
                "o7_meeting_S": o7_meeting_s,
                "o3_on_S": int(o3_on_S) if o3_on_S.denominator == 1 else str(o3_on_S),
                "mukai_fi": mukai,
                "disjoint_rigid_rank": d_rig,
                "so8_condenser_count": len(so8_condensers),
                "e3_condenser_count": len(e3_condensers),
                "smooth_o3_o7": smooth_o3_o7,
                "g3_pass": g3_pass,
            }
        )
    return results
