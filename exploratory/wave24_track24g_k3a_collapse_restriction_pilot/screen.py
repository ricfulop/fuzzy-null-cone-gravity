"""Replay the frozen physical phases and inventory all toric prime marks."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json

from geometry import (charge_rank, cone_wall_data, contraction, dot, lattice_invariants,
                      nonsplit_map, restriction, restriction_forms, triple_intersections,
                      verify_wall_degrees)
from inputs import Ancillary, read_mmns
from verdict import phase


DKMMR = (
    ("D1", "5-113-4627-main", 113, 5),
    ("D1", "5-113-4627-alternative", 113, 5),
    ("D2", "7-51-13590", 51, 7),
    ("D3", "5-81-3213", 81, 5),
    ("D4", "4-214-647", 214, 4),
)


def label_hash(value):
    return sha256(json.dumps(value, separators=(",", ":"), allow_nan=False).encode()).hexdigest()


def parity(point):
    return sum((x % 2) << i for i, x in enumerate(point))


def parity_span(generators):
    span = {0}
    for vector in generators:
        span |= {i ^ vector for i in span}
    return span


def sign_flip_candidates(points, dual, active, split, support, cones, walls, so8, expected_o7, t_seed):
    """Fixed divisors and ordinary O3s in the toric smooth-active strata."""
    candidates = []
    parities = [parity(v) for v in points]
    for t in (range(1, 16) if t_seed is None else [t_seed]):
        # The torus log-volume form is invariant. The residue three-form
        # is odd when the Laurent anticanonical polynomial is odd.
        def allowed(m):
            return (parity(m) & t).bit_count() % 2 == 1

        o7_rays = [i for i in active if parities[i] == t]
        if not set(so8) <= set(o7_rays):
            continue
        if expected_o7 is not None and set(o7_rays) != set(expected_o7):
            continue
        fixed_edges = set()
        for a, b, c in walls:
            for i, j in ((a, b), (a, c), (b, c)):
                if t not in (parities[i], parities[j]) and t == parities[i] ^ parities[j]:
                    fixed_edges.add((i, j))
        edge_components = []
        for edge in sorted(fixed_edges):
            common = support[edge[0]] & support[edge[1]]
            if not any(allowed(dual[j]) for j in common):
                edge_components.append(edge)
        o3 = []
        missing_o3_walls = []
        for wall in walls:
            if set(wall).intersection(o7_rays) or any(pair in fixed_edges for pair in combinations(wall, 2)):
                continue
            if t not in parity_span(parities[i] for i in wall):
                continue
            common = sorted((dual[j] for j in set.intersection(*(support[i] for i in wall))))
            if len(common) < 2:
                continue
            indices = [i for i, m in enumerate(common) if allowed(m)]
            if not indices:
                missing_o3_walls.append(wall)
            elif len(indices) > 1:
                o3.append([*wall, indices[-1]-indices[0]])
        covered_wall_points = {tuple(row[:3]) for row in o3}
        unresolved_fixed_endpoints = []
        for cone in cones:
            if set(cone).intersection(o7_rays) or any(pair in fixed_edges for pair in combinations(cone, 2)):
                continue
            if any(face in covered_wall_points for face in combinations(cone, 3)):
                continue
            common = set.intersection(*(support[i] for i in cone))
            if not any(allowed(dual[j]) for j in common):
                unresolved_fixed_endpoints.append(cone)
        swaps = []
        for i in split:
            edge = sorted(dual[j] for j in support[i])
            step = tuple(b-a for a, b in zip(edge[0], edge[1]))
            if (parity(step) & t).bit_count() % 2:
                swaps.append(i)
        candidates.append({"sign_class_bits": t, "o7_rays": o7_rays,
                           "contained_candidate_edges": edge_components,
                           "ordinary_o3": o3, "o3_walls_without_odd_monomials": missing_o3_walls,
                           "unresolved_fixed_ambient_endpoints": unresolved_fixed_endpoints,
                           "split_rays_with_odd_local_edge_parameter": swaps})
    return candidates


def point_rows(points):
    return [tuple(int(x) for x in row) for row in points]


def records(anc, table):
    for slot, name, h11, h21 in DKMMR:
        points = point_rows(anc.table(name, "points"))
        dual = point_rows(anc.table(name, "dual_points"))
        heights = anc.table(name, "corrected_heights", Fraction)[0]
        support = anc.table(name, "kklt_basis")[0]
        coxeter = anc.table(name, "target_volumes", Fraction)[0]
        potent = anc.table(name, "potent_rays")
        bulk_proxy = min(dot(heights, ray[:len(heights)]) for ray in potent) if potent else None
        yield {
            "slot": slot, "record": name, "phase": "corrected",
            "h11": h11, "h21": h21, "points": points, "dual": dual, "heights": heights,
            "op": support, "so8": [i for i, c in zip(support, coxeter, strict=True) if c == 6],
            "t": parity(points[1]) if slot == "D1" else None,
            "M": anc.table(name, "M_vec")[0], "K": anc.table(name, "K_vec")[0],
            "gv_count": sum(map(len, anc.table(name, "dual_curves_gv"))),
            "mirror_cones": [row[1:] for row in anc.table(name, "dual_simplices")],
            "bulk_proxy_original_vacuum": str(bulk_proxy) if bulk_proxy is not None else None,
        }
    for slot, names in (("M1", ("aule",)), ("M2", ("orome",)),
                        ("M3", ("manwe", "lorien", "tulkas"))):
        for name in names:
            row = table.loc[table["name"] == name].iloc[0]
            for state in ("AdS", "dS"):
                support = [int(i) for i in row[f"pure rigids {state}"]]
                o7 = [int(i) for i in row["O7s"]]
                yield {
                    "slot": slot, "record": name, "phase": state, "h11": int(row["h11"]),
                    "h21": int(row["h21"]), "points": point_rows(row["points"]),
                    "dual": point_rows(row["dual points"]), "heights": row[f"heights {state}"],
                    "op": support, "so8": sorted(set(o7) & set(support)), "t": None,
                    "o7_ref": o7,
                    # O3 orbit triples index the zero-based non-origin ray
                    # list. O7 entries already index the origin-inclusive list.
                    "o3_ref": sorted([sorted(i+1 for i in a[:3])+[a[3]] for a in row["O3s"]]),
                    "M": row["M vector"], "K": row["K vector"], "gv_count": len(row["mirror GVs"]),
                    "bulk_proxy_published": float(row["smallest potent curve volume"]),
                    "mirror_heights": row["mirror heights"], "basis_transformation": row["basis transformation"],
                    "physical_polyID": int(row["polyID"]), "model_id": int(row["modelID"]),
                }


def evaluate(data):
    points, dual = data["points"], data["dual"]
    h11, h21 = data["h11"], data["h21"]
    record = {k: data[k] for k in ("slot", "record", "phase", "h11", "h21",
                                   "M", "K", "gv_count")}
    record["slot_phase"] = "/".join(str(data[k]) for k in ("record", "phase"))
    record["scope"] = "prime toric marks in this source phase"
    record["coverage_grade"] = "OPEN"
    record["marks"] = []
    record["aliases"] = []
    record["charge_margin"] = {
        "convention": "quotient D3 units",
        "source_assumption": "locally cancelled O7/D7, zero background brane gauge flux",
        "L_reference": str(Fraction(2+h11+h21, 2)),
        "Q_flux_reference": str(-Fraction(dot(data["M"], data["K"]), 2)),
        "mobile_reference_before_uplift_and_quiver": str(Fraction(2+h11+h21+dot(data["M"], data["K"]), 2)),
        "fractional_flavor_signed_interval": None,
        "missing": "local orientifold-equivariant brane charges, flavor bundles and flux parity lattice",
    }
    record["periods"] = {
        "mirror_frame": "published mirror input basis and flux vectors",
        "mirror_phase_input": "simplices" if "mirror_cones" in data else "heights + basis transformation",
        "gv_rows_available": data["gv_count"], "period_lattice_with_quiver": None,
        "missing": "validated same-phase finite period domain and parity shifts for a candidate",
    }
    # DKMMR heights stop after the CY-active rays. MMNS releases complete lift
    # vectors. Use the complete phase when supplied, including empty divisors.
    full_lift = len(data["heights"]) == len(points)
    try:
        if full_lift:
            try:
                lift = cone_wall_data(points, dual, data["heights"], keep_facet_points=True)
            except ValueError as full_error:
                record["omitted_facet_interior_lift_detail"] = str(full_error)
                lift = cone_wall_data(points, dual, data["heights"])
                full_lift = False
        else:
            lift = cone_wall_data(points, dual, data["heights"])
        cones, walls, ample, support, active, split, computed_h11 = lift
    except ValueError as err:
        record["missing"] = str(err)
        record["phase_verdict"] = phase([], "OPEN")
        return record
    _, mirror_active, mirror_split, computed_h21 = lattice_invariants(dual, points)
    if (computed_h11, computed_h21) != (h11, h21):
        raise ValueError(f"Hodge reconstruction mismatch in {record['slot_phase']}")
    record["favorability"] = {"physical": not split, "mirror": not mirror_split,
                              "split_rays": split, "mirror_split_rays": mirror_split}
    if split or mirror_split:
        record["coverage_grade"] = "PASS"
        record["eligibility_certificate"] = "The strict two-favorability seed filter fails on the pinned polytope."
    record["physical_polytope_hash"] = label_hash(sorted(points))
    record["fan_hash"] = label_hash(sorted(sorted(points[i] for i in cone) for cone in cones))
    record["fan"] = {"cone_count": len(cones), "walls": len(walls), "active_rays": len(active),
                     "full_height_input": full_lift,
                     "strict_rational_lower_support": True}
    tensor = triple_intersections(points, support, walls, active)
    record["fan"]["intersection_count"] = len(tensor)
    record["fan"]["walls_cross_checked_in_ambient_Chow_ring"] = verify_wall_degrees(points, walls, tensor)
    forms = restriction_forms(tensor)
    signs = sign_flip_candidates(points, dual, active, split, support, cones, walls,
                                 data["so8"], data.get("o7_ref"), data["t"])
    for candidate in signs:
        euler = {str(i): forms[i].get((i, i), 0)
                 + sum(v for (a, b), v in forms[i].items() if a != b)
                 for i in candidate["o7_rays"]}
        points_count = sum(row[-1] for row in candidate["ordinary_o3"])
        candidate["o7_euler_from_CY_Chern_class"] = euler
        candidate["ordinary_o3_count"] = points_count
        candidate["curvature_from_these_strata_quotient"] = str(Fraction(sum(euler.values()) + points_count, 4))
        candidate["complete_smooth_fixed_locus_match"] = (
            not any(candidate[k] for k in ("contained_candidate_edges", "o3_walls_without_odd_monomials",
                                           "unresolved_fixed_ambient_endpoints",
                                           "split_rays_with_odd_local_edge_parameter"))
            and sum(euler.values()) + points_count == 2*(2+h11+h21))
        if "o3_ref" in data:
            got = {tuple(row) for row in candidate["ordinary_o3"]}
            expected = {tuple(row) for row in data["o3_ref"]}
            candidate["o3_reference_comparison"] = {"missing": sorted(expected-got),
                                                    "extra": sorted(got-expected)}
    record["orientifold"] = {"candidate_torus_classes": signs,
                            "source_o7_support": data.get("o7_ref"),
                            "all_toric_class_restrictions_are_even": True,
                            "local_fractional_brane_category": None}
    record["stabilization"] = {"published_e3_count": len(set(data["op"]) - set(data["so8"])),
                               "published_so8_count": len(data["so8"]),
                               "published_charge_rank_before_quiver": charge_rank(points, active, data["op"]),
                               "published_bulk_proxy": data.get("bulk_proxy_published"),
                               "DKMMR_exact_minimum_potent_curve_original_lift": data.get("bulk_proxy_original_vacuum"),
                               "op_rays": sorted(set(data["op"])),
                               "so8_rays": sorted(data["so8"]),
                               "classification_scope": "source E3 entries (including paired terms when present) and SO(8) support, before the visible-sector zero-mode check"}
    for ray in active:
        form = forms[ray]
        r, minor = restriction(form)
        meeting = {ray} | {j for pair, val in form.items() if val for j in pair}
        disjoint = sorted(set(data["op"]) - meeting)
        supply = charge_rank(points, active, disjoint)
        cubic = form.get((ray, ray), 0)
        wall = contraction(form, ray, ample) if r == 1 and ray not in split else None
        local = None
        p2_map = None
        if wall is not None:
            wall["H_representative"] = [[i, str(ample[i])] for i in active if i in ample]
            wall["K_S_squared"] = cubic
            wall["c2_S"] = cubic + sum(v for (i, j), v in form.items() if i != j)
            if cubic == 9 and wall["c2_S"] == 3:
                p2_map = {}
                for i in active:
                    numerator = form.get(tuple(sorted((i, ray))), 0)
                    value = Fraction(numerator, -3)
                    if value.denominator != 1:
                        raise ValueError(f"Nonintegral degree on P2 ray {ray}")
                    if value:
                        p2_map[str(i)] = int(value)
                local = {"geometric_type": "P2 contraction, local C3/mu3",
                         "even_line_generator": "H, K_S=-3H",
                         "coordinate_eigenvalues_on_C3": {
                             str(c["sign_class_bits"]): ([-1, -1, -1] if ray in c["o7_rays"]
                                                         else [-1, 1, 1]) for c in signs},
                         "fractional_node_characters": [0, 1, 2],
                         "category": "mu3-equivariant local D-brane category, with three McKay arrows i to i+1",
                         "missing": "orientifold Chan–Paton signs, duality twist, and compact flavor configuration"}
        all_primes_rank = charge_rank(points, active, set(active)-meeting)
        record["marks"].append({
            "ray": ray, "split_components": split.get(ray, 1),
            "orientifold_contraction": {"wall": wall, "local_orbifold": local,
                "missing": "local equivariant fractional-brane category" if wall else
                "admissible point-contraction and local equivariant fractional-brane category"},
            "restriction": {"integral_pairing": [[i, j, v] for (i, j), v in sorted(form.items())],
                "gram_rank": r, "minor": minor, "S_cubed": cubic,
                "rank_one_map_coefficients_in_K_S": nonsplit_map(form, ray) if r == 1 and ray not in split else None,
                "primitive_P2_line_map": p2_map,
                "scope": "restricts toric divisor classes; exact numerical rank on smooth irreducible S by Hodge index",
                "missing": "local Picard saturation, named flavor D7 restrictions and any split-component maps"},
            "stabilization": {"disjoint_published_operators": disjoint, "rank_upper_bound": supply,
                "all_disjoint_prime_class_rank": all_primes_rank,
                "rank_deficit_against_h11_minus_one": max(0, h11-1-supply),
                "missing": "quiver gauge quotient, spin and B-field on new branes, Ext, and an admissible D-term"},
            "grades": {
                "orientifold_contraction": "OPEN" if not split and not mirror_split else "FAIL",
                "restriction": "CERTIFIED_OBSTRUCTION" if r >= 2 and ray not in split else "OPEN",
                "stabilization": "OPEN",
                "charge_margin": "PROVISIONAL",
                "data_readiness": "OPEN",
            },
        })
    record["rank_histogram"] = dict(sorted(Counter(x["restriction"]["gram_rank"] for x in record["marks"]).items()))
    record["phase_verdict"] = phase([x["grades"] for x in record["marks"]], record["coverage_grade"])
    return record
