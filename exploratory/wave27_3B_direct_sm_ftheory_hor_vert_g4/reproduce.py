"""Exact finite-lattice and restricted stabilization audit. Default writes JSON."""
import argparse
import json
from collections import deque
from fractions import Fraction
from math import gcd, lcm
from pathlib import Path

from sympy import Matrix, QQ, ZZ, factorint, symbols
from sympy.matrices.normalforms import smith_normal_form

from verdict import REQUIRED, grade, score_links

HERE = Path(__file__).resolve().parent


def format_q(value):
    return str(Fraction(value))


def primary_group(gram, divisor):
    """Enumerate the p-primary part of L*/L via projected dual generators."""
    inverse_gram = gram.inv()
    generators = []
    for col in inverse_gram.columnspace():
        scaled = divisor * col
        generators.append(tuple(int(v.p) * pow(int(v.q), -1, divisor) % divisor
                                for v in scaled))
    zero = (0,) * gram.rows
    seen = {zero}
    pending = deque([zero])
    while pending:
        point = pending.popleft()
        for generator in generators:
            new = tuple((a + b) % divisor for a, b in zip(point, generator, strict=True))
            if new not in seen:
                seen.add(new)
                pending.append(new)
    return sorted(seen)


def lattice_audit(row):
    gram = Matrix(row["gram"])
    c2 = Matrix(row["c2"])
    g = Matrix([QQ(value) for value in row["g_vertical"]])
    x = g + c2 / 2
    det = abs(int(gram.det()))
    invariant_factors = [abs(int(v)) for v in smith_normal_form(gram, domain=ZZ).diagonal()]
    exponent = invariant_factors[-1]
    d3 = Fraction(row["euler_fourfold"], 24) - Fraction(g.dot(gram * g), 2)
    assert 3 * c2.dot(gram * c2) - row["euler_fourfold"] == 1440
    assert all((a - b) % 2 == 0 for a, b in zip(gram.diagonal(), gram * c2, strict=True))
    assert gram.is_symmetric() and all(v.q == 1 for v in gram * x)
    assert row["indices"] == [g.dot(gram * Matrix(v)) for v in row["matter_probes"]]
    assert all(v.q == 1 for v in (x.dot(gram * Matrix(v)) for v in row["matter_probes"]))
    assert all(probe["gauge_disjoint"] and probe["restriction_rational_vertical_vanishes"]
               for probe in row["m5"].values())

    def characteristic(v):
        return v.dot(gram * (v - c2))

    primary = {}
    for prime, power in factorint(det).items():
        p = int(prime)
        divisor = p ** int(factorint(exponent).get(p, 0))
        # The CRT idempotent projects x onto its p-primary discriminant component.
        index = exponent // divisor
        projected = (index * pow(index, -1, divisor) * x).applyfunc(lambda v: v % 1)
        classes = primary_group(gram, divisor)
        assert len(classes) == p ** power
        allowable = []
        incompatible = []
        for point in classes:
            v = Matrix(point) / divisor
            if characteristic(v) % 2 == 0:
                allowable.append(point)
                residue = x.dot(gram * v) % 1
                if residue:
                    incompatible.append((point, residue))
        primary[str(p)] = {
            "group_size": len(classes),
            "primary_invariant_factors": [p ** int(factorint(d).get(p, 0))
                                          for d in invariant_factors if d % p == 0],
            "x_class_order": lcm(*(int(v.q) for v in projected)),
            "x_primary_coordinates_mod_z": list(map(format_q, projected)),
            "x_self_pairing_mod_z": format_q(projected.dot(gram * projected) % 1),
            "x_characteristic_defect_mod_2": format_q(characteristic(projected) % 2),
            "wu_isotropic_elements_including_zero": len(allowable),
            "isotropic_elements_with_nonintegral_x_pairing": len(incompatible),
            "first_incompatible_isotropic_class": None if not incompatible else {
                "numerators": list(incompatible[0][0]),
                "denominator": divisor,
                "pairing_mod_z": format_q(incompatible[0][1]),
            },
        }

    order = lcm(*(int(v.q) for v in x))
    doubled_order = order // gcd(order, 2)
    assert characteristic(x) == -2 * (d3 + 60)
    frac_d3 = d3 % 1
    assert d3 > 0 and frac_d3
    return {
        "top": row["top"], "classes": row["classes"], "indices": row["indices"],
        "euler_fourfold": row["euler_fourfold"],
        "rank": gram.rows, "discriminant": det, "invariant_factors": invariant_factors,
        "d3_vertical": format_q(d3),
        "g_vertical_squared": format_q(g.dot(gram * g)),
        "wu_defect_vertical": format_q(characteristic(x)),
        "x_order": order, "2x_order": doubled_order,
        "x_in_dual": True, "x_integral_on_every_wu_compatible_saturation":
            all(not piece["isotropic_elements_with_nonintegral_x_pairing"]
                for piece in primary.values()),
        "half_integral_total_complement_excluded": det % doubled_order**2 != 0,
        "primary_discriminant": primary,
        "charge_correction_fraction_mod_one": format_q(frac_d3),
        "minimum_charge_if_self_dual": format_q(frac_d3),
        "maximum_charge": format_q(d3),
        "allowed_charge_addends_if_self_dual":
            [format_q(d3 - n) for n in range(int(d3) + 1)],
        "m5": row["m5"],
    }


def stabilization(bases):
    """Audit the exact phase-invariance of the exceptional-only potential."""
    data = []
    for base in bases:
        n = base["picard"]
        bulk_phase, *exceptional_phases = symbols(f"theta0:{n}")
        # Every monomial W_i * conjugate(W_j) carries q_i - q_j.
        # Plus the wrapped M5 charges, include the constant term with q=0.
        charges = [Matrix.zeros(n, 1)] + list(Matrix.eye(n).columnspace())[1:]
        phase_differences = [(a - b).dot(Matrix([bulk_phase, *exceptional_phases]))
                             for a in charges for b in charges]
        rank = Matrix.hstack(*charges).rank()
        assert all(phase.diff(bulk_phase) == 0 for phase in phase_differences)
        assert all(item["vertical_index"] == 1 for item in base["exceptional"])
        k = base["c1_cubed"]
        euler_x = 2 * (base["euler_base"] - base["c1_c2"] - 2 * k)
        d3_f11 = 12 + Fraction(5 * k, 8) - Fraction(45, 2 * k)
        data.append({
            "picard": n, "exceptional_exponentials": n - 1,
            "ungauged_flat_axion_lower_bound": n - rank,
            "real_hessian_dimension_kahler": 2 * n,
            "exact_null_direction": "theta_H",
            "positive_full_real_hessian_possible_in_truncation": rank == n,
            "bulk_kklt_ads_possible_in_truncation": False,
            "realized_controlled_saxion_stationary_point": None,
            "t_min_condition": "min(e1,t-e1)>1" if n == 2 else "min(e1,e2,t-e1-e2)>1",
            "smooth_generic_cover_euler": euler_x,
            "sen_limit_combination_generic_cover": euler_x + 4 * k,
            "actual_top_xi": None,
            "f11_euler_fourfold": 288 + 15 * k,
            "f11_vertical_nd3": format_q(d3_f11),
        })
    return data


def results():
    raw = json.loads((HERE / "predecessor_input.json").read_text())
    lattice = [lattice_audit(row) for row in raw["rows"]]
    vacua = stabilization(raw["bases"])
    two_point = [{**row, "joining_line_degree": -row["degrees"][0]
                  - (1 if row["top"] == 31 else 2) * row["degrees"][1]}
                 for row in raw["two_point_exclusions"]]
    blockers = {
        "half_integral_complement_veto":
            all(row["half_integral_total_complement_excluded"] for row in lattice),
        "bulk_axion_flatness": all(not row["positive_full_real_hessian_possible_in_truncation"]
                                 for row in vacua),
        "two_point_nef_lift_veto":
            len(two_point) == 10 and all(r["walls"] and r["joining_line_degree"] < 0
                                         and [1, 1, 1] in r["walls"] for r in two_point),
    }
    candidates = {
        "one_point_half_integral_total_complement": {
            **dict.fromkeys(REQUIRED, "OPEN"), "shifted_integral_marked_flux": "FAIL",
            "positive_full_canonical_real_hessian": "FAIL",
        },
        "one_point_fractional_glue_exceptional_only": {
            **dict.fromkeys(REQUIRED, "OPEN"), "positive_full_canonical_real_hessian": "FAIL",
        },
        "two_point_nef_pullback_parity": {
            **dict.fromkeys(REQUIRED, "OPEN"), "smooth_direct_sm_geometry": "FAIL",
            "positive_full_canonical_real_hessian": "FAIL",
        },
    }
    status = grade(candidates, blockers)
    factor = (43 / 7) * (10.75 / 106.75)**(1 / 3)
    return {
        "verdict": status, "scoped_obstructions": blockers, "candidate_gates": candidates,
        "gluing": lattice, "stabilization": vacua, "two_point_nef_checks": two_point,
        "uplift": {"throat_or_other_uplift_certificate": None,
                   "available_physical_d3_budget": None},
        "vectorlike_higgs": {"predecessor_conditional_pair_range": [0, 85],
                             "same_flux_pair_count": None},
        "dark_radiation": {
            "candidate_delta_neff": None, "threshold": "0.17",
            "illustration_g_star_reheat": "106.75",
            "max_hidden_to_visible_width_ratio_at_illustrative_g_star":
                round(0.17 / factor, 8),
            "delta_neff_at_illustrative_g_star_single_bulk_axion_z_equals_1":
                round(factor / 2, 8),
        },
        "link_1": "AUTHORIZED" if score_links(status) else "WITHHELD",
        "link_4": "AUTHORIZED" if score_links(status) else "WITHHELD",
        "fabricated_proxy_spectrum_used": False,
        "tracked_cloud_runs": 0, "remote_spend_usd": 0,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    output = HERE / "results.json"
    content = json.dumps(results(), indent=2, sort_keys=True, allow_nan=False) + "\n"
    if args.check:
        if output.read_text() != content:
            raise SystemExit("Audit output does not match")
        print("Exact audit replay and verdict match")
    else:
        output.write_text(content)


if __name__ == "__main__":
    main()
