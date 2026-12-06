"""Exact necessary-condition calculations for the two scoped routes."""

from fractions import Fraction as Q
from itertools import product
from math import comb

from verdict import REQUIREMENTS, evaluate


def compositions(total, variables):
    if variables == 1:
        if total >= 0:
            yield (total,)
        return
    for first in range(total + 1):
        for rest in compositions(total - first, variables - 1):
            yield (first, *rest)


def cohomology_rank(negative, degree, hypersurface_degree):
    """Koszul H^1 map for s²x^d + st y^d + t² z^d in P¹ × P³.

    A basis of H^1(O(-n)) is s^(-j)t^(-(n-j)), 1 <= j < n.
    Multiply each column by the three monomials and discard exponents
    outside the Cech H^1 basis. The witness supplies a generic rank lower
    bound, and regular-sequence exactness gives the uniform claim in the report.
    """
    d = hypersurface_degree
    pivots = {}
    columns = 0
    for j, monomial in product(
        range(1, negative + 2), compositions(degree - d, 4)
    ):
        columns += 1
        column = {}
        for term, s_power in enumerate((2, 1, 0)):
            target = j - s_power
            if 0 < target < negative:
                powers = list(monomial)
                powers[term] += d
                column[(target, *powers)] = Q(1)
        while column:
            key = min(column)
            coefficient = column[key]
            if key not in pivots:
                pivots[key] = {index: value / coefficient for index, value in column.items()}
                break
            for index, value in pivots[key].items():
                updated = column.get(index, 0) - coefficient * value
                if updated:
                    column[index] = updated
                else:
                    column.pop(index, None)
    target_dimension = (negative - 1) * comb(degree + 3, 3)
    return {
        "columns": columns, "rows": target_dimension, "rank": len(pivots),
        "h0": columns - len(pivots),
    }


def linear(*terms):
    scales, vectors = zip(*terms)
    return tuple(sum(scale * value for scale, value in zip(scales, column))
                 for column in zip(*vectors))


def coefficients(k, s, b):
    combos = {
        "b0": (2, -1, -1), "b1": (1, 0, 0), "b2": (0, 0, 1),
        "c0": (4, -3, -2), "c1": (3, -2, -1), "c2": (2, -2, 0),
        "c3": (1, -2, 1), "c4": (0, -2, 2),
    }
    return {key: linear(*zip(scales, (k, s, b))) for key, scales in combos.items()}


def euler(cube, k, s, b):
    """Wave 25 universal pushforward, with anticanonical c2(B) pairing 24."""
    return (
        12 * 24 + 144 * cube(k, k, k) - 144 * cube(k, k, b)
        + 72 * cube(k, b, b) - 264 * cube(k, k, s) + 162 * cube(k, s, s)
        - 30 * cube(s, s, s) + 156 * cube(k, s, b)
        - 30 * cube(s, s, b) - 60 * cube(s, b, b)
    )


def bundle(n, a):
    """P(O + O(n)) over P², with negative section S and pullback H."""
    k, s, b = (2, 3 + n), (1, 0), (a, n * a)
    coeff = coefficients(k, s, b)

    def cube(*divisors):
        intersection = (0, 1, -n, n * n)
        return sum(
            x * y * z * intersection[i + j + l]
            for (i, x), (j, y), (l, z) in product(*(enumerate(reversed(v)) for v in divisors))
        )

    return {
        "id": f"P2-bundle-n{n}-a{a}", "normal_h": -n, "k_restriction_h": 3 - n,
        "hypercharge_kernel_rank": 0, "flatness_pairing": cube(s, k, b),
        "generated_coefficient_count": sum(x >= 0 and y >= n*x for x, y in coeff.values()),
        "coefficients": coeff, "candidate_chi": euler(cube, k, s, b),
        "m5_arithmetic_genus_section": str(-Q(cube(k, s, s), 2)),
        "m5_arithmetic_genus_pullback": str(-Q(cube(k, (0, 1), (0, 1)), 2)),
    }


def triple_product(a):
    k, s, b = (2, 2, 2), (1, 0, 0), (a, 0, 0)

    def cube(*divisors):
        return sum(x*y*z for (i, x), (j, y), (l, z) in
                   product(*(enumerate(v) for v in divisors)) if len({i, j, l}) == 3)

    coeff = coefficients(k, s, b)
    return {
        "id": f"P1-cubed-a{a}", "normal": [0, 0], "k_restriction": [2, 2],
        "hypercharge_kernel_rank": 0, "flatness_pairing": cube(s, k, b),
        "generated_coefficient_count": sum(min(c) >= 0 for c in coeff.values()),
        "coefficients": coeff, "candidate_chi": euler(cube, k, s, b),
    }


def complete_intersection_fibration(d):
    """Smooth general hypersurface (2,d) in P¹ × P³, S is a fiber."""
    k, s, b = (0, 4-d), (1, 0), (1, 0)

    def cube(*divisors):
        terms = (2, d, 0, 0)
        return sum(
            x * y * z * terms[i + j + l]
            for (i, x), (j, y), (l, z) in
            product(*(enumerate(reversed(v)) for v in divisors))
        )

    coeff = coefficients(k, s, b)
    return {
        "id": f"hypersurface-2-{d}", "normal": 0,
        "k_restriction": f"{4-d} times fiber hyperplane",
        "hypercharge_kernel_rank": {2: 1, 3: 6}[d],
        "flatness_pairing": cube(s, k, b), "coefficients": coeff,
        "c0_cohomology": cohomology_rank(-coeff["c0"][0], coeff["c0"][1], d),
        "candidate_chi_before_obstruction": euler(cube, k, s, b),
    }


def lock_ratios(k, lengths):
    l1, l2, l3, l4, l5, l6 = lengths
    return (Q(k*l1, l4*l5), Q(k*l1, l2*l3),
            Q(k*l6, l3*l4), Q(k*l6, l2*l5))


def bianchi_coefficient(tilde_m, m):
    return -10 * (tilde_m**2 + m**2)


def bbb_margin(charge):
    return 6 - 6*charge


def iia():
    ratios = [(r, charge) for r, charge in product(range(1, 5), repeat=2)]
    surviving = 0
    checked = 0
    for pairs in product(ratios, repeat=3):
        (l1, l6), (l2, l4), (l3, l5) = pairs
        slopes = lock_ratios(1, (l1, l2, l3, l4, l5, l6))
        equal = len(set(slopes)) == 1
        assert equal == (l1 == l6 and l2 == l4 and l3 == l5)
        surviving += equal
        checked += 1
    return {
        "positive_metric_tuples": checked, "locked_tuples": surviving,
        "unlocked_solutions": 0,
        "bianchi": [
            {"m_over_tilde_m": str(r), "gs_j3_over_ReOmega_tilde_m_squared": str(bianchi_coefficient(Q(1), r)),
             "fixed_metric_ratio_squared_multiplier": str(1+r*r)}
            for r in map(Q, ("0", "1/4", "1/2", "1", "2"))
        ],
        "bbb_d9_massless_margins": {str(x): bbb_margin(x) for x in (0, 1, 2, 4)},
        "dgkt": [
            {"N": n**2, "bulk_length_ratio_scaling_factor": str(Q(1, n))}
            for n in (1, 2, 4, 8, 16)
        ],
        "d9_historical": {"lattices": 68, "sign_configurations": 544},
        "track24n_historical": {"closed_eft_flat": 0, "open_flat_lower_bound": 15,
                                "twisted_fixed_tori_uncomputed": 48},
    }


def wall2():
    pairs = [(m, r) for m in (2, 3, 4) for r in range(1, min(m, 10-2*m)+1)]
    return {
        "point_blowup_control": [
            {"m": m, "r": r, "P": 1760-312*m-13*r,
             "flux_charge": str(Q(1170, 1760-312*m-13*r)),
             "denominator": Q(1170, 1760-312*m-13*r).denominator}
            for m, r in pairs
        ],
        "shifted_wu_hrr_identity": "N_D3 = (x*c2 - x*x)/2 - 30*chi(O_Y), for x=G+c2/2",
        "marked_nonvertical_candidates": 0,
        "published_direct_matter_parity_control": {
            "arxiv": "1807.01320v2", "first_top": [33, 43, 38, 44, 39],
            "second_top": [33, 43, 38, 44, 39],
        },
    }


def gate_row(lane, name, scope, **graded):
    return {
        "id": name, "lane": lane, "scope": scope,
        "checks": {key: {"grade": grade, "evidence": evidence}
                   for key in REQUIREMENTS[lane]
                   for grade, evidence in [graded.get(key, (
                       "OPEN", "No construction-bound result for " + key
                   ))]},
    }


def build():
    a = iia()
    rank_one = [{"id": name, "minimum_positive_flatness_pairing": index*degree}
                for name, index, degree in (("P3", 4, 1), ("Q3", 3, 2),
                                            ("cubic-threefold", 2, 3))]
    bundles = [bundle(n, a) for n, a in product((0, 2, 3), (1, 2))]
    split = [triple_product(a) for a in (1, 2)]
    fibrations = [complete_intersection_fibration(d) for d in (2, 3)]
    grades = [
        gate_row("A", "strict-su3-iwasawa-romans-only",
                 "Diagonal left-invariant Iwasawa, strict SU(3), D9 shape-unlocking proposal",
                 d9_obstruction_escape=("FAIL", "I.1: unchanged shape equation forces three unit ratios")),
        gate_row("A", "massive-cy-dgkt-parent",
                 "Original DGKT Calabi–Yau orientifold with flux-only D6 tadpole",
                 massive_background=("PASS", "I.3: DGKT flux-supported parent"),
                 three_generation_sm=("FAIL", "I.3: explicit flux-only example has no D6 SM stacks"),
                 controlled_uplift=("FAIL", "I.4: HKTT inequality within the classical CY ingredient set")),
    ]
    for entry in rank_one:
        grades.append(gate_row("B", entry["id"], "Picard-one Fano with the tau(4,1) GUT top",
                               non_point_blowup_base=("PASS", "II.1: smooth Fano hypersurface or projective space"),
                               wall1_geometry=("FAIL", "II.1: positive b1-b2 non-flat locus")))
    for entry in bundles + split:
        grades.append(gate_row("B", entry["id"], "Specified GUT section/fiber with the tau(4,1) top",
                               non_point_blowup_base=("PASS", "II.2: smooth split projective bundle or product"),
                               three_generation_sm=("FAIL", "II.2: standard breaking has zero massless hypercharge kernel")))
    for entry in fibrations:
        grades.append(gate_row("B", entry["id"], "Smooth general (2,d) hypersurface with fiber GUT divisor",
                               non_point_blowup_base=("PASS", "II.3: smooth ample hypersurface, Picard rank two"),
                               wall1_geometry=("FAIL", "II.3: forced absence of c0 in the proposed top")))
    evidence = {"rows": grades, "fabricated_proxy_spectrum_used": False}
    verdict = evaluate(evidence)
    return {
        "type_iia": a,
        "f_theory": {"rank_one": rank_one, "bundles": bundles, "triple_product": split,
                     "fibrations": fibrations, "wall2": wall2()},
        "evidence": evidence,
        "verdict": verdict,
        "fabricated_proxy_spectrum_used": False,
        "link3_full_pass_claimed": verdict == "LINK3_FULL_PASS",
    }
