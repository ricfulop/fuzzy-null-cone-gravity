"""Recompute exact geometric, spectral, and obstruction data for the pinned pair."""

from fractions import Fraction
from itertools import combinations, product

import sympy as sp

from geometry import (
    B, C, CIRCULANT, P, VARIABLES, analyze_spectrum, equivariance_checks,
    minor_check, monomials, rotated, stability_checks, surjectivity_checks, weight,
)
from verdict import verdict


# Charges and characters from Eqs. (5.40)–(5.41), in additive notation.
FAMILIES = {
    "Q": (2, 1), "e": (2, 0), "u": (2, 2),
    "d": (0, 2), "L": (0, 0), "N": (1, 0),
}
VECTOR = {"H_u": (1, 0), "H_d": (2, 0), "D": (1, 1), "D_bar": (2, 2)}
B_MINUS_L = {"Q": 1, "e": 3, "u": -1, "d": -1, "L": -3, "N": 3, "H_u": 0, "H_d": 0}
OPERATORS = {
    "LLe": ("L", "L", "e"), "QLd": ("Q", "L", "d"), "udd": ("u", "d", "d"),
    "LH_u": ("L", "H_u"), "QQQL": ("Q", "Q", "Q", "L"),
    "uude": ("u", "u", "d", "e"), "uddN": ("u", "d", "d", "N"),
}


def invariant_count():
    remaining = {m for m in monomials((3, 3)) + ((3, 0, 0, 3, 0, 0),)
                 if weight(m) == 0}
    orbits = 0
    while remaining:
        m = min(remaining)
        remaining.difference_update((m, rotated(m), rotated(rotated(m))))
        orbits += 1
    return orbits


def integral(chern, j, k):
    polynomial = sp.Poly(chern, j, k)
    return int(3 * (polynomial.coeff_monomial(j**2*k) + polynomial.coeff_monomial(j*k**2)))


def chern_data():
    j, k, u = sp.symbols("j k u")

    def coefficients(numerator, denominator):
        series = sp.series(numerator / denominator, u, 0, 4).removeO().expand()
        assert series.coeff(u, 1) == 0
        return series.coeff(u, 2), series.coeff(u, 3)

    tangent = coefficients((1 + j*u)**3 * (1 + k*u)**3, 1 + 3*(j+k)*u)
    bundle = coefficients(
        sp.prod(1 + (a*j+b*k)*u for a, b in B), sp.prod(1 + (a*j+b*k)*u for a, b in C),
    )
    quotient_degree = 9
    downstairs_basis = (j+k, 3*j)
    chern = {}
    for key, (c2, c3) in (("tangent", tangent), ("visible", bundle), ("hidden", bundle)):
        cover = [integral(c2*h, j, k) for h in (j, k)]
        descent = [Fraction(integral(c2*h, j, k), quotient_degree) for h in downstairs_basis]
        assert all(value.denominator == 1 for value in descent)
        chern[key] = {
            "c2_cover_pairings": cover,
            "c2_quotient_pairings": list(map(int, descent)),
            "c3_cover_degree": integral(c3, j, k),
        }
    return chern


def phase_add(left, right, sign):
    return tuple((a + sign*b) % 3 for a, b in zip(left, right))


def unbroken_roots():
    weights = [(1, 1)] * 3 + [(1, 0)] * 2
    signs = list(product((-1, 1), repeat=2))
    return sum(
        phase_add(tuple(a*si for a in weights[i]), weights[j], sj) == (0, 0)
        for i, j in combinations(range(5), 2) for si, sj in signs
    )


def projections(spectrum):
    def invariants(wilson, cohomology):
        return {field: cohomology[f"{(-a)%3}{(-b)%3}"] for field, (a, b) in wilson.items()}

    families = dict.fromkeys(spectrum["wedge2_H1_characters"], 3)
    k_y = 2 * (3 * Fraction(1, 3)**2 + 2 * Fraction(1, 2)**2)
    return {
        "H1_V_characters": families,
        "families": invariants(FAMILIES, families),
        "H1_wedge2_V_Wilson_invariants": invariants(VECTOR, spectrum["wedge2_H1_characters"]),
        "hypercharge_level": str(k_y),
        "root_count": unbroken_roots(),
        "rank": 5,
        "extra_massless_U1": 1,
        "lethal_chiral_SM_exotics": 0,
    }


def results():
    minors = minor_check()
    spectrum = analyze_spectrum()
    slopes = stability_checks()
    charts = surjectivity_checks()
    c = chern_data()
    projected = projections(spectrum)
    parameters = invariant_count()
    h11 = 2
    euler = c["tangent"]["c3_cover_degree"] // 9
    h21 = h11 - euler // 2
    h1_cover = spectrum["H0_C"] - spectrum["H0_f_rank"]
    index_quotient = Fraction(c["visible"]["c3_cover_degree"], 18)
    brane = [x-y-z for x, y, z in zip(
        c["tangent"]["c2_quotient_pairings"],
        c["visible"]["c2_quotient_pairings"],
        c["hidden"]["c2_quotient_pairings"],
    )]
    assert index_quotient == -3 and h1_cover == 27
    assert parameters - 1 == h21
    assert all(x for by_size in minors for x in by_size)
    assert equivariance_checks() and len(charts) == 9
    assert len(slopes) == 39 and all(r["columns"] == r["map_rank"] for r in slopes)
    assert brane == [0, 0] and unbroken_roots() == 8
    assert CIRCULANT[0] == 1 and sum(CIRCULANT) != 0
    assert projected["H1_wedge2_V_Wilson_invariants"] == dict.fromkeys(VECTOR, 0)
    hidden_vector_matter = spectrum["wedge2_H1_characters"]["00"]
    grades = {
        "low_h11_free_smooth_quotient": "pass",
        "visible_structure_and_gauge": "fail",
        "visible_chirality_higgs_exotics": "fail",
        "proton_safety": "unverified",
        "bianchi_integral_effective": "pass",
        "common_interior_slope": "pass",
        "atiyah_full": "fail",
        "phase_full_rank": "unverified",
        "controlled_stationary_point": "unverified",
        "full_real_mass_hessian": "unverified",
    }
    return {
        "track": "W26-3B3",
        "verdict": verdict(grades),
        "grades": grades,
        "geometry": {
            "pin_polynomial": str(P),
            "variables": list(map(str, VARIABLES)),
            "cover_circulant": list(CIRCULANT),
            "minors_by_size": minors,
            "nonidentity_fixed_point_incidences_excluded": 8*9,
            "distinct_fixed_points_excluded": 4*9,
            "quotient_hodge": [h11, h21],
            "quotient_euler": euler,
            "invariant_polynomials": parameters,
            "map_surjective_charts": [list(chart) for chart in charts],
            "rational_groebner_charts": 3,
        },
        "pair": {
            "visible": "Eq. (5.27) SU(4) monad on the pinned bicubic with Eq. (5.36)–(5.37) Wilson line",
            "hidden": "Same descended SU(4) monad in the second E8, with trivial hidden Wilson line",
            "chern": c,
            "quotient_visible_index": int(index_quotient),
            "H2_quotient_torsion_order": 1,
            "picard_free_pullback_index": 3,
            "five_brane_class_quotient_pairings": brane,
            "slope_ratio_open_interval": ["3/4", "4/3"],
            "slope_map_tests": slopes,
            "atiyah_rank_visible": 0,
            "atiyah_rank_hidden": 0,
            "atiyah_rank_combined": 0,
            "atiyah_tangent_dimension": h21,
        },
        "visible": {
            **spectrum, **projected,
            "h1_V_cover": h1_cover, "h2_V_cover": 0, "h1_V_quotient": 3, "h2_V_quotient": 0,
            "higgs_pairs": 0,
            "operators_B_minus_L_charge_times_three": {
                name: sum(B_MINUS_L[field] for field in fields)
                for name, fields in OPERATORS.items()
            },
        },
        "hidden": {
            "algebra": "D5", "chiral_16": 3, "vector_10": hidden_vector_matter,
            "one_loop_b0": 3*8 - 3*2 - hidden_vector_matter,
            "pure_SYM": False,
        },
        "moduli": {
            "ST_axions": h11+1, "gauged_ST_axions": 0, "required_nonzero_terms": h11+2,
            "calibrated_full_superpotential": None,
            "T_only_sector_relative_phase_rank_upper_bound": h11,
            "T_only_sector_flat_physical_axion_lower_bound": 1,
            "T_only_tree_level_stationary_saxion_nullity_lower_bound": 1,
            "physical_relative_phase_rank": None, "stationary_point": None,
            "g_s": None, "volume": None, "vacuum_energy": None, "real_mass_squared": None,
        },
        "link4": {"released": False, "fabricated_proxy_spectrum_used": False, "physical_scales": None},
    }
