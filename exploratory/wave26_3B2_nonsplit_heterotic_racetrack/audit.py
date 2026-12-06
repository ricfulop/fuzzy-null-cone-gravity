"""Exact calculations on the pinned equivariant tetraquadric."""

import hashlib
import json
from collections import Counter
from itertools import combinations, product
from math import prod
from pathlib import Path

from cohomology import add, line_cohomology, rank, swap
from verdict import grade

ROOT = Path(__file__).resolve().parent
INPUTS = {
    "geometry_evidence.json": "38969c9fb4e3e8282052d7b85baf7452c9871edc358930fe5798493b4a31633b",
    "polynomial.json": "02a2aafe9f7280ae843ca06e3fd7445a885162c7f5a9514b9fb9c0553435ed2e",
}
LINES = (
    (-1, 0, 0, 1), (-1, -3, 2, 2), (0, 1, -1, 0),
    (1, 1, 0, -2), (1, 1, -1, -1),
)
B = (
    LINES[0], (-1, -1, 2, 2), (-1, -1, 2, 2),
    LINES[2], (1, 1, 0, 0), (1, 1, 0, 0),
)
C = ((-1, 1, 2, 2), (1, 1, 0, 2))
B_TWISTS = ((0, 0), (1, 0), (0, 0), (0, 0), (1, 0), (0, 0))
C_TWISTS = ((1, 0), (1, 0))
# Each term is (coefficient, exponent of the second coordinate of each factor).
MAP = {
    (0, 0): ((1, (0, 0, 1, 0)), (1, (0, 1, 1, 1))),
    (0, 1): ((1, (0, 0, 0, 0)), (1, (0, 2, 0, 0))),
    (0, 2): ((1, (0, 1, 0, 0)),),
    (1, 0): ((1, (1, 0, 0, 0)), (1, (1, 1, 0, 1))),
    (1, 3): ((1, (0, 0, 1, 0)), (-1, (1, 0, 0, 0)),
             (-1, (0, 0, 1, 2)), (1, (1, 0, 0, 2))),
    (1, 4): ((1, (0, 0, 0, 0)), (1, (0, 0, 0, 2))),
    (1, 5): ((1, (0, 0, 0, 1)),),
}
HIDDEN_LINE = (1, 0, -1, 0)
COCHARACTER = (2, 1, 1, 0, 0, 0, 0, 0)
THETA = (-4, 1, 6, 1, -4)
X_CHARGES = (-1, -1, -1, -1, 4)
SINGLETS = ("21", "23", "25", "41", "43")


def load(name):
    data = (ROOT / name).read_bytes()
    assert hashlib.sha256(data).hexdigest() == INPUTS[name]
    return json.loads(data)


def scale(k, v):
    return tuple(k * x for x in v)


def subtract(a, b):
    return add(a, scale(-1, b))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def sum_vectors(vectors):
    return tuple(map(sum, zip(*vectors, strict=True)))


def geometry():
    polynomial = {
        tuple(map(tuple, term["mono"])): term["c"]
        for term in load("polynomial.json")["terms"]
    }
    assert all(polynomial.get(swap(m)) == c and sum(b for _, b in m) % 2 == 0
               for m, c in polynomial.items())
    fixed = [
        sum(c * prod(x**a * y**b for (x, y), (a, b) in zip(pt, mono, strict=True))
            for mono, c in polynomial.items())
        for points in (((1, 0), (0, 1)), ((1, 1), (1, -1)), ((1, 1j), (1, -1j)))
        for pt in product(points, repeat=4)
    ]
    assert all(fixed)
    even_monomials = {
        tuple((2 - j, j) for j in powers)
        for powers in product(range(3), repeat=4) if sum(powers) % 2 == 0
    }
    invariant_count = len({min(m, swap(m)) for m in even_monomials})
    assert invariant_count == 21
    charts = load("geometry_evidence.json")["singular"]
    assert all(len(rec["charts"]) == 16 and all(c["groebner_is_one"] for c in rec["charts"])
               for rec in charts.values())
    return polynomial, {"fixed_points_excluded": len(fixed), "smooth_charts_inherited": {
        p: len(rec["charts"]) for p, rec in charts.items()},
        "invariant_hypersurface_coefficients": invariant_count,
        "hodge_quotient": [4, invariant_count - 1]}


def map_evidence(cohom):
    for (row, col), terms in MAP.items():
        degree = subtract(C[row], B[col])
        v = dict((mono, c) for c, mono in terms)
        parity = add(B_TWISTS[col], C_TWISTS[row])
        for mono, c in v.items():
            assert all(0 <= j <= d for j, d in zip(mono, degree, strict=True))
            assert sum(mono) % 2 == parity[0] % 2
            assert v[subtract(degree, mono)] == (-1)**parity[1] * c
    # For the 21 and 41 lifts both section spaces vanish. For the 43 lift
    # the two paired columns are independent of z; their images have equal
    # z0^2 and z1^2 coefficients. The input has opposite coefficients.
    for col, source in ((1, 0), (2, 0), (4, 0), (5, 0)):
        assert not any(h[0] for h in cohom(subtract(B[col], B[source])).values())
    for col in (4, 5):
        assert subtract(B[col], B[3])[-1] == 0
    assert all(sum(tw[i] for tw in B_TWISTS) % 2 == sum(tw[i] for tw in C_TWISTS) % 2
               for i in range(2))
    arrows = ("21", "41", "43")
    return {"nonzero_extension_channels": arrows, "basepoint_free_anchor_pairs": 2,
            "visible_stueckelberg_rank_after_deformation": 1,
            "visible_massless_extra_u1": 0,
            "visible_atiyah_rank_monad": 0, "visible_atiyah_rank_extension": 0}


def spectrum(cohom):
    def direct_sum(degrees):
        summands = [cohom(d) for d in degrees]
        return {ch: sum_vectors(s[ch] for s in summands) for ch in summands[0]}

    a, d = (LINES[1], LINES[3]), (LINES[0], LINES[2])
    line = LINES[4]
    # Filtration for the exterior square: wedge^2(A), A tensor D, wedge^2(D).
    acyclic = [add(x, y) for x in a for y in d] + [add(*d)]
    assert all(not any(h) for deg in acyclic for h in cohom(deg).values())
    u = direct_sum(LINES[:4])
    u_l = direct_sum(add(deg, line) for deg in LINES[:4])
    u_dual_l = direct_sum(subtract(deg, line) for deg in LINES[:4])
    wedge = cohom(add(*a))
    dual_wedge = cohom(scale(-1, add(*a)))
    assert all(h == (0, 3, 0, 0) for row in (u, u_l, u_dual_l) for h in row.values())
    assert all(not any(h) for h in cohom(line).values())
    assert all(h[0] == 0 for x, y in combinations(LINES[:4], 2)
               for deg in (subtract(x, y), subtract(y, x)) for h in cohom(deg).values())
    return {
        "U": u, "U_times_L": u_l, "U_times_L_dual": u_dual_l,
        "wedge2_U": wedge, "wedge2_U_dual": dual_wedge,
        "three_generation_fields": {"Q": u["01"][1], "u": u["00"][1], "e": u["00"][1],
                                    "d": u_l["00"][1], "L": u_l["01"][1]},
        "right_handed_neutrinos": u_dual_l["00"][1],
        "Higgs_doublet_pair_counts": [wedge["01"][1], dual_wedge["01"][1]],
        "Higgs_triplet_pair_counts": [wedge["00"][1], dual_wedge["00"][1]],
        "SM_chiral_exotics": 0, "hypercharge_level": "5/3",
    }


def operator_evidence():
    def field(indices):
        return tuple(indices.count(str(i)) for i in range(1, 6))

    singlets = {tag: subtract(field(tag[0]), field(tag[1])) for tag in SINGLETS}
    monad = ("21", "41", "43")
    assert rank([singlets[q] for q in monad]) == 3
    assert all(dot(X_CHARGES, singlets[q]) == 0 for q in monad)
    assert all(dot(THETA, singlets[q]) != 0 for q in monad)
    assert dot(X_CHARGES, singlets["25"]) == -5
    tens = [field(tag) for tag in ("2", "4")]
    fives = [field(tag) for tag in ("25", "45")]
    trilinears = [sum_vectors(fields) for fields in product(tens, fives, fives)]
    quartics = [sum_vectors(fields) for fields in product(tens, tens, tens, fives)]
    assert all(q[0] == 0 and sum(q) == 5 for q in trilinears + quartics)
    assert all(q[0] <= 0 and sum(q) == 0 for q in singlets.values())
    h_u = scale(-1, field("24"))
    assert sum_vectors((singlets["25"], field("45"), h_u)) == (0,) * 5
    assert all(add(q, h_u) != (0,) * 5 for q in fives)
    # A bilinear has zero entries 1 and 3. Inserts involving either must
    # vanish, so only S25 can participate. L25+H_u has a missing e4 charge.
    assert all(singlets[tag][0] < 0 or singlets[tag][2] < 0
               for tag in SINGLETS if tag != "25")
    assert add(fives[0], h_u)[3] == -1 and singlets["25"][3] == 0
    c1_x = sum_vectors(scale(q, line) for q, line in zip(X_CHARGES, LINES, strict=True))
    assert c1_x == scale(5, LINES[4])
    return {"theta_higgs_charges": [dot(THETA, singlets[q]) for q in monad],
            "X_weighted_c1": c1_x, "S25_X_charge": -5,
            "trilinear_assignments_excluded_perturbatively": len(trilinears),
            "quartic_assignments_excluded_perturbatively": len(quartics),
            "bare_LHu_assignments_excluded": len(fives),
            "bilinear_with_S25_allowed": ["L45 H_u"], "nonperturbative_rates": None}


def hidden_roots():
    # Scale all E8 roots by two to use integer coordinates.
    integral = [tuple(2 * signs[inds.index(i)] if i in inds else 0 for i in range(8))
                for inds in combinations(range(8), 2) for signs in product((-1, 1), repeat=2)]
    spinor = [s for s in product((-1, 1), repeat=8) if prod(s) == 1]
    roots = integral + spinor
    assert len(set(roots)) == 240 and all(dot(r, r) == 8 for r in roots)
    assert all(dot(r, COCHARACTER) % 2 == 0 for r in roots)
    charges = Counter(dot(r, COCHARACTER) // 2 for r in roots)
    pending = {r for r in roots if dot(r, COCHARACTER) == 0}
    components = []
    while pending:
        cluster = {min(pending)}
        pending -= cluster
        edge = cluster
        while edge:
            edge = {r for r in pending if any(dot(r, s) for s in edge)}
            pending -= edge
            cluster |= edge
        components.append((len(cluster), rank(cluster)))
    assert sorted(components) == [(2, 1), (72, 6)]
    a1 = next(r for r in roots if dot(r, COCHARACTER) == 0 and
              sum(u != 0 for u in r) == 2 and r[1] == -r[2] != 0)
    for q, a1_weights in ((2, [0] * 27), (3, [-1, 1])):
        weights = sorted(dot(r, a1) // 4 for r in roots if dot(r, COCHARACTER) == 2*q)
        assert weights == a1_weights
    # Equal embedding levels and universal topological moments for all
    # normalized non-Abelian root directions, with roots scaled by two.
    trace_moments = {
        (sum((dot(r, a) // 4)**2 for r in roots),
         sum(dot(r, a) * dot(r, COCHARACTER) for r in roots) // 8,
         sum((dot(r, a) // 4)**2 * (dot(r, COCHARACTER) // 2)**2 for r in roots))
        for a in roots if dot(a, COCHARACTER) == 0
    }
    assert trace_moments == {(120, 0, 144)}
    return dict(sorted(charges.items())), sorted(components), sorted(trace_moments)[0]


def hidden_evidence(cohom):
    charges, components, moments = hidden_roots()
    index = dot(COCHARACTER, COCHARACTER) // 2
    assert sum(COCHARACTER) % 2 == 0 and index == 3 and sum(HIDDEN_LINE) % 2 == 0

    def half_square(degree, i):
        return 2 * sum(degree[j] * degree[k] for j, k in combinations(range(4), 2)
                       if i not in (j, k))

    assert sum_vectors(B + (LINES[4],)) == sum_vectors(C)
    assert sum_vectors(LINES) == (0,) * 4
    visible = [sum(half_square(deg, i) for deg in C)
               - sum(half_square(deg, i) for deg in B + (LINES[4],)) for i in range(4)]
    assert visible == [-sum(half_square(deg, i) for deg in LINES) for i in range(4)]
    tangent = [24] * 4
    hidden = [-2 * index * half_square(HIDDEN_LINE, i) for i in range(4)]
    branes = subtract(subtract(tangent, visible), hidden)
    assert all(x >= 0 and x % 4 == 0 for x in branes)
    # E34 is a rank-two subbundle from restricting the second row to L3 and B5/B6.
    e34 = add(LINES[2], LINES[3])
    assert add(e34, HIDDEN_LINE) == scale(2, LINES[4])
    assert rank([LINES[4], HIDDEN_LINE]) == 2
    t = (2, 1, 2, 1)
    s = tuple(4 * sum(t[j] * t[l] for j, l in combinations(range(4), 2)
                      if i not in (j, l)) for i in range(4))
    assert dot(s, LINES[4]) == dot(s, HIDDEN_LINE) == dot(s, e34) == 0
    margins = [dot(s, n) for n in ((-1, 1, 0, 0), (1, 1, -2, 0))]
    assert all(m > 0 for m in margins)
    cohomologies = {q: cohom(scale(q, HIDDEN_LINE)) for q in charges if q > 0}
    return {
        "cocharacter": COCHARACTER, "embedding_index": index, "hidden_line": HIDDEN_LINE,
        "root_charge_counts": {str(q): n for q, n in charges.items()},
        "components_root_count_and_rank": components, "algebra": "E6 + A1 + u(1)",
        "dual_coxeter_numbers": [12, 2],
        "adjoint_root_trace_moments": {"quadratic": moments[0], "mixed_quadratic": moments[1],
                                       "mixed_quartic": moments[2]},
        "tree_level_threshold_vector_rank": 0,
        "universal_topological_threshold_vector_rank_at_most": 1,
        "independent_factor_threshold_vectors_calibrated": False,
        "charged_downstairs_E6_multiplets": 2 * cohomologies[2]["00"][1],
        "downstairs_A1_doublets_by_charge": {
            "-3": cohomologies[3]["00"][2], "3": cohomologies[3]["00"][1]},
        "massless_one_loop_beta_coefficients": [
            36, 6 - (cohomologies[3]["00"][1] + cohomologies[3]["00"][2]) // 2],
        "charged_line_cohomologies": {str(q): h for q, h in cohomologies.items()},
        "c2_tangent_cover": tangent, "c2_visible_cover": visible, "c2_hidden_cover": hidden,
        "effective_fivebrane_pullback": branes, "fivebrane_quotient_multiplicities": [x // 4 for x in branes],
        "displayed_BCL_margin_example": {"t": t, "s": s, "margins": margins, "E34_slope": 0},
        "destabilizing_subbundle_rank": 2, "destabilizing_subbundle_c1": e34,
        "hidden_zero_slope_forces_visible_strict_inequality_to_equality": True,
    }


def phase_bounds():
    # S,T only. Each gauging removes at most one direction and each extra
    # superpotential term supplies at most one independent relative phase.
    return {key: {"physical_ST_dimensions_at_least": 3, "hessian_rank_at_most": phase_rank,
                  "exact_flat_directions_at_least": 3 - phase_rank}
            for key, phase_rank in (("single_condensate", 0), ("two_condensates", 1),
                                    ("two_plus_flux", 2), ("common_kinetic_two_plus_flux", 1))}


def run():
    polynomial, geo = geometry()

    def cohom(deg):
        return line_cohomology(deg, polynomial)

    gates = {
        "visible_no_extra_massless_u1": "pass",
        "visible_spectrum": "pass",
        "matter_parity_and_proton_safety": "unverified",
        "visible_atiyah_nonzero": "fail",
        "hidden_integral_bianchi": "pass",
        "hidden_two_calibrated_condensates": "unverified",
        "physical_axion_full_rank": "fail",
        "interior_weak_large_vacuum": "fail",
        "positive_full_real_hessian": "fail",
    }
    return {
        "geometry": geo, "visible": map_evidence(cohom), "spectrum": spectrum(cohom),
        "operators": operator_evidence(), "hidden": hidden_evidence(cohom), "phase": phase_bounds(),
        "vacuum": {"point": None, "g_s": None, "volume": None, "full_mass_eigenvalues": None},
        "link4": {"released": False, "physical_scales": None, "fabricated_proxy_spectrum_used": False},
        "gates": gates, "verdict": grade(gates),
    }
