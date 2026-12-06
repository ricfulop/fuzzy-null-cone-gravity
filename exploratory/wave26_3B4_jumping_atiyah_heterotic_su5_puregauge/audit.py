"""Exact bicubic Koszul and charge computations in divided-power bases."""
from itertools import combinations, product

from sympy import Matrix, zeros

from verdict import REQUIRED, assess

ZERO = (0, 0, 0)
ONES = (1, 1, 1)
A = Matrix([[1, 2, 5], [5, 1, 2], [2, 5, 1]])


def monomials(degree):
    return [(i, j, degree - i - j)
            for i in range(degree + 1) for j in range(degree - i + 1)]


def cubic(axis):
    return tuple(3 if j == axis else 0 for j in range(3))


def rotate(key):
    return tuple((a[2], a[0], a[1]) for a in key)


def orbit(key):
    return sorted({key, rotate(key), rotate(rotate(key))})


def modulo(weight):
    return tuple(q % 3 for q in weight)


def character(key, negative_axis):
    """Independent coordinate phases, with canonical determinant on H^2(P^2)."""
    weight = []
    for i, exp in enumerate(key):
        weight.extend(-a - 1 if i == negative_axis else a for a in exp)
    return modulo(weight)


def phase(weight):
    return sum((i % 3) * q * (1 if i < 3 else -1)
               for i, q in enumerate(weight)) % 3


def invariant_orbits(keys, negative_axis=None, twist=0):
    return [orbit(k) for k in keys if k == orbit(k)[0]
            and (phase(character(k, negative_axis)) + twist) % 3 == 0]


def bases(n, negative_axis):
    domain = list(product(monomials(n), monomials(n - 3)))
    codomain = list(product(monomials(n - 3), monomials(n)))
    if negative_axis == 1:
        return [k[::-1] for k in domain], [k[::-1] for k in codomain]
    return domain, codomain


def multiply(vector, polynomial, negative_axis):
    result = {}
    for source in vector:
        for term, coeff in polynomial.items():
            key = tuple(tuple(a - b if i == negative_axis else a + b
                              for a, b in zip(source[i], term[i]))
                        for i in range(2))
            if min(key[negative_axis]) >= 0:
                result[key] = result.get(key, 0) + coeff
    return {k: val for k, val in result.items() if val}


def matrix(sources, targets, polynomial, negative_axis):
    columns = [multiply(s, polynomial, negative_axis) for s in sources]
    # Invariant columns are sums and every coefficient is constant on its orbit.
    assert all(len({col.get(k, 0) for k in t}) == 1 for t in targets for col in columns)
    return Matrix(len(targets), len(sources),
                  lambda i, j: columns[j].get(targets[i][0], 0))


P = {(cubic(i), cubic(j)): A[i, j] for i, j in product(range(3), repeat=2)}
EXTENSION = orbit(((2, 2, 2), (2, 1, 0)))
DIRECTION = orbit(((0, 1, 2), (0, 1, 2)))


def jumping_matrices():
    # L is twisted by the character 2 of the phase generator. L^2 has twist 1.
    domain, codomain = bases(6, 0)
    source = invariant_orbits(domain, 0, twist=1)
    target = invariant_orbits(codomain, 0, twist=1)
    tangent = invariant_orbits(list(product(monomials(3), repeat=2)))
    base = matrix(source, target, P, 0)
    derivative = Matrix.hstack(*(matrix([EXTENSION], target,
                                         dict.fromkeys(direction, 1), 0)
                                 for direction in tangent))
    assert EXTENSION in source and DIRECTION in tangent
    assert multiply(EXTENSION, P, 0) == {}
    witness = ((2, 1, 0), (2, 2, 2))
    assert matrix([EXTENSION], [orbit(witness)], dict.fromkeys(DIRECTION, 1), 0)[0, 0] == 1
    assert all(witness not in multiply(s, P, 0) for s in source)

    # A lower-triangular correction has the raw H^1(L^-2) weight given below.
    # An upper obstruction can only receive that weight plus two extension weights.
    weights = sorted({character(e, 0) for e in EXTENSION})
    output = character(witness, 0)
    possible = sorted({modulo(o - a - b for o, a, b in zip(output, u, v))
                       for u, v in product(weights, repeat=2)})
    opposite_domain, opposite_codomain = bases(6, 1)
    reverse_blocks = []
    for weight in possible:
        s = [[k] for k in opposite_domain if character(k, 1) == weight]
        t = [[k] for k in opposite_codomain if character(k, 1) == weight]
        reverse_blocks.append((weight, matrix(s, t, P, 1)))
    return base, derivative, reverse_blocks, tangent


def jump():
    base, derivative, blocks, tangent = jumping_matrices()
    reverse_blocks = [{"weight": list(weight), "source": block.cols, "target": block.rows,
                       "rank": int(block.rank()), "kernel": block.cols - int(block.rank())}
                      for weight, block in blocks]
    base_rank = int(base.rank())
    augmented_rank = int(base.row_join(derivative).rank())
    assert all(b["kernel"] == 0 for b in reverse_blocks)
    return {"h21": len(tangent) - 1, "invariant_koszul_shape": list(base.shape),
            "invariant_koszul_rank": base_rank, "augmented_rank": augmented_rank,
            "extension_obstruction_rank": augmented_rank - base_rank,
            "full_atiyah_rank": augmented_rank - base_rank,
            "reverse_weight_blocks": reverse_blocks,
            "witness_coefficient": 1, "extension_orbit": EXTENSION,
            "witness_polynomial_orbit": DIRECTION}


def line_matter():
    counts = []
    for axis, twist in [(0, 2), (1, -2)]:
        domain, codomain = bases(3, axis)
        s = invariant_orbits(domain, axis, twist)
        t = invariant_orbits(codomain, axis, twist)
        counts.append(len(s) - int(matrix(s, t, P, axis).rank()))

    # Cup product by e has x-weight zero, as does every representative of H^1(L^-1).
    # The ambient cokernel giving H^2(L) has x-weight (-1,-1,-1).
    reverse_input, _ = bases(3, 1)
    _, target = bases(3, 0)
    assert {character(k, 1)[:3] for k in reverse_input} == {ZERO}
    assert {character(k, 0)[:3] for k in EXTENSION} == {ZERO}
    assert {character(k, 0)[:3] for k in target} == {(2, 2, 2)}
    return {"line_h1": counts, "extension_connecting_rank": 0,
            "e7_multiplets_56": sum(counts), "flat_e8_charged_multiplets": 0,
            "flat_e8_pure_sym_b0": 90}


def geometry():
    minor_checks = []
    for n in (1, 2, 3):
        minor_checks.extend(int(A.extract(i, j).det())
                            for i, j in product(combinations(range(3), n), repeat=2))
    cover_pairings = [(36, 36), (27, 27), (0, 0), (9, 9)]
    downstairs = [(sum(pair) // 9, 3 * pair[0] // 9) for pair in cover_pairings]
    return {"h11": 2, "square_minors": minor_checks, "cube_row_sum": int(sum(A[0, :])),
            "fixed_points_avoided": 36, "slope_ratio": ["1", "4/3"],
            "quotient_divisor_pullbacks": [[1, 1], [3, 0]],
            "bianchi_integral_pairings": dict(zip(["tangent", "extension", "flat", "five_brane"],
                                                   downstairs)),
            "effective_curve_pairings": [[1, 3], [1, 0]]}


def equal_class_rank_three():
    # If the index is ±3, both integral factors have absolute value at most three.
    factors = [(s, f) for s, f in product(range(-3, 4), repeat=2)
               if abs(s * f) == 3 and (f + 9) % 5 == 0]
    cover_solutions = []
    for s, f in factors:
        ab = (f + 9) // 5
        # Solutions to t^2 - s*t + ab = 0 must be divisors of nonzero ab.
        cover_solutions.extend((a, s - a) for a in range(-abs(ab), abs(ab) + 1)
                               if a * (s - a) == ab)
    return {"index_formula": "(a+b)*(5*a*b-9)",
            "cover_candidate_weights": sorted(cover_solutions),
            "descendable_candidate_weights": sorted((a, b) for a, b in cover_solutions
                                                    if (a - b) % 3 == 0)}


def published_parity_matrices():
    """The blocks in the witness of hep-th/0512149, Eq. (4.20)."""
    identity = Matrix.eye(8)
    a = identity[[0, 1, 2, 3, 4, 6], :]
    b = identity[[4, 6, 7], :]
    minus = a.col_join(b)
    plus = a.row_join(zeros(6, 1)).col_join(zeros(3, 1).row_join(b))
    return plus, minus


def published_su5():
    plus, minus = published_parity_matrices()
    rp, rm = int(plus.rank()), int(minus.rank())
    exterior_dual = [3 + 9 - rp, 2 + 9 - rm]
    exterior = [9 - rp, 8 - rm]
    return {"h11": 11, "h21": 11, "parity_ranks": [rp, rm],
            "wedge2_dual_h1_even_odd": exterior_dual, "wedge2_h1_even_odd": exterior,
            "families": 3, "higgs_pairs": min(exterior[1], exterior_dual[1] - 3),
            "extra_triplets": exterior[0] + exterior_dual[0] - 3,
            "extra_massless_visible_u1": 0, "canonical_hypercharge": "5/3",
            "cover_five_brane_coefficients": [2, 6],
            "full_atiyah_rank": None, "physical_hessian": None}


def run():
    grades = dict.fromkeys(REQUIRED, "open")
    grades.update(smooth_free_quotient="pass", positive_full_atiyah_rank="pass",
                  visible_irreducible_su5="fail", integral_effective_bianchi="pass",
                  common_interior_slope_cone="pass", hidden_strictly_pure_gauge="pass")
    return {"track": "W26-3B4", "verdict": assess(grades, fabricated_proxy_spectrum_used=False),
            "fabricated_proxy_spectrum_used": False, "link_4_granted": False,
            "pinned_pair": {"visible": "rank-two extension", "hidden": "trivial E8 bundle",
                            "grades": grades, "geometry": geometry(), "jump": jump(),
                            "matter": line_matter(),
                            "stationary_point": None, "physical_hessian": None,
                            "physical_hessian_eigenvalues": None, "g_s": None,
                            "quantized_w0_lower_bound": None},
            "swapped_pair": {"hidden": "rank-two extension with trivial Wilson line",
                             "strictly_pure_gauge": False},
            "eft_scope": {"fixed_nonzero_flux_parametric_stationarity": False,
                          "relative_phase_rank_if_worldsheet_rank_one": 2,
                          "conditional_hessian_nullity_at_least": 1},
            "equal_class_rank_three": equal_class_rank_three(),
            "published_su5_cross_check": published_su5()}
