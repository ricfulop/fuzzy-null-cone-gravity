"""Toric monad characters, curve restrictions and residual fan symmetries."""

from collections import Counter
from itertools import combinations_with_replacement, product

import sympy as sp
from sympy.matrices.normalforms import smith_normal_form


RAYS = ((1, 0), (1, 1), (0, 1), (-1, 0), (-1, -1), (0, -1))
CYCLE = (0, 8, 1, 9, 2, 10, 3, 11, 4, 6, 5, 7)
SIGMA = dict(zip(CYCLE, CYCLE[1:] + CYCLE[:1]))
POSITION = {ray: position for position, ray in enumerate(CYCLE)}
EULER = (0, 2, 6, 8, 9, 10)
WILSON = {"Q": 4, "u": 8, "e": 0, "d": 8, "doublets": 0, "Hu": 0, "triplet": 4}
ZETA = sp.sqrt(3)/2 + sp.I/2
FIELD = sp.QQ.algebraic_field(ZETA)


def exponents(degree, shifts=None):
    """Nonnegative Cox exponents for kH + sum(shifts_i D_i)."""
    shifts = shifts or (0,) * 12
    rays = tuple((a, b, 0, 0) for a, b in RAYS) + tuple((0, 0, a, b) for a, b in RAYS)
    bound = degree + max(map(abs, shifts))
    for point in product(range(-bound, bound + 1), repeat=4):
        powers = tuple(degree + shift + sum(a*b for a, b in zip(ray, point))
                       for ray, shift in zip(rays, shifts))
        if min(powers) >= 0:
            yield powers


def rotate(values, perm=SIGMA):
    return tuple(values[perm[i]] for i in range(12))


def monomial_orbits():
    remaining = set(exponents(1))
    orbits = []
    while remaining:
        first = min(remaining)
        orbit = [first]
        while (following := rotate(orbit[-1])) != first:
            orbit.append(following)
        remaining.difference_update(orbit)
        orbits.append(orbit)
    return orbits


def cohomology_blocks():
    """Fourier blocks of the Cech boundary for the negative divisor pairs.

    An oriented disjoint pair gives the difference of constants on its two
    components. Each Euler column evaluation is zeta^(-n position).
    """
    positions = (4, 6)  # D3 and D4 relative to D1.
    zeta = FIELD.from_sympy(ZETA)
    zero = FIELD.zero
    rows = []
    for n in range(12):
        pairs = [(a, b) for a, b in combinations_with_replacement(EULER, 2) if (a+b+n) % 12 == 0]
        orbit_specs = [(positions[0], 12)] + ([(positions[1], 6)] if n % 2 == 0 else [])
        columns = [
            [length * (zeta**((-b*position) % 12) +
                       (zeta**((-a*position) % 12) if a != b else zero))
             for a, b in pairs]
            for position, length in orbit_specs
        ]
        matrix = sp.Matrix(len(pairs), len(columns), lambda i, j: FIELD.to_sympy(columns[j][i]))
        domain_matrix = sp.polys.matrices.DomainMatrix.from_Matrix(matrix).convert_to(FIELD)
        rank = domain_matrix.rank()
        kernel = domain_matrix.nullspace().to_Matrix()
        rows.append({
            "raw_character": n, "domain": len(columns), "target": len(pairs), "rank": rank,
            "kernel": len(columns)-rank, "cokernel": len(pairs)-rank,
            "kernel_projector_coefficients": [[str(sp.expand(item)) for item in row]
                                              for row in kernel.tolist()],
            "representative_pairs": [[1, CYCLE[position]+1] for position, _ in orbit_specs],
            "target_euler_pairs": pairs,
        })
    return rows


def topological_data():
    q = sp.Matrix([[1, 0, 0, 1, 0, 0], [0, 1, 0, 0, 1, 0],
                   [0, 0, 1, 0, 0, 1], [1, -1, 1, 0, 0, 0]])
    basis = sp.diag(q.T, q.T)
    perm = sp.zeros(12)
    for source, target in SIGMA.items():
        perm[target, source] = 1
    action, _ = basis.gauss_jordan_solve(perm*basis)
    assert action**12 == sp.eye(8)
    smith = smith_normal_form(action-sp.eye(8), domain=sp.ZZ)
    return {
        "euler": 2*(1-4), "primitive_divisor_cube": 6*6*6//12,
        "tangent_c2_pairing": (2*6*6+2*6**2)//12,
        "coinvariant_smith": [abs(int(entry)) for entry in smith.diagonal()],
        "bianchi_class_times_primitive_divisor": 0,
        "visible_minus_hidden_c2_pairing": (2*6*6+2*6**2)//12,
    }


def curves():
    degrees = [-1, 1, 1] + [0]*9
    area = sum(degrees)
    source = sum(max(0, degree) for degree in degrees)
    return {
        "primitive_degree": area, "degree_one_cover_count_on_transverse_locus": 12*6,
        "degree_one_quotient_count_on_transverse_locus": 12*6//12,
        "primitive_restriction_degrees": degrees, "twisted_source_h0": source,
        "twisted_target_h0": area, "twisted_bundle_h0_lower_bound": source-area,
        "primitive_pfaffian": 0, "all_multicovers_of_primitive_pfaffian": 0,
        "any_negative_toric_divisor_degree_forces_zero": True,
        "first_degree_eligible_for_nonzero": 2,
    }


def fan_symmetries():
    """Generic invariant hypersurface stabilizer inside the toric normalizer."""
    orbit_sets = list(map(set, monomial_orbits()))
    order = []
    for r in (1, 5, 7, 11):
        order.append({i: CYCLE[(POSITION[i]+r) % 12] for i in CYCLE})
    permitted = []
    for exchange, offset1, offset2, sign1, sign2 in product(
        (0, 1), range(6), range(6), (-1, 1), (-1, 1)
    ):
        perm = {i: ((i//6+exchange) % 2)*6 + ((i%6)*(sign1 if i < 6 else sign2)
                + (offset1 if i < 6 else offset2)) % 6 for i in range(12)}
        conjugates = {perm[i]: perm[SIGMA[i]] for i in range(12)}
        if conjugates not in order:
            continue
        if all({rotate(vector, perm) for vector in orbit} == orbit for orbit in orbit_sets):
            permitted.append({"ray_permutation": [perm[i]+1 for i in range(12)],
                              "omega_phase": sign1*sign2})
    return {
        "generic_toric_normalizer_hypersurface_stabilizer": permitted,
        "size": len(permitted), "omega_phase_counts": dict(Counter(p["omega_phase"] for p in permitted)),
        "characteristic_polynomial_deck_on_torus": "x^4 - x^2 + 1",
        "torus_translation_normalizer_size": 1,
    }


def operator_characters():
    operators = {"up": ("Q", "u", "Hu"), "down": ("Q", "d", "doublets"),
                 "charged_lepton": ("doublets", "e", "doublets"),
                 "mu": ("Hu", "doublets"), "QQQL": ("Q", "Q", "Q", "doublets"),
                 "uude": ("u", "u", "d", "e"), "QLd": ("Q", "doublets", "d"),
                 "LLe": ("doublets", "doublets", "e"), "udd": ("u", "d", "d")}
    return {name: sum(WILSON[field] for field in fields) % 12 for name, fields in operators.items()}


def gauge_anomalies():
    # Multiplicity, color dimension, weak dimension, 6Y, color cubic sign.
    reps = [(3,3,2,1,1), (3,3,1,-4,-1), (4,3,1,2,-1),
            (3,1,2,-3,0), (3,1,1,6,0), (1,3,1,-2,1)]
    return {
        "su3_cubic": sum(m*w*sign for m,_,w,_,sign in reps),
        "su3_squared_hypercharge": sum(m*w*y for m,c,w,y,_ in reps if c == 3),
        "su2_squared_hypercharge": sum(m*c*y for m,c,w,y,_ in reps if w == 2),
        "hypercharge_cubic": sum(m*c*w*y**3 for m,c,w,y,_ in reps),
        "gravity_hypercharge": sum(m*c*w*y for m,c,w,y,_ in reps),
        "su2_global_mod_two": sum(m*c for m,c,w,_,_ in reps if w == 2) % 2,
    }


def spectrum(blocks):
    determinant_raw = (6-sum(EULER)) % 12
    twist, = [n for n in range(12) if (determinant_raw+5*n) % 12 == 0]
    raw = [row["raw_character"] for row in blocks for _ in range(row["kernel"])]
    anti_wedge = sorted((n-2*twist) % 12 for n in raw)
    extra_tens = sorted((n+twist) % 12 for n in EULER)
    quotient = {field: 3+extra_tens.count(-WILSON[field] % 12) for field in ("Q", "u", "e")}
    quotient["Hu"] = anti_wedge.count(0)
    quotient["triplet"] = anti_wedge.count(-WILSON["triplet"] % 12)
    quotient["d_color_antitriplets"] = 3+quotient["triplet"]
    quotient["negative_hypercharge_doublets"] = 3+quotient["Hu"]
    return {
        "determinant_raw_character": determinant_raw, "fundamental_twist": twist,
        "dual_exterior_square_twist": -2*twist % 12,
        "h1_v_extras": extra_tens,
        "ambient_raw_dual_exterior_square": raw,
        "actual_dual_exterior_square_generic": anti_wedge,
        "published_dual_exterior_square_for_comparison": sorted((n+2) % 12 for n in raw),
        "quotient_generic": quotient, "minimum_triplet_pairs_on_stable_monad": quotient["triplet"],
        "ambient_mediated_up_cup_product": "identically zero by naturality",
        "higgs_yukawa_matrices_generic": None,
        "higgs_yukawa_reason": "No massless Higgs pair in the generic spectrum",
        "cover_raw_wedge_square_nonpolynomial_multiplicity": [
            blocks[-n % 12]["cokernel"] for n in range(12)
        ],
    }
