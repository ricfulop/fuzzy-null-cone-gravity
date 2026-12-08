"""Integer anomaly traces and a quartic on-site mirror interaction."""

from collections import Counter
from fractions import Fraction
from itertools import product

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import coo_array, csr_array
from scipy.sparse.csgraph import connected_components

from hamiltonian import act, plus_modes

# (multiplicity, 6Y, lifted L, 3(B-L), weak index, color index)
FIELDS = {
    "Q": (6, 1, 0, 1, 3, 2),
    "u": (3, -4, 0, -1, 0, 1),
    "d": (3, 2, 0, -1, 0, 1),
    "L": (2, -3, 1, -3, 1, 0),
    "e": (1, 6, -1, 3, 0, 0),
    "n": (1, 0, -1, 3, 0, 0),
}


def relative_index(roots):
    """Expansion of ch times exp(s*c/2), keeping only terms involving x."""
    u, v = roots
    # Monomials have exponent order (x, first gauge root, second gauge root, c).
    charged_weights = [
        (1, -u[0], -u[1], Fraction(-3, 2)),
        (1, -v[0], -v[1], Fraction(-3, 2)),
        (-1, u[0]+v[0], u[1]+v[1], Fraction(3, 2)),
        (-1, 0, 0, Fraction(3, 2)),
    ]
    polynomial = Counter()
    for weights in charged_weights:
        for positions in product(range(4), repeat=3):
            if 0 not in positions:
                continue
            monomial = tuple(positions.count(i) for i in range(4))
            a, b, c = positions
            polynomial[monomial] += Fraction(weights[a]*weights[b]*weights[c], 6)*3
    observed = {k: v for k, v in polynomial.items() if v}
    expected = {(1, 2, 0, 0): -3*u[0]*v[0],
                (1, 1, 1, 0): -3*(u[0]*v[1]+u[1]*v[0]),
                (1, 0, 2, 0): -3*u[1]*v[1]}
    if observed != {k: v for k, v in expected.items() if v}:
        raise ArithmeticError("Relative index has unexpected terms on a quotient")
    return {str(k): str(v) for k, v in observed.items()}


def anomaly_arithmetic():
    values = list(FIELDS.values())
    quotient_rows = {}
    quotient_roots = {
        1: ((1, 3), (-1, 3)),   # SU(2) root and line of the cover
        2: ((2, 1), (1, 2)),    # U(2) roots u,v before twisting by det U
        3: ((1, 1), (-1, 1)),   # SU(2) root and c1(det V)
        6: ((1, 0), (0, 1)),    # B's defining roots
    }
    for order in [1, 2, 3, 6]:
        # Generator exponent mod 6 is 2 triality_color + 3 weak_center + 6Y.
        # Roster order is Q, u, d, L, e, n.
        center = [(2*c+3*s+f[1]) % order
                  for c, s, f in zip([1, -1, -1, 0, 0, 0],
                                     [1, 0, 0, 1, 0, 0], values)]
        quotient_rows[str(order)] = {
            "center_residues": center,
            "relative_spin_c_index_exponents_x_roots_c": relative_index(quotient_roots[order]),
            "differential_triality_CS_coefficient": -3,
            "coefficient_mod_3": (-3) % 3,
        }

    leptons = [(2, 1, -3, "B_dual"), (1, -1, 3, "det_B"), (1, -1, 3, "unit")]
    ch_b = [-1, 1, 0]
    # Exact coefficients with denominators cleared for x*b*c, x*c^2,
    # x^2*b, x^2*c, x^3 and x*p1 respectively.
    spin_c_checks = {
        "x_b_c_times_2": sum(l*s*b for (_, l, s, _), b in zip(leptons, ch_b)),
        "x_c_squared_times_8": sum(m*l*s*s for m, l, s, _ in leptons),
        "x_squared_b_times_2": sum(l*l*b for (_, l, _, _), b in zip(leptons, ch_b)),
        "x_squared_c_times_4": sum(m*l*l*s for m, l, s, _ in leptons),
        "x_cubed_times_6": sum(m*l**3 for m, l, _, _ in leptons),
        "x_p1_times_minus_24": sum(m*l for m, l, _, _ in leptons),
    }
    return {
        "families": 3,
        "Spin_c_assignment": "Independent determinant with fermion charge 3(B-L)",
        "Spin_c_background_cross_terms_per_family": spin_c_checks,
        "integer_lift_three_families": {
            "color_squared": 3*sum(l*i3 for _, _, l, _, _, i3 in values),
            "weak_squared": 3*sum(l*i2 for _, _, l, _, i2, _ in values),
            "hypercharge_squared": 3*sum(m*l*y*y for m, y, l, _, _, _ in values),
            "lepton_squared_hypercharge": 3*sum(m*l*l*y for m, y, l, _, _, _ in values),
            "gravity": 3*sum(m*l for m, _, l, _, _, _ in values),
            "cubic": 3*sum(m*l**3 for m, _, l, _, _, _ in values),
        },
        "pure_spin_Z3_lens_mod9": sum(3*m*(l % 3)**3 for m, _, l, _, _, _ in values) % 9,
        "pure_spin_Z3_lens_mod9_without_nu": sum(
            3*m*(l % 3)**3 for m, _, l, _, _, _ in values[:-1]) % 9,
        "quotients": quotient_rows,
        "proton_triality": {"QQQL": 1, "uude": 2},
    }


def operator(size, ordered):
    rows, cols, data = [], [], []
    for column in range(size):
        row, sign = act(column, ordered)
        if sign:
            rows.append(row)
            cols.append(column)
            data.append(sign)
    return coo_array((data, (rows, cols)), shape=(size, size), dtype=np.int64).tocsr()


def quark_vertex():
    # Q has orbitals 2*i+a, followed by u_i and d_i, respectively.
    size = 1 << 12
    vertex = csr_array((size, size), dtype=np.int64)
    for i, j in product(range(3), repeat=2):
        for a, sign in [(0, 1), (1, -1)]:
            monomial = plus_modes([2*i+a, 2*j+1-a, 6+i, 9+j])
            vertex += sign*operator(size, monomial)
    return vertex


def generators():
    fundamental = [range(0, 6, 2), range(1, 6, 2)]
    antifundamental = [range(6, 9), range(9, 12)]
    for i, j in product(range(3), repeat=2):
        if i == j:
            continue
        op = csr_array((4096, 4096), dtype=np.int64)
        for orbitals in fundamental:
            op += operator(4096, ((orbitals[i], True), (orbitals[j], False)))
        for orbitals in antifundamental:
            op -= operator(4096, ((orbitals[j], True), (orbitals[i], False)))
        yield op
    yield sum(operator(4096, ((2*i, True), (2*i+1, False))) for i in range(3))


def quark_blocks(matrix):
    blocks = {}
    for state in range(4096):
        q = (state & 63).bit_count()
        u = ((state >> 6) & 7).bit_count()
        d = (state >> 9).bit_count()
        blocks.setdefault((q-2*u, u-d), []).append(state)

    for key, indices in blocks.items():
        sub = matrix[indices, :][:, indices].toarray()
        n = len(indices)
        values, vectors = eigh(sub, subset_by_index=(0, min(1, n-1)))
        yield key, indices, values, vectors[:, 0]


def negative_pivots(matrix, shift):
    """Exact LDL inertia with a fail-closed check for every scalar pivot."""
    entries = [[Fraction(int(value))+(shift if i == j else 0)
                for j, value in enumerate(row)] for i, row in enumerate(matrix)]
    negative = 0
    for i, row in enumerate(entries):
        pivot = row[i]
        if not pivot:
            raise ArithmeticError("Zero pivot in exact inertia proof")
        negative += pivot < 0
        for j in range(i+1, len(entries)):
            if not row[j]:
                continue
            ratio = row[j]/pivot
            for k in range(j, len(entries)):
                entries[j][k] -= ratio*row[k]
    return negative


def exact_quark_gap(matrix):
    count, labels = connected_components(matrix, directed=False)
    components = [[] for _ in range(count)]
    for state, label in enumerate(labels):
        components[label].append(state)
    shifts = [Fraction(17, 2), Fraction(15, 2)]
    inertia = [0, 0]
    for component in components:
        sub = matrix[component, :][:, component].toarray()
        for j, shift in enumerate(shifts):
            inertia[j] += negative_pivots(sub, shift)
    if inertia != [1, 1]:
        raise ArithmeticError("The exact quark ground-state isolation test failed")
    return {"negative_inertia_by_threshold": {"-17/2": 1, "-15/2": 1},
            "components": count, "max_component_size": max(map(len, components)),
            "quark_gap_strict_lower": "1"}


def mirror_ed():
    vertex = quark_vertex()
    quark = -(vertex+vertex.T)
    if any((g @ quark - quark @ g).count_nonzero() for g in generators()):
        raise ArithmeticError("Quartic quark interaction violates the nonabelian generators")
    rows = sorted(quark_blocks(quark), key=lambda row: row[2][0])
    key, indices, spectrum, vector = rows[0]
    quark_ground = np.zeros(4096)
    quark_ground[indices] = vector
    density = [float(np.sum(quark_ground**2*((np.arange(4096) >> i) & 1)))
               for i in range(12)]
    # Leptonic singlet is epsilon L L e n, with unit-normalized operator.
    lepton_vertex = operator(16, plus_modes([0, 1, 2, 3]))
    lepton = -(lepton_vertex+lepton_vertex.T)
    lepton_eigenvalues = np.linalg.eigvalsh(lepton.toarray())
    z3diag = np.array([(state & 3).bit_count()-((state >> 2) & 3).bit_count()
                      for state in range(16)]) % 3
    i, j = lepton.nonzero()
    gap = min(spectrum[1], rows[1][2][0])-spectrum[0]
    return {
        "exact_inertia": exact_quark_gap(quark),
        "quark_dim": 4096, "lepton_dim": 16, "product_dim": 65536,
        "largest_quark_block": max(len(indices) for _, indices, _, _ in rows),
        "quark_ground_block": list(key),
        "quark_gap": float(gap),
        "quark_ground_residual": float(np.max(np.abs(quark @ quark_ground-spectrum[0]*quark_ground))),
        "quark_ground_energy": float(spectrum[0]),
        "quark_densities": density,
        "lepton_eigenvalue_counts": dict(Counter(map(str, lepton_eigenvalues.tolist()))),
        "lepton_gap": float(lepton_eigenvalues[1]-lepton_eigenvalues[0]),
        "nonabelian_quark_commutators_exact_zero": True,
        "lepton_triality_commutator_exact_zero": bool(np.all(z3diag[i] == z3diag[j])),
        "product_gap": float(min(gap, lepton_eigenvalues[1]-lepton_eigenvalues[0])),
    }


if __name__ == "__main__":
    print(anomaly_arithmetic())
    print(mirror_ed())
