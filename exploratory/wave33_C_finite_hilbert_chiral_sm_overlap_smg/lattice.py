"""Exact finite gauge and Fock-space controls, with direct diagonalizations."""

from collections import Counter
from itertools import combinations, product

import numpy as np


def rounded(value):
    """Suppress roundoff when serializing small matrix diagnostics."""
    return round(float(value), 10) or 0.0


def transfer():
    rows = []
    for n in (8, 16, 32, 64):
        labels = np.arange(n)
        distance = (labels[:, None] - labels) % n
        hard = (np.minimum(distance, n - distance) < n // 4).astype(np.int64)
        window = (distance < n // 4).astype(np.int64)
        gram = window @ window.T + np.eye(n, dtype=np.int64)
        alternating = (-1) ** labels
        assert np.array_equal(hard @ alternating, -alternating)
        assert np.array_equal(gram @ alternating, alternating)
        assert np.array_equal(hard > 0, gram > 0)
        rows.append({
            "n": n,
            "hard_negative_witness_eigenvalue_exact": -1,
            "hard_negative_modes": int(np.count_nonzero(np.linalg.eigvalsh(hard) < -1e-9)),
            "repaired_min_eigenvalue_exact": 1,
            "hard_first_row_exact": hard[0].tolist(),
            "repaired_first_row_exact": gram[0].tolist(),
            "repaired_min_eigenvalue_ed": rounded(np.linalg.eigvalsh(gram)[0]),
        })
    return rows


def annihilator(modes, idx):
    dim = 1 << modes
    op = np.zeros((dim, dim), dtype=np.int64)
    for col in range(dim):
        if col & (1 << idx):
            sign = (-1) ** (col & ((1 << idx) - 1)).bit_count()
            op[col ^ (1 << idx), col] = sign
    return op


def vertex_block(vector):
    """A single point-split null-vector term with its six participating orbitals."""
    q = (3, 4, 5, 0)
    q2 = (0, 5, 4, 3)
    assert sum(x*y for x, y in zip(vector, q)) == 0
    assert sum(x*y for x, y in zip(vector, q2)) == 0
    operators = []
    charges = []
    alternate = []
    for occupation_change, charge, second in zip(vector, q, q2):
        for _ in range(abs(occupation_change)):
            a = annihilator(6, len(operators))
            operators.append((a, occupation_change))
            charges.append(charge)
            alternate.append(second)
    assert len(operators) == 6
    term = np.eye(64, dtype=np.int64)
    for a, sign in operators:
        term = term @ (a.T if sign > 0 else a)
    h = -(term + term.T)
    assert np.count_nonzero(h) == 2
    e, states = np.linalg.eigh(h)
    v = states[:, 0]
    cs = [a for a, _ in operators]
    max_centered_normal = max(abs(v @ (a.T @ b) @ v - (i == j)/2)
                              for i, a in enumerate(cs) for j, b in enumerate(cs))
    max_pairing = max(abs(v @ (a @ b) @ v) for a in cs for b in cs)
    for values in (charges, alternate):
        occupation_charge = [sum(charge for j, charge in enumerate(values) if s >> j & 1)
                             for s in range(64)]
        assert np.all(h * np.subtract.outer(occupation_charge, occupation_charge) == 0)
    a = cs[0]
    add, remove = a.T @ v, a @ v
    assert np.max(np.abs(h @ add)) == np.max(np.abs(h @ remove)) == 0
    desc = h @ a - a @ h
    removal_columns = np.column_stack([remove, desc @ v])
    addition_columns = np.column_stack([add, desc.T @ v])
    # At zero frequency the removal resolvent is +1 and addition is -1.
    r_zero = removal_columns.T @ removal_columns - addition_columns.T @ addition_columns
    assert np.allclose(r_zero, [[0, 1], [1, 0]])
    return {
        "elementary_R_zero_ed": rounded(r_zero[0, 0]),
        "composite_augmented_R_zero_ed": [[rounded(v) for v in row] for row in r_zero],
        "null_vector": list(vector),
        "dim": 64,
        "spectrum_exact": {"-1": 1, "0": 62, "1": 1},
        "gap_ed": rounded(e[1] - e[0]),
        "max_centered_normal_bilinear_ed": rounded(max_centered_normal),
        "max_anomalous_bilinear_ed": rounded(max_pairing),
        "lehmann_residues_ed": [rounded(add @ add), rounded(remove @ remove)],
        "ground_fock_pair": np.nonzero(abs(v) > 0.1)[0].tolist(),
    }


FK = ((0, 1, 2, 3), (0, 1, 4, 5), (0, 2, 4, 6), (0, 1, 6, 7))


def ordered_product(ops):
    result = np.eye(ops[0].shape[0], dtype=ops[0].dtype)
    for op in ops:
        result = result @ op
    return result


def fixed_point_wall():
    """Eight dimer chains and an interacting right boundary at zero overlap."""
    masks = [sum(1 << i for i in term) for term in FK]
    spans = {a ^ b ^ c ^ d for a, b, c, d in product(*[(0, m) for m in masks])}
    assert len(spans) == 16
    assert all(len(set(a) & set(b)) % 2 == 0 for a, b in combinations(FK, 2))
    assert all(any(len(set(pair) & set(term)) == 1 for term in FK)
               for pair in combinations(range(8), 2))
    cs = [annihilator(4, i).astype(complex) for i in range(4)]
    gammas = [op for c in cs for op in (c+c.T, 1j*(c.T-c))]
    hm = -sum(ordered_product([gammas[i] for i in term]) for term in FK)
    spec = np.linalg.eigvalsh(hm)
    exact = dict(sorted(Counter(rounded(x) for x in spec).items()))
    assert exact == {-4.0: 1, -2.0: 4, 0.0: 6, 2.0: 4, 4.0: 1}

    # Two opposite wall algebras after removing the fixed-point dimer factors.
    # This hybridization is an independent parameter, not a fit to a bulk chain.
    cs = [annihilator(8, i).astype(complex) for i in range(8)]
    left = [c + c.T for c in cs]
    right = [1j*(c.T-c) for c in cs]
    hright = -sum(ordered_product([right[i] for i in term]) for term in FK)
    mixing = sum(1j * a @ b for a, b in zip(left, right))
    assert np.max(np.abs((hright + mixing).imag)) == 0
    boundary = []
    for t in (0, 0.125, 0.25, 0.5, 1):
        e = np.linalg.eigvalsh(hright.real + t * mixing.real)
        boundary.append({
            "t": t,
            "ground_energy_ed": rounded(e[0]),
            "lowest_gap_ed": rounded(e[1] - e[0]),
            "lowest_16_bandwidth_ed": rounded(e[15] - e[0]),
            "gap_above_lowest_16_ed": rounded(e[16] - e[15]),
            "ground_degeneracy_within_1e_9": int(np.count_nonzero(e - e[0] < 1e-9)),
        })

    # One quadratic dimer chain. Positive one-particle energies are singular
    # values of the real left-right coupling. The other seven are identical.
    chain = []
    for width in (2, 3, 4, 6, 8):
        hop = 0.25 * np.eye(width) + np.diag(np.ones(width - 1), -1)
        values = np.linalg.svd(hop, compute_uv=False)
        chain.append({
            "width": width,
            "min_singular_value_ed": rounded(values[-1]),
            "bulk_singular_value_ed": rounded(values[-2]),
            "determinant_exact": f"1/{1 << (2*width)}",
        })
    return {
        "mirror_stabilizer_supports": [list(x) for x in FK],
        "mirror_spectrum_exact": {str(int(k)): v for k, v in exact.items()},
        "mirror_gap_exact": 2,
        "mirror_centered_bilinears_exact": 0,
        "fixed_point_chain": [{
            "width": width,
            "hilbert_dimension_exact": 1 << (8*width),
            "ground_degeneracy_exact": 16,
            "gap_above_ground_space_exact": 2,
            "independent_commuting_terms": 8*(width-1)+4,
        } for width in (2, 3, 4, 6, 8)],
        "boundary_hybridization_ed": boundary,
        "quadratic_chain_ed": chain,
    }


def smg():
    vectors = ((1, -2, 1, 2), (2, 1, -2, 1))
    k = (1, 1, -1, -1)
    assert all(sum(x*y*s for x, y, s in zip(a, b, k)) == 0 for a, b in product(vectors, repeat=2))
    first, second = [vertex_block(v) for v in vectors]
    spec = Counter()
    for (a, da), (b, db) in product(first["spectrum_exact"].items(), second["spectrum_exact"].items()):
        spec[int(a)+int(b)] += da*db
    return {
        "chiral_charge_anomaly_exact": sum(s*q*q for s, q in zip(k, (3, 4, 5, 0))),
        "c_left_minus_right_exact": sum(k),
        "null_vertex_blocks": [first, second],
        "decoupled_two_patch_dim": 4096,
        "decoupled_two_patch_spectrum_exact": {str(k): v for k, v in sorted(spec.items())},
        "wall": fixed_point_wall(),
    }


def free_overlap():
    """Free four-dimensional Wilson overlap on a 4^4 momentum grid, r=m0=1."""
    x = np.array([[0, 1], [1, 0]])
    y = np.array([[0, -1j], [1j, 0]])
    z = np.diag([1, -1])
    i2 = np.eye(2)
    gamma = [np.kron(x, i2), np.kron(y, i2), np.kron(z, x), np.kron(z, y)]
    chirality = ordered_product(gamma)
    i4 = np.eye(4)
    pplus = (i4 + chirality)/2
    max_defect = 0
    rank_histogram = Counter()
    corners = []
    sines = (0, 1, 0, -1)
    cosines = (1, 0, -1, 0)
    for p in product(range(4), repeat=4):
        w = sum(1-cosines[k] for k in p) - 1
        dw = w*i4 + 1j*sum(sines[k]*g for k, g in zip(p, gamma))
        hw = chirality @ dw
        norm = (w*w + sum(sines[k]**2 for k in p))**0.5
        phatminus = (i4 + hw/norm)/2
        max_defect = max(max_defect, np.max(np.abs(phatminus @ phatminus-phatminus)))
        fixed_theta = pplus @ gamma[3] @ phatminus
        rank = np.linalg.matrix_rank(fixed_theta, tol=1e-10)
        rank_histogram[int(rank)] += 1
        if all(k % 2 == 0 for k in p):
            corners.append({"pi_components": sum(k == 2 for k in p),
                            "wilson_mass": w, "fixed_map_rank": int(rank)})
    # Oriented north-pole count for (sin p, -w)/norm, with a declared
    # orientation. The origin is the sole preimage, with sign +1.
    degree = sum((-1)**r["pi_components"] for r in corners if r["wilson_mass"] < 0)
    return {
        "momenta": 256,
        "max_projector_defect_ed": rounded(max_defect),
        "fixed_theta_rank_histogram": {str(k): v for k, v in sorted(rank_histogram.items())},
        "corners": corners,
        "wilson_map_north_pole_degree_exact": degree,
    }
