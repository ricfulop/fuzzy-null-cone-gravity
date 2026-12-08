"""Gauss-law exact finite compactification with active matter on each slice.

There is one physical lattice cell with a spatial self-link per slice and an
open transverse chain. Each link is a two-state gauge Hilbert space. The
electric flux on each transverse link is fixed by the matter Gauss constraint.
"""

from collections import defaultdict
from itertools import combinations

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import coo_matrix, eye
from scipy.sparse.linalg import eigsh, gmres

from verdict import GATE
from wilson import MASS, R, STEP, complex_matrix, green

PARAMETERS = GATE["finite_controls"]
ELECTRIC = 0.35
MAGNETIC = 0.18


def orbital(s, chirality, flavor):
    return 8 * s + 4 * chirality + flavor


def monomial(mask, operators):
    """Apply operators in right-to-left order. True denotes creation."""
    sign = 1
    for index, create in operators:
        bit = 1 << index
        if bool(mask & bit) == create:
            return None
        if (mask & (bit - 1)).bit_count() % 2:
            sign = -sign
        mask ^= bit
    return mask, sign


def masks(width, count):
    return [sum(1 << i for i in occupied) for occupied in combinations(range(8 * width), count)]


def prefix_flux(mask, width, count):
    """Required transverse flux, with static charges at the two walls.

    In the odd probe sectors a static unit charge at slice zero compensates
    the probe charge. The right-wall probe carries a transverse Wilson line.
    """
    return [((mask & ((1 << (8 * (s + 1))) - 1)).bit_count() + 1 + (count % 2)) % 2
            for s in range(width - 1)]


def divergence_ok(before, after, width, count, vertical_flip):
    reconstructed = prefix_flux(before, width, count)
    if vertical_flip is not None:
        reconstructed[vertical_flip] ^= 1
    return reconstructed == prefix_flux(after, width, count)


def terms(width, twist):
    hops = []
    for s in range(width):
        for flavor in range(4):
            plus, minus = orbital(s, 0, flavor), orbital(s, 1, flavor)
            hops.extend([
                ([(minus, False), (plus, True)], MASS - R, 0, None),
                ([(plus, False), (minus, True)], MASS - R, 0, None),
                ([(minus, False), (plus, True)], R * np.cos(twist), 1 << s, None),
                ([(plus, False), (minus, True)], R * np.cos(twist), 1 << s, None),
                ([(plus, False), (plus, True)], np.sin(twist), 1 << s, None),
                ([(minus, False), (minus, True)], -np.sin(twist), 1 << s, None),
            ])
            if s + 1 < width:
                next_plus = orbital(s + 1, 0, flavor)
                hops.extend([
                    ([(minus, False), (next_plus, True)], STEP, 0, s),
                    ([(next_plus, False), (minus, True)], STEP, 0, s),
                ])
    return [hop for hop in hops if hop[1] != 0]


def flavor_sector(mask):
    counts = [0]*4
    while mask:
        bit = mask & -mask
        counts[(bit.bit_length() - 1) % 4] += 1
        mask ^= bit
    a, b, c, d = counts
    return a-b, c-d, a+c


def build(width, count, profile, coupling, twist=0.0, sector=None):
    matter = masks(width, count)
    if sector is not None:
        matter = [m for m in matter if flavor_sector(m) == sector]
    index = {m: i for i, m in enumerate(matter)}
    flux_size = 1 << width
    dim = len(matter) * flux_size
    rows, cols, data = [], [], []
    fluxes = range(flux_size)
    mirror = [orbital(width - 1, 1, flavor) for flavor in range(4)]
    hoppings = terms(width, twist)
    for s in range(width - 1):
        stiffness = MAGNETIC if profile == "uniform" else MAGNETIC * 0.4**s
        hoppings.append(([], -stiffness, (1 << s) | (1 << (s + 1)), None))
    exchange = [(mirror[2], False), (mirror[3], False), (mirror[1], True), (mirror[0], True)]
    hoppings.extend([(exchange, -coupling / 2, 0, None),
                     ([(i, not create) for i, create in reversed(exchange)], -coupling / 2, 0, None)])
    horizontal_electric = np.array([ELECTRIC * f.bit_count() for f in fluxes])
    electric_diag = []
    mirror_diag = []
    neutral_mirror_pair = []
    for i, m in enumerate(matter):
        occ = [bool(m & (1 << j)) for j in mirror]
        pairs = int(occ[0] and occ[1]) + int(occ[2] and occ[3])
        e = horizontal_electric + ELECTRIC * sum(prefix_flux(m, width, count))
        electric_diag.extend(e.tolist())
        mirror_diag.extend([sum(occ)] * flux_size)
        neutral_mirror_pair.extend([int(occ[0] and occ[1]) - int(occ[2] and occ[3])] * flux_size)
        col_base = i * flux_size
        for f in fluxes:
            cols.append(col_base + f)
            rows.append(col_base + f)
            data.append(e[f] - coupling * pairs)
        for ops, amplitude, flip, vertical_flip in hoppings:
            if amplitude == 0:
                continue
            result = monomial(m, ops)
            if result is None:
                continue
            target, sign = result
            if not divergence_ok(m, target, width, count, vertical_flip):
                raise AssertionError("Gauss constraint violated by a local term")
            row_base = index[target] * flux_size
            for f in fluxes:
                cols.append(col_base + f)
                rows.append(row_base + (f ^ flip))
                data.append(amplitude * sign)
    matrix = coo_matrix((data, (rows, cols)), shape=(dim, dim)).tocsr()
    matrix.eliminate_zeros()
    skew = matrix - matrix.T
    assert skew.nnz == 0
    return matrix, matter, np.array(electric_diag), np.array(mirror_diag), np.array(neutral_mirror_pair)


def low_spectrum(matrix, k):
    start = np.random.default_rng(351).normal(size=matrix.shape[0])
    values, vectors = eigsh(matrix, k=k, which="SA", tol=1e-12, v0=start)
    return values, vectors


def lowest_neutral(h, matter, width, k):
    """Keep exact eigenvalue multiplicities by diagonalizing conserved blocks."""
    span = 1 << width
    groups = defaultdict(list)
    for i, mask in enumerate(matter):
        groups[flavor_sector(mask)].extend(range(i*span, (i+1)*span))
    levels = []
    group_id = np.empty(h.shape[0], dtype=int)
    for label, group in enumerate(groups.values()):
        group_id[group] = label
    coordinate = h.tocoo()
    assert np.array_equal(group_id[coordinate.row], group_id[coordinate.col])
    for group in groups.values():
        indices = np.array(group)
        values, states = eigh(h[indices, :][:, indices].toarray(),
                              subset_by_index=(0, min(k, len(indices))-1), driver="evr")
        levels.extend((energy, indices, state) for energy, state in zip(values, states.T))
    levels.sort(key=lambda level: level[0])
    values = np.array([level[0] for level in levels[:k]])
    vectors = np.zeros((h.shape[0], k))
    for j, (_, indices, state) in enumerate(levels[:k]):
        vectors[indices, j] = state
    return values, vectors


def measure(width, profile, coupling):
    h, matter, electric, mirror, pair = build(width, 2, profile, coupling)
    values, vectors = lowest_neutral(h, matter, width, 8)
    ground = vectors[:, 0]
    span = 1 << width
    occupation = [np.dot(ground**2, np.repeat(
        [(m >> (8 * s) & 255).bit_count() for m in matter], span)) for s in range(width)]
    left = np.repeat([(m & 15).bit_count() for m in matter], span)
    n_left = float(np.dot(ground**2, left))
    residual = float(np.max(np.linalg.norm(h @ vectors - vectors * values, axis=0)))
    nz = h.tocoo()
    mixing = np.max(np.abs(nz.data * (electric[nz.row] - electric[nz.col])))
    probe = (pair - np.dot(ground**2, pair)) * ground
    pair_weights = (vectors.T @ probe)**2
    dense_check = None
    if width == 2 and coupling == 4.0:
        full, u = np.linalg.eigh(h.toarray())
        propagator = (u * np.exp(-0.73j * full)) @ u.T
        dense_check = {"eigen_agreement": np.max(np.abs(values - full[:8])),
                       "unitarity_entrywise_error": np.max(np.abs(propagator.conj().T @ propagator - np.eye(len(u)))),
                       "minimum_transfer_eigenvalue": np.exp(-0.2 * full[-1])}
        assert dense_check["eigen_agreement"] < 1e-10
    return {"width": width, "profile": profile, "coupling": coupling, "dimension": h.shape[0],
            "low_energies": values.tolist(), "neutral_gap": values[1] - values[0],
            "eigen_residual": residual, "electric_commutator_max": mixing,
            "occupation_per_slice": occupation, "left_chiral_occupation": n_left,
            "mirror_chiral_occupation": np.dot(ground**2, mirror),
            "mirror_pair_inelastic_norm_squared": np.dot(probe, probe),
            "mirror_pair_lowest_8_weights": pair_weights.tolist(), "dense_check": dense_check}


def dressed_probe(width, target_count, source_masks, target_masks, orbital_id, state):
    index = {m: i for i, m in enumerate(target_masks)}
    span = 1 << width
    output = np.zeros(len(index) * span)
    for i, m in enumerate(source_masks):
        block = state[i * span:(i + 1) * span]
        if not np.any(block):
            continue
        result = monomial(m, [(orbital_id, target_count == 3)])
        if result is not None:
            target, sign = result
            expected_xor = [int(s < orbital_id // 8) for s in range(width - 1)]
            before = prefix_flux(m, width, 2)
            after = prefix_flux(target, width, target_count)
            assert [a ^ b for a, b in zip(before, after)] == expected_xor
            j = index[target]
            output[j * span:(j + 1) * span] = sign * block
    return output


def green_control(width, profile, twist):
    """Four actual dressed probes and three imaginary frequencies, in the selected charge sectors.

    Matrix order is physical elementary, mirror elementary, followed by their
    equation-of-motion composites. Twisting the one-site compactification does
    not furnish infinite-lattice interacting momentum.
    """
    coupling = 4.0
    h0, neutral, *_ = build(width, 2, profile, coupling, twist)
    values, vectors = lowest_neutral(h0, neutral, width, 2)
    assert values[1] - values[0] > 1e-8
    e0, gs = values[0], vectors[:, 0]
    span = 1 << width
    excluded = np.repeat([flavor_sector(mask) != (0, 0, 1) for mask in neutral], span)
    assert np.linalg.norm(gs[excluded]) < 1e-10
    gs[excluded] = 0
    orbitals = [orbital(0, 0, 0), orbital(width - 1, 1, 0)]
    frequencies = PARAMETERS["green_imaginary_frequencies"] + [0.0]
    outputs = [np.zeros((4, 4), complex) for _ in frequencies]
    car = np.zeros((2, 2))
    threshold = {}
    residual = 0.0
    energy_shift = {}
    sectors = []
    lehmann = {}
    for count in (1, 3):
        charge = count - 2
        h, matter, *_ = build(width, count, profile, coupling, twist, (charge, 0, 1 + charge))
        edge, _ = low_spectrum(h, 1)
        energy_shift[count] = edge[0] - e0
        sectors.append((count, h, matter))
    # Center the addition and removal thresholds by a single chemical potential.
    mu = (energy_shift[1] - energy_shift[3]) / 2
    for count, h, matter in sectors:
        charge = count - 2
        k = eye(h.shape[0], format="csr")
        signed = charge * (h - (e0 - charge * mu) * k)
        threshold[str(charge)] = energy_shift[count] + charge * mu
        b = np.column_stack([dressed_probe(width, count, neutral, matter, i, gs) for i in orbitals])
        car += b.T @ b
        b = np.column_stack([b, signed @ b])
        if width == 2:
            poles, u = np.linalg.eigh(signed.toarray())
            amplitudes = b.T @ u
            lehmann[str(charge)] = {"poles": poles.tolist(), "amplitudes": complex_matrix(amplitudes)}
        for j, freq in enumerate(frequencies):
            if freq == 0 and threshold[str(charge)] <= 1e-8:
                outputs[j] = None
                continue
            a = 1j * freq * k - signed
            solutions = []
            for column in b.T:
                solution, status = gmres(a, column, rtol=1e-11, atol=1e-13, restart=80, maxiter=20)
                assert status == 0
                residual = max(residual, float(np.linalg.norm(a @ solution - column)))
                solutions.append(solution)
            part = b.T @ np.column_stack(solutions)
            outputs[j] += part if charge == 1 else part.T
            if width == 2:
                assert np.linalg.norm(part - green(poles, amplitudes, 1j*freq)) < 1e-8
    records = []
    for freq, response in zip(frequencies, outputs):
        record = {"omega_imag": freq, "matrix": None, "H_eff": None}
        if response is not None:
            record["matrix"] = complex_matrix(response)
            record["between_wall_elementary_magnitude"] = abs(response[0, 1])
            if freq == 0:
                record["H_eff"] = complex_matrix(np.linalg.inv(response))
                record["min_singular_elementary_R"] = np.linalg.svd(response[:2, :2], compute_uv=False)[-1]
                record["min_singular_augmented_R"] = np.linalg.svd(response, compute_uv=False)[-1]
        records.append(record)
    return {"twist_radians": twist, "width": width, "profile": profile,
            "chemical_potential": mu, "probe_sector_thresholds": threshold, "full_Lehmann": lehmann,
            "car_diagonal_error": np.max(np.abs(np.diag(car) - 1)),
            "positive_imaginary_resolvent_residual_max": residual, "responses": records}


def diagnostics():
    return {"spectra": [measure(w, p, g) for w in PARAMETERS["widths"]
                        for p in PARAMETERS["gauge_profiles"] for g in PARAMETERS["mirror_pair_couplings"]],
            "dressed_green": [green_control(w, p, t) for w in PARAMETERS["widths"]
                              for p in PARAMETERS["gauge_profiles"]
                              for t in ((0.0, np.pi / 2, np.pi) if w == 2 else (0.0,))]}
