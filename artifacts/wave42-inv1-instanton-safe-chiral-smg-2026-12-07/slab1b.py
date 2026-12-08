"""Mechanism 1B: the W35-C1 dynamical Gauss-law slab with anisotropic confining electric scaling.

The Gauss space, Wilson spinor terms, mirror pair interaction and static charges
reproduce W35-C1 (commit 2753ed23, slab.py). The only change is the electric and
magnetic coupling profile: every term is still checked against the Gauss
constraint during assembly.

Dense spectra and propagators use numpy.linalg.eigh (LAPACK divide and conquer),
the routine of the W35-C1 dense check whose time 0.73 and tau 0.2 the gate adopts.
"""

from collections import defaultdict
from itertools import combinations

import numpy as np
from numpy.linalg import eigh as dense_eigh
from scipy.linalg import eigh as scipy_eigh
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh

from verdict import GATE

SPEC = GATE["mechanism_1B"]
FIXED = SPEC["fixed"]
MASS = FIXED["wilson_mass"]
R = FIXED["wilson_r"]
STEP = FIXED["bulk_step"]
COUPLING = FIXED["mirror_pair_coupling"]
K = FIXED["magnetic_plaquette_K"]
THRESH = SPEC["thresholds"]


def design(name, width):
    """Coupling profiles: loop electric per slice, transverse electric per link, plaquette per link."""
    base = SPEC["baseline_w35c1"]
    links = width - 1
    if name == "w35c1_uniform":
        return dict(loop=[base["loop_electric"]] * width, transverse=[base["transverse_electric"]] * links,
                    plaquette=[K] * links)
    if name == "w35c1_tapered":
        return dict(loop=[base["loop_electric"]] * width, transverse=[base["transverse_electric"]] * links,
                    plaquette=[K * 0.4 ** s for s in range(links)])
    if name == "stabilized":
        stab = SPEC["stabilized_design"]
        return dict(loop=[stab["loop_electric_uniform"]] * width,
                    transverse=[0.35 * 0.4 ** s for s in range(links)],
                    plaquette=[stab["magnetic_plaquette_K_uniform"]] * links)
    if name.startswith("scan_"):
        loop = float(name.split("_", 1)[1])
        return dict(loop=[loop] * width, transverse=[0.35 * 0.4 ** s for s in range(links)],
                    plaquette=[K] * links)
    raise KeyError(name)


def orbital(s, chirality, flavor):
    return 8 * s + 4 * chirality + flavor


def monomial(mask, operators):
    """Apply operators in list order (W35-C1 convention). True denotes creation."""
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
    """W35-C1 transverse fluxes with static charges at the walls."""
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
    counts = [0] * 4
    while mask:
        bit = mask & -mask
        counts[(bit.bit_length() - 1) % 4] += 1
        mask ^= bit
    a, b, c, d = counts
    return a - b, c - d, a + c


def build(width, count, profile, twist=0.0, sector=None):
    """Sparse Gauss-space Hamiltonian; returns (H, matter, electric diagonal, mirror occupancy)."""
    couplings = design(profile, width)
    matter = masks(width, count)
    if sector is not None:
        matter = [m for m in matter if flavor_sector(m) == sector]
    index = {m: i for i, m in enumerate(matter)}
    span = 1 << width
    dim = len(matter) * span
    rows, cols, data = [], [], []
    mirror = [orbital(width - 1, 1, flavor) for flavor in range(4)]
    hoppings = terms(width, twist)
    for s in range(width - 1):
        hoppings.append(([], -couplings["plaquette"][s], (1 << s) | (1 << (s + 1)), None))
    exchange = [(mirror[2], False), (mirror[3], False), (mirror[1], True), (mirror[0], True)]
    hoppings.extend([(exchange, -COUPLING / 2, 0, None),
                     ([(i, not create) for i, create in reversed(exchange)], -COUPLING / 2, 0, None)])
    loop = np.array(couplings["loop"])
    transverse = np.array(couplings["transverse"])
    loop_electric = np.array([sum(loop[s] for s in range(width) if (f >> s) & 1) for f in range(span)])
    electric_diag, mirror_diag = [], []
    for i, m in enumerate(matter):
        occ = [bool(m & (1 << j)) for j in mirror]
        pairs = int(occ[0] and occ[1]) + int(occ[2] and occ[3])
        e = loop_electric + float(np.dot(transverse, prefix_flux(m, width, count)))
        electric_diag.extend(e.tolist())
        mirror_diag.extend([sum(occ)] * span)
        base = i * span
        for f in range(span):
            rows.append(base + f)
            cols.append(base + f)
            data.append(e[f] - COUPLING * pairs)
        for ops, amplitude, flip, vertical_flip in hoppings:
            if amplitude == 0:
                continue
            result = monomial(m, ops)
            if result is None:
                continue
            target, sign = result
            if not divergence_ok(m, target, width, count, vertical_flip):
                raise AssertionError("Gauss constraint violated by a local term")
            target_base = index[target] * span
            for f in range(span):
                cols.append(base + f)
                rows.append(target_base + (f ^ flip))
                data.append(amplitude * sign)
    matrix = coo_matrix((data, (rows, cols)), shape=(dim, dim)).tocsr()
    matrix.sum_duplicates()
    matrix.eliminate_zeros()
    return matrix, matter, np.array(electric_diag), np.array(mirror_diag)


def flavor_blocks(matter, width):
    span = 1 << width
    groups = defaultdict(list)
    for i, mask in enumerate(matter):
        groups[flavor_sector(mask)].extend(range(i * span, (i + 1) * span))
    return {key: np.array(v) for key, v in groups.items()}


def low_spectrum(matrix):
    start = np.random.default_rng(351).normal(size=matrix.shape[0])
    values = eigsh(matrix, k=1, which="SA", tol=1e-12, v0=start, return_eigenvectors=False)
    return float(values[0])


def propagator_residual(values, vectors):
    """max |U^dag U - 1| for U = V exp(-i t Lambda) V^T at the gate time t."""
    u = (vectors * np.exp(-1j * THRESH["unitarity_time"] * values)) @ vectors.T
    r = u.conj().T @ u
    r[np.diag_indices_from(r)] -= 1
    return float(np.max(np.abs(r)))


def orthogonality_residual(vectors):
    g = vectors.T @ vectors
    g[np.diag_indices_from(g)] -= 1
    return float(np.max(np.abs(g)))


def neutral_full(width, profile, keep=8, unitarity=True):
    """Full block-dense spectrum of the neutral two-particle Gauss space."""
    h, matter, electric, mirror = build(width, 2, profile)
    skew = h - h.T
    skew.eliminate_zeros()
    nz = h.tocoo()
    electric_commutator = float(np.max(np.abs(nz.data * (electric[nz.row] - electric[nz.col]))))
    blocks = flavor_blocks(matter, width)
    group_id = np.empty(h.shape[0], dtype=np.int64)
    for label, idx in enumerate(blocks.values()):
        group_id[idx] = label
    if not np.array_equal(group_id[nz.row], group_id[nz.col]):
        raise ArithmeticError("flavour blocks are not conserved")
    levels = []
    unitarity_residual = 0.0
    e_max = -np.inf
    orthogonality = 0.0
    for key, idx in sorted(blocks.items()):
        sub = h[idx, :][:, idx].toarray()
        values, vectors = dense_eigh(sub)
        e_max = max(e_max, float(values[-1]))
        if unitarity:
            unitarity_residual = max(unitarity_residual, propagator_residual(values, vectors))
            orthogonality = max(orthogonality, orthogonality_residual(vectors))
        for j in range(min(keep, len(values))):
            levels.append((float(values[j]), key, idx, vectors[:, j].copy()))
        del vectors
    levels.sort(key=lambda level: level[0])
    energies = np.array([level[0] for level in levels[:keep]])
    ground = np.zeros(h.shape[0])
    ground[levels[0][2]] = levels[0][3]
    span = 1 << width
    weight = ground ** 2
    left = np.repeat([(m & 15).bit_count() for m in matter], span)
    occupation = [float(np.dot(weight, np.repeat([(m >> (8 * s) & 255).bit_count() for m in matter], span)))
                  for s in range(width)]
    loop_flux = [float(np.dot(weight, np.tile([(f >> s) & 1 for f in range(span)], len(matter))))
                 for s in range(width)]
    residual = float(np.linalg.norm(h @ ground - energies[0] * ground))
    return {"width": width, "profile": profile, "dimension": int(h.shape[0]),
            "gauss_dimension_formula": int(2 ** width * (8 * width) * (8 * width - 1) // 2),
            "hermitian_skew_nonzeros": int(skew.nnz),
            "electric_commutator_max": electric_commutator,
            "flavor_blocks": int(len(blocks)), "largest_block": int(max(len(v) for v in blocks.values())),
            "low_energies": energies.tolist(), "neutral_gap": float(energies[1] - energies[0]),
            "ground_flavor_sector": list(levels[0][1]), "ground_residual": residual,
            "left_chiral_occupation": float(np.dot(weight, left)),
            "occupation_per_slice": occupation, "loop_flux_per_slice": loop_flux,
            "mirror_occupation": float(np.dot(weight, mirror)),
            "unitarity_entry_max": unitarity_residual if unitarity else None,
            "eigenvector_orthogonality_max": orthogonality if unitarity else None,
            "max_energy": e_max,
            "min_transfer_eigenvalue": float(np.exp(-THRESH["transfer_tau"] * e_max)),
            "e0": float(energies[0])}


def charged_threshold(width, profile, e0):
    """W35-C1 centred addition/removal threshold in the probe flavour sectors."""
    shifts = {}
    dims = {}
    for count in (1, 3):
        charge = count - 2
        h, matter, *_ = build(width, count, profile, sector=(charge, 0, 1 + charge))
        shifts[count] = low_spectrum(h) - e0
        dims[count] = int(h.shape[0])
    mu = (shifts[1] - shifts[3]) / 2
    return {"addition_energy": shifts[3], "removal_energy": shifts[1], "chemical_potential": mu,
            "threshold": shifts[3] + mu, "sector_dimensions": {str(k): v for k, v in dims.items()}}


def pure_gauge_floor(width, profile):
    """Exact gap of the loop-flux chain alone: 2 sigma_min of the TFIM Majorana matrix."""
    c = design(profile, width)
    h = np.array(c["loop"]) / 2
    j = np.array(c["plaquette"])
    m = np.diag(h) + np.diag(j, k=1)
    sigma = np.linalg.svd(m, compute_uv=False)
    return {"pure_gauge_gap": float(2 * sigma[-1]),
            "uniform_lower_bound": float(2 * (min(h) - max(j, default=0.0)))}


def scan_gap(width, profile):
    h, matter, *_ = build(width, 2, profile)
    levels = []
    for idx in flavor_blocks(matter, width).values():
        sub = h[idx, :][:, idx].toarray()
        levels.extend(scipy_eigh(sub, subset_by_index=(0, min(2, len(idx)) - 1), eigvals_only=True).tolist())
    levels.sort()
    return float(levels[1] - levels[0])


PROFILES = ("w35c1_uniform", "w35c1_tapered", "stabilized")
SCAN_LOOP = (0.35, 0.5, 0.7, 1.0, 1.4, 2.0)


def dense_check_replay(profile):
    """The W35-C1 dense check verbatim: full width-2 matrix, numpy eigh, t = 0.73, tau = 0.2."""
    h, *_ = build(2, 2, profile)
    full, u = dense_eigh(h.toarray())
    propagator = (u * np.exp(-1j * THRESH["unitarity_time"] * full)) @ u.T
    error = propagator.conj().T @ propagator - np.eye(len(u))
    return {"profile": profile, "width": 2, "lowest_two": full[:2].tolist(),
            "unitarity_entrywise_error": float(np.max(np.abs(error))),
            "minimum_transfer_eigenvalue": float(np.exp(-THRESH["transfer_tau"] * full[-1]))}


def mrrr_diagnostic(width, profile):
    """Disclosed first-sweep solver (scipy.linalg.eigh default MRRR driver): not used by the gate."""
    h, matter, *_ = build(width, 2, profile)
    unitarity = orthogonality = 0.0
    for _, idx in sorted(flavor_blocks(matter, width).items()):
        values, vectors = scipy_eigh(h[idx, :][:, idx].toarray())
        unitarity = max(unitarity, propagator_residual(values, vectors))
        orthogonality = max(orthogonality, orthogonality_residual(vectors))
    return {"width": width, "profile": profile, "unitarity_entry_max": unitarity,
            "eigenvector_orthogonality_max": orthogonality}


def run(widths=None, scan=True):
    widths = SPEC["widths"] if widths is None else widths
    records = {}
    for profile in PROFILES:
        rows = []
        for w in widths:
            rec = neutral_full(w, profile)
            rec["charged"] = charged_threshold(w, profile, rec["e0"])
            rec["pure_gauge"] = pure_gauge_floor(w, profile)
            rows.append(rec)
        records[profile] = rows
    scan_rows = []
    if scan:
        for loop in SCAN_LOOP:
            scan_rows.append({"loop_electric": loop,
                              "neutral_gaps": [scan_gap(w, f"scan_{loop}") for w in widths],
                              "pure_gauge_floor": loop - 2 * K})
    return {"widths": list(widths), "designs": records, "loop_electric_scan": scan_rows,
            "dense_check_replay": [dense_check_replay(p) for p in ("w35c1_uniform", "w35c1_tapered")],
            "mrrr_solver_diagnostic": [mrrr_diagnostic(w, "stabilized") for w in widths]}
