"""Pairwise overlap evolution in finite SU(2)_2 fusion multiplicity spaces."""
from itertools import combinations

import numpy as np
from scipy.linalg import eigh, expm

from verdict import DESIGN

X = np.array([[0, 1], [1, 0]], complex)
Y = np.array([[0, -1j], [1j, 0]], complex)
Z = np.diag([1, -1])


def local(word):
    matrix = np.eye(1)
    for site in word:
        matrix = np.kron(matrix, site)
    return matrix


def fusion_count(punctures, cut):
    adjacency = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]], dtype=object)
    left = np.linalg.matrix_power(adjacency, cut)
    right = np.linalg.matrix_power(adjacency, punctures - cut)
    return int(left[0] @ right[:, 0])


def interacting(n_overlap, n_complement, seed):
    n = n_overlap + n_complement
    rng = np.random.default_rng(seed)
    h = np.zeros((2**n, 2**n), complex)
    cross = np.zeros_like(h)
    for a, b in combinations(range(n), 2):
        for pa, pb in ((X, X), (Y, Z), (Z, X)):
            word = [np.eye(2)] * n
            word[a], word[b] = pa, pb
            term = local(word) * rng.normal() / np.sqrt(n)
            h += term
            if a < n_overlap <= b:
                cross += term
    return h, cross


def reduced_spectrum(state, overlap, complement):
    psi = state.reshape(overlap, complement)
    return np.linalg.eigvalsh(psi @ psi.conj().T)


def entropy(spectrum):
    positive = spectrum[spectrum > 1e-14]
    return float(-positive @ np.log(positive))


def trajectory(h, psi, times):
    energies, vectors = eigh(h)
    weights = vectors.conj().T @ psi
    return [vectors @ (np.exp(-1j * t * energies) * weights) for t in times]


def run():
    config = DESIGN["qpr"]
    m = config["complement_punctures"]
    env = fusion_count(m, 1)
    rows = []
    for p in config["overlap_punctures"]:
        overlap = fusion_count(p, 1)
        n_a = overlap.bit_length() - 1
        n_b = env.bit_length() - 1
        cuts = [fusion_count(p, cut) for cut in range(p + 1)]
        psi = np.zeros(overlap * env, complex)
        psi[0] = 1
        drift = np.kron(X, np.eye(overlap // 2 * env))
        for seed in config["seeds"]:
            h, coupling = interacting(n_a, n_b, seed)
            data = []
            for eta_a, eta_b in config["rapidity_pairs"]:
                def frame(eta):
                    return np.kron(
                        np.kron(expm(-1j * eta * Y / 2), np.eye(overlap // 2)),
                        np.kron(expm(-1j * eta * X / 3), np.eye(env // 2)),
                    )

                times = config["times"]
                ra, rb = frame(eta_a), frame(eta_b)
                ha = ra @ h @ ra.conj().T / np.cosh(eta_a)
                hb = rb @ h @ rb.conj().T / np.cosh(eta_b)
                paired = trajectory(hb, rb @ psi, np.asarray(times) * np.cosh(eta_b))
                first = trajectory(ha, ra @ psi, np.asarray(times) * np.cosh(eta_a))
                unpaired_h = rb @ (h + 0.23 * drift) @ rb.conj().T / np.cosh(eta_b)
                unpaired = trajectory(unpaired_h, rb @ psi, np.asarray(times) * np.cosh(eta_b))
                uncoupled = trajectory(h - coupling, psi, times)
                for t, a, b, c, d in zip(times, first, paired, unpaired, uncoupled, strict=True):
                    ea, eb, ec, ed = [reduced_spectrum(s, overlap, env) for s in (a, b, c, d)]
                    data.append({
                        "eta_pair": [eta_a, eta_b], "time": t,
                        "paired_spectral_l1": float(np.linalg.norm(ea - eb, 1)),
                        "unpaired_spectral_l1": float(np.linalg.norm(ea - ec, 1)),
                        "entropy_nats": entropy(ea),
                        "uncoupled_entropy_nats": entropy(ed),
                    })
            rows.append({
                "overlap_punctures": p, "complement_punctures": m,
                "overlap_dimension": overlap, "complement_dimension": env,
                "fiber_dimension": overlap * env, "cut_counts": cuts,
                "tensor_product_area_planck": 4 * np.log(overlap * env),
                "seed": seed, "coupling_frobenius": float(np.linalg.norm(coupling)),
                "samples": data,
            })
    return rows
