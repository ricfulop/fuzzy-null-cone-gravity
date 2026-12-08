"""Thermal trace moment evaluation in independent energy eigenbases."""
from math import pi
import numpy as np

from hopf import boost, qgn, series


def evaluate(factors):
    """Diagonalize each factor, then form product Gibbs weights and trace moments."""
    spectra, angular = [], []
    stationarity = 0.
    for x, l in factors:
        e, u = np.linalg.eigh(x)
        rotated = u.conj().T @ l @ u
        spectra.append(e)
        angular.append(rotated)
        g = np.exp(-2 * pi * (e - e.min()))
        if np.linalg.norm(x):
            rho = (u * (g / g.sum())) @ u.conj().T
            stationarity = max(stationarity, float(np.linalg.norm(x @ rho - rho @ x) /
                                                   (np.linalg.norm(x) * np.linalg.norm(rho))))
    partition, ground = 1., 0.
    moments = np.zeros(4)
    diagonal_mean = 0.
    for energies, lmat in zip(spectra, angular):
        delta = energies[:, None] - energies
        # Y=-i[L,X], hence [X,Y]=i(delta E)^2 L entrywise.
        norm = np.abs(lmat) ** 2
        weight = np.exp(-2 * pi * (energies - energies.min()))
        total = weight.sum()
        partition *= total
        ground += energies.min()
        l2 = norm.sum(axis=1)
        y2 = (norm * delta**2).sum(axis=1)
        d2 = (norm * (1 + delta**2)**2).sum(axis=1)
        ld = np.einsum("ij,ij->i", lmat.conj(), (1 + delta**2) * lmat).real
        moments += np.array([weight @ v for v in (l2, y2, d2, ld)]) / total
        # Product Gibbs states factorize. Cross terms are diagonal for the Kronecker sum.
        mean = float(weight @ np.diag(lmat).real / total)
        moments += 2 * diagonal_mean * mean * np.array([1, 0, 1, 1])
        diagonal_mean += mean
    energies = spectra[0]
    for e in spectra[1:]:
        energies = (energies[:, None] + e).ravel()
    index = np.linspace(0, len(energies) - 1, min(29, len(energies)), dtype=int)
    selected = energies[index]
    log_weight = -2 * pi * (selected - energies.min())
    shifted = log_weight[None, :] - 2 * pi * (selected[:, None] - selected)
    kms = np.max(np.abs(np.exp(log_weight[:, None]) - np.exp(shifted)))
    return partition, ground, moments * partition, stationarity, float(kms)


def thermal_audit():
    rows = []

    def record(model, p, word, blocks, floor):
        if not blocks:
            return
        data = [evaluate(factors) for factors in blocks]
        absolute_min = min(x[1] for x in data)
        factor = [np.exp(-2 * pi * (x[1] - absolute_min)) for x in data]
        normalizer = sum(v[0] * f for v, f in zip(data, factor))
        l2, y2, d2, ld = sum(v[2] * f for v, f in zip(data, factor)) / normalizer
        rows.append({"model": model, "p": p, "word": word, "floor": floor,
                     "identity": float(abs(ld - l2 - y2) / (l2 + y2)),
                     "stationarity": max(x[3] for x in data), "kms": max(x[4] for x in data),
                     "L_rms": float(np.sqrt(l2)), "D_rms": float(np.sqrt(d2))})

    for p in (8, 12, 16, 24, 32, 48, 64):
        for word, low in (("gg", 8), ("gf", 5), ("g", 4), ("f", 1)):
            modules = list(range(low, p, 2)) if len(word) == 2 else [low]
            record("H", p, word, [[boost(series(m, p))] for m in modules], low / 2)
    for p in (8, 12, 16, 24, 32):
        for word, b in (("gg", 4), ("gf", 1)):
            record("U", p, word, [[boost(series(4, p)), boost(series(b, p))]], 0)
    for p in (7, 8, 9):
        for word, b in (("gg", 4), ("gf", 1)):
            # The 2B shell cutoff on the odd ladder is p-3/2.
            record("G", p, word, [[qgn(m, 2 * p - 2 - m, p)[1:] for m in (4, b)]], 0)
    return rows
