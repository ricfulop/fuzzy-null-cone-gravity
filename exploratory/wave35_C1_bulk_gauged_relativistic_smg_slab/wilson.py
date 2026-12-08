"""Free open-boundary Wilson–Dirac Hamiltonian and exact spectral representation."""

from itertools import product

import numpy as np
from scipy.linalg import eigh, svdvals

from verdict import GATE

PARAMETERS = GATE["finite_controls"]
MASS = PARAMETERS["wilson_mass"]
R = PARAMETERS["wilson_r"]
STEP = PARAMETERS["bulk_step"]
PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])


def blocks(width, momentum):
    p = np.asarray(momentum)
    mass = MASS - R * np.sum(1 - np.cos(p))
    d = mass * np.eye(width) + STEP * np.eye(width, k=-1)
    a = np.array([[np.sin(p[0])]]) if len(p) == 1 else -np.einsum("a,aij->ij", np.sin(p), PAULI)
    return d, a


def hamiltonian(width, momentum):
    d, a = blocks(width, momentum)
    onsite = np.kron(np.eye(width), a)
    upper_right = np.kron(d, np.eye(len(a)))
    return np.block([[onsite, upper_right], [upper_right.T, -onsite]])


def complex_matrix(matrix):
    return {"real": matrix.real.tolist(), "imag": matrix.imag.tolist()}


def projected_spectrum(width, momentum, face):
    """Residue amplitudes for (wall elementary spinor, its equation of motion)."""
    h = hamiltonian(width, momentum)
    energies, vectors = eigh(h)
    spin = len(h) // (2 * width)
    offset = 0 if face == "physical" else len(h) - spin
    elementary = vectors[offset:offset + spin]
    return energies, np.concatenate((elementary, elementary * energies))


def green(energies, amplitudes, z):
    return (amplitudes / (z - energies)) @ amplitudes.conj().T


def diagnostics():
    rows = []
    for width in PARAMETERS["widths"]:
        for dims in (1, 3):
            corners = []
            for corner in product((0, 1), repeat=dims):
                p = np.pi * np.asarray(corner)
                d, _ = blocks(width, p)
                sigma = svdvals(d)
                corners.append({"corner_over_pi": corner, "lowest_positive_E": sigma[-1],
                                "next_transverse_E": sigma[-2]})
            rows.append({"width": width, "dimension": dims, "corners": corners,
                         "origin_tunneling_variational_bound": MASS**width})
    cuts = []
    width = 4
    for dims in (1, 3):
        for k in np.linspace(-np.pi, np.pi, 129):
            p = [k] + [0.0] * (dims - 1)
            for face in ("physical", "mirror"):
                poles, amps = projected_spectrum(width, p, face)
                cuts.append({"dimension": dims, "p": k, "face": face, "poles": poles.tolist(),
                             "amplitudes": complex_matrix(amps),
                             "inverse_R_at_zero": complex_matrix(np.linalg.inv(green(poles, amps, 0)))})
    return {"width_corners": rows, "axis_cut_width4": cuts}
