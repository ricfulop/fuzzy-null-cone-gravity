"""Exact reduced matrices for a four-link cyclic gauge cell and its wall."""

from itertools import product

import numpy as np
from scipy.linalg import eigh, svdvals

ORDER = 8
ELECTRIC = 0.35
MAGNETIC = 0.7
SPATIAL_HOP = (0.02, 0.01, 0.01)
CHARGING = 0.1


def act(state, operators):
    """Apply ordered Fock operators (rightmost first)."""
    sign = 1
    for mode, creation in reversed(operators):
        flag = 1 << mode
        if bool(state & flag) == creation:
            return state, 0
        sign *= (-1) ** ((state & (flag - 1)).bit_count() % 2)
        state ^= flag
    return state, sign


def plus_modes(modes):
    return tuple((mode, True) for mode in modes)


def wall_cell(total, tunneling):
    # Static background N_total - 2 at vertex 0 and 2 at vertex 1.
    fermions = [state for state in range(256) if state.bit_count() == total]
    basis = list(product(fermions, range(ORDER)))
    position = {key: i for i, key in enumerate(basis)}
    h0 = np.zeros((len(basis), len(basis)))
    hopping = np.zeros_like(h0)
    gauge = np.zeros_like(h0)
    electric = -ELECTRIC * np.log((3 + 2*np.cos(2*np.pi*np.arange(ORDER)/ORDER))/5)
    exchange = ((4, True), (5, True), (7, False), (6, False))

    for column, (state, flux) in enumerate(basis):
        right_count = (state >> 4).bit_count()
        q0 = 2 - right_count
        # Link orientations 01, 12, 23, 30. Gauss = outgoing minus incoming.
        links = ((flux + q0) % ORDER, flux, flux, flux)
        gauss = tuple((links[i] - links[i-1]) % ORDER for i in range(4))
        if gauss != (q0 % ORDER, -q0 % ORDER, 0, 0):
            raise ArithmeticError("Gauss constraint")
        gauge[column, column] = sum(electric[list(links)])
        gauge[column, column] -= 3*MAGNETIC/5
        neighbor = position[state, (flux + 1) % ORDER]
        gauge[column, neighbor] -= MAGNETIC/5
        gauge[neighbor, column] -= MAGNETIC/5

        signs = [1, 1, -1, -1]
        spins = [signs[j]*(2*((state >> (4+j)) & 1)-1) for j in range(4)]
        h0[column, column] -= sum(spins[i]*spins[j] for i in range(4) for j in range(i))
        target, sign = act(state, exchange)
        if sign:
            row = position[target, flux]
            h0[row, column] -= sign
            h0[column, row] -= sign
        for i in range(4):
            target, sign = act(state, ((i, True), (i+4, False)))
            if sign:
                new_flux = (flux - 1) % ORDER
                row = position[target, new_flux]
                hopping[row, column] += sign
                hopping[column, row] += sign

    return basis, h0 + gauge + tunneling*hopping, gauge, hopping


def projected_wall(width):
    # Four identical copies of a full 2w-orbital SSH chain.
    slab = np.eye(width)/4 + np.eye(width, k=-1)
    bands = svdvals(slab)
    tunneling = bands[-1]
    basis, h, gauge, coupling = wall_cell(4, tunneling)
    energies, vectors = eigh(h)
    uncoupled, _ = eigh(h - tunneling*coupling, subset_by_index=(0, 6))
    gap0 = uncoupled[6] - uncoupled[0]
    v = 4*tunneling
    bandwidth_bound = v*v/(gap0-2*v) if gap0 > 2*v else None
    eigen_error = np.max(np.abs(h @ vectors - vectors*energies))
    evolution = (vectors * np.exp(-0.73j*energies)) @ vectors.T
    norm_error = np.max(np.abs(evolution.conj().T @ evolution - np.eye(len(h))))
    positive_transfer_min = np.exp(-0.2*energies[-1])
    # A local even mirror probe: right pair imbalance on the actual ground state.
    ground = vectors[:, 0]
    imbalance = np.array([((s >> 4) & 1) - ((s >> 6) & 1) for s, _ in basis])
    mirror_weights = np.abs(vectors.T @ (imbalance * ground))**2
    electric_diagonal = gauge.diagonal()
    electric_comm = np.max(np.abs((electric_diagonal[:, None] - electric_diagonal)*coupling))
    row = dict(width=width, gauss_dimension=len(h), unprojected_dimension=70*ORDER**4,
               ssh_tunneling=float(tunneling), ssh_trial_bound=4.0**(-width),
               bulk_single_defect_gap=float(bands[-2]), low_band_states=6,
               uncoupled_separation=float(gap0), band_width=float(energies[5]-energies[0]),
               above_band_gap=float(energies[6]-energies[5]),
               projected_weyl_gap_bound=float(gap0-2*v),
               quadratic_bandwidth_upper=None if bandwidth_bound is None else float(bandwidth_bound),
               mirror_probe_low_band_weight=float(mirror_weights[1:6].sum()),
               mirror_probe_above_band_weight=float(mirror_weights[6:].sum()),
               transfer_min_at_dt_0p2=float(positive_transfer_min),
               unitary_error=float(norm_error), eigen_residual=float(eigen_error),
               max_electric_commutator_element=float(tunneling*electric_comm),
               flux_mixing_matrix_element=MAGNETIC/5)
    return row, (basis, energies, ground)


def defect_spectra(tunneling, neutral, mode):
    basis, energies, ground = neutral
    spectra = {}
    for charge in [-1, 1]:
        other_basis, matrix, _, _ = wall_cell(4 + charge, tunneling)
        other_pos = {key: j for j, key in enumerate(other_basis)}
        probe = np.zeros(len(other_basis))
        for i, (state, flux) in enumerate(basis):
            target, sign = act(state, ((mode, charge == 1),))
            if sign:
                probe[other_pos[target, flux]] += sign*ground[i]
        spectrum, eigenvectors = eigh(matrix)
        spectra[charge] = (spectrum-energies[0], np.abs(eigenvectors.T @ probe)**2)
    return spectra


def greens(spectra, momentum, omega, charging=0):
    """Retarded Lehmann matrix for c and [H,c] in the one-defect lattice."""
    matrix = np.zeros((2, 2), dtype=complex)
    for charge, (cell_energy, weight) in spectra.items():
        energy = cell_energy + charging + 2*np.dot(SPATIAL_HOP, np.cos(momentum))
        residue_factor = -charge*energy
        column = weight/(omega-charge*energy)
        matrix += np.array([[column.sum(), column @ residue_factor],
                            [column @ residue_factor, column @ residue_factor**2]])
    return matrix


def spatial_scan(tunneling, neutral):
    probes = {}
    rows = []
    excursion = 2*sum(SPATIAL_HOP)
    cut_excursion = 2*SPATIAL_HOP[0]
    for label, mode in [('left', 0), ('right', 4)]:
        spectra = defect_spectra(tunneling, neutral, mode)
        gaps = {str(q): float(np.min(e)+CHARGING-excursion)
                for q, (e, _) in spectra.items()}
        roots = {}
        for charge, (energies, weights) in spectra.items():
            roots[str(charge)] = [
                {"p_positive": float(np.arccos(-e/cut_excursion)),
                 "positive_root_velocity": float(-charge*np.sqrt(cut_excursion**2-e**2)),
                 "elementary_weight": float(weight)}
                for e, weight in zip(energies, weights) if abs(e) < cut_excursion
            ]
        probes[label] = {
            "charged_all_momentum_sector_gap": gaps,
            "elementary_sum_rule": float(sum(w.sum() for _, w in spectra.values())),
            "stationary_zero_frequency_root_pairs_at_transverse_pi_over_2": roots,
            "stationary_all_zone_surface_weight": float(sum(
                weight[np.abs(energies) < excursion].sum()
                for energies, weight in spectra.values()
            )),
            "stationary_total_low_weight": sum(r["elementary_weight"]
                                               for pairs in roots.values() for r in pairs),
            "poles": {str(q): [[float(a), float(b)] for a, b in zip(e, w)]
                      for q, (e, w) in spectra.items()},
        }
        if min(gaps.values()) <= 0:
            raise ArithmeticError("Charged variant has a zero-frequency crossing")
        cube = [greens(spectra, momentum, 0, CHARGING).real
                for momentum in product(np.linspace(-np.pi, np.pi, 9), repeat=3)]
        probes[label]["charged_cube_extrema"] = {
            "grid_shape": [9, 9, 9],
            "max_abs_R00": max(abs(float(r[0, 0])) for r in cube),
            "max_abs_determinant_plus_one": max(abs(float(np.linalg.det(r))+1) for r in cube),
        }
        for p in np.linspace(-np.pi, np.pi, 129):
            r = greens(spectra, (p, np.pi/2, np.pi/2), 0, CHARGING).real
            rows.append(dict(face=label, p=float(p), R00=float(r[0, 0]),
                             R01=float(r[0, 1]), R11=float(r[1, 1]),
                             determinant=float(np.linalg.det(r))))
    return dict(hopping=SPATIAL_HOP, charging=CHARGING, rows=rows, probes=probes)


if __name__ == "__main__":
    for width in range(2, 7):
        data, neutral = projected_wall(width)
        print(data)
        if width == 4:
            spatial = spatial_scan(data["ssh_tunneling"], neutral)
            print({label: probe["charged_all_momentum_sector_gap"]
                   for label, probe in spatial["probes"].items()})
