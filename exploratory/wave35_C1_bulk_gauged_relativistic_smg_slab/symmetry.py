"""Integer exterior-algebra checks of the spinful wall vertices."""

from collections import defaultdict
from itertools import product

# Integer charges are (6Y, 3B, L). Each flavor is a two-component spinor.
Q = {(i, a): (2*i + a, (1, 1, 0)) for i, a in product(range(3), range(2))}
U = {i: (6 + i, (-4, -1, 0)) for i in range(3)}
D = {i: (9 + i, (2, -1, 0)) for i in range(3)}
L = {a: (12 + a, (-3, 0, 1)) for a in range(2)}
E, N = 14, 15
CHARGES = dict([*Q.values(), *U.values(), *D.values(), *L.values(),
                (E, (6, 0, -1)), (N, (0, 0, -1))])


def add_term(polynomial, orbitals, coefficient):
    if len(set(orbitals)) < len(orbitals):
        return
    inversions = sum(x > y for i, x in enumerate(orbitals) for y in orbitals[i+1:])
    polynomial[tuple(sorted(orbitals))] += (-1 if inversions % 2 else 1) * coefficient


def spin_pair(f, g):
    for spin in range(2):
        yield (2*f + spin, 2*g + 1-spin), (-1)**spin


def contracted(p, a, b, c, d, coefficient):
    for left, sl in spin_pair(a, b):
        for right, sr in spin_pair(c, d):
            add_term(p, left + right, coefficient * sl * sr)


def vertices():
    quark, lepton = defaultdict(int), defaultdict(int)
    proton1, proton2 = defaultdict(int), defaultdict(int)
    for a, i, j in product(range(2), range(3), range(3)):
        contracted(quark, Q[i,a][0], U[i][0], Q[j,1-a][0], D[j][0], (-1)**a)
    for a in range(2):
        contracted(lepton, L[a][0], E, L[1-a][0], N, (-1)**a)
    for i, j, k in product(range(3), repeat=3):
        if len({i, j, k}) != 3:
            continue
        sign = (-1)**sum(x > y for n, x in enumerate((i, j, k)) for y in (i, j, k)[n+1:])
        for a, b in product(range(2), repeat=2):
            contracted(proton1, Q[i,a][0], Q[j,1-a][0], Q[k,b][0], L[1-b][0], sign * (-1)**(a+b))
        contracted(proton2, U[i][0], D[k][0], U[j][0], E, sign)
    return {name: {m: c for m, c in vertex.items() if c}
            for name, vertex in zip(("V_q", "V_l", "QQQL", "uude"), (quark, lepton, proton1, proton2))}


def action(polynomial, generator):
    derivative = defaultdict(int)
    for factors, coefficient in polynomial.items():
        for i, mode in enumerate(factors):
            key, copy = divmod(mode, 2)
            for target, factor in generator.get(key, ()):
                orbitals = factors[:i] + (2*target + copy,) + factors[i+1:]
                add_term(derivative, orbitals, coefficient * factor)
    return {m: c for m, c in derivative.items() if c}


def generators():
    output = {}
    for i, j in ((0, 1), (1, 0), (1, 2), (2, 1)):
        # E_ij on the fundamental, -E_ji on the dual.
        output[f"color_{i}{j}"] = {Q[j,a][0]: [(Q[i,a][0], 1)] for a in range(2)}
        for species in (U, D):
            output[f"color_{i}{j}"][species[i][0]] = [(species[j][0], -1)]
    for i, j in ((0, 1), (1, 0)):
        output[f"weak_{i}{j}"] = {Q[k,j][0]: [(Q[k,i][0], 1)] for k in range(3)}
        output[f"weak_{i}{j}"][L[j][0]] = [(L[i][0], 1)]
    return output


def diagnostics():
    output = {}
    for name, polynomial in vertices().items():
        weights = sorted({tuple(sum(CHARGES[i//2][j] for i in m) for j in range(3)) for m in polynomial})
        commutators = {g: len(action(polynomial, t)) for g, t in generators().items()}
        assert polynomial and not any(commutators.values())
        output[name] = {"monomials": [[*m, c] for m, c in sorted(polynomial.items())],
                        "weights_6Y_3B_L": weights, "nonzero_terms_in_commutators": commutators,
                        "triality": sorted({v[2] % 3 for v in weights})}
    # The doublet representatives count one weak index each. Quarks have three colors.
    doublets = [Q[i,0][1] for i in range(3)] + [L[0][1]]
    index = [sum(charges[i] for charges in doublets) for i in (1, 2)]
    assert output["V_q"]["weights_6Y_3B_L"] == output["V_l"]["weights_6Y_3B_L"] == [(0,0,0)]
    all_vertices = vertices()
    instanton = {(): 1}
    for family in range(3):
        multiplied = defaultdict(int)
        for old, a in instanton.items():
            for monomial, b in all_vertices["QQQL"].items():
                add_term(multiplied, old + tuple(i + 32*family for i in monomial), a*b)
        instanton = dict(multiplied)
    return {"fermion_components_per_chirality_per_family": len(CHARGES),
            "vertices": output, "weak_index_one_family_3B_L": index,
            "weak_index_three_families_3B_L": [3*x for x in index],
            "unit_instanton_three_family_triality": (3*index[1]) % 3,
            "three_family_vertex_nonzero": any(instanton.values()),
            "three_family_vertex_monomial_count": sum(bool(c) for c in instanton.values()),
            "spinful_lepton_atom": lepton_atom(all_vertices["V_l"]),
            "critical_coupling_in_spatial_sm": None,
            "ssb_thermodynamic_limit_tested": False}


def lepton_atom(polynomial):
    """Spectrum of the spinful on-site lepton vertex alone in its 256-state Fock space."""
    import numpy as np
    from slab import monomial

    dim = 1 << 8
    vertex = np.zeros((dim, dim))
    for initial in range(dim):
        for factors, coefficient in polynomial.items():
            result = monomial(initial, [(i-24, True) for i in reversed(factors)])
            if result is not None:
                final, sign = result
                vertex[final, initial] += sign * coefficient
    matrix = -vertex - vertex.T
    charges = np.array([sum(CHARGES[(24+i)//2][2] for i in range(8) if (mask >> i) & 1)
                        for mask in range(dim)])
    assert not np.any(matrix * (charges[:, None] - charges))
    values, states = np.linalg.eigh(matrix)
    ground = abs(values - values[0]) < 1e-10
    charges_in_ground = states[:, ground].T @ (charges[:, None] * states[:, ground])
    return {"dimension": dim, "energy_at_unit_coupling": float(values[0]),
            "ground_degeneracy": int(sum(ground)),
            "gap_above_ground_band_at_unit_coupling": float(values[~ground][0] - values[0]),
            "ground_lepton_charge_eigenvalues": np.linalg.eigvalsh(charges_in_ground).tolist(),
            "ground_lepton_charge_projection_norm": np.linalg.norm(charges_in_ground),
            "interpretation": "All gaps of the on-site vertex scale linearly with positive coupling. The atom omits spatial kinetic terms."}
