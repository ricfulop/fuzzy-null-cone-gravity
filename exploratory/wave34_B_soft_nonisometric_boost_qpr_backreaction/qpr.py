"""Triple Venn overlap dynamics on SU(2)_2 multiplicity spaces."""

from itertools import combinations, product
from math import sqrt

import numpy as np
from scipy.linalg import eigh
import sympy as sp

from verdict import DESIGN

UNIT, SIGMA, PSI = range(3)
TREES = (((0, 1), 2), 3), ((0, (1, 2)), 3), (0, ((1, 2), 3)), (0, (1, (2, 3))), ((0, 1), (2, 3))
MOVES = {
    (0, 1): (0, 1, 2),
    (1, 2): (0, (1, 2), 3),
    (2, 3): (1, 2, 3),
    (0, 4): ((0, 1), 2, 3),
    (4, 3): (0, 1, (2, 3)),
}
F = sp.Matrix([[1, 1], [1, -1]]) * (-sp.sqrt(2) / 2)
DIAMONDS = [(0, 1, 3, 4), (0, 1, 2, 5), (0, 2, 3, 6)]
PAIRS = [(0, 1, (0, 1)), (1, 2, (0, 2)), (0, 2, (0, 3))]
PAULI = [
    np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]),
    np.diag([1, -1]),
]


def fusion(a, b):
    if a == UNIT:
        return (b,)
    if b == UNIT:
        return (a,)
    if a == b == SIGMA:
        return (UNIT, PSI)
    return (UNIT if a == b == PSI else SIGMA,)


def paths(tree, labels):
    if isinstance(tree, int):
        return [{tree: labels[tree]}]
    a, b = tree
    return [{**left, **right, tree: c} for left in paths(a, labels)
            for right in paths(b, labels) for c in fusion(left[a], right[b])]


def associator(a, b, c, d, left, right):
    if a == b == c == d == SIGMA:
        return F[int(right == PSI), int(left == PSI)]
    if (a, b, c, d) in ((SIGMA, PSI, SIGMA, PSI), (PSI, SIGMA, PSI, SIGMA)):
        return -1
    return 1


def move(s, t, bases):
    a, b, c = MOVES[s, t]
    old, new, root = (a, b), (b, c), ((a, b), c)
    return sp.Matrix(len(bases[t]), len(bases[s]), lambda j, i:
                     coefficient(bases[s][i], bases[t][j], a, b, c, old, new, root))


def coefficient(left, right, a, b, c, old, new, root):
    if any(left[k] != right[k] for k in (left.keys() & right.keys())) or left[root] != right[a, new]:
        return 0
    return associator(left[a], left[b], left[c], left[root], left[old], right[new])


def pentagons():
    tested = 0
    sigma_sector_routes = {}
    for labels in product(range(3), repeat=4):
        for charge in range(3):
            bases = [[code for code in paths(tree, labels) if code[tree] == charge]
                     for tree in TREES]
            if not bases[0]:
                continue
            matrices = {edge: move(*edge, bases) for edge in MOVES}
            long = matrices[2, 3] * matrices[1, 2] * matrices[0, 1]
            short = matrices[4, 3] * matrices[0, 4]
            if sp.simplify(long - short) != sp.zeros(*long.shape):
                raise ValueError((labels, charge, long, short))
            if any(sp.simplify(m.T * m) != sp.eye(m.cols) for m in matrices.values()):
                raise ValueError(f"nonunitary move on {labels, charge}")
            tested += 1
            if labels == (SIGMA,) * 4:
                sigma_sector_routes[str(charge)] = [[str(x) for x in row] for row in long.tolist()]
    return {"fusion_label_tuples": 81, "nonempty_total_charge_sectors": tested,
            "four_sigma_paths": sigma_sector_routes}


def embed(atoms, choices):
    operator = np.ones((1, 1))
    for a in atoms:
        operator = np.kron(operator, choices.get(a, np.eye(2)))
    return operator


def hamiltonian(atoms, g, chain=False):
    out = sum(0.13 * (a + 1) * embed(atoms, {a: PAULI[2]}) for a in atoms).astype(complex)
    edges = list(zip(atoms[:-1], atoms[1:])) if chain else combinations(atoms, 2)
    for a, b in edges:
        for i, scale in enumerate((0.73, 0.53, 0.39)):
            j = (i + 1 + (a + b) % 2) % 3
            out += (g * scale * (-1)**(a * b + i) / sqrt(len(atoms) - 1)
                    * embed(atoms, {a: PAULI[i], b: PAULI[j]}))
    return out


def evolve(matrix, psi, t):
    val, vec = eigh(matrix)
    return vec @ (np.exp(-1j*t*val) * (vec.conj().T @ psi))


def seed(atoms):
    psi = np.ones(1)
    for a in atoms:
        spinor = np.array([np.cos(0.31 + a*0.097),
                           np.exp(0.31j*a) * np.sin(0.31 + a*0.097)])
        psi = np.kron(psi, spinor)
    return psi


def reduction(rho, atoms, keep):
    take = [atoms.index(a) for a in keep]
    rest = [i for i in range(len(atoms)) if i not in take]
    n = len(atoms)
    ordered = np.transpose(rho.reshape([2]*(2*n)),
                           take + rest + [n+i for i in take+rest])
    aligned = ordered.reshape(2**len(take), 2**len(rest), 2**len(take), 2**len(rest))
    return np.trace(aligned, axis1=1, axis2=3)


def distance(a, b, spectral=False):
    if spectral:
        return float(sum(abs(np.linalg.eigvalsh(a) - np.linalg.eigvalsh(b))))
    return float(sum(abs(np.linalg.eigvalsh(a-b))))


def local_frame(atoms, diamond):
    f = np.ascontiguousarray(np.array(F, dtype=float))
    choices = {a: f @ np.diag([1., np.exp(0.23j * (a+1)*(diamond+1))])
               for a in atoms if (a + diamond) % 2}
    return embed(atoms, choices)


def compare(states, framed):
    spectra, matrices, sewing = [], [], []
    for i, j, overlap in PAIRS:
        rhos = [reduction(states[k], DIAMONDS[k], overlap) for k in (i, j)]
        dictionaries = [local_frame(overlap, k) if framed else np.eye(4) for k in (i, j)]
        spectra.append(distance(*rhos, spectral=True))
        pulled = [u.conj().T @ rho @ u for u, rho in zip(dictionaries, rhos, strict=True)]
        matrices.append(distance(*pulled))
        for k, rho in zip((i, j), pulled, strict=True):
            direct = reduction(states[k], DIAMONDS[k], (0,))
            u = local_frame((0,), k) if framed else np.eye(2)
            sewing.append(distance(reduction(rho, list(overlap), (0,)), u.conj().T @ direct @ u))
    triple = [reduction(rho, atoms, (0,)) for rho, atoms in zip(states, DIAMONDS, strict=True)]
    triple_error = max(distance(a, b, spectral=True) for a, b in combinations(triple, 2))
    return {"pair_L1_spectral_by_12_23_13": spectra, "pair_max_L1_spectral": max(spectra),
            "pair_max_trace_norm_after_pullback": max(matrices),
            "triple_max_L1_spectral": triple_error, "direct_vs_sewn_triple_trace_norm": max(sewing)}


def otoc(h, atoms, t):
    val, vec = eigh(h)
    u = (vec * np.exp(-1j*t*val)) @ vec.conj().T
    evolved = u.conj().T @ embed(atoms, {atoms[0]: PAULI[2]}) @ u
    far = embed(atoms, {atoms[-1]: PAULI[2]})
    comm = evolved @ far - far @ evolved
    return float(np.linalg.norm(comm, "fro")**2 / (2*len(u)))


def bell_control():
    # Projectors on T,a and T,b. Their maximal total acceptance is 3/2.
    bell = np.array([1, 0, 0, 1]) / sqrt(2)
    pair = np.outer(bell, bell)
    first = np.kron(pair, np.eye(2))
    reorder = np.eye(8).reshape(2, 2, 2, 8).transpose(0, 2, 1, 3).reshape(8, 8)
    total = first + reorder.T @ first @ reorder
    identity = np.eye(8)
    exact_total = sp.Matrix(np.rint(2*total).astype(int).tolist()) / 2
    charpoly = exact_total.charpoly()
    x = charpoly.gen
    assert sp.expand(charpoly.as_expr() - x**4 * (x - sp.Rational(3, 2))**2
                     * (x - sp.Rational(1, 2))**2) == 0
    triple = reduction(pair, [0, 1], (0,))
    gram = float(np.linalg.eigvalsh(total)[-1])
    # The normalized projector onto the maximum eigenspace attains the
    # symmetric acceptance bound, certifying sharpness for this objective.
    top = (total @ (total - identity/2)) / 1.5
    state = top / np.trace(top)
    return {"pair_L1_spectral": distance(pair, pair, spectral=True),
            "single_triple_marginal_error": distance(triple, np.eye(2)/2),
            "sum_projector_top_eigenvalue": gram,
            "minimax_Bell_acceptance_deficit": 0.25,
            "achieving_acceptances": [float(np.trace(proj @ state))
                                      for proj in (first, reorder.T @ first @ reorder)]}


def causal_geometry():
    """Equal-duration Minkowski diamonds whose seven membership atoms are nonempty."""
    centers = [(0, 0), (2, 0), (1, 2)]
    radius = 2
    # Atom order is triple, 12, 23, 13, 1, 2, 3.
    witnesses = [(1, 1), (1, -1), (2, 1), (0, 1), (-1, 0), (3, 0), (1, 3)]
    membership = []
    for atom, (x, y) in enumerate(witnesses):
        squared = [(x-cx)**2 + (y-cy)**2 for cx, cy in centers]
        assert radius**2 not in squared
        contained = [i+1 for i, distance in enumerate(squared) if distance < radius**2]
        assert contained == [i+1 for i, atoms in enumerate(DIAMONDS) if atom in atoms]
        membership.append(contained)
    return {"minkowski_dimensions": "2+1", "spatial_centers": centers, "half_duration": radius,
            "slice_time": 0, "region_atoms_spatial_witnesses": witnesses,
            "membership_by_atom": membership, "metric_area_assignment_derived": False}


def run_qpr():
    all_atoms = list(range(7))
    time = DESIGN["qpr"]["time"]
    rows = []
    for g in DESIGN["qpr"]["strengths"]:
        h = hamiltonian(all_atoms, g)
        psi = evolve(h, seed(all_atoms), time)
        rho = np.outer(psi, psi.conj())
        shared, independent = [], []
        for i, atoms in enumerate(DIAMONDS):
            frame = local_frame(atoms, i)
            shared.append(frame @ reduction(rho, all_atoms, atoms) @ frame.conj().T)
            local = evolve(hamiltonian(atoms, g), seed(atoms), time)
            independent.append(np.outer(local, local.conj()))
        rho_pair = reduction(rho, all_atoms, (0, 1))
        eigen = np.linalg.eigvalsh(rho_pair)
        entropy = float(-sum(p*np.log(p) for p in eigen if p > 0))
        rows.append({"g": g, "shared": compare(shared, True), "closed": compare(independent, False),
                     "global_pair_12_entropy_nats": entropy,
                     "otoc_all_to_all": otoc(h, all_atoms, time),
                     "otoc_chain": otoc(hamiltonian(all_atoms, g, chain=True), all_atoms, time)})
    recoupling = pentagons()
    bell = bell_control()
    verified = (max(r["shared"]["pair_max_trace_norm_after_pullback"] for r in rows) < 1e-12
                and max(r["shared"]["direct_vs_sewn_triple_trace_norm"] for r in rows) < 1e-12
                and max(r["shared"]["triple_max_L1_spectral"] for r in rows) < 1e-12
                and rows[0]["closed"]["pair_max_L1_spectral"] < 1e-12
                and max(r["closed"]["pair_max_L1_spectral"] for r in rows) > 0.01
                and abs(bell["sum_projector_top_eigenvalue"] - 1.5) < 1e-12
                and all(abs(p - 0.75) < 1e-12 for p in bell["achieving_acceptances"])
                and len(recoupling["four_sigma_paths"]) == 2)
    return {"geometry": causal_geometry(), "dimensions": {"ambient": 128, "each_diamond": 16, "each_pair": 4, "triple": 2},
            "rows": rows, "pentagon": recoupling, "bell_control": bell, "controls_verified": verified}
