"""Mechanism 1A: exact sector diagonalization of the three-family triality-safe mirror.

H(kappa) = sum_f [-(V_q,f + h.c.) - (V_l,f + h.c.)] - (kappa/N_T)(T + T^dag) acts on the
2^48-dimensional on-site Fock space of three Standard Model families with nu_R.
"""

from fractions import Fraction
from itertools import combinations, product

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import coo_matrix, csr_matrix, diags
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import LinearOperator, eigsh

import algebra as A
from verdict import GATE

SPEC = GATE["mechanism_1A"]
N_T = Fraction(SPEC["N_T"])
KAPPA_CONTROL = Fraction(SPEC["kappa_control"])
KAPPA_CERTIFIED = [Fraction(k) for k in SPEC["kappa_certified"]]
KAPPA_SECTOR = [Fraction(k) for k in SPEC["kappa_sector_only_supplementary"]]
THRESH = SPEC["thresholds"]
FAMILY_DIM = 1 << A.FAMILY_MODES
CHAIN = (-2, -1, 0, 1, 2)
W34C_QUARK_GROUND = -8.74456264653803


# ------------------------------------------------------------ single family

def family_labels():
    states = np.arange(FAMILY_DIM)
    bits = (states[:, None] >> np.arange(A.FAMILY_MODES)) & 1
    q = bits[:, 0:6].sum(1)
    u = bits[:, 6:9].sum(1)
    d = bits[:, 9:12].sum(1)
    colour = np.stack([bits[:, 2 * i] + bits[:, 2 * i + 1] - bits[:, 6 + i] - bits[:, 9 + i]
                       for i in range(3)], axis=1)
    lep_a = bits[:, 12] - bits[:, 14]
    lep_b = bits[:, 13] - bits[:, 14]
    lep_c = bits[:, 15] - bits[:, 14]
    t3 = sum(A.weak_t3_doubled(k) * bits[:, k] for k in range(A.FAMILY_MODES))
    lepton_number = bits[:, 12] + bits[:, 13] - bits[:, 14] - bits[:, 15]
    baryon3 = q - u - d
    return dict(bits=bits, q=q, u=u, d=d, colour=colour, a=lep_a, b=lep_b, c=lep_c,
                t3=t3, L=lepton_number, B3=baryon3)


def block_states(labels, n):
    lab = labels
    mask = ((lab["q"] - 2 * lab["u"] == 3 * n) & (lab["u"] == lab["d"])
            & (lab["colour"][:, 0] == lab["colour"][:, 1]) & (lab["colour"][:, 1] == lab["colour"][:, 2])
            & (lab["c"] == 0) & (lab["a"] + lab["b"] == n))
    return np.nonzero(mask)[0]


def poly_matrix(poly, sources, targets):
    """Matrix of a creation polynomial from basis `sources` to basis `targets` (exact ints)."""
    index = {int(s): i for i, s in enumerate(targets)}
    m = np.zeros((len(targets), len(sources)), dtype=np.int64)
    for j, s in enumerate(sources):
        for tgt, amp in A.apply_poly(int(s), poly).items():
            if tgt not in index:
                raise ArithmeticError("operator leaves the declared block")
            m[index[tgt], j] += amp
    return m


def family_hamiltonian(states):
    vq = poly_matrix(A.quark_quartic(), states, states)
    vl = poly_matrix(A.lepton_quartic(), states, states)
    return -(vq + vq.T) - (vl + vl.T)


def exact_negative_inertia(matrix, shift):
    """Exact rational LDL^T inertia of matrix + shift*I with fail-closed zero pivots."""
    rows = [[Fraction(int(v)) + (shift if i == j else 0) for j, v in enumerate(r)]
            for i, r in enumerate(matrix)]
    negative = 0
    for i, row in enumerate(rows):
        pivot = row[i]
        if pivot == 0:
            raise ArithmeticError("zero pivot in exact inertia")
        negative += pivot < 0
        for j in range(i + 1, len(rows)):
            if row[j]:
                ratio = row[j] / pivot
                for k in range(j, len(rows)):
                    rows[j][k] -= ratio * row[k]
    return negative


def single_family_replay():
    """W34-C on-site mirror: quark ground energy, exact gap certificate, lepton spectrum."""
    quark_states = np.arange(1 << 12)
    vq = np.zeros((4096, 4096), dtype=np.int64)
    poly = A.quark_quartic()
    for s in quark_states:
        for tgt, amp in A.apply_poly(int(s), poly).items():
            vq[tgt, s] += amp
    hq = -(vq + vq.T)
    count, labels = connected_components(csr_matrix(hq), directed=False)
    inertia = [0, 0]
    sizes = []
    for comp in range(count):
        idx = np.nonzero(labels == comp)[0]
        sizes.append(len(idx))
        sub = hq[np.ix_(idx, idx)]
        for j, shift in enumerate((Fraction(17, 2), Fraction(15, 2))):
            inertia[j] += exact_negative_inertia(sub, shift)
    ground = None
    for comp in range(count):
        idx = np.nonzero(labels == comp)[0]
        vals = np.linalg.eigvalsh(hq[np.ix_(idx, idx)].astype(float))
        ground = vals[0] if ground is None else min(ground, vals[0])
    vl = np.zeros((16, 16), dtype=np.int64)
    vl[15, 0] = 1  # L^1 L^2 e nu acting on the empty lepton state, ordered product sign +1
    hl = -(vl + vl.T)
    lepton = np.linalg.eigvalsh(hl.astype(float))
    return {"quark_components": int(count), "max_component_size": int(max(sizes)),
            "negative_inertia_below_-17/2": inertia[0], "negative_inertia_below_-15/2": inertia[1],
            "quark_ground_energy": float(ground),
            "quark_ground_matches_W34C": abs(float(ground) - W34C_QUARK_GROUND) < 1e-12,
            "lepton_spectrum": sorted(set(np.round(lepton, 12).tolist())),
            "lepton_gap": float(lepton[1] - lepton[0]),
            "family_ground_energy": float(ground + lepton[0]),
            "family_gap_exact": "1 (lepton excitation; quark gap > 1 by exact inertia)"}


# ------------------------------------------------------------ chain blocks

def chain_blocks():
    labels = family_labels()
    blocks = {n: block_states(labels, n) for n in CHAIN}
    ham = {n: family_hamiltonian(blocks[n]) for n in CHAIN}
    iso = {}
    for b, c in ((0, 0), (0, 1), (1, 1)):
        poly = A.isovector(b, c)
        for n in CHAIN[:-1]:
            iso[(b, c, n)] = poly_matrix(poly, blocks[n], blocks[n + 1])
    return labels, blocks, ham, iso


class Sector:
    """Ground chain S: direct sum over n of B(n)^{(x)3} with total 2T3 = 0."""

    def __init__(self):
        self.labels, self.blocks, self.ham, self.iso = chain_blocks()
        self.t3 = {n: self.labels["t3"][self.blocks[n]] for n in CHAIN}
        self.lookup, self.offset, self.triples = {}, {}, {}
        start = 0
        for n in CHAIN:
            t = self.t3[n]
            mask = (t[:, None, None] + t[None, :, None] + t[None, None, :]) == 0
            idx = np.argwhere(mask)
            table = -np.ones(mask.shape, dtype=np.int64)
            table[tuple(idx.T)] = start + np.arange(len(idx))
            self.lookup[n], self.offset[n], self.triples[n] = table, start, idx
            start += len(idx)
        self.dim = start
        self.h0 = self._h0()
        self.t = self._dodecic()

    def _h0(self):
        rows, cols, vals = [], [], []
        for n in CHAIN:
            h = self.ham[n]
            table = self.lookup[n]
            r_idx, c_idx = np.nonzero(h)
            if len(r_idx) == 0:
                continue
            for axis in range(3):
                src = np.moveaxis(table, axis, 0)
                rr = src[r_idx].reshape(len(r_idx), -1)
                cc = src[c_idx].reshape(len(c_idx), -1)
                vv = np.repeat(h[r_idx, c_idx], rr.shape[1]).reshape(rr.shape)
                keep = (rr >= 0) & (cc >= 0)
                if np.any((rr >= 0) != (cc >= 0)):
                    raise ArithmeticError("family Hamiltonian changes total T3")
                rows.append(rr[keep]); cols.append(cc[keep]); vals.append(vv[keep])
        h0 = coo_matrix((np.concatenate(vals).astype(float),
                         (np.concatenate(rows), np.concatenate(cols))), shape=(self.dim, self.dim)).tocsr()
        h0.sum_duplicates()
        return h0

    def _dodecic(self):
        rows, cols, vals = [], [], []
        for n in CHAIN[:-1]:
            src_table, dst_table = self.lookup[n], self.lookup[n + 1]
            for sign, *pairs in A.t_hooft_terms():
                mats = [self.iso[(min(b, c), max(b, c), n)] for b, c in pairs]
                nz = [np.nonzero(m) for m in mats]
                r = np.ix_(nz[0][0], nz[1][0], nz[2][0])
                c = np.ix_(nz[0][1], nz[1][1], nz[2][1])
                rr = dst_table[r]
                cc = src_table[c]
                vv = (sign * mats[0][nz[0]][:, None, None] * mats[1][nz[1]][None, :, None]
                      * mats[2][nz[2]][None, None, :])
                if np.any((rr >= 0) != (cc >= 0)):
                    raise ArithmeticError("dodecic term changes total T3")
                keep = rr >= 0
                rows.append(rr[keep]); cols.append(cc[keep]); vals.append(vv[keep])
        t = coo_matrix((np.concatenate(vals).astype(float), (np.concatenate(rows), np.concatenate(cols))),
                       shape=(self.dim, self.dim)).tocsr()
        t.sum_duplicates()
        t.eliminate_zeros()
        return t

    def basis_family_states(self):
        """(dim, 3) array of single-family Fock states for every sector basis vector."""
        out = np.zeros((self.dim, 3), dtype=np.int64)
        for n in CHAIN:
            o, idx = self.offset[n], self.triples[n]
            out[o:o + len(idx)] = self.blocks[n][idx]
        return out

    def hamiltonian(self, kappa):
        lam = float(kappa / N_T)
        tt = self.t + self.t.T
        return (self.h0 - lam * tt).tocsr()


# ------------------------------------------------------------ observables

def mode_occupations(family_states):
    """(dim, 48) occupation matrix with global mode index 16 f + k."""
    occ = np.zeros((family_states.shape[0], 48), dtype=np.int8)
    for f in range(3):
        occ[:, 16 * f:16 * f + 16] = (family_states[:, f:f + 1] >> np.arange(16)) & 1
    return occ


def charges(occ):
    lepton = occ[:, [12, 13, 28, 29, 44, 45]].sum(1) - occ[:, [14, 15, 30, 31, 46, 47]].sum(1)
    quark = np.concatenate([np.arange(0, 6) + 16 * f for f in range(3)])
    anti = np.concatenate([np.arange(6, 12) + 16 * f for f in range(3)])
    baryon3 = occ[:, quark].sum(1) - occ[:, anti].sum(1)
    y6 = sum(A.local_charges(k % 16)[0] * occ[:, k].astype(np.int64) for k in range(48))
    return lepton.astype(np.int64), baryon3.astype(np.int64), y6


def lowest_pair(h, seed):
    """Ground state by Lanczos and the next level by deflated Lanczos (multiplicity-safe)."""
    v0 = np.random.default_rng(seed).normal(size=h.shape[0])
    e, v = eigsh(h, k=1, which="SA", tol=1e-13, v0=v0, maxiter=20000)
    ground, vec = float(e[0]), v[:, 0]
    vec = vec / np.linalg.norm(vec)
    if vec[np.argmax(np.abs(vec))] < 0:
        vec = -vec
    residual = float(np.linalg.norm(h @ vec - ground * vec))
    shift = 50.0
    def matvec(x):
        x = np.asarray(x).ravel()
        return h @ x + shift * vec * (vec @ x)

    deflated = LinearOperator(h.shape, matvec=matvec, dtype=float)
    e1, _ = eigsh(deflated, k=1, which="SA", tol=1e-13,
                  v0=np.random.default_rng(seed + 1).normal(size=h.shape[0]), maxiter=20000)
    return ground, vec, float(e1[0]), residual


def label_shift_report():
    """Every bilinear and every single-family Delta B = Delta L = 1 operator leaves S."""
    def shift_vector(created, annihilated):
        delta = np.zeros((3, 8), dtype=np.int64)
        total_t3 = 0
        for sign, modes in ((1, created), (-1, annihilated)):
            for m in modes:
                f, k = divmod(m, 16)
                row = delta[f]
                row[0] += sign * (k < 6) - 2 * sign * (6 <= k < 9)       # q - 2u
                row[1] += sign * (6 <= k < 9) - sign * (9 <= k < 12)      # u - d
                cw = A.colour_weight(k)
                row[2] += sign * (cw[0] - cw[1]); row[3] += sign * (cw[1] - cw[2])
                row[4] += sign * (k == 12) - sign * (k == 14)             # a
                row[5] += sign * (k == 13) - sign * (k == 14)             # b
                row[6] += sign * (k == 15) - sign * (k == 14)             # c
                total_t3 += sign * A.weak_t3_doubled(k)
        return delta, total_t3

    def stays_in_sector(delta, total_t3):
        # S is invariant under shifts of the form (3m, 0, 0, 0, a_f, b_f, 0) common to all families
        # with a_f + b_f = m and zero total T3; anything else maps S to an orthogonal sector.
        if total_t3 != 0:
            return False
        if np.any(delta[:, 1:4] != 0) or np.any(delta[:, 6] != 0):
            return False
        m = delta[:, 0]
        if not (m[0] == m[1] == m[2]) or m[0] % 3:
            return False
        return bool(np.all(delta[:, 4] + delta[:, 5] == m // 3))

    counts = {"normal_offdiagonal": 0, "anomalous": 0, "leaving_sector": 0}
    for k, l in combinations(range(48), 2):
        for kind, created, annihilated in (("normal_offdiagonal", [k], [l]), ("anomalous", [], [k, l])):
            counts[kind] += 1
            if not stays_in_sector(*shift_vector(created, annihilated)):
                counts["leaving_sector"] += 1
    proton = {}
    for name, poly in A.proton_operators().items():
        verdicts = []
        for f in range(3):
            for modes in A.shift(poly, f):
                verdicts.append(stays_in_sector(*shift_vector(list(modes), [])))
        proton[name] = {"monomials_checked": len(verdicts), "any_monomial_preserves_sector": any(verdicts)}
    return counts, proton


def analyse(sector, kappa, occ, lepton, baryon3, seed):
    h = sector.hamiltonian(kappa)
    ground, vec, first, residual = lowest_pair(h, seed)
    lowest = np.sort(eigsh(h, k=6, which="SA", tol=1e-12,
                           v0=np.random.default_rng(seed + 2).normal(size=h.shape[0]),
                           return_eigenvectors=False))
    weight = vec ** 2
    density = weight @ occ
    tvec = sector.t @ vec
    instanton = float(vec @ tvec)
    lam = float(kappa / N_T)
    comm_l = h @ (lepton * vec) - lepton * (h @ vec)
    comm_b = h @ (baryon3 * vec) - baryon3 * (h @ vec)
    return {"kappa": str(kappa), "lambda": lam, "ground_energy": ground, "sector_first_excited": first,
            "sector_gap": first - ground, "lanczos_lowest_six": lowest.tolist(),
            "ground_residual": residual,
            "instanton_vertex_expectation": instanton,
            "instanton_vertex_norm_on_ground": float(np.linalg.norm(tvec)),
            "commutator_H_L_on_ground_norm": float(np.linalg.norm(comm_l)),
            "commutator_H_B_on_ground_norm": float(np.linalg.norm(comm_b) / 3.0),
            "max_abs_centered_density": float(np.max(np.abs(density - 0.5))),
            "ground_L_mod3_weights": [float(weight[(lepton % 3) == r].sum()) for r in range(3)],
            "ground_B_minus_L_spread": [int((baryon3 - 3 * lepton)[weight > 1e-30].min()),
                                         int((baryon3 - 3 * lepton)[weight > 1e-30].max())]}


def selection_rules(sector, lepton, baryon3):
    out = {}
    for name, m in (("H0", sector.h0.tocoo()), ("T", sector.t.tocoo())):
        dl = lepton[m.row] - lepton[m.col]
        db = baryon3[m.row] - baryon3[m.col]
        out[name] = {"nonzeros": int(m.nnz), "delta_L_values": sorted(set(dl.tolist())),
                     "delta_3B_values": sorted(set(db.tolist())),
                     "triality_preserved": bool(np.all(dl % 3 == 0)),
                     "B_minus_L_preserved": bool(np.all(db == 3 * dl))}
    return out


def norm_certificate():
    """Exact rational upper bounds on ||V^{bc}||^2 and the resulting N_T inequality."""
    modes = [0, 1, 2, 3, 4, 5, 12, 13]
    states = [sum(1 << modes[k] for k in range(8) if (s >> k) & 1) for s in range(256)]
    bounds = {(0, 0): Fraction(4801, 100), (0, 1): Fraction(2401, 100), (1, 1): Fraction(4801, 100)}
    out = {}
    for (b, c), bound in bounds.items():
        m = poly_matrix(A.isovector(b, c), states, states)
        g = m.T @ m
        count, labels = connected_components(csr_matrix(g), directed=False)
        negatives = 0
        for comp in range(count):
            idx = np.nonzero(labels == comp)[0]
            negatives += exact_negative_inertia(-g[np.ix_(idx, idx)], bound)
        top = float(np.linalg.eigvalsh(g.astype(float))[-1])
        out[f"V{b}{c}"] = {"rational_bound_norm_squared": str(bound), "negative_pivots": negatives,
                           "certified": negatives == 0, "numerical_norm_squared": top}
    a, bb = Fraction(2401, 100), Fraction(4801, 100)
    # N_T >= 2 sqrt(a) (2 a + 6 b)  <=>  4 a (2a + 6b)^2 <= N_T^2.
    lhs = 4 * a * (2 * a + 6 * bb) ** 2
    out["N_T_inequality"] = {"lhs_4a(2a+6b)^2": str(lhs), "N_T_squared": str(N_T ** 2),
                             "holds": lhs <= N_T ** 2,
                             "exact_norm_sum_value": "1344 sqrt(6) = 3292.11..."}
    return out


def minimal_order_enumeration(max_degree=12):
    """Brute-force minimal degree of U(1)_L-breaking, triality-invariant local operators."""
    best = {"Z3_parity_integerB": None, "Z3_parity_integerB_hypercharge": None,
            "plus_B_minus_L": None, "plus_B_minus_L_hypercharge": None}
    rng = range(-max_degree, max_degree + 1)
    for xq, xu, xd in product(rng, repeat=3):
        dq = abs(xq) + abs(xu) + abs(xd)
        if dq > max_degree:
            continue
        b3 = xq - xu - xd
        if b3 % 3:
            continue
        for xl, xe, xn in product(range(-max_degree + dq, max_degree - dq + 1), repeat=3):
            deg = dq + abs(xl) + abs(xe) + abs(xn)
            if deg > max_degree or deg % 2:
                continue
            dl = xl - xe - xn
            if dl == 0 or dl % 3:
                continue
            y = xq - 4 * xu + 2 * xd - 3 * xl + 6 * xe
            for key, ok in (("Z3_parity_integerB", True), ("Z3_parity_integerB_hypercharge", y == 0),
                            ("plus_B_minus_L", b3 == 3 * dl),
                            ("plus_B_minus_L_hypercharge", b3 == 3 * dl and y == 0)):
                if ok and (best[key] is None or deg < best[key]):
                    best[key] = deg
    return best


def run():
    replay = single_family_replay()
    sector = Sector()
    fam = sector.basis_family_states()
    occ = mode_occupations(fam)
    lepton, baryon3, y6 = charges(occ)
    blocks = {str(n): int(len(sector.blocks[n])) for n in CHAIN}
    e0 = replay["family_ground_energy"]
    rows = []
    for j, kappa in enumerate([KAPPA_CONTROL] + KAPPA_CERTIFIED + KAPPA_SECTOR):
        row = analyse(sector, kappa, occ, lepton, baryon3, 4200 + 10 * j)
        other = 3 * e0 + 1 - float(kappa) - row["ground_energy"]
        weyl = 1 - 2 * float(kappa)
        row["certified"] = kappa < 1
        row["other_sector_margin"] = other
        # Frozen certificate: Weyl for kappa < 1/2; other sectors >= 3 e0 + 1 - kappa against E0.
        row["certified_gap_lower_bound"] = (max(weyl, min(row["sector_gap"], other))
                                            if kappa < 1 else None)
        # Lanczos-free bound: E1 >= 3 e0 + 1 - kappa (Weyl, ||lambda (T + T^dag)|| <= kappa) and
        # E0 <= <psi0|H|psi0> = 3 e0, because T shifts L by 3 and psi0 has definite L.
        row["rigorous_gap_lower_bound"] = str(1 - kappa) if kappa < 1 else None
        row["variational_margin"] = 3 * e0 - row["ground_energy"]
        rows.append(row)
    bilinears, proton = label_shift_report()
    t_report = A.invariance_report(A.t_hooft_vertex())
    sextic = A.invariance_report(A.singlet_sextic(), families=2)
    return {
        "single_family_replay": replay,
        "block_dimensions": blocks,
        "sector_dimension": int(sector.dim),
        "sector_hypercharge_values": sorted(set(y6.tolist())),
        "h0_nonzeros": int(sector.h0.nnz), "dodecic_nonzeros_in_sector": int(sector.t.nnz),
        "h0_symmetric": bool(abs(sector.h0 - sector.h0.T).max() == 0),
        "selection_rules": selection_rules(sector, lepton, baryon3),
        "spectra": rows,
        "bilinear_label_shifts": bilinears,
        "proton_operator_sector_test": proton,
        "dodecic_invariance": t_report,
        "sextic_invariance": sextic,
        "quartic_invariance": {"quark": A.invariance_report(A.quark_quartic(), families=1),
                               "lepton": A.invariance_report(A.lepton_quartic(), families=1)},
        "norm_certificate": norm_certificate(),
        "minimal_order_enumeration": minimal_order_enumeration(),
        "three_family_ground_energy_reference": 3 * e0,
    }


if __name__ == "__main__":
    import json
    import sys
    sys.set_int_max_str_digits(0)
    print(json.dumps(run(), indent=1, default=str)[:6000])
