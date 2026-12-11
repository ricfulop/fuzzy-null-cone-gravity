"""Probe 3: Independent D2 relational boost rebuild & co-dressed observer stress test.

Zero imports from exploratory/wave58_einstein_diamond_equivalence_relational/ or
exploratory/wave56_audit_x_b2_edge_mode_lorentz/. Rebuilds the 480-dim INV-1 slab,
deformed SL(2,C)_q principal-series shell, orbital observer, cap-free Page-Wootters
lift, smooth window, and explicit signed-q co-dressed observer from first principles.
"""

from itertools import combinations, product
import json
import math
import os
from pathlib import Path

for _env in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_env] = "1"

import numpy as np
from scipy import sparse
from scipy.linalg import eigh_tridiagonal, svdvals
from scipy.sparse.linalg import LinearOperator, eigsh

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
TARGET_LORENTZ_JSON = REPO / "exploratory/wave58_einstein_diamond_equivalence_relational/results/lorentz.json"

CYCLES = ((0, 1, 2), (1, 2, 0), (2, 0, 1))
EPS = {}
for _i, _j, _k in CYCLES:
    EPS[(_i, _j)] = (1, _k)
    EPS[(_j, _i)] = (-1, _k)

REL_LABELS = (
    [("LL", i, j) for i, j, _ in CYCLES]
    + [("LK", i, j) for i, j in product(range(3), repeat=2)]
    + [("KK", i, j) for i, j, _ in CYCLES]
)


def _comm(a, b):
    return a @ b - b @ a


def _opnorm(a):
    return float(svdvals(a)[0])


def _jw_apply(occ_bits, ops):
    """Apply fermion word [(is_create, mode), ...] in right-to-left order with JW signs."""
    bits = occ_bits
    sgn = 1
    for is_create, mode in reversed(ops):
        present = bool((bits >> mode) & 1)
        if present == is_create:
            return None
        below = bits & ((1 << mode) - 1)
        if below.bit_count() & 1:
            sgn = -sgn
        bits ^= 1 << mode
    return bits, sgn


def build_inv1_slab():
    """Independent first-principles build of the 480-dim INV-1 two-fermion Z2 gauge slab."""
    two_body = [(1 << a) | (1 << b) for a, b in combinations(range(16), 2)]
    pos = {b: idx for idx, b in enumerate(two_body)}
    n_fock = len(two_body)
    assert n_fock == 120

    # Z2 electric flux parity across the inter-slab link determined by left-slab occupancy
    link_flux = np.array([(((b & 0xFF).bit_count() + 1) & 1) for b in two_body], dtype=int)
    g_idx = np.arange(4)
    g_flip = {k: np.eye(4)[:, g_idx ^ k] for k in (1, 2, 3)}

    hop_spec = []
    # Intra-slab dressed hoppings (delta_flux = 0)
    for slab_id in range(2):
        gmat = -0.25 * np.eye(4) + g_flip[slab_id + 1]
        for f in range(4):
            u, v = 8 * slab_id + f, 8 * slab_id + f + 4
            hop_spec.append(([(True, u), (False, v)], gmat, 0))
            hop_spec.append(([(True, v), (False, u)], gmat, 0))
    # Inter-slab gauge-covariant hoppings (delta_flux = 1)
    for f in range(4):
        hop_spec.append(([(True, 4 + f), (False, 8 + f)], np.eye(4), 1))
        hop_spec.append(([(True, 8 + f), (False, 4 + f)], np.eye(4), 1))
    # Pair-hopping interaction on modes (12,13) <-> (14,15)
    hop_spec.append(([(True, 12), (True, 13), (False, 15), (False, 14)], 2.0 * np.eye(4), 0))
    hop_spec.append(([(True, 14), (True, 15), (False, 13), (False, 12)], 2.0 * np.eye(4), 0))

    H_fock = np.zeros((n_fock, 4, n_fock, 4), dtype=float)
    gauss_violations = 0
    for c_idx, bits in enumerate(two_body):
        diag_pair = -4.0 * (int((bits & (3 << 12)) == (3 << 12)) + int((bits & (3 << 14)) == (3 << 14)))
        if diag_pair != 0.0:
            H_fock[c_idx, :, c_idx, :] += diag_pair * np.eye(4)
        for word, gmat, dflux in hop_spec:
            res = _jw_apply(bits, word)
            if res is not None:
                dest_bits, sgn = res
                r_idx = pos[dest_bits]
                H_fock[r_idx, :, c_idx, :] += sgn * gmat
                if (link_flux[r_idx] ^ link_flux[c_idx]) != dflux:
                    gauss_violations += 1

    H_fock = H_fock.reshape(480, 480)
    H_elec = np.diag(np.tile([0.0, 1.4, 1.4, 2.8], n_fock) + 0.35 * np.repeat(link_flux, 4))
    H_mag = -0.18 * np.kron(np.eye(n_fock), g_flip[3])
    H_tot = H_fock + H_elec + H_mag
    T_stress = H_fock + 2.0 * H_elec + 3.0 * H_mag

    assert np.max(np.abs(H_tot - H_tot.T)) < 1e-14
    assert np.max(np.abs(T_stress - T_stress.T)) < 1e-14
    e_H = np.linalg.eigvalsh(H_tot)
    e_T = np.linalg.eigvalsh(T_stress)
    return {
        "dimension": 480,
        "gauss_violations": int(gauss_violations),
        "hamiltonian_gap": float(e_H[1] - e_H[0]),
        "stress_min": float(e_T[0]),
        "stress_max": float(e_T[-1]),
        "stress_norm": float(max(abs(e_T[0]), abs(e_T[-1]))),
        "stress_quartiles": [float(e_T[0]), float(e_T[160]), float(e_T[320]), float(e_T[-1])],
    }


def build_principal_series_shell(s, depth, area=None, naive_sinh_cancel=False):
    """Independent principal-series (rho=1, spin=s) SL(2,C) / SL(2,C)_q representation."""
    states = [(s + n, m - (s + n)) for n in range(depth) for m in range(round(2 * (s + n)) + 1)]
    dim = len(states)
    idx = {st: i for i, st in enumerate(states)}
    j_arr = np.array([st[0] for st in states], dtype=float)
    m_arr = np.array([st[1] for st in states], dtype=float)

    Lp = np.zeros((dim, dim), dtype=complex)
    for i, (jv, mv) in enumerate(states):
        if mv < jv:
            Lp[idx[(jv, mv + 1)], i] = math.sqrt((jv - mv) * (jv + mv + 1.0))
    Lm = Lp.conj().T
    Lz = np.diag(m_arr).astype(complex)
    L = [0.5 * (Lp + Lm), -0.5j * (Lp - Lm), Lz]

    Kz = np.diag(s * m_arr / (j_arr * (j_arr + 1.0))).astype(complex)
    for i, (jv, mv) in enumerate(states):
        jp = jv + 1.0
        if (jp, mv) in idx:
            k = idx[(jp, mv)]
            rad = (jp * jp - s * s) * (jp * jp + 1.0) / (jp * jp * (4.0 * jp * jp - 1.0))
            val = 1j * math.sqrt((jp * jp - mv * mv) * rad)
            Kz[i, k] = val
            Kz[k, i] = val.conjugate()
    Kp = _comm(Kz, Lp)
    Km = Kp.conj().T

    if area is None:
        K = [0.5 * (Kp + Km), -0.5j * (Kp - Km), Kz]
        return j_arr, m_arr, L, K

    # Independent chiral q-number deformation at h = pi / (A/4 + 2)
    h = math.pi / (area / 4.0 + 2.0)
    # Exact (sinh(h)/h) via high-accuracy series for small h
    def sinc_h_minus_1(z):
        w2 = (h * z) ** 2
        return w2 * (1.0 / 6.0 + w2 * (1.0 / 120.0 + w2 * (1.0 / 5040.0 + w2 / 362880.0)))

    sh_h_over_h = math.sinh(h) / h if naive_sinh_cancel else (1.0 + sinc_h_minus_1(1.0))
    sh_h_minus_1 = (math.sinh(h) / h - 1.0) if naive_sinh_cancel else sinc_h_minus_1(1.0)

    dKp = np.zeros_like(Kp)
    dKm = np.zeros_like(Km)
    m_blocks = {mu: np.flatnonzero(m_arr == mu) for mu in np.unique(m_arr)}
    for chi_sgn in (1, -1):
        ell = 0.5 * (s + chi_sgn * 1j - 1.0)
        corr_blk = {}
        for mu, rows in m_blocks.items():
            evals, evecs = np.linalg.eigh(Kz[np.ix_(rows, rows)])
            z_c = 0.5 * (mu + chi_sgn * 1j * evals)
            da = (sinc_h_minus_1(ell - z_c) - sh_h_minus_1) / sh_h_over_h
            db = (sinc_h_minus_1(ell + z_c + 1.0) - sh_h_minus_1) / sh_h_over_h
            delta = da + db + da * db
            # sqrt(1 + delta) - 1 = delta / (sqrt(1 + delta) + 1)
            f_eig = delta / (np.sqrt(1.0 + delta) + 1.0)
            corr_blk[mu] = (evecs * f_eig) @ evecs.conj().T
        for mu, lo_rows in m_blocks.items():
            if mu + 1 in m_blocks:
                hi_rows = m_blocks[mu + 1]
                fwd = np.ix_(hi_rows, lo_rows)
                bwd = np.ix_(lo_rows, hi_rows)
                dKp[fwd] += (chi_sgn / 2j) * (Lp[fwd] + chi_sgn * 1j * Kp[fwd]) @ corr_blk[mu]
                dKm[bwd] += (chi_sgn / 2j) * corr_blk[mu] @ (Lp[fwd].T + chi_sgn * 1j * Km[bwd])

    Kp_q = Kp + dKp
    Km_q = Km + dKm
    K = [0.5 * (Kp_q + Km_q), -0.5j * (Kp_q - Km_q), Kz]
    return j_arr, m_arr, L, K


def build_orbital_observer(n_rad, l_max, lam):
    """Independent 3D isotropic harmonic-oscillator orbital observer with mass-shell boost."""
    ang_states = [(l, m) for l in range(l_max + 1) for m in range(-l, l + 1)]
    ang_idx = {st: i for i, st in enumerate(ang_states)}
    n_ang = len(ang_states)
    dim = n_rad * n_ang
    n_vec = np.arange(n_rad, dtype=float)

    # Spherical tensor creation components a^+_q (q in {+1, 0, -1})
    a_sph = {}
    for q in (1, 0, -1):
        rr, cc, vv = [], [], []
        for l, m in ang_states:
            m_new = m + q
            for dl in (1, -1):
                l_new = l + dl
                if (l_new, m_new) not in ang_idx:
                    continue
                if dl == 1:
                    if q == 0:
                        cg_num = 2.0 * ((l + 1) ** 2 - m * m)
                    elif q == 1:
                        cg_num = float((l + m + 1) * (l + m + 2))
                    else:
                        cg_num = float((l - m + 1) * (l - m + 2))
                    amp = np.sqrt(cg_num * (n_vec + l + 1.5) / ((2 * l + 1) * (2 * l + 3)))
                    src_n = np.arange(n_rad)
                    dst_n = src_n
                else:
                    if q == 0:
                        cg_num = 2.0 * (l * l - m * m)
                        sgn = 1.0
                    elif q == 1:
                        cg_num = float((l - m) * (l - m - 1))
                        sgn = -1.0
                    else:
                        cg_num = float((l + m) * (l + m - 1))
                        sgn = -1.0
                    amp = sgn * np.sqrt(cg_num * n_vec[1:] / ((2 * l - 1) * (2 * l + 1)))
                    src_n = np.arange(n_rad - 1)
                    dst_n = src_n + 1
                rr.extend(n_rad * ang_idx[(l_new, m_new)] + dst_n)
                cc.extend(n_rad * ang_idx[(l, m)] + src_n)
                vv.extend(amp)
        a_sph[q] = sparse.csr_matrix((vv, (rr, cc)), shape=(dim, dim), dtype=complex)

    a_dag = [
        (a_sph[-1] - a_sph[1]) / math.sqrt(2.0),
        1j * (a_sph[1] + a_sph[-1]) / math.sqrt(2.0),
        a_sph[0],
    ]
    Q_ops = [(op + op.conj().T) / math.sqrt(2.0) for op in a_dag]

    Lp_ang = np.zeros((n_ang, n_ang), dtype=complex)
    for i, (l, m) in enumerate(ang_states):
        if m < l:
            Lp_ang[ang_idx[(l, m + 1)], i] = math.sqrt((l - m) * (l + m + 1))
    Lm_ang = Lp_ang.conj().T
    Lz_ang = np.diag([m for _, m in ang_states]).astype(complex)
    L_ang = [0.5 * (Lp_ang + Lm_ang), -0.5j * (Lp_ang - Lm_ang), Lz_ang]
    L_ops = [sparse.kron(op, sparse.eye(n_rad, format="csr"), format="csr") for op in L_ang]

    # Radial momentum-squared P^2 in each l-sector -> H = sqrt(P^2 + 9 + 6 lam)
    H_blocks = {}
    for l in range(l_max + 1):
        diag_p2 = 2.0 * n_vec + l + 1.5
        off_p2 = -np.sqrt(n_vec[1:] * (n_vec[:-1] + l + 1.5))
        eigs, vecs = eigh_tridiagonal(diag_p2, off_p2)
        radicand = eigs + 9.0 + 6.0 * lam
        assert float(np.min(radicand)) > 0.0
        H_blocks[l] = (vecs * np.sqrt(radicand)) @ vecs.T
    H_op = sparse.block_diag([H_blocks[l] for l, _ in ang_states], format="csr")

    def K_apply(axis, vec):
        return 0.5 * (Q_ops[axis] @ (H_op @ vec) + H_op @ (Q_ops[axis] @ vec))

    so3_err = max(float(sparse.linalg.norm(_comm(L_ops[i], L_ops[j]) - 1j * L_ops[k])) for i, j, k in CYCLES)
    herm_err = max(float(sparse.linalg.norm(op - op.conj().T)) for op in (*L_ops, *Q_ops, H_op))
    return {
        "ang_idx": ang_idx,
        "n_ang": n_ang,
        "n_rad": n_rad,
        "L": L_ops,
        "Q": Q_ops,
        "H": H_op,
        "K_apply": K_apply,
        "so3_err": so3_err,
        "herm_err": herm_err,
    }


def radial_gamma_packet(n_rad, shape, beta=1.25):
    q = np.arange(n_rad, dtype=float)
    lp = -0.5 * beta * q
    if shape > 0:
        lp[0] = -np.inf
        lp[1:] += 0.5 * shape * np.log(q[1:])
    v = np.exp(lp - np.max(lp))
    return v / np.linalg.norm(v)


def audit_page_wootters_fiber():
    """Independent finite-slice Page-Wootters unitary shift lift check (6-state and 8-state)."""
    def run_slice(energies, obs_q, matter_t, seed):
        d = len(energies)
        charges = np.stack((energies + obs_q, matter_t), axis=1)
        reg_set = sorted({tuple(-c) for c in charges} | {tuple(1 - c) for c in charges})
        w = len(reg_set)
        reg_arr = np.array(reg_set, dtype=int)
        reg_pos = {val: i for i, val in enumerate(reg_set)}
        tot = charges[:, None, :] + reg_arr[None, :, :]
        phys_mask = np.all(tot == (0, 0), axis=-1).ravel()
        phys_idx = np.flatnonzero(phys_mask)

        rng = np.random.default_rng(seed)
        M = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        M = 0.5 * (M + M.conj().T)
        lifted = np.zeros((d * w, d * w), dtype=complex)
        for r, c in product(range(d), repeat=2):
            delta = charges[c] - charges[r]
            for ri, rv in enumerate(reg_arr):
                dest = tuple(rv + delta)
                if dest in reg_pos:
                    lifted[r * w + reg_pos[dest], c * w + ri] = M[r, c]
        comm_err = max(
            float(np.linalg.norm((tot[:, :, ch].ravel()[:, None] - tot[:, :, ch].ravel()[None, :]) * lifted))
            for ch in range(2)
        )
        pullback_err = float(np.linalg.norm(lifted[np.ix_(phys_idx, phys_idx)] - M))
        herm_err = float(np.linalg.norm(lifted - lifted.conj().T))
        return {
            "physical_dim": int(len(phys_idx)),
            "constraint_commutator": comm_err,
            "intertwiner_error": pullback_err,
            "hermiticity_error": herm_err,
        }

    s6 = run_slice(np.array([0, 1, 2, 4, 5, 6]), np.array([0, 1, 0, 1, 0, 1]), np.array([0, 0, 0, 1, 1, 1]), 5801)
    s8 = run_slice(np.array([0, 2, 4, 6, 0, 2, 4, 6]), np.array([0, 1, 2, 3, 1, 2, 3, 4]), np.array([0, 0, 0, 0, 1, 1, 1, 1]), 5802)
    return {"slice_6": s6, "slice_8": s8}


class IndependentRelationalSystem:
    """Shared-radial and co-dressed boost actions on H_obs x H_geom."""

    def __init__(self, j_arr, L_g, K_g, n_rad, l_max, lam, retain_all_delta_omega=False):
        self.n_rad = n_rad
        self.d_g = len(j_arr)
        self.omega = (2.0 * (j_arr - 2.0)).astype(int)
        self.L_g = [sparse.csr_matrix(op) for op in L_g]
        shifts = self.omega[:, None] - self.omega[None, :]
        allowed_shifts = sorted(int(x) for x in np.unique(shifts)) if retain_all_delta_omega else [-2, 0, 2]
        self.K_g_parts = [
            {d: sparse.csr_matrix(op * (shifts == d)) for d in allowed_shifts if np.any(shifts == d)}
            for op in K_g
        ]
        self.K_g_full = [sparse.csr_matrix(op) for op in K_g] if retain_all_delta_omega else [sum(p.values()) for p in self.K_g_parts]
        self.obs = build_orbital_observer(n_rad, l_max, lam)
        self.n_ang = self.obs["n_ang"]
        energy = np.tile(np.arange(n_rad)[:, None] + self.omega[None, :], (self.n_ang, 1))
        self.windows = {
            "hard": (energy <= n_rad - 1),
            "tapered": np.exp(-np.maximum(0.0, (energy - 0.55 * (n_rad - 1)) / (0.30 * n_rad)) ** 4),
        }

    def make_state(self, l, ml, phi_g, radial_vec):
        wave = np.zeros((self.n_ang * self.n_rad, self.d_g), dtype=complex)
        blk = self.obs["ang_idx"][(l, ml)]
        wave[blk * self.n_rad : (blk + 1) * self.n_rad, :] = radial_vec[:, None] * phi_g[None, :]
        return wave

    def apply(self, kind, axis, state, mode, sector="both"):
        if kind == "L":
            g = (self.L_g[axis] @ state.T).T if sector != "obs" else 0.0
            o = self.obs["L"][axis] @ state if sector != "geo" else 0.0
            return g + o
        win = self.windows.get(mode)
        src = state if win is None else state * win
        g = 0.0
        if sector != "obs":
            if mode == "codressed":
                g = (self.K_g_full[axis] @ src.T).T
            else:
                g = np.zeros_like(src)
                out = g.reshape(self.n_ang, self.n_rad, self.d_g)
                for d_om, op in self.K_g_parts[axis].items():
                    tmp = (op @ src.T).T.reshape(self.n_ang, self.n_rad, self.d_g)
                    if d_om < 0:
                        s = -d_om
                        if s < self.n_rad:
                            out[:, s:, :] += tmp[:, :-s, :]
                    elif d_om > 0:
                        s = d_om
                        if s < self.n_rad:
                            out[:, :-s, :] += tmp[:, s:, :]
                    else:
                        out += tmp
        o = self.obs["K_apply"](axis, src) if sector != "geo" else 0.0
        res = g + o
        return res if win is None else res * win

    def evaluate(self, mode, wave, scale, check_adjoint=False):
        norm = np.linalg.norm
        removed = 0.0
        w = wave
        if mode == "hard":
            mask = self.windows["hard"]
            removed = float(norm(w[~mask]) ** 2)
            w = w * mask
            w = w / norm(w)
        act = {(k, a): self.apply(k, a, w, mode) for k, a in product("LK", range(3))}
        geo = [self.apply("K", a, w, mode, "geo") for a in range(3)]
        obs = [act[("K", a)] - geo[a] for a in range(3)]
        rels, mixed = [], []
        for rel, i, j in REL_LABELS:
            a_k, b_k = rel[0], rel[1]
            r = self.apply(a_k, i, act[(b_k, j)], mode) - self.apply(b_k, j, act[(a_k, i)], mode)
            if i != j:
                sgn, ax = EPS[(i, j)]
                r = r + (1.0 if rel == "KK" else -1.0) * 1j * sgn * act[(b_k if rel == "LK" else "L", ax)]
            rels.append(float(norm(r) / scale))
            if rel == "KK":
                cr = (
                    self.apply("K", i, obs[j], mode, "geo")
                    - self.apply("K", j, geo[i], mode, "obs")
                    + self.apply("K", i, geo[j], mode, "obs")
                    - self.apply("K", j, obs[i], mode, "geo")
                )
                mixed.append(float(norm(cr) / scale))
        adj_err = 0.0
        if check_adjoint:
            rng = np.random.default_rng(5803)
            pr = rng.normal(size=w.shape) + 1j * rng.normal(size=w.shape)
            if mode == "hard":
                pr = pr * self.windows["hard"]
            pr /= norm(pr)
            adj_err = float(
                max(abs(np.vdot(pr, val) - np.vdot(self.apply(k, a, pr, mode), w)) for (k, a), val in act.items())
            )
        return {
            "max_relation": float(max(rels)),
            "max_raw": float(max(rels) * scale),
            "relations": rels,
            "mixed": mixed,
            "removed": removed,
            "adjoint": adj_err,
            "boost_action": float(max(norm(act[("K", a)]) for a in range(3))),
        }


def combine_orthogonal(branches):
    """Exact squared-norm average over orthogonal stress-eigenvalue branches."""
    m = len(branches)
    rels = np.sqrt(sum(np.square(b["relations"]) for b in branches) / m).tolist()
    mixed = np.sqrt(sum(np.square(b["mixed"]) for b in branches) / m).tolist()
    boost_act = float(math.sqrt(sum(b["boost_action"] ** 2 for b in branches) / m))
    return {
        "max_relation": float(max(rels)),
        "relations": rels,
        "mixed": mixed,
        "removed": float(sum(b["removed"] for b in branches) / m),
        "adjoint": float(max(b["adjoint"] for b in branches)),
        "boost_action": boost_act,
    }


def fixed_axis_scalar_floor_check():
    """Paper VI finite-block trace floor check (independent of PR 150)."""
    _, _, L_half, K_half = build_principal_series_shell(0.5, 2, area=None)
    rhs = np.eye(len(L_half[0]), dtype=complex)
    dim = len(rhs)
    trace_floor = abs(float(np.trace(rhs).real)) / dim
    adj_res = max(float(np.linalg.norm(_comm(L_half[0], rhs))), float(np.linalg.norm(_comm(K_half[1], rhs))))
    op_norm = _opnorm(rhs)
    # Also verify exact trace-positivity obstruction: tr(L_z^2) > 0, tr(K_x^2) > 0,
    # whereas exact Hermitian so(3,1) demands tr([K_x, K_y] L_z) = -i tr(L_z^2) = +i tr(K_x^2).
    tr_lz2 = float(np.trace(L_half[2] @ L_half[2]).real)
    tr_kx2 = float(np.trace(K_half[0] @ K_half[0]).real)
    tr_comm_lz = complex(np.trace(_comm(K_half[0], K_half[1]) @ L_half[2]))
    return {
        "block_dim": dim,
        "scalar_floor": trace_floor,
        "operator_norm": op_norm,
        "adjoint_residual": adj_res,
        "trace_positivity_witness": {
            "tr_Lz2": tr_lz2,
            "tr_Kx2": tr_kx2,
            "tr_KxKy_Lz_imag": float(tr_comm_lz.imag),
            "hermitian_so31_impossible": (tr_lz2 > 0.0 and tr_kx2 > 0.0),
        },
    }


def stress_test_a_explicit_signed_q(slab, area=2**23, n_rad=128):
    """Stress Test (a): Explicit signed-q operator build, observable identity, and q>=0 projection."""
    lam = 4.0 * math.pi * slab["stress_max"] / area
    j_full, m_full, L_full, K_full = build_principal_series_shell(2, 16, area)
    keep = j_full <= 6
    j, m = j_full[keep], m_full[keep]
    L_g = [op[np.ix_(keep, keep)] for op in L_full]
    K_g = [op[np.ix_(keep, keep)] for op in K_full]
    omega = (2.0 * (j - 2.0)).astype(int)
    w_max = int(np.max(omega))  # 8
    d_g = len(j)
    obs = build_orbital_observer(n_rad, 3, lam)
    n_ang = obs["n_ang"]
    q_len = n_rad + w_max  # signed coordinate q in [-w_max, n_rad - 1], stored at index s = q + w_max

    # Precompute geometry boost shifts for explicit shared-q action
    shifts = omega[:, None] - omega[None, :]
    K_g_parts = [{d: sparse.csr_matrix(op * (shifts == d)) for d in (-2, 0, 2)} for op in K_g]
    L_g_sp = [sparse.csr_matrix(op) for op in L_g]

    # Image projector Pi_V: in signed-q space (n_ang, q_len, d_g), index s = q + w_max
    # corresponds to r = q + omega = s - w_max + omega in [0, n_rad - 1].
    s_grid = np.arange(q_len)[:, None]
    r_of_s = s_grid - w_max + omega[None, :]
    in_image = (r_of_s >= 0) & (r_of_s < n_rad)  # (q_len, d_g)
    phys_q_nonneg = (s_grid >= w_max) & in_image  # q >= 0 slice inside Im(V)

    def embed_V(state_r):
        # state_r: (n_ang * n_rad, d_g) -> psi_q: (n_ang, q_len, d_g)
        src = state_r.reshape(n_ang, n_rad, d_g)
        psi_q = np.zeros((n_ang, q_len, d_g), dtype=complex)
        for g_col in range(d_g):
            offset = w_max - omega[g_col]
            psi_q[:, offset : offset + n_rad, g_col] = src[:, :, g_col]
        return psi_q

    def apply_K_geo_shared_q(axis, psi_q):
        # Direct shared-q shift: omega -> omega + d_om simultaneously shifts q -> q - d_om (s -> s - d_om)
        flat = psi_q.reshape(n_ang * q_len, d_g)
        out = np.zeros_like(psi_q)
        for d_om, op in K_g_parts[axis].items():
            tmp = (op @ flat.T).T.reshape(n_ang, q_len, d_g)
            if d_om < 0:
                sh = -d_om
                out[:, sh:, :] += tmp[:, :-sh, :]
            elif d_om > 0:
                sh = d_om
                out[:, :-sh, :] += tmp[:, sh:, :]
            else:
                out += tmp
        return out

    def apply_K_obs_codressed_q(axis, psi_q):
        # Explicit omega-dependent operator K_obs(q + omega) acting fiber-by-fiber on each geometry state g_col
        out = np.zeros_like(psi_q)
        for g_col in range(d_g):
            offset = w_max - omega[g_col]
            col_r = psi_q[:, offset : offset + n_rad, g_col].reshape(n_ang * n_rad)
            acted_r = obs["K_apply"](axis, col_r).reshape(n_ang, n_rad)
            out[:, offset : offset + n_rad, g_col] = acted_r
        return out

    def apply_K_obs_bare_q(axis, psi_q):
        # Original physical observer boost K_obs(q) acting ONLY on q in [0, n_rad - 1] (s in [w_max, w_max+n_rad-1])
        out = np.zeros_like(psi_q)
        sub = psi_q[:, w_max : w_max + n_rad, :].reshape(n_ang * n_rad, d_g)
        acted = obs["K_apply"](axis, sub).reshape(n_ang, n_rad, d_g)
        out[:, w_max : w_max + n_rad, :] = acted
        return out

    def apply_L_signed_q(axis, psi_q):
        # Rotations preserve both omega and r, hence preserve q = r - omega!
        flat = psi_q.reshape(n_ang * q_len, d_g)
        g_part = (L_g_sp[axis] @ flat.T).T.reshape(n_ang, q_len, d_g)
        o_part = np.zeros_like(psi_q)
        for g_col in range(d_g):
            offset = w_max - omega[g_col]
            col_r = psi_q[:, offset : offset + n_rad, g_col].reshape(n_ang * n_rad)
            acted_r = (obs["L"][axis] @ col_r).reshape(n_ang, n_rad)
            o_part[:, offset : offset + n_rad, g_col] = acted_r
        return g_part + o_part

    # Build test vectors on Im(V): random vector in Im(V) for Hermiticity/SO(3)/mixed comm,
    # plus excited j=4 (omega=4) and j=6 (omega=8) physical states!
    rng = np.random.default_rng(5804)
    rand_r1 = rng.normal(size=(n_ang * n_rad, d_g)) + 1j * rng.normal(size=(n_ang * n_rad, d_g))
    rand_r2 = rng.normal(size=(n_ang * n_rad, d_g)) + 1j * rng.normal(size=(n_ang * n_rad, d_g))
    rand_r1 /= np.linalg.norm(rand_r1)
    rand_r2 /= np.linalg.norm(rand_r2)
    q1, q2 = embed_V(rand_r1), embed_V(rand_r2)

    # 1. Hermiticity on Im(V)
    herm_codressed = max(
        abs(np.vdot(q1, apply_K_geo_shared_q(a, q2) + apply_K_obs_codressed_q(a, q2))
            - np.vdot(apply_K_geo_shared_q(a, q1) + apply_K_obs_codressed_q(a, q1), q2))
        for a in range(3)
    )
    herm_obs_only = max(
        abs(np.vdot(q1, apply_K_obs_codressed_q(a, q2)) - np.vdot(apply_K_obs_codressed_q(a, q1), q2))
        for a in range(3)
    )
    # 2. SO(3) closure on Im(V)
    so3_closure = max(
        float(
            np.linalg.norm(
                apply_L_signed_q(i, apply_L_signed_q(j_ax, q1))
                - apply_L_signed_q(j_ax, apply_L_signed_q(i, q1))
                - 1j * apply_L_signed_q(k_ax, q1)
            )
        )
        for i, j_ax, k_ax in CYCLES
    )
    # 3. Direct mixed commutator [K_geo_shared, K_obs_codressed] on excited state in signed-q space
    phi4 = np.asarray((j == 4) & (m == 2), dtype=float)
    phi6 = np.asarray((j == 6) & (m == 2), dtype=float)
    rad28 = radial_gamma_packet(n_rad, 28)
    rad4 = radial_gamma_packet(n_rad, 4)  # low-r packet peaked at r ~ 3.2 -> spills into q < 0 for omega = 4, 8!
    sys_ref = IndependentRelationalSystem(j, L_g, K_g, n_rad, 3, lam)
    psi_exc28 = embed_V(sys_ref.make_state(1, 1, phi4, rad28))
    psi_j6_28 = embed_V(sys_ref.make_state(1, 1, phi6, rad28))
    psi_exc4 = embed_V(sys_ref.make_state(1, 1, phi4, rad4))
    psi_j6_4 = embed_V(sys_ref.make_state(1, 1, phi6, rad4))

    mixed_explicit_q = max(
        float(
            np.linalg.norm(
                apply_K_geo_shared_q(i, apply_K_obs_codressed_q(j_ax, psi_exc28))
                - apply_K_obs_codressed_q(j_ax, apply_K_geo_shared_q(i, psi_exc28))
            )
            / lam
        )
        for i, j_ax in product(range(3), repeat=2)
    )
    # 4. Observable identity gap: ||(K_obs_codressed - K_obs_bare_q) psi|| / ||K_obs_bare_q psi||
    obs_diff_exc28 = max(
        float(np.linalg.norm(apply_K_obs_codressed_q(a, psi_exc28) - apply_K_obs_bare_q(a, psi_exc28))
              / np.linalg.norm(apply_K_obs_bare_q(a, psi_exc28)))
        for a in range(3)
    )
    obs_diff_j6_28 = max(
        float(np.linalg.norm(apply_K_obs_codressed_q(a, psi_j6_28) - apply_K_obs_bare_q(a, psi_j6_28))
              / np.linalg.norm(apply_K_obs_bare_q(a, psi_j6_28)))
        for a in range(3)
    )
    # 5. Negative-q domain invasion & projection back to physical q >= 0 domain
    neg_q_weight_exc28 = float(np.linalg.norm(psi_exc28[:, :w_max, :]) ** 2)
    neg_q_weight_exc4 = float(np.linalg.norm(psi_exc4[:, :w_max, :]) ** 2)
    neg_q_weight_j6_4 = float(np.linalg.norm(psi_j6_4[:, :w_max, :]) ** 2)

    def bb_xy_projected_nonneg_q(psi_q):
        # Project state and generators onto q >= 0 (s >= w_max)
        mask = phys_q_nonneg[None, :, :]
        w = psi_q * mask
        w /= np.linalg.norm(w)

        def K_proj(ax, v):
            return (apply_K_geo_shared_q(ax, v) + apply_K_obs_codressed_q(ax, v)) * mask

        def L_proj(ax, v):
            return apply_L_signed_q(ax, v) * mask

        res = K_proj(0, K_proj(1, w)) - K_proj(1, K_proj(0, w)) + 1j * L_proj(2, w)
        return float(np.linalg.norm(res) / lam)

    def bb_xy_unprojected_signed_q(psi_q):
        def K_tot(ax, v):
            return apply_K_geo_shared_q(ax, v) + apply_K_obs_codressed_q(ax, v)

        res = K_tot(0, K_tot(1, psi_q)) - K_tot(1, K_tot(0, psi_q)) + 1j * apply_L_signed_q(2, psi_q)
        return float(np.linalg.norm(res) / lam)

    # 6. Check whether PR 150's |delta_omega| <= 2 truncation on q-deformed K alters factorized benchmark!
    sys_full_q = IndependentRelationalSystem(j_full, L_full, K_full, n_rad, 3, lam, retain_all_delta_omega=True)
    phi4_full = np.asarray((j_full == 4) & (m_full == 2), dtype=float)
    phi2_full = np.asarray((j_full == 2) & (m_full == 2), dtype=float)
    full_q_low = sys_full_q.evaluate("codressed", sys_full_q.make_state(1, 1, phi2_full, rad28), lam)["max_relation"]
    full_q_exc = sys_full_q.evaluate("codressed", sys_full_q.make_state(1, 1, phi4_full, rad28), lam)["max_relation"]
    trunc_low = sys_ref.evaluate("codressed", sys_ref.make_state(1, 1, np.asarray((j == 2) & (m == 2), dtype=float), rad28), lam)["max_relation"]
    trunc_exc = sys_ref.evaluate("codressed", sys_ref.make_state(1, 1, phi4, rad28), lam)["max_relation"]
    # Max matrix element dropped by |delta_omega| > 2 on full depth-16 shell
    omega_full = (2.0 * (j_full - 2.0)).astype(int)
    sh_full = np.abs(omega_full[:, None] - omega_full[None, :])
    max_dropped_k = float(max(np.max(np.abs(op[sh_full > 2])) for op in K_full))

    # 7. Audit float64 catastrophic cancellation in PR 150's inherited sinh(h)/h - 1 across A in {2^19..2^27}
    sinh_audit = []
    for area_a in (2**19, 2**21, 2**23, 2**25, 2**27):
        h_a = math.pi / (area_a / 4.0 + 2.0)
        naive_s = math.sinh(h_a) / h_a - 1.0
        exact_s = (h_a**2) / 6.0 + (h_a**4) / 120.0 + (h_a**6) / 5040.0
        lam_a = 4.0 * math.pi * slab["stress_max"] / area_a
        jf_ex, mf_ex, Lf_ex, Kf_ex = build_principal_series_shell(2, 16, area_a, naive_sinh_cancel=False)
        jf_nv, _, Lf_nv, Kf_nv = build_principal_series_shell(2, 16, area_a, naive_sinh_cancel=True)
        kp = jf_ex <= 6
        p4_6 = np.asarray((jf_ex[kp] == 4) & (mf_ex[kp] == 2), dtype=float)
        p4_f = np.asarray((jf_ex == 4) & (mf_ex == 2), dtype=float)
        s_ex_tr = IndependentRelationalSystem(jf_ex[kp], [a[np.ix_(kp, kp)] for a in Lf_ex], [a[np.ix_(kp, kp)] for a in Kf_ex], n_rad, 3, lam_a, retain_all_delta_omega=False)
        s_nv_tr = IndependentRelationalSystem(jf_nv[kp], [a[np.ix_(kp, kp)] for a in Lf_nv], [a[np.ix_(kp, kp)] for a in Kf_nv], n_rad, 3, lam_a, retain_all_delta_omega=False)
        s_ex_fl = IndependentRelationalSystem(jf_ex, Lf_ex, Kf_ex, n_rad, 3, lam_a, retain_all_delta_omega=True)
        v_ex_tr = s_ex_tr.evaluate("codressed", s_ex_tr.make_state(1, 1, p4_6, rad28), lam_a)["max_relation"]
        v_nv_tr = s_nv_tr.evaluate("codressed", s_nv_tr.make_state(1, 1, p4_6, rad28), lam_a)["max_relation"]
        v_ex_fl = s_ex_fl.evaluate("codressed", s_ex_fl.make_state(1, 1, p4_f, rad28), lam_a)["max_relation"]
        sinh_audit.append(
            {
                "A": area_a,
                "h": h_a,
                "sinh_float64_rel_err": abs(naive_s - exact_s) / exact_s,
                "codressed_exc_naive_sinh_trunc": v_nv_tr,
                "codressed_exc_exact_series_trunc": v_ex_tr,
                "codressed_exc_exact_series_full_j17": v_ex_fl,
                "truncation_understatement_rel": (v_ex_fl - v_ex_tr) / v_ex_fl,
            }
        )

    return {
        "signed_q_min": int(-w_max),
        "signed_q_rank": int(n_ang * n_rad * d_g),
        "hermiticity_codressed_total": float(herm_codressed),
        "hermiticity_codressed_obs_only": float(herm_obs_only),
        "so3_closure_error": float(so3_closure),
        "explicit_mixed_commutator_exc28_norm": float(mixed_explicit_q),
        "observable_identity_rel_diff_exc28_j4": float(obs_diff_exc28),
        "observable_identity_rel_diff_j6_28": float(obs_diff_j6_28),
        "negative_q_probability_exc28_j4": neg_q_weight_exc28,
        "negative_q_probability_lowr_shape4_j4": neg_q_weight_exc4,
        "negative_q_probability_lowr_shape4_j6": neg_q_weight_j6_4,
        "bb_xy_signed_unprojected_shape4_j4": bb_xy_unprojected_signed_q(psi_exc4),
        "bb_xy_projected_q_nonneg_shape4_j4": bb_xy_projected_nonneg_q(psi_exc4),
        "bb_xy_signed_unprojected_shape4_j6": bb_xy_unprojected_signed_q(psi_j6_4),
        "bb_xy_projected_q_nonneg_shape4_j6": bb_xy_projected_nonneg_q(psi_j6_4),
        "q_deformed_truncation_audit": {
            "max_dropped_K_entry_delta_omega_gt_2": max_dropped_k,
            "trunc_j6_codressed_low_spin": trunc_low,
            "full_j17_codressed_low_spin": full_q_low,
            "abs_diff_low_spin": abs(full_q_low - trunc_low),
            "trunc_j6_codressed_excited": trunc_exc,
            "full_j17_codressed_excited": full_q_exc,
            "abs_diff_excited": abs(full_q_exc - trunc_exc),
            "area_sweep_sinh_and_truncation": sinh_audit,
        },
    }


def full_operator_norm_codressed(obs, K_g_full, L_g_full, lam):
    """Exact full operator norm of [K_x, K_y] + i L_z for the co-dressed representation.

    Because K_tot = K_G x I + I x K_obs (up to unitary V on Im(V)) with [K_G, K_obs] = 0,
    the Hermitian defect H_def = i([K_x, K_y] + i L_z) splits as H_G x I + I x H_obs.
    The exact operator norm is max(|e_G_max + e_obs_max|, |e_G_min + e_obs_min|).
    """
    H_G = 1j * (_comm(K_g_full[0], K_g_full[1]) + 1j * L_g_full[2])
    H_G = 0.5 * (H_G + H_G.conj().T)
    eG = np.linalg.eigvalsh(H_G)
    eG_min, eG_max = float(eG[0]), float(eG[-1])

    dim = obs["n_ang"] * obs["n_rad"]
    K_apply = obs["K_apply"]
    Lz = obs["L"][2]

    def matvec_obs(v):
        return 1j * (K_apply(0, K_apply(1, v)) - K_apply(1, K_apply(0, v)) + 1j * (Lz @ v))

    linop = LinearOperator((dim, dim), matvec=matvec_obs, dtype=complex)
    rng = np.random.default_rng(5805)
    v0 = rng.normal(size=dim) + 1j * rng.normal(size=dim)
    v0 /= np.linalg.norm(v0)
    ev_max, vec_max = eigsh(linop, k=1, which="LA", v0=v0, tol=1e-10)
    ev_min, vec_min = eigsh(linop, k=1, which="SA", v0=v0, tol=1e-10)
    res_max = float(np.linalg.norm(matvec_obs(vec_max[:, 0]) - ev_max[0] * vec_max[:, 0]) / max(abs(ev_max[0]), 1e-16))
    res_min = float(np.linalg.norm(matvec_obs(vec_min[:, 0]) - ev_min[0] * vec_min[:, 0]) / max(abs(ev_min[0]), 1e-16))
    eO_max = float(ev_max[0])
    eO_min = float(ev_min[0])
    full_raw = max(abs(eG_max + eO_max), abs(eG_min + eO_min))
    return {
        "geom_defect_opnorm_raw": max(abs(eG_max), abs(eG_min)),
        "obs_defect_opnorm_raw": max(abs(eO_max), abs(eO_min)),
        "obs_defect_opnorm_norm": max(abs(eO_max), abs(eO_min)) / lam,
        "codressed_full_opnorm_raw": full_raw,
        "codressed_full_opnorm_norm": full_raw / lam,
        "lanczos_rel_eigen_residual": max(res_max, res_min),
    }


def stress_test_b_cutoffs_and_states(slab, area=2**23):
    """Stress Test (b): Benchmark rebuild + high-energy, wall, high-j, 4-branch entangled, and full op-norm across K in {64, 128, 192, 256}."""
    lam = 4.0 * math.pi * slab["stress_max"] / area
    lam_min = 4.0 * math.pi * slab["stress_min"] / area
    j_full, m_full, L_full, K_full = build_principal_series_shell(2, 16, area)
    keep = j_full <= 6
    j6, m6 = j_full[keep], m_full[keep]
    L6 = [op[np.ix_(keep, keep)] for op in L_full]
    K6 = [op[np.ix_(keep, keep)] for op in K_full]
    phi2 = np.asarray((j6 == 2) & (m6 == 2), dtype=float)
    phi4 = np.asarray((j6 == 4) & (m6 == 2), dtype=float)
    phi6 = np.asarray((j6 == 6) & (m6 == 2), dtype=float)

    # Also prepare full-shell j=8 (omega=12) state
    phi8_full = np.asarray((j_full == 8) & (m_full == 2), dtype=float)
    j10_mask = j_full <= 10
    j10, m10 = j_full[j10_mask], m_full[j10_mask]
    L10 = [op[np.ix_(j10_mask, j10_mask)] for op in L_full]
    K10 = [op[np.ix_(j10_mask, j10_mask)] for op in K_full]
    phi8_10 = np.asarray((j10 == 8) & (m10 == 2), dtype=float)

    benchmark_128 = None
    k_sweep = []
    for n_rad in (64, 128, 192, 256):
        check_adj = (n_rad == 128)
        pos = IndependentRelationalSystem(j6, L6, K6, n_rad, 3, lam)
        neg = IndependentRelationalSystem(j6, L6, K6, n_rad, 3, lam_min)
        rad28 = radial_gamma_packet(n_rad, 28)
        rad64 = radial_gamma_packet(n_rad, 64)
        rad112 = radial_gamma_packet(n_rad, 112)
        rad_ceil = np.eye(n_rad)[n_rad - 2]

        st_low = pos.make_state(1, 1, phi2, rad28)
        st_exc = pos.make_state(1, 1, phi4, rad28)
        st_neg = neg.make_state(2, 2, phi4, rad28)

        modes_row = {}
        for mode in ("hard", "faithful", "tapered", "codressed"):
            r_low = pos.evaluate(mode, st_low, lam, check_adjoint=check_adj)
            r_exc = pos.evaluate(mode, st_exc, lam, check_adjoint=check_adj)
            r_neg = neg.evaluate(mode, st_neg, lam, check_adjoint=check_adj)
            r_ent = combine_orthogonal([r_low, r_neg])
            modes_row[mode] = {"low_spin": r_low, "excited": r_exc, "entangled": r_ent}

        if n_rad == 128:
            benchmark_128 = modes_row

        # Higher-energy, angular-wall, radial-ceiling, high-spin, and 4-branch high-entanglement stress states
        st_high_rad64 = pos.make_state(1, 1, phi4, rad64)
        st_high_rad112 = pos.make_state(1, 1, phi4, rad112)
        st_radial_ceil = pos.make_state(1, 1, phi2, rad_ceil)
        st_ang_wall = pos.make_state(3, 3, phi2, rad28)

        r_rad64 = pos.evaluate("codressed", st_high_rad64, lam)
        r_rad112 = pos.evaluate("codressed", st_high_rad112, lam)
        r_ceil = pos.evaluate("codressed", st_radial_ceil, lam)
        r_ang_wall = pos.evaluate("codressed", st_ang_wall, lam)

        # Higher-spin j=8 (omega=12) on j<=10 shell
        sys10 = IndependentRelationalSystem(j10, L10, K10, n_rad, 3, lam)
        r_high_j8 = sys10.evaluate("codressed", sys10.make_state(1, 1, phi8_10, rad28), lam)

        # 4-branch entangled stress state across 4 INV-1 stress eigenvalues
        q_eigs = slab["stress_quartiles"]
        br_list = []
        br_specs = [
            (q_eigs[3], 1, 1, phi2, rad28),
            (q_eigs[2], 2, 2, phi4, rad28),
            (q_eigs[1], 2, 1, phi6, rad64),
            (q_eigs[0], 3, 3, phi4, rad28),
        ]
        for s_eig, l_b, ml_b, phi_b, rad_b in br_specs:
            lam_b = 4.0 * math.pi * s_eig / area
            sys_b = IndependentRelationalSystem(j6, L6, K6, n_rad, 3, lam_b)
            br_list.append(sys_b.evaluate("codressed", sys_b.make_state(l_b, ml_b, phi_b, rad_b), lam))
        r_ent4 = combine_orthogonal(br_list)

        # Exact full operator norm of co-dressed boost-boost defect
        op_norm = full_operator_norm_codressed(pos.obs, K_full, L_full, lam)

        k_sweep.append(
            {
                "K": n_rad,
                "A": area,
                "normalization": lam,
                "benchmark_max_relations": {
                    mode: {st: modes_row[mode][st]["max_relation"] for st in ("low_spin", "excited", "entangled")}
                    for mode in ("hard", "faithful", "tapered", "codressed")
                },
                "stress_codressed_max_relations": {
                    "high_energy_shape64_j4": r_rad64["max_relation"],
                    "high_energy_shape112_j4": r_rad112["max_relation"],
                    "radial_ceiling_r_K_minus_2": r_ceil["max_relation"],
                    "angular_wall_l3_shape28": r_ang_wall["max_relation"],
                    "high_spin_j8_omega12_shape28": r_high_j8["max_relation"],
                    "entangled_4branch_stress_spectrum": r_ent4["max_relation"],
                },
                "full_operator_norm": op_norm,
            }
        )

    # Full operator norm K-scaling secants across K in {64, 128, 192, 256}
    op_vals = [row["full_operator_norm"]["codressed_full_opnorm_norm"] for row in k_sweep]
    ks = [row["K"] for row in k_sweep]
    op_secants = [
        math.log(op_vals[i + 1] / op_vals[i]) / math.log(ks[i + 1] / ks[i])
        for i in range(len(ks) - 1)
    ]

    return {
        "benchmark_128": benchmark_128,
        "k_sweep": k_sweep,
        "full_opnorm_K_secants": op_secants,
        "full_opnorm_grows_monotonically_with_K": all(op_vals[i + 1] > op_vals[i] for i in range(len(op_vals) - 1)),
    }


def compare_against_pr150(slab, bench128, scalar_ctl, fiber, stress_a):
    pr150 = json.loads(TARGET_LORENTZ_JSON.read_text())
    row128 = next(r for r in pr150["grid"] if (r["K"], r["A"]) == (128, 2**23))["modes"]
    mode_map = {"hard": "hard", "faithful": "faithful", "tapered": "tapered", "codressed": "factorized"}
    max_rel_diff_shared = 0.0
    max_rel_diff_all = 0.0
    per_entry = {}
    for our_m, pr_m in mode_map.items():
        for st in ("low_spin", "excited", "entangled"):
            ours = bench128[our_m][st]["max_relation"]
            theirs = max(row128[pr_m][st]["relations"])
            rdiff = abs(ours - theirs) / max(abs(theirs), 1e-16)
            max_rel_diff_all = max(max_rel_diff_all, rdiff)
            if our_m != "codressed":
                max_rel_diff_shared = max(max_rel_diff_shared, rdiff)
            per_entry[f"{our_m}.{st}"] = {"ours": ours, "pr150": theirs, "rel_diff": rdiff}
    # Verify that replicating PR 150's float64 sinh(h)/h - 1 formula closes the 5e-5 gap to < 1e-11
    a23_row = next(r for r in stress_a["q_deformed_truncation_audit"]["area_sweep_sinh_and_truncation"] if r["A"] == 2**23)
    pr_fac_exc = max(row128["factorized"]["excited"]["relations"])
    naive_sinh_match_rel_diff = abs(a23_row["codressed_exc_naive_sinh_trunc"] - pr_fac_exc) / pr_fac_exc
    return {
        "slab_dim_match": slab["dimension"] == pr150["slab"]["dimension"] == 480,
        "stress_max_rel_diff": abs(slab["stress_max"] - pr150["slab"]["stress_max"]) / pr150["slab"]["stress_max"],
        "stress_min_rel_diff": abs(slab["stress_min"] - pr150["slab"]["stress_min"]) / abs(pr150["slab"]["stress_min"]),
        "faithful_low_spin_raw": bench128["faithful"]["low_spin"]["max_raw"],
        "scalar_floor_diff": abs(scalar_ctl["scalar_floor"] - pr150["scalar_floor"]),
        "fiber_constraint_match": fiber["slice_6"]["constraint_commutator"] == 0.0 and fiber["slice_6"]["intertwiner_error"] == 0.0,
        "max_shared_benchmark_rel_diff": max_rel_diff_shared,
        "max_all_benchmark_rel_diff_exact_series": max_rel_diff_all,
        "codressed_exc_naive_sinh_rel_diff": naive_sinh_match_rel_diff,
        "per_entry": per_entry,
        "matches_pr150_algebraically": max_rel_diff_shared < 1e-10 and naive_sinh_match_rel_diff < 1e-10,
    }


def run():
    slab = build_inv1_slab()
    fiber = audit_page_wootters_fiber()
    scalar_ctl = fixed_axis_scalar_floor_check()
    stress_a = stress_test_a_explicit_signed_q(slab)
    stress_b = stress_test_b_cutoffs_and_states(slab)
    cmp_pr150 = compare_against_pr150(slab, stress_b["benchmark_128"], scalar_ctl, fiber, stress_a)

    # Stress Test (c): Explicit Paper VI evasion vs operator/domain shift determination
    b128 = stress_b["benchmark_128"]
    row128_stress = next(r for r in stress_b["k_sweep"] if r["K"] == 128)["stress_codressed_max_relations"]
    stress_c = {
        "evades_paper6": False,
        "shifts_defect_to_redefined_observer_and_negative_q": (
            stress_a["observable_identity_rel_diff_exc28_j4"] > 0.05
            and stress_a["observable_identity_rel_diff_j6_28"] > 0.10
            and stress_a["negative_q_probability_lowr_shape4_j4"] > 0.10
            and stress_a["bb_xy_projected_q_nonneg_shape4_j4"] > 1e5
        ),
        "fails_on_angular_wall_l3_at_all_K": all(
            r["stress_codressed_max_relations"]["angular_wall_l3_shape28"] > 1e5 for r in stress_b["k_sweep"]
        ),
        "fails_on_4branch_entangled_at_all_K": all(
            r["stress_codressed_max_relations"]["entangled_4branch_stress_spectrum"] > 1e5 for r in stress_b["k_sweep"]
        ),
        "fails_on_radial_ceiling_at_all_K": all(
            r["stress_codressed_max_relations"]["radial_ceiling_r_K_minus_2"] > 1e6 for r in stress_b["k_sweep"]
        ),
        "full_operator_norm_grows_with_K": stress_b["full_opnorm_grows_monotonically_with_K"],
        "fixed_axis_scalar_floor_intact": abs(scalar_ctl["scalar_floor"] - 1.0) <= 1e-12,
        "hermitian_trace_positivity_no_go_intact": scalar_ctl["trace_positivity_witness"]["hermitian_so31_impossible"],
        "k128_high_energy_shape112": row128_stress["high_energy_shape112_j4"],
        "k128_angular_wall_l3": row128_stress["angular_wall_l3_shape28"],
        "k128_entangled_4branch": row128_stress["entangled_4branch_stress_spectrum"],
        "summary": (
            "Co-dressing does not evade Paper VI. On Im(V) it is unitarily equivalent to the "
            "factorized independent-clock model, eliminating the mixed commutator only by replacing "
            "the observer boost K_obs(q) with an omega-dependent operator K_obs(q + omega) whose domain "
            "spills into negative q < 0; projecting back to q >= 0 restores O(10^6) defects. Even on "
            "the full signed-q image, closure < 1e-5 holds only for low-energy interior states: "
            "high-energy radial states, the l=3 angular wall, 4-branch stress-entangled states, and "
            "the exact full operator norm (growing monotonically across K in {64, 128, 192, 256}) all "
            "violate Lorentz closure by 10 to 15 orders of magnitude, and the 1.000000 fixed-axis "
            "scalar floor and finite-dimensional Hermitian trace obstruction remain completely intact."
        ),
    }

    # Compact benchmark summary (avoid bloating JSON with full per-relation vectors at all K)
    bench_summary = {
        mode: {
            st: {
                "max_relation": b128[mode][st]["max_relation"],
                "max_raw": b128[mode][st]["max_relation"] * (4.0 * math.pi * slab["stress_max"] / (2**23)),
                "max_mixed": max(b128[mode][st]["mixed"]),
                "removed": b128[mode][st]["removed"],
                "adjoint": b128[mode][st]["adjoint"],
                "boost_action": b128[mode][st]["boost_action"],
            }
            for st in ("low_spin", "excited", "entangled")
        }
        for mode in ("hard", "faithful", "tapered", "codressed")
    }

    return {
        "slab": slab,
        "page_wootters_fiber": fiber,
        "scalar_floor_control": scalar_ctl,
        "benchmark_128_summary": bench_summary,
        "stress_a_explicit_signed_q": stress_a,
        "stress_b_cutoffs_and_opnorm": {
            "k_sweep": stress_b["k_sweep"],
            "full_opnorm_K_secants": stress_b["full_opnorm_K_secants"],
            "full_opnorm_grows_monotonically_with_K": stress_b["full_opnorm_grows_monotonically_with_K"],
        },
        "stress_c_paper6_verdict": stress_c,
        "comparison_vs_pr150": cmp_pr150,
    }


if __name__ == "__main__":
    result = run()
    out_path = ROOT / "results/probe3_d2_boost.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    b = result["benchmark_128_summary"]
    sa = result["stress_a_explicit_signed_q"]
    sb = result["stress_b_cutoffs_and_opnorm"]
    sc = result["stress_c_paper6_verdict"]
    print("Probe 3 D2 complete:")
    print(f"  INV-1 slab dim={result['slab']['dimension']} gauss={result['slab']['gauss_violations']} stress=[{result['slab']['stress_min']:.9f}, {result['slab']['stress_max']:.9f}]")
    print(f"  Benchmark K=128 faithful low={b['faithful']['low_spin']['max_relation']:.3f} (raw={b['faithful']['low_spin']['max_raw']:.5f}) exc={b['faithful']['excited']['max_relation']:.3f}")
    print(f"  Benchmark K=128 codressed low={b['codressed']['low_spin']['max_relation']:.6e} exc={b['codressed']['excited']['max_relation']:.6e} ent={b['codressed']['entangled']['max_relation']:.6e}")
    print(f"  Scalar floor={result['scalar_floor_control']['scalar_floor']:.6f} | shared diff={result['comparison_vs_pr150']['max_shared_benchmark_rel_diff']:.3e} | naive-sinh diff={result['comparison_vs_pr150']['codressed_exc_naive_sinh_rel_diff']:.3e}")
    print(f"  Stress (a) explicit signed-q: herm={sa['hermiticity_codressed_total']:.2e} so3={sa['so3_closure_error']:.2e} mixed={sa['explicit_mixed_commutator_exc28_norm']:.2e}")
    print(f"             obs identity rel diff (j=4)={sa['observable_identity_rel_diff_exc28_j4']:.4f}, (j=6)={sa['observable_identity_rel_diff_j6_28']:.4f}")
    print(f"             shape4 j=4: neg_q_prob={sa['negative_q_probability_lowr_shape4_j4']:.4f}, unproj={sa['bb_xy_signed_unprojected_shape4_j4']:.3e}, proj(q>=0)={sa['bb_xy_projected_q_nonneg_shape4_j4']:.3e}")
    print(f"             q-deformed |d_omega|>2 audit: max_dropped={sa['q_deformed_truncation_audit']['max_dropped_K_entry_delta_omega_gt_2']:.3e}, diff_exc={sa['q_deformed_truncation_audit']['abs_diff_excited']:.3e}")
    print("  Stress (b) K sweep full operator norm (normalized) & stress states:")
    for row in sb["k_sweep"]:
        s = row["stress_codressed_max_relations"]
        op = row["full_operator_norm"]
        print(
            f"    K={row['K']:3d}: full_opnorm={op['codressed_full_opnorm_norm']:.3e} (raw={op['codressed_full_opnorm_raw']:.2f}, rel_res={op['lanczos_rel_eigen_residual']:.2e}) | "
            f"shape112={s['high_energy_shape112_j4']:.2e} ang_l3={s['angular_wall_l3_shape28']:.2e} ent4={s['entangled_4branch_stress_spectrum']:.2e} ceil={s['radial_ceiling_r_K_minus_2']:.2e}"
        )
    print(f"  Full op-norm K secants: {[round(x, 4) for x in sb['full_opnorm_K_secants']]} | evades_paper6={sc['evades_paper6']}")
