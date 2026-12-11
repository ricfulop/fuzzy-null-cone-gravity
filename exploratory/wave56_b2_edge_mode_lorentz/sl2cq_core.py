"""Self-contained truncated SL(2,C)_q, INV-1 slab, U(1) control, and dense Lorentz helpers."""
from __future__ import annotations

import math

import numpy as np
from scipy.linalg import eigh_tridiagonal, lstsq, svdvals

SPINS = {"g": 2.0, "f": 0.5, "s0": 0.0, "v1": 1.0}
EPS_3D = {
    (0, 1): (1, 2),
    (1, 0): (-1, 2),
    (1, 2): (1, 0),
    (2, 1): (-1, 0),
    (2, 0): (1, 1),
    (0, 2): (-1, 1),
}


def svd_norm(mat: np.ndarray) -> float:
    if mat.size == 0:
        return 0.0
    return float(svdvals(mat)[0])


def q_number_ratio(z: np.ndarray, h: float) -> np.ndarray:
    """Evaluate [z]_q / z = sinh(h*z) / (z * sinh(h)) stably near z*h = 0."""
    z = np.asarray(z, dtype=np.complex128)
    if h == 0.0:
        return np.ones_like(z)
    hz = h * z
    small = np.abs(hz) < 1e-4
    safe_hz = np.where(small, 1.0, hz)
    sinc_hyp = np.where(
        small,
        1.0 + (hz * hz) / 6.0 + (hz**4) / 120.0 + (hz**6) / 5040.0,
        np.sinh(safe_hz) / safe_hz,
    )
    return (h / math.sinh(h)) * sinc_hyp


def gn_link_coeff(j: np.ndarray | float, s: float, rho: float = 1.0) -> np.ndarray | float:
    """Gel'fand-Naimark principal-series squared radial factor c_j(s, rho)."""
    return (j * j - s * s) * (j * j + rho * rho) / (j * j * (4.0 * j * j - 1.0))


def build_sl2cq_cartesian(
    species: str,
    depth: int,
    area: int | None = None,
    *,
    rho: float = 1.0,
) -> dict[str, object]:
    """Build exact Cartesian generators (Lx, Ly, Lz, Kx, Ky, Kz) on truncated SL(2,C)_q shell.

    When area is None (h = 0), builds the exact classical Hermitian Gel'fand-Naimark truncation.
    When area is a positive integer, applies the real-q Drinfeld-Jimbo chiral deformation
    with h = -pi / (area / 4 + 2), matching Wave 54/55 independent_sl2cq.py identically.
    """
    s = float(SPINS[species])
    depth = int(depth)
    j_max = s + depth - 1.0
    h = 0.0 if area is None else -math.pi / (area / 4.0 + 2.0)

    two_j_max = int(round(2.0 * j_max))
    two_m_list = list(range(-two_j_max, two_j_max + 1, 2))

    j_grids: dict[int, np.ndarray] = {}
    kz_vals: dict[int, np.ndarray] = {}
    kz_vecs: dict[int, np.ndarray] = {}
    kz_jbasis: dict[int, np.ndarray] = {}
    offsets: dict[int, slice] = {}
    j_all: list[np.ndarray] = []
    m_all: list[np.ndarray] = []
    cursor = 0

    for tm in two_m_list:
        m = 0.5 * tm
        j0 = max(s, abs(m))
        count = int(round(j_max - j0)) + 1
        j_arr = j0 + np.arange(count, dtype=np.float64)
        j_grids[tm] = j_arr
        offsets[tm] = slice(cursor, cursor + count)
        cursor += count
        j_all.append(j_arr)
        m_all.append(np.full(count, m))

        diag = np.where(j_arr > 0.0, (s * rho * m) / np.where(j_arr > 0.0, j_arr * (j_arr + 1.0), 1.0), 0.0)
        if count > 1:
            j_hi = j_arr[1:]
            off = np.sqrt((j_hi * j_hi - m * m) * gn_link_coeff(j_hi, s, rho))
            vals, q_real = eigh_tridiagonal(diag, off)
        else:
            off = np.empty(0, dtype=np.float64)
            vals = diag.copy()
            q_real = np.ones((1, 1), dtype=np.float64)

        gauge = (-1j) ** np.arange(count)
        u_mat = gauge[:, None] * q_real
        kz_vals[tm] = vals
        kz_vecs[tm] = u_mat

        kz_mat = np.diag(diag.astype(np.complex128))
        if count > 1:
            idx = np.arange(count - 1)
            kz_mat[idx, idx + 1] = 1j * off
            kz_mat[idx + 1, idx] = -1j * off
        kz_jbasis[tm] = kz_mat

    dim = cursor
    j_vec = np.concatenate(j_all)
    m_vec = np.concatenate(m_all)

    lp_j: dict[int, np.ndarray] = {}
    kp_j: dict[int, np.ndarray] = {}
    for tm in two_m_list[:-1]:
        tm_next = tm + 2
        m = 0.5 * tm
        j_src = j_grids[tm]
        j_dst = j_grids[tm_next]
        dst_map = {int(round(2.0 * jv)): i for i, jv in enumerate(j_dst)}
        lp = np.zeros((len(j_dst), len(j_src)), dtype=np.float64)
        for col, jv in enumerate(j_src):
            key = int(round(2.0 * jv))
            if key in dst_map:
                lp[dst_map[key], col] = math.sqrt((jv - m) * (jv + m + 1.0))
        lp_j[tm] = lp
        kp_j[tm] = kz_jbasis[tm_next] @ lp - lp @ kz_jbasis[tm]

    lz = np.diag(m_vec).astype(np.complex128)
    lp_full = np.zeros((dim, dim), dtype=np.complex128)
    kz_full = np.zeros((dim, dim), dtype=np.complex128)
    for tm in two_m_list:
        sl = offsets[tm]
        kz_full[sl, sl] = kz_jbasis[tm]
        if tm in lp_j:
            lp_full[offsets[tm + 2], sl] = lp_j[tm]

    lm_full = lp_full.conj().T
    lx = 0.5 * (lp_full + lm_full)
    ly = (lp_full - lm_full) / (2.0j)

    if h == 0.0:
        kp_full = kz_full @ lp_full - lp_full @ kz_full
        km_full = kp_full.conj().T
        kx = 0.5 * (kp_full + km_full)
        ky = (kp_full - km_full) / (2.0j)
    else:
        ea_j: dict[int, np.ndarray] = {}
        eb_j: dict[int, np.ndarray] = {}
        fa_j: dict[int, np.ndarray] = {}
        fb_j: dict[int, np.ndarray] = {}
        for sigma, e_dst, f_dst in ((+1.0, ea_j, fa_j), (-1.0, eb_j, fb_j)):
            l_param = 0.5 * (s + 1j * sigma * rho - 1.0)
            phi_map = {}
            for tm in two_m_list:
                m = 0.5 * tm
                z = 0.5 * (m + 1j * sigma * kz_vals[tm])
                phi_map[tm] = np.sqrt(
                    q_number_ratio(l_param - z, h) * q_number_ratio(l_param + z + 1.0, h)
                )
            for tm in two_m_list[:-1]:
                tm_next = tm + 2
                u_src = kz_vecs[tm]
                u_dst = kz_vecs[tm_next]
                e0 = 0.5 * (lp_j[tm] + 1j * sigma * kp_j[tm])
                f0 = 0.5 * (lp_j[tm].T + 1j * sigma * kp_j[tm].conj().T)
                phi_src = phi_map[tm]
                e_blk = (u_dst.conj().T @ e0 @ u_src) * phi_src[None, :]
                f_blk = phi_src[:, None] * (u_src.conj().T @ f0 @ u_dst)
                e_dst[tm] = u_dst @ e_blk @ u_src.conj().T
                f_dst[tm_next] = u_src @ f_blk @ u_dst.conj().T

        kp_full = np.zeros((dim, dim), dtype=np.complex128)
        km_full = np.zeros((dim, dim), dtype=np.complex128)
        for tm in two_m_list[:-1]:
            kp_full[offsets[tm + 2], offsets[tm]] = (ea_j[tm] - eb_j[tm]) / 1j
        for tm in two_m_list[1:]:
            km_full[offsets[tm - 2], offsets[tm]] = (fa_j[tm] - fb_j[tm]) / 1j
        kx = 0.5 * (kp_full + km_full)
        ky = (kp_full - km_full) / (2.0j)

    return {
        "species": species,
        "s": s,
        "depth": depth,
        "area": area,
        "h": h,
        "dim": dim,
        "j_vec": j_vec,
        "m_vec": m_vec,
        "L": [lx, ly, lz],
        "K": [kx, ky, kz_full],
    }


def su2_spin_matrices(j: float) -> list[np.ndarray]:
    """Exact Hermitian spin-j SU(2) generators [Lx, Ly, Lz] satisfying [Li, Lj] = i eps_ijk Lk."""
    two_j = int(round(2.0 * j))
    dim = two_j + 1
    m_vals = np.array([j - k for k in range(dim)], dtype=np.float64)
    lz = np.diag(m_vals).astype(np.complex128)
    lp = np.zeros((dim, dim), dtype=np.complex128)
    for k in range(dim - 1):
        m_low = m_vals[k + 1]
        lp[k, k + 1] = math.sqrt((j - m_low) * (j + m_low + 1.0))
    lm = lp.conj().T
    lx = 0.5 * (lp + lm)
    ly = (lp - lm) / (2.0j)
    return [lx, ly, lz]


def lorentz_15_residuals(L: list[np.ndarray], K: list[np.ndarray]) -> dict[str, list[float]]:
    """Compute operator norms of all 15 Lorentz commutator relations."""
    rot = []
    for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        rot.append(svd_norm(L[i] @ L[j] - L[j] @ L[i] - 1j * L[k]))
    rot_boost = []
    for i in range(3):
        for j in range(3):
            comm = L[i] @ K[j] - K[j] @ L[i]
            if (i, j) in EPS_3D:
                sgn, k = EPS_3D[(i, j)]
                comm = comm - 1j * sgn * K[k]
            rot_boost.append(svd_norm(comm))
    boost_boost = []
    for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        boost_boost.append(svd_norm(K[i] @ K[j] - K[j] @ K[i] + 1j * L[k]))
    return {
        "rot_3": rot,
        "rot_boost_9": rot_boost,
        "boost_boost_3": boost_boost,
        "max_rot": max(rot),
        "max_rot_boost": max(rot_boost),
        "max_boost_boost": max(boost_boost),
        "max_all15": max(rot + rot_boost + boost_boost),
    }


def build_inv1_slab() -> dict[str, object]:
    """Rebuild the exact 480-dim width-two INV-1 slab and split T into T_even + T_odd."""
    pairs = [(i, j) for i in range(16) for j in range(i + 1, 16)]
    pair_idx = {pair: idx for idx, pair in enumerate(pairs)}
    dim = 4 * len(pairs)  # 480

    def apply_hop(pair: tuple[int, int], src: int, dst: int):
        if src not in pair:
            return None
        rem = [x for x in pair if x != src]
        sgn_ann = -1 if pair.index(src) == 1 else 1
        if dst in rem:
            return None
        other = rem[0]
        return ((dst, other), sgn_ann) if dst < other else ((other, dst), -sgn_ann)

    def apply_four_fermion(pair: tuple[int, int], a1: int, a2: int, c1: int, c2: int):
        if set(pair) != {a1, a2} or c1 == c2:
            return None
        i, j = pair
        sgn_ann = -1 if (a1 == i and a2 == j) else 1
        return ((c2, c1), sgn_ann) if c2 < c1 else ((c1, c2), -sgn_ann)

    def transverse_flux(pair: tuple[int, int]) -> int:
        left_count = sum(1 for orb in pair if orb < 8)
        return (left_count + 1) % 2

    f_mat = np.zeros((dim, dim), dtype=np.int64)
    e_mat = np.zeros((dim, dim), dtype=np.int64)
    b_mat = np.zeros((dim, dim), dtype=np.int64)
    gauss_diag = np.zeros(dim, dtype=np.int64)
    vert_parity_diag = np.zeros(dim, dtype=np.int64)

    for pi, pair in enumerate(pairs):
        fl = transverse_flux(pair)
        for g in range(4):
            col = 4 * pi + g
            gauss_diag[col] = 1 - 2 * fl
            vert_parity_diag[col] = 1 - 2 * (((g & 1) ^ ((g >> 1) & 1)))

            occ_12_13 = 1 if (12 in pair and 13 in pair) else 0
            occ_14_15 = 1 if (14 in pair and 15 in pair) else 0
            f_mat[col, col] -= 400 * (occ_12_13 + occ_14_15)
            e_mat[col, col] = 140 * ((g & 1) + ((g >> 1) & 1)) + 35 * fl
            b_mat[4 * pi + (g ^ 3), col] = -18

            for s in range(2):
                for flv in range(4):
                    p_orb = 8 * s + flv
                    m_orb = 8 * s + 4 + flv
                    for src, dst in ((p_orb, m_orb), (m_orb, p_orb)):
                        hit = apply_hop(pair, src, dst)
                        if hit is not None:
                            new_pair, sgn = hit
                            npi = pair_idx[new_pair]
                            f_mat[4 * npi + g, col] += -25 * sgn
                            f_mat[4 * npi + (g ^ (1 << s)), col] += 100 * sgn

            for flv in range(4):
                m0, p1 = 4 + flv, 8 + flv
                for src, dst in ((m0, p1), (p1, m0)):
                    hit = apply_hop(pair, src, dst)
                    if hit is not None:
                        new_pair, sgn = hit
                        npi = pair_idx[new_pair]
                        f_mat[4 * npi + g, col] += 100 * sgn

            for a1, a2, c1, c2 in ((14, 15, 13, 12), (12, 13, 15, 14)):
                hit = apply_four_fermion(pair, a1, a2, c1, c2)
                if hit is not None:
                    new_pair, sgn = hit
                    npi = pair_idx[new_pair]
                    f_mat[4 * npi + g, col] += -200 * sgn

    gauss_violations = 0
    for pair in pairs:
        fl0 = transverse_flux(pair)
        for flv in range(4):
            for s in range(2):
                for src, dst in ((8 * s + flv, 8 * s + 4 + flv), (8 * s + 4 + flv, 8 * s + flv)):
                    hit = apply_hop(pair, src, dst)
                    if hit is not None and transverse_flux(hit[0]) != fl0:
                        gauss_violations += 1
            for src, dst in ((4 + flv, 8 + flv), (8 + flv, 4 + flv)):
                hit = apply_hop(pair, src, dst)
                if hit is not None and transverse_flux(hit[0]) == fl0:
                    gauss_violations += 1

    h_mat = f_mat + e_mat + b_mat
    t_mat = f_mat + 2 * e_mat + 3 * b_mat
    h_float = h_mat / 100.0
    t_float = t_mat / 100.0

    h_eigs = np.linalg.eigvalsh(h_float)
    t_eigs = np.linalg.eigvalsh(t_float)
    neutral_gap = float(h_eigs[1] - h_eigs[0])
    stress_norm = float(max(abs(t_eigs[0]), abs(t_eigs[-1])))

    g_mat = np.diag(gauss_diag.astype(np.float64))
    t_even = 0.5 * (t_float + g_mat @ t_float @ g_mat)
    t_odd = 0.5 * (t_float - g_mat @ t_float @ g_mat)

    idx0 = np.flatnonzero(gauss_diag == 1)
    idx1 = np.flatnonzero(gauss_diag == -1)
    t_even_0 = t_even[np.ix_(idx0, idx0)]
    t_even_1 = t_even[np.ix_(idx1, idx1)]
    t_odd_10 = t_odd[np.ix_(idx1, idx0)]

    norm_even_0 = svd_norm(t_even_0)
    norm_even_1 = svd_norm(t_even_1)
    norm_even = svd_norm(t_even)
    norm_odd = svd_norm(t_odd)

    return {
        "dimension": dim,
        "gauss_violations": gauss_violations,
        "flux0_dim": int(len(idx0)),
        "flux1_dim": int(len(idx1)),
        "vert_parity_plus_dim": int(np.sum(vert_parity_diag == 1)),
        "vert_parity_minus_dim": int(np.sum(vert_parity_diag == -1)),
        "hermiticity_max": float(np.max(np.abs(t_float - t_float.T))),
        "neutral_gap": neutral_gap,
        "stress_norm": stress_norm,
        "t_even_norm": norm_even,
        "t_even_flux0_norm": norm_even_0,
        "t_even_flux1_norm": norm_even_1,
        "t_even_max_sector_norm": max(norm_even_0, norm_even_1),
        "t_odd_norm": norm_odd,
        "split_reconstruction_err": float(np.max(np.abs(t_float - (t_even + t_odd)))),
        "comm_g_teven_max": float(np.max(np.abs(g_mat @ t_even - t_even @ g_mat))),
        "anticomm_g_todd_max": float(np.max(np.abs(g_mat @ t_odd + t_odd @ g_mat))),
        "T": t_float,
        "T_even": t_even,
        "T_odd": t_odd,
        "T_even_0": t_even_0,
        "T_even_1": t_even_1,
        "T_odd_10": t_odd_10,
        "G_trans": gauss_diag,
    }


def build_u1_matter_control() -> dict[str, object]:
    """Explicit 6-dim U(1)-charged matter control with q_M in {-1, 0, +1} (2 states per charge)."""
    charges = np.array([-1, -1, 0, 0, 1, 1], dtype=np.int64)
    q_mat = np.diag(charges.astype(np.float64))

    # Charge-diagonal blocks T_even^{(q)} with distinct spectral norms (3.5, 5.0, 2.5)
    t_m1 = np.array([[2.0, 1.5], [1.5, 2.0]], dtype=np.float64)  # eigs 3.5, 0.5
    t_0 = np.array([[3.0, 2.0], [2.0, 3.0]], dtype=np.float64)   # eigs 5.0, 1.0
    t_p1 = np.array([[-1.5, 1.0], [1.0, -1.5]], dtype=np.float64)  # eigs -2.5, -0.5

    t_even = np.zeros((6, 6), dtype=np.float64)
    t_even[0:2, 0:2] = t_m1
    t_even[2:4, 2:4] = t_0
    t_even[4:6, 4:6] = t_p1

    # Charge-changing Delta q = +-1 hopping blocks
    hop_0_m1 = np.array([[1.2, -0.4], [0.3, 0.9]], dtype=np.float64)
    hop_p1_0 = np.array([[0.8, 0.5], [-0.2, 1.1]], dtype=np.float64)
    t_odd = np.zeros((6, 6), dtype=np.float64)
    t_odd[2:4, 0:2] = hop_0_m1
    t_odd[0:2, 2:4] = hop_0_m1.T
    t_odd[4:6, 2:4] = hop_p1_0
    t_odd[2:4, 4:6] = hop_p1_0.T

    t_tot = t_even + t_odd
    sec_norms = {
        "-1": svd_norm(t_m1),
        "0": svd_norm(t_0),
        "+1": svd_norm(t_p1),
    }
    return {
        "charges": charges,
        "Q_M": q_mat,
        "T": t_tot,
        "T_even": t_even,
        "T_odd": t_odd,
        "T_even_blocks": {-1: t_m1, 0: t_0, 1: t_p1},
        "T_odd_hop_0_m1": hop_0_m1,
        "T_odd_hop_p1_0": hop_p1_0,
        "sector_norms": sec_norms,
        "t_even_max_sector_norm": max(sec_norms.values()),
        "t_odd_norm": svd_norm(t_odd),
        "comm_q_teven_max": float(np.max(np.abs(q_mat @ t_even - t_even @ q_mat))),
    }


def hermitian_basis(d: int) -> np.ndarray:
    """Real-parameter orthonormal basis B (d^2 x d^2) for d x d Hermitian matrices."""
    cols = []
    inv_rt2 = 1.0 / math.sqrt(2.0)
    for r in range(d):
        m = np.zeros((d, d), dtype=np.complex128)
        m[r, r] = 1.0
        cols.append(m.ravel())
        for c in range(r + 1, d):
            m1 = np.zeros((d, d), dtype=np.complex128)
            m1[r, c] = inv_rt2
            m1[c, r] = inv_rt2
            m2 = np.zeros((d, d), dtype=np.complex128)
            m2[r, c] = 1j * inv_rt2
            m2[c, r] = -1j * inv_rt2
            cols.append(m1.ravel())
            cols.append(m2.ravel())
    return np.column_stack(cols)


def ad_left(a: np.ndarray) -> np.ndarray:
    """Matrix representation of X -> [a, X] on row-major vec(X)."""
    eye = np.eye(len(a), dtype=np.complex128)
    return np.kron(a, eye) - np.kron(eye, a.T)


def ad_right(b: np.ndarray) -> np.ndarray:
    """Matrix representation of X -> [X, b] on row-major vec(X)."""
    eye = np.eye(len(b), dtype=np.complex128)
    return np.kron(eye, b.T) - np.kron(b, eye)


def solve_single_rxy(
    lx: np.ndarray,
    ky: np.ndarray,
    rhs_mat: np.ndarray,
    *,
    hermitian: bool = False,
    allowed_mask: np.ndarray | None = None,
) -> dict[str, object]:
    """Minimize ||[Lx, dKy] + [dLx, Ky] - rhs_mat||_F and report operator norm & partial trace."""
    d = len(lx)
    a_full = np.hstack([ad_right(ky), ad_left(lx)])  # [vec(dLx), vec(dKy)]
    rhs_vec = rhs_mat.ravel()

    if hermitian:
        b_h = hermitian_basis(d)
        if allowed_mask is not None:
            keep = [
                col_i
                for col_i in range(b_h.shape[1])
                if np.all(np.abs(b_h[:, col_i].reshape(d, d)[~allowed_mask]) < 1e-14)
            ]
            b_h = b_h[:, keep]
        b_blk = np.kron(np.eye(2, dtype=np.complex128), b_h)
        a_c = a_full @ b_blk
        a_real = np.vstack([a_c.real, a_c.imag])
        b_real = np.concatenate([rhs_vec.real, rhs_vec.imag])
        sol, _, rank, _ = lstsq(a_real, b_real, cond=1e-10, lapack_driver="gelsd")
        res_mat = (a_c @ sol - rhs_vec).reshape(d, d)
        nb = b_h.shape[1]
        dlx = (b_h @ sol[:nb]).reshape(d, d)
        dky = (b_h @ sol[nb:]).reshape(d, d)
        herm_err = max(
            float(np.max(np.abs(dlx - dlx.conj().T))),
            float(np.max(np.abs(dky - dky.conj().T))),
        )
    else:
        if allowed_mask is not None:
            idx = np.flatnonzero(allowed_mask.ravel())
            n2 = d * d
            cols_keep = np.concatenate([idx, n2 + idx])
            a_use = a_full[:, cols_keep]
            sol, _, rank, _ = lstsq(a_use, rhs_vec, cond=1e-10, lapack_driver="gelsd")
            res_mat = (a_use @ sol - rhs_vec).reshape(d, d)
        else:
            sol, _, rank, _ = lstsq(a_full, rhs_vec, cond=1e-10, lapack_driver="gelsd")
            res_mat = (a_full @ sol - rhs_vec).reshape(d, d)
        herm_err = None

    return {
        "op_norm": svd_norm(res_mat),
        "frob_norm": float(np.linalg.norm(res_mat, "fro")),
        "trace_abs": float(abs(np.trace(res_mat))),
        "rank": int(rank),
        "hermiticity_err": herm_err,
        "res_mat": res_mat,
    }


def solve_all15_fixed_dkz(
    L: list[np.ndarray],
    K: list[np.ndarray],
    ins_kz: np.ndarray,
    *,
    proj_mat: np.ndarray | None = None,
    hermitian: bool = False,
    allowed_mask: np.ndarray | None = None,
) -> dict[str, object]:
    """Solve all 15 first-order Lorentz relations over (dLx, dLy, dLz, dKx, dKy) with fixed ins_kz."""
    lx, ly, lz = L
    kx, ky, kz = K
    d = len(lx)
    n2 = d * d
    if proj_mat is None:
        d_p = d
        p_eye = None
    else:
        d_p = proj_mat.shape[0]
        p_eye = np.kron(proj_mat, proj_mat)

    def apply_p(mat_op: np.ndarray) -> np.ndarray:
        return mat_op if p_eye is None else (p_eye @ mat_op)

    ins_proj = ins_kz if proj_mat is None else (proj_mat @ ins_kz @ proj_mat.T)
    ins_vec = ins_proj.ravel()
    z_vec = np.zeros(d_p * d_p, dtype=np.complex128)
    zero_blk = np.zeros((d_p * d_p, n2), dtype=np.complex128)

    rows_a: list[np.ndarray] = []
    rows_b: list[np.ndarray] = []

    def add_eq(terms: list[tuple[int, np.ndarray]], rhs_vec: np.ndarray) -> None:
        blks = [zero_blk.copy() for _ in range(5)]
        for v_idx, mat_op in terms:
            blks[v_idx] = blks[v_idx] + mat_op
        rows_a.append(np.hstack(blks))
        rows_b.append(rhs_vec)

    eye_full = np.eye(n2, dtype=np.complex128)
    p_id = eye_full if p_eye is None else p_eye

    # 3 SU(2) relations: [dLa, Lb] + [La, dLb] - i dLc = 0
    for a_i, a_m, b_i, b_m, c_i in (
        (0, lx, 1, ly, 2),
        (1, ly, 2, lz, 0),
        (2, lz, 0, lx, 1),
    ):
        add_eq(
            [
                (a_i, apply_p(ad_right(b_m))),
                (b_i, apply_p(ad_left(a_m))),
                (c_i, -1j * p_id),
            ],
            z_vec,
        )

    # 9 rotation-boost relations: [dLi, Kj] + [Li, dKj] - i eps_ijk dKk = rhs from fixed ins_kz
    l_list = [(0, lx), (1, ly), (2, lz)]
    k_list = [(3, kx), (4, ky), (None, kz)]
    for i_idx, (li_var, li_mat) in enumerate(l_list):
        for j_idx, (kj_var, kj_mat) in enumerate(k_list):
            terms = [(li_var, apply_p(ad_right(kj_mat)))]
            rhs = z_vec.copy()
            if kj_var is not None:
                terms.append((kj_var, apply_p(ad_left(li_mat))))
            else:
                comm_li_ins = li_mat @ ins_kz - ins_kz @ li_mat
                if proj_mat is not None:
                    comm_li_ins = proj_mat @ comm_li_ins @ proj_mat.T
                rhs = rhs - comm_li_ins.ravel()
            if (i_idx, j_idx) in EPS_3D:
                sgn, k_idx = EPS_3D[(i_idx, j_idx)]
                kk_var = k_list[k_idx][0]
                if kk_var is not None:
                    terms.append((kk_var, -1j * sgn * p_id))
                else:
                    rhs = rhs + (1j * sgn) * ins_vec
            add_eq(terms, rhs)

    # 3 boost-boost relations: [dKi, Kj] + [Ki, dKj] + i dLk = rhs from fixed ins_kz
    for i_idx, j_idx, k_idx in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        ki_var, ki_mat = k_list[i_idx]
        kj_var, kj_mat = k_list[j_idx]
        lk_var = l_list[k_idx][0]
        terms = [(lk_var, 1j * p_id)]
        rhs = z_vec.copy()
        if ki_var is not None:
            terms.append((ki_var, apply_p(ad_right(kj_mat))))
        else:
            c_mat = ins_kz @ kj_mat - kj_mat @ ins_kz
            if proj_mat is not None:
                c_mat = proj_mat @ c_mat @ proj_mat.T
            rhs = rhs - c_mat.ravel()
        if kj_var is not None:
            terms.append((kj_var, apply_p(ad_left(ki_mat))))
        else:
            c_mat = ki_mat @ ins_kz - ins_kz @ ki_mat
            if proj_mat is not None:
                c_mat = proj_mat @ c_mat @ proj_mat.T
            rhs = rhs - c_mat.ravel()
        add_eq(terms, rhs)

    a_sys = np.vstack(rows_a)
    b_sys = np.concatenate(rows_b)

    if hermitian:
        b_h = hermitian_basis(d)
        if allowed_mask is not None:
            keep = [
                col_i
                for col_i in range(b_h.shape[1])
                if np.all(np.abs(b_h[:, col_i].reshape(d, d)[~allowed_mask]) < 1e-14)
            ]
            b_h = b_h[:, keep]
        b_blk = np.kron(np.eye(5, dtype=np.complex128), b_h)
        a_c = a_sys @ b_blk
        a_real = np.vstack([a_c.real, a_c.imag])
        b_real = np.concatenate([b_sys.real, b_sys.imag])
        sol, _, rank, _ = lstsq(a_real, b_real, cond=1e-10, lapack_driver="gelsd")
        res = a_c @ sol - b_sys
        nb = b_h.shape[1]
        vars_mats = [(b_h @ sol[k * nb : (k + 1) * nb]).reshape(d, d) for k in range(5)]
        herm_err = max(float(np.max(np.abs(m - m.conj().T))) for m in vars_mats)
    else:
        if allowed_mask is not None:
            idx = np.flatnonzero(allowed_mask.ravel())
            cols_keep = np.concatenate([k * n2 + idx for k in range(5)])
            a_use = a_sys[:, cols_keep]
            sol, _, rank, _ = lstsq(a_use, b_sys, cond=1e-10, lapack_driver="gelsd")
            res = a_use @ sol - b_sys
            vars_mats = None
        else:
            sol, _, rank, _ = lstsq(a_sys, b_sys, cond=1e-10, lapack_driver="gelsd")
            res = a_sys @ sol - b_sys
            vars_mats = [sol[k * n2 : (k + 1) * n2].reshape(d, d) for k in range(5)]
        herm_err = None

    blk_sz = d_p * d_p
    per_rel_ops = [
        svd_norm(res[k * blk_sz : (k + 1) * blk_sz].reshape(d_p, d_p)) for k in range(15)
    ]
    return {
        "max_op_all15": max(per_rel_ops),
        "max_op_rot3": max(per_rel_ops[0:3]),
        "max_op_rotboost9": max(per_rel_ops[3:12]),
        "max_op_boostboost3": max(per_rel_ops[12:15]),
        "rxy_op": per_rel_ops[4],  # [Lx, Ky] - i Kz is eq index 3 + (0*3 + 1) = 4
        "ryx_op": per_rel_ops[6],  # [Ly, Kx] + i Kz is eq index 3 + (1*3 + 0) = 6
        "per_rel_ops": per_rel_ops,
        "frob_norm": float(np.linalg.norm(res)),
        "rank": int(rank),
        "hermiticity_err": herm_err,
        "vars_mats": vars_mats,
    }
