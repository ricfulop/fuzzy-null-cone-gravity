"""Probe 4: Independent 480-dim INV-1 slab, SM48 matrix traces, and coordinated deformation test."""

import json
import math
from pathlib import Path

import numpy as np
from scipy.linalg import lstsq, svdvals

from independent_sl2cq import IndependentShell

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
TARGET_DIR = REPO / "exploratory/wave54_b2_sl2cq_decoupling_dynamical"
AREAS = [1024, 16384, 262144, 2097152, 8388608]
MATTER_WORDS = ["gg", "gf", "ggg", "ggf", "gff"]


def build_inv1_independent():
    """Rebuild width-two 480-dim INV-1 slab via sorted two-fermion tuple basis and Wick signs."""
    pairs = [(i, j) for i in range(16) for j in range(i + 1, 16)]
    pair_idx = {pair: idx for idx, pair in enumerate(pairs)}
    n_fock = len(pairs)  # 120
    dim = 4 * n_fock  # 480

    def apply_hop(pair, src, dst):
        """Apply c_dst^dagger c_src to sorted 2-fermion tuple (i, j) with exact antisymmetry."""
        if src not in pair:
            return None
        rem = [x for x in pair if x != src]
        sgn_ann = -1 if pair.index(src) == 1 else 1
        if dst in rem:
            return None
        other = rem[0]
        if dst < other:
            return (dst, other), sgn_ann
        return (other, dst), -sgn_ann

    def apply_four_fermion(pair, a1, a2, c1, c2):
        """Apply c_{c2}^dag c_{c1}^dag c_{a2} c_{a1} to 2-fermion state (i, j)."""
        # First annihilate a1, then a2; only nonzero when {a1, a2} == set(pair).
        if set(pair) != {a1, a2}:
            return None
        i, j = pair
        # c_{a2} c_{a1} |i, j> where |i, j> = c_i^dag c_j^dag |0>:
        # c_j c_i |i, j> = -|0>, c_i c_j |i, j> = +|0>.
        sgn_ann = -1 if (a1 == i and a2 == j) else 1
        # c_{c2}^dag c_{c1}^dag |0>: sorted (min, max) gets +1 if c2 < c1 else -1.
        if c1 == c2:
            return None
        if c2 < c1:
            return (c2, c1), sgn_ann
        return (c1, c2), -sgn_ann

    def transverse_flux(pair):
        left_count = sum(1 for orb in pair if orb < 8)
        return (left_count + 1) % 2

    f_mat = np.zeros((dim, dim), dtype=np.int64)
    e_mat = np.zeros((dim, dim), dtype=np.int64)
    b_mat = np.zeros((dim, dim), dtype=np.int64)

    # Diagonal Gauss operator eigenvalues G_transverse = (-1)^(flux(pair))
    gauss_diag = np.zeros(dim, dtype=np.int64)
    for pi, pair in enumerate(pairs):
        fl = transverse_flux(pair)
        for g in range(4):
            col = 4 * pi + g
            gauss_diag[col] = 1 - 2 * fl

            # Mirror diagonal contact terms on orbitals (12,13) and (14,15)
            occ_12_13 = 1 if (12 in pair and 13 in pair) else 0
            occ_14_15 = 1 if (14 in pair and 15 in pair) else 0
            f_mat[col, col] -= 400 * (occ_12_13 + occ_14_15)

            # Electric energy: 140 * (# active vertical links) + 35 * (transverse flux)
            e_mat[col, col] = 140 * ((g & 1) + ((g >> 1) & 1)) + 35 * fl

            # Magnetic plaquette flip: a -> a xor 3 with coupling -18
            b_mat[4 * pi + (g ^ 3), col] = -18

            # Intra-site chiral hopping (s=0,1; f=0..3; p=8s+f <-> m=8s+4+f)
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

            # Transverse inter-site hopping (m_0 = 4+f <-> p_1 = 8+f, flips transverse flux)
            for flv in range(4):
                m0, p1 = 4 + flv, 8 + flv
                for src, dst in ((m0, p1), (p1, m0)):
                    hit = apply_hop(pair, src, dst)
                    if hit is not None:
                        new_pair, sgn = hit
                        npi = pair_idx[new_pair]
                        f_mat[4 * npi + g, col] += 100 * sgn

            # Mirror pair-hopping: -200 * (c12^dag c13^dag c15 c14 + h.c.)
            for a1, a2, c1, c2 in ((14, 15, 13, 12), (12, 13, 15, 14)):
                hit = apply_four_fermion(pair, a1, a2, c1, c2)
                if hit is not None:
                    new_pair, sgn = hit
                    npi = pair_idx[new_pair]
                    f_mat[4 * npi + g, col] += -200 * sgn

    # Verify Gauss law conservation explicitly on every nonzero off-diagonal transition:
    # Intra-site terms must commute with gauss_diag; transverse hops must anti-commute.
    h_mat = f_mat + e_mat + b_mat
    t_mat = f_mat + 2 * e_mat + 3 * b_mat

    # Re-check exact transverse flux selection rule per hopping term:
    gauss_violations = 0
    for pi, pair in enumerate(pairs):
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

    return f_mat, e_mat, b_mat, h_mat, t_mat, gauss_violations


def sm48_matrix_anomaly_traces(stress_int, remove_ec=False):
    """Explicit matrix-representation anomaly trace audit on 3 generations of SM16 (48 Weyl)."""
    # Build explicit SU(3) fundamental T3, T8 (diagonal Cartan) and Gell-Mann T1..T8,
    # and SU(2) Pauli tau_1, tau_2, tau_3 on the full left-handed fermion space.
    lam = [
        np.array([[0, 1, 0], [1, 0, 0], [0, 0, 0]], complex),
        np.array([[0, -1j, 0], [1j, 0, 0], [0, 0, 0]], complex),
        np.array([[1, 0, 0], [0, -1, 0], [0, 0, 0]], complex),
        np.array([[0, 0, 1], [0, 0, 0], [1, 0, 0]], complex),
        np.array([[0, 0, -1j], [0, 0, 0], [1j, 0, 0]], complex),
        np.array([[0, 0, 0], [0, 0, 1], [0, 1, 0]], complex),
        np.array([[0, 0, 0], [0, 0, -1j], [0, 1j, 0]], complex),
        np.array([[1, 0, 0], [0, 1, 0], [0, 0, -2]], complex) / math.sqrt(3.0),
    ]
    t_su3_fund = [0.5 * m for m in lam]
    t_su3_anti = [-m.T for m in t_su3_fund]
    tau_su2 = [
        0.5 * np.array([[0, 1], [1, 0]], complex),
        0.5 * np.array([[0, -1j], [1j, 0]], complex),
        0.5 * np.array([[1, 0], [0, -1]], complex),
    ]

    # One generation blocks: (name, color_rep, weak_rep, 6*Y_int)
    gen = [
        ("Q_L", "3", "2", 1),
        ("u_c", "3bar", "1", -4),
        ("d_c", "3bar", "1", 2),
        ("L_L", "1", "2", -3),
        ("e_c", "1", "1", 6),
        ("nu_c", "1", "1", 0),
    ]
    blocks = []
    n_gens = 1 if remove_ec else 3
    for _ in range(n_gens):
        for name, c_rep, w_rep, y_val in gen:
            if remove_ec and name == "e_c":
                continue
            blocks.append((name, c_rep, w_rep, y_val))

    dim_c = {"1": 1, "3": 3, "3bar": 3}
    dim_w = {"1": 1, "2": 2}
    total_dim = sum(dim_c[c] * dim_w[w] for _, c, w, _ in blocks)

    y_mat = np.zeros((total_dim, total_dim), dtype=np.complex128)
    su3_mats = [np.zeros((total_dim, total_dim), dtype=np.complex128) for _ in range(8)]
    su2_mats = [np.zeros((total_dim, total_dim), dtype=np.complex128) for _ in range(3)]

    off = 0
    witten_doublets = 0
    for _, c_rep, w_rep, y_val in blocks:
        dc, dw = dim_c[c_rep], dim_w[w_rep]
        sl = slice(off, off + dc * dw)
        y_mat[sl, sl] = y_val * np.eye(dc * dw)
        if c_rep in ("3", "3bar"):
            gens = t_su3_fund if c_rep == "3" else t_su3_anti
            for a in range(8):
                su3_mats[a][sl, sl] = np.kron(gens[a], np.eye(dw))
        if w_rep == "2":
            witten_doublets += dc
            for a in range(3):
                su2_mats[a][sl, sl] = np.kron(np.eye(dc), tau_su2[a])
        off += dc * dw

    grav_y = float(np.real(np.trace(y_mat)))
    y_cubed = float(np.real(np.trace(y_mat @ y_mat @ y_mat)))
    su3_cubed_max = max(
        float(abs(np.trace((su3_mats[a] @ su3_mats[b] + su3_mats[b] @ su3_mats[a]) @ su3_mats[c])))
        for a in range(8)
        for b in range(8)
        for c in range(8)
    )
    su3_sq_y_max = max(
        float(abs(np.trace(su3_mats[a] @ su3_mats[b] @ y_mat)))
        for a in range(8)
        for b in range(8)
    )
    su2_sq_y_max = max(
        float(abs(np.trace(su2_mats[a] @ su2_mats[b] @ y_mat)))
        for a in range(3)
        for b in range(3)
    )
    su2_cubed_max = max(
        float(abs(np.trace((su2_mats[a] @ su2_mats[b] + su2_mats[b] @ su2_mats[a]) @ su2_mats[c])))
        for a in range(3)
        for b in range(3)
        for c in range(3)
    )

    stress_max = int(np.max(np.abs(stress_int)))
    return {
        "fermion_dim": total_dim,
        "gravity_y": round(grav_y, 12),
        "y_cubed": round(y_cubed, 12),
        "su3_cubed_max_all_512_triples": su3_cubed_max,
        "su3_sq_y_max_all_64_pairs": su3_sq_y_max,
        "su2_sq_y_max_all_9_pairs": su2_sq_y_max,
        "su2_cubed_max_all_27_triples": su2_cubed_max,
        "witten_doublet_count": witten_doublets,
        "witten_parity": witten_doublets % 2,
        "operator_lift_max_residual": float(
            max(abs(grav_y), abs(y_cubed), su3_cubed_max, su3_sq_y_max, su2_sq_y_max, su2_cubed_max)
            * stress_max
        ),
    }


def _full_cartesian_generators(species, depth, profile="sharp"):
    """Build full dense Cartesian Lorentz generators (L_x, L_y, L_z, K_x, K_y, K_z) on H_geom^(N)."""
    sh = IndependentShell(species, depth, None, profile)
    offsets = {}
    cursor = 0
    j_all = []
    m_all = []
    for tm in sh.two_m_list:
        n = len(sh.j_grids[tm])
        offsets[tm] = slice(cursor, cursor + n)
        cursor += n
        j_all.append(sh.j_grids[tm])
        m_all.append(np.full(n, 0.5 * tm))
    dim = cursor
    j_vec = np.concatenate(j_all)
    m_vec = np.concatenate(m_all)

    lz = np.diag(m_vec).astype(np.complex128)
    lp = np.zeros((dim, dim), dtype=np.complex128)
    kz = np.zeros((dim, dim), dtype=np.complex128)
    for tm in sh.two_m_list:
        sl = offsets[tm]
        kz[sl, sl] = sh.kz_jbasis[tm]
        if tm in sh.lp_j:
            lp[offsets[tm + 2], sl] = sh.lp_j[tm]

    lm = lp.conj().T
    lx = 0.5 * (lp + lm)
    ly = (lp - lm) / (2.0j)
    kp = kz @ lp - lp @ kz
    km = kp.conj().T
    kx = 0.5 * (kp + km)
    ky = (kp - km) / (2.0j)
    return {"Lx": lx, "Ly": ly, "Lz": lz, "Kx": kx, "Ky": ky, "Kz": kz}, j_vec


def test_coordinated_deformation_obstruction(stress_norm):
    """Test whether coordinated (delta L_i, delta K_i) can cancel O(A^{-1}) non-cocycle.

    Because L_i^(0) = L_i x I_480 and K_i^(0) = K_i x I_480 are scalar on the 480-dim matter
    space while the insertion delta K_z = lambda_eff * (I_G x T) is diagonal in T's orthonormal
    eigenbasis with spectral radius ||T||_2, the full 480-dim linear deformation system decouples
    EXACTLY into scalar geometry systems scaled by each eigenvalue tau_alpha of T.
    """
    results = {}

    for species, depth in (("f", 3), ("f", 4), ("g", 3), ("g", 4)):
        gens, j_vec = _full_cartesian_generators(species, depth, "sharp")
        lx, ly, lz = gens["Lx"], gens["Ly"], gens["Lz"]
        kx, ky, kz = gens["Kx"], gens["Ky"], gens["Kz"]
        d = len(j_vec)
        eye = np.eye(d, dtype=np.complex128)

        # Verify exact sign of undeformed relation [L_x, K_y] = +i K_z (and [L_i, K_j] = i eps_ijk K_k)
        sign_minus = float(svdvals(lx @ ky - ky @ lx - 1j * kz)[0])
        sign_plus = float(svdvals(lx @ ky - ky @ lx + 1j * kz)[0])
        rot_check = float(svdvals(lx @ ly - ly @ lx - 1j * lz)[0])

        # --- Tier 1: Full finite-shell [L_x, dKy] + [dLx, K_y] = i I_G ---
        # Vectorize X -> vec(X) (row-major):
        # vec(A X - X A) = (A x I - I x A^T) vec(X)
        # vec(X B - B X) = (I x B^T - B x I) vec(X)
        def ad_left(a):
            return np.kron(a, eye) - np.kron(eye, a.T)

        def ad_right(b):
            return np.kron(eye, b.T) - np.kron(b, eye)

        a_full = np.hstack([ad_right(ky), ad_left(lx)])  # vars: [vec(dLx), vec(dKy)]
        rhs_full = (1j * eye).ravel()
        sol_full, _, rank_full, _ = lstsq(a_full, rhs_full, lapack_driver="gelsy")
        res_full_mat = (a_full @ sol_full - rhs_full).reshape(d, d)
        res_full_op = float(svdvals(res_full_mat)[0])
        res_full_frob = float(np.linalg.norm(res_full_mat, "fro"))
        partial_trace_full = complex(np.trace(res_full_mat))

        # --- Tier 2a: Strict interior P_int (lowest compact type j = s), boost-only (dL = 0) ---
        s_val = 2.0 if species == "g" else 0.5
        int_idx = np.flatnonzero(j_vec == s_val)
        d_int = len(int_idx)
        p_mat = np.zeros((d_int, d), dtype=np.complex128)
        p_mat[np.arange(d_int), int_idx] = 1.0
        # Projection operator vec(P M P^T) = (P x P) vec(M) (since P is real!)
        proj_both = np.kron(p_mat, p_mat)

        a_int_boost = proj_both @ ad_left(lx)
        rhs_int = (1j * np.eye(d_int, dtype=np.complex128)).ravel()
        sol_ib, _, _, _ = lstsq(a_int_boost, rhs_int, lapack_driver="gelsy")
        res_ib_mat = (a_int_boost @ sol_ib - rhs_int).reshape(d_int, d_int)
        res_ib_op = float(svdvals(res_ib_mat)[0])
        res_ib_frob = float(np.linalg.norm(res_ib_mat, "fro"))

        # --- Tier 2b: Strict interior P_int, single relation [Lx, Ky]=i Kz WITH dLx != 0 ---
        a_int_single = proj_both @ a_full
        sol_is, _, _, _ = lstsq(a_int_single, rhs_int, lapack_driver="gelsy")
        res_is_mat = (a_int_single @ sol_is - rhs_int).reshape(d_int, d_int)
        res_is_op = float(svdvals(res_is_mat)[0])
        sol_is_norm = float(np.linalg.norm(sol_is))

        # --- Tier 2c: Strict interior P_int, ALL 9 (rotation + rotation-boost) relations ---
        # Unknowns: (dLx, dLy, dLz, dKx, dKy) with dKz = I_G fixed!
        # Enforce P_int (...) P_int = 0 on:
        #   [Lx,Ly]-iLz, [Ly,Lz]-iLx, [Lz,Lx]-iLy (3 SU(2) relations)
        #   [Li,Kj]-i eps_ijk Kk for all 9 pairs (i,j) in {x,y,z}^2 (9 rotation-boost relations)
        # Note: dKz = I_G enters RHS of [Lx,Ky]=iKz (rhs +i I), [Ly,Kx]=-iKz (rhs -i I),
        # and [Lx,Kz]=-iKy (lhs has [Lx, I]=0), [Ly,Kz]=iKx (lhs has [Ly, I]=0), [Lz,Kz]=0.
        n2 = d * d
        zero = np.zeros((d_int * d_int, n2), dtype=np.complex128)
        p_eye = np.kron(p_mat, p_mat)
        # Variable order: 0:dLx, 1:dLy, 2:dLz, 3:dKx, 4:dKy
        rows_a = []
        rows_b = []
        z_int = np.zeros(d_int * d_int, dtype=np.complex128)
        id_int = np.eye(d_int, dtype=np.complex128).ravel()

        def add_eq(terms, rhs_vec):
            blk = [zero.copy() for _ in range(5)]
            for var_idx, mat_op in terms:
                blk[var_idx] = blk[var_idx] + mat_op
            rows_a.append(np.hstack(blk))
            rows_b.append(rhs_vec)

        # 3 SU(2) relations: [dLa, Lb] + [La, dLb] - i dLc = 0
        for (a_i, a_m, b_i, b_m, c_i) in (
            (0, lx, 1, ly, 2),
            (1, ly, 2, lz, 0),
            (2, lz, 0, lx, 1),
        ):
            add_eq(
                [
                    (a_i, p_eye @ ad_right(b_m)),
                    (b_i, p_eye @ ad_left(a_m)),
                    (c_i, -1j * p_eye),
                ],
                z_int,
            )

        # 9 rotation-boost relations: [dLi, Kj] + [Li, dKj] - i eps_ijk dKk = 0 (with dKz = I_G)
        l_list = [(0, lx), (1, ly), (2, lz)]
        k_list = [(3, kx), (4, ky), (None, kz)]
        eps = {
            (0, 1): (1, 2), (1, 0): (-1, 2),
            (1, 2): (1, 0), (2, 1): (-1, 0),
            (2, 0): (1, 1), (0, 2): (-1, 1),
        }
        for i_idx, (li_var, li_mat) in enumerate(l_list):
            for j_idx, (kj_var, kj_mat) in enumerate(k_list):
                terms = [(li_var, p_eye @ ad_right(kj_mat))]
                if kj_var is not None:
                    terms.append((kj_var, p_eye @ ad_left(li_mat)))
                rhs = z_int.copy()
                if (i_idx, j_idx) in eps:
                    sgn, k_idx = eps[(i_idx, j_idx)]
                    kk_var = k_list[k_idx][0]
                    if kk_var is not None:
                        terms.append((kk_var, -1j * sgn * p_eye))
                    else:
                        # -i * sgn * dKz moves to RHS as +i * sgn * I_int
                        rhs = (1j * sgn) * id_int
                add_eq(terms, rhs)

        # Check ONLY on small sizes (d <= 25) so dense lstsq stays fast (< 2s)
        a_sys = np.vstack(rows_a)
        b_sys = np.concatenate(rows_b)
        sol_sys, _, rank_sys, _ = lstsq(a_sys, b_sys, lapack_driver="gelsy")
        res_sys = a_sys @ sol_sys - b_sys
        # Max operator norm across all 12 interior-projected relations
        per_rel_ops = [
            float(svdvals(res_sys[k * d_int * d_int : (k + 1) * d_int * d_int].reshape(d_int, d_int))[0])
            for k in range(12)
        ]
        # Specifically the two equations containing dKz on RHS: [Lx,Ky]-iKz (idx 4) and [Ly,Kx]+iKz (idx 6)
        res_sys_max_op = max(per_rel_ops)
        res_sys_frob = float(np.linalg.norm(res_sys))

        # --- Tier 2d: Strict interior P_int, ALL 15 Lorentz relations (add [Ki,Kj]+i eps L_k) ---
        # Notice on P_int (lowest shell j=s, depth>=3), [Ki,Kj]+i eps L_k = 0 holds EXACTLY in the
        # undeformed algebra! So adding the 3 boost-boost equations tests full interior Lorentz closure.
        for (i_idx, j_idx, k_idx) in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
            ki_var, ki_mat = k_list[i_idx]
            kj_var, kj_mat = k_list[j_idx]
            lk_var = l_list[k_idx][0]
            terms = [(lk_var, 1j * p_eye)]
            if ki_var is not None:
                terms.append((ki_var, p_eye @ ad_right(kj_mat)))
            if kj_var is not None:
                terms.append((kj_var, p_eye @ ad_left(ki_mat)))
            # Since dKz = I_G commutes with everything, [dKz, Kj] = 0 and [Ki, dKz] = 0!
            add_eq(terms, z_int)

        a_full15 = np.vstack(rows_a)
        b_full15 = np.concatenate(rows_b)
        sol_15, _, rank_15, _ = lstsq(a_full15, b_full15, lapack_driver="gelsy")
        res_15 = a_full15 @ sol_15 - b_full15
        per_rel_15_ops = [
            float(svdvals(res_15[k * d_int * d_int : (k + 1) * d_int * d_int].reshape(d_int, d_int))[0])
            for k in range(15)
        ]
        res_15_max_op = max(per_rel_15_ops)
        res_15_frob = float(np.linalg.norm(res_15))

        # Also check strict right-projected interior R P_int = 0 (no leakage from P_int at all!)
        proj_right = np.kron(eye, p_mat)  # vec(M P^T) = (I x P) vec(M)
        a_right_12 = []
        b_right_12 = []
        z_right = np.zeros(d * d_int, dtype=np.complex128)
        id_right = p_mat.T.ravel()  # I_G @ P^T = P^T (shape d x d_int)
        zero_r = np.zeros((d * d_int, n2), dtype=np.complex128)

        def add_eq_r(terms, rhs_vec):
            blk = [zero_r.copy() for _ in range(5)]
            for var_idx, mat_op in terms:
                blk[var_idx] = blk[var_idx] + mat_op
            a_right_12.append(np.hstack(blk))
            b_right_12.append(rhs_vec)

        for (a_i, a_m, b_i, b_m, c_i) in ((0, lx, 1, ly, 2), (1, ly, 2, lz, 0), (2, lz, 0, lx, 1)):
            add_eq_r(
                [(a_i, proj_right @ ad_right(b_m)), (b_i, proj_right @ ad_left(a_m)), (c_i, -1j * proj_right)],
                z_right,
            )
        for i_idx, (li_var, li_mat) in enumerate(l_list):
            for j_idx, (kj_var, kj_mat) in enumerate(k_list):
                terms = [(li_var, proj_right @ ad_right(kj_mat))]
                if kj_var is not None:
                    terms.append((kj_var, proj_right @ ad_left(li_mat)))
                rhs = z_right.copy()
                if (i_idx, j_idx) in eps:
                    sgn, k_idx = eps[(i_idx, j_idx)]
                    kk_var = k_list[k_idx][0]
                    if kk_var is not None:
                        terms.append((kk_var, -1j * sgn * proj_right))
                    else:
                        rhs = (1j * sgn) * id_right
                add_eq_r(terms, rhs)

        a_r_mat = np.vstack(a_right_12)
        b_r_vec = np.concatenate(b_right_12)
        sol_r, _, _, _ = lstsq(a_r_mat, b_r_vec, lapack_driver="gelsy")
        res_r = a_r_mat @ sol_r - b_r_vec
        per_r_ops = [
            float(svdvals(res_r[k * d * d_int : (k + 1) * d * d_int].reshape(d, d_int))[0])
            for k in range(12)
        ]

        # --- Tier 3 (Hermitian 15-rel interior cancellation & exact edge trace-amplification) ---
        herm_tier = None
        if d <= 24:
            edge_idx = np.flatnonzero(j_vec != s_val)
            d_edge = len(edge_idx)
            q_mat = np.zeros((d_edge, d), dtype=np.complex128)
            q_mat[np.arange(d_edge), edge_idx] = 1.0
            h_basis = []
            for i_r in range(d):
                m_b = np.zeros((d, d), dtype=np.complex128)
                m_b[i_r, i_r] = 1.0
                h_basis.append(m_b.ravel())
                for j_r in range(i_r + 1, d):
                    m1 = np.zeros((d, d), dtype=np.complex128)
                    m1[i_r, j_r] = m1[j_r, i_r] = 1.0 / math.sqrt(2.0)
                    m2 = np.zeros((d, d), dtype=np.complex128)
                    m2[i_r, j_r] = 1j / math.sqrt(2.0)
                    m2[j_r, i_r] = -1j / math.sqrt(2.0)
                    h_basis.append(m1.ravel())
                    h_basis.append(m2.ravel())
            b_herm = np.column_stack(h_basis)
            b_block = np.kron(np.eye(5, dtype=np.complex128), b_herm)
            a_h_c = a_full15 @ b_block
            a_h_real = np.vstack([a_h_c.real, a_h_c.imag])
            b_h_real = np.concatenate([b_full15.real, b_full15.imag])
            sol_h, _, _, _ = lstsq(a_h_real, b_h_real, lapack_driver="gelsy")
            res_h_c = a_h_c @ sol_h - b_full15
            max_h_int_op = max(
                float(svdvals(res_h_c[k * d_int * d_int : (k + 1) * d_int * d_int].reshape(d_int, d_int))[0])
                for k in range(15)
            )
            d_lx_h = (b_herm @ sol_h[0:n2]).reshape(d, d)
            d_ky_h = (b_herm @ sol_h[4 * n2 : 5 * n2]).reshape(d, d)
            herm_err = max(
                float(np.max(np.abs(d_lx_h - d_lx_h.conj().T))),
                float(np.max(np.abs(d_ky_h - d_ky_h.conj().T))),
            )
            rxy_h = (lx @ d_ky_h - d_ky_h @ lx) + (d_lx_h @ ky - ky @ d_lx_h) - 1j * eye
            int_rxy_h = float(svdvals(p_mat @ rxy_h @ p_mat.T)[0])
            edge_rxy_h = float(svdvals(q_mat @ rxy_h @ q_mat.T)[0])
            full_rxy_h = float(svdvals(rxy_h)[0])
            j2_diag = j_vec * (j_vec + 1.0)
            j2_break = float(svdvals(np.diag(j2_diag) @ d_lx_h - d_lx_h @ np.diag(j2_diag))[0])
            herm_tier = {
                "edge_dim": d_edge,
                "exact_edge_amplification_lower_bound": float(d / d_edge),
                "max_interior_op_norm_all_15_relations": max_h_int_op,
                "hermiticity_residual": herm_err,
                "interior_Rxy_op_norm": int_rxy_h,
                "complement_edge_Rxy_op_norm": edge_rxy_h,
                "full_shell_Rxy_op_norm": full_rxy_h,
                "su2_j2_breaking_commutator_norm": j2_break,
                "matter_scaled_edge_Rxy_op_norm": edge_rxy_h * stress_norm,
                "matter_scaled_edge_lower_bound": (d / d_edge) * stress_norm,
            }

        results[f"{species}_N{depth}"] = {
            "geom_dim": d,
            "interior_dim": d_int,
            "undeformed_Lx_Ky_minus_iKz": sign_minus,
            "undeformed_Lx_Ky_plus_iKz": sign_plus,
            "undeformed_su2_residual": rot_check,
            "tier1_full_shell_unit_T": {
                "exact_partial_trace_lower_bound_op": 1.0,
                "exact_partial_trace_lower_bound_frob": math.sqrt(d),
                "min_op_norm_over_all_dLx_dKy": res_full_op,
                "min_frob_norm_over_all_dLx_dKy": res_full_frob,
                "partial_trace_imag": float(partial_trace_full.imag),
                "matter_scaled_min_op_norm": res_full_op * stress_norm,
                "rank": int(rank_full),
            },
            "tier2a_interior_boost_only_unit_T": {
                "exact_interior_trace_lower_bound_op": 1.0,
                "min_op_norm_over_all_dKy": res_ib_op,
                "min_frob_norm_over_all_dKy": res_ib_frob,
                "matter_scaled_min_op_norm": res_ib_op * stress_norm,
            },
            "tier2b_interior_single_rel_with_dLx_unit_T": {
                "min_op_norm_single_relation": res_is_op,
                "solution_frob_norm": sol_is_norm,
                "note": "Single [Lx,Ky] projected to P_int can leak trace to edge via non-SU(2) dLx*Ky",
            },
            "tier2c_interior_all_12_su2_and_rotboost_unit_T": {
                "min_max_op_norm_12_relations": res_sys_max_op,
                "min_frob_norm_12_relations": res_sys_frob,
                "matter_scaled_min_op_norm": res_sys_max_op * stress_norm,
                "rank": int(rank_sys),
            },
            "tier2d_interior_all_15_lorentz_unit_T": {
                "min_max_op_norm_15_relations": res_15_max_op,
                "min_frob_norm_15_relations": res_15_frob,
                "matter_scaled_min_op_norm": res_15_max_op * stress_norm,
                "rank": int(rank_15),
            },
            "tier2e_interior_columns_12_relations_unit_T": {
                "min_max_op_norm_12_relations": max(per_r_ops),
                "matter_scaled_min_op_norm": max(per_r_ops) * stress_norm,
            },
            "tier3_hermitian_interior_and_edge_amplification": herm_tier,
        }
    return results


def run_probe4():
    f_mat, e_mat, b_mat, h_mat, t_mat, gauss_v = build_inv1_independent()
    h_eigs = np.linalg.eigvalsh(h_mat / 100.0)
    t_eigs = np.linalg.eigvalsh(t_mat / 100.0)
    neutral_gap = float(h_eigs[1] - h_eigs[0])
    stress_norm = float(max(abs(t_eigs[0]), abs(t_eigs[-1])))

    herm_max = int(max(np.max(np.abs(m - m.T)) for m in (f_mat, e_mat, b_mat, h_mat, t_mat)))
    comm_ht_max = int(np.max(np.abs(h_mat @ t_mat - t_mat @ h_mat)))
    comm_fg_max = int(np.max(np.abs(f_mat @ (e_mat + b_mat) - (e_mat + b_mat) @ f_mat)))

    sm48 = sm48_matrix_anomaly_traces(t_mat, remove_ec=False)
    neg_ctrl = sm48_matrix_anomaly_traces(t_mat, remove_ec=True)

    # Fixed-site scaling across all 5 areas and 5 matter words
    word_rows = []
    slopes = {}
    for word in MATTER_WORDS:
        xs, ys = [], []
        for area in AREAS:
            shift = len(word) * (4.0 * math.pi / area) * stress_norm
            word_rows.append({
                "area": area,
                "word": word,
                "boost_correction": shift,
                "area_times_shift": area * shift,
            })
            xs.append(math.log(area))
            ys.append(math.log(shift))
        slopes[word] = float(np.polyfit(xs[-4:], ys[-4:], 1)[0])

    # Compare against PR #112 archived matter summary
    target_matter = json.loads((TARGET_DIR / "results" / "sweep.json").read_text())["matter"]
    target_gap = target_matter["hamiltonian_two_lowest"][1] - target_matter["hamiltonian_two_lowest"][0]

    deform = test_coordinated_deformation_obstruction(stress_norm)

    return {
        "inv1_slab": {
            "dimension": int(len(h_mat)),
            "gauss_violations": int(gauss_v),
            "hermiticity_integer_max": herm_max,
            "commutator_h_stress_integer_max": comm_ht_max,
            "commutator_fermion_gauge_integer_max": comm_fg_max,
            "hamiltonian_two_lowest": [float(h_eigs[0]), float(h_eigs[1])],
            "neutral_gap": neutral_gap,
            "target_neutral_gap": float(target_gap),
            "neutral_gap_abs_diff": abs(neutral_gap - target_gap),
            "stress_norm": stress_norm,
            "target_stress_norm": float(target_matter["stress_norm"]),
            "stress_norm_abs_diff": abs(stress_norm - float(target_matter["stress_norm"])),
            "stress_min_max_eigenvalues": [float(t_eigs[0]), float(t_eigs[-1])],
        },
        "sm48_anomaly_traces": sm48,
        "negative_control_no_ec": neg_ctrl,
        "fixed_site_matter_scaling": {
            "slopes": slopes,
            "rows": word_rows,
        },
        "coordinated_deformation_obstruction": deform,
    }


if __name__ == "__main__":
    res = run_probe4()
    res_dir = HERE / "results"
    res_dir.mkdir(exist_ok=True)
    (res_dir / "probe4_inv1_deformation.json").write_text(
        json.dumps(res, indent=2, sort_keys=True, allow_nan=False) + "\n"
    )
    inv = res["inv1_slab"]
    sm = res["sm48_anomaly_traces"]
    nc = res["negative_control_no_ec"]
    print(
        f"Probe 4 complete | dim={inv['dimension']} gap={inv['neutral_gap']:.12f} "
        f"(diff={inv['neutral_gap_abs_diff']:.2e}) | ||T||={inv['stress_norm']:.12f} | "
        f"[H,T]={inv['commutator_h_stress_integer_max']} | SM48 op_res={sm['operator_lift_max_residual']:.2e} "
        f"| neg_ctrl Y={nc['gravity_y']} Y^3={nc['y_cubed']}"
    )
    for k, v in res["coordinated_deformation_obstruction"].items():
        print(
            f"  {k}: T1_full_op={v['tier1_full_shell_unit_T']['min_op_norm_over_all_dLx_dKy']:.6f} "
            f"| T2a_boost_int={v['tier2a_interior_boost_only_unit_T']['min_op_norm_over_all_dKy']:.6f} "
            f"| T2b_single_dLx={v['tier2b_interior_single_rel_with_dLx_unit_T']['min_op_norm_single_relation']:.2e} "
            f"| T2c_all12_int={v['tier2c_interior_all_12_su2_and_rotboost_unit_T']['min_max_op_norm_12_relations']:.6f} "
            f"| T2d_all15_int={v['tier2d_interior_all_15_lorentz_unit_T']['min_max_op_norm_15_relations']:.6f} "
            f"| T2e_cols12={v['tier2e_interior_columns_12_relations_unit_T']['min_max_op_norm_12_relations']:.6f}"
        )
