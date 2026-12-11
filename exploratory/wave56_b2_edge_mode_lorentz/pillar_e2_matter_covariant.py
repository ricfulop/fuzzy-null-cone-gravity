"""Pillar E2: Matter-side covariant Lorentz generators and non-factorized entangling deformations."""
from __future__ import annotations

import argparse
import json
import time

import numpy as np
from scipy.linalg import lstsq

from sl2cq_core import (
    EPS_3D,
    ad_left,
    ad_right,
    build_sl2cq_cartesian,
    hermitian_basis,
    lorentz_15_residuals,
    solve_all15_fixed_dkz,
    solve_single_rxy,
    su2_spin_matrices,
    svd_norm,
)
from verdict import HERE, dump_json, finite_tree, require

RESULTS = HERE / "results"


def _nonhermitian_vector_rep() -> tuple[list[np.ndarray], list[np.ndarray], list[np.ndarray]]:
    """Exact 4-dim non-Hermitian (1/2, 1/2) Minkowski vector representation of SL(2,C).

    Basis: |j=0,0>, |j=1,+1>, |j=1,0>, |j=1,-1>.
    L_i are Hermitian (0 (+) S_i^(1)); K_i = i (W_i + W_i^dag) are anti-Hermitian.
    All 15 SL(2,C) commutation relations hold identically to machine precision.
    """
    s1 = su2_spin_matrices(1.0)
    L_m = []
    for mat in s1:
        blk = np.zeros((4, 4), dtype=np.complex128)
        blk[1:4, 1:4] = mat
        L_m.append(blk)

    inv_rt2 = 1.0 / np.sqrt(2.0)
    vecs = [
        np.array([-inv_rt2, 0.0, inv_rt2], dtype=np.complex128)[:, None],
        np.array([1j * inv_rt2, 0.0, 1j * inv_rt2], dtype=np.complex128)[:, None],
        np.array([0.0, 1.0, 0.0], dtype=np.complex128)[:, None],
    ]
    w_herm = []
    K_m = []
    for v in vecs:
        wh = np.zeros((4, 4), dtype=np.complex128)
        wh[1:4, 0:1] = v
        wh[0:1, 1:4] = v.conj().T
        w_herm.append(wh)
        K_m.append(1j * wh)  # anti-Hermitian: [K_x, K_y] = -i L_z identically!
    return L_m, K_m, w_herm


def _subregime_e2_1_scalar_active_lm() -> dict[str, object]:
    """Sub-regime 1: Scalar insertion [L_i^M, T] = 0 with active L_i^M on spin-j_M multiplets."""
    rows = {}
    for g_spec, g_depth, j_m in (("f", 2, 0.5), ("f", 2, 1.0), ("f", 3, 0.5)):
        sh = build_sl2cq_cartesian(g_spec, g_depth, area=None)
        L_g, K_g = sh["L"], sh["K"]
        d_g = int(sh["dim"])
        L_m = su2_spin_matrices(j_m)
        d_m = len(L_m[0])
        eye_g = np.eye(d_g, dtype=np.complex128)
        eye_m = np.eye(d_m, dtype=np.complex128)

        # Active L_i^M, K_i^M = 0 (pure SO(3) spin multiplet) and scalar T = I_M
        L_tot = [np.kron(L_g[i], eye_m) + np.kron(eye_g, L_m[i]) for i in range(3)]
        K_tot = [np.kron(K_g[i], eye_m) for i in range(3)]
        ins = np.kron(eye_g, eye_m)

        comm_lm_t = max(svd_norm(L_m[i] @ eye_m - eye_m @ L_m[i]) for i in range(3))
        sol_gen = solve_single_rxy(L_tot[0], K_tot[1], 1j * ins, hermitian=False)
        sol_herm = solve_single_rxy(L_tot[0], K_tot[1], 1j * ins, hermitian=True)

        # Partial trace over G and over M (SO(3)-invariant trace projection)
        res_m = sol_herm["res_mat"]
        # Reshape (d_g, d_m, d_g, d_m) -> Tr_G gives d_m x d_m matrix
        tr_g_mat = np.einsum("aibj->ij", res_m.reshape(d_g, d_m, d_g, d_m)) / d_g
        tr_full = abs(np.trace(res_m)) / (d_g * d_m)

        entry = {
            "geom_dim": d_g,
            "matter_spin": j_m,
            "matter_dim": d_m,
            "total_dim": d_g * d_m,
            "comm_LM_T_norm": comm_lm_t,
            "single_rxy_gen_ratio": float(sol_gen["op_norm"]),
            "single_rxy_herm_ratio": float(sol_herm["op_norm"]),
            "partial_trace_G_op_norm": svd_norm(tr_g_mat),
            "so3_invariant_full_trace_ratio": float(tr_full),
        }
        if d_g * d_m <= 18:
            a15 = solve_all15_fixed_dkz(L_tot, K_tot, ins, hermitian=True)
            entry["all15_herm_rxy_ratio"] = float(a15["rxy_op"])
            entry["all15_herm_max_ratio"] = float(a15["max_op_all15"])
        rows[f"{g_spec}_N{g_depth}_jM{j_m}"] = entry

    # Also test two-multiplet scalar T = diag(+2 I_{1/2}, -1 I_1) with [L_i^M, T] = 0 on f_N2 (dim 6*5=30?
    # Use f_N2 (d_g=6) x (j=0 (+) j=1/2) (d_m=3 -> total 18) for exact dense Hermitian solve!)
    sh2 = build_sl2cq_cartesian("f", 2, area=None)
    d_g = int(sh2["dim"])
    s_half = su2_spin_matrices(0.5)
    L_m2 = []
    for m in s_half:
        blk = np.zeros((3, 3), dtype=np.complex128)
        blk[1:3, 1:3] = m
        L_m2.append(blk)
    T_two = np.diag([2.0, -1.0, -1.0]).astype(np.complex128)  # Tr_M(T_two) = 0, [L_i^M, T_two] = 0!
    eye_g = np.eye(d_g, dtype=np.complex128)
    eye_3 = np.eye(3, dtype=np.complex128)
    L_tot2 = [np.kron(sh2["L"][i], eye_3) + np.kron(eye_g, L_m2[i]) for i in range(3)]
    K_tot2 = [np.kron(sh2["K"][i], eye_3) for i in range(3)]
    ins2 = np.kron(eye_g, T_two)
    sol_two_herm = solve_single_rxy(L_tot2[0], K_tot2[1], 1j * ins2, hermitian=True)
    res_two = sol_two_herm["res_mat"].reshape(d_g, 3, d_g, 3)
    tr_g_two = np.einsum("aibj->ij", res_two) / d_g
    rows["f_N2_traceless_two_multiplet_scalar"] = {
        "matter_dim": 3,
        "total_dim": d_g * 3,
        "global_trace_T": float(abs(np.trace(T_two))),
        "t_norm": svd_norm(T_two),
        "comm_LM_T_norm": max(svd_norm(L_m2[i] @ T_two - T_two @ L_m2[i]) for i in range(3)),
        "single_rxy_herm_ratio": float(sol_two_herm["op_norm"]) / svd_norm(T_two),
        "j0_subspace_trace_ratio": float(abs(tr_g_two[0, 0]) / svd_norm(T_two)),
        "jhalf_subspace_trace_ratio": float(abs(np.trace(tr_g_two[1:3, 1:3])) / (2.0 * svd_norm(T_two))),
    }
    return rows


def _subregime_e2_2_covariant_spin1_vector() -> dict[str, object]:
    """Sub-regime 2: Covariant spin-1 vector (Tx, Ty, Tz) with [L_i^M, T_j] = i eps_ijk T_k."""
    sh_g = build_sl2cq_cartesian("f", 3, area=None)
    L_g, K_g = sh_g["L"], sh_g["K"]
    d_g = int(sh_g["dim"])
    eye_g = np.eye(d_g, dtype=np.complex128)

    def eval_vector_insertion(
        L_m: list[np.ndarray],
        K_m: list[np.ndarray],
        T_vec: list[np.ndarray],
        *,
        interior_mask_m: np.ndarray | None = None,
    ) -> dict[str, object]:
        d_m = len(L_m[0])
        eye_m = np.eye(d_m, dtype=np.complex128)
        t_scale = max(svd_norm(t) for t in T_vec)
        require(t_scale > 0.0, "zero vector insertion")

        L_tot = [np.kron(L_g[i], eye_m) + np.kron(eye_g, L_m[i]) for i in range(3)]
        K_tot = [np.kron(K_g[i], eye_m) + np.kron(eye_g, K_m[i]) for i in range(3)]

        # Check vector covariance [L_i^M, T_j] - i eps_ijk T_k = 0 on matter space and coupled space
        vec_cov_err = 0.0
        for i in range(3):
            for j in range(3):
                c = L_m[i] @ T_vec[j] - T_vec[j] @ L_m[i]
                if (i, j) in EPS_3D:
                    sgn, k = EPS_3D[(i, j)]
                    c = c - 1j * sgn * T_vec[k]
                vec_cov_err = max(vec_cov_err, svd_norm(c) / t_scale)

        # First-order O(lam) residuals for K_tot -> K_tot + lam * (I_G x T_vec), dL = 0
        rot3_err = max(
            svd_norm(L_tot[i] @ L_tot[j] - L_tot[j] @ L_tot[i] - 1j * L_tot[k])
            for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1))
        )
        rb9_rel = []
        for i in range(3):
            for j in range(3):
                c = L_tot[i] @ np.kron(eye_g, T_vec[j]) - np.kron(eye_g, T_vec[j]) @ L_tot[i]
                if (i, j) in EPS_3D:
                    sgn, k = EPS_3D[(i, j)]
                    c = c - 1j * sgn * np.kron(eye_g, T_vec[k])
                rb9_rel.append(svd_norm(c) / t_scale)

        # First-order O(lam) boost-boost residual [K_i^tot, I_G x T_j] + [I_G x T_i, K_j^tot]
        # equals I_G x ([K_i^M, T_j] - [K_j^M, T_i])!
        bb3_mats = [
            (K_m[i] @ T_vec[j] - T_vec[j] @ K_m[i]) - (K_m[j] @ T_vec[i] - T_vec[i] @ K_m[j])
            for i, j, _ in ((0, 1, 2), (1, 2, 0), (2, 0, 1))
        ]
        bb3_rel = [svd_norm(m) / t_scale for m in bb3_mats]

        # Check also if ANY dL_k in End(H_M) preserving [L_i^M, dL_j] + [dL_i, L_j^M] = i dL_k
        # and [dL_i, K_j^M] = 0 could cancel bb3_mats (Whitehead check via dense lstsq on H_M):
        # Solve [L_i, dL_j] + [dL_i, L_j] - i dL_k = 0, [dL_i, K_j] = 0, [K_i, T_j]-[K_j, T_i]+i dL_k = 0
        # Even simpler: check optimal boost-boost residual allowing ANY (dL_x, dL_y, dL_z) preserving all 3 SU(2)
        # relations + all 9 [dL_i, K_j^M] = 0!
        n2_m = d_m * d_m
        z_m = np.zeros((n2_m, n2_m), dtype=np.complex128)
        id_m = np.eye(n2_m, dtype=np.complex128)
        ra, rb = [], []
        for a_i, b_i, c_i in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
            blks = [z_m.copy() for _ in range(3)]
            blks[a_i] = blks[a_i] + ad_right(L_m[b_i])
            blks[b_i] = blks[b_i] + ad_left(L_m[a_i])
            blks[c_i] = blks[c_i] - 1j * id_m
            ra.append(np.hstack(blks))
            rb.append(np.zeros(n2_m, dtype=np.complex128))
        for i in range(3):
            for j in range(3):
                blks = [z_m.copy() for _ in range(3)]
                blks[i] = ad_right(K_m[j])
                ra.append(np.hstack(blks))
                rb.append(np.zeros(n2_m, dtype=np.complex128))
        for idx_bb, (i, j, k) in enumerate(((0, 1, 2), (1, 2, 0), (2, 0, 1))):
            blks = [z_m.copy() for _ in range(3)]
            blks[k] = 1j * id_m
            ra.append(np.hstack(blks))
            rb.append((-bb3_mats[idx_bb]).ravel())
        a_opt = np.vstack(ra)
        b_opt = np.concatenate(rb)
        sol_opt, *_ = lstsq(a_opt, b_opt, cond=1e-10, lapack_driver="gelsd")
        res_opt = a_opt @ sol_opt - b_opt
        opt_all15_rel = max(
            svd_norm(res_opt[eq_i * n2_m : (eq_i + 1) * n2_m].reshape(d_m, d_m)) / t_scale
            for eq_i in range(15)
        )

        # Undeformed matter Lorentz closure and Hermiticity check
        undef_m = lorentz_15_residuals(L_m, K_m)
        k_herm_err = max(float(np.max(np.abs(m - m.conj().T))) for m in K_m)
        t_herm_err = max(float(np.max(np.abs(m - m.conj().T))) for m in T_vec)

        out = {
            "matter_dim": d_m,
            "t_vec_norm": t_scale,
            "K_m_hermiticity_err": k_herm_err,
            "T_vec_hermiticity_err": t_herm_err,
            "matter_undeformed_boostboost_max": float(undef_m["max_boost_boost"]),
            "matter_vec_covariance_err": vec_cov_err,
            "rot3_err": rot3_err,
            "rotboost9_max_rel": max(rb9_rel),
            "boostboost3_direct_max_rel": max(bb3_rel),
            "all15_optimized_dL_max_rel": float(opt_all15_rel),
        }
        if interior_mask_m is not None:
            idx_int = np.flatnonzero(interior_mask_m)
            out["boostboost3_interior_max_rel"] = max(
                svd_norm(m[np.ix_(idx_int, idx_int)]) / t_scale for m in bb3_mats
            )
            idx_edge = np.flatnonzero(~interior_mask_m)
            out["boostboost3_edge_max_rel"] = max(
                svd_norm(m[np.ix_(idx_edge, idx_edge)]) / t_scale for m in bb3_mats
            )
        return out

    # (a) Finite Hermitian truncated SL(2,C)_q matter: f_N3 (dim 12, j = 1/2, 3/2, 5/2)
    sh_m = build_sl2cq_cartesian("f", 3, area=None)
    L_m_h, K_m_h = sh_m["L"], sh_m["K"]
    j_m_vec = sh_m["j_vec"]
    int_mask = j_m_vec < np.max(j_m_vec)  # j in {1/2, 3/2}

    # (a1) Non-coboundary Hermitian covariant vectors: T_j = L_j^M and J^2-weighted dipole T_j = J_M^2 L_j^M
    res_herm_noncob = eval_vector_insertion(L_m_h, K_m_h, L_m_h, interior_mask_m=int_mask)
    phi_j2 = np.diag((j_m_vec * (j_m_vec + 1.0)).astype(np.complex128))
    T_dipole = [0.5 * (phi_j2 @ L_m_h[j] + L_m_h[j] @ phi_j2) for j in range(3)]
    res_herm_dipole = eval_vector_insertion(L_m_h, K_m_h, T_dipole, interior_mask_m=int_mask)

    # (a2) Coboundary Hermitian covariant vector T_j = i [Phi_M, K_j^M] with Phi_M = J_M^2
    # (pure unitary similarity U(lam) = exp(i lam J_M^2): O(lam) vanishes because [J_M^2, D_top]=0,
    #  while the undeformed finite Hermitian shell retains O(j_max) top-shell boost-boost defect = 5.408!)
    T_cob_h = [1j * (phi_j2 @ K_m_h[j] - K_m_h[j] @ phi_j2) for j in range(3)]
    res_herm_cob = eval_vector_insertion(L_m_h, K_m_h, T_cob_h, interior_mask_m=int_mask)

    # (a3) Also test real-q deformed SL(2,C)_q matter at A = 2^14, N = 3!
    sh_mq = build_sl2cq_cartesian("f", 3, area=16384)
    phi_q = np.diag((sh_mq["j_vec"] * (sh_mq["j_vec"] + 1.0)).astype(np.complex128))
    T_cob_q = [1j * (phi_q @ sh_mq["K"][j] - sh_mq["K"][j] @ phi_q) for j in range(3)]
    res_herm_q = eval_vector_insertion(sh_mq["L"], sh_mq["K"], T_cob_q, interior_mask_m=int_mask)

    # (b) Exact non-Hermitian finite-dim SL(2,C) control: 4-dim (1/2, 1/2) rep
    L_nh, K_nh, _ = _nonhermitian_vector_rep()
    phi_0 = np.diag([1.0, 0.0, 0.0, 0.0]).astype(np.complex128)
    T_cob_nh = [phi_0 @ K_nh[j] - K_nh[j] @ phi_0 for j in range(3)]
    res_nh_cob = eval_vector_insertion(L_nh, K_nh, T_cob_nh)

    # Non-coboundary vector T_j = L_j^M on non-Hermitian (1/2, 1/2) and chiral (1, 0) reps:
    res_nh_noncob_vec = eval_vector_insertion(L_nh, K_nh, L_nh)
    s1 = su2_spin_matrices(1.0)
    res_nh_noncob_chiral = eval_vector_insertion(s1, [1j * m for m in s1], s1)

    return {
        "hermitian_sl2c_f_N3_noncoboundary_T_eq_LM": res_herm_noncob,
        "hermitian_sl2c_f_N3_noncoboundary_T_eq_J2LM": res_herm_dipole,
        "hermitian_sl2c_f_N3_coboundary_T_eq_i_comm_J2_KM": res_herm_cob,
        "hermitian_sl2cq_A16384_f_N3_coboundary": res_herm_q,
        "nonhermitian_sl2c_4dim_coboundary_whitehead_control": res_nh_cob,
        "nonhermitian_sl2c_4dim_noncoboundary_T_eq_LM": res_nh_noncob_vec,
        "nonhermitian_sl2c_chiral10_noncoboundary_T_eq_LM": res_nh_noncob_chiral,
    }


def _subregime_e2_3_entangling_deformations() -> dict[str, object]:
    """Sub-regime 3: Arbitrary non-factorized End(H_G x H_M) deformations (active vs inactive L_i^M)."""
    cases = {}
    for g_spec, g_depth, j_m in (("f", 2, 0.5), ("f", 2, 1.0), ("f", 3, 0.5)):
        sh = build_sl2cq_cartesian(g_spec, g_depth, area=None)
        L_g, K_g = sh["L"], sh["K"]
        j_vec = sh["j_vec"]
        s_val = float(sh["s"])
        d_g = int(sh["dim"])

        L_m = su2_spin_matrices(j_m)
        d_m = len(L_m[0])
        d_tot = d_g * d_m
        eye_g = np.eye(d_g, dtype=np.complex128)
        eye_m = np.eye(d_m, dtype=np.complex128)
        ins = np.kron(eye_g, eye_m)

        # Interior projector P_int = P_{j_G = s} x I_M
        int_g = np.flatnonzero(j_vec == s_val)
        edge_g = np.flatnonzero(j_vec != s_val)
        d_int_g = len(int_g)
        d_edge_g = len(edge_g)
        p_g = np.zeros((d_int_g, d_g), dtype=np.complex128)
        p_g[np.arange(d_int_g), int_g] = 1.0
        q_g = np.zeros((d_edge_g, d_g), dtype=np.complex128)
        q_g[np.arange(d_edge_g), edge_g] = 1.0
        p_tot = np.kron(p_g, eye_m)
        q_tot = np.kron(q_g, eye_m)

        for mode in ("inactive_LM", "active_LM"):
            if mode == "inactive_LM":
                L_use = [np.kron(L_g[i], eye_m) for i in range(3)]
            else:
                L_use = [np.kron(L_g[i], eye_m) + np.kron(eye_g, L_m[i]) for i in range(3)]
            K_use = [np.kron(K_g[i], eye_m) for i in range(3)]

            # Full-shell arbitrary entangling End(H_G x H_M) solve (general and Hermitian)
            full_gen = solve_single_rxy(L_use[0], K_use[1], 1j * ins, hermitian=False)
            full_herm = solve_single_rxy(L_use[0], K_use[1], 1j * ins, hermitian=True)

            # Interior boost-only (dL = 0, J_G^2-preserving) arbitrary entangling dK_y:
            p_eye = np.kron(p_tot, p_tot)
            a_ib = p_eye @ ad_left(L_use[0])
            rhs_int = (1j * np.eye(d_int_g * d_m, dtype=np.complex128)).ravel()
            sol_ib, *_ = lstsq(a_ib, rhs_int, cond=1e-10, lapack_driver="gelsd")
            res_ib = (a_ib @ sol_ib - rhs_int).reshape(d_int_g * d_m, d_int_g * d_m)

            entry = {
                "geom_dim": d_g,
                "matter_dim": d_m,
                "total_dim": d_tot,
                "edge_amp_lower_bound": float(d_g / d_edge_g),
                "full_shell_entangling_gen_ratio": float(full_gen["op_norm"]),
                "full_shell_entangling_herm_ratio": float(full_herm["op_norm"]),
                "interior_boost_only_entangling_ratio": svd_norm(res_ib),
            }

            # For D_tot <= 18, solve ALL 15 relations on interior P_int x I_M with Hermitian entangling (dL, dK)
            # and measure forced complement-edge blowup ||Q R_xy Q||_2!
            if d_tot <= 18:
                int15 = solve_all15_fixed_dkz(L_use, K_use, ins, proj_mat=p_tot, hermitian=True)
                dlx_h = int15["vars_mats"][0]
                dky_h = int15["vars_mats"][4]
                rxy_h = (L_use[0] @ dky_h - dky_h @ L_use[0]) + (dlx_h @ K_use[1] - K_use[1] @ dlx_h) - 1j * ins
                int_rxy = svd_norm(p_tot @ rxy_h @ p_tot.T)
                edge_rxy = svd_norm(q_tot @ rxy_h @ q_tot.T)
                full_rxy = svd_norm(rxy_h)
                j2_op = np.kron(np.diag((j_vec * (j_vec + 1.0)).astype(np.complex128)), eye_m)
                j2_break = svd_norm(j2_op @ dlx_h - dlx_h @ j2_op)
                entry.update({
                    "interior_all15_herm_max_ratio": float(int15["max_op_all15"]),
                    "interior_rxy_op": int_rxy,
                    "complement_edge_rxy_op": edge_rxy,
                    "complement_edge_amp_over_bound": edge_rxy / (d_g / d_edge_g),
                    "full_rxy_op_when_int_cancelled": full_rxy,
                    "j2_breaking_norm": j2_break,
                    "hermiticity_err": float(int15["hermiticity_err"]),
                })
            cases[f"{g_spec}_N{g_depth}_jM{j_m}_{mode}"] = entry

    return cases


def run_pillar_e2() -> dict[str, object]:
    t0 = time.perf_counter()
    e2_1 = _subregime_e2_1_scalar_active_lm()
    e2_2 = _subregime_e2_2_covariant_spin1_vector()
    e2_3 = _subregime_e2_3_entangling_deformations()

    scalar_ratios = [row["single_rxy_herm_ratio"] for row in e2_1.values()]
    ent_full_ratios = [row["full_shell_entangling_herm_ratio"] for row in e2_3.values()]
    ent_amp_over_bound = [
        row["complement_edge_amp_over_bound"]
        for row in e2_3.values()
        if "complement_edge_amp_over_bound" in row
    ]

    # Exact covariant spin-1 vectors ([L_i^M, T_j] = i eps_{ijk} T_k exact to machine precision)
    exact_vec_keys = (
        "hermitian_sl2c_f_N3_noncoboundary_T_eq_LM",
        "hermitian_sl2c_f_N3_noncoboundary_T_eq_J2LM",
        "hermitian_sl2c_f_N3_coboundary_T_eq_i_comm_J2_KM",
        "nonhermitian_sl2c_4dim_coboundary_whitehead_control",
        "nonhermitian_sl2c_4dim_noncoboundary_T_eq_LM",
        "nonhermitian_sl2c_chiral10_noncoboundary_T_eq_LM",
    )
    vec_rb_max = max(e2_2[k]["rotboost9_max_rel"] for k in exact_vec_keys)
    # Non-coboundary finite Hermitian truncated SL(2,C)_q matter boost-boost residual
    # (note: pure gauge coboundary i[J^2, K] vanishes at O(lam) while retaining 5.408 undeformed defect)
    herm_bb_min = min(
        e2_2["hermitian_sl2c_f_N3_noncoboundary_T_eq_LM"]["all15_optimized_dL_max_rel"],
        e2_2["hermitian_sl2c_f_N3_noncoboundary_T_eq_J2LM"]["all15_optimized_dL_max_rel"],
    )
    nh_cob_all15 = max(
        e2_2["nonhermitian_sl2c_4dim_coboundary_whitehead_control"]["rot3_err"],
        e2_2["nonhermitian_sl2c_4dim_coboundary_whitehead_control"]["rotboost9_max_rel"],
        e2_2["nonhermitian_sl2c_4dim_coboundary_whitehead_control"]["boostboost3_direct_max_rel"],
    )
    nh_noncob_bb = min(
        e2_2["nonhermitian_sl2c_4dim_noncoboundary_T_eq_LM"]["boostboost3_direct_max_rel"],
        e2_2["nonhermitian_sl2c_chiral10_noncoboundary_T_eq_LM"]["boostboost3_direct_max_rel"],
    )

    out = {
        "e2_1_scalar_active_LM": e2_1,
        "e2_2_covariant_spin1_vector": e2_2,
        "e2_3_entangling_deformations": e2_3,
        "summary_metrics": {
            "scalar_active_LM_full_shell_ratio": float(min(scalar_ratios)),
            "entangling_full_shell_ratio": float(min(ent_full_ratios)),
            "entangling_interior_edge_amplification_min": float(min(ent_amp_over_bound)),
            "vector_rotboost_max_rel": float(vec_rb_max),
            "vector_hermitian_trunc_boostboost_rel": float(herm_bb_min),
            "vector_nonhermitian_coboundary_all15_rel": float(nh_cob_all15),
            "vector_nonhermitian_noncoboundary_boostboost_rel": float(nh_noncob_bb),
        },
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }
    finite_tree(out, no_null=True)
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Re-run and check invariants against saved JSON")
    args = parser.parse_args()

    res = run_pillar_e2()
    RESULTS.mkdir(exist_ok=True)
    out_path = RESULTS / "e2_matter_covariant.json"
    if args.check:
        saved_obj = json.loads(out_path.read_bytes())
        for k, v in res["summary_metrics"].items():
            require(abs(v - saved_obj["summary_metrics"][k]) < 1e-10, f"E2 drift in {k}")
        print(f"Pillar E2 --check PASSED ({res['elapsed_sec']:.2f}s).")
        return

    out_path.write_bytes(dump_json(res))
    sm = res["summary_metrics"]
    print(
        f"Pillar E2 complete ({res['elapsed_sec']:.2f}s) | "
        f"scalar_LM={sm['scalar_active_LM_full_shell_ratio']:.6f} "
        f"ent_full={sm['entangling_full_shell_ratio']:.6f} "
        f"ent_amp_min={sm['entangling_interior_edge_amplification_min']:.4f} | "
        f"vec_rb9={sm['vector_rotboost_max_rel']:.2e} "
        f"herm_bb3={sm['vector_hermitian_trunc_boostboost_rel']:.6f} "
        f"nh_cob15={sm['vector_nonhermitian_coboundary_all15_rel']:.2e} "
        f"nh_noncob_bb={sm['vector_nonhermitian_noncoboundary_boostboost_rel']:.6f}"
    )


if __name__ == "__main__":
    main()
