"""Pillar E1: Non-factorized Gauss-coupled edge-mode / corner Hilbert space Lorentz test."""
from __future__ import annotations

import argparse
import json
import time

import numpy as np
from scipy.sparse.linalg import LinearOperator, lsqr

from sl2cq_core import (
    EPS_3D,
    build_inv1_slab,
    build_sl2cq_cartesian,
    build_u1_matter_control,
    solve_all15_fixed_dkz,
    solve_single_rxy,
    su2_spin_matrices,
    svd_norm,
)
from verdict import HERE, dump_json, finite_tree, require

RESULTS = HERE / "results"


def _covariant_0_to_1_intertwiners() -> tuple[list[np.ndarray], list[np.ndarray]]:
    """Build exact Hermitian spin-0 (+) spin-1 edge generators L_edge and vector intertwiners W_a.

    Basis of H_edge = V_{j=0} (+) V_{j=1} (dim 4):
      idx 0: |j=0, m=0>   (q_edge = 0, flux = 0)
      idx 1: |j=1, m=+1>
      idx 2: |j=1, m=0>
      idx 3: |j=1, m=-1> (q_edge = 1, flux = 1)
    Cartesian vector intertwiners W_x, W_y, W_z : V_0 -> V_1 satisfy
      S_i^{(1)} W_j = i eps_{ijk} W_k,  ||W_x||_2 = ||W_y||_2 = ||W_z||_2 = 1.
    """
    s1 = su2_spin_matrices(1.0)
    l_edge = []
    for mat in s1:
        blk = np.zeros((4, 4), dtype=np.complex128)
        blk[1:4, 1:4] = mat
        l_edge.append(blk)

    inv_rt2 = 1.0 / np.sqrt(2.0)
    vx = np.array([-inv_rt2, 0.0, inv_rt2], dtype=np.complex128)
    vy = np.array([1j * inv_rt2, 0.0, 1j * inv_rt2], dtype=np.complex128)
    vz = np.array([0.0, 1.0, 0.0], dtype=np.complex128)
    w_vecs = [vx[:, None], vy[:, None], vz[:, None]]
    return l_edge, w_vecs


def _matrix_free_commutator_min(lx: np.ndarray, ky: np.ndarray, rhs: np.ndarray) -> dict[str, float]:
    """Matrix-free normal-equation and LSQR verification of min ||[Lx, dKy] + [dLx, Ky] - rhs||."""
    d = len(lx)
    n2 = d * d
    # Adjoint of (dLx, dKy) -> [Lx, dKy] + [dLx, Ky] evaluated at R is ([R, Ky^H], [Lx^H, R])
    adj_dlx = rhs @ ky.conj().T - ky.conj().T @ rhs
    adj_dky = lx.conj().T @ rhs - rhs @ lx.conj().T
    normal_eq_norm = float(np.sqrt(np.linalg.norm(adj_dlx, "fro") ** 2 + np.linalg.norm(adj_dky, "fro") ** 2))

    # Real-split LSQR verification on full complex space
    def matvec(v: np.ndarray) -> np.ndarray:
        vc = v[: 2 * n2] + 1j * v[2 * n2 :]
        dlx = vc[:n2].reshape(d, d)
        dky = vc[n2:].reshape(d, d)
        out = (lx @ dky - dky @ lx) + (dlx @ ky - ky @ dlx)
        flat = out.ravel()
        return np.concatenate([flat.real, flat.imag])

    def rmatvec(u: np.ndarray) -> np.ndarray:
        r_mat = (u[:n2] + 1j * u[n2:]).reshape(d, d)
        g_dlx = (r_mat @ ky.conj().T - ky.conj().T @ r_mat).ravel()
        g_dky = (lx.conj().T @ r_mat - r_mat @ lx.conj().T).ravel()
        g = np.concatenate([g_dlx, g_dky])
        return np.concatenate([g.real, g.imag])

    lin_op = LinearOperator((2 * n2, 4 * n2), matvec=matvec, rmatvec=rmatvec, dtype=np.float64)
    b_real = np.concatenate([rhs.ravel().real, rhs.ravel().imag])
    sol_r, *_ = lsqr(lin_op, b_real, atol=1e-13, btol=1e-13, iter_lim=200)
    res_r = matvec(sol_r) - b_real
    res_mat = (res_r[:n2] + 1j * res_r[n2:]).reshape(d, d)
    return {
        "op_norm": svd_norm(res_mat),
        "frob_norm": float(np.linalg.norm(res_mat, "fro")),
        "normal_eq_rhs_norm": normal_eq_norm,
    }


def _run_coupled_z2_shell_tests(
    species: str,
    depth: int,
    t_even_0_norm: float,
    t_even_1_norm: float,
    t_odd_norm: float,
    *,
    run_full_15: bool = True,
    run_dense_coupled: bool = False,
) -> dict[str, object]:
    """Run exact coupled H_phys = ker(Q_G + Q_edge + Q_M) tests on one truncated SL(2,C)_q shell."""
    sh = build_sl2cq_cartesian(species, depth, area=None)
    L_g = sh["L"]
    K_g = sh["K"]
    d_g = int(sh["dim"])

    eye2 = np.eye(2, dtype=np.complex128)
    L_2 = [np.kron(eye2, m) for m in L_g]
    K_2 = [np.kron(eye2, m) for m in K_g]
    mask_q_preserving = np.zeros((2 * d_g, 2 * d_g), dtype=bool)
    mask_q_preserving[:d_g, :d_g] = True
    mask_q_preserving[d_g:, d_g:] = True

    t_even_max = max(t_even_0_norm, t_even_1_norm)
    ins_teven = np.kron(np.diag([t_even_0_norm, t_even_1_norm]).astype(np.complex128), np.eye(d_g))
    rhs_teven = 1j * ins_teven

    # 1. Charge-diagonal T_even on H_phys
    coupled_teven: dict[str, object] = {
        "sector_partial_trace_lower_bound": t_even_max,
    }
    if d_g <= 21:
        single_sec_gen = solve_single_rxy(L_g[0], K_g[1], 1j * np.eye(d_g, dtype=np.complex128), hermitian=False)
        single_sec_herm = solve_single_rxy(L_g[0], K_g[1], 1j * np.eye(d_g, dtype=np.complex128), hermitian=True)
        coupled_teven["decoupled_unit_single_rxy_gen_ratio"] = float(single_sec_gen["op_norm"])
        coupled_teven["decoupled_unit_single_rxy_herm_ratio"] = float(single_sec_herm["op_norm"])
    elif d_g <= 32:
        single_sec_gen = solve_single_rxy(L_g[0], K_g[1], 1j * np.eye(d_g, dtype=np.complex128), hermitian=False)
        mf = _matrix_free_commutator_min(L_g[0], K_g[1], 1j * np.eye(d_g, dtype=np.complex128))
        coupled_teven["decoupled_unit_single_rxy_gen_ratio"] = float(single_sec_gen["op_norm"])
        coupled_teven["decoupled_unit_single_rxy_herm_ratio"] = float(mf["op_norm"])
        coupled_teven["normal_eq_rhs_norm"] = float(mf["normal_eq_rhs_norm"])
    else:
        mf = _matrix_free_commutator_min(L_g[0], K_g[1], 1j * np.eye(d_g, dtype=np.complex128))
        coupled_teven["decoupled_unit_single_rxy_gen_ratio"] = float(mf["op_norm"])
        coupled_teven["decoupled_unit_single_rxy_herm_ratio"] = float(mf["op_norm"])
        coupled_teven["normal_eq_rhs_norm"] = float(mf["normal_eq_rhs_norm"])

    if run_dense_coupled:
        c_qpres_gen = solve_single_rxy(
            L_2[0], K_2[1], rhs_teven, hermitian=False, allowed_mask=mask_q_preserving
        )
        c_qpres_herm = solve_single_rxy(
            L_2[0], K_2[1], rhs_teven, hermitian=True, allowed_mask=mask_q_preserving
        )
        c_qmix_gen = solve_single_rxy(L_2[0], K_2[1], rhs_teven, hermitian=False, allowed_mask=None)
        c_qmix_herm = solve_single_rxy(L_2[0], K_2[1], rhs_teven, hermitian=True, allowed_mask=None)
        res_mix = c_qmix_herm["res_mat"]
        coupled_teven.update({
            "coupled_qpres_single_gen_ratio": float(c_qpres_gen["op_norm"]) / t_even_max,
            "coupled_qpres_single_herm_ratio": float(c_qpres_herm["op_norm"]) / t_even_max,
            "coupled_qmix_single_gen_ratio": float(c_qmix_gen["op_norm"]) / t_even_max,
            "coupled_qmix_single_herm_ratio": float(c_qmix_herm["op_norm"]) / t_even_max,
            "coupled_qmix_sector0_partial_trace": float(abs(np.trace(res_mix[:d_g, :d_g])) / d_g),
            "coupled_qmix_sector1_partial_trace": float(abs(np.trace(res_mix[d_g:, d_g:])) / d_g),
        })
    else:
        # Matrix-free exact normal-eq + LSQR check on coupled 2*d_g allowing full Q_edge-violating deformations
        mf_c = _matrix_free_commutator_min(L_2[0], K_2[1], rhs_teven)
        coupled_teven.update({
            "coupled_qmix_single_herm_ratio": float(mf_c["op_norm"]) / t_even_max,
            "coupled_qmix_normal_eq_norm": float(mf_c["normal_eq_rhs_norm"]),
        })

    if run_full_15 and d_g <= 21:
        a15_gen = solve_all15_fixed_dkz(L_g, K_g, np.eye(d_g, dtype=np.complex128), hermitian=False)
        a15_herm = solve_all15_fixed_dkz(L_g, K_g, np.eye(d_g, dtype=np.complex128), hermitian=True)
        coupled_teven["all15_gen_max_ratio"] = float(a15_gen["max_op_all15"])
        coupled_teven["all15_gen_rxy_ratio"] = float(a15_gen["rxy_op"])
        coupled_teven["all15_herm_max_ratio"] = float(a15_herm["max_op_all15"])
        coupled_teven["all15_herm_rxy_ratio"] = float(a15_herm["rxy_op"])
        coupled_teven["all15_herm_err"] = float(a15_herm["hermiticity_err"])

    # 2. Flux-changing T_odd with identical sector generators (L_edge = 0, K_edge = 0)
    sigma_x = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    ins_todd = np.kron(t_odd_norm * sigma_x, np.eye(d_g, dtype=np.complex128))
    rhs_todd = 1j * ins_todd
    todd_same_sector: dict[str, object] = {
        "global_trace_todd_phys": float(abs(np.trace(ins_todd))),
        "offdiag_block_partial_trace_bound": t_odd_norm,
    }
    if run_dense_coupled:
        todd_gen = solve_single_rxy(L_2[0], K_2[1], rhs_todd, hermitian=False)
        todd_herm = solve_single_rxy(L_2[0], K_2[1], rhs_todd, hermitian=True)
        res_to = todd_herm["res_mat"]
        todd_same_sector.update({
            "same_sector_gen_ratio": float(todd_gen["op_norm"]) / t_odd_norm,
            "same_sector_herm_ratio": float(todd_herm["op_norm"]) / t_odd_norm,
            "same_sector_offdiag_block_trace": float(abs(np.trace(res_to[d_g:, :d_g])) / d_g),
        })
    else:
        mf_odd = _matrix_free_commutator_min(L_2[0], K_2[1], rhs_todd)
        todd_same_sector.update({
            "same_sector_gen_ratio": float(mf_odd["op_norm"]) / t_odd_norm,
            "same_sector_herm_ratio": float(mf_odd["op_norm"]) / t_odd_norm,
            "same_sector_normal_eq_norm": float(mf_odd["normal_eq_rhs_norm"]),
        })

    # 3. Flux-changing T_odd with covariant spin-0 (+) spin-1 corner edge mode
    l_edge, w_vecs = _covariant_0_to_1_intertwiners()
    eye4 = np.eye(4, dtype=np.complex128)
    eye_g = np.eye(d_g, dtype=np.complex128)
    L_cov = [np.kron(L_g[i], eye4) + np.kron(eye_g, l_edge[i]) for i in range(3)]

    w_herm = []
    for w_a in w_vecs:
        blk = np.zeros((4, 4), dtype=np.complex128)
        blk[1:4, 0:1] = w_a
        blk[0:1, 1:4] = w_a.conj().T
        w_herm.append(blk)

    lam = 1e-3
    dK_odd = [lam * t_odd_norm * np.kron(eye_g, w_herm[a]) for a in range(3)]
    herm_dk = max(float(np.max(np.abs(m - m.conj().T))) for m in dK_odd)

    rot_res = [
        svd_norm(L_cov[i] @ L_cov[j] - L_cov[j] @ L_cov[i] - 1j * L_cov[k])
        for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1))
    ]
    rotboost_1st = []
    for i in range(3):
        for j in range(3):
            c_mat = L_cov[i] @ dK_odd[j] - dK_odd[j] @ L_cov[i]
            if (i, j) in EPS_3D:
                sgn, k = EPS_3D[(i, j)]
                c_mat = c_mat - 1j * sgn * dK_odd[k]
            rotboost_1st.append(svd_norm(c_mat) / (lam * t_odd_norm))

    c1_gn = float(np.sqrt(2.0 / 3.0))
    K_edge_gn = [c1_gn * w_herm[a] for a in range(3)]
    edge_bb_static = max(svd_norm(-1j * l_edge[k]) for k in range(3))
    edge_bb_gn_undef = max(
        svd_norm(K_edge_gn[i] @ K_edge_gn[j] - K_edge_gn[j] @ K_edge_gn[i] + 1j * l_edge[k])
        for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1))
    )
    # First-order boost-boost commutator on the edge factor (since [K_g x I, I x W] = 0):
    bb_1st_gn = max(
        svd_norm(
            (K_edge_gn[i] @ w_herm[j] - w_herm[j] @ K_edge_gn[i])
            + (w_herm[i] @ K_edge_gn[j] - K_edge_gn[j] @ w_herm[i])
        )
        for i, j, _ in ((0, 1, 2), (1, 2, 0), (2, 0, 1))
    )

    p_edge1 = np.diag([0.0, 1.0, 1.0, 1.0])
    comm_l_pedge = max(svd_norm(l_edge[i] @ p_edge1 - p_edge1 @ l_edge[i]) for i in range(3))

    # 4. Control: breaking Q_corner in undeformed L_x^{(0)} by eps_mix * (sigma_x x I_G)
    eps_mix = 0.25
    q_edge_2 = np.kron(np.diag([1.0, -1.0]), eye_g)
    lx_broken = L_2[0] + eps_mix * np.kron(sigma_x, eye_g)
    gauss_break_norm = svd_norm(lx_broken @ q_edge_2 - q_edge_2 @ lx_broken)
    so3_break_norm = svd_norm(L_2[1] @ L_2[2] - L_2[2] @ L_2[1] - 1j * lx_broken)

    return {
        "species": species,
        "depth": depth,
        "geom_dim": d_g,
        "t_even": coupled_teven,
        "t_odd_same_sector": todd_same_sector,
        "t_odd_covariant_edge": {
            "hermiticity_err": herm_dk,
            "rot3_max_err": max(rot_res),
            "rotboost9_max_rel": max(rotboost_1st),
            "static_edge_undef_boostboost_defect": edge_bb_static,
            "gn_s0_n2_edge_undef_boostboost_defect": edge_bb_gn_undef,
            "gn_s0_n2_first_order_boostboost_rel": bb_1st_gn,
            "comm_Ledge_Pedge1": comm_l_pedge,
            "teven_cov_sec0_trace_floor": t_even_0_norm,
            "teven_cov_sec1_trace_floor": t_even_1_norm,
        },
        "q_corner_breaking_control": {
            "eps_mix": eps_mix,
            "gauss_commutator_violation": gauss_break_norm,
            "so3_closure_violation": so3_break_norm,
        },
    }


def _run_u1_control() -> dict[str, object]:
    """Verify generalized sector-by-sector no-go and covariant T_odd escape on U(1) q_M in {-1,0,+1}."""
    u1 = build_u1_matter_control()
    sec_vals = [u1["sector_norms"]["-1"], u1["sector_norms"]["0"], u1["sector_norms"]["+1"]]
    t_even_max = max(sec_vals)

    # Coupled 3-sector physical space on f_N2 (dim 3*6 = 18) with full dense Q-mixing lstsq
    eye3 = np.eye(3, dtype=np.complex128)
    sh2 = build_sl2cq_cartesian("f", 2, area=None)
    d2 = int(sh2["dim"])
    L_3_n2 = [np.kron(eye3, m) for m in sh2["L"]]
    K_3_n2 = [np.kron(eye3, m) for m in sh2["K"]]
    ins_n2 = np.kron(np.diag(sec_vals).astype(np.complex128), np.eye(d2, dtype=np.complex128))
    sol_mix_gen = solve_single_rxy(L_3_n2[0], K_3_n2[1], 1j * ins_n2, hermitian=False)
    sol_mix_herm = solve_single_rxy(L_3_n2[0], K_3_n2[1], 1j * ins_n2, hermitian=True)

    # Coupled 3-sector f_N3 (dim 3*12 = 36) via matrix-free LSQR + exact sector solve
    sh3 = build_sl2cq_cartesian("f", 3, area=None)
    d3 = int(sh3["dim"])
    L_3_n3 = [np.kron(eye3, m) for m in sh3["L"]]
    K_3_n3 = [np.kron(eye3, m) for m in sh3["K"]]
    ins_n3 = np.kron(np.diag(sec_vals).astype(np.complex128), np.eye(d3, dtype=np.complex128))
    mf_n3 = _matrix_free_commutator_min(L_3_n3[0], K_3_n3[1], 1j * ins_n3)

    # Covariant U(1) corner edge mode for T_odd (Delta q = +-1):
    # q_edge = -1 -> j=1 (idx 0:3), q_edge = 0 -> j=0 (idx 3), q_edge = +1 -> j=1 (idx 4:7)
    s1 = su2_spin_matrices(1.0)
    _, w_vecs = _covariant_0_to_1_intertwiners()
    l_edge_u1 = []
    for mat in s1:
        blk = np.zeros((7, 7), dtype=np.complex128)
        blk[0:3, 0:3] = mat
        blk[4:7, 4:7] = mat
        l_edge_u1.append(blk)

    eye7 = np.eye(7, dtype=np.complex128)
    eye_g = np.eye(d3, dtype=np.complex128)
    L_cov_u1 = [np.kron(sh3["L"][i], eye7) + np.kron(eye_g, l_edge_u1[i]) for i in range(3)]

    n_0m1 = svd_norm(u1["T_odd_hop_0_m1"])
    n_p10 = svd_norm(u1["T_odd_hop_p1_0"])
    t_odd_u1_scale = max(n_0m1, n_p10)
    dK_u1_odd = []
    for w_a in w_vecs:
        blk = np.zeros((7, 7), dtype=np.complex128)
        blk[4:7, 3:4] = n_0m1 * w_a
        blk[3:4, 4:7] = n_0m1 * w_a.conj().T
        blk[0:3, 3:4] = n_p10 * w_a
        blk[3:4, 0:3] = n_p10 * w_a.conj().T
        dK_u1_odd.append(np.kron(eye_g, blk))

    rotboost_u1 = []
    for i in range(3):
        for j in range(3):
            c_mat = L_cov_u1[i] @ dK_u1_odd[j] - dK_u1_odd[j] @ L_cov_u1[i]
            if (i, j) in EPS_3D:
                sgn, k = EPS_3D[(i, j)]
                c_mat = c_mat - 1j * sgn * dK_u1_odd[k]
            rotboost_u1.append(svd_norm(c_mat) / t_odd_u1_scale)

    return {
        "sector_norms": u1["sector_norms"],
        "t_even_max_sector_norm": t_even_max,
        "t_odd_norm": u1["t_odd_norm"],
        "comm_q_teven_max": u1["comm_q_teven_max"],
        "f_N2_coupled_qmix_gen_floor_ratio": float(sol_mix_gen["op_norm"]) / t_even_max,
        "f_N2_coupled_qmix_herm_floor_ratio": float(sol_mix_herm["op_norm"]) / t_even_max,
        "f_N3_coupled_qmix_lsqr_floor_ratio": float(mf_n3["op_norm"]) / t_even_max,
        "t_odd_covariant_rotboost9_max_rel": max(rotboost_u1),
    }


def run_pillar_e1() -> dict[str, object]:
    t0 = time.perf_counter()
    inv1 = build_inv1_slab()
    require(inv1["dimension"] == 480, "INV-1 dim must be 480")
    require(inv1["gauss_violations"] == 0, "INV-1 gauss_violations must be 0")
    require(inv1["flux0_dim"] + inv1["flux1_dim"] == 480, "flux dims must sum to 480")

    shells_out: dict[str, object] = {}
    for species, depth, full15, dense_coupled in (
        ("f", 3, True, True),
        ("f", 4, True, False),
        ("g", 3, True, False),
        ("g", 4, False, False),
        ("f", 6, False, False),
        ("f", 8, False, False),
        ("g", 6, False, False),
        ("g", 8, False, False),
    ):
        key = f"{species}_N{depth}"
        shells_out[key] = _run_coupled_z2_shell_tests(
            species,
            depth,
            inv1["t_even_flux0_norm"],
            inv1["t_even_flux1_norm"],
            inv1["t_odd_norm"],
            run_full_15=full15,
            run_dense_coupled=dense_coupled,
        )

    u1_ctrl = _run_u1_control()

    teven_ratios = [row["t_even"]["decoupled_unit_single_rxy_herm_ratio"] for row in shells_out.values()]
    qmix_ratios = [row["t_even"]["coupled_qmix_single_herm_ratio"] for row in shells_out.values()]
    todd_same_ratios = [row["t_odd_same_sector"]["same_sector_herm_ratio"] for row in shells_out.values()]
    todd_cov_rb = [row["t_odd_covariant_edge"]["rotboost9_max_rel"] for row in shells_out.values()]
    todd_cov_bb = [row["t_odd_covariant_edge"]["gn_s0_n2_first_order_boostboost_rel"] for row in shells_out.values()]

    out = {
        "inv1_baseline": {
            "dimension": inv1["dimension"],
            "gauss_violations": inv1["gauss_violations"],
            "flux0_dim": inv1["flux0_dim"],
            "flux1_dim": inv1["flux1_dim"],
            "vert_parity_plus_dim": inv1["vert_parity_plus_dim"],
            "vert_parity_minus_dim": inv1["vert_parity_minus_dim"],
            "combinatorics_note": (
                "Exact transverse Z_2 flux on 120 two-fermion pairs (8 left, 8 right orbitals) "
                "splits 64*4=256 states (flux=0, G=+1) and (28+28)*4=224 states (flux=1, G=-1); "
                "240+240 is the vertical link parity (g&1)^((g>>1)&1)."
            ),
            "hermiticity_max": inv1["hermiticity_max"],
            "neutral_gap": inv1["neutral_gap"],
            "stress_norm": inv1["stress_norm"],
            "t_even_norm": inv1["t_even_norm"],
            "t_even_flux0_norm": inv1["t_even_flux0_norm"],
            "t_even_flux1_norm": inv1["t_even_flux1_norm"],
            "t_even_max_sector_norm": inv1["t_even_max_sector_norm"],
            "t_odd_norm": inv1["t_odd_norm"],
            "split_reconstruction_err": inv1["split_reconstruction_err"],
            "comm_g_teven_max": inv1["comm_g_teven_max"],
            "anticomm_g_todd_max": inv1["anticomm_g_todd_max"],
        },
        "shells": shells_out,
        "u1_control": u1_ctrl,
        "summary_metrics": {
            "t_even_norm_floor_min_ratio": float(min(teven_ratios)),
            "t_even_qcorner_violating_deform_ratio": float(min(qmix_ratios)),
            "t_odd_same_sector_norm_ratio": float(min(todd_same_ratios)),
            "t_odd_covariant_edge_rotboost_rel": float(max(todd_cov_rb)),
            "t_odd_covariant_edge_boostboost_rel": float(min(todd_cov_bb)),
            "u1_control_t_even_floor_ratio": float(u1_ctrl["f_N2_coupled_qmix_herm_floor_ratio"]),
            "u1_control_t_odd_covariant_rotboost_rel": float(u1_ctrl["t_odd_covariant_rotboost9_max_rel"]),
        },
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }
    finite_tree(out, no_null=True)
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Re-run and check invariants against saved JSON")
    args = parser.parse_args()

    res = run_pillar_e1()
    RESULTS.mkdir(exist_ok=True)
    out_path = RESULTS / "e1_edge_modes.json"
    if args.check:
        saved_obj = json.loads(out_path.read_bytes())
        for sec in ("inv1_baseline", "summary_metrics", "u1_control"):
            for k, v in res[sec].items():
                if isinstance(v, float):
                    require(abs(v - saved_obj[sec][k]) < 1e-10, f"E1 drift in {sec}.{k}")
                elif isinstance(v, (int, str)):
                    require(v == saved_obj[sec][k], f"E1 mismatch in {sec}.{k}")
        print(f"Pillar E1 --check PASSED ({res['elapsed_sec']:.2f}s).")
        return

    out_path.write_bytes(dump_json(res))
    inv = res["inv1_baseline"]
    sm = res["summary_metrics"]
    print(
        f"Pillar E1 complete ({res['elapsed_sec']:.2f}s) | INV-1 dim={inv['dimension']} "
        f"(flux0={inv['flux0_dim']}, flux1={inv['flux1_dim']}) ||T||={inv['stress_norm']:.12f} "
        f"||T_even||={inv['t_even_norm']:.6f} ||T_odd||={inv['t_odd_norm']:.6f} | "
        f"T_even_floor={sm['t_even_norm_floor_min_ratio']:.6f} "
        f"Qmix_floor={sm['t_even_qcorner_violating_deform_ratio']:.6f} "
        f"T_odd_same={sm['t_odd_same_sector_norm_ratio']:.6f} "
        f"T_odd_cov_rb={sm['t_odd_covariant_edge_rotboost_rel']:.2e} "
        f"T_odd_cov_bb={sm['t_odd_covariant_edge_boostboost_rel']:.6f}"
    )


if __name__ == "__main__":
    main()
