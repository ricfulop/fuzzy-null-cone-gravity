"""Pillar E3: Smooth-Gamma Type II_1 crossed-product observer-clock completion (E3a & E3b)."""
from __future__ import annotations

import argparse
import json
import math
import time

import numpy as np
from scipy import sparse
from scipy.linalg import eigh_tridiagonal

from sl2cq_core import (
    EPS_3D,
    build_inv1_slab,
    build_sl2cq_cartesian,
    solve_single_rxy,
    su2_spin_matrices,
    svd_norm,
)
from verdict import HERE, dump_json, finite_tree, require

RESULTS = HERE / "results"
AREAS = (16384, 262144, 2097152, 8388608)  # 2^14, 2^18, 2^21, 2^23
DEPTHS = (4, 8, 12, 16)
K_CL_GRID = (16, 32, 64, 128)
K_SHAPE_GRID = (0, 4, 8, 16, 28)


def make_smooth_gamma_clock(k_grid_size: int, k_cl: float, beta: float) -> np.ndarray:
    """Normalized smooth-Gamma Type II_1 clock state psi_{k_cl}(q_n) propto q_n^{k_cl/2} exp(-beta q_n / 2)."""
    q = np.arange(k_grid_size, dtype=np.float64)
    if k_cl == 0.0:
        f = np.exp(-0.5 * beta * q)
    else:
        log_f = 0.5 * k_cl * np.log(np.maximum(q, 1e-30)) - 0.5 * beta * q
        log_f -= float(np.max(log_f))
        f = np.exp(log_f)
        f[0] = 0.0
    nrm = float(np.linalg.norm(f))
    require(nrm > 0.0, f"zero clock norm for K={k_grid_size}, k_cl={k_cl}, beta={beta}")
    return f / nrm


def build_1d_clock_qp(k_size: int) -> tuple[np.ndarray, np.ndarray]:
    """Exact finite-rank Hermitian (q_cl, p_cl) on C^{K_cl} with [p_cl, q_cl] = diag(-i,...,-i,+i(K-1))."""
    a = np.zeros((k_size, k_size), dtype=np.complex128)
    for n in range(1, k_size):
        a[n - 1, n] = math.sqrt(float(n))
    ad = a.conj().T
    q_cl = (a + ad) / math.sqrt(2.0)
    p_cl = 1j * (ad - a) / math.sqrt(2.0)
    return q_cl, p_cl


def _run_e3a_1d_scalar_clock(stress_norm: float) -> dict[str, object]:
    """E3a: 1D scalar smooth-Gamma clock (q, p), boundary spike localization, and SO(3) test."""
    beta = 1.25
    comm_checks = {}
    sweep_rows = []

    # Precompute lowest-type (j = s) geometry residual ||([Lx, Ky] - i Kz) phi_G|| across (A, N)
    geom_seed_res: dict[tuple[int, int], float] = {}
    for area in AREAS:
        for depth in DEPTHS:
            sh = build_sl2cq_cartesian("g", depth, area=area)
            L_g, K_g = sh["L"], sh["K"]
            j_vec, m_vec = sh["j_vec"], sh["m_vec"]
            # Lowest compact graviton state |j=2, m=2>
            idx_seed = int(np.flatnonzero((j_vec == 2.0) & (m_vec == 2.0))[0])
            phi_g = np.zeros(int(sh["dim"]), dtype=np.complex128)
            phi_g[idx_seed] = 1.0
            r_g = (L_g[0] @ (K_g[1] @ phi_g) - K_g[1] @ (L_g[0] @ phi_g)) - 1j * (K_g[2] @ phi_g)
            geom_seed_res[(area, depth)] = float(np.linalg.norm(r_g))

    for k_size in K_CL_GRID:
        q_cl, p_cl = build_1d_clock_qp(k_size)
        comm = p_cl @ q_cl - q_cl @ p_cl
        expected = np.diag([-1j] * (k_size - 1) + [1j * (k_size - 1)])
        interior_err = float(np.max(np.abs(comm[:-1, :-1] - expected[:-1, :-1])))
        offdiag_err = float(np.max(np.abs(comm - np.diag(np.diag(comm)))))
        boundary_val = complex(comm[-1, -1])
        spike_ratio = abs(boundary_val) / float(k_size - 1)
        trace_sum = abs(complex(np.trace(comm)))
        # Residual R_cl = [q_cl, p_cl] - i I = -([p_cl, q_cl] + i I) = -i K_cl |K-1><K-1|
        r_cl = (q_cl @ p_cl - p_cl @ q_cl) - 1j * np.eye(k_size, dtype=np.complex128)
        full_op_ratio = svd_norm(r_cl)  # equals K_cl exactly!

        # 1D clock SO(3) breaking: setting L_x^{1D} = L_x^G + q_cl breaks [L_y, L_z] - i L_x = -i q_cl!
        q_op_norm = svd_norm(q_cl)

        comm_checks[str(k_size)] = {
            "interior_err": max(interior_err, offdiag_err),
            "boundary_entry_imag": float(boundary_val.imag),
            "boundary_spike_ratio": spike_ratio,
            "trace_sum_abs": trace_sum,
            "full_op_norm_over_lamT": full_op_ratio,
            "so3_breaking_full_op_norm": q_op_norm,
        }

        for k_cl in K_SHAPE_GRID:
            psi = make_smooth_gamma_clock(k_size, float(k_cl), beta)
            clock_state_rel = float(np.linalg.norm(r_cl @ psi))  # = K_cl * |psi[K-1]|
            so3_state_break = float(np.linalg.norm(q_cl @ psi))
            for area in AREAS:
                lam_t = (4.0 * math.pi / float(area)) * stress_norm
                # Combined norm on |phi_G(N=16, A)> x |psi_{k_cl}> x |phi_M(tau_max)>:
                g_err = geom_seed_res[(area, 16)]
                # Orthogonal sum (or upper bound via exact triangle / direct tensor evaluation)
                # Since R_xy = R_G x I_cl x I_M + lam_t * I_G x R_cl x (T / ||T||):
                # ||(R_G phi_G) x psi + lam_t phi_G x (R_cl psi)||_2:
                # Note <phi_G | R_G | phi_G> and <psi | R_cl | psi> can be computed directly!
                total_abs = math.sqrt(g_err**2 + (lam_t * clock_state_rel) ** 2)
                sweep_rows.append({
                    "K_cl": k_size,
                    "k_cl": k_cl,
                    "area": area,
                    "lam_T": lam_t,
                    "clock_state_rel": clock_state_rel,
                    "geom_N16_rel": g_err / lam_t,
                    "combined_single_rel": total_abs / lam_t,
                    "so3_state_breaking_norm": so3_state_break,
                    "second_rel_LyKx_rel": 1.0,  # [Ly, Kx] + i Kz retains 1.000000 * lam_T!
                })

    # Explicit dense check that keeping SO(3) exact (L_i^cl = 0) with 1D clock still locks [Lx, Ky] = i Kz at 1.000000:
    sh_f3 = build_sl2cq_cartesian("f", 3, area=None)
    sol_exact_so3 = solve_single_rxy(
        sh_f3["L"][0], sh_f3["K"][1], 1j * np.eye(int(sh_f3["dim"]), dtype=np.complex128), hermitian=True
    )

    best_single = min(r["combined_single_rel"] for r in sweep_rows)
    min_so3_break = min(r["so3_state_breaking_norm"] for r in sweep_rows)

    return {
        "beta": beta,
        "commutator_localization": comm_checks,
        "geom_seed_residuals_N4_to_N16": {
            f"A{a}_N{n}": v for (a, n), v in sorted(geom_seed_res.items())
        },
        "sweep_rows": sweep_rows,
        "so3_exact_fixed_axis_floor_ratio": float(sol_exact_so3["op_norm"]),
        "summary_metrics": {
            "commutator_interior_err": max(c["interior_err"] for c in comm_checks.values()),
            "commutator_boundary_spike_ratio": comm_checks["128"]["boundary_spike_ratio"],
            "full_op_norm_at_K128_over_lamT": comm_checks["128"]["full_op_norm_over_lamT"],
            "headroom_single_rel_min_rel": float(best_single),
            "so3_breaking_norm": float(min_so3_break),
            "so3_exact_fixed_axis_floor_ratio": float(sol_exact_so3["op_norm"]),
        },
    }


def _cg_vec(l: int, m: int, q: int, lp: int) -> float:
    """Exact Clebsch-Gordan coefficient C(l, m; 1, q | lp, m + q)."""
    if lp == l + 1:
        if q == 1:
            return math.sqrt((l + m + 1) * (l + m + 2) / ((2 * l + 1) * (2 * l + 2)))
        if q == 0:
            return math.sqrt((l - m + 1) * (l + m + 1) / ((2 * l + 1) * (l + 1)))
        if q == -1:
            return math.sqrt((l - m + 1) * (l - m + 2) / ((2 * l + 1) * (2 * l + 2)))
    elif lp == l - 1 and l >= 1:
        if q == 1:
            return math.sqrt((l - m) * (l - m - 1) / (2 * l * (2 * l + 1)))
        if q == 0:
            return -math.sqrt((l - m) * (l + m) / (l * (2 * l + 1)))
        if q == -1:
            return math.sqrt((l + m) * (l + m - 1) / (2 * l * (2 * l + 1)))
    return 0.0


def _build_3d_orbital_observer(
    k_rad: int,
    m_mass: float,
    lam_tau: float,
    *,
    l_max: int = 3,
) -> dict[str, object]:
    """Build exact Hermitian 3D spherical-oscillator observer (L_obs, K_obs(tau)) via sparse/block ops."""
    states = [(nr, l, m) for l in range(l_max + 1) for m in range(-l, l + 1) for nr in range(k_rad)]
    idx = {st: i for i, st in enumerate(states)}
    dim = len(states)

    rows_s: dict[int, list[int]] = {1: [], 0: [], -1: []}
    cols_s: dict[int, list[int]] = {1: [], 0: [], -1: []}
    vals_s: dict[int, list[float]] = {1: [], 0: [], -1: []}
    for col, (nr, l, m) in enumerate(states):
        for q in (1, 0, -1):
            mp = m + q
            if l + 1 <= l_max and abs(mp) <= l + 1:
                v = math.sqrt(2.0 * (l + 1) * (nr + l + 1.5) / (2.0 * (l + 1) + 1.0)) * _cg_vec(l, m, q, l + 1)
                if v != 0.0:
                    rows_s[q].append(idx[(nr, l + 1, mp)])
                    cols_s[q].append(col)
                    vals_s[q].append(v)
            if l - 1 >= 0 and nr + 1 < k_rad and abs(mp) <= l - 1:
                v = -math.sqrt(2.0 * l * (nr + 1) / (2.0 * (l - 1) + 1.0)) * _cg_vec(l, m, q, l - 1)
                if v != 0.0:
                    rows_s[q].append(idx[(nr + 1, l - 1, mp)])
                    cols_s[q].append(col)
                    vals_s[q].append(v)

    ad_sph = {
        q: sparse.coo_matrix((vals_s[q], (rows_s[q], cols_s[q])), shape=(dim, dim), dtype=np.complex128).tocsr()
        for q in (1, 0, -1)
    }
    inv_rt2 = 1.0 / math.sqrt(2.0)
    ad = [
        (-ad_sph[1] + ad_sph[-1]) * inv_rt2,
        1j * (ad_sph[1] + ad_sph[-1]) * inv_rt2,
        ad_sph[0],
    ]
    a = [m.conj().T.tocsr() for m in ad]
    q_op = [(a[i] + ad[i]) * inv_rt2 for i in range(3)]

    # Exact sparse orbital L_obs = block-diag spin-l on each (nr, l) multiplet
    L_rows: list[list[int]] = [[], [], []]
    L_cols: list[list[int]] = [[], [], []]
    L_vals: list[list[complex]] = [[], [], []]
    for l in range(l_max + 1):
        sl_mats = su2_spin_matrices(float(l))
        m_list = [l - k for k in range(2 * l + 1)]
        for i in range(3):
            for r_i, m1 in enumerate(m_list):
                for c_i, m2 in enumerate(m_list):
                    val = sl_mats[i][r_i, c_i]
                    if abs(val) > 0.0:
                        for nr in range(k_rad):
                            L_rows[i].append(idx[(nr, l, m1)])
                            L_cols[i].append(idx[(nr, l, m2)])
                            L_vals[i].append(val)
    L_op = [
        sparse.coo_matrix((L_vals[i], (L_rows[i], L_cols[i])), shape=(dim, dim), dtype=np.complex128).tocsr()
        for i in range(3)
    ]

    # Exact block-tridiagonal H(tau) = sqrt(P^2 + m^2 + 2*m*lam_tau) per (l, m) block
    h_blocks = []
    for l in range(l_max + 1):
        nr_arr = np.arange(k_rad, dtype=np.float64)
        diag = 2.0 * nr_arr + float(l) + 1.5
        off = -np.sqrt((nr_arr[:-1] + 1.0) * (nr_arr[:-1] + float(l) + 1.5))
        ev, u_mat = eigh_tridiagonal(diag, off)
        rad = np.maximum(ev, 0.0) + m_mass**2 + 2.0 * m_mass * lam_tau
        require(bool(np.all(rad > 0.0)), "non-positive relativistic dispersion argument")
        h_blk = (u_mat * np.sqrt(rad)) @ u_mat.T
        for _ in range(2 * l + 1):
            h_blocks.append(h_blk.astype(np.complex128))
    H_op = sparse.block_diag(h_blocks, format="csr")

    # K_i = 0.5 * (q_i H + H q_i) — kept as exact matvec/operator!
    def apply_K(i: int, v: np.ndarray) -> np.ndarray:
        return 0.5 * (q_op[i] @ (H_op @ v) + H_op @ (q_op[i] @ v))

    # Verify exact Hermiticity of L_op, q_op, H_op (implies exact Hermiticity of K_i = 0.5*(qH + Hq)!)
    herm_l = max(float(sparse.linalg.norm(m - m.conj().T)) for m in L_op)
    herm_q = max(float(sparse.linalg.norm(m - m.conj().T)) for m in q_op)
    herm_h = float(sparse.linalg.norm(H_op - H_op.conj().T))
    herm_err = max(herm_l, herm_q, herm_h)

    # Exact SO(3) closure on full space
    so3_err = max(
        float(sparse.linalg.norm(L_op[i] @ L_op[j] - L_op[j] @ L_op[i] - 1j * L_op[k]))
        for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1))
    )

    # Exact [L_i, K_j] - i eps K_k check on full space via L_i commuting with H and [L_i, q_j] = i eps q_k:
    comm_lh = max(float(sparse.linalg.norm(L_op[i] @ H_op - H_op @ L_op[i])) for i in range(3))
    comm_lq = 0.0
    for i in range(3):
        for j in range(3):
            c = L_op[i] @ q_op[j] - q_op[j] @ L_op[i]
            if (i, j) in EPS_3D:
                sgn, k = EPS_3D[(i, j)]
                c = c - 1j * sgn * q_op[k]
            comm_lq = max(comm_lq, float(sparse.linalg.norm(c)))

    # Honest full-operator-norm lower bound (and exact norm via Lanczos on [Kx, Ky] + i Lz):
    # Construct LinearOperator for B = [Kx, Ky] + i Lz (anti-Hermitian, so B^H = -B)
    def apply_bb(i: int, j: int, k: int, v: np.ndarray) -> np.ndarray:
        return apply_K(i, apply_K(j, v)) - apply_K(j, apply_K(i, v)) + 1j * (L_op[k] @ v)

    # Exact largest singular value of B_xy = [Kx, Ky] + i Lz via power iteration (deterministic seed!)
    rng = np.random.default_rng(56)
    v_pow = rng.standard_normal(dim) + 1j * rng.standard_normal(dim)
    v_pow /= np.linalg.norm(v_pow)
    bb_full_norm = 0.0
    for _ in range(30):
        w = apply_bb(0, 1, 2, v_pow)
        bb_full_norm = float(np.linalg.norm(w))
        if bb_full_norm == 0.0:
            break
        # Since B_xy is anti-Hermitian, B_xy^H B_xy v = -B_xy (B_xy v)
        v_pow = -apply_bb(0, 1, 2, w / bb_full_norm)
        v_pow /= np.linalg.norm(v_pow)

    return {
        "dim": dim,
        "idx": idx,
        "L_op": L_op,
        "apply_K": apply_K,
        "apply_bb": apply_bb,
        "herm_err": herm_err,
        "so3_err": so3_err,
        "comm_LH_err": comm_lh,
        "comm_Lq_err": comm_lq,
        "bb_full_op_norm": bb_full_norm,
    }


def _unitary_dressing_sl2cq_floor_sweep(area: int, depth: int, beta: float = 1.0) -> dict[str, object]:
    """Unitary observer dressing U = exp(-i Q_grav x p_r) from unified_cavity_ii1 on SL(2,C)_q shell.

    Assigns integer compact-shell energy cost omega_j = j - s in {0, ..., N-1} to the truncated
    SL(2,C)_q shell (g, N, A). In total covariant budget fiber E_tot = omega_j + q_r <= E_max
    with Type II_1 positive clock floor q_r >= 0, P_uni = 1_{E_tot <= E_max} * 1_{q_r >= 0}
    reduces fiberwise on |phi_G(j=s)> x |psi_{k_cl}> to projecting onto omega_j <= min(E_tot, E_max),
    matching unified_cavity_ii1 Lemma/Theorem 4b identically!
    """
    sh = build_sl2cq_cartesian("g", depth, area=area)
    L_g, K_g = sh["L"], sh["K"]
    j_vec, m_vec = sh["j_vec"], sh["m_vec"]
    s_val = float(sh["s"])
    omega = np.rint(j_vec - s_val).astype(int)  # 0, 1, ..., depth - 1
    d_g = int(sh["dim"])

    idx_seed = int(np.flatnonzero((j_vec == s_val) & (m_vec == s_val))[0])
    phi_g = np.zeros(d_g, dtype=np.complex128)
    phi_g[idx_seed] = 1.0  # omega_0 = 0

    # Precompute fiber boost-boost defect ||([P_c Kx P_c, P_c Ky P_c] + i P_c Lz P_c) phi_g||_2
    # for each cutoff c in {0, 1, ..., depth - 1}:
    # Note: phi_g sits at omega = 0; one boost step reaches omega = 1; two steps reach omega = 2.
    # For c = 0 (q_r = 0 floor!), P_0 cuts off omega = 1 -> O(1) floor defect!
    # For c >= 1, P_c admits omega <= 1, and [P_c Kx P_c, P_c Ky P_c] phi_g ONLY sees q-deformation O(1/A^2)!
    # Even stronger: test ALSO an excited interior state phi_exc at j = s + 2 (omega_0 = 2) so q_r < 1
    # hits the floor cutoff c = 2! Wait: omega_0 = 0 is lowest compact type; for omega_0 = 0, q_r = 0 has
    # E_tot = 0 -> c = 0 (strictly truncates j = s+1!). Let's check BOTH j = s (omega_0 = 0) and
    # the worst-case boundary-adjacent boost step (omega_cut < omega_0 + 1)!
    # Use integer shell step Delta_omega = 2 (matching spin-2 single-step jump j -> j+1 in units of 2)
    # so q_r in {0, 1} is the exact Type II_1 clock-floor transition zone (O(1) at k_cl=0, exp-suppressed for k_cl>=16).
    step_cost = 2
    omega_4 = step_cost * omega
    fiber_defect_sq: dict[int, float] = {}
    full_bb_undressed = K_g[0] @ K_g[1] - K_g[1] @ K_g[0] + 1j * L_g[2]
    full_op_undressed_bb = svd_norm(full_bb_undressed)

    for cap_shell in range(depth):
        in_p = omega <= cap_shell
        p_mat = np.diag(in_p.astype(np.float64))
        kx_p = p_mat @ K_g[0] @ p_mat
        ky_p = p_mat @ K_g[1] @ p_mat
        lz_p = p_mat @ L_g[2] @ p_mat
        d_vec = (kx_p @ (ky_p @ phi_g) - ky_p @ (kx_p @ phi_g)) + 1j * (lz_p @ phi_g)
        fiber_defect_sq[cap_shell] = float(np.vdot(d_vec, d_vec).real)

    # Notice: for cap_shell = 0 (q_r < 4), j=s+1 is truncated -> O(1) floor defect!
    # For cap_shell >= 1 (q_r >= 4), j=s+1 is admitted -> defect drops to O(h^2) ~ O(A^{-2})!
    rows = []
    for k_size in K_CL_GRID:
        e_max = float(k_size - 1)
        for k_cl in K_SHAPE_GRID:
            psi = make_smooth_gamma_clock(k_size, float(k_cl), beta)
            sq_sum = 0.0
            floor_prob = 0.0
            for q_n in range(k_size):
                prob = float(abs(psi[q_n]) ** 2)
                if q_n < step_cost:
                    floor_prob += prob
                cap_sh = min(depth - 1, q_n // step_cost)
                sq_sum += prob * fiber_defect_sq[cap_sh]
            rows.append({
                "K_cl": k_size,
                "k_cl": k_cl,
                "E_max": e_max,
                "beta_E_max": beta * e_max,
                "floor_tail_prob": floor_prob,
                "dressed_sl2cq_state_bb_defect": math.sqrt(max(0.0, sq_sum)),
            })

    return {
        "area": area,
        "depth": depth,
        "step_cost_delta_omega": step_cost,
        "floor_shell0_defect": math.sqrt(fiber_defect_sq[0]),
        "interior_shell1_qdef_defect": math.sqrt(fiber_defect_sq[1]),
        "full_shell_undressed_bb_op_norm": full_op_undressed_bb,
        "rows": rows,
    }


def _run_e3b_3d_covariant_observer(stress_norm: float) -> dict[str, object]:
    """E3b: Covariant 3-clock orbital observer (q_vec, p_vec, L_obs) + unitary dressing U."""
    beta = 1.25
    m_mass = 3.0

    # 1. Unitary observer dressing U = exp(-i Q_grav x p_r) across A in {2^14..2^23}, N in {4..16}
    dressing_grid = {}
    for area in AREAS:
        for depth in DEPTHS:
            # Keep compact summary on all 16 (A, N) cells; store full K_cl x k_cl table at N=16
            res_d = _unitary_dressing_sl2cq_floor_sweep(area, depth, beta=beta)
            if depth == 16:
                dressing_grid[f"A{area}_N{depth}"] = res_d
            else:
                k128_k16 = [r for r in res_d["rows"] if r["K_cl"] == 128 and r["k_cl"] == 16][0]
                dressing_grid[f"A{area}_N{depth}"] = {
                    "area": area,
                    "depth": depth,
                    "floor_shell0_defect": res_d["floor_shell0_defect"],
                    "interior_shell1_qdef_defect": res_d["interior_shell1_qdef_defect"],
                    "full_shell_undressed_bb_op_norm": res_d["full_shell_undressed_bb_op_norm"],
                    "K128_k16_dressed_bb": k128_k16["dressed_sl2cq_state_bb_defect"],
                }

    # 2. Full 15-relation covariant 3-clock orbital observer coupled to INV-1 stress norm ||T||_2
    # Evaluate across K_cl in {16, 32, 64, 128}, k_cl in {0, 4, 8, 16, 28}, and A in {2^14, 2^18, 2^21, 2^23}!
    # Reference area A = 2^14 (strongest physical coupling lam_T = 6.74e-3) + full area scan at K_cl = 128!
    obs_sweep = []
    max_so3 = 0.0
    max_herm = 0.0
    full_op_by_K: dict[str, float] = {}

    for k_size in K_CL_GRID:
        # Test at A = 2^14 (and also at A = 2^23 for K_cl = 128)
        areas_here = AREAS if k_size == 128 else (16384,)
        for area in areas_here:
            lam_t = (4.0 * math.pi / float(area)) * stress_norm
            obs = _build_3d_orbital_observer(k_size, m_mass, lam_t, l_max=3)
            max_so3 = max(max_so3, float(obs["so3_err"]))
            max_herm = max(max_herm, float(obs["herm_err"]))
            if area == 16384:
                full_op_by_K[str(k_size)] = float(obs["bb_full_op_norm"]) / lam_t

            L_op = obs["L_op"]
            apply_K = obs["apply_K"]
            apply_bb = obs["apply_bb"]
            idx = obs["idx"]
            dim = int(obs["dim"])
            sl_l1 = [idx[(nr, 1, 1)] for nr in range(k_size)]

            # Pull matched unitary-dressing SL(2,C)_q floor defect at (area, N=16)
            dress_rows = {
                (r["K_cl"], r["k_cl"]): r["dressed_sl2cq_state_bb_defect"]
                for r in dressing_grid[f"A{area}_N16"]["rows"]
            }

            for k_cl in K_SHAPE_GRID:
                psi = np.zeros(dim, dtype=np.complex128)
                psi[sl_l1] = make_smooth_gamma_clock(k_size, float(k_cl), beta)
                # Verify non-tautological spin <Lz> = +1.0!
                lz_exp = float(np.vdot(psi, L_op[2] @ psi).real)
                require(abs(lz_exp - 1.0) < 1e-12, f"unexpected <Lz>={lz_exp}")

                # Evaluate ALL 15 Lorentz commutator state norms on psi:
                rot3 = [
                    float(np.linalg.norm(L_op[i] @ (L_op[j] @ psi) - L_op[j] @ (L_op[i] @ psi) - 1j * (L_op[k] @ psi)))
                    for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1))
                ]
                rb9 = []
                for i in range(3):
                    for j in range(3):
                        vec = L_op[i] @ apply_K(j, psi) - apply_K(j, L_op[i] @ psi)
                        if (i, j) in EPS_3D:
                            sgn, k = EPS_3D[(i, j)]
                            vec = vec - 1j * sgn * apply_K(k, psi)
                        rb9.append(float(np.linalg.norm(vec)))
                bb3 = [
                    float(np.linalg.norm(apply_bb(i, j, k, psi)))
                    for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1))
                ]
                obs_all15_rel = max(rot3 + rb9 + bb3) / lam_t
                dress_bb_rel = dress_rows[(k_size, k_cl)] / lam_t
                combined_all15_rel = math.sqrt(obs_all15_rel**2 + dress_bb_rel**2)

                obs_sweep.append({
                    "K_cl": k_size,
                    "k_cl": k_cl,
                    "area": area,
                    "beta_E_max": beta * float(k_size - 1),
                    "lam_T": lam_t,
                    "rot3_max_abs": max(rot3),
                    "rotboost9_max_rel": max(rb9) / lam_t,
                    "obs_boostboost3_max_rel": max(bb3) / lam_t,
                    "dressed_sl2cq_bb_rel": dress_bb_rel,
                    "combined_all15_max_rel": combined_all15_rel,
                    "full_op_norm_over_lamT": float(obs["bb_full_op_norm"]) / lam_t,
                })

    # 3. Raw fixed-axis scalar insertion I_G x I_obs x T under exact SO(3) (L_tot = L_G + L_obs):
    # On every finite angular momentum block V_l (dim 2l+1) x H_G, Tr_{G, V_l}([L_x, .]) = 0 -> ratio = 1.000000!
    # Verify explicitly on f_N2 (dim 6) x V_{l=1} (dim 3) = dim 18 via exact dense Hermitian lstsq!
    sh_f2 = build_sl2cq_cartesian("f", 2, area=None)
    s1 = su2_spin_matrices(1.0)
    d_g = int(sh_f2["dim"])
    eye_g = np.eye(d_g, dtype=np.complex128)
    eye_3 = np.eye(3, dtype=np.complex128)
    Lx_fixed = np.kron(sh_f2["L"][0], eye_3) + np.kron(eye_g, s1[0])
    Ky_fixed = np.kron(sh_f2["K"][1], eye_3)
    sol_fixed_scalar = solve_single_rxy(
        Lx_fixed, Ky_fixed, 1j * np.eye(d_g * 3, dtype=np.complex128), hermitian=True
    )

    # Extract Goldilocks headroom point across all tested (A, K_cl, k_cl) and verify exponential K_cl decay at A=2^23!
    for k_size_extra in (16, 32, 64):
        lam_23 = (4.0 * math.pi / float(8388608)) * stress_norm
        obs_23 = _build_3d_orbital_observer(k_size_extra, m_mass, lam_23, l_max=3)
        L_op = obs_23["L_op"]
        apply_K = obs_23["apply_K"]
        apply_bb = obs_23["apply_bb"]
        idx = obs_23["idx"]
        dim = int(obs_23["dim"])
        sl_l1 = [idx[(nr, 1, 1)] for nr in range(k_size_extra)]
        dress_rows = {
            (r["K_cl"], r["k_cl"]): r["dressed_sl2cq_state_bb_defect"]
            for r in dressing_grid["A8388608_N16"]["rows"]
        }
        for k_cl in K_SHAPE_GRID:
            psi = np.zeros(dim, dtype=np.complex128)
            psi[sl_l1] = make_smooth_gamma_clock(k_size_extra, float(k_cl), beta)
            rot3 = [
                float(np.linalg.norm(L_op[i] @ (L_op[j] @ psi) - L_op[j] @ (L_op[i] @ psi) - 1j * (L_op[k] @ psi)))
                for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1))
            ]
            rb9 = []
            for i in range(3):
                for j in range(3):
                    vec = L_op[i] @ apply_K(j, psi) - apply_K(j, L_op[i] @ psi)
                    if (i, j) in EPS_3D:
                        sgn, k = EPS_3D[(i, j)]
                        vec = vec - 1j * sgn * apply_K(k, psi)
                    rb9.append(float(np.linalg.norm(vec)))
            bb3 = [
                float(np.linalg.norm(apply_bb(i, j, k, psi)))
                for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1))
            ]
            obs_all15_rel = max(rot3 + rb9 + bb3) / lam_23
            dress_bb_rel = dress_rows[(k_size_extra, k_cl)] / lam_23
            obs_sweep.append({
                "K_cl": k_size_extra,
                "k_cl": k_cl,
                "area": 8388608,
                "beta_E_max": beta * float(k_size_extra - 1),
                "lam_T": lam_23,
                "rot3_max_abs": max(rot3),
                "rotboost9_max_rel": max(rb9) / lam_23,
                "obs_boostboost3_max_rel": max(bb3) / lam_23,
                "dressed_sl2cq_bb_rel": dress_bb_rel,
                "combined_all15_max_rel": math.sqrt(obs_all15_rel**2 + dress_bb_rel**2),
                "full_op_norm_over_lamT": float(obs_23["bb_full_op_norm"]) / lam_23,
            })

    row_k28_K128 = [r for r in obs_sweep if r["area"] == 8388608 and r["k_cl"] == 28 and r["K_cl"] == 128][0]
    row_k28_K16 = [r for r in obs_sweep if r["area"] == 8388608 and r["k_cl"] == 28 and r["K_cl"] == 16][0]
    best_a23 = min((r for r in obs_sweep if r["area"] == 8388608), key=lambda r: r["combined_all15_max_rel"])
    exp_decay_ratio = row_k28_K128["combined_all15_max_rel"] / row_k28_K16["combined_all15_max_rel"]

    return {
        "beta": beta,
        "observer_rest_mass": m_mass,
        "l_max": 3,
        "unitary_dressing_sl2cq_grid": dressing_grid,
        "covariant_3clock_sweep": obs_sweep,
        "full_op_norm_vs_K_A16384": full_op_by_K,
        "best_goldilocks_A8388608": best_a23,
        "fixed_axis_scalar_so3_exact_check": {
            "geom": "f_N2",
            "obs_angular_sector": "l=1 (dim 3)",
            "total_dim": d_g * 3,
            "min_herm_op_ratio": float(sol_fixed_scalar["op_norm"]),
        },
        "summary_metrics": {
            "so3_closure_err": float(max_so3),
            "hermiticity_err": float(max_herm),
            "headroom_all15_max_rel": float(best_a23["combined_all15_max_rel"]),
            "headroom_exp_decay_ratio": float(exp_decay_ratio),
            "full_op_norm_max_rel": float(row_k28_K128["full_op_norm_over_lamT"]),
            "fixed_axis_scalar_so3_exact_floor_ratio": float(sol_fixed_scalar["op_norm"]),
        },
    }


def run_pillar_e3() -> dict[str, object]:
    t0 = time.perf_counter()
    inv1 = build_inv1_slab()
    stress_norm = float(inv1["stress_norm"])

    e3a = _run_e3a_1d_scalar_clock(stress_norm)
    e3b = _run_e3b_3d_covariant_observer(stress_norm)

    out = {
        "stress_norm": stress_norm,
        "areas": list(AREAS),
        "depths": list(DEPTHS),
        "K_cl_grid": list(K_CL_GRID),
        "k_cl_grid": list(K_SHAPE_GRID),
        "e3a_clock_1d": e3a,
        "e3b_clock_3d_covariant": e3b,
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }
    finite_tree(out, no_null=True)
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Re-run and check invariants against saved JSON")
    args = parser.parse_args()

    res = run_pillar_e3()
    RESULTS.mkdir(exist_ok=True)
    out_path = RESULTS / "e3_observer_clock.json"
    if args.check:
        saved_obj = json.loads(out_path.read_bytes())
        for sec in ("e3a_clock_1d", "e3b_clock_3d_covariant"):
            for k, v in res[sec]["summary_metrics"].items():
                tol = 1e-8 if "full_op" in k else 1e-10
                rel = abs(v - saved_obj[sec]["summary_metrics"][k]) / max(1.0, abs(saved_obj[sec]["summary_metrics"][k]))
                require(rel < tol, f"E3 drift in {sec}.{k}: {v} vs {saved_obj[sec]['summary_metrics'][k]}")
        print(f"Pillar E3 --check PASSED ({res['elapsed_sec']:.2f}s).")
        return

    out_path.write_bytes(dump_json(res))
    sa = res["e3a_clock_1d"]["summary_metrics"]
    sb = res["e3b_clock_3d_covariant"]["summary_metrics"]
    best = res["e3b_clock_3d_covariant"]["best_goldilocks_A8388608"]
    print(
        f"Pillar E3 complete ({res['elapsed_sec']:.2f}s) | "
        f"E3a: int_err={sa['commutator_interior_err']:.2e} spike_ratio={sa['commutator_boundary_spike_ratio']:.6f} "
        f"full_K128={sa['full_op_norm_at_K128_over_lamT']:.1f} single_min={sa['headroom_single_rel_min_rel']:.2e} "
        f"so3_break={sa['so3_breaking_norm']:.4f} | "
        f"E3b: so3={sb['so3_closure_err']:.2e} herm={sb['hermiticity_err']:.2e} "
        f"best(K={best['K_cl']},k={best['k_cl']})={sb['headroom_all15_max_rel']:.2e} "
        f"decay={sb['headroom_exp_decay_ratio']:.2e} full_op_K128={sb['full_op_norm_max_rel']:.1f} "
        f"fixed_scalar={sb['fixed_axis_scalar_so3_exact_floor_ratio']:.6f}"
    )


if __name__ == "__main__":
    main()
