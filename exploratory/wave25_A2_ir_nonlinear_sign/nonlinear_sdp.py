"""Task M4: Nonlinear elastic partial-wave unitarity SDP/SOCP vs linear capped-box baseline.

Directly tests Method Class II from Erratum 41 (X21G):
On zero-transfer-vanishing IR-safe smeared rows (where linear capped-box unitarity
0 <= Im f_J <= 2 enforces exact tree-level reflection blindness g0_min = -g0_max),
couple exact nonlinear elastic partial-wave unitarity
    (Re f_J)^2 + (Im f_J - 1)^2 <= 1   <=>   2 Im f_J >= |f_J|^2
to the Cauchy-principal-value fixed-t dispersion relation WITH exact bounded
UV high-energy tail [x_max, infinity) and fixed-sign attractive Einstein Born pole
using Clarabel SOCP.

All unsolved endpoints emit strict RFC-8259 JSON nulls (never NaN/Inf) and propagate
into task completeness checks (per cross-lab review #243).
"""

from __future__ import annotations

import math
from typing import Any

import clarabel
import numpy as np
from scipy import sparse
from scipy.special import eval_legendre


def _build_ir_safe_row_and_dispersion(
    J_max: int,
    N_x: int,
    x_max: float = 16.0,
    q2_lo: float = 1.0 / 2500.0,
    q2_hi: float = 0.25,
) -> dict[str, Any]:
    """Construct exact IR-safe S3-Beta22 zero-transfer-vanishing row & Cauchy-PV dispersion."""
    Js = list(range(0, J_max + 1, 2))
    n_J = len(Js)

    u_gl, uw_gl = np.polynomial.legendre.leggauss(N_x)
    log_x = 0.5 * math.log(x_max) * (u_gl + 1.0)
    x_nodes = np.exp(log_x)
    x_wts = 0.5 * math.log(x_max) * uw_gl * x_nodes

    v_gl, vw_gl = np.polynomial.legendre.leggauss(32)
    v_pts = 0.5 * (v_gl + 1.0)
    v_wts = 0.5 * vw_gl * 30.0 * (v_pts**2) * ((1.0 - v_pts) ** 2)
    q2_pts = q2_lo + (q2_hi - q2_lo) * v_pts

    a_mat = np.zeros((n_J, N_x), dtype=float)
    for m, xv in enumerate(x_nodes):
        cos_th = 1.0 - 2.0 * q2_pts / xv
        for idx, J in enumerate(Js):
            a_mat[idx, m] = float(np.dot(v_wts, eval_legendre(J, cos_th)))

    spin_mult = np.array([2 * J + 1 for J in Js], dtype=float)
    raw_completeness_residuals = np.abs(spin_mult @ a_mat)
    denom_mult = float(np.sum(spin_mult))
    a_tilde = a_mat - (spin_mult @ a_mat)[None, :] / denom_mult

    K_row = np.zeros((n_J, N_x), dtype=float)
    for idx, J in enumerate(Js):
        K_row[idx, :] = (2 * J + 1) * x_wts * a_tilde[idx, :] / (math.pi * (x_nodes**3))

    H_1d = np.zeros((N_x, N_x), dtype=float)
    tail_max_1d = np.zeros(N_x, dtype=float)
    for m in range(N_x):
        xm = x_nodes[m]
        pv_log = math.log((x_max - xm) / (xm - 1.0))
        diag_acc = pv_log
        for n in range(N_x):
            if n == m:
                continue
            xn = x_nodes[n]
            w_sub = x_wts[n] / (xn - xm)
            H_1d[m, n] += (xm**2 / (math.pi * (xn**2))) * w_sub
            diag_acc -= w_sub
            H_1d[m, n] += (xm**2 / (math.pi * (xn**2))) * (x_wts[n] / (xn + xm))
        H_1d[m, m] += (1.0 / math.pi) * diag_acc + (xm**2 / (math.pi * (xm**2))) * (x_wts[m] / (2.0 * xm))

        # Exact upper bound on the omitted UV spectral tail x' in [x_max, infinity) for 0 <= I_J(x') <= 2:
        # int_{x_max}^infty (2 / pi) * (x^2 / x'^2) * (1/(x' - x) + 1/(x' + x)) dx'
        # = (2 / pi) * [ -ln(1 - x/x_max) - x/x_max + (-ln(1 + x/x_max) + x/x_max) ]
        # = -(2 / pi) * ln(1 - (x/x_max)^2) > 0 for all x < x_max!
        r_ratio = xm / x_max
        tail_max_1d[m] = -(2.0 / math.pi) * math.log(1.0 - r_ratio * r_ratio)

    B_born = np.zeros((n_J, N_x), dtype=float)
    c0_contact = np.zeros((n_J, N_x), dtype=float)
    for m, xv in enumerate(x_nodes):
        u_lo = q2_lo / xv
        u_hi = 0.5
        t_gl, tw_gl = np.polynomial.legendre.leggauss(48)
        lu = math.log(u_lo) + 0.5 * (math.log(u_hi) - math.log(u_lo)) * (t_gl + 1.0)
        u_pts = np.exp(lu)
        dlu = 0.5 * (math.log(u_hi) - math.log(u_lo)) * tw_gl
        for idx, J in enumerate(Js):
            B_born[idx, m] = 0.5 * xv * float(np.dot(dlu, eval_legendre(J, 1.0 - 2.0 * u_pts)))
        c0_contact[0, m] = (5.0 / 12.0) * (xv**2)
        if n_J > 1:
            c0_contact[1, m] = (1.0 / 60.0) * (xv**2)

    return {
        "Js": Js,
        "x_max": float(x_max),
        "x_nodes": x_nodes,
        "x_wts": x_wts,
        "K_row": K_row,
        "H_1d": H_1d,
        "tail_max_1d": tail_max_1d,
        "B_born": B_born,
        "c0_contact": c0_contact,
        "max_raw_completeness_residual": float(np.max(raw_completeness_residuals)),
        "max_projected_completeness_residual": float(np.max(np.abs(spin_mult @ a_tilde))),
    }


def _solve_socp_bound(
    data: dict[str, Any],
    lam: float,
    direction: float,
    mode: str,
    include_uv_tail: bool = True,
) -> dict[str, Any]:
    """Solve min (direction * g0) using Clarabel SOCP.

    Emits strict JSON-compliant None (never NaN/Inf) if Clarabel does not converge.
    """
    K_row = data["K_row"]
    H_1d = data["H_1d"]
    tail_max_1d = data["tail_max_1d"]
    B_born = data["B_born"]
    c0_contact = data["c0_contact"]
    n_J, N_x = K_row.shape
    M = n_J * N_x

    if mode == "linear_box":
        n_vars = 1 + M
        q = np.zeros(n_vars, dtype=float)
        q[0] = float(direction)
        P = sparse.csc_matrix((n_vars, n_vars), dtype=float)

        eq_row = np.zeros((1, n_vars), dtype=float)
        eq_row[0, 0] = 1.0
        eq_row[0, 1:] = -K_row.ravel() / lam

        I_eye = sparse.eye(M, format="csc")
        zero_col = sparse.csc_matrix((M, 1), dtype=float)
        A_ub_lo = sparse.hstack([zero_col, -I_eye], format="csc")
        A_ub_hi = sparse.hstack([zero_col, I_eye], format="csc")
        A = sparse.vstack([sparse.csc_matrix(eq_row), A_ub_lo, A_ub_hi], format="csc")
        b = np.concatenate([np.array([0.0]), np.zeros(M), np.full(M, 2.0)])
        cones = [clarabel.ZeroConeT(1), clarabel.NonnegativeConeT(2 * M)]
    else:
        # Decision vector: [g0, I (M), R (M), r_tail (M if include_uv_tail else 0)]
        n_tail = M if include_uv_tail else 0
        n_vars = 1 + 2 * M + n_tail
        q = np.zeros(n_vars, dtype=float)
        q[0] = float(direction)
        P = sparse.csc_matrix((n_vars, n_vars), dtype=float)

        eq_rows = []
        eq_cols = []
        eq_vals = []
        b_eq = np.zeros(1 + M, dtype=float)

        eq_rows.append(0)
        eq_cols.append(0)
        eq_vals.append(1.0)
        k_flat = K_row.ravel() / lam
        for idx in range(M):
            eq_rows.append(0)
            eq_cols.append(1 + idx)
            eq_vals.append(-k_flat[idx])

        use_born = (mode == "nonlinear_with_born")
        for j_idx in range(n_J):
            for m in range(N_x):
                row_i = 1 + j_idx * N_x + m
                flat_i = j_idx * N_x + m
                if c0_contact[j_idx, m] != 0.0:
                    eq_rows.append(row_i)
                    eq_cols.append(0)
                    eq_vals.append(-lam * c0_contact[j_idx, m])
                for n in range(N_x):
                    h_val = H_1d[m, n]
                    if h_val != 0.0:
                        eq_rows.append(row_i)
                        eq_cols.append(1 + j_idx * N_x + n)
                        eq_vals.append(-h_val)
                eq_rows.append(row_i)
                eq_cols.append(1 + M + flat_i)
                eq_vals.append(1.0)
                if include_uv_tail:
                    # R - lam*c0*g0 - H*I - r_tail = lam*B_born, with 0 <= r_tail <= tail_max
                    eq_rows.append(row_i)
                    eq_cols.append(1 + 2 * M + flat_i)
                    eq_vals.append(-1.0)
                if use_born:
                    b_eq[row_i] = lam * B_born[j_idx, m]

        A_eq = sparse.csc_matrix((eq_vals, (eq_rows, eq_cols)), shape=(1 + M, n_vars))

        blocks = [A_eq]
        b_blocks = [b_eq]
        cones: list[Any] = [clarabel.ZeroConeT(1 + M)]

        if include_uv_tail:
            # 0 <= r_tail <= tail_max_1d[m]
            t_eye = sparse.eye(M, format="csc")
            z_left = sparse.csc_matrix((M, 1 + 2 * M), dtype=float)
            A_t_lo = sparse.hstack([z_left, -t_eye], format="csc")
            A_t_hi = sparse.hstack([z_left, t_eye], format="csc")
            t_hi_vec = np.tile(tail_max_1d, n_J)
            blocks.extend([A_t_lo, A_t_hi])
            b_blocks.extend([np.zeros(M, dtype=float), t_hi_vec])
            cones.append(clarabel.NonnegativeConeT(2 * M))

        soc_rows = []
        soc_cols = []
        soc_vals = []
        b_soc = np.zeros(3 * M, dtype=float)
        for idx in range(M):
            base_r = 3 * idx
            b_soc[base_r] = 1.0
            soc_rows.append(base_r + 1)
            soc_cols.append(1 + idx)
            soc_vals.append(-1.0)
            b_soc[base_r + 1] = -1.0
            soc_rows.append(base_r + 2)
            soc_cols.append(1 + M + idx)
            soc_vals.append(-1.0)
            b_soc[base_r + 2] = 0.0

        A_soc = sparse.csc_matrix((soc_vals, (soc_rows, soc_cols)), shape=(3 * M, n_vars))
        blocks.append(A_soc)
        b_blocks.append(b_soc)
        cones.extend([clarabel.SecondOrderConeT(3) for _ in range(M)])

        A = sparse.vstack(blocks, format="csc")
        b = np.concatenate(b_blocks)

    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.tol_gap_abs = 1e-9
    settings.tol_gap_rel = 1e-9
    settings.tol_feas = 1e-9
    settings.max_iter = 400

    solver = clarabel.DefaultSolver(P, q, A, b, cones, settings)
    sol = solver.solve()
    status_str = str(sol.status)
    ok = ("Solved" in status_str) or ("AlmostSolved" in status_str)

    if not ok:
        return {
            "status": status_str,
            "ok": False,
            "g0": None,
            "primal_residual": None,
            "dual_residual": None,
            "duality_gap": None,
            "max_unitarity_violation": None,
        }

    x_arr = np.asarray(sol.x, dtype=float)
    s_arr = np.asarray(sol.s, dtype=float)
    z_arr = np.asarray(sol.z, dtype=float)
    g0_val = float(x_arr[0])

    primal_res = float(np.linalg.norm(A @ x_arr + s_arr - b, ord=np.inf))
    dual_res = float(np.linalg.norm(A.T @ z_arr + q, ord=np.inf))
    duality_gap = abs(float(np.dot(q, x_arr) + np.dot(b, z_arr)))

    max_unitarity_violation = 0.0
    if mode != "linear_box":
        I_vec = x_arr[1 : 1 + M]
        R_vec = x_arr[1 + M : 1 + 2 * M]
        max_unitarity_violation = float(np.max(R_vec**2 + I_vec**2 - 2.0 * I_vec))

    if not all(
        math.isfinite(v)
        for v in (g0_val, primal_res, dual_res, duality_gap, max_unitarity_violation)
    ):
        return {
            "status": f"NonFinite({status_str})",
            "ok": False,
            "g0": None,
            "primal_residual": None,
            "dual_residual": None,
            "duality_gap": None,
            "max_unitarity_violation": None,
        }

    return {
        "status": status_str,
        "ok": True,
        "g0": g0_val,
        "primal_residual": primal_res,
        "dual_residual": dual_res,
        "duality_gap": duality_gap,
        "max_unitarity_violation": max_unitarity_violation,
    }


def evaluate_pair(
    data: dict[str, Any],
    lam: float,
    mode: str,
    include_uv_tail: bool = True,
) -> dict[str, Any]:
    """Compute [g0_min, g0_max] and reflection asymmetry ratio with strict JSON nulls on failure."""
    lo = _solve_socp_bound(data, lam, direction=+1.0, mode=mode, include_uv_tail=include_uv_tail)
    hi = _solve_socp_bound(data, lam, direction=-1.0, mode=mode, include_uv_tail=include_uv_tail)
    if not (lo["ok"] and hi["ok"]):
        return {
            "ok": False,
            "mode": mode,
            "lambda": float(lam),
            "lo_status": lo["status"],
            "hi_status": hi["status"],
            "g0_min": None,
            "g0_max": None,
            "abs_g0_min": None,
            "width": None,
            "reflection_asymmetry_rel": None,
            "abs_g0_min_over_g0_max": None,
            "max_dual_residual": None,
            "max_duality_gap": None,
            "max_unitarity_violation": None,
        }

    g_min = float(lo["g0"])
    g_max = float(hi["g0"])
    scale = max(abs(g_min), abs(g_max), 1e-12)
    sym_err = abs(g_min + g_max) / scale
    return {
        "ok": True,
        "mode": mode,
        "lambda": float(lam),
        "lo_status": lo["status"],
        "hi_status": hi["status"],
        "g0_min": g_min,
        "g0_max": g_max,
        "abs_g0_min": abs(g_min),
        "width": float(g_max - g_min),
        "reflection_asymmetry_rel": float(sym_err),
        "abs_g0_min_over_g0_max": float(abs(g_min) / max(abs(g_max), 1e-12)),
        "max_dual_residual": float(max(lo["dual_residual"], hi["dual_residual"])),
        "max_duality_gap": float(max(lo["duality_gap"], hi["duality_gap"])),
        "max_unitarity_violation": float(max(lo["max_unitarity_violation"], hi["max_unitarity_violation"])),
    }


def run_task_m4(gate: dict[str, Any]) -> dict[str, Any]:
    """Run full Task M4 comparison across lambda, x_max, and convergence grids (J_max, N_x)."""
    # 1. Primary lambda scan at J_max = 12, N_x = 40, x_max = 16.0 (WITH bounded UV tail!)
    base_data = _build_ir_safe_row_and_dispersion(J_max=12, N_x=40, x_max=16.0)
    lambda_scan_rows = []
    for lam in gate["tasks"]["M4_NONLINEAR_SDP"]["lambda_scan"]:
        lam_f = float(lam)
        max_born_amp = float(lam_f * np.max(np.abs(base_data["B_born"])))
        lin = evaluate_pair(base_data, lam_f, "linear_box", include_uv_tail=True)
        nl_nb = evaluate_pair(base_data, lam_f, "nonlinear_no_born", include_uv_tail=True)
        nl_wb = evaluate_pair(base_data, lam_f, "nonlinear_with_born", include_uv_tail=True)
        shrink = (
            float(lin["abs_g0_min"] / nl_wb["abs_g0_min"])
            if (lin["ok"] and nl_wb["ok"] and nl_wb["abs_g0_min"] > 0.0)
            else None
        )
        lambda_scan_rows.append({
            "lambda": lam_f,
            "max_regulated_born_partial_wave": max_born_amp,
            "sub_planckian_born": bool(max_born_amp < 1.0),
            "linear_box": lin,
            "nonlinear_no_born": nl_nb,
            "nonlinear_with_born": nl_wb,
            "shrink_factor_abs_g0_min_vs_linear": shrink,
        })

    # 2. Sensitivity to x_max in {4, 8, 16} at lambda = 1/800 (exposing x_max dependence honestly!)
    xmax_sensitivity = []
    for xm in (4.0, 8.0, 16.0):
        d_xm = _build_ir_safe_row_and_dispersion(J_max=8, N_x=30, x_max=xm)
        xmax_sensitivity.append({
            "x_max": xm,
            "lambda": 0.00125,
            "linear_box": evaluate_pair(d_xm, 0.00125, "linear_box", include_uv_tail=True),
            "nl_with_born_with_tail": evaluate_pair(d_xm, 0.00125, "nonlinear_with_born", include_uv_tail=True),
            "nl_with_born_no_tail": evaluate_pair(d_xm, 0.00125, "nonlinear_with_born", include_uv_tail=False),
        })

    # 3. Convergence scan over J_max at fixed N_x = 40, lambda = 0.05 and 1/800
    j_conv_rows = []
    for j_max in gate["tasks"]["M4_NONLINEAR_SDP"]["J_max_grid"]:
        d_j = _build_ir_safe_row_and_dispersion(J_max=int(j_max), N_x=40, x_max=16.0)
        j_conv_rows.append({
            "J_max": int(j_max),
            "N_x": 40,
            "lambda_0_05_linear": evaluate_pair(d_j, 0.05, "linear_box", include_uv_tail=True),
            "lambda_0_05_nl_born": evaluate_pair(d_j, 0.05, "nonlinear_with_born", include_uv_tail=True),
            "lambda_1_800_nl_born": evaluate_pair(d_j, 0.00125, "nonlinear_with_born", include_uv_tail=True),
        })

    # 4. Convergence scan over N_x at fixed J_max = 8, lambda = 0.05
    nx_conv_rows = []
    for n_x in gate["tasks"]["M4_NONLINEAR_SDP"]["N_x_grid"]:
        d_nx = _build_ir_safe_row_and_dispersion(J_max=8, N_x=int(n_x), x_max=16.0)
        nx_conv_rows.append({
            "J_max": 8,
            "N_x": int(n_x),
            "lambda_0_05_linear": evaluate_pair(d_nx, 0.05, "linear_box", include_uv_tail=True),
            "lambda_0_05_nl_born": evaluate_pair(d_nx, 0.05, "nonlinear_with_born", include_uv_tail=True),
        })

    # Check frozen pass criteria across all sub-Planckian points
    crit = gate["tasks"]["M4_NONLINEAR_SDP"]["pass_criteria"]
    sub_planck_rows = [r for r in lambda_scan_rows if r["sub_planckian_born"]]
    all_sub_planck_solved = all(
        r["linear_box"]["ok"] and r["nonlinear_no_born"]["ok"] and r["nonlinear_with_born"]["ok"]
        for r in sub_planck_rows
    )
    unsolved_super_planck = [
        r["lambda"] for r in lambda_scan_rows if not r["nonlinear_with_born"]["ok"]
    ]

    max_lin_sym_err = max(
        (r["linear_box"]["reflection_asymmetry_rel"] for r in lambda_scan_rows if r["linear_box"]["ok"]),
        default=None,
    )
    max_nl_nb_asym = max(
        (r["nonlinear_no_born"]["reflection_asymmetry_rel"] for r in lambda_scan_rows if r["nonlinear_no_born"]["ok"]),
        default=None,
    )
    max_nl_wb_asym = max(
        (r["nonlinear_with_born"]["reflection_asymmetry_rel"] for r in sub_planck_rows if r["nonlinear_with_born"]["ok"]),
        default=None,
    )
    dual_residuals = []
    for r in sub_planck_rows:
        for key in ("linear_box", "nonlinear_no_born", "nonlinear_with_born"):
            if r[key]["ok"]:
                dual_residuals.append(r[key]["max_dual_residual"])
    max_dual_res = max(dual_residuals) if dual_residuals else None

    row_1_800 = next(r for r in lambda_scan_rows if abs(r["lambda"] - 0.00125) < 1e-9)

    lin_ok = (max_lin_sym_err is not None) and (max_lin_sym_err <= crit["linear_box_symmetry_error_max"])
    asym_ok = (max_nl_wb_asym is not None) and (max_nl_wb_asym >= crit["nonlinear_asymmetry_detected_min"])
    dual_ok = (max_dual_res is not None) and (max_dual_res <= crit["dual_certificate_residual_max"])

    if all_sub_planck_solved and lin_ok and asym_ok and dual_ok:
        grade = "PASS"
    elif lin_ok and dual_ok:
        grade = "PARTIAL"
    else:
        grade = "FAIL"

    return {
        "grade": grade,
        "all_sub_planckian_solved": all_sub_planck_solved,
        "super_planckian_born_infeasible_lambdas": unsolved_super_planck,
        "max_linear_box_symmetry_error": max_lin_sym_err,
        "max_nonlinear_no_born_asymmetry": max_nl_nb_asym,
        "max_nonlinear_with_born_asymmetry": max_nl_wb_asym,
        "max_dual_certificate_residual": max_dual_res,
        "lambda_1_800_summary": row_1_800,
        "lambda_scan_rows": lambda_scan_rows,
        "x_max_sensitivity": xmax_sensitivity,
        "J_max_convergence": j_conv_rows,
        "N_x_convergence": nx_conv_rows,
        "projected_completeness_residual": base_data["max_projected_completeness_residual"],
    }
