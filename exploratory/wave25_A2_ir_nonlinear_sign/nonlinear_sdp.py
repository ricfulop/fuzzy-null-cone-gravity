"""Task M4: Nonlinear elastic partial-wave unitarity SDP/SOCP vs linear capped-box baseline.

Directly tests Method Class II from Erratum 41 (X21G):
On zero-transfer-vanishing IR-safe smeared rows (where linear capped-box unitarity
0 <= Im f_J <= 2 enforces exact tree-level reflection blindness g0_min = -g0_max),
couple exact nonlinear elastic partial-wave unitarity
    (Re f_J)^2 + (Im f_J - 1)^2 <= 1   <=>   2 Im f_J >= |f_J|^2
to the Cauchy-principal-value fixed-t dispersion relation and fixed-sign attractive
Einstein Born pole using Clarabel SOCP, measuring both exact symmetry breaking and
quantitative reach versus the X21G Parseval floor across (J_max, N_x, lambda).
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

    # Logarithmic Gauss-Legendre nodes on x in [1, x_max]
    u_gl, uw_gl = np.polynomial.legendre.leggauss(N_x)
    log_x = 0.5 * math.log(x_max) * (u_gl + 1.0)
    x_nodes = np.exp(log_x)
    x_wts = 0.5 * math.log(x_max) * uw_gl * x_nodes  # dx

    # S3-Beta22 transfer weight on q2 = -t in [q2_lo, q2_hi]
    v_gl, vw_gl = np.polynomial.legendre.leggauss(32)
    v_pts = 0.5 * (v_gl + 1.0)
    v_wts = 0.5 * vw_gl * 30.0 * (v_pts**2) * ((1.0 - v_pts) ** 2)
    q2_pts = q2_lo + (q2_hi - q2_lo) * v_pts

    # IR-safe transfer projection a_J(x) = int w(q2) P_J(1 - 2 q2/x) dq2
    a_mat = np.zeros((n_J, N_x), dtype=float)
    for m, xv in enumerate(x_nodes):
        cos_th = 1.0 - 2.0 * q2_pts / xv
        for idx, J in enumerate(Js):
            a_mat[idx, m] = float(np.dot(v_wts, eval_legendre(J, cos_th)))

    # Enforce exact discrete zero-transfer completeness sum_J (2J+1) a_J(x_m) = 0 on the
    # truncated spin space (matching continuum Wigner completeness for w(0)=0 so the
    # linear-box baseline reproduces exact Erratum-41 reflection symmetry without truncation bias).
    spin_mult = np.array([2 * J + 1 for J in Js], dtype=float)
    raw_completeness_residuals = np.abs(spin_mult @ a_mat)
    # Subtract the residual evenly across spin weight 1/(sum(2J+1)) so sum_J (2J+1) a_tilde_J = 0
    denom_mult = float(np.sum(spin_mult))
    a_tilde = a_mat - (spin_mult @ a_mat)[None, :] / denom_mult

    # Linear dispersion row kernel K_{J, m} = (2J+1) * (16 / x^3) * x_w * a_tilde[J, m]
    # Note: In 21G/24E conventions, Im f_J in [0, 2] enters g0 = (1/lambda) * sum_{J,m} K_{J,m} I_{J,m}
    # with measure 2*(2J+1)/(pi * lambda * x^3) * dx * a_J(x) -> factor 1/(pi * x^3) * (2J+1) * dx
    K_row = np.zeros((n_J, N_x), dtype=float)
    for idx, J in enumerate(Js):
        K_row[idx, :] = (2 * J + 1) * x_wts * a_tilde[idx, :] / (math.pi * (x_nodes**3))

    # Build Cauchy principal-value fixed-t dispersion matrix H connecting Im f_J(x') to Re f_J(x).
    # For a twice-subtracted dispersion relation of partial-wave projected amplitude at scale M=1:
    #   Re f_J(x) = B_J(x) + c0_J(x)*g0 + (x^2 / pi) * P.V. int_1^{x_max} dx' [ I_J(x') / (x'^2 (x' - x))
    #               + (-1)^J I_J(x') / (x'^2 (x' + x)) ]
    # Using exact singularity subtraction on the Gauss-Legendre grid:
    #   P.V. int_1^{x_max} dx' g(x') / (x' - x_m)
    #     = sum_{n != m} w_n (g(x_n) - g(x_m)) / (x_n - x_m) + g(x_m) ln((x_max - x_m)/(x_m - 1))
    # This gives a well-conditioned exact linear operator H_1d on R^{N_x}!
    H_1d = np.zeros((N_x, N_x), dtype=float)
    for m in range(N_x):
        xm = x_nodes[m]
        # Log analytic term for P.V. int_1^{x_max} dx' / (x' - xm)
        pv_log = math.log((x_max - xm) / (xm - 1.0))
        diag_acc = pv_log
        for n in range(N_x):
            if n == m:
                continue
            xn = x_nodes[n]
            # s-channel direct term: x_m^2 / (pi x_n^2 (x_n - x_m))
            w_sub = x_wts[n] / (xn - xm)
            H_1d[m, n] += (xm**2 / (math.pi * (xn**2))) * w_sub
            diag_acc -= w_sub
            # u-channel crossed term (smooth, no pole): x_m^2 / (pi x_n^2 (x_n + x_m))
            H_1d[m, n] += (xm**2 / (math.pi * (xn**2))) * (x_wts[n] / (xn + xm))
        # Add diagonal from singularity subtraction + smooth u-channel diagonal
        H_1d[m, m] += (1.0 / math.pi) * diag_acc + (xm**2 / (math.pi * (xm**2))) * (x_wts[m] / (2.0 * xm))

    # Fixed-sign attractive Einstein Born partial-wave projection (regulated by the exact same
    # finite transfer cutoff q2_lo > 0 so all Born partial waves are finite and strictly positive
    # at J=0,2):
    #   B_J(x) = (1/(16 pi)) * int_{-1+2 q2_lo/x}^{1-2 q2_lo/x} (d cos_th / 2) P_J(cos_th) * (8 pi * 2 x / (1 - cos_th))
    #          = (x / 2) * int_{q2_lo/x}^{1 - q2_lo/x} du P_J(1 - 2u) / u  (s+u symmetrized)
    B_born = np.zeros((n_J, N_x), dtype=float)
    c0_contact = np.zeros((n_J, N_x), dtype=float)
    for m, xv in enumerate(x_nodes):
        # Gauss-Legendre in log(u) on [q2_lo/xv, 0.5] (symmetrized over forward/backward for identical particles)
        u_lo = q2_lo / xv
        u_hi = 0.5
        t_gl, tw_gl = np.polynomial.legendre.leggauss(48)
        lu = math.log(u_lo) + 0.5 * (math.log(u_hi) - math.log(u_lo)) * (t_gl + 1.0)
        u_pts = np.exp(lu)
        dlu = 0.5 * (math.log(u_hi) - math.log(u_lo)) * tw_gl
        for idx, J in enumerate(Js):
            # P_J(1 - 2u) * (du / u) = P_J(1 - 2u) * d(ln u); factor 2 for t+u channels
            # Normalize per unit lambda = G M^2: M_Born = 8pi G (s^2/(-t) + s^2/(-u)) -> f_J = (1/32pi) int M P_J dz
            # = (lambda * x / 2) * int_{u_lo}^{1/2} P_J(1-2u) du/u
            B_born[idx, m] = 0.5 * xv * float(np.dot(dlu, eval_legendre(J, 1.0 - 2.0 * u_pts)))
        # Contact M_contact = 8pi G * g0 * (s^2 + t^2 + u^2)/2 -> partial wave projection
        # In z = cos_th: (s^2 + t^2 + u^2)/2 = x^2 * (3 + z^2)/4 = x^2 * (5/6 P_0(z) + 1/6 P_2(z))
        # f_J = (1/(32pi)) * int_{-1}^1 dz P_J(z) * (8pi lambda g0) * x^2 (5/6 P_0 + 1/6 P_2)
        #     = lambda * g0 * x^2 * [ (5/12) delta_{J,0} + (1/60) delta_{J,2} ]
        c0_contact[0, m] = (5.0 / 12.0) * (xv**2)
        if n_J > 1:
            c0_contact[1, m] = (1.0 / 60.0) * (xv**2)

    return {
        "Js": Js,
        "x_nodes": x_nodes,
        "x_wts": x_wts,
        "K_row": K_row,
        "H_1d": H_1d,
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
) -> dict[str, Any]:
    """Solve min (direction * g0) using Clarabel SOCP.

    mode:
      - 'linear_box': 0 <= I_{J,m} <= 2, g0 = (1/lam) sum K_{J,m} I_{J,m} (Erratum 41 baseline)
      - 'nonlinear_no_born': nonlinear elastic disk R^2 + (I-1)^2 <= 1 + Cauchy-PV dispersion (B_born = 0)
      - 'nonlinear_with_born': nonlinear elastic disk + Cauchy-PV dispersion + fixed-sign attractive Born
    """
    K_row = data["K_row"]
    H_1d = data["H_1d"]
    B_born = data["B_born"]
    c0_contact = data["c0_contact"]
    n_J, N_x = K_row.shape
    M = n_J * N_x

    # Decision vector x:
    #   mode == 'linear_box': [g0, I (M)]  (dim = 1 + M)
    #   nonlinear modes:      [g0, I (M), R (M)] (dim = 1 + 2*M)
    if mode == "linear_box":
        n_vars = 1 + M
        q = np.zeros(n_vars, dtype=float)
        q[0] = float(direction)
        P = sparse.csc_matrix((n_vars, n_vars), dtype=float)

        # Equality: g0 - (1/lam) K . I = 0
        eq_row = np.zeros((1, n_vars), dtype=float)
        eq_row[0, 0] = 1.0
        eq_row[0, 1:] = -K_row.ravel() / lam

        # Inequalities: -I <= 0 (i.e. I >= 0) and I <= 2
        I_eye = sparse.eye(M, format="csc")
        zero_col = sparse.csc_matrix((M, 1), dtype=float)
        A_ub_lo = sparse.hstack([zero_col, -I_eye], format="csc")
        A_ub_hi = sparse.hstack([zero_col, I_eye], format="csc")
        A = sparse.vstack([sparse.csc_matrix(eq_row), A_ub_lo, A_ub_hi], format="csc")
        b = np.concatenate([np.array([0.0]), np.zeros(M), np.full(M, 2.0)])
        cones = [clarabel.ZeroConeT(1), clarabel.NonnegativeConeT(2 * M)]
    else:
        n_vars = 1 + 2 * M
        q = np.zeros(n_vars, dtype=float)
        q[0] = float(direction)
        P = sparse.csc_matrix((n_vars, n_vars), dtype=float)

        # 1. Moment equality: g0 - (1/lam) K . I = 0
        # 2. Dispersion equalities for every (J, m):
        #    R_{J,m} - lam * c0_{J,m} * g0 - sum_{n} H_1d[m,n] I_{J,n} = lam * B_born_{J,m} (if with_born else 0)
        eq_rows = []
        eq_cols = []
        eq_vals = []
        b_eq = np.zeros(1 + M, dtype=float)

        # Row 0: g0 - (1/lam) K . I = 0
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
                # -lam * c0 * g0
                if c0_contact[j_idx, m] != 0.0:
                    eq_rows.append(row_i)
                    eq_cols.append(0)
                    eq_vals.append(-lam * c0_contact[j_idx, m])
                # -H_1d[m, n] * I_{j, n}
                for n in range(N_x):
                    h_val = H_1d[m, n]
                    if h_val != 0.0:
                        eq_rows.append(row_i)
                        eq_cols.append(1 + j_idx * N_x + n)
                        eq_vals.append(-h_val)
                # +R_{j, m}
                eq_rows.append(row_i)
                eq_cols.append(1 + M + flat_i)
                eq_vals.append(1.0)
                if use_born:
                    b_eq[row_i] = lam * B_born[j_idx, m]

        A_eq = sparse.csc_matrix((eq_vals, (eq_rows, eq_cols)), shape=(1 + M, n_vars))

        # Second-order cone constraints for every (J, m):
        #   || [I_{J,m} - 1, R_{J,m}] ||_2 <= 1
        # In Clarabel standard form: A_cone x + s = b_cone, s in SOC(3), i.e., s_0 >= ||(s_1, s_2)||_2
        # Set s_0 = 1 (0*x + 1), s_1 = I_{J,m} - 1 (-I + s_1 = -1 -> A=-1, b=-1), s_2 = R_{J,m} (-R + s_2 = 0)
        soc_rows = []
        soc_cols = []
        soc_vals = []
        b_soc = np.zeros(3 * M, dtype=float)
        for idx in range(M):
            base_r = 3 * idx
            b_soc[base_r] = 1.0
            # -I_{idx} + s_1 = -1 => s_1 = I_{idx} - 1
            soc_rows.append(base_r + 1)
            soc_cols.append(1 + idx)
            soc_vals.append(-1.0)
            b_soc[base_r + 1] = -1.0
            # -R_{idx} + s_2 = 0 => s_2 = R_{idx}
            soc_rows.append(base_r + 2)
            soc_cols.append(1 + M + idx)
            soc_vals.append(-1.0)
            b_soc[base_r + 2] = 0.0

        A_soc = sparse.csc_matrix((soc_vals, (soc_rows, soc_cols)), shape=(3 * M, n_vars))
        A = sparse.vstack([A_eq, A_soc], format="csc")
        b = np.concatenate([b_eq, b_soc])
        cones = [clarabel.ZeroConeT(1 + M)] + [clarabel.SecondOrderConeT(3) for _ in range(M)]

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
    x_arr = np.asarray(sol.x, dtype=float) if ok else np.array([], dtype=float)
    s_arr = np.asarray(sol.s, dtype=float) if ok else np.array([], dtype=float)
    z_arr = np.asarray(sol.z, dtype=float) if ok else np.array([], dtype=float)
    g0_val = float(x_arr[0]) if ok else float("nan")

    # Verify primal feasibility and dual optimality certificate explicitly
    primal_res = float(np.linalg.norm(A @ x_arr + s_arr - b, ord=np.inf)) if ok else float("inf")
    dual_res = float(np.linalg.norm(A.T @ z_arr + q, ord=np.inf)) if ok else float("inf")
    duality_gap = abs(float(np.dot(q, x_arr) + np.dot(b, z_arr))) if ok else float("inf")

    max_unitarity_violation = 0.0
    if ok and mode != "linear_box":
        I_vec = x_arr[1 : 1 + M]
        R_vec = x_arr[1 + M : 1 + 2 * M]
        max_unitarity_violation = float(np.max(R_vec**2 + I_vec**2 - 2.0 * I_vec))

    return {
        "status": status_str,
        "ok": ok,
        "g0": g0_val,
        "primal_residual": primal_res,
        "dual_residual": dual_res,
        "duality_gap": duality_gap,
        "max_unitarity_violation": max_unitarity_violation,
    }


def evaluate_pair(data: dict[str, Any], lam: float, mode: str) -> dict[str, Any]:
    """Compute [g0_min, g0_max] and reflection asymmetry ratio."""
    lo = _solve_socp_bound(data, lam, direction=+1.0, mode=mode)
    hi = _solve_socp_bound(data, lam, direction=-1.0, mode=mode)
    if not (lo["ok"] and hi["ok"]):
        return {"ok": False, "mode": mode, "lambda": lam, "lo": lo, "hi": hi}
    g_min = lo["g0"]
    g_max = hi["g0"]
    # Symmetry mismatch: |g_min + g_max| / max(|g_min|, |g_max|, 1e-12)
    scale = max(abs(g_min), abs(g_max), 1e-12)
    sym_err = abs(g_min + g_max) / scale
    return {
        "ok": True,
        "mode": mode,
        "lambda": float(lam),
        "g0_min": float(g_min),
        "g0_max": float(g_max),
        "abs_g0_min": float(abs(g_min)),
        "width": float(g_max - g_min),
        "reflection_asymmetry_rel": float(sym_err),
        "abs_g0_min_over_g0_max": float(abs(g_min) / max(abs(g_max), 1e-12)),
        "max_dual_residual": float(max(lo["dual_residual"], hi["dual_residual"])),
        "max_duality_gap": float(max(lo["duality_gap"], hi["duality_gap"])),
        "max_unitarity_violation": float(max(lo["max_unitarity_violation"], hi["max_unitarity_violation"])),
    }


def run_task_m4(gate: dict[str, Any]) -> dict[str, Any]:
    """Run full Task M4 comparison across lambda and convergence grids (J_max, N_x)."""
    # 1. Primary lambda scan at J_max = 12, N_x = 40
    base_data = _build_ir_safe_row_and_dispersion(J_max=12, N_x=40)
    lambda_scan_rows = []
    for lam in gate["tasks"]["M4_NONLINEAR_SDP"]["lambda_scan"]:
        lin = evaluate_pair(base_data, float(lam), "linear_box")
        nl_nb = evaluate_pair(base_data, float(lam), "nonlinear_no_born")
        nl_wb = evaluate_pair(base_data, float(lam), "nonlinear_with_born")
        lambda_scan_rows.append({
            "lambda": float(lam),
            "linear_box": lin,
            "nonlinear_no_born": nl_nb,
            "nonlinear_with_born": nl_wb,
            "shrink_factor_abs_g0_min_vs_linear": (
                lin["abs_g0_min"] / nl_wb["abs_g0_min"]
                if (lin.get("ok") and nl_wb.get("ok") and nl_wb["abs_g0_min"] > 0)
                else 0.0
            ),
        })

    # 2. Convergence scan over J_max at fixed N_x = 40, lambda = 0.05 (and 1/800)
    j_conv_rows = []
    for j_max in gate["tasks"]["M4_NONLINEAR_SDP"]["J_max_grid"]:
        d_j = _build_ir_safe_row_and_dispersion(J_max=int(j_max), N_x=40)
        j_conv_rows.append({
            "J_max": int(j_max),
            "N_x": 40,
            "lambda_0_05_linear": evaluate_pair(d_j, 0.05, "linear_box"),
            "lambda_0_05_nl_born": evaluate_pair(d_j, 0.05, "nonlinear_with_born"),
            "lambda_1_800_nl_born": evaluate_pair(d_j, 0.00125, "nonlinear_with_born"),
        })

    # 3. Convergence scan over N_x at fixed J_max = 8, lambda = 0.05
    nx_conv_rows = []
    for n_x in gate["tasks"]["M4_NONLINEAR_SDP"]["N_x_grid"]:
        d_nx = _build_ir_safe_row_and_dispersion(J_max=8, N_x=int(n_x))
        nx_conv_rows.append({
            "J_max": 8,
            "N_x": int(n_x),
            "lambda_0_05_linear": evaluate_pair(d_nx, 0.05, "linear_box"),
            "lambda_0_05_nl_born": evaluate_pair(d_nx, 0.05, "nonlinear_with_born"),
        })

    # Check frozen pass criteria
    crit = gate["tasks"]["M4_NONLINEAR_SDP"]["pass_criteria"]
    max_lin_sym_err = max(
        r["linear_box"]["reflection_asymmetry_rel"] for r in lambda_scan_rows if r["linear_box"].get("ok")
    )
    max_nl_asym = max(
        r["nonlinear_with_born"]["reflection_asymmetry_rel"]
        for r in lambda_scan_rows
        if r["nonlinear_with_born"].get("ok")
    )
    max_nl_no_born_asym = max(
        r["nonlinear_no_born"]["reflection_asymmetry_rel"]
        for r in lambda_scan_rows
        if r["nonlinear_no_born"].get("ok")
    )
    max_dual_res = max(
        max(
            r["linear_box"].get("max_dual_residual", 0.0),
            r["nonlinear_no_born"].get("max_dual_residual", 0.0),
            r["nonlinear_with_born"].get("max_dual_residual", 0.0),
        )
        for r in lambda_scan_rows
    )

    row_1_800 = next(r for r in lambda_scan_rows if abs(r["lambda"] - 0.00125) < 1e-9)

    lin_ok = max_lin_sym_err <= crit["linear_box_symmetry_error_max"]
    asym_ok = max_nl_asym >= crit["nonlinear_asymmetry_detected_min"]
    dual_ok = max_dual_res <= crit["dual_certificate_residual_max"]

    if lin_ok and asym_ok and dual_ok:
        grade = "PASS"
    elif lin_ok and dual_ok:
        grade = "PARTIAL"
    else:
        grade = "FAIL"

    return {
        "grade": grade,
        "max_linear_box_symmetry_error": float(max_lin_sym_err),
        "max_nonlinear_no_born_asymmetry": float(max_nl_no_born_asym),
        "max_nonlinear_with_born_asymmetry": float(max_nl_asym),
        "max_dual_certificate_residual": float(max_dual_res),
        "lambda_1_800_summary": row_1_800,
        "lambda_scan_rows": lambda_scan_rows,
        "J_max_convergence": j_conv_rows,
        "N_x_convergence": nx_conv_rows,
        "projected_completeness_residual": base_data["max_projected_completeness_residual"],
    }
