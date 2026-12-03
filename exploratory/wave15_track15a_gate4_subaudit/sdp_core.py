"""Shared Clarabel formulations for probe 2 (own code; nothing from the audited folder).

Primal variables x = [rho (n scalar states), u, v, w (m PSD blocks)], with
  sum_i rho_i M_sc[i] + sum_j (u_j M_0p[j] + v_j M_4p[j] + w_j M_04[j]) = b,
  rho >= 0, [[u_j, w_j], [w_j, v_j]] PSD  <=>  (u+v, u-v, 2w) in SOC(3),
which is main's own convention (solve_islands_and_spectra.py: SOC(u+v, [u-v, 2r])).
"""
import clarabel
import numpy as np
from scipy.sparse import coo_matrix, csc_matrix, hstack, identity, vstack


def load(path):
    d = np.load(path)
    return {k: d[k] for k in d.files}


def equality_matrix(sys_, use_blocks=True):
    parts = [sys_["M_sc_s"].T]
    if use_blocks:
        parts += [sys_["M_0p_s"].T, sys_["M_4p_s"].T, sys_["M_04_s"].T]
    return np.hstack(parts)


def _cone_rows(n, m, tau_col=None):
    """Rows s = -A z for rho >= 0 (or rho - tau >= 0) and block SOCs."""
    rows, cols, vals = [], [], []
    for i in range(n):
        rows.append(i); cols.append(i); vals.append(-1.0)
        if tau_col is not None:
            rows.append(i); cols.append(tau_col); vals.append(1.0)
    for j in range(m):
        r0 = n + 3 * j
        u, v, w = n + j, n + m + j, n + 2 * m + j
        rows += [r0, r0, r0 + 1, r0 + 1, r0 + 2]
        cols += [u, v, u, v, w]
        vals += [-1.0, -1.0, -1.0, 1.0, -2.0]
        if tau_col is not None:
            rows += [r0]; cols += [tau_col]; vals += [2.0]
    return rows, cols, vals


def _settings(max_iter=400):
    s = clarabel.DefaultSettings()
    s.verbose = False
    s.max_threads = 2
    s.max_iter = max_iter
    return s


def phase1_distance(sys_, b, use_blocks=True):
    """min ||E x - b||_2 over the cone: variables [x (N), t, r (neq)]."""
    E = equality_matrix(sys_, use_blocks)
    neq, N = E.shape
    n = sys_["M_sc_s"].shape[0]
    m = sys_["M_0p_s"].shape[0] if use_blocks else 0
    nz = N + 1 + neq
    t_col = N
    # equality: E x - r = b
    A_eq = hstack([csc_matrix(E), csc_matrix((neq, 1)), -identity(neq, format="csc")], format="csc")
    rows, cols, vals = _cone_rows(n, m)
    nrows = n + 3 * m
    A_cone = coo_matrix((vals, (rows, cols)), shape=(nrows, nz)).tocsc()
    # SOC (t, r): s = (t, r) -> A = -I on those columns
    soc_rows = [0] + list(range(1, neq + 1))
    soc_cols = [t_col] + list(range(N + 1, N + 1 + neq))
    A_soc = coo_matrix(([-1.0] * (neq + 1), (soc_rows, soc_cols)), shape=(neq + 1, nz)).tocsc()
    A = vstack([A_eq, A_cone, A_soc], format="csc")
    rhs = np.r_[b, np.zeros(nrows), np.zeros(neq + 1)]
    cones = [clarabel.ZeroConeT(neq), clarabel.NonnegativeConeT(n)]
    cones += [clarabel.SecondOrderConeT(3) for _ in range(m)]
    cones += [clarabel.SecondOrderConeT(neq + 1)]
    q = np.zeros(nz); q[t_col] = 1.0
    sol = clarabel.DefaultSolver(csc_matrix((nz, nz)), q, A, rhs, cones, _settings()).solve()
    x = np.array(sol.x)
    return {"status": str(sol.status), "distance": float(x[t_col]),
            "residual_check": float(np.linalg.norm(E @ x[:N] - b)), "b_norm": float(np.linalg.norm(b)),
            "x": x[:N]}


def max_margin(sys_, b, use_blocks=True, cap=1.0):
    """max tau s.t. E x = b, rho - tau >= 0, block - tau I PSD, tau <= cap."""
    E = equality_matrix(sys_, use_blocks)
    neq, N = E.shape
    n = sys_["M_sc_s"].shape[0]
    m = sys_["M_0p_s"].shape[0] if use_blocks else 0
    nz = N + 1
    tau = N
    A_eq = hstack([csc_matrix(E), csc_matrix((neq, 1))], format="csc")
    rows, cols, vals = _cone_rows(n, m, tau_col=tau)
    nrows = n + 3 * m
    A_cone = coo_matrix((vals, (rows, cols)), shape=(nrows, nz)).tocsc()
    A_cap = coo_matrix(([1.0], ([0], [tau])), shape=(1, nz)).tocsc()
    A = vstack([A_eq, A_cone, A_cap], format="csc")
    rhs = np.r_[b, np.zeros(nrows), cap]
    cones = [clarabel.ZeroConeT(neq), clarabel.NonnegativeConeT(n)]
    cones += [clarabel.SecondOrderConeT(3) for _ in range(m)]
    cones += [clarabel.NonnegativeConeT(1)]
    q = np.zeros(nz); q[tau] = -1.0
    sol = clarabel.DefaultSolver(csc_matrix((nz, nz)), q, A, rhs, cones, _settings()).solve()
    x = np.array(sol.x)
    return {"status": str(sol.status), "tau": float(x[tau]) if len(x) else float("nan"),
            "x": x[:N] if len(x) else None, "residual": float(np.linalg.norm(E @ x[:N] - b)) if len(x) else None}
