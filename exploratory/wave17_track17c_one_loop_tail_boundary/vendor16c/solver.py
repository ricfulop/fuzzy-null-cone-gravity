# Source: ea6b3ae:exploratory/wave15_audit_x15b_one_loop/solver.py (adapted below).

"""Joint second-order cone solver inherited from Audit X15B (Clarabel).

Joint model: scalar rays 0 <= x_i <= c_i, 2x2 blocks [[a,w],[w,b]] >= 0 and (capped)
c I - [[a,w],[w,b]] >= 0, free Wilson coefficients g, shared moment equalities
    sum x_i n_i + sum (a eq + b opp + w off) - C g = source.
"""

from __future__ import annotations

import numpy as np
from scipy import sparse

import clarabel


def joint(nn, psd, cn, cp, source, contacts, wave=None, wave_limit=None, phase=True,
          max_iter=200, tol=1e-10, wave_offset=None, objective=None):
    ns, nb, nw = len(nn), len(psd), contacts.shape[1]
    capped = np.isfinite(cp)
    # variable scaling: scalars and capped blocks by their caps, tail blocks/Wilson by column norm
    eq, op, off = psd[:, 0, :], psd[:, 1, :], psd[:, 2, :]
    blk_norm = np.maximum(np.linalg.norm(eq, axis=1) + np.linalg.norm(op, axis=1) + np.linalg.norm(off, axis=1), 1e-300)
    sb = np.where(capped, cp, 1.0 / blk_norm)
    sg = 1.0 / np.maximum(np.linalg.norm(contacts, axis=0), 1e-300)
    M = np.column_stack([nn.T * cn, eq.T * sb, op.T * sb, off.T * sb, -contacts * sg])
    rn = np.maximum(np.linalg.norm(M, axis=1), np.abs(source))
    M0 = M / rn[:, None]
    b0 = source / rn
    lam, U = np.linalg.eigh(M0 @ M0.T)
    T = U.T / np.sqrt(np.maximum(lam, 1e-12))[:, None]
    A = T @ M0
    b = T @ b0
    m = len(b)
    nvar = ns + 3 * nb + nw + int(phase)
    blocks, rhs, cones = [], [], []
    if phase:
        tcol = np.ones((m, 1))
        blocks.append(sparse.csc_matrix(np.hstack([A, np.zeros((m, nvar - A.shape[1] - 1)), -tcol])))
        rhs.append(b)
        blocks.append(sparse.csc_matrix(np.hstack([-A, np.zeros((m, nvar - A.shape[1] - 1)), -tcol])))
        rhs.append(-b)
        cones.append(clarabel.NonnegativeConeT(2 * m))
    else:
        blocks.append(sparse.csc_matrix(np.hstack([A, np.zeros((m, nvar - A.shape[1]))])))
        rhs.append(b)
        cones.append(clarabel.ZeroConeT(m))
    # scalar boxes
    idx = np.arange(ns)
    blocks.append(sparse.csc_matrix((np.r_[-np.ones(ns), np.ones(ns)], (np.r_[idx, ns + idx], np.r_[idx, idx])),
                                    shape=(2 * ns, nvar)))
    rhs.append(np.r_[np.zeros(ns), np.ones(ns)])
    cones.append(clarabel.NonnegativeConeT(2 * ns))
    ia, ib, iw = ns + np.arange(nb), ns + nb + np.arange(nb), ns + 2 * nb + np.arange(nb)
    # PSD: (a+b, a-b, 2w) in SOC  -> s = -G z with rows [-(a+b), -(a-b), -2w]
    r0 = 3 * np.arange(nb)
    rows = np.r_[r0, r0, r0 + 1, r0 + 1, r0 + 2]
    cols = np.r_[ia, ib, ia, ib, iw]
    vals = np.r_[-np.ones(nb), -np.ones(nb), -np.ones(nb), np.ones(nb), -2 * np.ones(nb)]
    blocks.append(sparse.csc_matrix((vals, (rows, cols)), shape=(3 * nb, nvar)))
    rhs.append(np.zeros(3 * nb))
    cones += [clarabel.SecondOrderConeT(3)] * nb
    # caps (scaled units: cap = 1): (2 - a - b, a - b, 2w) in SOC
    ci = np.flatnonzero(capped)
    k = len(ci)
    r0 = 3 * np.arange(k)
    rows = np.r_[r0, r0, r0 + 1, r0 + 1, r0 + 2]
    cols = np.r_[ia[ci], ib[ci], ia[ci], ib[ci], iw[ci]]
    vals = np.r_[np.ones(k), np.ones(k), -np.ones(k), np.ones(k), -2 * np.ones(k)]
    blocks.append(sparse.csc_matrix((vals, (rows, cols)), shape=(3 * k, nvar)))
    rhs.append(np.tile([2.0, 0.0, 0.0], k))
    cones += [clarabel.SecondOrderConeT(3)] * k
    if wave is not None:
        W = np.zeros((1 + len(wave), nvar))
        W[1:, ns + 3 * nb:ns + 3 * nb + nw] = -wave * sg
        blocks.append(sparse.csc_matrix(W))
        rhs.append(np.r_[wave_limit, np.zeros(len(wave)) if wave_offset is None else wave_offset])
        cones.append(clarabel.SecondOrderConeT(len(wave) + 1))
    q = np.zeros(nvar)
    if phase:
        q[-1] = 1.0
    elif objective is not None:
        q[ns + 3 * nb:] = objective * sg
    st = clarabel.DefaultSettings()
    st.verbose = False
    st.max_threads = 2
    st.max_iter = max_iter
    st.tol_feas = tol
    st.tol_gap_abs = tol
    st.tol_gap_rel = tol
    solver = clarabel.DefaultSolver(sparse.csc_matrix((nvar, nvar)), q, sparse.vstack(blocks, format="csc"),
                                    np.concatenate(rhs), cones, st)
    sol = solver.solve()
    z = np.asarray(sol.x)
    scale = np.r_[cn, sb, sb, sb, sg]
    x = z[: ns + 3 * nb + nw] * scale
    info = dict(status=str(sol.status), iterations=int(sol.iterations),
                phase=float(z[-1]) if phase else None)
    if np.all(np.isfinite(x)):
        Mphys = np.column_stack([nn.T, eq.T, op.T, off.T, -contacts])
        res = Mphys @ x - source
        info["abs_residual"] = float(np.max(np.abs(res)))
        info["whitened_residual"] = float(np.max(np.abs(T @ (res / rn))))
        g = x[ns + 3 * nb:]
        info["wilson"] = [float(v) for v in g]
        if wave is not None:
            off = 0.0 if wave_offset is None else wave_offset
            info["wave_norm"] = float(np.linalg.norm(wave @ g + off))
    if not phase:
        info["row_dual"] = T.T @ np.asarray(sol.z[:m]) / rn
    return info, x
