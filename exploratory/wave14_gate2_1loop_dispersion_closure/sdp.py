"""Joint feasibility in scalar and 2x2 PSD blocks, with a signed separation test."""

import clarabel
import numpy as np
from scipy import sparse


def settings():
    opts = clarabel.DefaultSettings()
    opts.verbose = False
    opts.max_threads = 2
    opts.max_iter = 150
    opts.tol_feas = 1e-10
    opts.tol_gap_abs = 1e-10
    opts.tol_gap_rel = 1e-10
    return opts


def solve(nn, psd, rhs, caps=None, primal=False):
    """Minimize ||Ax-b||_infinity in a equilibrated row basis without dropping any constraints.

    Each PSD block is parameterized by (p+q,p-q,2r) in a Lorentz cone.
    Each optional cap constrains the matrix cap*I - X in the same PSD cone.
    """
    ns, nb, dim = len(nn), len(psd), len(rhs)
    p, q, r = psd.transpose(1, 0, 2)
    mat = np.column_stack([nn.T, ((p+q)/2).T, ((p-q)/2).T, (r/2).T])
    norms = np.linalg.norm(mat, axis=0)
    scale = np.divide(1, norms, out=np.ones_like(norms), where=norms>0)
    # All three coordinates in each Lorentz block use the same scale.
    scale[ns:] = np.tile(scale[ns:ns+nb], 3)
    if caps is not None:
        finite = np.isfinite(caps)
        scale[:ns][finite[:ns]] = caps[:ns][finite[:ns]]
        scale[ns:][np.tile(finite[ns:], 3)] = np.tile(caps[ns:][finite[ns:]], 3)
    scaled = mat*scale
    row_scale = 1 / np.maximum(np.max(np.abs(mat), axis=1), np.abs(rhs))
    white = scaled * row_scale[:, None]
    b = rhs * row_scale

    n = mat.shape[1] + 1
    eq = sparse.csc_matrix(np.column_stack((white, -np.ones(dim))))
    neg_eq = sparse.csc_matrix(np.column_stack((-white, -np.ones(dim))))
    cones = [clarabel.NonnegativeConeT(2*dim+ns)]
    rr = [np.arange(ns)]
    cc = [np.arange(ns)]
    values = [-np.ones(ns)]
    limits = [np.zeros(ns)]
    row = ns
    if caps is not None:
        capidx = np.flatnonzero(np.isfinite(caps[:ns]))
        rr.append(row+np.arange(len(capidx)))
        cc.append(capidx)
        values.append(np.ones(len(capidx)))
        limits.append(np.full(len(capidx), 1.))
        row += len(capidx)
        if len(capidx):
            cones.append(clarabel.NonnegativeConeT(len(capidx)))
    entries = np.column_stack([ns+np.arange(nb)+k*nb for k in range(3)])
    for idx, sign in ((np.arange(nb), -1.), (np.flatnonzero(np.isfinite(caps[ns:])) if caps is not None else [], 1.)):
        count = len(idx)
        rr.append(row+np.arange(3*count))
        cc.append(entries[np.asarray(idx,dtype=int)].ravel())
        values.append(np.full(3*count, sign))
        limits.append(np.tile([2. if sign > 0 else 0., 0., 0.], count))
        row += 3*count
        cones.extend(clarabel.SecondOrderConeT(3) for _ in range(count))
    inequalities = sparse.csc_matrix((np.concatenate(values), (np.concatenate(rr), np.concatenate(cc))),
                                     shape=(row, n))
    problem = sparse.vstack([eq, neg_eq, inequalities], format="csc")
    obj = np.zeros(n)
    obj[-1] = 1.
    sol = clarabel.DefaultSolver(sparse.csc_matrix((n,n)), obj, problem,
                                 np.r_[b, -b, *limits], cones, settings()).solve()
    z = np.asarray(sol.z)
    y = row_scale * (z[:dim]-z[dim:2*dim])
    x = np.asarray(sol.x[:-1])*scale
    a, d, c = x[ns:].reshape(3, nb)
    achieved = mat @ x
    result = dict(status=str(sol.status), iterations=sol.iterations,
                  phase1=float(sol.obj_val), primal_residual=sol.r_prim, dual_residual=sol.r_dual,
                  equality_error=float(np.max(np.abs(achieved-rhs))),
                  min_scalar=float(np.min(x[:ns])),
                  min_block_eigenvalue=float(np.min((a-np.hypot(d,c))/2)),
                  scaled_equality_error=float(np.max(np.abs(achieved-rhs)*row_scale)))
    if caps is not None:
        result["max_cap_overshoot"] = float(max(np.max(x[:ns]-caps[:ns]),
                                                np.max((a+np.hypot(d,c))/2-caps[ns:])))
    return result, y, x if primal else None
