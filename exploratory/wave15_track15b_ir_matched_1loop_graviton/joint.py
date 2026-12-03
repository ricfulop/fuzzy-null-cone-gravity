"""Capped joint scalar/PSD moment solver and physical partial-wave norm."""

import clarabel
import numpy as np
from scipy import sparse


def solve(nn, psd, cn, cp, source, wilson, wave=None, limit=None, phase=True):
    """Solve all moment rows together, with the 2x2 PSD slacks represented by SOCs."""
    ns, nb, nw = len(nn), len(psd), wilson.shape[1]
    p, q, c = psd.transpose(1, 0, 2)
    physical = np.column_stack((nn.T, ((p+q)/2).T, ((p-q)/2).T, (c/2).T, -wilson))
    norm = np.linalg.norm(physical, axis=0)
    sblock = np.where(np.isfinite(cp), cp, 1/np.maximum(norm[ns:ns+nb], 1e-30))
    units = np.r_[cn, np.tile(sblock, 3), 1/np.maximum(norm[-nw:], 1e-30) if nw else []]
    scaled = physical*units
    row_norm = np.maximum(np.linalg.norm(scaled, axis=1), np.abs(source))
    initial = scaled / row_norm[:, None]
    eigen, rotation = np.linalg.eigh(initial @ initial.T)
    # An invertible floor keeps every row when a tight diamond nearly
    # degenerates the moment basis.
    transform = (rotation.T / np.sqrt(np.maximum(eigen, 1e-10))[:, None]) / row_norm
    a = transform @ scaled
    b = transform @ source
    n = len(units) + int(phase)
    m = len(b)
    if phase:
        equal = sparse.csc_matrix(np.block([[a, -np.ones((m, 1))],
                                            [-a, -np.ones((m, 1))]]))
        rhs = [b, -b]
        cones = [clarabel.NonnegativeConeT(2*m+2*ns)]
    else:
        equal = sparse.csc_matrix(a)
        rhs = [b]
        cones = [clarabel.ZeroConeT(m), clarabel.NonnegativeConeT(2*ns)]
    indexes = np.arange(ns)
    rows, cols, entries = [np.arange(2*ns)], [np.tile(indexes, 2)], [np.repeat([-1., 1.], ns)]
    rhs.append(np.r_[np.zeros(ns), np.ones(ns)])
    offset = 2*ns
    block_index = ns + np.arange(nb)[:, None] + np.arange(3)*nb
    for selection, sign in ((np.arange(nb), -1.), (np.flatnonzero(np.isfinite(cp)), 1.)):
        count = len(selection)
        rows.append(offset + np.arange(3*count))
        cols.append(block_index[selection].ravel())
        entries.append(np.full(3*count, sign))
        offset += 3*count
        rhs.append(np.tile([2. if sign > 0 else 0., 0., 0.], count))
        cones.extend(clarabel.SecondOrderConeT(3) for _ in selection)
    blocks = [equal, sparse.csc_matrix((np.concatenate(entries),
              (np.concatenate(rows), np.concatenate(cols))), shape=(offset, n))]
    if wave is not None:
        bound = np.zeros((1+len(wave), n))
        bound[1:, len(units)-nw:len(units)] = -wave*units[-nw:]
        blocks.append(sparse.csc_matrix(bound))
        rhs.append(np.r_[limit, np.zeros(len(wave))])
        cones.append(clarabel.SecondOrderConeT(len(wave)+1))
    obj = np.zeros(n)
    if phase:
        obj[-1] = 1.
    opts = clarabel.DefaultSettings()
    opts.verbose = False
    opts.max_threads = 2
    opts.max_iter = 110
    opts.tol_feas = 3e-10
    opts.tol_gap_abs = 3e-10
    opts.tol_gap_rel = 3e-10
    solver = clarabel.DefaultSolver(sparse.csc_matrix((n,n)), obj,
        sparse.vstack(blocks, format="csc"), np.concatenate(rhs), cones, opts)
    sol = solver.solve()
    x = np.asarray(sol.x[:len(units)])*units
    t, d, off = x[ns:ns+3*nb].reshape(3, nb)
    work = dict(status=str(sol.status), iterations=sol.iterations,
                phase=float(sol.obj_val) if phase else None, r_prim=sol.r_prim, r_dual=sol.r_dual)
    if np.all(np.isfinite(x)):
        mismatch = physical@x-source
        norm_cd = np.hypot(d, off)
        work.update(absolute_residual=float(np.max(np.abs(mismatch))),
                    whitened_residual=float(np.max(np.abs(transform @ mismatch))),
                    min_psd=float(np.min((t-norm_cd)/2)),
                    min_scalar=float(np.min(x[:ns])),
                    min_cap_psd=float(np.min(cp-(t+norm_cd)/2)),
                    min_cap_scalar=float(np.min(cn-x[:ns])))
    return work, x
