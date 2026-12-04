"""Exact-rational feasibility certificate for the complete-spin Gate 2 joint system.

The binary64 system (matrix, right-hand side, caps) is converted entry by entry
with Fraction.from_float.  A Clarabel phase-I point is cleaned onto the cone
(scalars into [0, cap], 2x2 blocks into 0 <= X <= cap I with a small interior
shrink), a well-conditioned basis of strictly interior scalar columns plus the
free Wilson columns is selected by pivoted QR, and the basic values are solved
exactly so that every one of the 38 equalities holds with zero residual.  The
point is feasible iff every basic scalar lands in [0, cap] and every block
passes the exact PSD and cap tests; all checks below are in exact arithmetic.
"""

from fractions import Fraction as F

import numpy as np
from scipy.linalg import qr

import g2_joint as G
from g2_kernels import Q0 as K_Q0


def fsolve_exact(M, b):
    """Gauss-Jordan elimination over the rationals; M is a list of lists of Fractions."""
    n = len(M)
    aug = [row[:] + [bi] for row, bi in zip(M, b)]
    for i in range(n):
        piv = max(range(i, n), key=lambda r: abs(aug[r][i]))
        if aug[piv][i] == 0:
            raise ZeroDivisionError("singular basis")
        aug[i], aug[piv] = aug[piv], aug[i]
        inv = 1 / aug[i][i]
        aug[i] = [v * inv for v in aug[i]]
        for r in range(n):
            if r != i and aug[r][i] != 0:
                f = aug[r][i]
                aug[r] = [a - f * c for a, c in zip(aug[r], aug[i])]
    return [row[-1] for row in aug]


def certify(fac, jcut, shrink=1e-6, interior=0.02, n_lin=200, q0=None, verbose=True, prule="dense",
            extra_spins=(), free=("g0", "g2"), dressed=False):
    kw = {} if q0 is None else {"q0": q0}
    s = G.build(fac, jcut, n_lin=n_lin, prule=prule, extra_spins=extra_spins, free=free,
                dressed=dressed, **kw)
    rhs = sum(s["src"].values())
    res, xs, mat, scale, rs = G.phase1(s, rhs)
    ns, nb, nf = len(s["nn"]), len(s["psd"]), s["V"].shape[1]
    cs, cb = s["caps_sc"], s["caps_bl"]
    x = xs.copy()
    # clean scalars
    x[:ns] = np.clip(x[:ns], 0, cs)
    # clean blocks: eigen-clip into [eps, cap - eps]
    a, d, c = x[ns:ns + nb], x[ns + nb:ns + 2 * nb], x[ns + 2 * nb:ns + 3 * nb]
    X11, X22, X12 = (a + d) / 2, (a - d) / 2, c / 2
    for k in range(nb):
        Mk = np.array([[X11[k], X12[k]], [X12[k], X22[k]]])
        ev, U = np.linalg.eigh(Mk)
        top = cb[k] if np.isfinite(cb[k]) else np.inf
        lo = shrink * (min(top, 1.0) if np.isfinite(top) else 1.0) * 1e-6
        ev = np.clip(ev, lo, (top * (1 - shrink)) if np.isfinite(top) else np.inf)
        Mk = (U * ev) @ U.T
        X11[k], X22[k], X12[k] = Mk[0, 0], Mk[1, 1], Mk[0, 1] * (1 - shrink)
    x[ns:ns + nb], x[ns + nb:ns + 2 * nb], x[ns + 2 * nb:ns + 3 * nb] = X11 + X22, X11 - X22, 2 * X12
    # basis: free columns forced, then interior scalars chosen by pivoted QR on the row-scaled matrix
    dim = mat.shape[0]
    frac = x[:ns] / cs
    cand_sc = np.flatnonzero((frac > interior) & (frac < 1 - interior))
    move_sc = np.minimum(frac[cand_sc], 1 - frac[cand_sc]) * cs[cand_sc]
    # off-diagonal block variables c = 2 X12 may move by the smaller of the PSD and cap slacks
    lam_lo = (X11 + X22) / 2 - np.hypot((X11 - X22) / 2, X12)
    lam_hi = (X11 + X22) / 2 + np.hypot((X11 - X22) / 2, X12)
    slack = np.where(np.isfinite(cb), np.minimum(lam_lo, cb - lam_hi), lam_lo)
    rel = np.where(np.isfinite(cb), slack / np.where(np.isfinite(cb), cb, 1.0), 1.0)
    cand_bl = np.flatnonzero((rel > interior) & (slack > 0))
    cand = np.r_[cand_sc, ns + 2 * nb + cand_bl]
    move = np.r_[move_sc, slack[cand_bl]]
    free_cols = list(range(ns + 3 * nb, ns + 3 * nb + nf))
    W = mat * rs[:, None]
    # project out the free columns before choosing pivots
    Qf, _ = np.linalg.qr(W[:, free_cols]) if nf else (np.zeros((dim, 0)), None)
    Wc = W[:, cand] * move[None, :]
    Wc = Wc - Qf @ (Qf.T @ Wc)
    _, Rq, piv = qr(Wc, pivoting=True, mode="economic")
    need = dim - nf
    if len(cand) < need:
        return dict(ok=False, reason=f"only {len(cand)} interior candidates for {need} basis slots", phase1=res)
    basis = free_cols + list(cand[piv[:need]])
    cond = float(np.linalg.cond(np.column_stack([W[:, free_cols], Wc[:, piv[:need]]])))
    # exact arithmetic
    Mx = [[F.from_float(float(v)) for v in row] for row in mat]
    bx = [F.from_float(float(v)) for v in rhs]
    xq = [F.from_float(float(v)) for v in x]
    nonbasis = [j for j in range(mat.shape[1]) if j not in set(basis)]
    r_exact = [bx[i] - sum((Mx[i][j] * xq[j] for j in nonbasis if xq[j] != 0), F(0)) for i in range(dim)]
    MB = [[Mx[i][j] for j in basis] for i in range(dim)]
    zB = fsolve_exact(MB, r_exact)
    for j, v in zip(basis, zB):
        xq[j] = v
    # exact checks
    resid = [sum((Mx[i][j] * xq[j] for j in range(mat.shape[1]) if xq[j] != 0), F(0)) - bx[i] for i in range(dim)]
    eq_ok = all(r == 0 for r in resid)
    capq = [F.from_float(float(v)) for v in cs]
    sc_ok = all(F(0) <= xq[j] <= capq[j] for j in range(ns))
    blk_ok = True
    worst_blk = None
    for k in range(nb):
        A_, D_, C_ = xq[ns + k], xq[ns + nb + k], xq[ns + 2 * nb + k]
        x11, x22, x12 = (A_ + D_) / 2, (A_ - D_) / 2, C_ / 2
        ok = x11 >= 0 and x22 >= 0 and x11 * x22 >= x12 * x12
        if np.isfinite(cb[k]):
            cap = F.from_float(float(cb[k]))
            ok = ok and cap - x11 >= 0 and cap - x22 >= 0 and (cap - x11) * (cap - x22) >= x12 * x12
        if not ok:
            blk_ok = False
            worst_blk = k
            break
    basic_frac = [float(xq[j] / capq[j]) for j in basis[nf:] if j < ns] or [float("nan")]
    out = dict(fac=fac, jcut=jcut, prule=prule, extra_spins=[min(extra_spins), max(extra_spins)] if extra_spins else [],
               free=list(free), dressed=dressed, q0=K_Q0 if q0 is None else q0, ok=bool(eq_ok and sc_ok and blk_ok), equalities_exact=eq_ok,
               scalars_in_caps=sc_ok, blocks_psd_and_capped=blk_ok, failing_block=worst_blk,
               basis_condition=cond, n_basic_scalar=sum(1 for j in basis[nf:] if j < ns),
               n_basic_offdiag=sum(1 for j in basis[nf:] if j >= ns),
               basic_cap_fraction_min=min(basic_frac), basic_cap_fraction_max=max(basic_frac),
               free_wilson_values={k: float(v) for k, v in zip(("g0", "g2", "g3", "g4"), zB[:nf])},
               phase1=res, n_scalar=ns, n_block=nb, n_rows=dim, max_spin=s["max_spin"], n_spins=s["n_spins"])
    if verbose:
        print(out, flush=True)
    return out
