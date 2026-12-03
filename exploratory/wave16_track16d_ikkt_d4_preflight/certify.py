"""Exact rational certification of bootstrap brackets (rounding-and-projection of an interior dual).

Primal:  y with E y = f (exact),  M_k(y) = sum_j y_j A_kj  PSD,  objective c . y.
1. Exact elimination  y = y0 + N t  (Fractions; N spans ker E).
2. Reduced blocks  B_k0 = M_k(y0),  B_kj = M_k(N_j).
3. Dual (lower bound):  max  c.y0 - sum_k <Z_k, B_k0>  s.t.  sum_k <Z_k, B_kj> = (N^T c)_j,  Z_k PSD.
   For any primal-feasible y:  c.y = c.y0 - sum<Z,B0> + sum_k <Z_k, M_k(y)>  >=  c.y0 - sum<Z,B0>.
   Upper bound: the same with c -> -c.
4. Solve numerically with Z_k = eps*I + W_k (W_k PSD) so Z is strictly interior, round W to dyadic
   rationals, restore the equalities exactly by a correction in span{B_kj}, and verify every Z_k is
   positive definite by an exact rational LDL^T.  The bound is then an exact rational number.
"""
from __future__ import annotations

import math
import time
from fractions import Fraction

import numpy as np
import scipy.sparse as sp

import clarabel

SQ2 = math.sqrt(2.0)


def rref_solve(E, f, nvar):
    """Exact particular solution and nullspace basis of E y = f (E: list of dict col->Fraction)."""
    rows = []
    for coeffs, rhs in zip(E, f):
        r = [Fraction(0)] * (nvar + 1)
        for j, v in coeffs.items():
            r[j] = Fraction(v)
        r[nvar] = Fraction(rhs)
        rows.append(r)
    piv_cols = []
    rix = 0
    for col in range(nvar):
        p = None
        for i in range(rix, len(rows)):
            if rows[i][col] != 0:
                p = i
                break
        if p is None:
            continue
        rows[rix], rows[p] = rows[p], rows[rix]
        pv = rows[rix][col]
        rows[rix] = [v / pv for v in rows[rix]]
        for i in range(len(rows)):
            if i != rix and rows[i][col] != 0:
                fac = rows[i][col]
                rows[i] = [a - fac * b for a, b in zip(rows[i], rows[rix])]
        piv_cols.append(col)
        rix += 1
        if rix == len(rows):
            break
    for i in range(rix, len(rows)):
        if rows[i][nvar] != 0:
            raise ValueError("inconsistent equality system")
    free = [c for c in range(nvar) if c not in piv_cols]
    y0 = [Fraction(0)] * nvar
    for i, c in enumerate(piv_cols):
        y0[c] = rows[i][nvar]
    N = []
    for fc in free:
        v = [Fraction(0)] * nvar
        v[fc] = Fraction(1)
        for i, c in enumerate(piv_cols):
            v[c] = -rows[i][fc]
        N.append(v)
    return y0, N, len(piv_cols)


def block_matrix(entries, n, y):
    """Evaluate a PSD block (entries dict (r,c)->(coeffs,const)) at exact vector y."""
    M = [[Fraction(0)] * n for _ in range(n)]
    for (r, c), (coeffs, const) in entries.items():
        v = Fraction(const)
        for j, a in coeffs.items():
            if y[j] != 0:
                v += a * y[j]
        M[r][c] = v
        M[c][r] = v
    return M


def block_linear(entries, n, d):
    M = [[Fraction(0)] * n for _ in range(n)]
    for (r, c), (coeffs, const) in entries.items():
        v = Fraction(0)
        for j, a in coeffs.items():
            if d[j] != 0:
                v += a * d[j]
        M[r][c] = v
        M[c][r] = v
    return M


def frob(A, B):
    return sum(a * b for ra, rb in zip(A, B) for a, b in zip(ra, rb))


def common_denominator(Z):
    d = 1
    for row in Z:
        for v in row:
            d = d * v.denominator // math.gcd(d, v.denominator)
    return d


def bareiss_leading_minors(Mi):
    """Leading principal minors of an integer matrix by fraction-free Bareiss elimination (no pivoting)."""
    n = len(Mi)
    A = [row[:] for row in Mi]
    minors = []
    prev = 1
    for k in range(n):
        piv = A[k][k]
        minors.append(piv)
        if piv == 0:
            return minors, False
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * piv - A[i][k] * A[k][j]) // prev
        prev = piv
    return minors, True


def ldl_check(Z):
    """Exact positive-definiteness test (Sylvester): all leading principal minors of D*Z are > 0."""
    D = common_denominator(Z)
    Mi = [[int(v * D) for v in row] for row in Z]
    minors, ok = bareiss_leading_minors(Mi)
    pd = ok and all(m > 0 for m in minors)
    # report the smallest normalised pivot det_k / det_{k-1} as a float diagnostic
    piv = []
    prev = 1
    for m in minors:
        piv.append(float(Fraction(m, prev * D)) if prev != 0 else 0.0)
        prev = m if m != 0 else 1
    return pd, min(piv) if piv else 0.0


def svec_idx(n):
    out = []
    for c in range(n):
        for r in range(c + 1):
            out.append((r, c))
    return out


def certify_bound(lp, objective, sense="min", eps=1e-9, settings=None, keep_tol=1e-9):
    t0 = time.process_time()
    nv = len(lp.var_names)
    E = [c for c, k in lp.eqs]
    f = [-k for c, k in lp.eqs]                    # sum c_j y_j + const = 0  ->  E y = -const
    y0, N, rank = rref_solve(E, f, nv)
    c = [Fraction(0)] * nv
    for j, v in objective.items():
        c[j] = Fraction(v)
    sgn = 1 if sense == "min" else -1
    cs = [sgn * v for v in c]
    d = [sum(cs[i] * Nj[i] for i in range(nv)) for Nj in N]       # (N^T c)_j
    # power-of-two preconditioning (exact): scale nullspace vectors and block rows/columns using a
    # numerical primal solution, so that the dual SDP is well conditioned.  Rigour is unaffected:
    # Z_k = D_k Zhat_k D_k exactly and <Z_k, B> = <Zhat_k, D_k B D_k>.
    prim = lp.solve(objective, sense)
    ystar = prim["x"]
    Nsc = []
    for Nj in N:
        mag = max(abs(float(v)) for v in Nj)
        e = -int(round(math.log2(mag))) if mag > 0 else 0
        Nsc.append([v * Fraction(2) ** e for v in Nj])
    N = Nsc
    d = [sum(cs[i] * Nj[i] for i in range(nv)) for Nj in N]
    blocks = []
    for name, n, entries in lp.psd:
        B0 = block_matrix(entries, n, y0)
        Bj = [block_linear(entries, n, Nj) for Nj in N]
        # numerical diagonal of the block at the primal optimum
        diagv = []
        for r in range(n):
            coeffs, const = entries[(r, r)]
            diagv.append(abs(float(const) + sum(float(a) * ystar[j] for j, a in coeffs.items())))
        Dk = []
        for v in diagv:
            e = -int(round(0.5 * math.log2(v))) if v > 0 else 0
            Dk.append(Fraction(2) ** e)

        def sc(Mm):
            return [[Mm[r][c2] * Dk[r] * Dk[c2] for c2 in range(n)] for r in range(n)]
        blocks.append((name, n, sc(B0), [sc(B) for B in Bj]))
    # ---------------- numerical interior dual in svec variables w_k (Z_k = eps_k I + W_k)
    def solve_dual(eps_list):
        nvar_dual = sum(n * (n + 1) // 2 for _, n, _, _ in blocks)
        q = np.zeros(nvar_dual)
        Aeq = np.zeros((len(N), nvar_dual))
        beq = np.array([float(dj) for dj in d])
        off = 0
        for kb, (name, n, B0, Bj) in enumerate(blocks):
            idx = svec_idx(n)
            for t, (r, cc) in enumerate(idx):
                s = 1.0 if r == cc else SQ2
                q[off + t] = s * float(B0[r][cc])                  # minimise sum <W, B0>
                for j in range(len(N)):
                    Aeq[j, off + t] = s * float(Bj[j][r][cc])
            for j in range(len(N)):
                beq[j] -= eps_list[kb] * sum(float(Bj[j][i][i]) for i in range(n))
            off += n * (n + 1) // 2
        Arows = [Aeq]
        brows = [beq]
        cones = [clarabel.ZeroConeT(len(N))]
        off = 0
        for (name, n, B0, Bj) in blocks:
            m = n * (n + 1) // 2
            blk = np.zeros((m, nvar_dual))
            blk[:, off:off + m] = -np.eye(m)
            Arows.append(blk)
            brows.append(np.zeros(m))
            cones.append(clarabel.PSDTriangleConeT(n))
            off += m
        A = sp.csc_matrix(np.vstack(Arows))
        b = np.concatenate(brows)
        st = clarabel.DefaultSettings()
        st.verbose = False
        st.max_iter = 500
        st.tol_gap_abs = 1e-12
        st.tol_gap_rel = 1e-12
        st.tol_feas = 1e-12
        if settings:
            for k, v in settings.items():
                setattr(st, k, v)
        sol = clarabel.DefaultSolver(sp.csc_matrix((nvar_dual, nvar_dual)), q, A, b, cones, st).solve()
        return np.array(sol.x), str(sol.status)

    w0, status0 = solve_dual([0.0] * len(blocks))
    # ---------------- facial reduction heuristic: drop rows whose dual diagonal vanishes.  Top-degree
    # moments of a truncated moment matrix are only bounded below, so the optimal dual has exact zero
    # rows there and no strictly interior dual exists on the full block.  A PSD matrix padded with zero
    # rows/columns is PSD, so certifying on the kept principal submatrix is rigorous.
    Z0s = []
    off = 0
    for (name, n, B0, Bj) in blocks:
        Zm = np.zeros((n, n))
        for t, (r, cc) in enumerate(svec_idx(n)):
            val = w0[off + t] / (1.0 if r == cc else SQ2)
            Zm[r, cc] = Zm[cc, r] = val
        Z0s.append(Zm)
        off += n * (n + 1) // 2
    gscale = max(max(float(np.max(np.diag(Zm))), 0.0) for Zm in Z0s)
    keeps = []
    for Zm in Z0s:
        keeps.append([r for r in range(Zm.shape[0]) if Zm[r, r] > keep_tol * gscale])
    rblocks = []
    for (name, n, B0, Bj), kp in zip(blocks, keeps):
        sub = lambda Mm: [[Mm[r][c2] for c2 in kp] for r in kp]
        rblocks.append((name, len(kp), sub(B0), [sub(B) for B in Bj]))
    active = [k for k, rb in enumerate(rblocks) if rb[1] > 0]
    blocks_full = blocks
    blocks = [rblocks[k] for k in active]
    eps_list = [eps * gscale] * len(blocks)
    w, status = solve_dual(eps_list)
    # ---------------- round and project exactly
    Zs = []
    off = 0
    for kb, (name, n, B0, Bj) in enumerate(blocks):
        idx = svec_idx(n)
        Z = [[Fraction(0)] * n for _ in range(n)]
        for t, (r, cc) in enumerate(idx):
            val = w[off + t] / (1.0 if r == cc else SQ2)
            fr = Fraction(int(round(val * 2 ** 52)), 2 ** 52) if np.isfinite(val) else Fraction(0)
            Z[r][cc] = fr
            Z[cc][r] = fr
        epsk = Fraction(eps_list[kb])
        for i in range(n):
            Z[i][i] += epsk
        Zs.append(Z)
        off += n * (n + 1) // 2
    sol_status = status0 + "/" + status
    resid = [d[j] - sum(frob(Zs[k], blocks[k][3][j]) for k in range(len(blocks))) for j in range(len(N))]
    G = [[sum(frob(blocks[k][3][a], blocks[k][3][bb]) for k in range(len(blocks))) for bb in range(len(N))]
         for a in range(len(N))]
    mu = solve_exact(G, resid)
    for k in range(len(blocks)):
        n = blocks[k][1]
        for j in range(len(N)):
            if mu[j] != 0:
                Bkj = blocks[k][3][j]
                for r in range(n):
                    for cc in range(n):
                        Zs[k][r][cc] += mu[j] * Bkj[r][cc]
    # exact checks
    eq_ok = all(d[j] == sum(frob(Zs[k], blocks[k][3][j]) for k in range(len(blocks))) for j in range(len(N)))
    pd = [ldl_check(Z) for Z in Zs]
    eig_after = [float(np.linalg.eigvalsh(np.array([[float(v) for v in row] for row in Z])).min()) for Z in Zs]
    cy0 = sum(cs[i] * y0[i] for i in range(nv))
    bound_s = cy0 - sum(frob(Zs[k], blocks[k][2]) for k in range(len(blocks)))
    bound = bound_s if sense == "min" else -bound_s
    return {
        "sense": sense,
        "bound": bound,
        "bound_float": float(bound),
        "equalities_exact": bool(eq_ok),
        "all_blocks_pd": all(p[0] for p in pd),
        "min_pivots": [float(p[1]) for p in pd],
        "min_eig_after_projection": eig_after,
        "block_pd": [bool(p[0]) for p in pd],
        "nullspace_dim": len(N),
        "rank_E": rank,
        "solver_status": sol_status,
        "correction_max": float(max((abs(m) for m in mu), default=0)),
        "eps": eps,
        "cpu_seconds": time.process_time() - t0,
        "Z": Zs,
        "blocks": [(b[0], b[1]) for b in blocks],
        "kept_rows": {blocks_full[k][0]: keeps[k] for k in range(len(blocks_full))},
        "y0": y0,
        "N": N,
    }


def solve_exact(G, r):
    """Exact solve of G mu = r allowing a singular (consistent) system: free variables set to 0."""
    n = len(G)
    rows = [list(map(Fraction, G[i])) + [Fraction(r[i])] for i in range(n)]
    piv_cols = []
    rix = 0
    for col in range(n):
        p = None
        for i in range(rix, n):
            if rows[i][col] != 0:
                p = i
                break
        if p is None:
            continue
        rows[rix], rows[p] = rows[p], rows[rix]
        pv = rows[rix][col]
        rows[rix] = [v / pv for v in rows[rix]]
        for i in range(n):
            if i != rix and rows[i][col] != 0:
                fac = rows[i][col]
                rows[i] = [a - fac * b for a, b in zip(rows[i], rows[rix])]
        piv_cols.append(col)
        rix += 1
    for i in range(rix, n):
        if rows[i][n] != 0:
            raise ValueError("inconsistent projection system (objective depends on an uncovered direction)")
    mu = [Fraction(0)] * n
    for i, c in enumerate(piv_cols):
        mu[c] = rows[i][n]
    return mu
