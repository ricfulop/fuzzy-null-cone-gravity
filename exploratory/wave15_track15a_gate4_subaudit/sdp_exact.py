"""Exact-rational certificates for probe 2 (own code).

Farkas (outside): a rational functional y with
    M_sc[i] . y >= 0 for every scalar state,
    [[A_j, C_j/2], [C_j/2, B_j]] PSD for every block (A = M_0p[j].y, B = M_4p[j].y, C = M_04[j].y),
    b . y < 0,
checked with fractions.Fraction against the float64 matrices (each float is an exact dyadic
rational), so the certificate is exact for the system main's builder produced.

Interior (inside): rational x with E x = b exactly, rho >= 0 and blocks PSD exactly.
"""
import math
from fractions import Fraction

import clarabel
import numpy as np
from scipy.sparse import csc_matrix, identity, vstack, hstack


def _settings(tight=True):
    s = clarabel.DefaultSettings()
    s.verbose = False
    s.max_threads = 2
    s.max_iter = 500
    if tight:
        s.tol_gap_abs = 1e-12
        s.tol_gap_rel = 1e-12
        s.tol_feas = 1e-12
    return s


def farkas_lp(sys_, b, eta=1e-9, use_blocks=True):
    """min b_hat . y  s.t.  M_sc y >= eta, block duals >= eta I, |y|_inf <= 1."""
    bh = b / np.linalg.norm(b)
    Msc = sys_["M_sc_s"]
    n, neq = Msc.shape
    parts = [csc_matrix(-Msc)]
    rhs = [np.full(n, -eta)]
    cones = [clarabel.NonnegativeConeT(n)]
    if use_blocks:
        A0, A4, A04 = sys_["M_0p_s"], sys_["M_4p_s"], sys_["M_04_s"]
        m = A0.shape[0]
        blk = np.empty((3 * m, neq))
        blk[0::3] = -(A0 + A4)
        blk[1::3] = -(A0 - A4)
        blk[2::3] = -A04
        parts.append(csc_matrix(blk))
        r = np.zeros(3 * m)
        r[0::3] = -2 * eta
        rhs.append(r)
        cones += [clarabel.SecondOrderConeT(3) for _ in range(m)]
    parts.append(identity(neq, format="csc"))
    parts.append(-identity(neq, format="csc"))
    rhs += [np.ones(neq), np.ones(neq)]
    cones += [clarabel.NonnegativeConeT(2 * neq)]
    A = vstack(parts, format="csc")
    sol = clarabel.DefaultSolver(csc_matrix((neq, neq)), bh, A, np.concatenate(rhs), cones, _settings()).solve()
    y = np.array(sol.x)
    return {"status": str(sol.status), "bhat_dot_y": float(bh @ y), "y": y}


def frac_vec(v):
    return [Fraction(float(x)) for x in v]


def _dyadic(x):
    """Exact (integer mantissa, binary exponent) of a float64."""
    m, e = math.frexp(x)
    return int(m * (1 << 53)), e - 53


def exact_dot_rows(M, yq):
    """Exact M @ y for a float matrix M and a vector y of floats-as-Fractions (dyadic).
    Each product of two dyadics is an integer times a power of two, summed exactly."""
    ydy = [_dyadic(float(q)) for q in yq]
    if any(Fraction(float(q)) != q for q in yq):
        raise ValueError("y must be dyadic (float-representable)")
    out = []
    for row in M.tolist():
        terms = []
        for a, (my, ey) in zip(row, ydy):
            if a != 0.0 and my != 0:
                ma, ea = _dyadic(a)
                terms.append((ma * my, ea + ey))
        if not terms:
            out.append(Fraction(0))
            continue
        emin = min(e for _, e in terms)
        total = sum(v << (e - emin) for v, e in terms)
        out.append(Fraction(total) * (Fraction(2) ** emin))
    return out


def verify_farkas(sys_, b, y, use_blocks=True):
    yq = frac_vec(y)
    sc = exact_dot_rows(sys_["M_sc_s"], yq)
    min_sc = min(sc)
    by = sum((Fraction(float(bk)) * yk for bk, yk in zip(b.tolist(), yq)), Fraction(0))
    out = {"b_dot_y": float(by), "b_dot_y_negative": by < 0, "min_scalar": float(min_sc),
           "scalar_all_nonnegative": min_sc >= 0, "n_scalar": len(sc)}
    if use_blocks:
        A = exact_dot_rows(sys_["M_0p_s"], yq)
        B = exact_dot_rows(sys_["M_4p_s"], yq)
        C = exact_dot_rows(sys_["M_04_s"], yq)
        ok, worst = True, None
        for a, bb, c in zip(A, B, C):
            det4 = 4 * a * bb - c * c
            good = a >= 0 and bb >= 0 and det4 >= 0
            ok = ok and good
            rel = float(det4) / max(float(a + bb) ** 2, 1e-300)
            worst = rel if worst is None else min(worst, rel)
        out.update({"blocks_all_psd": ok, "n_blocks": len(A), "min_block_rel_det": worst})
    out["certified_outside"] = bool(out["b_dot_y_negative"] and out["scalar_all_nonnegative"]
                                    and out.get("blocks_all_psd", True))
    return out


def interior_certificate(sys_, x_float, b, lift_rel=1e-7):
    """Exact feasible primal of the closed cone from a float solution x.

    rho is clipped at 0 and every 2x2 block is lifted by a multiple of the identity so that it
    is strictly PSD with a small margin; the exact residual e = b - E x is then absorbed by an
    exact rational correction on a basis chosen by pivoted QR of E diag(weight) over all
    variables (scalar weights, block diagonals and the free off-diagonals).  The certificate
    holds iff, in Fractions, every corrected scalar weight is >= 0, every corrected block has
    u >= 0, v >= 0, u v >= w^2, and E x' = b holds exactly."""
    E_sc = sys_["M_sc_s"].T
    neq, n = E_sc.shape
    m = sys_["M_0p_s"].shape[0]
    rho = np.maximum(x_float[:n], 0.0)
    u, v, w = x_float[n:n + m].copy(), x_float[n + m:n + 2 * m].copy(), x_float[n + 2 * m:n + 3 * m].copy()
    mineig = (u + v) / 2 - np.hypot(u - v, 2 * w) / 2
    scale = max(float(np.max(np.abs(np.r_[u, v]))), 1e-300)
    lift = np.maximum(0.0, -mineig) * 1.001 + lift_rel * scale
    u = u + lift
    v = v + lift
    x = np.r_[rho, u, v, w]
    E = np.hstack([E_sc, sys_["M_0p_s"].T, sys_["M_4p_s"].T, sys_["M_04_s"].T])
    weight = np.r_[rho, u, v, (u + v) / 2]
    _, _, piv = _qr_pivot(E * weight[None, :])
    basis = piv[:neq]
    xq = frac_vec(x)
    Ex = exact_dot_rows(E, xq)
    e = [Fraction(float(bk)) - ex for bk, ex in zip(b.tolist(), Ex)]
    Bm = [[Fraction(float(E[k, j])) for j in basis] for k in range(neq)]
    delta = _solve_exact(Bm, e)
    x2 = list(xq)
    for j, d in zip(basis, delta):
        x2[int(j)] = x2[int(j)] + d
    rho_ok = all(val >= 0 for val in x2[:n])
    uq, vq, wq = x2[n:n + m], x2[n + m:n + 2 * m], x2[n + 2 * m:]
    blocks_ok = all(a >= 0 and bb >= 0 and a * bb >= c * c for a, bb, c in zip(uq, vq, wq))
    resid_zero = all(Ex[k] + sum((Bm[k][i] * delta[i] for i in range(neq)), Fraction(0)) == Fraction(float(b[k]))
                     for k in range(neq))
    kinds = ["rho" if j < n else ("u" if j < n + m else ("v" if j < n + 2 * m else "w")) for j in basis]
    rel = [abs(float(d)) / max(float(weight[int(j)]), 1e-300) for j, d in zip(basis, delta)]
    return {"basis_size": int(len(basis)), "basis_kinds": {k: kinds.count(k) for k in sorted(set(kinds))},
            "residual_before_max_abs": float(max(abs(t) for t in e)),
            "max_abs_correction": float(max(abs(d) for d in delta)), "max_rel_correction": float(max(rel)),
            "min_rho_after": float(min(x2[:n])), "exact_rho_nonnegative": bool(rho_ok),
            "exact_blocks_psd": bool(blocks_ok), "exact_equalities": bool(resid_zero),
            "certified_in_closed_cone": bool(rho_ok and blocks_ok and resid_zero)}


def _qr_pivot(M):
    from scipy.linalg import qr
    return qr(M, pivoting=True, mode="economic")


def _solve_exact(A, b):
    n = len(A)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for c in range(n):
        p = max(range(c, n), key=lambda r: abs(M[r][c]))
        if M[p][c] == 0:
            raise ZeroDivisionError("singular basis")
        M[c], M[p] = M[p], M[c]
        piv = M[c][c]
        for r in range(c + 1, n):
            if M[r][c] != 0:
                f = M[r][c] / piv
                M[r] = [a - f * bb for a, bb in zip(M[r], M[c])]
    x = [Fraction(0)] * n
    for r in range(n - 1, -1, -1):
        x[r] = (M[r][n] - sum(M[r][k] * x[k] for k in range(r + 1, n))) / M[r][r]
    return x
