"""Independent full joint (38-row) capped moment problem of Wave 14 Gate 2, with an optional complete spin sum.

Rows (R = 8, n = 9): B2 (n), F2 (n), B3 (n), mixed (n), cf3, cf5.
Columns: scalar rays (even-J same-helicity for J < 4, odd-J opposite-helicity
for J >= 5), 2x2 PSD blocks for even J >= 4 (diagonals = same / opposite
helicity, off-diagonal = mixed P^{(4,4)}_{J-4} moment), uncapped impact-
parameter tail blocks (J0 elastic in B2, J4 cross in the mixed rows), and
free local Wilson columns g0, g2 (optionally g3, g4).

Phase-I: minimise t subject to |rowscale * (A x + V g - b)| <= t, scalar
x in [0, cap], blocks X PSD with cap*I - X PSD.  Everything is rebuilt here
from the definitions; nothing is imported from the audited folder.
"""

from math import pi, sqrt

import clarabel
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy import sparse
from scipy.special import jv, eval_jacobi

import g2_kernels as K
import g2_arcs as A


def build(fac, jcut=None, q0=K.Q0, lam=K.LAM, E=0.01, spectrum="SM", free=("g0", "g2"), tail=True,
          n_lin=400, include_arcs=True, prule="dense", extra_spins=(), dressed=False):
    p, w = K.p_quadrature_gate2_rule() if prule == "gate2" else K.p_quadrature(n_lin=n_lin)
    q = p * p
    phi = K.smearing_matrix(p, w)
    phi2 = phi * q[None, :]
    n = phi.shape[0]
    dim = 4 * n + 2
    x, dx = K.mass_grid(fac)
    spins = K.spin_set(fac) if jcut is None else list(range(jcut + 1))
    spins = sorted(set(spins) | set(extra_spins))
    jm = max(spins)
    z = 1 - 2 * q[None, :] / x[:, None]
    z0 = 1 - 2 * q0 / x
    PJ = K.legendre_stack(z, jm)
    PJ0 = K.legendre_stack(z0, jm)
    AJ = K.jacobi08_stack(z, max(jm - 4, 0))
    AJ0 = K.jacobi08_stack(z0, max(jm - 4, 0))
    X = x[:, None]
    cut = (q0 - x)[:, None]

    def same(j):
        a, ref = PJ[j], PJ0[j][:, None]
        sub = ref / (X * X * (X - q[None, :]))
        b2 = a * X / (X - q[None, :]) - q[None, :] ** 3 * sub
        f2 = -a / X
        b3 = a / X ** 2 - q[None, :] * sub
        return np.c_[b2 @ phi.T, f2 @ phi.T, b3 @ phi.T, np.zeros((len(x), n)),
                     PJ0[j] / x ** 2, PJ0[j] / x ** 4]

    def opp(j):
        a, ref = AJ[j - 4], AJ0[j - 4][:, None]
        sub = ref / (X * cut * (cut - q[None, :]))
        b2 = a * ((X - q[None, :]) / X) ** 2 + q[None, :] ** 3 * sub
        f2 = a / X
        b3 = a / (X * (X - q[None, :])) + q[None, :] * sub
        r0 = AJ0[j - 4]
        return np.c_[b2 @ phi.T, f2 @ phi.T, b3 @ phi.T, np.zeros((len(x), n)),
                     -r0 / (x * cut[:, 0]), -r0 / (x * cut[:, 0] ** 3)]

    sc, sc_caps, blocks, block_caps = [], [], [], []
    for j in spins:
        cj = K.cap(j, dx, x, lam=1.0)
        if j < 4:
            if j % 2 == 0:
                sc.append(same(j)); sc_caps.append(cj)
        elif j % 2:
            sc.append(opp(j)); sc_caps.append(cj)
        else:
            pref = sqrt((j + 1) * (j + 2) * (j + 3) * (j + 4) / ((j - 3) * (j - 2) * (j - 1) * j))
            mix = pref * (eval_jacobi(j - 4, 4, 4, z) * (2 * X - q[None, :]) / X ** 3) @ phi2.T
            vv = np.c_[np.zeros((len(x), 3 * n)), mix, np.zeros((len(x), 2))]
            blocks.append(np.stack([same(j), opp(j), vv], axis=1))
            block_caps.append(cj)
    if tail:
        bb = np.concatenate([np.linspace(a, c, k * fac + 1)[:-1]
                             for a, c, k in zip([0., 15., 60.], [15., 60., 500.], [12, 12, 20])] + [np.array([500.])])
        el = np.c_[jv(0, bb[:, None] * p[None, :]) @ phi.T, np.zeros((len(bb), 3 * n + 2))]
        cr = np.c_[np.zeros((len(bb), 3 * n)), (jv(4, bb[:, None] * p[None, :]) * (2 / q[None, :] ** 2)) @ phi2.T,
                   np.zeros((len(bb), 2))]
        blocks.append(np.stack([el, el, cr], axis=1))
        block_caps.append(np.full(len(bb), np.inf))
    nn = np.vstack(sc)
    psd = np.concatenate(blocks)
    caps_sc = np.concatenate(sc_caps) / lam
    caps_bl = np.concatenate(block_caps) / lam

    # local columns (all 38 rows)
    from numpy.polynomial import Polynomial
    s = Polynomial([0, 1])

    def poly(name, qq):
        t, u = -qq, qq - s
        k = s * s + t * t + u * u
        return {"g0": Polynomial([1]), "g2": k, "g3": s * t * u, "g4": k * k}[name]

    def contact(name):
        ref = poly(name, q0)
        sub = (Polynomial(ref.coef[1:]) if len(ref.coef) > 1 else Polynomial([0]))(q)
        left = np.array([poly(name, v)(0) for v in q])
        right = np.array([poly(name, v)(v) for v in q])
        return np.r_[phi @ (q * q * right - q ** 3 * sub), np.zeros(n), phi @ (left - q * sub), np.zeros(n),
                     ref(0), ref.coef[2] if len(ref.coef) > 2 else 0.0]

    cols = []
    for k in free:
        col = contact(k)
        if dressed:
            def amp(ss, tt, k=k):
                uu = -ss - tt
                kk = ss * ss + tt * tt + uu * uu
                poly_st = {"g0": 1.0 + 0 * ss, "g2": kk, "g3": ss * tt * uu, "g4": kk * kk}[k]
                ls, lt, lu = (np.log(-v / E ** 2) for v in (ss, tt + 0 * ss, uu))
                return poly_st * (lam / pi) * (ss * lt * lu + tt * ls * lu + uu * ls * lt)
            col = col + arc_project(phi, p, amp, q0)
        cols.append(col)
    V = np.column_stack(cols) if cols else np.zeros((dim, 0))
    pole = np.r_[phi @ (1 / q), np.zeros(3 * n + 2)]
    src = {"pole": pole}
    if include_arcs:
        src.update(arc_moments_full(phi, phi2, p, lam, E, spectrum, q0))
    return dict(nn=nn, psd=psd, caps_sc=caps_sc, caps_bl=caps_bl, V=V, src=src, dim=dim, n=n,
                n_spins=len(spins), max_spin=jm, masses=len(x))


def arc_moments_full(phi, phi2, p, lam, E, spectrum, q0, n_seg=40, order=32):
    th, wt = A.theta_rule(n_seg, order)
    q = p * p
    s, w = A.arc(q, th, wt)
    sf, wf = A.arc(np.array(q0), th, wt)
    out = {}
    pieces = zip(A.mhv_pieces(s, -q[:, None], lam, E, A.SPECTRA[spectrum]),
                 A.mhv_pieces(sf, -q0, lam, E, A.SPECTRA[spectrum]))
    n = phi.shape[0]
    for name, (f, ff) in zip(("soft", "gr_remainder", "matter"), pieces):
        improve = np.real(np.sum(wf * ff / (sf * (sf - q[:, None])), axis=1))
        direct = w * f
        b2 = np.real(np.sum(direct * s * s / (s - q[:, None]), axis=1)) - q ** 3 * improve
        f2 = -np.real(np.sum(direct, axis=1))
        b3 = np.real(np.sum(direct / s, axis=1)) - q * improve
        cf3 = np.real(np.sum(wf * ff / sf))
        cf5 = np.real(np.sum(wf * ff / sf ** 3))
        out[name] = np.r_[phi @ b2, phi @ f2, phi @ b3, np.zeros(n), cf3, cf5]
    ns, nw, nv, ng = A.SPECTRA[spectrum]
    bmf = 2 + ns + 2 * (nv - nw - ng)
    out["one_minus_rational"] = np.r_[np.zeros(3 * n), phi2 @ (lam * bmf / (720 * pi * q ** 2)), 0.0, 0.0]
    return out


def arc_project(phi, p, amp, q0, n_seg=40, order=32):
    """B2, F2, B3 and reference arc moments of an arbitrary amplitude amp(s, t) (mixed rows zero)."""
    th, wt = A.theta_rule(n_seg, order)
    q = p * p
    s, w = A.arc(q, th, wt)
    sf, wf = A.arc(np.array(q0), th, wt)
    f = amp(s, -q[:, None] + 0 * s)
    ff = amp(sf, -q0 + 0 * sf)
    n = phi.shape[0]
    improve = np.real(np.sum(wf * ff / (sf * (sf - q[:, None])), axis=1))
    direct = w * f
    b2 = np.real(np.sum(direct * s * s / (s - q[:, None]), axis=1)) - q ** 3 * improve
    f2 = -np.real(np.sum(direct, axis=1))
    b3 = np.real(np.sum(direct / s, axis=1)) - q * improve
    return np.r_[phi @ b2, phi @ f2, phi @ b3, np.zeros(n), np.real(np.sum(wf * ff / sf)),
                 np.real(np.sum(wf * ff / sf ** 3))]


def phase1(sysd, rhs, max_iter=300, tol=1e-10):
    """Minimise the row-scaled infinity residual over the capped cone (free Wilson columns allowed)."""
    nn, psd, V = sysd["nn"], sysd["psd"], sysd["V"]
    cs, cb = sysd["caps_sc"], sysd["caps_bl"]
    ns, nb, nf = len(nn), len(psd), V.shape[1]
    P, Qd, Rr = psd[:, 0, :], psd[:, 1, :], psd[:, 2, :]
    # block variables (a, d, c): X11=(a+d)/2, X22=(a-d)/2, X12=c/2; contribution P X11 + Q X22 + R X12
    mat = np.column_stack([nn.T, ((P + Qd) / 2).T, ((P - Qd) / 2).T, (Rr / 2).T, V])
    # column scaling: caps for capped columns, inverse norm otherwise
    norms = np.linalg.norm(mat, axis=0)
    scale = np.where(norms > 0, 1 / np.where(norms > 0, norms, 1), 1.0)
    finite_b = np.isfinite(cb)
    scale[:ns] = cs
    bscale = np.where(finite_b, cb, scale[ns:ns + nb])
    scale[ns:ns + 3 * nb] = np.tile(bscale, 3)
    if nf:
        scale[ns + 3 * nb:] = 1 / np.maximum(norms[ns + 3 * nb:], 1e-300)
    row_scale = 1 / np.maximum(np.max(np.abs(mat), axis=1), np.abs(rhs))
    white = (mat * scale) * row_scale[:, None]
    b = rhs * row_scale
    dim = len(b)
    nv = mat.shape[1] + 1
    Aeq = np.column_stack([white, -np.ones(dim)])
    Aeq2 = np.column_stack([-white, -np.ones(dim)])
    rows, cols, vals, lims, cones = [], [], [], [], []
    r = 0
    # scalars: 0 <= x <= 1 (scaled by caps)
    idx = np.arange(ns)
    rows += [r + idx, r + ns + idx]; cols += [idx, idx]; vals += [-np.ones(ns), np.ones(ns)]
    lims += [np.zeros(ns), np.ones(ns)]; r += 2 * ns
    cones.append(clarabel.NonnegativeConeT(2 * dim + 2 * ns))
    a_i = ns + np.arange(nb); d_i = ns + nb + np.arange(nb); c_i = ns + 2 * nb + np.arange(nb)
    # X PSD: a >= ||(d, c)||
    for k in range(nb):
        rows.append(r + np.arange(3)); cols.append(np.array([a_i[k], d_i[k], c_i[k]]))
        vals.append(-np.ones(3)); lims.append(np.zeros(3)); r += 3
    soc = [clarabel.SecondOrderConeT(3) for _ in range(nb)]
    # cap*I - X PSD: (2 - a) >= ||(d, c)|| in scaled variables (finite caps only)
    capk = np.flatnonzero(finite_b)
    for k in capk:
        rows.append(r + np.arange(3)); cols.append(np.array([a_i[k], d_i[k], c_i[k]]))
        vals.append(np.array([1.0, -1.0, -1.0])); lims.append(np.array([2.0, 0.0, 0.0])); r += 3
    soc += [clarabel.SecondOrderConeT(3) for _ in capk]
    G = sparse.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(r, nv))
    Afull = sparse.vstack([sparse.csc_matrix(Aeq), sparse.csc_matrix(Aeq2), G], format="csc")
    bfull = np.r_[b, -b, np.concatenate(lims)]
    c = np.zeros(nv); c[-1] = 1.0
    st = clarabel.DefaultSettings(); st.verbose = False; st.max_iter = max_iter
    st.tol_feas = tol; st.tol_gap_abs = tol; st.tol_gap_rel = tol; st.max_threads = 2
    sol = clarabel.DefaultSolver(sparse.csc_matrix((nv, nv)), c, Afull, bfull, cones + soc, st).solve()
    xs = np.asarray(sol.x[:-1]) * scale
    resid = mat @ xs - rhs
    return dict(status=str(sol.status), phase1=float(sol.obj_val), iterations=sol.iterations,
                raw_resid_inf=float(np.max(np.abs(resid))),
                scaled_resid_inf=float(np.max(np.abs(resid * row_scale)))), xs, mat, scale, row_scale
