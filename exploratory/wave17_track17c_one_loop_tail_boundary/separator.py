"""Task 1: complete-spin outside separators in the tail-summable class V (numerical search).

The search minimises, over y = B v with v . (B^T C d) = 1,

    sigma_JA(y) + Tail(y) - y . b(center)

where sigma_JA is the exact capped support over every explicit state with J <= J_A(x) on each
mass node (scalars: c (y.n)_+, blocks: c tr(Y_+), as second-order cones) and
Tail(y) = sum_x kappa(x)/(J_A(x)+1) sum_f sqrt(2 y^T G_{x,f} y) is the Parseval bound of tail.py
for all J > J_A(x). The minimum is the separator's crossing parameter t_out along the ray.
Certification of the returned separator (exact arithmetic plus rigorous tail) is in certify.py.
"""
from __future__ import annotations

import json
import time
from fractions import Fraction
from math import pi, sqrt

import clarabel
import numpy as np
from scipy import sparse

import csmodel as cs
import tail as tl

ic = cs.ic

CASE = dict(r=8, q0=0.0004, E=0.01, p_min=0.01, factor=4)
CENTER = (Fraction(637, 1024), Fraction(-4743, 1024), Fraction(8231, 1024), Fraction(1061, 512))
DIRECTIONS = ((4, 0), (4, 1), (7, 4), (1, 1), (4, 7), (1, 4), (0, 4), (-1, 4),
              (-4, 7), (-1, 1), (-7, 4), (-4, 1), (-4, 0), (-4, -1), (-7, -4),
              (-1, -1), (-4, -7), (-1, -4), (0, -4), (1, -4), (4, -7),
              (1, -1), (7, -4), (4, -1))  # 16C boundary.py DIRECTIONS, in (g2, g3)


def source_and_contacts(case=CASE):
    """Source and cut-matched contact columns of 16C's boundary case (16C momentum rule; these
    integrands carry no spin oscillation)."""
    m = ic.build(r=case["r"], q0=case["q0"], E=case["E"], p_min=case["p_min"], factor=case["factor"],
                 tail=False, spins=[0, 1, 2, 3, 4, 5], modes=("cut_matched",))
    return np.asarray(m["source"]), np.asarray(m["cols"]["cut_matched"])


def j_cut(x, beta, j0):
    return int(max(j0, np.ceil(beta * sqrt(x))))


def build_states(B, beta=150.0, j0=200, per_period=1.0, case=CASE, masses=None, verbose=True):
    """V-projected explicit states for J <= J_A(x) = max(j0, beta sqrt(x)) on every mass node."""
    x, dx = ic.mass_nodes(case["factor"])
    if masses is not None:
        x, dx = x[masses], dx[masses]
    S = dict(sc_rows=[], sc_cap=[], sc_meta=[], bl_rows=[], bl_cap=[], bl_meta=[], nodes=[])
    t0 = time.time()
    for k, (xv, dxv) in enumerate(zip(x, dx)):
        ja = j_cut(xv, beta, j0)
        js = list(range(ja + 1))
        p, w = cs.fine_rule(xv, ja, p_min=case["p_min"], per_period=per_period)
        out = cs.rows_at_mass(xv, js, cs.Smear(p, w, r=case["r"]), case["q0"])
        s_eq, s_op, blk = cs.helicity_states(js)
        for j in s_eq:
            S["sc_rows"].append(out["eq"][j] @ B); S["sc_cap"].append(cs.cap(j, dxv, xv)); S["sc_meta"].append(("eq", j, xv))
        for j in s_op:
            S["sc_rows"].append(out["opp"][j] @ B); S["sc_cap"].append(cs.cap(j, dxv, xv)); S["sc_meta"].append(("opp", j, xv))
        jb = np.array(blk)
        if len(jb):
            S["bl_rows"].append(np.stack([out["eq"][jb] @ B, out["opp"][jb] @ B, out["mix"][jb] @ B], axis=1))
            S["bl_cap"].append(cs.cap(jb, dxv, xv))
            S["bl_meta"] += [("pair", int(j), xv) for j in jb]
        S["nodes"].append(dict(x=float(xv), dx=float(dxv), J_A=ja, n_p=len(p)))
        if verbose and (k % 12 == 0 or k == len(x) - 1):
            print(f"  node {k} x={xv:.4g} J_A={ja} n_p={len(p)} t={time.time() - t0:.1f}s", flush=True)
    S["sc_rows"] = np.array(S["sc_rows"]); S["sc_cap"] = np.array(S["sc_cap"])
    S["bl_rows"] = np.concatenate(S["bl_rows"]); S["bl_cap"] = np.concatenate(S["bl_cap"])
    return S


def tail_factors(B, nodes, panels=400):
    """Cholesky-type factors R with R^T R = 2 G_{x,f} and coefficients kappa/(J_A+1)."""
    out = []
    for nd in nodes:
        x, dx, ja = nd["x"], nd["dx"], nd["J_A"]
        kappa = 2 * dx / (pi * cs.LAM * x ** 4)
        for fam in ("eq", "opp", "mix"):
            G = tl.gram(B, x, fam, panels=panels)
            ev, U = np.linalg.eigh(2 * G)
            ev = np.maximum(ev, 0)
            R = (U * np.sqrt(ev)).T
            out.append(dict(x=x, fam=fam, coef=kappa / (ja + 1), R=R, Rs=R * (kappa / (ja + 1))))
    return out


def optimize(S, Bv_b, Bv_c, tails=None, max_iter=300, tol=1e-9):
    """min sum c s + sum c tr(Z) + sum coef tau - v.b  s.t. v.c = 1, s >= v.n, s >= 0,
    Z >= 0, Z >= Y(v), tau >= ||R v||. Returns v and the objective (= t_out estimate)."""
    n = len(Bv_c)
    ns, nb = len(S["sc_cap"]), len(S["bl_cap"])
    nt = 0 if tails is None else len(tails)
    # variable order: v (n), s (ns), z1 z2 z3 (nb each), tau (nt)
    iv, isc = 0, n
    iz1, iz2, iz3 = n + ns, n + ns + nb, n + ns + 2 * nb
    itau = n + ns + 3 * nb
    nvar = itau + nt
    qobj = np.zeros(nvar)
    qobj[:n] = -Bv_b
    qobj[isc:isc + ns] = S["sc_cap"]
    qobj[iz1:iz1 + nb] = S["bl_cap"]
    qobj[iz2:iz2 + nb] = S["bl_cap"]
    if nt:
        qobj[itau:] = 1.0  # tau_i >= coef_i ||R_i v|| (coefficient folded into Rs for conditioning)
    rows_A, rhs, cones = [], [], []
    # equality v.c = 1
    rows_A.append(sparse.csr_matrix(np.r_[Bv_c, np.zeros(nvar - n)][None, :]))
    rhs.append(np.array([1.0])); cones.append(clarabel.ZeroConeT(1))
    # scalars: s - v.n >= 0 ; s >= 0   (Clarabel: A x + s_slack = b, s_slack in cone -> write -(s - v.n) <= 0)
    N = S["sc_rows"]
    A1 = sparse.hstack([sparse.csr_matrix(N), -sparse.identity(ns), sparse.csr_matrix((ns, nvar - n - ns))])
    A2 = sparse.hstack([sparse.csr_matrix((ns, n)), -sparse.identity(ns), sparse.csr_matrix((ns, nvar - n - ns))])
    rows_A += [A1, A2]; rhs += [np.zeros(ns), np.zeros(ns)]
    cones.append(clarabel.NonnegativeConeT(2 * ns))
    # blocks: Z >= 0 : (z1+z2, z1-z2, 2 z3) in SOC  -> slack = -G x with rows [-(z1+z2), -(z1-z2), -2 z3]
    E, O, M = S["bl_rows"][:, 0], S["bl_rows"][:, 1], S["bl_rows"][:, 2]
    k = np.arange(nb)
    r0 = 3 * k
    rr = np.r_[r0, r0, r0 + 1, r0 + 1, r0 + 2]
    cc = np.r_[iz1 + k, iz2 + k, iz1 + k, iz2 + k, iz3 + k]
    vv = np.r_[-np.ones(nb), -np.ones(nb), -np.ones(nb), np.ones(nb), -2 * np.ones(nb)]
    rows_A.append(sparse.csr_matrix((vv, (rr, cc)), shape=(3 * nb, nvar)))
    rhs.append(np.zeros(3 * nb))
    # Z - Y >= 0 : (z1 - E v + z2 - O v, z1 - E v - z2 + O v, 2 z3 - M v) in SOC   (Y12 = (M v)/2)
    Vblk = np.zeros((3 * nb, n))
    Vblk[0::3] = E + O
    Vblk[1::3] = E - O
    Vblk[2::3] = M
    G2 = sparse.csr_matrix((vv, (rr, cc)), shape=(3 * nb, nvar)).tolil()
    G2 = sparse.hstack([sparse.csr_matrix(Vblk), sparse.csr_matrix(G2)[:, n:]])
    rows_A.append(G2.tocsr())
    rhs.append(np.zeros(3 * nb))
    cones += [clarabel.SecondOrderConeT(3)] * (2 * nb)
    # tails: tau >= ||R v||  -> (tau, R v) in SOC : slack = (tau, R v) = -G x  -> G rows [-e_tau ; -R]
    for i, t in enumerate(tails or []):
        R = t["Rs"]
        Gt = np.zeros((1 + R.shape[0], nvar))
        Gt[0, itau + i] = -1.0
        Gt[1:, :n] = -R
        rows_A.append(sparse.csr_matrix(Gt)); rhs.append(np.zeros(1 + R.shape[0]))
        cones.append(clarabel.SecondOrderConeT(1 + R.shape[0]))
    A = sparse.vstack(rows_A, format="csc")
    st = clarabel.DefaultSettings()
    st.verbose = False
    st.max_threads = 2
    st.max_iter = max_iter
    st.tol_feas = tol; st.tol_gap_abs = tol; st.tol_gap_rel = tol
    sol = clarabel.DefaultSolver(sparse.csc_matrix((nvar, nvar)), qobj, A, np.concatenate(rhs), cones, st).solve()
    z = np.asarray(sol.x)
    return dict(status=str(sol.status), obj=float(sol.obj_val), v=z[:n], iters=int(sol.iterations))


def support_float(S, v):
    """Float evaluation of the explicit capped support of y = B v (diagnostic)."""
    sc = np.maximum(S["sc_rows"] @ v, 0) @ S["sc_cap"]
    E, O, M = S["bl_rows"][:, 0] @ v, S["bl_rows"][:, 1] @ v, S["bl_rows"][:, 2] @ v
    lam_p = (E + O) / 2 + np.sqrt(((E - O) / 2) ** 2 + (M / 2) ** 2)
    lam_m = (E + O) / 2 - np.sqrt(((E - O) / 2) ** 2 + (M / 2) ** 2)
    bl = (np.maximum(lam_p, 0) + np.maximum(lam_m, 0)) @ S["bl_cap"]
    return float(sc), float(bl)


def tail_float(tails, v):
    return float(sum(t["coef"] * np.linalg.norm(t["R"] @ v) for t in tails))
