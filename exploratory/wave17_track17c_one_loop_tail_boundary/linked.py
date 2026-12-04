"""Task 3 (numerical): how the island changes under the below-gap real-part linkage.

Inside-side comparison on the explicit states J <= jmax of H(300, 1000): the maximal t along a ray of the
capped moment system, with and without the necessary unitarity conditions
    | Re a_J(s) | <= 1/2,   Re a_J(s) = Born_J(s) + sum_states w * (heavy s- and u-channel projections),
at s in {1/4, 1/2, 3/4} and J in {0, 2, 4} (linkage.py: unsubtracted Roy-like representation, convergent
below the gap). The extra rows are linear in the weights, so the linked set stays convex. A numerical
decrease of max t shows the linkage cuts the island along that ray; values are numerical (Clarabel), not
certified.

    python linked.py --cache DIR [--rays 0,6,12,18] [--jmax 600]   -> results/linked.json
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import clarabel
import numpy as np
from scipy import sparse

import csmodel as cs
import inside as ins
import linkage as lk
import outside as od
import reproduce as rp16
import separator as sep

HERE = Path(__file__).resolve().parent


def link_rows(meta_n, meta_b, lam):
    """Per state (scalar eq/opp, block eq part, block opp part): contribution to Re a_J(s) per unit weight."""
    keys = [(J, s) for s in lk.S_BELOW for J in lk.JS]
    nodes = sorted({m[2] for m in meta_n} | {m[2] for m in meta_b})
    eq_at, op_at = {x: set() for x in nodes}, {x: set() for x in nodes}
    for kind, j, x in meta_n:
        (eq_at if kind == "eq" else op_at)[x].add(int(j))
    for _, j, x in meta_b:
        eq_at[x].add(int(j)); op_at[x].add(int(j))
    vals = {}
    for s in lk.S_BELOW:
        for x in nodes:
            ve, vo = lk.node_values(x, s, sorted(eq_at[x]), sorted(op_at[x]))
            vals[(s, x)] = (ve, vo)
    Ln = np.zeros((len(keys), len(meta_n)))
    La = np.zeros((len(keys), len(meta_b)))
    Lb = np.zeros((len(keys), len(meta_b)))
    for r, (J, s) in enumerate(keys):
        pre = lam * s ** 4 / 4
        for i, (kind, j, x) in enumerate(meta_n):
            ve, vo = vals[(s, x)]
            Ln[r, i] = pre * (ve[int(j)][J] if kind == "eq" else vo[int(j)][J])
        for i, (_, j, x) in enumerate(meta_b):
            ve, vo = vals[(s, x)]
            La[r, i] = pre * ve[int(j)][J]
            Lb[r, i] = pre * vo[int(j)][J]
    born = np.array([lk.born(J, s, lam) for J, s in keys])
    return keys, Ln, La, Lb, born


def max_t_linked(nn, psd, cn, cp, rhs, Cd, link=None, max_iter=300, tol=1e-9):
    """max t s.t. rows.x - Cd t = rhs, boxes, capped PSD cones, and (optionally) |born + L x| <= 1/2."""
    ns, nb = len(nn), len(psd)
    eq, op, off = psd[:, 0, :], psd[:, 1, :], psd[:, 2, :]
    ct = 1.0 / max(np.linalg.norm(Cd), 1e-300)
    M = np.column_stack([nn.T * cn, eq.T * cp, op.T * cp, off.T * cp, -Cd[:, None] * ct])
    rn = np.maximum(np.linalg.norm(M, axis=1), np.abs(rhs))
    M0, b0 = M / rn[:, None], rhs / rn
    lam_, U = np.linalg.eigh(M0 @ M0.T)
    T = U.T / np.sqrt(np.maximum(lam_, 1e-12))[:, None]
    A, b = T @ M0, T @ b0
    m, nvar = len(b), ns + 3 * nb + 1
    blocks, rhs_l, cones = [sparse.csc_matrix(A)], [b], [clarabel.ZeroConeT(m)]
    idx = np.arange(ns)
    blocks.append(sparse.csc_matrix((np.r_[-np.ones(ns), np.ones(ns)], (np.r_[idx, ns + idx], np.r_[idx, idx])), shape=(2 * ns, nvar)))
    rhs_l.append(np.r_[np.zeros(ns), np.ones(ns)])
    cones.append(clarabel.NonnegativeConeT(2 * ns))
    if link is not None:
        Ln, La, Lb, born = link
        Lrow = np.column_stack([Ln * cn, La * cp, Lb * cp, np.zeros((len(born), nb)), np.zeros((len(born), 1))])
        sc = np.maximum(np.abs(Lrow).max(axis=1), 1e-300)
        blocks.append(sparse.csc_matrix(np.vstack([Lrow / sc[:, None], -Lrow / sc[:, None]])))
        rhs_l.append(np.r_[(0.5 - born) / sc, (0.5 + born) / sc])
        cones.append(clarabel.NonnegativeConeT(2 * len(born)))
    ia, ib, iw = ns + np.arange(nb), ns + nb + np.arange(nb), ns + 2 * nb + np.arange(nb)
    r0 = 3 * np.arange(nb)
    rows = np.r_[r0, r0, r0 + 1, r0 + 1, r0 + 2]
    cols = np.r_[ia, ib, ia, ib, iw]
    blocks.append(sparse.csc_matrix((np.r_[-np.ones(nb), -np.ones(nb), -np.ones(nb), np.ones(nb), -2 * np.ones(nb)], (rows, cols)), shape=(3 * nb, nvar)))
    rhs_l.append(np.zeros(3 * nb))
    blocks.append(sparse.csc_matrix((np.r_[np.ones(nb), np.ones(nb), -np.ones(nb), np.ones(nb), -2 * np.ones(nb)], (rows, cols)), shape=(3 * nb, nvar)))
    rhs_l.append(np.tile([2.0, 0.0, 0.0], nb))
    cones += [clarabel.SecondOrderConeT(3)] * (2 * nb)
    q = np.zeros(nvar); q[-1] = -1.0
    st = clarabel.DefaultSettings()
    st.verbose = False; st.max_threads = 2; st.max_iter = max_iter
    st.tol_feas = tol; st.tol_gap_abs = tol; st.tol_gap_rel = tol
    sol = clarabel.DefaultSolver(sparse.csc_matrix((nvar, nvar)), q, sparse.vstack(blocks, format="csc"),
                                 np.concatenate(rhs_l), cones, st).solve()
    z = np.asarray(sol.x)
    return dict(status=str(sol.status), iterations=int(sol.iterations), t_max=float(z[-1] * ct))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", required=True)
    ap.add_argument("--rays", default="0,6,12,18")
    ap.add_argument("--jmax", type=int, default=600)
    a = ap.parse_args()
    S, _ = od.load(a.cache, 300.0, 1000)
    model = ins.model_from_cache(S)
    R = model["rays"]
    sn = np.flatnonzero(S["sc_meta"][:, 1] <= a.jmax)
    sb = np.flatnonzero(S["bl_meta"][:, 1] <= a.jmax)
    meta_n = [R.meta_n[i] for i in sn]
    meta_b = [R.meta_b[i] for i in sb]
    t0 = time.time()
    keys, Ln, La, Lb, born = link_rows(meta_n, meta_b, cs.LAM)
    t_rows = round(time.time() - t0, 1)
    rhs = np.array([float(v) for v in rp16.target(model, dict(enumerate(sep.CENTER)))])
    out = dict(scope="numerical, inside side: explicit states J <= jmax of H(300, 1000); necessary unitarity |Re a_J(s)| <= 1/2 "
                     "from the unsubtracted Roy-like representation at s in {1/4, 1/2, 3/4}, J in {0, 2, 4}",
               jmax=a.jmax, link_rows=[list(k) for k in keys], link_rows_seconds=t_rows, rays=[])
    for k in [int(v) for v in a.rays.split(",")]:
        d2, d3 = sep.DIRECTIONS[k]
        Cd = model["C"] @ np.array([0, d2, d3, 0], dtype=float)
        base = max_t_linked(R.nn[sn], R.psd[sb], R.cn[sn], R.cp[sb], rhs, Cd)
        link = max_t_linked(R.nn[sn], R.psd[sb], R.cn[sn], R.cp[sb], rhs, Cd, link=(Ln, La, Lb, born))
        rec = dict(ray=k, direction=[0, d2, d3, 0], unlinked=base, linked=link,
                   ratio=link["t_max"] / base["t_max"] if base["t_max"] else None)
        out["rays"].append(rec)
        print(json.dumps(rec), flush=True)
    (HERE / "results" / "linked.json").write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
