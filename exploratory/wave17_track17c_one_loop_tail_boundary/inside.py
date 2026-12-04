"""Task 1: exact inside witnesses on the hybrid model H(beta, j0) along 16C's 24 rays.

A witness uses only explicit states (J <= J_A(x)) with their exported float rows (dyadic), the 16C
source and cut-matched contacts, and the Wilson point g = center + t_in d fixed exactly. It is a
finite-support feasible point, so it stays feasible in every spin completion: extra spins or
masses only add columns with zero weight.

Method: numerical max t (Clarabel, all states), then at t_in = a dyadic just below it a sparse
feasible point (objective: total cap usage), sparsification (weights below 1e-10 of their cap
dropped), 16C's exact pivot repair, and 16C's exact checker (moment equalities exactly, scalar
boxes, lower and capped upper PSD cones).

    python inside.py ray K --cache DIR [--beta 300 --j0 1000] [--frac 0.99]
"""
from __future__ import annotations

import argparse
import json
import time
from fractions import Fraction as F
from pathlib import Path

import clarabel
import numpy as np
from scipy import sparse

import csmodel as cs
import outside as od
import separator as sep

ic = cs.ic
import exact as ex16  # noqa: E402  (vendored 16C)
import reproduce as rp16  # noqa: E402
import solver as solver16  # noqa: E402

HERE = Path(__file__).resolve().parent
KIND = {0: "eq", 1: "opp", 2: "pair"}


def model_from_cache(S):
    nn, psd = S["sc_rows"], S["bl_rows"]
    meta_n = [(KIND[int(k)], int(j), float(x)) for k, j, x in S["sc_meta"]]
    meta_b = [("pair", int(j), float(x)) for _, j, x in S["bl_meta"]]
    zeros_n, zeros_b = np.zeros(len(nn)), np.zeros(len(psd))
    R = ic.Rays(nn, psd, S["sc_cap"], S["bl_cap"], zeros_n, zeros_b, meta_n, meta_b)
    src, C = sep.source_and_contacts()
    return dict(rays=R, source=src, C=C, config=dict(sep.CASE))


def max_t(model, d, max_iter=200, ids=None, center=None):
    R = model["rays"]
    sn = np.arange(len(R.nn)) if ids is None else np.asarray(ids[0])
    sb = np.arange(len(R.psd)) if ids is None else np.asarray(ids[1])
    Cd = (model["C"] @ np.array(d, dtype=float))[:, None]
    b = np.array([float(v) for v in rp16.target(model, dict(enumerate(center or sep.CENTER)))])
    info, _ = solver16.joint(R.nn[sn], R.psd[sb], R.cn[sn], R.cp[sb], b, Cd, phase=False, objective=np.array([-1.0]),
                             max_iter=max_iter)
    return info


def joint_sparse(nn, psd, cn, cp, rhs, max_iter=200, tol=1e-10, objective="usage"):
    """Feasibility at a fixed Wilson point with objective sum_s w_s/c_s + sum_b tr(Y_b)/c_b (sparse,
    vertex-like solutions). Same scaled conic model as vendored 16C solver.joint (scalars and
    blocks in units of their caps, whitened equalities), only the objective differs."""
    ns, nb = len(nn), len(psd)
    eq, op, off = psd[:, 0, :], psd[:, 1, :], psd[:, 2, :]
    M = np.column_stack([nn.T * cn, eq.T * cp, op.T * cp, off.T * cp])
    rn = np.maximum(np.linalg.norm(M, axis=1), np.abs(rhs))
    M0, b0 = M / rn[:, None], rhs / rn
    lam, U = np.linalg.eigh(M0 @ M0.T)
    T = U.T / np.sqrt(np.maximum(lam, 1e-12))[:, None]
    A, b = T @ M0, T @ b0
    m, nvar = len(b), ns + 3 * nb
    blocks = [sparse.csc_matrix(A)]
    rhs_l = [b]
    cones = [clarabel.ZeroConeT(m)]
    idx = np.arange(ns)
    blocks.append(sparse.csc_matrix((np.r_[-np.ones(ns), np.ones(ns)], (np.r_[idx, ns + idx], np.r_[idx, idx])), shape=(2 * ns, nvar)))
    rhs_l.append(np.r_[np.zeros(ns), np.ones(ns)])
    cones.append(clarabel.NonnegativeConeT(2 * ns))
    ia, ib, iw = ns + np.arange(nb), ns + nb + np.arange(nb), ns + 2 * nb + np.arange(nb)
    r0 = 3 * np.arange(nb)
    rows = np.r_[r0, r0, r0 + 1, r0 + 1, r0 + 2]
    cols = np.r_[ia, ib, ia, ib, iw]
    blocks.append(sparse.csc_matrix((np.r_[-np.ones(nb), -np.ones(nb), -np.ones(nb), np.ones(nb), -2 * np.ones(nb)], (rows, cols)), shape=(3 * nb, nvar)))
    rhs_l.append(np.zeros(3 * nb))
    blocks.append(sparse.csc_matrix((np.r_[np.ones(nb), np.ones(nb), -np.ones(nb), np.ones(nb), -2 * np.ones(nb)], (rows, cols)), shape=(3 * nb, nvar)))
    rhs_l.append(np.tile([2.0, 0.0, 0.0], nb))
    cones += [clarabel.SecondOrderConeT(3)] * (2 * nb)
    q = np.r_[np.ones(ns), np.ones(nb), np.ones(nb), np.zeros(nb)]
    if objective == "zero":  # pure feasibility: the interior-point iterate stays central (slack in every cone)
        q = np.zeros(nvar)
    st = clarabel.DefaultSettings()
    st.verbose = False; st.max_threads = 2; st.max_iter = max_iter
    st.tol_feas = tol; st.tol_gap_abs = tol; st.tol_gap_rel = tol
    sol = clarabel.DefaultSolver(sparse.csc_matrix((nvar, nvar)), q, sparse.vstack(blocks, format="csc"),
                                 np.concatenate(rhs_l), cones, st).solve()
    z = np.asarray(sol.x)
    x = z * np.r_[cn, cp, cp, cp]
    res = np.column_stack([nn.T, eq.T, op.T, off.T]) @ x - rhs
    return dict(status=str(sol.status), iterations=int(sol.iterations), abs_residual=float(np.max(np.abs(res)))), x


def shrink(x, cn, cp, delta=1e-9):
    """Pull a float point strictly inside its boxes and capped PSD cones: scalars toward cap/2, each
    block (a, b, w) toward (cap/2, cap/2, 0), by the factor 1 - delta (the repair absorbs the residual)."""
    ns, nb = len(cn), len(cp)
    x = np.array(x, dtype=float)
    xs = np.clip(x[:ns], 0, cn)
    xs = cn / 2 + (1 - delta) * (xs - cn / 2)
    a, b, w = x[ns:ns + nb], x[ns + nb:ns + 2 * nb], x[ns + 2 * nb:]
    a = cp / 2 + (1 - delta) * (a - cp / 2)
    b = cp / 2 + (1 - delta) * (b - cp / 2)
    w = (1 - delta) * w
    return np.r_[xs, a, b, w]


def witness(model, g, tau=1e-10, max_iter=400, ids=None):
    """Sparse feasibility at the fixed rational Wilson point g, drop weights below tau of their cap,
    exact repair (16C pivot repair) and 16C's exact checker. `ids` restricts the explicit states."""
    R = model["rays"]
    fixed = dict(enumerate(g))
    rhs = rp16.target(model, fixed)
    rhsf = np.array([float(v) for v in rhs])
    sn = np.arange(len(R.nn)) if ids is None else np.asarray(ids[0])
    sb = np.arange(len(R.psd)) if ids is None else np.asarray(ids[1])
    info, x = joint_sparse(R.nn[sn], R.psd[sb], R.cn[sn], R.cp[sb], rhsf, max_iter=max_iter)
    rec = dict(solve=info)
    if not np.all(np.isfinite(x)) or info["abs_residual"] > 1e-6 * max(1.0, np.max(np.abs(rhsf))):
        rec["verdict"] = "SOLVE_FAILED"
        return rec
    # support reduction: the usage-minimising iterate may stop before it is sparse (large state sets);
    # re-solve on the states that carry usage above thr until the support stops shrinking.
    rounds = []
    for thr in (1e-3, 1e-5, 1e-7):
        ns0, nb0 = len(sn), len(sb)
        zs = x[:ns0] / R.cn[sn]
        za = (x[ns0:ns0 + nb0] + x[ns0 + nb0:ns0 + 2 * nb0]) / R.cp[sb]
        kn, kb = np.flatnonzero(zs > thr), np.flatnonzero(za > thr)
        if len(kn) + len(kb) >= 0.9 * (ns0 + nb0):
            continue
        info2, x2 = joint_sparse(R.nn[sn[kn]], R.psd[sb[kb]], R.cn[sn[kn]], R.cp[sb[kb]], rhsf, max_iter=max_iter)
        ok = np.all(np.isfinite(x2)) and info2["abs_residual"] <= 1e-6 * max(1.0, np.max(np.abs(rhsf))) and info2["status"] == "Solved"
        rounds.append(dict(threshold=thr, states=int(len(kn) + len(kb)), status=info2["status"], accepted=bool(ok)))
        if ok:
            sn, sb, x = sn[kn], sb[kb], x2
            break
    rec["support_reduction"] = rounds
    ns, nb = len(sn), len(sb)
    xs, a, b, w = x[:ns], x[ns:ns + nb], x[ns + nb:ns + 2 * nb], x[ns + 2 * nb:ns + 3 * nb]
    kn = np.flatnonzero(xs > tau * R.cn[sn])
    kb = np.flatnonzero((a + b) > tau * R.cp[sb])
    keep_n, keep_b = sn[kn], sb[kb]
    nn, psd, cn, cp, C = rp16.subset(model, (keep_n, keep_b), [])
    # re-centre on the support: the usage-minimising point sits on cap and cone boundaries, which
    # leaves the exact pivot repair no room; a zero-objective solve on the support is central.
    info_c, xc = joint_sparse(nn, psd, cn, cp, rhsf, max_iter=max_iter, objective="zero")
    rec["centering"] = info_c
    if np.all(np.isfinite(xc)) and info_c["abs_residual"] <= 1e-6 * max(1.0, np.max(np.abs(rhsf))):
        xsub = shrink(xc, cn, cp)
    else:
        xsub = shrink(np.r_[xs[kn], a[kb], b[kb], w[kb]], cn, cp)
    A = ex16.physical_matrix(nn, psd, C)
    rec["support"] = dict(scalars=int(len(keep_n)), blocks=int(len(keep_b)),
                          float_residual_after_sparsify=float(np.max(np.abs(A @ xsub - rhsf))))
    try:
        q = rp16.repair(A, cn, cp, rhs, xsub, 0)
    except ZeroDivisionError as err:
        rec["verdict"] = f"REPAIR_FAILED: {err}"
        return rec
    record = dict(ids=[keep_n.tolist(), keep_b.tolist()], free=[], fixed={str(i): str(v) for i, v in fixed.items()},
                  weights=[str(v) for v in q], screen=False)
    try:
        rp16.check(model, record)
    except AssertionError as err:
        rec["verdict"] = f"CHECK_FAILED: {err}"
        return rec
    rec.update(record)
    rec["meta_n"] = [list(R.meta_n[i]) for i in keep_n]
    rec["meta_b"] = [list(R.meta_b[i]) for i in keep_b]
    rec["verdict"] = "EXACT_WITNESS"
    return rec


def export_rows(model, name):
    """Self-contained copy of a witness's support rows (floats, exact as dyadics) for tests and audit:
    certs/rows_<tag>_<name>.json. The record's ids index these rows in order."""
    rec = json.loads((HERE / "certs" / f"inside_b300_j1000_{name}.json").read_text())
    R = model["rays"]
    N, B = (np.array(v, dtype=int) for v in rec["ids"])
    out = dict(witness=f"inside_b300_j1000_{name}.json", ids=rec["ids"], nn=R.nn[N].tolist(), psd=R.psd[B].tolist(),
               cn=R.cn[N].tolist(), cp=R.cp[B].tolist(), meta_n=[list(R.meta_n[i]) for i in N],
               meta_b=[list(R.meta_b[i]) for i in B])
    (HERE / "certs" / f"rows_b300_j1000_{name}.json").write_text(json.dumps(out, allow_nan=False) + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=("ray", "center", "dir", "point", "export"))
    ap.add_argument("ray", nargs="?", type=str)
    ap.add_argument("--name", default=None)
    ap.add_argument("--jmax", type=int, default=None, help="restrict explicit states to J <= jmax")
    ap.add_argument("--cache", required=True)
    ap.add_argument("--beta", type=float, default=300.0)
    ap.add_argument("--j0", type=int, default=1000)
    ap.add_argument("--frac", type=float, default=0.99)
    ap.add_argument("--factor", type=int, default=4)
    ap.add_argument("--numeric-only", action="store_true", help="only the numerical max t (Task 5)")
    ap.add_argument("--tmax", type=float, default=None, help="reuse a known numerical max t (skips that solve)")
    a = ap.parse_args()
    sep.CASE["factor"] = a.factor
    S, _ = od.load(a.cache, a.beta, a.j0)
    model = model_from_cache(S)
    if a.stage == "export":
        export_rows(model, a.ray)
        return
    t0 = time.time()
    ids = None
    if a.jmax is not None:
        ids = (np.flatnonzero(S["sc_meta"][:, 1] <= a.jmax), np.flatnonzero(S["bl_meta"][:, 1] <= a.jmax))
    center = list(sep.CENTER)
    if a.stage in ("center", "point"):
        d, k, tmax = (0, 0, 0, 0), -1, None
        t_in = F(0)
        if a.stage == "point":
            center = [F(v) for v in a.ray.split(",")]
    else:
        if a.stage == "dir":
            d, k = tuple(int(v) for v in a.ray.split(",")), -1
        else:
            k = int(a.ray)
            d2, d3 = sep.DIRECTIONS[k]
            d = (0, d2, d3, 0)
        if a.tmax is not None:
            tmax = a.tmax
        else:
            info = max_t(model, d, ids=ids)
            tmax = info.get("wilson", [None])[0]
        if a.numeric_only:
            out = dict(ray=k, direction=list(d), factor=a.factor, t_max_numerical=tmax, status=info["status"],
                       abs_residual=info.get("abs_residual"), seconds=round(time.time() - t0, 1))
            path = HERE / "results" / f"tmax_{od.tag(a.beta, a.j0)}_{a.name or f'ray{k:02d}'}.json"
            path.write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")
            print(json.dumps(out), flush=True)
            return
        t_in = F(int(np.floor(tmax * a.frac * 64)), 64)
    g = [c + t_in * di for c, di in zip(center, d)]
    rec = witness(model, g, ids=ids)
    out = dict(ray=k, direction=list(d), model=dict(beta=a.beta, j0=a.j0, jmax=a.jmax, **sep.CASE),
               t_max_numerical=tmax, t_in=str(t_in), t_in_float=float(t_in), wilson=[str(v) for v in g],
               seconds=round(time.time() - t0, 1), **rec)
    name = a.name or ("center" if a.stage == "center" else f"ray{k:02d}")
    path = HERE / "certs" / f"inside_{od.tag(a.beta, a.j0)}_{name}.json"
    path.write_text(json.dumps(out, allow_nan=False) + "\n")
    print(json.dumps({kk: out[kk] for kk in ("ray", "t_max_numerical", "t_in_float", "verdict", "phase1", "support", "seconds") if kk in out}), flush=True)


if __name__ == "__main__":
    main()
