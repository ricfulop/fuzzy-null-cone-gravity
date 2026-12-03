"""Probe 4b: exact radial brackets in the (g0, a3) plane at f0 = 0 on main's Attack 1 system.

Scope: main's TREE-LEVEL zero-transfer Attack 1 system (MODE_COUPLED, R = 8, default grid:
5543 scalar states, 2591 2x2 blocks, 57 equations), equilibrated by main's own
equilibrate_system. It is NOT the one-loop finite-transfer system of 16C, which has no
a3 or f0 rows. Right-hand side, main's convention:
    sum_i rho_i v_i = v_pole + g0 v_g0 + a3 v_a3 + a3^2 v_a3sq + f0 v_f0,   f0 = 0 here.
Inside: exact rational primal (rho >= 0, blocks PSD, all 57 equations exact) at a rational
(g0, a3). Outside: exact Farkas functional y (every scalar pairing >= 0, every block 2x2
PSD, b.y < 0) with b built exactly from the float vectors and the rational (g0, a3).

Conic formulations adapted from 15A sdp_core.py (4af19aa:exploratory/wave15_track15a_gate4_subaudit/sdp_core.py,
phase1_distance / max_margin) and sdp_exact.py (farkas_lp); exact checks are the audit's own.

Usage: python probe4_attack1.py build | scan | tree | brackets [g0_center a3_center]
"""
from __future__ import annotations

import hashlib
import json
import os
import tempfile
import sys
import time
from fractions import Fraction
from pathlib import Path

import clarabel
import numpy as np
from scipy.linalg import qr
from scipy.sparse import coo_matrix, csc_matrix, hstack, identity, vstack

import x16c_exact as X

BUILDER_SHA = "71261fffbd47876a2efdb9fdcae86e8085dae8f308e56b276eda8ba96131bc44"
CACHE = Path(os.environ.get("X16C_CACHE", Path(tempfile.gettempdir()) / "x16c_attack1_cache"))  # regenerable; never committed
KEYS = ("M_sc_s", "M_0p_s", "M_4p_s", "M_04_s", "v_pole_s", "v_g0_s", "v_a3_s", "v_a3sq_s", "v_f0_s", "v_dil_s", "v_vs_sum_s", "v_het_sum_s")


def save(stage, payload):
    p = X.HERE / "results" / "probe4_attack1.json"
    data = json.loads(p.read_text()) if p.exists() else {}
    data[stage] = payload
    p.write_text(json.dumps(data, indent=1, allow_nan=False) + "\n")


def build():
    root = X.repo_root()
    attack = root / "exploratory" / "nonstring_4d_graviton" / "attack1_extremal_spectrum"
    sha = hashlib.sha256((attack / "exact_sum_rules_4d.py").read_bytes()).hexdigest()
    assert sha == BUILDER_SHA, sha
    sys.path.insert(0, str(attack))
    import exact_sum_rules_4d as esr
    t0 = time.time()
    ctx = esr.build_context(mode=esr.MODE_COUPLED, R=8, p_max_f=0.995, p_ir_f=0.01)
    eq = esr.equilibrate_system(ctx)
    het = esr.build_heterotic_uv_mp(ctx, n_terms=300)
    vs = esr.build_virasoro_shapiro_uv_mp(ctx, n_terms=300)
    inv_c = eq["inv_c"]
    CACHE.mkdir(exist_ok=True)
    np.savez_compressed(CACHE / "R8_default.npz", **{k: eq[k] for k in KEYS[:9]},
                        v_dil_s=np.array([float(v) for v in het["V_dil_mp"]]) * inv_c,
                        v_vs_sum_s=np.array([float(v) for v in vs["V_sum_mp"]]) * inv_c,
                        v_het_sum_s=np.array([float(v) for v in het["V_sum_mp"]]) * inv_c)
    info = dict(scalar=int(eq["M_sc_s"].shape[0]), blocks=int(eq["M_0p_s"].shape[0]),
                equations=int(eq["M_sc_s"].shape[1]), seconds=round(time.time() - t0, 1), builder_sha256=sha)
    print(json.dumps(info), flush=True)
    save("build", info)


def load():
    if not (CACHE / "R8_default.npz").exists():
        build()
    d = np.load(CACHE / "R8_default.npz")
    return {k: d[k] for k in d.files}


def rhs_float(S, g0, a3, f0=0.0, extra=None):
    b = S["v_pole_s"] + g0 * S["v_g0_s"] + a3 * S["v_a3_s"] + a3 * a3 * S["v_a3sq_s"] + f0 * S["v_f0_s"]
    return b if extra is None else b + extra


def rhs_exact(S, g0: Fraction, a3: Fraction, f0=Fraction(0)):
    v = [S[k] for k in ("v_pole_s", "v_g0_s", "v_a3_s", "v_a3sq_s", "v_f0_s")]
    c = (Fraction(1), g0, a3, a3 * a3, f0)
    return [sum((ci * X.fr(vi[r]) for ci, vi in zip(c, v)), Fraction(0)) for r in range(len(v[0]))]


def E_matrix(S):
    return np.hstack([S["M_sc_s"].T, S["M_0p_s"].T, S["M_4p_s"].T, S["M_04_s"].T])


def _settings(max_iter=400):
    s = clarabel.DefaultSettings()
    s.verbose = False
    s.max_threads = 2
    s.max_iter = max_iter
    return s


def _cone_rows(n, m, tau_col=None):
    rows, cols, vals = [], [], []
    for i in range(n):
        rows.append(i); cols.append(i); vals.append(-1.0)
        if tau_col is not None:
            rows.append(i); cols.append(tau_col); vals.append(1.0)
    for j in range(m):
        r0 = n + 3 * j
        u, v, w = n + j, n + m + j, n + 2 * m + j
        rows += [r0, r0, r0 + 1, r0 + 1, r0 + 2]
        cols += [u, v, u, v, w]
        vals += [-1.0, -1.0, -1.0, 1.0, -2.0]
        if tau_col is not None:
            rows += [r0]; cols += [tau_col]; vals += [2.0]
    return rows, cols, vals


def phase1(S, b, return_x=False):
    E = E_matrix(S)
    neq, N = E.shape
    n, m = S["M_sc_s"].shape[0], S["M_0p_s"].shape[0]
    nz = N + 1 + neq
    A_eq = hstack([csc_matrix(E), csc_matrix((neq, 1)), -identity(neq, format="csc")], format="csc")
    rows, cols, vals = _cone_rows(n, m)
    A_cone = coo_matrix((vals, (rows, cols)), shape=(n + 3 * m, nz)).tocsc()
    soc_rows = list(range(neq + 1))
    soc_cols = [N] + list(range(N + 1, N + 1 + neq))
    A_soc = coo_matrix(([-1.0] * (neq + 1), (soc_rows, soc_cols)), shape=(neq + 1, nz)).tocsc()
    A = vstack([A_eq, A_cone, A_soc], format="csc")
    rhs = np.r_[b, np.zeros(n + 3 * m), np.zeros(neq + 1)]
    cones = [clarabel.ZeroConeT(neq), clarabel.NonnegativeConeT(n)] + [clarabel.SecondOrderConeT(3)] * m
    cones += [clarabel.SecondOrderConeT(neq + 1)]
    q = np.zeros(nz); q[N] = 1.0
    sol = clarabel.DefaultSolver(csc_matrix((nz, nz)), q, A, rhs, cones, _settings()).solve()
    x = np.array(sol.x)
    out = dict(status=str(sol.status), distance=float(x[N]), rel=float(x[N] / np.linalg.norm(b)))
    return (out, x[:N]) if return_x else out


def max_margin(S, b, cap=1.0):
    E = E_matrix(S)
    neq, N = E.shape
    n, m = S["M_sc_s"].shape[0], S["M_0p_s"].shape[0]
    nz = N + 1
    A_eq = hstack([csc_matrix(E), csc_matrix((neq, 1))], format="csc")
    rows, cols, vals = _cone_rows(n, m, tau_col=N)
    A_cone = coo_matrix((vals, (rows, cols)), shape=(n + 3 * m, nz)).tocsc()
    A_cap = coo_matrix(([1.0], ([0], [N])), shape=(1, nz)).tocsc()
    A = vstack([A_eq, A_cone, A_cap], format="csc")
    rhs = np.r_[b, np.zeros(n + 3 * m), cap]
    cones = [clarabel.ZeroConeT(neq), clarabel.NonnegativeConeT(n)] + [clarabel.SecondOrderConeT(3)] * m
    cones += [clarabel.NonnegativeConeT(1)]
    q = np.zeros(nz); q[N] = -1.0
    sol = clarabel.DefaultSolver(csc_matrix((nz, nz)), q, A, rhs, cones, _settings()).solve()
    x = np.array(sol.x)
    return dict(status=str(sol.status), tau=float(x[N]) if len(x) else float("nan")), (x[:N] if len(x) else None)


def farkas(S, b, eta=1e-9, box=1.0):
    bh = b / np.linalg.norm(b)
    Msc = S["M_sc_s"]
    n, neq = Msc.shape
    A0, A4, A04 = S["M_0p_s"], S["M_4p_s"], S["M_04_s"]
    m = A0.shape[0]
    blk = np.empty((3 * m, neq))
    blk[0::3] = -(A0 + A4); blk[1::3] = -(A0 - A4); blk[2::3] = -A04
    r = np.zeros(3 * m); r[0::3] = -2 * eta
    A = vstack([csc_matrix(-Msc), csc_matrix(blk), identity(neq, format="csc"), -identity(neq, format="csc")], format="csc")
    rhs = np.concatenate([np.full(n, -eta), r, np.full(neq, box), np.full(neq, box)])
    cones = [clarabel.NonnegativeConeT(n)] + [clarabel.SecondOrderConeT(3)] * m + [clarabel.NonnegativeConeT(2 * neq)]
    sol = clarabel.DefaultSolver(csc_matrix((neq, neq)), bh, A, rhs, cones, _settings(500)).solve()
    y = np.array(sol.x)
    return str(sol.status), y


# ----------------------------------------------------------------------------- exact checks (audit's own)

def exact_outside(S, g0: Fraction, a3: Fraction, y_float):
    y = [X.fr(v) for v in y_float]
    sc = X.dots(S["M_sc_s"], y)
    A, B, C = X.dots(S["M_0p_s"], y), X.dots(S["M_4p_s"], y), X.dots(S["M_04_s"], y)
    by = X.pairing(y, rhs_exact(S, g0, a3))
    sc_ok = min(sc) >= 0
    blk_ok = all(a >= 0 and bb >= 0 and 4 * a * bb >= c * c for a, bb, c in zip(A, B, C))
    return dict(scalars_nonneg=bool(sc_ok), blocks_psd=bool(blk_ok), b_dot_y=float(by),
                certified_outside=bool(sc_ok and blk_ok and by < 0))


def exact_inside(S, g0: Fraction, a3: Fraction, x_float, lift_rel=1e-9):
    E = E_matrix(S)
    neq, N = E.shape
    n, m = S["M_sc_s"].shape[0], S["M_0p_s"].shape[0]
    rho = np.maximum(x_float[:n], 0.0)
    u, v, w = x_float[n:n + m].copy(), x_float[n + m:n + 2 * m].copy(), x_float[n + 2 * m:].copy()
    mineig = (u + v) / 2 - np.hypot(u - v, 2 * w) / 2
    scl = max(float(np.max(np.abs(np.r_[u, v]))), 1e-300)
    lift = np.maximum(0.0, -mineig) * 1.001 + lift_rel * scl
    u, v = u + lift, v + lift
    x = np.r_[rho, u, v, w]
    weight = np.r_[rho, u, v, (u + v) / 2]
    piv = qr(E * weight[None, :], pivoting=True, mode="r")[1][:neq]
    xq = [X.fr(t) for t in x]
    b = rhs_exact(S, g0, a3)
    Ex = X.dots(E, xq)
    resid = [bk - ek for bk, ek in zip(b, Ex)]
    Bm = [[X.fr(E[k, j]) for j in piv] for k in range(neq)]
    delta = X.solve_rational(Bm, resid)
    for j, d in zip(piv, delta):
        xq[int(j)] += d
    rho_ok = all(t >= 0 for t in xq[:n])
    uq, vq, wq = xq[n:n + m], xq[n + m:n + 2 * m], xq[n + 2 * m:]
    blk_ok = all(a >= 0 and bb >= 0 and a * bb >= c * c for a, bb, c in zip(uq, vq, wq))
    eq_ok = X.dots(E, xq) == b  # independent re-evaluation of every equation
    return dict(rho_nonneg=bool(rho_ok), blocks_psd=bool(blk_ok), equations_exact=bool(eq_ok),
                certified_inside=bool(rho_ok and blk_ok and eq_ok),
                max_rel_correction=float(max(abs(float(d)) / max(float(weight[int(j)]), 1e-300) for j, d in zip(piv, delta))))


def exact_inside_room(S, g0: Fraction, a3: Fraction, x_float, extra=None):
    """Exact interior certificate from a phase-1 point: clip into the cone, choose 57 pivots with
    the largest cone room (QR with column pivoting on E scaled by room), solve the exact residual
    on the pivots in rationals, then re-check every cone condition and every equation exactly.
    The uniform max-margin is negative even at interior points (implicit equalities), so it is
    not used. `extra` adds an exact rational right-hand-side vector (heterotic dilaton term)."""
    E = E_matrix(S)
    neq, N = E.shape
    n, m = S["M_sc_s"].shape[0], S["M_0p_s"].shape[0]
    rho = np.maximum(x_float[:n], 0.0)
    u, v, w = x_float[n:n + m].copy(), x_float[n + m:n + 2 * m].copy(), x_float[n + 2 * m:].copy()
    mineig = (u + v) / 2 - np.hypot(u - v, 2 * w) / 2
    lift = np.maximum(0.0, -mineig) * 1.0001
    u, v = u + lift, v + lift
    mineig = (u + v) / 2 - np.hypot(u - v, 2 * w) / 2
    x = np.r_[rho, u, v, w]
    room = np.r_[rho, mineig, mineig, mineig / 2]
    piv = qr(E * np.maximum(room, 0)[None, :], pivoting=True, mode="r")[1][:neq]
    xq = [X.fr(t) for t in x]
    b = rhs_exact(S, g0, a3)
    if extra is not None:
        b = [bi + ei for bi, ei in zip(b, extra)]
    Ex = X.dots(E, xq)
    resid = [bk - ek for bk, ek in zip(b, Ex)]
    Bm = [[X.fr(E[k, j]) for j in piv] for k in range(neq)]
    delta = X.solve_rational(Bm, resid)
    for j, d in zip(piv, delta):
        xq[int(j)] += d
    rho_ok = all(t >= 0 for t in xq[:n])
    uq, vq, wq = xq[n:n + m], xq[n + m:n + 2 * m], xq[n + 2 * m:]
    blk_ok = all(a >= 0 and bb >= 0 and a * bb >= c * c for a, bb, c in zip(uq, vq, wq))
    eq_ok = X.dots(E, xq) == b
    rel = max(abs(float(d)) / max(float(room[int(j)]), 1e-300) for j, d in zip(piv, delta))
    return dict(rho_nonneg=bool(rho_ok), blocks_psd=bool(blk_ok), equations_exact=bool(eq_ok),
                certified_inside=bool(rho_ok and blk_ok and eq_ok), max_correction_over_room=float(rel),
                min_pivot_room=float(min(room[piv])))


# ----------------------------------------------------------------------------- stages

def scan():
    S = load()
    rows = []
    for g0 in (-2.0, -0.5, 0.0, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 50.0):
        for a3 in (0.0, 1.0, 2.0, 2.9):
            p = phase1(S, rhs_float(S, g0, a3))
            rows.append(dict(g0=g0, a3=a3, **p))
            print(json.dumps(rows[-1]), flush=True)
    save("scan", rows)


def tree():
    """Tree points on the Attack 1 system: VS (g0=2 zeta3) and heterotic (2 zeta3 + 1, with main's dilaton vector)."""
    from mpmath import zeta
    S = load()
    out = {}
    for name, g0, extra in (("type_II", 2 * float(zeta(3)), None), ("heterotic", 2 * float(zeta(3)) + 1, S["v_dil_s"])):
        b = rhs_float(S, g0, 0.0, extra=extra)
        p = phase1(S, b)
        mm, _ = max_margin(S, b)
        out[name] = dict(g0=g0, phase1=p, max_margin=mm)
        print(name, json.dumps(out[name]), flush=True)
    save("tree", out)


DIRECTIONS = ((1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (1, -1))


def brackets(center=(Fraction(4), Fraction(0))):
    S = load()
    g0c, a3c = center
    bc = rhs_float(S, float(g0c), float(a3c))
    mm, _ = max_margin(S, bc)
    rows = []
    for d in DIRECTIONS:
        t0 = time.time()

        def point(t):
            return g0c + t * d[0], a3c + t * d[1]

        def feas(t):
            g, a = point(t)
            return phase1(S, rhs_float(S, float(g), float(a)))["rel"]
        lo, hi = Fraction(0), Fraction(1, 4)
        while feas(hi) < 1e-7 and hi < 512:
            lo, hi = hi, hi * 2
        for _ in range(9):
            mid = (lo + hi) / 2
            if feas(mid) < 1e-7:
                lo = mid
            else:
                hi = mid
        rec = dict(direction=d, center=[str(g0c), str(a3c)], numeric_lo=float(lo), numeric_hi=float(hi))
        # inside: one exact attempt at the last numerically feasible point (phase-1 point,
        # room-weighted pivots). On main's R = 8 system this fails for a structural reason
        # recorded by diagnose(): two near-null directions of E W E^T on the interior support.
        g, a = point(lo)
        ph, x = phase1(S, rhs_float(S, float(g), float(a)), return_x=True)
        ins = exact_inside_room(S, g, a, x)
        t_in = lo if ins["certified_inside"] else None
        rec.update(inside_numeric=str(lo), inside_point=[str(g), str(a)], inside_phase1_rel=ph["rel"], inside_check=ins)
        if t_in is not None:
            rec["inside"] = str(t_in)
        # outside: push out until an exact Farkas certificate verifies
        t_out = None
        for fwd in (Fraction(17, 16), Fraction(5, 4), Fraction(3, 2), Fraction(2), Fraction(4)):
            t = hi * fwd
            g, a = point(t)
            status, y = farkas(S, rhs_float(S, float(g), float(a)))
            if not np.all(np.isfinite(y)):
                continue
            out = exact_outside(S, g, a, y)
            if out["certified_outside"]:
                t_out = t
                rec.update(outside=str(t), outside_point=[str(g), str(a)], outside_status=status, outside_check=out)
                break
        rec["bracket_certified"] = bool(t_in is not None and t_out is not None and t_in < t_out)
        rec["outside_certified"] = bool(t_out is not None)
        rec["seconds"] = round(time.time() - t0, 1)
        rows.append(rec)
        print(json.dumps({k: rec.get(k) for k in ("direction", "numeric_lo", "numeric_hi", "inside", "outside", "bracket_certified", "outside_certified", "seconds")}), flush=True)
    save("brackets", dict(center=[str(g0c), str(a3c)], center_margin=mm, f0=0, rays=rows))


def diagnose(g0=Fraction(16), a3=Fraction(1)):
    """Why exact interior certificates fail on main's R = 8 system: uniform max-margin at interior
    points, and the spectrum of E W E^T with W = room^2 on the phase-1 support."""
    S = load()
    E = E_matrix(S)
    n, m = S["M_sc_s"].shape[0], S["M_0p_s"].shape[0]
    out = dict(points=[])
    for g, a in ((g0, a3), (Fraction(8), Fraction(1, 2)), (Fraction(30), Fraction(0))):
        b = rhs_float(S, float(g), float(a))
        mm, _ = max_margin(S, b)
        ph, x = phase1(S, b, return_x=True)
        rho = np.maximum(x[:n], 0)
        u, v, w = x[n:n + m], x[n + m:n + 2 * m], x[n + 2 * m:]
        me = np.maximum((u + v) / 2 - np.hypot(u - v, 2 * w) / 2, 0)
        room = np.r_[rho, me, me, me / 2]
        ev, V = np.linalg.eigh((E * (room ** 2)[None, :]) @ E.T)
        z = V[:, 0] / np.max(np.abs(V[:, 0]))
        ins = exact_inside_room(S, g, a, x)
        out["points"].append(dict(g0=str(g), a3=str(a), max_margin_tau=mm["tau"], phase1_rel=ph["rel"],
                                  smallest_eigs=[float(e) for e in ev[:3]], largest_eig=float(ev[-1]),
                                  null_rows=[k for k in range(len(z)) if abs(z[k]) > 1e-3],
                                  residual_along_null=float((b - E @ x) @ z),
                                  exact_inside_attempt=ins))
        print(json.dumps(out["points"][-1]), flush=True)
    save("diagnose", out)


if __name__ == "__main__":
    if sys.argv[1] == "brackets" and len(sys.argv) == 4:
        brackets(center=(Fraction(sys.argv[2]), Fraction(sys.argv[3])))
    else:
        globals()[sys.argv[1]]()
