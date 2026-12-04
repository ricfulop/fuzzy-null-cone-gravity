"""Task 6: interior certificates on main's TREE-LEVEL Attack 1 system: facial-reduction diagnosis.

Scope: main's Attack 1 zero-transfer system (MODE_COUPLED, R = 8, 5543 scalar states, 2591 2x2
blocks, 57 equations, equilibrated by main's equilibrate_system: each row divided by its positive
norm, ghost signs never re-applied). This is NOT 16C's one-loop finite-transfer system and its
rays are not 16C's regulator or Paper I's.

X16C found that exact pivot repair of phase-1 points fails because E diag(room^2) E^T has two
near-null eigenvalues along rows 45-52 and 56. Stages:
  1. `analyze`: SVD of the column-normalised full matrix E. Result: no near-null left vectors
     (sigma_min / sigma_max = 0.104 / 56), so the rows carry no numerical identities and dropping
     rows (a reduction tried first) is unjustified. Recorded as a refuted hypothesis.
  2. `expose` (alias `brackets`): the facial-reduction auxiliary problem
         min  bhat . y   over   E^T y in K* (every scalar pairing >= eta, every block pairing
         P_j - eta I PSD),  sum of pairings + block traces = 1,  |y_k| <= box,
     at (g0, a3) = (16, 1). The float optimum is read as an exact dyadic y; every pairing and
     block determinant is re-evaluated exactly (Fractions) and b(g0, a3) . y is an exact quadratic
     in (g0, a3). For every exact solution x in K of E x = b,
         b . y = sum_i s_i rho_i + sum_j <P_j, X_j>,
     so the uniform margin (rho_i >= tau, X_j - tau I PSD) obeys tau <= b . y / T with
     T = sum_i s_i + sum_j tr P_j, and each scalar weight obeys rho_i <= b . y / s_i. This is a
     certified quantitative implicit-equality statement: it bounds how far inside the cone any
     interior certificate can sit. Float diagnostics record the face-restricted margin, the
     room-weighted Gram spectrum after projecting y out, and an exact repair attempt with pivots
     on exposed states.

    python attack1_facial.py build|analyze|expose --cache DIR
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.linalg import qr

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results" / "attack1_facial.json"
BUILDER_SHA = "71261fffbd47876a2efdb9fdcae86e8085dae8f308e56b276eda8ba96131bc44"  # = X16C probe4 BUILDER_SHA


def setup(cache):
    os.environ["X16C_CACHE"] = str(cache)
    sys.path.insert(0, str(HERE / "vendor_x16c"))
    import probe4_attack1 as P4  # noqa: E402  (vendored X16C 33bf4aa; never writes from here)
    import x16c_exact as X  # noqa: E402
    return P4, X


def save(stage, payload):
    data = json.loads(RESULTS.read_text()) if RESULTS.exists() else {}
    data[stage] = payload
    RESULTS.write_text(json.dumps(data, indent=1, allow_nan=False) + "\n")


def build(cache):
    """Main's builder (sha pinned), equilibrated system; cached outside the repository."""
    P4, X = setup(cache)
    attack = X.repo_root() / "exploratory" / "nonstring_4d_graviton" / "attack1_extremal_spectrum"
    sha = hashlib.sha256((attack / "exact_sum_rules_4d.py").read_bytes()).hexdigest()
    assert sha == P4.BUILDER_SHA, sha
    sys.path.insert(0, str(attack))
    import exact_sum_rules_4d as esr  # noqa: E402
    t0 = time.time()
    ctx = esr.build_context(mode=esr.MODE_COUPLED, R=8, p_max_f=0.995, p_ir_f=0.01)
    eq = esr.equilibrate_system(ctx)
    Path(cache).mkdir(parents=True, exist_ok=True)
    np.savez_compressed(Path(cache) / "R8_default.npz", **{k: eq[k] for k in P4.KEYS[:9]})
    info = dict(scalar=int(eq["M_sc_s"].shape[0]), blocks=int(eq["M_0p_s"].shape[0]),
                equations=int(eq["M_sc_s"].shape[1]), seconds=round(time.time() - t0, 1), builder_sha256=sha)
    save("build", info)
    print(json.dumps(info), flush=True)


def system_in_memory():
    """Main's equilibrated R = 8 system rebuilt in memory (sha-pinned builder; writes nothing)."""
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(HERE / "vendor_x16c"))
    import x16c_exact as X  # noqa: E402
    attack = X.repo_root() / "exploratory" / "nonstring_4d_graviton" / "attack1_extremal_spectrum"
    sha = hashlib.sha256((attack / "exact_sum_rules_4d.py").read_bytes()).hexdigest()
    assert sha == BUILDER_SHA, sha
    sys.path.insert(0, str(attack))
    import exact_sum_rules_4d as esr  # noqa: E402
    eq = esr.equilibrate_system(esr.build_context(mode=esr.MODE_COUPLED, R=8, p_max_f=0.995, p_ir_f=0.01))
    return {k: np.asarray(eq[k]) for k in ("M_sc_s", "M_0p_s", "M_4p_s", "M_04_s") + RHS_KEYS}, X


def null_directions(E, rel=1e-9):
    En = E / np.maximum(np.linalg.norm(E, axis=0), 1e-300)[None, :]
    U, s, _ = np.linalg.svd(En, full_matrices=False)
    k = int(np.sum(s < rel * s[0]))
    return U[:, len(s) - k:], s


def reduced_rows(E, k):
    """Rows kept after dropping k near-null combinations: QR with column pivoting on E^T."""
    En = E / np.maximum(np.linalg.norm(E, axis=0), 1e-300)[None, :]
    piv = qr(En.T, pivoting=True, mode="r")[1]
    keep = sorted(int(i) for i in piv[: E.shape[0] - k])
    return keep


def analyze(cache):
    P4, X = setup(cache)
    S = P4.load()
    E = P4.E_matrix(S)
    Z, s = null_directions(E)
    out = dict(singular_values_smallest=[float(v) for v in s[-6:]], sigma_max=float(s[0]), k_null=int(Z.shape[1]))
    vecs = {k: S[k] for k in ("v_pole_s", "v_g0_s", "v_a3_s", "v_a3sq_s", "v_f0_s")}
    out["null_vectors_support_rows"] = [[int(i) for i in np.flatnonzero(np.abs(z) > 1e-3 * np.abs(z).max())] for z in Z.T]
    En = E / np.maximum(np.linalg.norm(E, axis=0), 1e-300)[None, :]
    out["max_abs_zE_over_colnorm"] = [float(np.max(np.abs(z @ En))) for z in Z.T]
    out["rhs_components"] = {k: [float(z @ v / np.linalg.norm(v)) for z in Z.T] for k, v in vecs.items()}
    keep = reduced_rows(E, Z.shape[1])
    out["kept_rows"] = keep
    out["dropped_rows"] = [i for i in range(E.shape[0]) if i not in keep]
    Ek = E[keep]
    sk = np.linalg.svd(Ek / np.maximum(np.linalg.norm(Ek, axis=0), 1e-300)[None, :], compute_uv=False)
    out["reduced_condition"] = float(sk[0] / sk[-1])
    save("analyze", out)
    print(json.dumps(out), flush=True)
    return keep


ETA = 1e-12
BOX = 1e3
CENTER = (Fraction(16), Fraction(1))
POINTS = ((Fraction(16), Fraction(1)), (Fraction(8), Fraction(1, 2)), (Fraction(30), Fraction(0)))
# X16C's numerical island at f0 = 0 (six rays from (16, 1)): g0 in [1.45, 35.8], |a3| <= 2.56
BOXG = (Fraction(1), Fraction(36))
BOXA = (Fraction(-13, 5), Fraction(13, 5))
RHS_KEYS = ("v_pole_s", "v_g0_s", "v_a3_s", "v_a3sq_s", "v_f0_s")


def _settings(max_iter=500):
    import clarabel
    s = clarabel.DefaultSettings()
    s.verbose = False
    s.max_threads = 2
    s.max_iter = max_iter
    return s


def exposing_vector(S, b, eta=ETA, box=BOX):
    """Float solve of the facial-reduction auxiliary problem (strict pairings >= eta)."""
    import clarabel
    from scipy.sparse import csc_matrix, vstack
    Msc, A0, A4, A04 = S["M_sc_s"], S["M_0p_s"], S["M_4p_s"], S["M_04_s"]
    n, neq = Msc.shape
    m = A0.shape[0]
    blk = np.empty((3 * m, neq))
    blk[0::3], blk[1::3], blk[2::3] = A0 + A4, A0 - A4, A04
    norm = Msc.sum(0) + (A0 + A4).sum(0)
    A = vstack([csc_matrix(-Msc), csc_matrix(-blk), csc_matrix(norm[None, :]),
                csc_matrix(np.eye(neq)), csc_matrix(-np.eye(neq))], format="csc")
    r_blk = np.zeros(3 * m)
    r_blk[0::3] = -2 * eta
    rhs = np.r_[np.full(n, -eta), r_blk, 1.0, np.full(2 * neq, box)]
    cones = [clarabel.NonnegativeConeT(n)] + [clarabel.SecondOrderConeT(3)] * m
    cones += [clarabel.ZeroConeT(1), clarabel.NonnegativeConeT(2 * neq)]
    bh = b / np.linalg.norm(b)
    sol = clarabel.DefaultSolver(csc_matrix((neq, neq)), bh, A, rhs, cones, _settings()).solve()
    return str(sol.status), np.array(sol.x)


ETA_POS = 1e-10
COMBOS = tuple(Fraction(1, 2 ** k) for k in range(12, -1, -1))


def exact_pairings(S, X, y):
    s = X.dots(S["M_sc_s"], y)
    return s, X.dots(S["M_0p_s"], y), X.dots(S["M_4p_s"], y), X.dots(S["M_04_s"], y)


def combine(S, X, y0f, y1f):
    """Smallest c in COMBOS with y0 + c y1 exactly in the pulled-back dual cone (y0: eta = 1e-12 solve,
    y1: eta = 1e-10 solve; the solver leaves a few pairings of each at -1e-12). Pairings are linear in
    y, so the exact pairings of y0 and y1 are combined exactly for every candidate c."""
    y0 = [X.fr(v) for v in y0f]
    y1 = [X.fr(v) for v in y1f]
    P0, P1 = exact_pairings(S, X, y0), exact_pairings(S, X, y1)
    def violations(P):
        bad_s = [i for i, v in enumerate(P[0]) if v < 0]
        bad_b = [j for j, (a, bb, cc) in enumerate(zip(P[1], P[2], P[3])) if not (a >= 0 and bb >= 0 and 4 * a * bb >= cc * cc)]
        return bad_s, bad_b

    tried, best = [], None
    for c in COMBOS:
        P = [[a + c * b for a, b in zip(u, v)] for u, v in zip(P0, P1)]
        bad_s, bad_b = violations(P)
        tried.append(dict(c=str(c), scalar_violations=len(bad_s), block_violations=len(bad_b)))
        if best is None or len(bad_s) + len(bad_b) < best[0]:
            best = (len(bad_s) + len(bad_b), c, P)
        if not bad_s and not bad_b:
            return [a + c * b for a, b in zip(y0, y1)], c, tried, []
    # targeted exact fix of the remaining scalar violations: add d * M_sc[i] (raises pairing i by d |M_sc[i]|^2)
    _, c, P = best
    y = [a + c * b for a, b in zip(y0, y1)]
    fixes = []
    for _ in range(4):
        bad_s, bad_b = violations(P)
        if not bad_s and not bad_b:
            return y, c, tried, fixes
        if bad_b:
            break
        for i in bad_s:
            row = [X.fr(v) for v in S["M_sc_s"][i]]
            nn = sum((r * r for r in row), Fraction(0))
            d = X.fr(float(-4 * P[0][i] / nn))
            Pr = exact_pairings(S, X, row)
            P = [[a + d * b for a, b in zip(u, v)] for u, v in zip(P, Pr)]
            y = [a + d * r for a, r in zip(y, row)]
            fixes.append(dict(state=int(i), d=str(d)))
    return y, None, tried, fixes


def quad_max(c0, cg, ca, caa, boxg, boxa):
    """Exact max of c0 + cg g + ca a + caa a^2 over a rational box."""
    cands_a = list(boxa)
    if caa < 0:
        av = -ca / (2 * caa)
        if boxa[0] <= av <= boxa[1]:
            cands_a.append(av)
    return max(c0 + cg * g + ca * a + caa * a * a for g in boxg for a in cands_a)


def exact_exposing(S, X, y):
    """Exact re-evaluation of every pairing of the exact dyadic y; returns the certificate record."""
    y_float = np.array([float(v) for v in y])
    s = X.dots(S["M_sc_s"], y)
    A, B, C = X.dots(S["M_0p_s"], y), X.dots(S["M_4p_s"], y), X.dots(S["M_04_s"], y)
    sc_ok = all(v >= 0 for v in s)
    blk_ok = all(a >= 0 and bb >= 0 and 4 * a * bb >= c * c for a, bb, c in zip(A, B, C))
    T = sum(s, Fraction(0)) + sum(A, Fraction(0)) + sum(B, Fraction(0))
    coef = {k: X.pairing(y, [X.fr(v) for v in S[k]]) for k in RHS_KEYS}
    c0, cg, ca, caa = coef["v_pole_s"], coef["v_g0_s"], coef["v_a3_s"], coef["v_a3sq_s"]
    pts = []
    for g, a in POINTS:
        by = c0 + cg * g + ca * a + caa * a * a
        pts.append(dict(g0=str(g), a3=str(a), b_dot_y=str(by), b_dot_y_float=float(by),
                        tau_upper=str(by / T), tau_upper_float=float(by / T)))
    mx = quad_max(c0, cg, ca, caa, BOXG, BOXA)
    sf = np.array([float(v) for v in s])
    tr = np.array([float(a + bb) for a, bb in zip(A, B)])
    det = np.array([float(4 * a * bb - c * c) for a, bb, c in zip(A, B, C)])
    rel = 1e-6 * float(T)
    return dict(
        y=[str(v) for v in y],
        y_row_support=[int(i) for i in np.flatnonzero(np.abs(y_float) > 1e-3 * np.abs(y_float).max())],
        scalar_pairings_nonneg=bool(sc_ok), blocks_psd=bool(blk_ok), certified=bool(sc_ok and blk_ok and T > 0),
        T=str(T), T_float=float(T), min_scalar_pairing_float=float(sf.min()),
        rhs_coefficients={k: str(v) for k, v in coef.items()},
        rhs_coefficients_float={k: float(v) for k, v in coef.items()},
        points=pts,
        island_box=dict(g0=[str(v) for v in BOXG], a3=[str(v) for v in BOXA], f0="0",
                        max_b_dot_y=str(mx), max_tau_upper_float=float(mx / T)),
        exposed_scalars=int((sf > rel).sum()), scalars=len(sf),
        exposed_blocks_pd=int(((tr > rel) & (det > rel * rel)).sum()),
        exposed_blocks_rank1=int(((tr > rel) & ~(det > rel * rel)).sum()), blocks=len(tr),
        max_scalar_pairing_over_T=float(sf.max() / float(T)),
        weight_bound_top_exposed=float(pts[0]["b_dot_y_float"] / sf.max()),
    )


def face_diagnostics(S, P4, X, y_float, exp_mask_sc, exp_mask_blk, g0, a3):
    """Float: face-restricted weighted margin, projected room Gram spectrum, exact repair attempt."""
    import clarabel
    from scipy.sparse import coo_matrix, csc_matrix, hstack, vstack
    E = P4.E_matrix(S)
    neq, N = E.shape
    n, m = S["M_sc_s"].shape[0], S["M_0p_s"].shape[0]
    b = P4.rhs_float(S, float(g0), float(a3))
    ws = np.where(exp_mask_sc, 0.0, 1.0)
    wb = np.where(exp_mask_blk, 0.0, 1.0)
    nz = N + 1
    rows, cols, vals = [], [], []
    for i in range(n):
        rows += [i, i]; cols += [i, N]; vals += [-1.0, ws[i]]
    for j in range(m):
        r0 = n + 3 * j
        u, v, w = n + j, n + m + j, n + 2 * m + j
        rows += [r0, r0, r0 + 1, r0 + 1, r0 + 2, r0]; cols += [u, v, u, v, w, N]; vals += [-1.0, -1.0, -1.0, 1.0, -2.0, 2.0 * wb[j]]
    Am = vstack([hstack([csc_matrix(E), csc_matrix((neq, 1))], format="csc"),
                 coo_matrix((vals, (rows, cols)), shape=(n + 3 * m, nz)).tocsc(),
                 coo_matrix(([1.0], ([0], [N])), shape=(1, nz)).tocsc()], format="csc")
    rhs = np.r_[b, np.zeros(n + 3 * m), 1.0]
    cones = [clarabel.ZeroConeT(neq), clarabel.NonnegativeConeT(n)] + [clarabel.SecondOrderConeT(3)] * m
    cones += [clarabel.NonnegativeConeT(1)]
    q = np.zeros(nz); q[N] = -1.0
    sol = clarabel.DefaultSolver(csc_matrix((nz, nz)), q, Am, rhs, cones, _settings(400)).solve()
    x = np.array(sol.x)[:N]
    tau_face = float(np.array(sol.x)[N])
    uni = P4.max_margin(S, b)[0]
    rho = np.maximum(x[:n], 0)
    u, v, w = x[n:n + m].copy(), x[n + m:n + 2 * m].copy(), x[n + 2 * m:].copy()
    me = np.maximum((u + v) / 2 - np.hypot(u - v, 2 * w) / 2, 0)
    room = np.r_[rho, me, me, me / 2]
    yh = y_float / np.linalg.norm(y_float)
    Q = np.linalg.svd(np.eye(neq) - np.outer(yh, yh))[0][:, :neq - 1]
    G = (Q.T @ E * room[None, :] ** 2) @ E.T @ Q
    ev, U = np.linalg.eigh(G)
    near = []
    for k in range(4):
        z = Q @ U[:, k]
        z = z / np.abs(z).max()
        near.append([int(i) for i in np.flatnonzero(np.abs(z) > 1e-2)])
    # exact repair with pivots allowed on the exposed states (allowance room 1 on the top 10)
    s = S["M_sc_s"] @ y_float
    top = np.argsort(-s)[:10]
    room2 = room.copy(); room2[top] = np.maximum(room2[top], 1.0)
    lift_x = np.r_[rho, u, v, w]
    piv = qr(E * room2[None, :], pivoting=True, mode="r")[1][:neq]
    xq = [X.fr(t) for t in lift_x]
    bq = P4.rhs_exact(S, g0, a3)
    Ex = X.dots(E, xq)
    delta = X.solve_rational([[X.fr(E[k, j]) for j in piv] for k in range(neq)], [bk - ek for bk, ek in zip(bq, Ex)])
    for j, d in zip(piv, delta):
        xq[int(j)] += d
    rho_ok = all(t >= 0 for t in xq[:n])
    uq, vq, wq = xq[n:n + m], xq[n + m:n + 2 * m], xq[n + 2 * m:]
    blk_ok = all(a >= 0 and bb >= 0 and a * bb >= c * c for a, bb, c in zip(uq, vq, wq))
    corr = max(abs(float(d)) / max(float(room2[int(j)]), 1e-300) for j, d in zip(piv, delta))
    return dict(uniform_margin_tau=uni["tau"], uniform_margin_status=uni["status"],
                face_margin_tau=tau_face, face_margin_status=str(sol.status),
                face_residual=float(np.linalg.norm(E @ x - b)),
                projected_room_gram_smallest=[float(e) for e in ev[:4]], projected_room_gram_largest=float(ev[-1]),
                projected_near_null_rows=near,
                exact_repair=dict(pivots_on_exposed=int(sum(1 for j in piv if j < n and s[j] > 1e-6)),
                                  rho_nonneg=bool(rho_ok), blocks_psd=bool(blk_ok),
                                  certified_inside=bool(rho_ok and blk_ok), max_correction_over_room=float(corr)))


def expose(cache):
    P4, X = setup(cache)
    S = P4.load()
    t0 = time.time()
    g0, a3 = CENTER
    b = P4.rhs_float(S, float(g0), float(a3))
    status0, y0 = exposing_vector(S, b, eta=ETA)
    status1, y1 = exposing_vector(S, b, eta=ETA_POS)
    yq, c, tried, fixes = combine(S, X, y0, y1)
    cert = exact_exposing(S, X, yq)
    y = np.array([float(v) for v in yq])
    cert.update(solver_status=[status0, status1], eta=[ETA, ETA_POS], box=BOX, center=[str(g0), str(a3)],
                combination=dict(c=None if c is None else str(c), tried=tried, scalar_fixes=fixes,
                                 b_dot_y_parts=[float(b @ y0), float(b @ y1)]))
    s = S["M_sc_s"] @ y
    A, B, C = S["M_0p_s"] @ y, S["M_4p_s"] @ y, S["M_04_s"] @ y
    rel = 1e-6 * cert["T_float"]
    diag = face_diagnostics(S, P4, X, y, s > rel, (A + B) > rel, g0, a3)
    certs = HERE / "certs"
    certs.mkdir(exist_ok=True)
    (certs / "attack1_exposing_16_1.json").write_text(json.dumps(cert, indent=1, allow_nan=False) + "\n")
    summary = {k: v for k, v in cert.items() if k != "y"}
    summary.update(certificate_file="certs/attack1_exposing_16_1.json", face=diag,
                   verdict="OPEN: no exact interior certificate; certified margin bound only",
                   seconds=round(time.time() - t0, 1))
    save("expose", summary)
    print(json.dumps({k: summary[k] for k in ("certified", "points", "island_box", "exposed_scalars",
                                               "exposed_blocks_pd", "exposed_blocks_rank1", "y_row_support")}), flush=True)
    print(json.dumps(diag), flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=("build", "analyze", "expose", "brackets"))
    ap.add_argument("--cache", required=True)
    a = ap.parse_args()
    {"build": build, "analyze": analyze, "expose": expose, "brackets": expose}[a.stage](a.cache)
